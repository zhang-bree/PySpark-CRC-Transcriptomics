"""用真实 Spark SQL/MLlib 拟合 TCGA 无结局分型并做 50 次子抽样。"""
import json
import time
from collections import Counter
import numpy as np

from pyspark.sql import functions as F, Window
from pyspark.ml.feature import VectorAssembler,StandardScaler,PCA,VectorSlicer
from pyspark.ml.clustering import KMeans
from pyspark.ml.evaluation import ClusteringEvaluator
from pyspark import StorageLevel
from stage2_spark import configure_spark,arrow_write

import pyarrow as pa
import pyarrow.parquet as pq
from stage5_common import *

def adjusted_rand_score(a,b):
    # 调整的 Rand 指数由簇列联表中的无序样本对计算。
    pair=lambda z:sum(n*(n-1)//2 for n in Counter(z).values())
    total=len(a)*(len(a)-1)//2
    row,col=pair(a),pair(b)
    expected=row*col/total
    bound=(row+col)/2
    return (pair(zip(a,b))-expected)/(bound-expected) if bound!=expected else 1.0
def disk(spark,name,records,columns):
    path=LOCAL/(name+'.parquet')
    pq.write_table(pa.Table.from_pylist([dict(zip(columns,r)) for r in records]),path)
    return spark.read.parquet(path.as_posix())

def expression(spark):
    lib=rows(INP/'TCGA_libraries.tsv')
    f=rows(INP/'TCGA_features.tsv')
    byid={x['feature_id']:i for i,x in enumerate(f)}
    assert len(byid)==len(f)
    count=np.memmap(INP/'TCGA_counts.i32',mode='r',dtype='<i4',shape=(len(lib),len(f)))
    ix=[byid[MAP[g]] for g in GENES]
    samples=disk(spark,'tcga_counts_input',[(r['patient_id'],r['sample_id'],r['file_id'],r['tissue'],r['project'],
        count[i,ix].tolist()) for i,r in enumerate(lib) if r['include']=='1'],
        ['patient_id','sample_id','file_id','tissue','project','counts'])
    norms=disk(spark,'tcga_normalization',[(r['file_id'],float(r['effective_library'])) for r in
        rows(S2/'qc/TCGA_dedup_LRT_libraries.tsv')],['file_id','size'])
    total=samples.join(norms,'file_id')
    assert total.count()==675
    avg=total.agg(F.avg('size')).first()[0]
    tumor=(total.filter("tissue='tumor' and substring(sample_id,14,2)='01'")
           .withColumn('ord',F.row_number().over(Window.partitionBy('patient_id').orderBy('sample_id','file_id')))
           .filter('ord=1'))
    long=(tumor.select('patient_id','project','sample_id','size',F.posexplode('counts').alias('idx','count'))
          .withColumn('gene',F.element_at(F.array(*map(F.lit,GENES)),F.col('idx')+1))
          .withColumn('value',F.log2((F.col('count')+F.col('size')/avg)*1e6/(F.col('size')+2*F.col('size')/avg)))
          .select('patient_id','project','sample_id','gene','value')).cache()
    assert long.count()==624*202
    arrow_write(long,LOCAL/'TCGA_long.parquet')
    wide=long.groupBy('patient_id','project','sample_id').pivot('gene',GENES).agg(F.first('value'))
    table=arrow_write(wide,LOCAL/'TCGA_wide.parquet')
    long.unpersist()
    p=table.to_pandas().sort_values('patient_id')
    assert p.patient_id.nunique()==len(p)==624 and np.isfinite(p[GENES].to_numpy()).all()
    assert not (p[GENES].std()==0).any()
    p.to_csv(LOCAL/'TCGA_wide.tsv',sep='\t',index=False)
    return spark.read.parquet((LOCAL/'TCGA_wide.parquet').as_posix()),p

def vectors(frame,genes):
    return VectorAssembler(inputCols=genes,outputCol='raw_features').transform(frame).select('patient_id','raw_features')

def preprocess(train,evaluate):
    scaler=StandardScaler(inputCol='raw_features',outputCol='scaled',withMean=True,withStd=True).fit(train)
    scaled=scaler.transform(train).select('patient_id','scaled').cache()
    pca=PCA(k=min(PLAN['pca_cap'],len(scaler.std)),inputCol='scaled',outputCol='PC').fit(scaled)
    var=np.array(pca.explainedVariance)
    retained=min(len(var),int(np.searchsorted(np.cumsum(var),PLAN['pca_target']))+1)
    slicer=VectorSlicer(inputCol='PC',outputCol='features',indices=list(range(retained)))
    tr=slicer.transform(pca.transform(scaled)).select('patient_id','features').cache()
    ev=slicer.transform(pca.transform(scaler.transform(evaluate))).select('patient_id','features').cache()
    tr.count(); ev.count()
    scaled.unpersist()
    return scaler,pca,slicer,tr,ev,var,retained

def fit(frame,k,seed):
    start=time.perf_counter()
    return KMeans(k=k,seed=seed,maxIter=PLAN['kmeans_max_iter'],tol=PLAN['kmeans_tol'],
                  featuresCol='features').fit(frame),start

def labels(model,frame):
    return {r.patient_id:r.prediction for r in model.transform(frame).select('patient_id','prediction').collect()}

def run():
    started=time.perf_counter()
    spark,_=configure_spark()
    try:
        wide,p=expression(spark)
        patients=p.patient_id.tolist()
        packed=vectors(wide,GENES).cache()
        sc,pc,sl,tr,ev,var,ret=preprocess(packed,packed)
        evaluator=ClusteringEvaluator(featuresCol='features',metricName='silhouette',distanceMeasure='squaredEuclidean')
        main={}
        stats=[]
        distributions=[]
        stability=[]
        models=LOCAL/'cluster_models'
        models.mkdir(exist_ok=True)
        learned=dict(feature_order=GENES,scaler_mean=list(sc.mean),scaler_std=list(sc.std),
            pca_loadings=pc.pc.toArray().tolist(),variance=var.tolist(),retain=ret,
            PCA_params={x.name:v for x,v in pc.extractParamMap().items()},
            scaler_params={x.name:v for x,v in sc.extractParamMap().items()},
            format='JSON snapshot of fitted MLlib parameters; native Hadoop save unavailable on this host')
        (OUT/'MLlib_preprocessing_model.json').write_text(json.dumps(learned,indent=2),encoding='utf8')
        live={}
        save(OUT/'PCA_variance.tsv',[dict(PC=i+1,variance=v,cumulative=sum(var[:i+1]),retained=int(i<ret)) for i,v in enumerate(var)])
        for k in PLAN['K']:
            m,t=fit(tr,k,PLAN['seed'])
            pred=m.transform(ev).cache()
            d=labels(m,ev)
            main[k]=d
            counts=Counter(d.values())
            stats.append(dict(K=k,silhouette=evaluator.evaluate(pred),cost=m.summary.trainingCost,
                iterations=m.summary.numIter,at_iteration_limit=int(m.summary.numIter>=PLAN['kmeans_max_iter']),
                min_fraction=min(counts.values())/len(d),seconds=time.perf_counter()-t))
            distributions.extend(dict(K=k,cluster=c,n=n,fraction=n/len(d)) for c,n in sorted(counts.items()))
            live[k]=m
            (OUT/f'MLlib_K{k}_model.json').write_text(json.dumps(dict(
                 centers=[list(x) for x in m.clusterCenters()],parameters={x.name:v for x,v in m.extractParamMap().items()},
                 trained_cost=m.summary.trainingCost,iterations=m.summary.numIter),indent=2),encoding='utf8')
            center=[dict(K=k,cluster=i,**{f'PC{j+1}':float(v) for j,v in enumerate(c)}) for i,c in enumerate(m.clusterCenters())]
            save(OUT/f'centers_K{k}.tsv',center)
            pred.unpersist()
            for seed in PLAN['alternate_seeds']:
                alt,_=fit(tr,k,seed)
                z=labels(alt,ev)
                stability.append(dict(K=k,kind='seed',repeat=seed,n_train=len(p),n_eval=len(p),PC=ret,
                    ARI=adjusted_rand_score([d[x] for x in patients],[z[x] for x in patients]),iterations=alt.summary.numIter))
            print('Main and seed checks',stats[-1],flush=True)
        save(OUT/'K_candidate_initial.tsv',stats)
        save(OUT/'K_cluster_sizes.tsv',distributions)
        rng=np.random.default_rng(PLAN['seed'])
        for i in range(PLAN['subsamples']):
            ids=sorted(rng.choice(patients,size=int(len(p)*PLAN['fraction']),replace=False).tolist())
            sample=packed.where(F.col('patient_id').isin(ids))
            _,_,_,a,b,_,ret_sub=preprocess(sample,packed)
            for k in PLAN['K']:
                m,_=fit(a,k,PLAN['seed'])
                z=labels(m,b); d=main[k]
                stability.append(dict(K=k,kind='subsample',repeat=i+1,n_train=len(ids),n_eval=len(p),PC=ret_sub,
                    ARI=adjusted_rand_score([d[x] for x in patients],[z[x] for x in patients]),iterations=m.summary.numIter))
            a.unpersist(); b.unpersist()
            if (i+1)%5==0:
                save(OUT/'K_stability.tsv',stability)
                print('Completed patient subsamples',i+1,flush=True)
        for r in stats:
            a=[s['ARI'] for s in stability if s['kind']=='subsample' and s['K']==r['K']]
            zz=[s['ARI'] for s in stability if s['kind']=='seed' and s['K']==r['K']]
            r.update(median_ARI=float(np.median(a)),ARI_q1=float(np.quantile(a,.25)),ARI_q3=float(np.quantile(a,.75)),
                seed_mean_ARI=float(np.mean(zz)),valid=int(r['min_fraction']>=PLAN['min_cluster'] and np.median(a)>=PLAN['min_ARI']))
        valid=[r for r in stats if r['valid']]
        best=max((r['silhouette'] for r in valid),default=-1)
        pool=[r for r in valid if best-r['silhouette']<=PLAN['silhouette_tolerance']]
        maxari=max((r['median_ARI'] for r in pool),default=-1)
        chosen=min((r['K'] for r in pool if maxari-r['median_ARI']<=PLAN['ARI_tie_tolerance']),default=None)
        save(OUT/'K_candidate_metrics.tsv',stats)
        save(OUT/'K_stability.tsv',stability)
        info=dict(K=chosen,PC=ret,variance=float(sum(var[:ret])),genes=GENES,seed=PLAN['seed'],n=len(p),
            os_read=False,plan=PLAN,spark_version=spark.version,master=spark.sparkContext.master,
            shuffle=spark.conf.get('spark.sql.shuffle.partitions'),driver_memory=spark.sparkContext.getConf().get('spark.driver.memory'),
            elapsed=time.perf_counter()-started)
        (OUT/'cluster_lock.json').write_text(json.dumps(info,indent=2),encoding='utf8')
        if chosen is not None:
            m=live[chosen]
            pcs={r.patient_id:list(r.features) for r in ev.collect()}
            cc=m.clusterCenters()
            save(LOCAL/'TCGA_clusters.tsv',[dict(patient_id=x,cluster=main[chosen][x],
                   distance_sq=float(np.sum((np.array(pcs[x])-cc[main[chosen][x]])**2)),
                   PC1=pcs[x][0],PC2=pcs[x][1]) for x in patients])
        save(LOCAL/'TCGA_candidate_clusters.tsv',[dict(patient_id=x,**{f'K{k}':main[k][x] for k in main}) for x in patients])
        print(info,flush=True)
    finally:
        spark.stop()

if __name__=='__main__':
    run()

