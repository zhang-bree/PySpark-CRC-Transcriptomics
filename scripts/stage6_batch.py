"""无结局技术敏感性和基于 TCGA 的最优一一标签映射。"""
import json,itertools
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from pyspark.ml.evaluation import ClusteringEvaluator
from stage5_cluster import configure_spark, vectors, preprocess, fit, labels, adjusted_rand_score
from stage5_common import ROOT,GENES,rows,save

out=ROOT/'results/extension/stage6'
local=ROOT/'data/derived/stage6'
old=ROOT/'results/extension/stage5'
loc5=ROOT/'data/derived/stage5'

def mapping(cells,name):
    p=sorted({k[0] for k in cells}); q=sorted({k[1] for k in cells})
    assert len(p)==len(q)==3
    best=max(itertools.permutations(p),key=lambda a:sum(cells.get((x,y),0) for x,y in zip(a,q)))
    matched=dict(zip(q,best))
    save(out/f'{name}_label_mapping.tsv',[dict(other_cluster=y,main_cluster=x,matched_n=cells.get((x,y),0)) for y,x in sorted(matched.items())])
    save(out/f'{name}_cluster_overlap.tsv',[dict(main_cluster=x,other_cluster=y,n=cells.get((x,y),0)) for x in p for y in q])
    return matched

def run():
    out.mkdir(parents=True,exist_ok=True); local.mkdir(parents=True,exist_ok=True)
    m={(int(r['TCGA_main']),int(r['TCGA_adapted'])):int(r['n']) for r in rows(old/'H2_TCGA_cluster_correspondence.tsv')}
    link=mapping(m,'TCGA_adapted')
    save(local/'GSE39582_adapted_labels_aligned.tsv',[dict(patient_id=r['patient_id'],cluster=link[int(r['cluster'])])
        for r in rows(loc5/'GSE39582_clusters.tsv')])
    x=pd.read_csv(loc5/'TCGA_wide.tsv',sep='\t')
    fields=pd.read_csv(loc5/'TCGA_technical_fields.tsv',sep='\t',dtype=str).fillna('')
    clin=pd.read_csv(loc5/'TCGA_clinical.tsv',sep='\t',usecols=['patient_id','age','stage','sex','center'])
    data=x.merge(fields,on='patient_id',validate='one_to_one').merge(clin,on='patient_id',validate='one_to_one').sort_values('patient_id')
    assert len(data)==624
    c=data[['stage','sex','center','plate','sequencing_center','project']].fillna('Unknown').astype(str)
    c['stage']=c.stage.str.upper().str.replace(r'^STAGE *','',regex=True).str.extract(r'^(IV|III|II|I)')[0].fillna('Unknown')
    check=[]
    for a,b in itertools.combinations(c.columns,2):
        tab=pd.crosstab(c[a],c[b]).to_numpy()
        n=tab.sum()
        den=min(tab.shape)-1
        expected=np.outer(tab.sum(1),tab.sum(0))/n
        effect=np.sqrt(((tab-expected)**2/expected).sum()/n/den) if den>0 else None
        check.append(dict(field_a=a,field_b=b,levels_a=tab.shape[0],levels_b=tab.shape[1],cramers_V=effect,
                          empty_cell_fraction=float((tab==0).mean())))
    save(out/'technical_confounding.tsv',check)
    freq=c.plate.value_counts()
    adequate=freq[(freq>=10)&(freq.index!='')].index
    plate=c.plate.where(c.plate.isin(adequate),'POOLED')
    med=float(data.age.median())
    age=(data.age.fillna(med)-med)/10
    xbio=np.column_stack([np.ones(len(data)),age,pd.get_dummies(c[['stage','sex','project']],drop_first=True,dtype=float)])
    batch=pd.get_dummies(plate,drop_first=True,dtype=float).to_numpy()
    design=np.column_stack([xbio,batch]); rank=np.linalg.matrix_rank(design)
    status=dict(n=len(data),plate_levels=int(freq.size),supported_plates=len(adequate),pool_n=int((plate=='POOLED').sum()),
                full_rank=int(rank),columns=design.shape[1],residual_df=int(len(data)-rank),age_median=med)
    if len(adequate)<2 or len(data)-rank<30 or rank!=design.shape[1]:
        status['status']='not_evaluable_confounded_or_insufficient'
        (out/'batch_lock.json').write_text(json.dumps(status,indent=2),encoding='utf8'); return
    expr=data[GENES].to_numpy()
    coef=np.linalg.lstsq(design,expr,rcond=None)[0]
    effect=batch@coef[xbio.shape[1]:,:]
    adjusted=expr-effect+effect.mean(axis=0)
    assert np.isfinite(adjusted).all()
    ratio=float(np.var(adjusted,axis=0).sum()/np.var(expr,axis=0).sum())
    status.update(variance_ratio=ratio,condition_number=float(np.linalg.cond(design)),
        scheme='plate >=10; pooled smaller plates; joint OLS preserves stage, age, sex and project; no OS',
        center_meaning='TCGA Tissue Source Site; not assumed to be sequencing center',
        sequencing_center_levels=int(c.sequencing_center.nunique()))
    import pyarrow as pa
    import pyarrow.parquet as pq
    result=pd.DataFrame(adjusted,columns=GENES); result.insert(0,'patient_id',data.patient_id.to_numpy())
    pq.write_table(pa.Table.from_pandas(result,preserve_index=False),local/'batch_adjusted.parquet')
    spark,_=configure_spark()
    try:
        frame=vectors(spark.read.parquet((local/'batch_adjusted.parquet').as_posix()),GENES)
        sc,pc,sl,tr,ev,var,ret=preprocess(frame,frame)
        mod,start=fit(tr,3,2019)
        prediction=labels(mod,ev)
        ref={r['patient_id']:int(r['cluster']) for r in rows(loc5/'TCGA_clusters.tsv')}
        cells=Counter((ref[i],prediction[i]) for i in ref)
        m=mapping(cells,'TCGA_batch_adjusted')
        nums=Counter(m[v] for v in prediction.values())
        silhouette=ClusteringEvaluator(featuresCol='features',metricName='silhouette',
                       distanceMeasure='squaredEuclidean').evaluate(mod.transform(ev))
        status.update(status='completed',ARI=adjusted_rand_score([ref[i] for i in ref],[prediction[i] for i in ref]),
            K=3,PC=ret,variance=float(sum(var[:ret])),silhouette=silhouette,counts=dict(nums),cost=mod.summary.trainingCost,
            fit_iterations=mod.summary.numIter,spark=spark.version,mode=spark.sparkContext.master,os_used=False)
        save(local/'TCGA_batch_clusters.tsv',[dict(patient_id=i,cluster=m[prediction[i]]) for i in sorted(ref)])
        (out/'batch_model.json').write_text(json.dumps(dict(feature_order=GENES,mean=list(sc.mean),sd=list(sc.std),
                 loadings=pc.pc.toArray().tolist(),centers=[list(z) for z in mod.clusterCenters()],retain=ret,
                 plate_levels=sorted(adequate.tolist()),label_mapping=m),indent=2),encoding='utf8')
    finally:
        spark.stop()
    (out/'batch_lock.json').write_text(json.dumps(status,indent=2),encoding='utf8')
    print(status,flush=True)

if __name__=='__main__':
    run()
