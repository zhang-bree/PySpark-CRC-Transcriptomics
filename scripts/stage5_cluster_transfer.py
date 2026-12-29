"""用 TCGA 拟合秩适配分型并冻结后预测 GSE39582。"""
import json
import numpy as np
import pandas as pd
from statistics import NormalDist
from collections import Counter
from stage5_cluster import configure_spark,disk,vectors,preprocess,fit,labels,adjusted_rand_score
from stage5_common import *

def ranks(df, genes):
    p=(df[genes].rank(method='average')-.5)/len(df)
    m=np.asarray([[NormalDist().inv_cdf(t) for t in r] for r in p.to_numpy()])
    assert np.isfinite(m).all()
    return m

def run():
    l=json.loads((OUT/'cluster_lock.json').read_bytes())
    if l['K'] is None:
        status=dict(status='no_eligible_stable_TCGA_K',K=None,clinical_read=False)
        (OUT/'H2_transfer_lock.json').write_text(json.dumps(status,indent=2),encoding='utf8')
        print(status)
        return
    a=pd.read_csv(LOCAL/'TCGA_wide.tsv',sep='\t').sort_values('patient_id')
    b=pd.read_csv(LOCAL/'GSE39582_expression.tsv',sep='\t').sort_values('patient_id')
    candidates=[g for g in GENES if g in b]
    shared=[g for g in candidates if a[g].nunique()>1 and b[g].nunique()>1 and a[g].notna().all() and b[g].notna().all()]
    save(OUT/'H2_transfer_feature_audit.tsv',[dict(gene=g,eligible=int(g in shared),
        reason='included' if g in shared else 'unmapped' if not g in candidates else 'constant_or_missing') for g in GENES])
    if len(shared)/len(GENES)<PLAN['external_coverage_min']:
        status=dict(status='insufficient_overlap',n=len(shared),K=l['K'],clinical_read=False)
        (OUT/'H2_transfer_lock.json').write_text(json.dumps(status,indent=2),encoding='utf8')
        print(status)
        return
    spark,_=configure_spark()
    try:
        def frame(df,name):
            x=ranks(df,shared)
            return vectors(disk(spark,name,[(id,*z) for id,z in zip(df.patient_id.tolist(),x.tolist())],
                     ['patient_id',*shared]),shared)
        x=frame(a,'TCGA_rank_cluster_input')
        y=frame(b,'external_rank_cluster_input')
        sc,pc,sl,tr,ev,var,ret=preprocess(x,y)
        m,start=fit(tr,l['K'],PLAN['seed'])
        ra=labels(m,tr)
        rb=labels(m,ev)
        ref={r['patient_id']:int(r['cluster']) for r in rows(LOCAL/'TCGA_clusters.tsv')}
        assert set(ra)==set(ref)
        ari=adjusted_rand_score([ref[k] for k in ra],[ra[k] for k in ra])
        cross=Counter((ref[k],ra[k]) for k in ra)
        save(OUT/'H2_TCGA_cluster_correspondence.tsv',[dict(TCGA_main=p[0],TCGA_adapted=p[1],n=n) for p,n in sorted(cross.items())])
        lock=dict(status='exploratory' if ari<PLAN['transfer_ARI_threshold'] else 'concordant_adaptation',
             ARI=ari,K=l['K'],features=shared,n_TCGA=len(ra),n_external=len(rb),seed=PLAN['seed'],PC=ret,
             variance=var.tolist(),training_cost=m.summary.trainingCost,iterations=m.summary.numIter,
             scales=list(sc.std),means=list(sc.mean),loadings=pc.pc.toArray().tolist(),
             centers=[list(z) for z in m.clusterCenters()],clinical_read=False)
        (OUT/'H2_transfer_lock.json').write_text(json.dumps(lock,indent=2),encoding='utf8')
        save(LOCAL/'GSE39582_clusters.tsv',[dict(patient_id=k,cluster=v) for k,v in sorted(rb.items())])
        save(OUT/'H2_external_cluster_sizes.tsv',[dict(cluster=k,n=n,fraction=n/len(rb)) for k,n in sorted(Counter(rb.values()).items())])
        print({k:v for k,v in lock.items() if k not in ('loadings','features','scales','means','centers')},flush=True)
    finally:
        spark.stop()

if __name__=='__main__':
    run()
