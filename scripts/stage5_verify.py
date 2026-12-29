"""核查 MLlib 导出参数可复算标签，保存公开汇总和技术字段映射。"""
import json
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from collections import Counter
from stage5_common import *

def run():
    p=pd.read_csv(LOCAL/'TCGA_wide.tsv',sep='\t')
    lock=json.loads((OUT/'cluster_lock.json').read_bytes())
    learn=json.loads((OUT/'MLlib_preprocessing_model.json').read_bytes())
    assert learn['feature_order']==GENES
    pcs=((p[GENES].to_numpy()-np.array(learn['scaler_mean']))/np.array(learn['scaler_std']))@np.array(learn['pca_loadings'])
    pcs=pcs[:,:learn['retain']]
    cand=pd.read_csv(LOCAL/'TCGA_candidate_clusters.tsv',sep='\t').set_index('patient_id').loc[p.patient_id]
    audit=[]
    for k in PLAN['K']:
        model=json.loads((OUT/f'MLlib_K{k}_model.json').read_bytes())
        centers=np.array(model['centers'])
        ds=((pcs[:,None,:]-centers[None,:,:])**2).sum(axis=2)
        estimated=ds.argmin(axis=1)
        assert (estimated==cand[f'K{k}'].to_numpy()).all()
        err=abs(ds.min(axis=1).sum()-model['trained_cost'])
        assert err<1e-6
        audit.append(dict(K=k,n=len(p),label_mismatches=0,training_cost_delta=err))
    save(OUT/'MLlib_roundtrip.tsv',audit)
    parquet=[]
    for name in ('TCGA_long.parquet','TCGA_wide.parquet'):
        f=LOCAL/name
        meta=pq.ParquetFile(f).metadata
        parquet.append(dict(file=name,rows=meta.num_rows,columns=meta.num_columns,bytes=f.stat().st_size,sha256=digest(f)))
    save(OUT/'Spark_parquet_metadata.tsv',parquet)
    if lock['K'] is not None:
        label={r['patient_id']:r['cluster'] for r in rows(LOCAL/'TCGA_clusters.tsv')}
        c=Counter((label[r.patient_id],r.project) for r in p.itertuples())
        save(OUT/'TCGA_cluster_origin.tsv',[dict(cluster=k[0],project=k[1],n=v) for k,v in sorted(c.items())])
    ids={r['patient_id']:r['file_id'] for r in rows(INP/'TCGA_libraries.tsv') if r['include']=='1' and r['tissue']=='tumor'}
    file_meta={}
    for h in ('COAD','READ'):
        doc=json.loads((ROOT/f'data/raw/TCGA/stage1/TCGA-{h}/files.json').read_bytes())
        for hit in doc['data']['hits']:
            if (fid:=hit.get('file_id') or hit.get('id')): file_meta[fid]=hit
    tech=[]
    for k,fid in ids.items():
        assoc=file_meta.get(fid,{}).get('associated_entities',[])
        aliquot={e.get('entity_submitter_id','') for e in assoc if e.get('entity_type')=='aliquot'}
        tokens={x.split('-')[5] for x in aliquot if len(x.split('-'))>=7}
        center={x.split('-')[6] for x in aliquot if len(x.split('-'))>=7}
        tech.append(dict(patient_id=k,plate=next(iter(tokens)) if len(tokens)==1 else '',
                         sequencing_center=next(iter(center)) if len(center)==1 else ''))
    save(LOCAL/'TCGA_technical_fields.tsv',tech)
    save(OUT/'TCGA_technical_availability.tsv',[dict(field=k,nonmissing=sum(bool(r[k]) for r in tech),n=len(tech))
         for k in ('plate','sequencing_center')])
    print(audit,parquet)

if __name__=='__main__':
    run()
