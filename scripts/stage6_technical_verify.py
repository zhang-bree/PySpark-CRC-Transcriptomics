"""补充不读 OS 的技术字段与年龄关系，存储输入与预测衍生审计。"""
from pathlib import Path
import numpy as np
import pandas as pd

from stage5_common import ROOT,save,rows,digest

out=ROOT/'results/extension/stage6'
l5=ROOT/'data/derived/stage5'
loc=ROOT/'data/derived/stage6'
def technical():
    a=pd.read_csv(l5/'TCGA_clinical.tsv',sep='\t',usecols=['patient_id','age','center','project'])
    b=pd.read_csv(l5/'TCGA_technical_fields.tsv',sep='\t',dtype=str)
    j=a.merge(b,on='patient_id',validate='one_to_one')
    output=[]
    for field in ('center','project','plate','sequencing_center'):
        z=j[['age',field]].dropna()
        groups=[d.age.to_numpy() for _,d in z.groupby(field)]
        overall=float(z.age.mean())
        ss=float(((z.age-overall)**2).sum())
        numerator=sum(len(g)*(float(np.mean(g))-overall)**2 for g in groups)
        output.append(dict(field=field,n=len(z),groups=len(groups),missing=len(j)-len(z),
            age_eta_squared=numerator/ss if ss else ''))
    save(out/'technical_age_confounding.tsv',output)
    clinical=pd.read_csv(l5/'TCGA_clinical.tsv',sep='\t').merge(b,on='patient_id',validate='one_to_one')
    summaries=[]
    for branch,path in [('original',l5/'TCGA_clusters.tsv'),('adjusted',loc/'TCGA_batch_clusters.tsv')]:
        if not path.exists():
            continue
        sample=clinical.merge(pd.read_csv(path,sep='\t'),on='patient_id',validate='one_to_one')
        for cl,grp in sample.groupby('cluster'):
            for field in ('age','stage','sex','project','site','T','N','M','center','plate','sequencing_center'):
                z=grp[field].dropna()
                if field=='age':
                    labels={f'median={z.median():.3f}; IQR={z.quantile(.25):.3f}-{z.quantile(.75):.3f}':len(z)}
                else:
                    labels=z.value_counts().to_dict() or {'unavailable':0}
                summaries.extend(dict(branch=branch,cluster=cl,field=field,level=k,n=v,total=len(grp),
                                     missing=len(grp)-len(z)) for k,v in labels.items())
    save(out/'batch_cluster_clinical_distribution.tsv',summaries)

if __name__=='__main__':
    technical()

