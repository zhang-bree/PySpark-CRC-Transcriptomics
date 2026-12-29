"""只有在 TCGA 迁移模型及全部外部评分冻结后，才解析外部结局。"""
import csv,gzip,json,math
from collections import Counter
from statistics import median
from stage5_common import *

def clean(x):
    x=x.strip()
    return '' if x.lower() in {'na','n/a','null','none','not available','not reported','unknown','--','[not available]'} else x

def numeric(s):
    try:
        x=float(s)
        return x if math.isfinite(x) else None
    except (TypeError,ValueError): return None

def audit():
    model=OUT/'H1_transfer_model_lock.json'
    scores=LOCAL/'GSE39582_frozen_scores.tsv'
    assert model.is_file() and scores.is_file()
    endpoint_file=OUT/'GSE39582_endpoint_evidence.json'
    evidence=json.loads(endpoint_file.read_bytes())
    freeze=dict(model_sha256=digest(model),score_sha256=digest(scores),
        clinical_access='After the H1 TCGA-only lock and label-free external score files existed',
        confirmed_OS=evidence['confirmed_OS'])
    (OUT/'H1_outcome_access_gate.json').write_text(json.dumps(freeze,indent=2),encoding='utf8')
    chars={}
    with gzip.open(MATRIX,'rt',encoding='utf-8-sig',newline='') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'): break
            if line.startswith(('!Sample_characteristics_ch1','!Sample_title','!Sample_source_name_ch1','!Sample_geo_accession')):
                a=next(csv.reader([line],delimiter='\t'))
                if a[0]=='!Sample_title': ids=a[1:]
                elif a[0]=='!Sample_source_name_ch1': tissues=a[1:]
                elif a[0]=='!Sample_geo_accession': gsm=a[1:]
                else:
                    k=a[1].partition(':')[0].strip()
                    assert k not in chars,k
                    chars[k]=[clean(x.partition(':')[2]) for x in a[1:]]
    case=[]
    for i,patient in enumerate(ids):
        if 'adenocarcinoma' not in tissues[i].lower(): continue
        z={k:v[i] for k,v in chars.items()}
        t=numeric(z['os.delay (months)'])
        e=z['os.event']
        issues=[]
        if t is None: issues.append('OS_time_missing')
        elif t<=0: issues.append('OS_time_nonpositive')
        if e not in ('0','1'): issues.append('OS_event_missing_or_invalid')
        rfs=numeric(z['rfs.delay'])
        flags=[]
        if rfs is not None and t is not None and rfs>t: flags.append('RFS_delay_exceeds_OS_delay_check_definitions')
        if numeric(z['age.at.diagnosis (year)']) is None: flags.append('age_missing')
        if not evidence['confirmed_OS']: issues.append('OS_origin_not_verified')
        case.append(dict(patient_id=patient,gsm=gsm[i],project='GSE39582',age=z['age.at.diagnosis (year)'],
           sex=z['Sex'],stage=z['tnm.stage'],T=z['tnm.t'],N=z['tnm.n'],M=z['tnm.m'],site=z['tumor.location'],
           MMR=z['mmr.status'],CIMP=z['cimp.status'],CIN=z['cin.status'],BRAF=z['braf.mutation'],
           KRAS=z['kras.mutation'],TP53=z['tp53.mutation'],treatment=z['chemotherapy.adjuvant'],
           batch=z['dataset'],extraction=z['rna.extraction.method'],OS_source_months=t,OS_source_event=e,
           RFS_event=z['rfs.event'],RFS_delay=z['rfs.delay'],
           OS_time=t*PLAN['days_per_month'] if not issues else None,OS_event=e if not issues else None,
           OS_reason=';'.join(issues),flags=';'.join(flags)))
    assert len(case)==len({r['patient_id'] for r in case})==566
    assert {r['patient_id'] for r in rows(scores)}=={r['patient_id'] for r in case}
    save(LOCAL/'GSE39582_clinical.tsv',case)
    tc=[]
    bycase={}
    for project in ('TCGA-COAD','TCGA-READ'):
        data=json.loads((ROOT/f'data/raw/TCGA/stage1/{project}/clinical_cases.json').read_bytes())
        bycase.update({c['submitter_id']:c for c in data['data']['hits']})
    clinical={r['patient_id']:r for r in rows(ROOT/'data/metadata/clinical.tsv')}
    for os in rows(L4/'clinical_OS.tsv'):
        k=os['patient_id']; r=clinical[k]; raw=bycase[k]
        dg=raw.get('diagnoses',[])
        primary=[d for d in dg if d.get('diagnosis_is_primary_disease') is True] or dg
        d=primary[0] if len(primary)==1 else {}
        tc.append(dict(patient_id=k,project=os['project'],age=r['age'],sex=r['sex'],stage=r['stage'],
                     T=d.get('ajcc_pathologic_t'),N=d.get('ajcc_pathologic_n'),M=d.get('ajcc_pathologic_m'),
                     site=r['site'],MMR='',center=k.split('-')[1],OS_time=os['OS_time'],OS_event=os['OS_event']))
    save(LOCAL/'TCGA_clinical.tsv',tc)
    summary=[]
    fields=('age','sex','stage','T','N','M','site','MMR','CIMP','CIN','BRAF','KRAS','TP53','treatment','batch','extraction','center','project')
    for cohort,data in (('TCGA',tc),('GSE39582',case)):
        valid=[r for r in data if r['OS_time'] not in (None,'')]
        main=dict(n=len(data),valid_OS=len(valid),deaths=sum(str(r['OS_event'])=='1' for r in valid),
               censored=sum(str(r['OS_event'])=='0' for r in valid),**{f'risk_{t}':sum(float(r['OS_time'])>=t for r in valid) for t in PLAN['times']})
        for name,value in main.items():
            summary.append(dict(cohort=cohort,variable=name,level='',n=value,missing=''))
        for k in fields:
            values=[clean(str(r[k])) for r in data if k in r and r[k] is not None and clean(str(r[k]))]
            if not any(k in r for r in data): continue
            if k=='age':
                age=[float(v) for v in values if numeric(v) is not None]
                summary.append(dict(cohort=cohort,variable=k,level=f'median={median(age):.2f}',n=len(age),missing=len(data)-len(age)))
            else:
                summary.extend(dict(cohort=cohort,variable=k,level=z,n=n,missing=len(data)-len(values))
                     for z,n in sorted(Counter(values).items()))
                if not values: summary.append(dict(cohort=cohort,variable=k,level='unavailable',n=0,missing=len(data)))
    save(OUT/'cohort_characteristics.tsv',summary)
    faults=Counter(r['OS_reason'] or 'included' for r in case)
    flags=Counter(flag for r in case for flag in r['flags'].split(';') if flag)
    observed=Counter((r['OS_source_event'] or 'missing') for r in case)
    save(OUT/'GSE39582_outcome_audit.tsv',[dict(category=c,reason=k,n=n) for c,v in
         [('decision',faults),('record_flag',flags),('raw_event_code',observed)] for k,n in sorted(v.items())])
    print(freeze,main,faults)

if __name__=='__main__':
    audit()
