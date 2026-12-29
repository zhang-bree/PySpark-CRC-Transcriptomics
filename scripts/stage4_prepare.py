"""冻结输入并从 GDC 原始病例独立重建 OS，保留本地病例审计。"""
import json
from collections import Counter
from pathlib import Path
from zipfile import ZipFile
from stage3_sources import ROOT, rows, write

out=ROOT/'results/replication/stage4'
local=ROOT/'data/derived/stage4'
s2=ROOT/'results/replication/stage2'
inp=ROOT/'data/derived/stage2/input'
plan=json.loads((ROOT/'scripts/stage4_plan.json').read_bytes())
def save(path, records):
    write(path, records, list(records[0]))
def lock():
    from hashlib import sha256,file_digest
    def digest(p):
        with p.open('rb') as f:
            return file_digest(f,'sha256').hexdigest()
    audited={}
    m={r['local_path'].replace('\\','/'):r['sha256'] for r in rows(ROOT/'data/metadata/manifest.tsv')}
    files=[inp/n for n in ('TCGA_counts.i32','TCGA_features.tsv','TCGA_libraries.tsv')]
    files += [ROOT/'data/metadata/clinical.tsv',s2/'qc/TCGA_dedup_LRT_libraries.tsv']
    for cohort in ('COAD','READ'):
        files.append(ROOT/f'data/raw/TCGA/stage1/TCGA-{cohort}/clinical_cases.json')
    unique=list(dict.fromkeys(files))
    for p in unique:
        key=p.relative_to(ROOT).as_posix()
        value=digest(p)
        if m.get(key):
            assert value==m[key],key
        audited[key]=value
    (out/'input_sha256.json').write_text(json.dumps(audited,ensure_ascii=False,indent=2),encoding='utf8')

def prepare():
    out.mkdir(parents=True,exist_ok=True)
    local.mkdir(parents=True,exist_ok=True)
    lock()
    cases={}
    for project in ('TCGA-COAD','TCGA-READ'):
        p=ROOT/f'data/raw/TCGA/stage1/{project}/clinical_cases.json'
        hits=json.loads(p.read_bytes())['data']['hits']
        for c in hits:
            k=c['submitter_id'].strip().upper()
            assert k not in cases
            cases[k]=(project,c)
    clinical={r['patient_id']:r for r in rows(ROOT/'data/metadata/clinical.tsv')}
    cohort=[]
    raw=[]
    for r in rows(inp/'TCGA_libraries.tsv'):
        if (r['tissue'],r['include'])!=('tumor','1'):
            continue
        k=r['patient_id'].upper()
        assert r['sample_id'].upper().startswith(k+'-01')
        project,c=cases[k]
        assert project==r['project']
        d=c.get('demographic') or {}
        dx=c.get('diagnoses') or []
        primary=[x for x in dx if x.get('diagnosis_is_primary_disease') is True] or dx
        diag=primary[0] if len(primary)==1 else {}
        origin=diag.get('days_to_diagnosis')
        vital=d.get('vital_status','').lower()
        death=d.get('days_to_death')
        confirmed=diag.get('days_to_last_follow_up')
        fu=[f.get('days_to_follow_up') for f in c.get('follow_ups',[])]
        observed=[x for x in [confirmed,*fu] if isinstance(x,(int,float))]
        last=max([x for x in observed if x>=0],default=None)
        raw.append(dict(patient_id=k,project=project,origin=origin,vital=vital,death=death,last=last,
                        diagnosis_last=confirmed,followup_zero=observed.count(0),followup_negative=sum(x<0 for x in observed)))
        reason=''
        t=e=None
        if origin!=0: reason='uncertain_origin'
        elif vital=='dead':
            if death is None: reason='missing_death_time'
            elif death<=0: reason='nonpositive_death_time'
            elif last is not None and last>death: reason='followup_after_death'
            else: t,e=death,1
        elif vital=='alive':
            if death is not None: reason='death_field_in_alive_case'
            elif last is None: reason='missing_followup'
            elif last<=0: reason='nonpositive_followup'
            else: t,e=last,0
        else: reason='unresolved_vital_status'
        old=clinical[k]
        cohort.append(dict(patient_id=k,project=project,file_id=r['file_id'],OS_time=t,OS_event=e,
                           reason=reason,stage1_valid=int(bool(old['os_time_days'])),
                           stage1_agree=int((t is None and not old['os_time_days']) or
                           (t is not None and old['os_time_days'] and t==float(old['os_time_days']) and e==int(old['os_event'])))))
    assert len(cohort)==len({r['patient_id'] for r in cohort})==624
    save(local/'clinical_raw_audit.tsv',raw)
    save(local/'clinical_OS.tsv',cohort)
    summary=[]
    for project in ('TCGA-COAD','TCGA-READ','all'):
        a=[r for r in cohort if r['project']==project or project=='all']
        valid=[r for r in a if not r['reason']]
        summary.append(dict(project=project,primary=len(a),stage1_valid=sum(r['stage1_valid'] for r in a),
            stage1_disagree=sum(not r['stage1_agree'] for r in a),valid=len(valid),deaths=sum(r['OS_event'] for r in valid),
            censored=sum(r['OS_event']==0 for r in valid),**{f'risk_{t}':sum(r['OS_time']>=t for r in valid) for t in plan['times']}))
    save(out/'cohort_flow.tsv',summary)
    save(out/'exclusion_counts.tsv',[dict(project=k[0],reason=k[1],n=n) for k,n in
          sorted(Counter((r['project'],r['reason'] or 'included') for r in cohort).items())])
    print(summary)

if __name__=='__main__':
    prepare()
