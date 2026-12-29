"""在登记外部 OS 前仅处理 GEO 表达、组织及用于去重的标识。"""
import csv,gzip,re
from collections import defaultdict,Counter
import numpy as np
from qc import parse_annotation
from stage5_common import *

def prepare():
    platform,meta=parse_annotation(GPL,'GPL570')
    stable=defaultdict(set)
    for r in rows(S2/'intersection_R/common_per_cohort_statistics.tsv'):
        if r['cohort']!='TCGA' and r['gene_id'].isdigit():
            stable[r['canonical_symbol']].add(r['gene_id'])
    sym={g.casefold():g for g in ALL}
    sources={}; titles={}; deps=[]; matrix_rows=0
    candidates=defaultdict(list)
    geneids=defaultdict(list)
    for g,ids in stable.items():
        if len(ids)==1:
            geneids[next(iter(ids))].append(g)
    for pid,r in platform.items():
        gs={sym[x.casefold()] for x in r['symbol'].split(';') if x.casefold() in sym}
        for ent in r['gene_id'].split(';'):
            gs.update(geneids[ent])
        for g in sorted(gs):
            reason=('ambiguous_GPL570' if r['mapping_status']!='mapped' or len(gs)>1 else
                    'Entrez_conflict' if len(stable[g])==1 and r['gene_id'] and r['gene_id'] not in stable[g] else '')
            candidates[pid].append(dict(gene=g,probe=pid,platform_symbol=r['symbol'],platform_entrez=r['gene_id'],
                      stage2_entrez=';'.join(sorted(stable[g])),rule='Entrez_confirmed' if r['gene_id'] in stable[g] else 'unique_symbol',
                      reason=reason))
    values=defaultdict(list); seen=set(); overlap=[]
    with gzip.open(MATRIX,'rt',encoding='utf-8-sig',newline='') as f:
        for line in f:
            key=line.split('\t',1)[0].strip()
            if key=='!series_matrix_table_begin': break
            if key in ('!Sample_title','!Sample_source_name_ch1','!Sample_geo_accession') or line.startswith('!Sample_characteristics_ch1\t"dependancy sample:'):
                vals=next(csv.reader([line],delimiter='\t'))[1:]
                if key=='!Sample_title': titles=vals
                elif key=='!Sample_source_name_ch1': sources=vals
                elif key=='!Sample_geo_accession': accessions=vals
                else: deps=[v.partition(':')[2].strip() for v in vals]
        tab=csv.reader(f,delimiter='\t')
        ids=next(tab)[1:]
        assert ids==accessions and len(ids)==len(set(ids))==len(titles)==len(sources)==585
        tumor=[i for i,x in enumerate(sources) if 'primary' in x.casefold() and 'adenocarcinoma' in x.casefold()]
        normal=[i for i,x in enumerate(sources) if 'non tumoral' in x.casefold()]
        assert len(tumor)==566 and len(normal)==19 and len({titles[i] for i in tumor})==566
        for v in tab:
            if v==['!series_matrix_table_end']: break
            probe=v[0]
            matrix_rows+=1
            assert len(v)==586
            if probe not in candidates: continue
            seen.add(probe)
            for r in candidates[probe]:
                if not r['reason']:
                    try: x=np.array([float(v[i+1]) for i in tumor])
                    except ValueError: x=np.array([np.nan])
                    if np.isfinite(x).all(): values[r['gene']].append(x)
                    else: r['reason']='probe_nonfinite_tumor_expression'
        else: raise ValueError('Missing matrix end marker')
        for _ in f: pass
    assert matrix_rows==54675
    audit=[r for p,rs in candidates.items() for r in rs]
    for r in audit:
        if r['probe'] not in seen and not r['reason']: r['reason']='not_in_matrix'
        if not r['reason']: r['reason']='included'
    save(OUT/'GSE39582_probe_mapping.tsv',sorted(audit,key=lambda r:(r['gene'],r['probe'])))
    agg={g:np.median(values[g],axis=0) for g in ALL if values[g]}
    cover=[dict(gene=g,candidate=int(g in GENES),in_A=int(g in LOCK['models']['A']['gene_order']),
             in_B=int(g in LOCK['models']['B']['gene_order']),probes=len(values[g]),
             constant=int(g in agg and np.ptp(agg[g])==0),status='available' if g in agg else 'unavailable') for g in ALL]
    save(OUT/'GSE39582_gene_coverage.tsv',cover)
    save(LOCAL/'GSE39582_expression.tsv',[dict(patient_id=titles[i],gsm=ids[i],**{g:x[j] for g,x in agg.items()})
                   for j,i in enumerate(tumor)])
    for cohort in ('TCGA','GSE32323','GSE74602','GSE113513'):
        subset=[r for r in rows(ROOT/'data/metadata/samples.tsv') if r['cohort']==cohort or (cohort=='TCGA' and r['cohort'].startswith('TCGA'))]
        samples={r['sample_id'].upper() for r in subset}
        patients={r['patient_id'].upper() for r in subset if r['patient_id']}
        overlap.append(dict(cohort=cohort,source_samples=len(samples),source_patients=len(patients),
            exact_GSM_or_sample_id=len(samples & {x.upper() for x in ids}),
            exact_patient_id=len(patients & {titles[i].upper() for i in tumor}),proof='public identifier comparison only'))
    save(OUT/'external_overlap_check.tsv',overlap)
    (OUT/'external_expression_audit.json').write_text(json.dumps(dict(platform=meta,rows=matrix_rows,columns=585,
        tumor=len(tumor),non_tumor=len(normal),unique_tumor_title=len({titles[i] for i in tumor}),
        dependency_field=dict(Counter(deps)),available_joint=sum(g in agg for g in GENES),
        clinical_outcomes_parsed=False),ensure_ascii=False,indent=2),encoding='utf8')
    print('External expression coverage:',sum(g in agg for g in GENES),'/202; fixed:', 
          [sum(g in agg for g in LOCK['models'][n]['gene_order']) for n in ('A','B')])

if __name__=='__main__':
    prepare()
