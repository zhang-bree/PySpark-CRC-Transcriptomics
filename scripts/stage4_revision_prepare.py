"""修正运行从版本化 Ensembl 锁定字典获取 TCGA 特征。"""
import json
from pathlib import Path
from stage3_sources import ROOT, rows, write

def prepare():
    from hashlib import sha256, file_digest
    root=ROOT
    out=root/'results/replication/stage4_revision'
    local=root/'data/derived/stage4_revision'
    out.mkdir(parents=True,exist_ok=True)
    local.mkdir(parents=True,exist_ok=True)
    old=root/'results/replication/stage4'
    old_hash=json.loads((old/'input_sha256.json').read_bytes())
    for name,digest in old_hash.items():
        with (root/name).open('rb') as f:
            assert file_digest(f,'sha256').hexdigest()==digest,name
    s2=root/'results/replication/stage2/intersection_R'
    c=rows(s2/'common_all.tsv')
    tcga=[r for r in rows(s2/'common_per_cohort_statistics.tsv') if r['cohort']=='TCGA']
    index={r['canonical_symbol']:r for r in tcga}
    assert len(c)==len(index)==len(tcga)==202
    features=rows(root/'data/derived/stage2/input/TCGA_features.tsv')
    stage1={r['ensembl_id']:r for r in rows(root/'data/metadata/mapping.tsv') if r['ensembl_id']}
    plan=json.loads((root/'scripts/stage4_plan.json').read_bytes())
    before={x['symbol']:x for x in rows(old/'expression_mapping.tsv')} if (old/'expression_mapping.tsv').is_file() else {}
    uni={x['symbol']:x for x in rows(old/'univariate_Cox.tsv')} if (old/'univariate_Cox.tsv').is_file() else {}
    all_genes=list(dict.fromkeys([*[x['canonical_symbol'] for x in c],*plan['fixed']]))
    result=[]
    for g in all_genes:
        if g in index:
            key=index[g]['feature_id']
            matches=[r for r in features if r['feature_id']==key]
            method='stage2_exact_versioned_Ensembl'
        else:
            matches=[r for r in features if r['feature_id'] in stage1 and
                     stage1[r['feature_id']]['symbol'].casefold()==g.casefold()]
            method='unique_stage1_annotation_Ensembl'
        assert len(matches)==1,(g,matches)
        hit=matches[0]
        result.append(dict(symbol=g,candidate=int(g in index),fixed9=int(g in plan['fixed']),
            feature_id=hit['feature_id'],original_symbol=hit['symbol'],method=method,
            previous_id=before[g]['feature_id'] if g in before else '',
            previous_cox_status=uni[g]['status'] if g in uni else 'not_a_candidate'))
    assert len({r['feature_id'] for r in result})==len(result)
    assert next(r for r in result if r['symbol']=='C2ORF88')['feature_id']=='ENSG00000187699.10'
    write(out/'gene_mapping_revision.tsv',result,list(result[0]))
    for name in ('clinical_OS.tsv','clinical_raw_audit.tsv'):
        origin=root/'data/derived/stage4'/name
        (local/name).write_bytes(origin.read_bytes())
        old_hash[origin.relative_to(root).as_posix()]=sha256(origin.read_bytes()).hexdigest()
    for name in ('data/metadata/mapping.tsv','scripts/stage4_plan.json','scripts/stage4_revision_plan.json'):
        old_hash[name]=sha256((root/name).read_bytes()).hexdigest()
    (out/'input_sha256.json').write_text(json.dumps(old_hash,ensure_ascii=False,indent=2),encoding='utf8')
    print(f'{len(result)} unique features: 202 candidates and 9 fixed genes')

if __name__=='__main__':
    prepare()
