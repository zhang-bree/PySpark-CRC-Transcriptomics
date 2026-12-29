"""第五阶段共享路径、输入锁定及无结局 TCGA 表达导出。"""
import json
from hashlib import file_digest
from stage3_sources import ROOT, rows, write

OUT=ROOT/'results/extension/stage5'
LOCAL=ROOT/'data/derived/stage5'
S4=ROOT/'results/replication/stage4_revision'
L4=ROOT/'data/derived/stage4_revision'
INP=ROOT/'data/derived/stage2/input'
S2=ROOT/'results/replication/stage2'
MATRIX=ROOT/'data/raw/external/GSE39582/GSE39582_series_matrix.txt.gz'
GPL=ROOT/'data/raw/GEO/platforms/GPL570.annot.gz'
PLAN=json.loads((ROOT/'scripts/stage5_plan.json').read_bytes())
LOCK=json.loads((S4/'model_lock_v2.json').read_bytes())
GENES=[r['canonical_symbol'] for r in rows(S2/'intersection_R/common_all.tsv')]
MAP={r['symbol']:r['feature_id'] for r in rows(S4/'gene_mapping_revision.tsv')}
ALL=list(dict.fromkeys(GENES+LOCK['models']['A']['gene_order']+LOCK['models']['B']['gene_order']))

def digest(path):
    with path.open('rb') as stream:
        return file_digest(stream,'sha256').hexdigest()

def save(path, records, fields=None):
    write(path, records, fields or list(records[0]))

def prepare():
    OUT.mkdir(parents=True,exist_ok=True)
    LOCAL.mkdir(parents=True,exist_ok=True)
    lock=LOCK['input_sha256']
    assert all(digest(ROOT/path)==value for path,value in lock.items())
    inputs=[MATRIX,GPL,S4/'model_lock_v2.json',S4/'gene_mapping_revision.tsv',L4/'R_OS_expression.tsv',
         INP/'TCGA_counts.i32',INP/'TCGA_libraries.tsv',INP/'TCGA_features.tsv',
         S2/'qc/TCGA_dedup_LRT_libraries.tsv',S2/'intersection_R/common_all.tsv', ROOT/'scripts/stage5_plan.json']
    (OUT/'input_sha256.json').write_text(json.dumps({p.relative_to(ROOT).as_posix():digest(p) for p in inputs},indent=2),encoding='utf8')
    print('Verified stage 4 lock and stage 5 input snapshots')

if __name__=='__main__':
    prepare()
