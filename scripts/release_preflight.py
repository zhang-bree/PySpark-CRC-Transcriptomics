# Public input checks and optional historical verification.
import argparse
import hashlib
from pathlib import Path
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parents[1]
REQUIRED={
    2: ['data/metadata/samples.tsv','data/metadata/tcga_file_qc.tsv','data/metadata/mapping.tsv'],
    3: ['results/replication/stage2/intersection_R/common_per_cohort_statistics.tsv',
        'results/replication/stage2/intersection_PySpark/common_all.tsv','data/derived/stage2/input/TCGA_counts.i32'],
    4: ['data/metadata/manifest.tsv','data/metadata/mapping.tsv','data/metadata/clinical.tsv',
        'data/raw/TCGA/stage1/TCGA-COAD/clinical_cases.json','data/raw/TCGA/stage1/TCGA-READ/clinical_cases.json',
        'data/derived/stage2/input/TCGA_counts.i32','data/derived/stage2/input/TCGA_features.tsv',
        'data/derived/stage2/input/TCGA_libraries.tsv','results/replication/stage2/qc/TCGA_dedup_LRT_libraries.tsv',
        'results/replication/stage2/intersection_R/common_per_cohort_statistics.tsv','scripts/stage4_plan.json',
        'scripts/stage4_revision_plan.json','results/replication/stage2/intersection_R/common_all.tsv'],
    5: ['results/replication/stage4_revision/model_lock_v2.json','data/derived/stage4_revision/R_OS_expression.tsv',
        'data/raw/external/GSE39582/GSE39582_series_matrix.txt.gz','data/raw/GEO/platforms/GPL570.annot.gz'],
    6: ['results/extension/stage5/cluster_lock.json','results/extension/stage5/H1_outcome_access_gate.json',
        'data/derived/stage5/GSE39582_clinical.tsv','data/derived/stage5/GSE39582_frozen_scores.tsv',
        'data/derived/stage4_revision/R_OS_expression.tsv'],
}
def directories():
    for rel in ('logs','reports','data/raw','data/metadata','data/derived','results/replication',
                'results/sensitivity','results/extension'):
        (ROOT/rel).mkdir(parents=True,exist_ok=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['init','check','history'])
    p.add_argument('--stage',type=int,choices=range(1,7),default=1)
    p.add_argument('--archive',type=Path)
    a=p.parse_args()
    directories()
    if a.mode=='check':
        missing=[x for x in REQUIRED.get(a.stage,[]) if not (ROOT/x).is_file()]
        if missing:
            p.exit(2,'Missing research inputs for stage '+str(a.stage)+':\n  '+'\n  '.join(missing)+'\n')
        print(f'Stage {a.stage} minimum input preflight passed (no historical archive required).')
    if a.mode=='history':
        if a.archive is None:p.error('Supply --archive for optional historical verification.')
        side=a.archive.with_suffix('.zip.sha256')
        if side.is_file():
            with a.archive.open('rb') as stream:
                if hashlib.file_digest(stream,'sha256').hexdigest()!=side.read_text(encoding='utf-8-sig').split()[0]:
                    p.error('Historical archive SHA-256 mismatch.')
        with ZipFile(a.archive) as archive:
            if archive.testzip() is not None:p.error('Historical archive CRC mismatch.')
            if 'SHA256SUMS.txt' in archive.namelist():
                for line in archive.read('SHA256SUMS.txt').decode('utf-8-sig').splitlines():
                    h,n=line.split('  ',1)
                    if hashlib.sha256(archive.read(n)).hexdigest()!=h:p.error('Historical member SHA-256 mismatch.')
        print('Historical archive checked (CRC plus any available checksum manifest).')
if __name__=='__main__':main()
