"""只检查外部表达表及探针，不解析样本临床字段。"""
import gzip
import csv
import json
from hashlib import file_digest
from stage3_sources import ROOT, write
from qc import parse_annotation

def run():
    out=ROOT/'results/replication/stage4_revision'
    matrix=ROOT/'data/raw/external/GSE39582/GSE39582_series_matrix.txt.gz'
    platform=ROOT/'data/raw/GEO/platforms/GPL570.annot.gz'
    annotation,meta=parse_annotation(platform,'GPL570')
    present=set()
    processing=set()
    with gzip.open(matrix,'rt',encoding='utf-8-sig',newline='') as f:
        for line in f:
            if line.startswith('!Sample_data_processing'):
                processing.add(line.split('\t',2)[1].strip().strip('"'))
            if line.startswith('!series_matrix_table_begin'):
                break
        table=csv.reader(f,delimiter='\t')
        header=next(table)
        assert header[0]=='ID_REF'
        for record in table:
            if record==['!series_matrix_table_end']:
                break
            assert len(record)==len(header) and record[0] not in present
            present.add(record[0])
        else:
            raise ValueError('表达矩阵未完整读到结束标志')
        for _ in f:
            pass
    lock=json.loads((out/'model_lock_v2.json').read_bytes())
    audit=[]
    targets={g.casefold() for name in ('A','B') for g in lock['models'][name]['gene_order']}
    hits={target:[] for target in targets}
    for probe, row in annotation.items():
        label=row['symbol'].casefold()
        if label in hits and row['mapping_status']=='mapped' and probe in present:
            hits[label].append(probe)
    for name in ('A','B'):
        for g in lock['models'][name]['gene_order']:
            probes=sorted(hits[g.casefold()])
            audit.append(dict(model=name,gene=g,n_unambiguous_present=len(probes),
                                    probe_ids=';'.join(probes),covered=int(bool(probes))))
    write(out/'GSE39582_probe_coverage.tsv',audit,list(audit[0]))
    def digest(path):
        with path.open('rb') as fp: return file_digest(fp,'sha256').hexdigest()
    info=dict(platform=meta,matrix_rows=len(present),expression_columns=len(header)-1,
              platform_rows=len(annotation),processing=sorted(processing),
              matrix_sha256=digest(matrix),annotation_sha256=digest(platform))
    (out/'GSE39582_expression_metadata.json').write_text(json.dumps(info,ensure_ascii=False,indent=2),encoding='utf8')
    print(info)
    for name in ('A','B'):
        print(name,sum(r['covered'] for r in audit if r['model']==name))

if __name__=='__main__':
    run()
