"""独立核查 GEO 依赖配对、完全一致表达列与源端样本数量。"""
import csv,gzip,hashlib,json
from collections import Counter
from stage5_common import *

def run():
    with gzip.open(MATRIX,'rt',encoding='utf-8-sig',newline='') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'):break
            if line.startswith(('!Sample_title','!Sample_source_name_ch1','!Sample_characteristics_ch1\t"dependancy sample:')):
                r=next(csv.reader([line],delimiter='\t'))
                if r[0]=='!Sample_title': titles=r[1:]
                elif r[0]=='!Sample_source_name_ch1': sources=r[1:]
                else: deps=[x.partition(':')[2].strip() for x in r[1:]]
        t=next(csv.reader(f,delimiter='\t'))
        header=t[1:]
        f.seek(0)
        for line in f:
            if line.startswith('!series_matrix_table_begin'):break
        table=csv.reader(f,delimiter='\t')
        next(table)
        hashers=[hashlib.sha256() for _ in header]
        for row in table:
            if row==['!series_matrix_table_end']:break
            for h,n in zip(hashers,row[1:]):
                h.update((n+'\n').encode())
    a={n:i for i,n in enumerate(titles)}
    t_source=lambda i: 'tumor' if 'adenocarcinoma' in sources[i].lower() else 'non_tumor'
    dependency=Counter((t_source(i),t_source(a[x]) if x in a else 'unresolved')
                       for i,x in enumerate(deps) if x.lower() not in ('','na','n/a'))
    duplicate=Counter(h.hexdigest() for h in hashers)
    assert len(header)==585
    raw=OUT/'external_expression_audit.json'
    result=json.loads(raw.read_bytes())
    result['dependency_field']=[dict(source=k[0],target=k[1],n=v) for k,v in sorted(dependency.items())]
    result['exact_duplicate_expression_groups']=sum(n>1 for n in duplicate.values())
    result['exact_duplicate_expression_columns']=sum(n for n in duplicate.values() if n>1)
    raw.write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
    print(result)

if __name__=='__main__':
    run()
