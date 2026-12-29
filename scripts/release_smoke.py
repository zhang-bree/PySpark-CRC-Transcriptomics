# Verify the actual stage-2 R and Spark intersection implementation on synthetic rows.
import json
import os
from pathlib import Path
import subprocess
import sys
from stage2_spark import ROOT, COHORTS, PLAN, configure_spark, harmonize_stats, intersection, tsv

def main():
    run='synthetic_intersection'
    base=ROOT/'results/replication'/run
    base.mkdir(parents=True,exist_ok=False)
    spark_out=base/'intersection_PySpark'
    spark_out.mkdir()
    for i,cohort in enumerate(COHORTS):
        cuts=PLAN['cutoffs'][cohort]
        effect=float(cuts['lfc'])+1
        small=float(cuts['fdr'])/4
        specs=[('SYNUP','1',effect,small,'up'),('SYNDOWN','2',-effect,small,'down'),
               ('SYNEDGE','3',float(cuts['lfc']),small,'not_DE'),
               ('SYNREV','4',effect if i<3 else -effect,small,'up' if i<3 else 'down'),
               ('SYNDUP','5',effect,small,'up'),('SYNID',str(7 if i<2 else 8),effect,small,'up')]
        if i==1: specs.append(('SYNDUP','5',effect,small,'up'))
        rows=[dict(cohort=cohort,feature_id=str(j+1),gene_id=g,symbol=s,mapping_status='mapped',
                   log2FC=f,p=p,FDR=p,direction=d,tested=1) for j,(s,g,f,p,d) in enumerate(specs)]
        tsv(base/f'{cohort}_DE.tsv',rows,list(rows[0]))
    subprocess.run([sys.argv[1],'--vanilla',str(ROOT/'scripts/stage2_intersection.R'),str(ROOT),run],check=True,env={**os.environ,'CHEN_STAGE2_PRIMARY_ONLY':'1'})
    audit={}
    spark,_=configure_spark()
    try:
        index=harmonize_stats(spark,base,audit)
        intersection(spark,index,base,spark_out,audit)
    finally:
        spark.stop()
    assert audit['intersection_by_direction']=={'up':1,'down':1},audit
    assert audit['intersection_parity']['Spark_only']==audit['intersection_parity']['R_only']==0
    (ROOT/'logs'/'synthetic_intersection.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf8')
    print('Synthetic fixtures: up=1 down=1; both set differences empty.')

if __name__=='__main__':main()
