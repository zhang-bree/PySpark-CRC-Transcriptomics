"""计算 Spark 患者关联、表达长宽转换及固定模型分数。"""
import math
from functools import reduce
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from pyspark.sql import functions as F, Window
from stage2_spark import configure_spark, arrow_write
from stage4_prepare import inp, s2, plan, rows
from stage4_revision_prepare import ROOT
local=ROOT/"data/derived/stage4_revision"
out=ROOT/"results/replication/stage4_revision"
from stage3_sources import write

def disk_frame(spark, name, records, columns):
    path=local/f"{name}.parquet"
    pq.write_table(pa.Table.from_pylist([dict(zip(columns,r)) for r in records]),path)
    return spark.read.parquet(path.as_posix())

def run():
    spark,_=configure_spark()
    try:
        libs=rows(inp/'TCGA_libraries.tsv')
        features=rows(inp/'TCGA_features.tsv')
        norms={r['file_id']:float(r['effective_library']) for r in rows(s2/'qc/TCGA_dedup_LRT_libraries.tsv')}
        names=list(dict.fromkeys([*plan['fixed'],*[x['canonical_symbol'] for x in rows(s2/'intersection_R/common_all.tsv')]]))
        lookup={r['symbol']:r['feature_id'] for r in rows(out/'gene_mapping_revision.tsv')}
        byname={g:[i for i,r in enumerate(features) if r['feature_id']==lookup[g]] for g in names}
        assert all(len(v)==1 for v in byname.values())
        available=[g for g in names if len(byname[g])==1]
        idx=[i for i,r in enumerate(libs) if r['include']=='1']
        x=np.memmap(inp/'TCGA_counts.i32',mode='r',dtype='<i4',shape=(len(libs),len(features)))
        frame=disk_frame(spark,"spark_input_counts",[(libs[i]['patient_id'],libs[i]['project'],libs[i]['sample_id'],libs[i]['file_id'],
                                     libs[i]['tissue'],norms[libs[i]['file_id']],
                                     [int(x[i,byname[g][0]]) for g in available]) for i in idx],
                        ["patient_id","project","sample_id","file_id","tissue","size","counts"])
        mean_size=frame.agg(F.avg('size')).first()[0]
        unique=(frame.where("tissue='tumor' AND substring(sample_id,14,2)='01'")
                .withColumn('rank',F.row_number().over(Window.partitionBy('patient_id').orderBy('sample_id','file_id')))
                .where('rank=1').drop('rank'))
        clinical=rows(local/'clinical_raw_audit.tsv')
        num=lambda v: float(v) if v else None
        c=disk_frame(spark,"spark_input_clinical",[(r['patient_id'],r['project'],num(r['origin']),r['vital'],num(r['death']),num(r['last']))
             for r in clinical],["patient_id","project","origin","vital","death","last"])
        dead=(F.col('vital')=='dead') & (F.col('death')>0) & (F.col('last').isNull() | (F.col('last')<=F.col('death')))
        living=(F.col('vital')=='alive') & F.col('death').isNull() & (F.col('last')>0)
        joined=(unique.join(c,['patient_id','project'],'left')
                  .withColumn('OS_event',F.when(F.col('origin')==0,F.when(dead,1).when(living,0)))
                  .withColumn('OS_time',F.when(F.col('OS_event')==1,F.col('death')).when(F.col('OS_event')==0,F.col('last'))))
        totals=joined.agg(F.count('*').alias('primary'),F.countDistinct('patient_id').alias('unique_patients'),
                            F.count('OS_event').alias('valid'),F.sum(F.col('OS_event').isNull().cast('int')).alias('excluded')).first().asDict()
        assert totals['primary']==totals['unique_patients']==624
        cols=['patient_id','OS_time','OS_event']
        long=(joined.where('OS_event is not null').select(*cols,'size',F.posexplode('counts').alias('pos','count'))
            .withColumn('symbol',F.element_at(F.array(*[F.lit(g) for g in available]),F.col('pos')+1))
            .withColumn('value',F.log2((F.col('count')+F.col('size')/mean_size)/(F.col('size')+2*F.col('size')/mean_size)*1e6))
            .select(*cols,'symbol','value'))
        wide=long.groupBy(*cols).pivot('symbol',available).agg(F.first('value'))
        score=reduce(lambda a,b:a+b,[F.col(g)*F.lit(beta) for g,beta in plan['fixed'].items()])
        table=arrow_write(wide.withColumn('score',score),local/'spark_OS_expression.parquet')
        arrow_write(long,local/'spark_OS_expression_long.parquet')
        ref={r['patient_id']:r for r in rows(local/'R_OS_expression.tsv')}
        rscore={r['patient_id']:float(r['score']) for r in rows(local/'A_patient_score.tsv')}
        other={r['patient_id']:r for r in table.to_pylist()}
        assert len(other)==table.num_rows
        mismatch=[]
        max_expr=max_score=0.
        for k in sorted(set(ref)|set(other)):
            if k not in ref or k not in other:
                mismatch.append(dict(patient=k,field='patient_set',delta=''))
                continue
            for g in ['OS_time','OS_event',*available,'score']:
                a=rscore[k] if g=='score' else float(ref[k][g])
                dif=abs(a-other[k][g])
                if g=='score': max_score=max(max_score,dif)
                elif g in available: max_expr=max(max_expr,dif)
                if dif>(0 if g.startswith('OS_') else plan['tolerance']):
                    mismatch.append(dict(patient=k,field=g,delta=dif))
        write(local/'spark_mismatches_private.tsv',mismatch,['patient','field','delta'])
        totals.update(spark=spark.version,tolerance=plan['tolerance'],max_expression_delta=max_expr,
            max_score_delta=max_score,mismatches=len(mismatch),expression_genes=len(available))
        write(out/'Spark_consistency.tsv',[totals],list(totals))
        print(totals)
        assert not mismatch
    finally:
        spark.stop()
if __name__=='__main__':
    run()

