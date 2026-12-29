"""用 Spark SQL 独立计算 R3，并把样本、基因、表达及临床索引保存为 Parquet。"""
import argparse
import csv
import json
import os
import re
import sys
from collections import Counter
from time import perf_counter

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from pyspark.sql import SparkSession, functions as F

from download import ROOT, tsv
from stage2_prepare import read_tsv

PLAN = json.loads((ROOT / "scripts" / "stage2_plan.json").read_text(encoding="utf-8"))
COHORTS = tuple(PLAN["geo"]) + ("TCGA",)
KEYS = ("cohort", "feature_id")


def configure_spark():
    env = ROOT / "env"
    temp = env / "spark-temp"
    temp.mkdir(parents=True,exist_ok=True)
    java = sorted((env / "java").glob("*/bin/java.exe"))
    if java and not os.environ.get("JAVA_HOME"):
        os.environ["JAVA_HOME"] = str(java[-1].parent.parent)
    os.environ.update(TEMP=str(temp), TMP=str(temp), SPARK_LOCAL_IP="127.0.0.1",
                      PYSPARK_PYTHON=sys.executable)
    started = perf_counter()
    session = (SparkSession.builder.master("local[2]").appName("Chen2019-stage2")
               .config("spark.ui.enabled", "false")
               .config("spark.driver.memory", "3g")
               .config("spark.local.dir", str(temp))
               .config("spark.sql.shuffle.partitions", "8")
               .config("spark.sql.execution.arrow.maxRecordsPerBatch", "65536")
               .getOrCreate())
    session.sparkContext.setLogLevel("ERROR")
    assert session.range(3).count() == 3
    return session, perf_counter() - started


def load_tsv(spark, path):
    # Hadoop 在 Windows 接收未百分号编码的原生路径。
    return (spark.read.option("sep", "\t").option("header", "true")
            .option("quote", "\u0000").option("nullValue", "NA").csv(path.as_posix()))


def arrow_write(frame, path):
    # 本机没有 winutils。Spark 完成查询，PyArrow 在项目内保存 Spark Arrow 输出。
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(".parquet.part")
    table = frame.toArrow()
    pq.write_table(table, temp, compression="zstd")
    temp.replace(path)
    assert pq.ParquetFile(path).metadata.num_rows == table.num_rows
    return table


def unique(frame, keys):
    rows = frame.count()
    assert frame.select(*keys).distinct().count() == rows, keys
    assert not frame.where(any_null(keys)).take(1), keys
    return rows


def any_null(keys):
    predicate = F.lit(False)
    for key in keys:
        predicate = predicate | F.col(key).isNull() | (F.col(key).cast("string") == "")
    return predicate


def strict_direction(lfc, fdr, tested, thresholds):
    return (F.when(~tested, F.lit("untested"))
            .when((fdr < thresholds["fdr"]) & (lfc > thresholds["lfc"]), F.lit("up"))
            .when((fdr < thresholds["fdr"]) & (lfc < -thresholds["lfc"]), F.lit("down"))
            .otherwise(F.lit("not_DE")))


def harmonize_stats(spark, results, audit):
    frames = []
    for cohort in COHORTS:
        path = results / f"{cohort}_DE.tsv"
        raw = load_tsv(spark, path).select(
            "cohort", "feature_id", "gene_id", "symbol", "mapping_status",
            F.col("log2FC").cast("double").alias("log2FC"),
            F.col("p").cast("double").alias("p"), F.col("FDR").cast("double").alias("FDR"),
            F.col("tested").cast("int").alias("tested"), F.col("direction").alias("r_native_direction"))
        audit[f"{cohort}_statistics_rows"] = unique(raw, KEYS)
        assert not raw.where(F.col("cohort") != cohort).take(1)
        call = strict_direction(F.col("log2FC"), F.col("FDR"), F.col("tested")==1, PLAN["cutoffs"][cohort])
        frames.append(raw.withColumn("direction", call))
    merged = frames[0]
    for frame in frames[1:]:
        merged = merged.unionByName(frame)
    merged = merged.withColumn("canonical_symbol", F.upper(F.trim(F.coalesce(F.col("symbol"), F.lit("")))))
    base = (F.when(F.col("mapping_status") != "mapped", F.col("mapping_status"))
            .when(~F.col("canonical_symbol").rlike("^[A-Z0-9][A-Z0-9._-]*$"), "invalid_or_missing_symbol")
            .otherwise("accepted"))
    merged = merged.withColumn("base_status", base).cache()
    assert not merged.where(F.col("direction") != F.col("r_native_direction")).take(1)
    eligible = merged.where("base_status = 'accepted'")
    symbol_keys = ["cohort", "canonical_symbol"]
    duplicates = (eligible.groupBy(*symbol_keys).count().where("count > 1")
                  .select(*symbol_keys, F.lit(True).alias("duplicate_symbol")))
    conflicts = (eligible.where("cohort != 'TCGA'").groupBy("canonical_symbol")
                 .agg(F.countDistinct("gene_id").alias("n_ids")).where("n_ids > 1")
                 .select("canonical_symbol", F.lit(True).alias("conflicting_entrez")))
    duplicates_rows = unique(duplicates, symbol_keys)
    conflicts_rows = unique(conflicts, ["canonical_symbol"])
    status = (F.when(F.col("base_status") != "accepted", F.col("base_status"))
              .when(F.col("duplicate_symbol"), "duplicate_symbol_in_cohort")
              .when(F.col("conflicting_entrez"), "conflicting_GEO_entrez").otherwise("accepted"))
    index = (merged.join(F.broadcast(duplicates), symbol_keys, "left")
             .join(F.broadcast(conflicts), "canonical_symbol", "left")
             .withColumn("harmonization_status", status)
             .drop("base_status", "r_native_direction", "duplicate_symbol", "conflicting_entrez").cache())
    assert unique(index, KEYS) == sum(audit[f"{c}_statistics_rows"] for c in COHORTS)
    audit["duplicate_symbol_keys"] = duplicates_rows
    audit["conflicting_GEO_entrez_keys"] = conflicts_rows
    merged.unpersist()
    return index


def set_parity(spark, standard, expected_path, keys, diff_path):
    expected = load_tsv(spark, expected_path).select(*keys)
    expected_n = unique(expected, keys)
    actual = standard.select(*keys)
    actual_n = unique(actual, keys)
    only_spark = actual.join(expected, list(keys), "left_anti").withColumn("side", F.lit("Spark_only"))
    only_r = expected.join(actual, list(keys), "left_anti").withColumn("side", F.lit("R_only"))
    differences = only_spark.unionByName(only_r).toArrow().to_pylist()
    tsv(diff_path, differences, list(keys) + ["side"])
    counts = Counter(row["side"] for row in differences)
    result = dict(R=expected_n, PySpark=actual_n, R_only=counts["R_only"], Spark_only=counts["Spark_only"])
    assert not differences, f"R 与 PySpark 的差集非空：{diff_path}"
    return result


def intersection(spark, index, results, out, audit):
    accepted = index.where("harmonization_status = 'accepted'")
    unique(accepted, ["cohort", "canonical_symbol"])
    hit = (accepted.where("direction IN ('up','down')").groupBy("canonical_symbol", "direction")
           .agg(F.countDistinct("cohort").alias("cohorts"))
           .where(F.col("cohorts")==len(COHORTS)).select("canonical_symbol", "direction"))
    src = results / "intersection_R"
    audit["intersection_parity"] = set_parity(spark, hit, src / "common_all.tsv",
                                            ["canonical_symbol","direction"], out / "intersection_symmetric_difference.tsv")
    audit["harmonization_parity"] = set_parity(
        spark, index, src / "gene_index.tsv",
        ["cohort","feature_id","harmonization_status","direction"], out / "harmonization_symmetric_difference.tsv")
    accepted_compare = load_tsv(spark, src / "gene_index.tsv").where("harmonization_status = 'accepted'")
    audit["accepted_symbol_parity"] = accepted_symbols_parity(accepted, accepted_compare, out)
    rows = hit.orderBy("direction", "canonical_symbol").toArrow().to_pylist()
    for tag, subset in [("all", rows), ("up", [r for r in rows if r["direction"]=="up"]),
                        ("down", [r for r in rows if r["direction"]=="down"])]:
        tsv(out / f"common_{tag}.tsv", subset, ["canonical_symbol","direction"])
    audit["intersection_by_direction"] = dict(Counter(r["direction"] for r in rows))
    audit["mapping_status"] = [r.asDict() for r in index.groupBy("cohort","harmonization_status").count().collect()]


def accepted_symbols_parity(accepted, reference, out):
    # 这里的唯一键为队列和特征，比较值还包含规范基因符号。
    keys = ["cohort", "feature_id", "canonical_symbol"]
    current = accepted.select(*keys)
    prior = reference.select(*keys)
    current_n, prior_n = unique(current, KEYS), unique(prior, KEYS)
    diff = (current.join(prior, keys, "left_anti").withColumn("side", F.lit("Spark_only"))
            .unionByName(prior.join(current, keys, "left_anti").withColumn("side", F.lit("R_only"))))
    rows = diff.toArrow().to_pylist()
    tsv(out / "accepted_symbol_symmetric_difference.tsv", rows, keys + ["side"])
    assert not rows
    return dict(R=prior_n, PySpark=current_n, R_only=0, Spark_only=0)


def staged_vectors(source, cohort, temp):
    samples = read_tsv(source / (f"{cohort}_samples.tsv" if cohort!="TCGA" else "TCGA_libraries.tsv"))
    features = read_tsv(source / f"{cohort}_features.tsv")
    selected = [i for i,row in enumerate(samples) if row["include"]=="1"]
    assert selected and len({samples[i]["sample_id"] for i in selected}) == len(selected)
    if cohort == "TCGA":
        file_name, dtype, arrow_dtype = "TCGA_counts.i32", "<i4", pa.int32()
    else:
        file_name, dtype, arrow_dtype = f"{cohort}_gene_expression.f64", "<f8", pa.float64()
    path = source / file_name
    assert path.stat().st_size == len(features) * len(samples) * np.dtype(dtype).itemsize
    matrix = np.memmap(path, dtype=dtype, mode="r", shape=(len(features), len(samples)), order="F")
    temporary = temp / f"{cohort}_vectors.parquet"
    schema = pa.schema([("feature_ordinal", pa.int32()), ("feature_id", pa.string()),
                        ("values", pa.list_(arrow_dtype, len(selected)))])
    with pq.ParquetWriter(temporary, schema, compression="zstd") as writer:
        for start in range(0, len(features), 1024):
            stop = min(start+1024, len(features))
            flat = np.ascontiguousarray(matrix[start:stop, :][:, selected]).ravel()
            assert np.isfinite(flat).all()
            vectors = pa.FixedSizeListArray.from_arrays(pa.array(flat,type=arrow_dtype),len(selected))
            writer.write_table(pa.Table.from_arrays([
                pa.array(np.arange(start,stop,dtype=np.int32)),
                pa.array([row["feature_id"] for row in features[start:stop]]), vectors
            ], schema=schema))
    tsv(temp / f"{cohort}_ordinals.tsv", [
        {"sample_ordinal": j, "sample_id": samples[i]["sample_id"]} for j,i in enumerate(selected)
    ], ["sample_ordinal","sample_id"])
    return temporary, len(features), len(selected)


def integrate(spark, index, source, out, audit):
    meta = ROOT / "data" / "metadata"
    temp = source / "spark_staging"
    temp.mkdir(parents=True,exist_ok=True)
    samples = (load_tsv(spark, meta / "samples.tsv").where(F.col("include")=="1")
               .where(F.col("cohort").isin(*COHORTS)))
    clinical = load_tsv(spark, meta / "clinical.tsv").withColumnRenamed("cohort","clinical_project")
    audit["sample_rows"] = unique(samples, ["cohort","sample_id"])
    audit["clinical_rows"] = unique(clinical, ["patient_id"])
    clinical_match = clinical.select("patient_id","clinical_project","age","sex","stage","vital_status",
                                     "os_time_days","os_event","time_origin")
    tcga_samples = samples.where("cohort = 'TCGA'")
    tcga_index = tcga_samples.join(F.broadcast(clinical_match), "patient_id", "left")
    audit["TCGA_clinical_sample_join"] = {
        "left_rows": tcga_samples.count(), "output_rows": unique(tcga_index, ["cohort","sample_id"]),
        "unmatched": tcga_index.where(F.col("clinical_project").isNull()).count(),
        "project_mismatch": tcga_index.where(F.col("project")!=F.col("clinical_project")).count(),
    }
    j = audit["TCGA_clinical_sample_join"]
    assert j["left_rows"] == j["output_rows"] == 675 and j["unmatched"]==j["project_mismatch"]==0
    arrow_write(clinical, out / "clinical_index.parquet")
    arrow_write(tcga_index, out / "TCGA_sample_clinical_index.parquet")
    audit["expression"] = {}
    for cohort in COHORTS:
        start = perf_counter()
        directory = out / cohort
        cohort_samples = samples.where(F.col("cohort")==cohort)
        cohort_genes = index.where(F.col("cohort")==cohort)
        n_samples = arrow_write(cohort_samples, directory / "sample_index.parquet").num_rows
        n_genes = arrow_write(cohort_genes, directory / "gene_index.parquet").num_rows
        arrow_write(cohort_genes.select(*KEYS,"gene_id","symbol","canonical_symbol","log2FC","p","FDR",
                                       "tested","direction","harmonization_status"), directory / "DE.parquet")
        path, expected_genes, expected_samples = staged_vectors(source, cohort, temp)
        assert n_samples==expected_samples and n_genes==expected_genes
        vectors = spark.read.parquet(path.as_posix())
        ordinals = load_tsv(spark,temp / f"{cohort}_ordinals.tsv").withColumn(
            "sample_ordinal", F.col("sample_ordinal").cast("int"))
        assert unique(ordinals, ["sample_ordinal"])==n_samples and unique(ordinals, ["sample_id"])==n_samples
        sample_missing = ordinals.join(cohort_samples.select("sample_id"), "sample_id","left_anti").count()
        feature_missing = vectors.select("feature_id").join(cohort_genes.select("feature_id"), "feature_id","left_anti").count()
        assert unique(vectors, ["feature_id"])==n_genes and unique(vectors, ["feature_ordinal"])==n_genes
        invalid_lengths = vectors.where(F.size("values")!=n_samples).count()
        assert sample_missing==feature_missing==invalid_lengths==0
        subdir = directory / "expression"
        subdir.mkdir(exist_ok=True)
        unit = "unstranded_read_count" if cohort=="TCGA" else PLAN["geo"][cohort]["unit"]
        transform = "raw_unstranded" if cohort=="TCGA" else PLAN["geo"][cohort]["transform"]+";probe_median"
        written = 0
        # 分片消费 Spark Arrow，避免把四千多万表达值同时放入驱动内存。
        # 新目录通过索引显式列出当前分片，解析端可按文件名重建键。
        pieces = []
        for block, first in enumerate(range(0,n_genes,3072)):
            stop = min(first+3072,n_genes)
            selected = vectors.where((F.col("feature_ordinal")>=first)&(F.col("feature_ordinal")<stop))
            chunk = (selected.select("feature_id", F.posexplode("values").alias("sample_ordinal","value"))
                     .join(F.broadcast(ordinals),"sample_ordinal","left")
                     .select(F.lit(cohort).alias("cohort"),"sample_id","feature_id","value",
                             F.lit(unit).alias("unit"),F.lit(transform).alias("transform")))
            piece = subdir / f"part-{block:03d}.parquet"
            data = arrow_write(chunk, piece)
            assert data.num_rows==(stop-first)*n_samples and data["sample_id"].null_count==data["value"].null_count==0
            written += data.num_rows
            pieces.append({"file":piece.name,"rows":data.num_rows})
        assert written == n_genes*n_samples
        # 只清理本阶段生成且在当前分片清单之外的旧输出。
        names = {row["file"] for row in pieces}
        for piece in subdir.glob("part-*.parquet"):
            if piece.name not in names:
                piece.unlink()
        tsv(directory / "expression_files.tsv", pieces, ["file","rows"])
        audit["expression"][cohort] = dict(samples=n_samples, features=n_genes, rows=written,
                                            feature_unmatched=feature_missing, sample_unmatched=sample_missing,
                                            files=len(pieces), seconds=round(perf_counter()-start,3))
        print(cohort, audit["expression"][cohort], flush=True)


def main(run):
    results = ROOT / "results" / "replication" / run
    derived = ROOT / "data" / "derived" / run
    out = derived / "spark"
    output_tsv = results / "intersection_PySpark"
    output_tsv.mkdir(parents=True, exist_ok=True)
    spark, startup = configure_spark()
    start = perf_counter()
    audit = dict(spark=spark.version, master=spark.sparkContext.master, shuffle_partitions=8,
                 startup_seconds=round(startup,3), parquet_writer="Spark Arrow -> PyArrow (Windows without winutils)")
    try:
        # Spark 侧单独验证严格比较的边界及对比方向。
        test = spark.sql("SELECT * FROM VALUES (2.0D, .01D),(-2.0D,.01D),(1.0D,.01D),(2.0D,.05D) AS t(lfc,fdr)")
        calls = strict_direction(F.col("lfc"),F.col("fdr"),F.lit(True),PLAN["cutoffs"]["GSE32323"])
        assert [r[0] for r in test.select(calls).collect()] == ["up","down","not_DE","not_DE"]
        index = harmonize_stats(spark, results, audit)
        intersection(spark, index, results, output_tsv, audit)
        audit["intersection_seconds"] = round(perf_counter()-start,3)
        integrate(spark,index,derived/"input",out,audit)
        audit["total_work_seconds"] = round(perf_counter()-start,3)
        (output_tsv / "spark_audit.json").write_text(json.dumps(audit,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
        print("R 与 PySpark 的交集双向差集均为空", flush=True)
    finally:
        spark.stop()


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9_-]+",args.run):
        parser.error("非法运行名")
    main(args.run)
