"""从阶段一的原始 STAR 文件建立 R 可读取的列优先整数矩阵。"""
import argparse
import csv
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import perf_counter

import numpy as np
import pyarrow as pa
import pyarrow.csv as pacsv

from download import ROOT, tsv


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def read_counts(path):
    data = pacsv.read_csv(
        path,
        read_options=pacsv.ReadOptions(skip_rows=1, use_threads=False),
        parse_options=pacsv.ParseOptions(delimiter="\t"),
        convert_options=pacsv.ConvertOptions(
            include_columns=["gene_id", "unstranded"],
            column_types={"gene_id": pa.string(), "unstranded": pa.int32()},
        ),
    )
    ids = data["gene_id"].combine_chunks()
    counts = data["unstranded"].combine_chunks()
    assert ids[:4].to_pylist() == ["N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"], path
    assert counts.null_count == 0, path
    values = np.asarray(counts[4:].to_numpy(), dtype="<i4")
    assert values.min() >= 0 and values.sum(dtype=np.int64) > 0, path
    return ids[4:], values


def prepare(run):
    started = perf_counter()
    meta = ROOT / "data" / "metadata"
    out = ROOT / "data" / "derived" / run / "input"
    out.mkdir(parents=True, exist_ok=True)
    audit = read_tsv(meta / "tcga_file_qc.tsv")
    rows = sorted(
        (row for row in audit if row["tissue"] in {"normal", "tumor"}),
        key=lambda row: (row["project"], row["sample_id"], row["file_id"]),
    )
    assert len({row["file_id"] for row in rows}) == len(rows)
    assert Counter(row["tissue"] for row in rows) == {"tumor": 647, "normal": 51}
    assert Counter(row["tissue"] for row in rows if row["include"] == "1") == {"tumor": 624, "normal": 51}
    assert all(row["exists"] == "True" and row["count_total"] for row in rows)
    selected = [row for row in rows if row["include"] == "1"]
    assert len({(row["patient_id"], row["tissue"]) for row in selected}) == len(selected)
    mapping = {
        row["ensembl_id"]: row for row in read_tsv(meta / "mapping.tsv") if row["platform"] == "RNA-seq"
    }
    features = None
    temp = out / "TCGA_counts.i32.part"
    with temp.open("wb") as stream, ThreadPoolExecutor(max_workers=4) as pool:
        for row, (ids, values) in zip(rows, pool.map(read_counts, [ROOT / row["local_path"] for row in rows])):
            if features is None:
                features = ids
                names = features.to_pylist()
                assert len(names) == len(set(names)) == len(mapping) == 60660
                assert set(names) == mapping.keys()
            assert ids.equals(features), row["file_id"]
            assert int(values.sum(dtype=np.int64)) == int(row["count_total"]), row["file_id"]
            stream.write(values.tobytes())
    temp.replace(out / "TCGA_counts.i32")
    tsv(out / "TCGA_features.tsv", [
        {"feature_id": feature, "gene_id": mapping[feature]["gene_id"],
         "symbol": mapping[feature]["symbol"], "annotation_version": mapping[feature]["annotation_version"]}
        for feature in names
    ], ["feature_id", "gene_id", "symbol", "annotation_version"])
    columns = ["cohort", "project", "sample_id", "patient_id", "tissue", "include", "file_id", "local_path"]
    tsv(out / "TCGA_libraries.tsv", [{col: row[col] for col in columns} for row in rows], columns)
    print(f"TCGA 输入：{len(names)} 基因 × {len(rows)} 文库，耗时 {perf_counter() - started:.2f} 秒")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run")
    prepare(parser.parse_args().run)
