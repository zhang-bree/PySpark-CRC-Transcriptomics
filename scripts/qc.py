"""核对当前已落盘的 GEO 表达矩阵与 TCGA 计数及临床数据。"""
import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import zlib
from io import StringIO
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

from download import GDC, MANIFEST, PLATFORMS, PROJECTS, RAW, ROOT, digest, gdc_jobs, geo_location, geo_record, geo_tasks, record, tsv

META = ROOT / "data" / "metadata"
SAMPLE = ["cohort", "project", "sample_id", "patient_id", "pair_id", "pair_evidence",
          "tissue", "site", "batch", "include", "exclude_reason", "file_id", "local_path", "source_label"]
CLINICAL = ["cohort", "patient_id", "age", "sex", "stage", "site", "vital_status",
            "days_to_death", "days_to_last_follow_up", "os_time_days", "os_event",
            "time_origin", "follow_up_records", "os_exclude_reason", "has_included_tumor"]
MAPPING = ["platform", "probe_id", "ensembl_id", "gene_id", "symbol",
           "gene_type", "annotation_version", "mapping_status"]
SIGNATURE = "SLC4A4 NFE2L3 GLDN PCOLCE2 TIMP1 CCL28 SCGB2A1 AXIN2 MMP1".split()
MISSING = {"", "na", "n/a", "null", "nan", "unknown", "--", "not available", "not reported",
           "not applicable", "[not available]", "[not applicable]", "[unknown]", "."}


def clean(value):
    return "" if value is None or str(value).strip().lower() in MISSING else str(value).strip()


def number(value):
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except (ValueError, TypeError):
        return None


def table(path, rows, columns):
    tsv(path, [{key: row.get(key, "") for key in columns} for row in rows], columns)


def uniq(values):
    values = {clean(value) for value in values} - {""}
    return next(iter(values)) if len(values) == 1 else ""


def parse_annotation(path, platform):
    with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as stream:
        version = platform
        for line in stream:
            if line.startswith("!Platform_last_update_date = "):
                version = f"{platform} {line.split(' = ', 1)[1].strip()}"
            elif line.startswith("!Annotation_date = "):
                version = f"{platform} {line.split(' = ', 1)[1].strip()}"
            elif line.startswith(("!platform_table_begin", "!annotation_table_begin")):
                break
        reader = csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        fields = {re.sub(r"[^a-z0-9]", "", field.lower()): field for field in (reader.fieldnames or [])}
        symbol_key = next((fields[key] for key in ("genesymbol", "symbol", "ilmngene") if key in fields), "")
        entrez_key = next((fields[key] for key in ("entrezgeneid", "entrezgene", "entrezid", "geneid") if key in fields), "")
        rows = {}
        for row in reader:
            probe = row.get("ID", "")
            if probe.startswith(("!platform_table_end", "!annotation_table_end")):
                break
            if not probe or probe in rows:
                raise ValueError(f"{platform} 探针标识空值或重复：{probe}")
            symbols = {clean(item) for item in re.split(r"\s*///\s*|\s*;\s*", row.get(symbol_key) or "")} - {""}
            ids = {clean(item) for item in re.split(r"\s*///\s*|\s*;\s*", row.get(entrez_key) or "")} - {""}
            status = ("ambiguous" if max(len(symbols), len(ids)) > 1 else
                      "mapped" if symbols else "symbol_missing")
            rows[probe] = dict(platform=platform, probe_id=probe, gene_id=";".join(sorted(ids)),
                               symbol=";".join(sorted(symbols)), annotation_version=version,
                               mapping_status=status)
    if not rows:
        raise ValueError(f"{platform} 无注释行")
    return rows, dict(symbol_column=symbol_key, entrez_column=entrez_key, version=version)


def parse_geo(path):
    metadata = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        for row in reader:
            if row == ["!series_matrix_table_begin"]:
                break
            if row and row[0].startswith(("!Sample_", "!Series_")):
                metadata[row[0]].append(row[1:])
        header = next(reader)
        samples = header[1:]
        if header[0] != "ID_REF" or samples != metadata["!Sample_geo_accession"][0] or len(set(samples)) != len(samples):
            raise ValueError("表达列与 GEO 样本标识不一致")
        probes, missing, low, high = set(), 0, math.inf, -math.inf
        for row in reader:
            if row == ["!series_matrix_table_end"]:
                break
            if len(row) != len(header) or row[0] in probes:
                raise ValueError(f"矩阵宽度错误或探针重复：{row[0]}")
            probes.add(row[0])
            for value in row[1:]:
                if not clean(value):
                    missing += 1
                else:
                    val = float(value)
                    if not math.isfinite(val):
                        raise ValueError(f"非有限表达值：{row[0]}")
                    low, high = min(low, val), max(high, val)
        else:
            raise ValueError("缺少 GEO Series Matrix 结束标记")
    if not probes:
        raise ValueError("无表达探针")
    return metadata, samples, probes, missing, low, high


def geo_file_header(cohort):
    # 区间文件仅用于验证已经完整收到的样本元数据行。
    name = "geo-GSE32323-probe.gz" if cohort == "GSE32323" else f"metadata-{cohort}.gz.part"
    path = ROOT / "logs" / name
    payload = zlib.decompressobj(31).decompress(path.read_bytes()).decode("utf-8", errors="replace")
    metadata = defaultdict(list)
    for row in csv.reader(StringIO(payload), delimiter="\t"):
        if row == ["!series_matrix_table_begin"]:
            ids = metadata["!Sample_geo_accession"][0]
            if len(set(ids)) != len(ids):
                raise ValueError("样本 GEO accession 重复")
            return metadata, ids
        if row and row[0].startswith(("!Sample_", "!Series_")):
            metadata[row[0]].append(row[1:])
    raise ValueError(f"{cohort} 的下载区间没有覆盖完整矩阵文件头")


def characteristics(metadata, index):
    fields = {}
    for row in metadata["!Sample_characteristics_ch1"]:
        key, sep, value = row[index].partition(":")
        if sep:
            fields[key.strip().lower()] = value.strip()
    return fields


def classify(cohort, title, source, fields):
    # 仅使用样本标签，不按样本排列或肿瘤和正常数量推断配对。
    tissue_keys = ["tissue", "tissue type", "dataset", "dependancy sample"]
    label = " | ".join([title, source, *(f"{key}: {fields[key]}" for key in tissue_keys if key in fields)])
    lower = label.lower()
    patient = next((clean(fields.get(key)) for key in ("patient id", "patient", "patient identifier")
                    if clean(fields.get(key))), "")
    proof = "GEO patient identifier" if patient else ""
    if cohort == "GSE32323" and re.search(r"cell line|\bhct[ -]?116\b|\bht[ -]?29\b|\brko\b|\bsw[ -]?480\b|\bdld[ -]?1\b|decitabine|5-aza", lower):
        return "", "", "", "细胞系或处理样本", label
    if cohort == "GSE32323":
        match = re.fullmatch(r"patient (\d+[a-z]?), (?:normal|cancer), homogenized", title.lower())
        if match:
            patient, proof = match[1], "GEO 标题中的显式 patient 标识"
    if cohort == "GSE113513":
        match = re.fullmatch(r"(?:non-cancerous surrounding|colorectal carcinoma) tissue-(\d+)", title.lower())
        if match:
            patient, proof = match[1], "GEO 样本标题同一组织对编号及病例配对设计"
    if cohort == "GSE39582":
        patient = clean(fields.get("dependancy sample")) or title
        proof = "GEO dependancy sample 或 CIT 样本标识"
    tissue_label = " ".join([title, source, fields.get("tissue", ""), fields.get("tissue type", "")]).lower()
    if re.search(r"non[- ]?cancer|non[- ]?tumou?r|\bnormal\b|\badjacent\b|\bhealthy\b", tissue_label):
        tissue = "normal"
    elif re.search(r"\btumou?r\b|carcinoma|\bcancer\b", tissue_label):
        tissue = "tumor"
    else:
        tissue = ""
    return tissue, patient, proof, "" if tissue else "组织来源无法确认", label


def pairs(rows):
    groups = defaultdict(list)
    for row in rows:
        if row["include"] and row["patient_id"]:
            groups[row["patient_id"]].append(row)
    count = 0
    for patient, group in groups.items():
        if Counter(row["tissue"] for row in group) == {"tumor": 1, "normal": 1}:
            count += 1
            for row in group:
                row["pair_id"] = patient
    return count


def geo_samples(cohort, platform, metadata, samples, path):
    if set(metadata["!Sample_platform_id"][0]) != {platform}:
        raise ValueError(f"{cohort} 平台与项目规格不符")
    rows, field_rows = [], []
    for i, sample in enumerate(samples):
        fields = characteristics(metadata, i)
        title = metadata["!Sample_title"][0][i]
        source = metadata["!Sample_source_name_ch1"][0][i]
        tissue, patient, proof, reason, label = classify(cohort, title, source, fields)
        rows.append(dict(cohort=cohort, project=platform, sample_id=sample, patient_id=patient,
                         pair_id="", pair_evidence=proof, tissue=tissue, include=int(not reason),
                         site=clean(fields.get("tumor.location") or fields.get("tumor location")),
                         batch=clean(fields.get("batch") or fields.get("dataset")),
                         exclude_reason=reason, local_path=path.relative_to(ROOT).as_posix(),
                         source_label=label))
        field_rows.append(fields)
    summary = dict(sample_columns=len(samples), matched_pairs=pairs(rows),
                   included=dict(Counter(row["tissue"] for row in rows if row["include"])),
                   clinical_fields={field: sum(bool(clean(item.get(field))) for item in field_rows)
                                    for field in sorted(set().union(*(row.keys() for row in field_rows)))},
                   data_processing=sorted({item for line in metadata["!Sample_data_processing"] for item in line if item}))
    if cohort == "GSE39582":
        # 外部结局只报告数据可用性与支持度，不输出逐患者建模表。
        tumor_fields = [fields for row, fields in zip(rows, field_rows) if row["tissue"] == "tumor"]
        summary["external_tumor_clinical"] = external_fields(tumor_fields)
        summary["labels"] = dict(Counter(row["batch"] for row in rows))
    return rows, summary


def geo_qc(cohort, platform, annotation):
    path = geo_location(cohort) / f"{cohort}_series_matrix.txt.gz"
    metadata, samples, probes, missing, low, high = parse_geo(path)
    rows, summary = geo_samples(cohort, platform, metadata, samples, path)
    summary.update(probes=len(probes), missing_values=missing, min_value=low, max_value=high,
                   matrix_annotation=(dict(Counter(annotation.get(probe, {}).get("mapping_status", "not_on_platform")
                                                   for probe in probes)) if annotation else {"annotation_unavailable": len(probes)}))
    if cohort == "GSE39582":
        hits = defaultdict(list)
        for probe in sorted(probes):
            item = annotation.get(probe, {})
            if item.get("mapping_status") == "mapped" and item["symbol"] in SIGNATURE:
                hits[item["symbol"]].append(probe)
        summary["signature_coverage"] = {gene: hits[gene] for gene in SIGNATURE}
    return rows, summary


def external_fields(tumor_fields):
    keys = {"age": "age.at.diagnosis (year)", "sex": "sex", "stage": "tnm.stage", "site": "tumor.location"}
    output = {"tumors": len(tumor_fields),
              "clinical_missing": {label: sum(not clean(fields.get(key)) for fields in tumor_fields)
                                   for label, key in keys.items()}}
    for endpoint, time_key in [("os", "os.delay (months)"), ("rfs", "rfs.delay")]:
        values = [(number(fields.get(time_key)), clean(fields.get(f"{endpoint}.event"))) for fields in tumor_fields]
        valid = [(months, event) for months, event in values if months is not None and months > 0 and event in {"0", "1"}]
        output[endpoint] = dict(time_field=time_key, missing_time=sum(time is None for time, _ in values),
                                missing_event=sum(not event for _, event in values),
                                nonpositive_times=sum(time is not None and time <= 0 for time, _ in values),
                                eligible=len(valid), events=sum(event == "1" for _, event in valid))
        if endpoint == "os":
            output[endpoint]["at_risk_60_months"] = sum(months >= 60 for months, _ in valid)
    return output


def count_qc(path, reference=None):
    # 只读取 unstranded 原始整数列，跳过 STAR 的四个汇总行。
    with path.open(encoding="utf-8", newline="") as stream:
        version = stream.readline().strip().removeprefix("# gene-model: ")
        reader = csv.DictReader(stream, delimiter="\t")
        genes, fingerprint, total = {} if reference is None else None, hashlib.sha256(), 0
        for row in reader:
            gene = row["gene_id"]
            if gene.startswith("N_"):
                continue
            if not gene.startswith("ENSG") or not re.fullmatch(r"[0-9]+", row["unstranded"]):
                raise ValueError(f"非法基因标识或原始计数：{gene}")
            symbol = row["gene_name"]
            kind = row["gene_type"]
            value = int(row["unstranded"])
            fingerprint.update(f"{gene}\t{symbol}\t{kind}\n".encode())
            total += value
            if genes is not None:
                if gene in genes:
                    raise ValueError(f"重复 Ensembl 标识：{gene}")
                genes[gene] = dict(platform="RNA-seq", ensembl_id=gene,
                                   gene_id=gene.partition(".")[0], symbol=symbol,
                                   gene_type=kind, annotation_version=version,
                                   mapping_status="mapped" if clean(symbol) else "symbol_missing")
    key = version, fingerprint.hexdigest()
    if reference is not None and key != reference:
        raise ValueError("STAR 基因模型、注释或顺序与参考文件不符")
    if total <= 0:
        raise ValueError("文库的原始计数总和非正")
    return key, genes, total


def gdc_hits(path):
    return json.loads(path.read_bytes())["data"]["hits"]


def gdc_sample(project, hit, directory):
    file_id = hit["file_id"]
    path = directory / "counts" / file_id / hit["file_name"]
    entities = hit.get("associated_entities", [])
    aliquot = uniq(item["entity_submitter_id"] for item in entities if item["entity_type"] == "aliquot")
    patient = uniq(case["submitter_id"] for case in hit.get("cases", []))
    valid = re.fullmatch(r"(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})-([0-9]{2})[A-Z]-.*", aliquot)
    if not (valid and valid[1] == patient):
        tissue, reason = "", "GDC aliquot 与患者元数据无法唯一对应"
    else:
        tissue = {"01": "tumor", "11": "normal"}.get(valid[2], "")
        reason = "" if tissue else f"样本类型 {valid[2]} 不在原发瘤 01 / 实体正常 11 范围"
    return dict(cohort="TCGA", project=project, sample_id="-".join(aliquot.split("-")[:4]),
                patient_id=patient, pair_id="", pair_evidence="GDC case + TCGA aliquot barcode",
                tissue=tissue, site=project.removeprefix("TCGA-"), include=0,
                exclude_reason=reason, file_id=file_id, source_label=aliquot,
                local_path=path.relative_to(ROOT).as_posix(),
                exists=path.is_file(), batch="-".join(aliquot.split("-")[-2:]) if aliquot else "")


def tcga_clinical(case, project, tumors):
    demo = case.get("demographic") or {}
    diagnoses = case.get("diagnoses", [])
    primary = [row for row in diagnoses if row.get("diagnosis_is_primary_disease") is True]
    if not primary:
        primary = diagnoses if len(diagnoses) == 1 else []
    diag = primary[0] if len(primary) == 1 else {}
    followups = case.get("follow_ups", [])
    patient = case["submitter_id"]
    age = number(diag.get("age_at_diagnosis"))
    vital = clean(demo.get("vital_status")).lower()
    death = number(demo.get("days_to_death"))
    definitive = number(diag.get("days_to_last_follow_up"))
    times = [number(row.get("days_to_follow_up")) for row in followups]
    last = max((time for time in [definitive, *times] if time is not None and time >= 0), default=None)
    origin = number(diag.get("days_to_diagnosis"))
    time, event, reason = None, None, ""
    if origin != 0:
        reason = "诊断起点缺失、非零或无法唯一对应"
    elif vital == "dead" and death is not None and death > 0 and (last is None or last <= death):
        time, event = death, 1
    elif vital == "alive" and death is None and last is not None and last > 0:
        time, event = last, 0
    else:
        reason = "生存状态、死亡时间或末次随访时间缺失、非正或冲突"
    return dict(cohort=project, patient_id=patient, age=age / 365.25 if age is not None else demo.get("age_at_index"),
                sex=clean(demo.get("sex_at_birth") or demo.get("gender")),
                stage=clean(diag.get("ajcc_pathologic_stage")), site=clean(diag.get("tissue_or_organ_of_origin") or case.get("primary_site")),
                vital_status=vital, days_to_death=death, days_to_last_follow_up=last,
                os_time_days=time, os_event=event, time_origin="GDC index/diagnosis (day 0)" if origin == 0 else "",
                follow_up_records=len(followups), os_exclude_reason=reason,
                has_included_tumor=int(patient in tumors))


def tcga_qc(snapshot):
    all_rows, all_clinical, summary = [], [], {}
    reference, genes = None, {}
    for project in PROJECTS:
        directory = RAW / "TCGA" / snapshot / project
        path = directory / "files.json"
        if not path.exists():
            summary[project] = {"error": "GDC 文件索引尚未落盘"}
            continue
        rows = [gdc_sample(project, hit, directory) for hit in gdc_hits(path)]
        downloaded = [row for row in rows if row["exists"]]
        if reference is None and downloaded:
            reference, genes, _ = count_qc(ROOT / downloaded[0]["local_path"])

        def validate(row):
            try:
                _, _, total = count_qc(ROOT / row["local_path"], reference)
                return row["file_id"], total, ""
            except (OSError, ValueError, KeyError) as error:
                return row["file_id"], None, str(error)

        with ThreadPoolExecutor(max_workers=4) as pool:
            checks = {file_id: (total, error) for file_id, total, error in pool.map(validate, downloaded)}
        selected = set()
        for row in sorted(rows, key=lambda item: (item["source_label"], item["file_id"])):
            total, error = checks.get(row["file_id"], (None, "计数文件尚未下载"))
            row["count_total"] = total
            if row["exclude_reason"]:
                continue
            key = row["patient_id"], row["tissue"]
            if error:
                row["exclude_reason"] = error
            elif key in selected:
                row["exclude_reason"] = "同患者同组织重复，另一个条码排序在前且质控通过"
            else:
                row["include"] = 1
                selected.add(key)
        clinical_path = directory / "clinical_cases.json"
        tumors = {row["patient_id"] for row in rows if row["tissue"] == "tumor" and row["include"]}
        cases = gdc_hits(clinical_path) if clinical_path.is_file() else []
        clinical = [tcga_clinical(case, project, tumors) for case in cases]
        actual_os = [row for row in clinical if row["has_included_tumor"] and not row["os_exclude_reason"]]
        indexed_tumors = {row["patient_id"] for row in rows if row["tissue"] == "tumor"}
        indexed_os = [row for row in clinical if row["patient_id"] in indexed_tumors and not row["os_exclude_reason"]]
        supplements = directory / "clinical_files.json"
        expected_xml = [hit for hit in gdc_hits(supplements) if hit["data_type"] == "Clinical Supplement"] if supplements.exists() else []
        summary[project] = dict(indexed_files=len(rows), downloaded_files=len(downloaded),
                                count_qc_passed=sum(not error for _, error in checks.values()),
                                indexed_tissue=dict(Counter(row["tissue"] or "other" for row in rows)),
                                indexed_unique_tissue=dict(Counter(tissue for _, tissue in {
                                    (row["patient_id"], row["tissue"]) for row in rows if row["tissue"]})),
                                included=dict(Counter(row["tissue"] for row in rows if row["include"])),
                                matched_pairs=pairs(rows), cases=len(cases),
                                os_eligible=len(actual_os), os_events=sum(row["os_event"] for row in actual_os),
                                at_risk_1825=sum(row["os_time_days"] >= 1825 for row in actual_os),
                                indexed_os_eligible=len(indexed_os),
                                indexed_os_events=sum(row["os_event"] for row in indexed_os),
                                indexed_at_risk_1825=sum(row["os_time_days"] >= 1825 for row in indexed_os),
                                clinical_missing={key: sum(not clean(row[key]) for row in clinical)
                                                  for key in CLINICAL[2:12]},
                                has_follow_up=sum(bool(row["follow_up_records"]) for row in clinical),
                                clinical_supplements_available=len(expected_xml),
                                clinical_supplements_local=sum((directory / "clinical" / hit["file_id"] / hit["file_name"]).is_file()
                                                               for hit in expected_xml),
                                tumor_without_clinical=len(tumors - {row["patient_id"] for row in clinical}))
        all_rows.extend(rows)
        all_clinical.extend(clinical)
    if reference:
        summary["TCGA_annotation"] = dict(gene_model=reference[0], genes=len(genes),
                                          symbol_missing=sum(not clean(row["symbol"]) for row in genes.values()))
    return all_rows, all_clinical, list(genes.values()), summary


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--snapshot", default="stage1")
    options = args.parse_args()
    samples, external, previews, mapping, summary = [], [], [], [], {}
    platforms = {}
    for platform in sorted(set(PLATFORMS.values())):
        extension = "soft.gz" if platform == "GPL15207" else "annot.gz"
        path = RAW / "GEO" / "platforms" / f"{platform}.{extension}"
        if path.is_file():
            try:
                platforms[platform], info = parse_annotation(path, platform)
                mapping.extend(platforms[platform].values())
                summary[platform] = dict(probes=len(platforms[platform]), **info)
            except (OSError, ValueError, KeyError) as error:
                summary[platform] = {"error": str(error)}
        else:
            summary[platform] = {"error": "平台注释尚未落盘"}
    for cohort, platform in PLATFORMS.items():
        try:
            rows, summary[cohort] = geo_qc(cohort, platform, platforms.get(platform, {}))
            (external if cohort == "GSE39582" else samples).extend(rows)
        except (OSError, ValueError, KeyError, IndexError) as error:
            summary[cohort] = {"error": str(error)}
            try:
                metadata, ids = geo_file_header(cohort)
                name = "geo-GSE32323-probe.gz" if cohort == "GSE32323" else f"metadata-{cohort}.gz.part"
                rows, header = geo_samples(cohort, platform, metadata, ids, ROOT / "logs" / name)
                summary[cohort]["header_only"] = header
                previews.extend(rows)
            except (OSError, ValueError, KeyError, IndexError, zlib.error):
                pass
    tcga, clinical, genes, tcga_summary = tcga_qc(options.snapshot)
    geo_rows = samples + external + previews
    external_ids = {row["sample_id"] for row in geo_rows if row["cohort"] == "GSE39582"}
    summary["GSE39582"]["signature_platform_probes"] = {
        gene: sorted(probe for probe, row in platforms["GPL570"].items()
                     if row["symbol"] == gene and row["mapping_status"] == "mapped")
        for gene in SIGNATURE
    } if "GPL570" in platforms else {}
    summary["GSE39582"]["overlap_public_gsm"] = {
        cohort: len(external_ids & {row["sample_id"] for row in geo_rows if row["cohort"] == cohort})
        for cohort in PLATFORMS if cohort != "GSE39582"
        and external_ids and any(row["cohort"] == cohort for row in geo_rows)
    }
    # 一个 vial 可能有多个 RNA aliquot。样本表每份组织一行，文件表保留所有候选。
    tissue_samples = {}
    for row in sorted(tcga, key=lambda item: (-item["include"], -item["exists"], item["source_label"], item["file_id"])):
        key = row["project"], row["sample_id"] or row["file_id"]
        tissue_samples.setdefault(key, row)
    samples.extend(tissue_samples.values())
    mapping.extend(genes)
    summary.update(tcga_summary)
    table(META / "samples.tsv", samples, SAMPLE)
    table(META / "external_samples.tsv", external, SAMPLE)
    table(META / "geo_header_samples.tsv", previews, SAMPLE)
    table(META / "sample_exclusions.tsv", [row for row in geo_rows + tcga if not row["include"]], SAMPLE)
    table(META / "clinical.tsv", clinical, CLINICAL)
    table(META / "mapping.tsv", mapping, MAPPING)
    table(META / "tcga_file_qc.tsv", tcga, SAMPLE + ["exists", "count_total"])
    table(META / "manifest.tsv", current_manifest(options.snapshot), MANIFEST)
    (ROOT / "reports" / "qc_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


def current_manifest(snapshot):
    saved = {}
    for path in sorted(META.glob("manifest_*.tsv")):
        with path.open(encoding="utf-8", newline="") as stream:
            saved.update((row["local_path"], row) for row in csv.DictReader(stream, delimiter="\t"))
    for task in geo_tasks():
        key = task[1].relative_to(ROOT).as_posix()
        if task[1].is_file() and not saved.get(key, {}).get("release"):
            url = saved.get(key, {}).get("source_url", task[0])
            row = geo_record((url, *task[1:]))
            saved[row["local_path"]] = row
    directory = RAW / "TCGA" / snapshot
    status = directory / "gdc_status.json"
    release = json.loads(status.read_bytes())["data_release"] if status.is_file() else ""
    if status.is_file():
        row = record(status, f"{GDC}/status", "TCGA", "status", release)
        saved[row["local_path"]] = row
    for project in PROJECTS:
        if status.is_file() and all((directory / project / f"{name}.json").is_file()
                                    for name in ("files", "clinical_files", "clinical_cases")):
            # 三个索引均已落盘；此调用只校验本地快照，并重建带查询参数的来源链接。
            catalog, _ = gdc_jobs(snapshot, project)
            saved.update((row["local_path"], row) for row in catalog)
        for name, endpoint in [("files", "files"), ("clinical_files", "files"), ("clinical_cases", "cases")]:
            path = directory / project / f"{name}.json"
            if not path.is_file():
                continue
            key = path.relative_to(ROOT).as_posix()
            if key not in saved:
                saved[key] = record(path, f"{GDC}/{endpoint}", project, name, release, name)
            if name == "clinical_cases":
                continue
            kind = "counts" if name == "files" else "clinical"
            for hit in gdc_hits(path):
                file_id = hit["file_id"]
                item = path.parent / kind / file_id / hit["file_name"]
                key = item.relative_to(ROOT).as_posix()
                if key in saved or not item.is_file():
                    continue
                if item.stat().st_size != hit["file_size"] or digest(item, "md5") != hit["md5sum"]:
                    continue
                workflow = "STAR - Counts" if kind == "counts" else hit["data_type"]
                saved[key] = record(item, f"{GDC}/data/{file_id}", project, file_id, release, workflow,
                                    "RNA-seq" if kind == "counts" else "")
    return [saved[key] for key in sorted(saved) if (ROOT / key).is_file()]


if __name__ == "__main__":
    main()
