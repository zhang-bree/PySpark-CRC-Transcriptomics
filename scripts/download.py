"""下载第一阶段的 GEO 和 GDC 公开数据，保留原始响应。"""
import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
import threading
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from itertools import zip_longest
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
GDC = "https://api.gdc.cancer.gov"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo"
PLATFORMS = {"GSE32323": "GPL570", "GSE74602": "GPL6104",
             "GSE113513": "GPL15207", "GSE39582": "GPL570"}
PROJECTS = ["TCGA-COAD", "TCGA-READ"]
MANIFEST = ["cohort", "accession", "source_url", "release", "download_date",
            "workflow", "platform", "sha256", "license", "local_path", "size_bytes"]
PRINT = threading.Lock()


def digest(path, method="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, method).hexdigest()


def tsv(path, rows, columns):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(".tmp")
    with temp.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def fetch(url, path, *, size=None, md5=None, validate=None):
    # 下载到临时文件，校验通过后才成为原始快照；已有文件永不覆盖。
    def check(candidate):
        if not candidate.stat().st_size or (size and candidate.stat().st_size != size):
            raise ValueError(f"文件长度异常：{candidate}")
        if md5 and digest(candidate, "md5") != md5:
            raise ValueError(f"GDC MD5 不符：{candidate}")
        if validate:
            validate(candidate)

    if path.exists():
        check(path)
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + ".part")
    for attempt in range(3):
        try:
            offset = temp.stat().st_size if temp.exists() else 0
            headers = {"User-Agent": "Chen2019-course-reproduction/1.0"}
            if offset and (size is None or offset < size):
                headers["Range"] = f"bytes={offset}-"
            with urlopen(Request(url, headers=headers), timeout=45) as response:
                resumed = response.status == 206
                length = response.headers.get("Content-Range", "")
                if resumed:
                    # GDC 的分段响应可能省略 Content-Range 的 bytes 前缀。
                    span = re.fullmatch(r"(?:bytes\s+)?(\d+)-(\d+)/(\d+)", length, re.I)
                    if not span or int(span[1]) != offset or (size and int(span[3]) != size):
                        raise OSError(f"服务器返回意外的断点范围：{length}")
                with temp.open("ab" if resumed else "wb") as stream:
                    while block := response.read1(128 * 1024):
                        stream.write(block)
            try:
                check(temp)
            except (ValueError, EOFError, gzip.BadGzipFile):
                # 已达预期长度但校验失败时，下次重新下载；长度不足保留断点。
                if size is None or temp.stat().st_size >= size:
                    temp.unlink(missing_ok=True)
                raise
            os.rename(temp, path)
            return
        except Exception:
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)


def record(path, url, cohort, accession, release="", workflow="", platform=""):
    return dict(cohort=cohort, accession=accession, source_url=url, release=release,
                download_date=datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).isoformat(),
                workflow=workflow, platform=platform, sha256=digest(path),
                license="GDC Open Access" if cohort.startswith("TCGA") else "NCBI GEO public; see NCBI policies",
                local_path=path.relative_to(ROOT).as_posix(), size_bytes=path.stat().st_size)


def gzip_content(path):
    # 读至末尾以验证 gzip 校验值。
    with gzip.open(path, "rb") as stream:
        while stream.read(1024 * 1024):
            pass


def geo_location(accession):
    return RAW / ("external" if accession == "GSE39582" else "GEO") / accession


def geo_tasks():
    for accession, platform in PLATFORMS.items():
        name = f"{accession}_series_matrix.txt.gz"
        url = f"{GEO}/series/{accession[:-3]}nnn/{accession}/matrix/{name}"
        yield url, geo_location(accession) / name, accession, accession, platform
    for platform in sorted(set(PLATFORMS.values())):
        # GEO curated annotation only；family SOFT 会连带整个平台的样本数据。
        if platform == "GPL15207":
            name = f"{platform}.soft.gz"
            url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={platform}&targ=self&form=text&view=full"
            yield url, RAW / "GEO" / "platforms" / name, "GEO-platform", platform, platform
            continue
        name = f"{platform}.annot.gz"
        url = f"{GEO}/platforms/{platform[:-3]}nnn/{platform}/annot/{name}"
        yield url, RAW / "GEO" / "platforms" / name, "GEO-platform", platform, platform


def download_geo(task):
    url, path, cohort, accession, platform = task
    if accession == "GPL15207":
        # 保留平台记录端点提供的 gzip 响应正文。
        if path.exists():
            gzip_content(path)
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            temp = path.with_name(path.name + ".part")
            subprocess.run(["curl.exe", "--ssl-revoke-best-effort", "-fLsS", "--max-time", "600",
                            "-H", "Accept-Encoding: gzip", "-o", str(temp), url], check=True)
            gzip_content(temp)
            os.rename(temp, path)
        return geo_record(task)
    fetch(url, path, validate=gzip_content)
    return geo_record(task)


def geo_record(task):
    url, path, cohort, accession, platform = task
    release = ""
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as stream:
        for line in stream:
            if line.startswith(("!Series_last_update_date\t", "!Platform_last_update_date =", "!Annotation_date =")):
                release = line.split("\t" if "\t" in line else " = ", 1)[1].strip().strip('"')
                break
            if line.startswith(("!series_matrix_table_begin", "!platform_table_begin")):
                break
    return record(path, url, cohort, accession, release, "Series Matrix" if cohort in PLATFORMS else "GEO Platform Annotation", platform)


def gdc_query(directory, endpoint, project, fields="", filters=None, label=None, expand=""):
    params = {"size": 5000, "filters": json.dumps(
        {"op": "and", "content": filters or []}, separators=(",", ":"))}
    if fields:
        params["fields"] = fields
    if expand:
        params["expand"] = expand
    url = f"{GDC}/{endpoint}?{urlencode(params)}"
    path = directory / f"{label or endpoint}.json"

    def validate(path):
        data = json.loads(path.read_bytes())["data"]
        if len(data["hits"]) != data["pagination"]["total"] or not data["hits"]:
            raise ValueError(f"{project} {endpoint} 返回空结果或结果未取全")

    fetch(url, path, validate=validate)
    return json.loads(path.read_bytes())["data"]["hits"], path, url


def condition(field, *values):
    return {"op": "in", "content": {"field": field, "value": list(values)}}


def gdc_jobs(snapshot, project):
    directory = RAW / "TCGA" / snapshot / project
    path = directory.parent / "gdc_status.json"
    url = f"{GDC}/status"
    # 两个项目顺序初始化，复用同一个版本响应。
    fetch(url, path, validate=lambda p: json.loads(p.read_bytes())["data_release"])
    release = json.loads(path.read_bytes())["data_release"]
    rows = []
    for endpoint, label, fields, extra, expand in [
        ("files", "files", "file_id,file_name,file_size,md5sum,analysis.workflow_type,associated_entities.entity_id,associated_entities.entity_type,associated_entities.entity_submitter_id,associated_entities.case_id,cases.submitter_id,cases.case_id",
         [condition("data_category", "Transcriptome Profiling"), condition("data_type", "Gene Expression Quantification"),
          condition("analysis.workflow_type", "STAR - Counts"), condition("access", "open")], ""),
        ("cases", "clinical_cases", "case_id,submitter_id,primary_site,disease_type",
         [], "demographic,diagnoses,follow_ups"),
        ("files", "clinical_files", "file_id,file_name,file_size,md5sum,data_type",
         [condition("data_category", "Clinical"), condition("access", "open")], ""),
    ]:
        field = "cases.project.project_id" if endpoint == "files" else "project.project_id"
        hits, source, url = gdc_query(directory, endpoint, project, fields,
                                      [condition(field, project), *extra], label, expand)
        rows.append(record(source, url, project, label, release, label))
        if label == "files":
            expression = hits
        elif label == "clinical_files":
            supplements = [hit for hit in hits if hit["data_type"] == "Clinical Supplement"]
    jobs = [(hit, directory / kind, project, release, workflow)
            for kind, hits, workflow in [("counts", expression, "STAR - Counts"),
                                         ("clinical", supplements, "Clinical Supplement")]
            for hit in hits]
    return rows, jobs


def download_gdc(task):
    hit, directory, project, release, workflow = task
    url = f"{GDC}/data/{hit['file_id']}"
    path = directory / hit["file_id"] / hit["file_name"]
    fetch(url, path, size=hit["file_size"], md5=hit["md5sum"])
    return record(path, url, project, hit["file_id"], release, workflow,
                  "RNA-seq" if workflow == "STAR - Counts" else "")


def run_tasks(function, jobs, workers):
    rows, errors = [], []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        work = {pool.submit(function, job): job for job in jobs}
        for index, done in enumerate(as_completed(work), 1):
            try:
                rows.append(done.result())
            except Exception as error:
                job = work[done]
                label = job[0] if isinstance(job[0], str) else job[0]["file_id"]
                errors.append(dict(source=label, error=repr(error)))
                print(f"{function.__name__}: {label}: {error!r}", flush=True)
            if index % 50 == 0 or index == len(work):
                with PRINT:
                    print(f"{function.__name__}: {index}/{len(work)} ({len(errors)} errors)", flush=True)
    return rows, errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", choices=["geo", "gdc"])
    parser.add_argument("--snapshot", default="stage1")
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--project", choices=PROJECTS, help="只重试指定的 GDC 项目")
    parser.add_argument("--file-id", help="只重试当前公开快照中的指定 GDC 文件 UUID")
    parser.add_argument("--accession", choices=[*PLATFORMS, *sorted(set(PLATFORMS.values()))],
                        help="只重试指定的 GEO 队列或平台")
    args = parser.parse_args()
    manifest, errors = [], []
    if args.source == "geo":
        jobs = [job for job in geo_tasks() if not args.accession or job[3] == args.accession]
        manifest, errors = run_tasks(download_geo, jobs, 7)
    else:
        by_type_project = defaultdict(list)
        for project in [args.project] if args.project else PROJECTS:
            try:
                rows, project_jobs = gdc_jobs(args.snapshot, project)
                manifest.extend(rows)
                for job in project_jobs:
                    by_type_project[job[4], project].append(job)
                print(f"{project}: {len(project_jobs)} files", flush=True)
            except Exception as error:
                print(f"{project}: {error!r}", flush=True)
                errors.append(dict(source=project, error=repr(error)))
        status = RAW / "TCGA" / args.snapshot / "gdc_status.json"
        if status.exists():
            manifest.append(record(status, f"{GDC}/status", "TCGA", "status",
                                   json.loads(status.read_bytes())["data_release"]))
        # 顺序交错两个项目。两项目的表达均优先于临床补充文件。
        jobs = [job for workflow in ("STAR - Counts", "Clinical Supplement")
                for group in zip_longest(*(by_type_project[workflow, project] for project in PROJECTS))
                for job in group if job is not None]
        if args.file_id:
            jobs = [job for job in jobs if job[0]["file_id"] == args.file_id]
            if not jobs:
                parser.error("--file-id 不属于本项目的公开 GDC 索引")
        rows, failures = run_tasks(download_gdc, jobs, args.workers)
        manifest.extend(rows)
        errors.extend(failures)
    subset = args.file_id or args.project or args.accession
    label = f"{args.source}_{subset}" if subset else args.source
    tsv(ROOT / "data" / "metadata" / f"manifest_{label}.tsv",
        sorted(manifest, key=lambda row: row["local_path"]), MANIFEST)
    tsv(ROOT / "logs" / f"download_errors_{label}.tsv", errors, ["source", "error"])
    return bool(errors)


if __name__ == "__main__":
    sys.exit(main())
