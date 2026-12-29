"""断点恢复 GEO 下载，按已核实的 HTTP 字节范围组装原始 gzip 文件。"""
import os
import argparse
import json
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

from download import MANIFEST, ROOT, geo_record, geo_tasks, gzip_content, tsv

CHUNK = 512 * 1024
INITIAL_SIZES = {"GSE32323": 9702533, "GSE74602": 6463327, "GSE113513": 6478655,
                 "GSE39582": 172157430, "GPL570": 8471521, "GPL6104": 4584978}


def remote_range(url, start, end, target):
    # Windows curl 使用系统证书库；仅允许吊销服务器不可用时继续验证 TLS。
    headers = target.with_suffix(".headers")
    run = subprocess.run(["curl.exe", "--ssl-revoke-best-effort", "-fLsS",
                          "--connect-timeout", "15", "--max-time", "75", "--range", f"{start}-{end}",
                          "-D", str(headers), "-o", str(target), url],
                         capture_output=True, text=True, errors="replace")
    raw = headers.read_text(encoding="latin1") if headers.exists() else ""
    matches = re.findall(r"^Content-Range:\s*bytes (\d+)-(\d+)/(\d+)\s*$", raw, re.M | re.I)
    if not matches:
        raise OSError(run.stderr.strip() or f"服务器未提供 Content-Range：{url}")
    actual_start, actual_end, total = map(int, matches[-1])
    if actual_start != start or actual_end != min(total - 1, end):
        raise ValueError(f"意外的 Content-Range：{matches[-1]}")
    return total


def get_part(url, path, start, end, total):
    size = end - start + 1
    failures = 0
    while failures < 5:
        try:
            existing = path.stat().st_size if path.exists() else 0
            if existing == size:
                return
            if existing > size:
                raise ValueError(f"区间长度异常：{path}")
            request_file = path.with_suffix(".response")
            request_file.unlink(missing_ok=True)
            request_end = min(end, start + existing + 128 * 1024 - 1) if failures > 1 else end
            if remote_range(url, start + existing, request_end, request_file) != total:
                raise ValueError("源文件长度变化，必须重新获取快照")
            if request_file.is_file() and 0 < request_file.stat().st_size <= size - existing:
                with path.open("ab") as stream:
                    stream.write(request_file.read_bytes())
                request_file.unlink()
                failures = 0
                continue
            raise OSError(f"区间未取全：{path.name}")
        except (OSError, ValueError) as error:
            failures += 1
            if failures == 5:
                raise error
            time.sleep(2 ** (failures - 1))


def size_at_source(url, accession):
    folder = ROOT / "logs" / "geo_ranges" / accession
    folder.mkdir(parents=True, exist_ok=True)
    snapshot = folder / "source.json"
    if snapshot.is_file():
        data = json.loads(snapshot.read_bytes())
        if data["url"] == url:
            return data["size"]
    expected = INITIAL_SIZES.get(accession)
    if expected and any(folder.glob(f"{expected}-*.part")):
        # 已有经 Content-Range 验证的区间时，后续响应会重新核对这个总长度。
        return expected
    total = remote_range(url, 0, 131071, folder / "metadata.gz.response")
    snapshot.write_text(json.dumps({"url": url, "size": total}), encoding="utf-8")
    return total


def assemble(path, parts):
    # 全量 gzip 校验通过后才落盘，使用独立临时路径避免冒充完整原件。
    temp = path.with_name(path.name + ".assembly")
    with temp.open("wb") as stream:
        for part in parts:
            stream.write(part.read_bytes())
    gzip_content(temp)
    if not path.exists():
        os.rename(temp, path)
    else:
        gzip_content(path)
        temp.unlink()
    for part in parts:
        part.unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", nargs="+", help="仅续传所列的 GEO accession")
    parser.add_argument("--download-query", action="store_true",
                        help="对同一 NCBI 文件 URL 附加 download=1，重试区间缓存失败")
    options = parser.parse_args()
    rows, errors = [], []
    tasks = [task for task in geo_tasks()
             if task[3] != "GPL15207" and (not options.only or task[3] in options.only)]
    if options.download_query:
        tasks = [(task[0] + "?download=1", *task[1:]) for task in tasks]
    tasks.sort(key=lambda task: 2 if task[2] == "GSE39582" else 0 if task[2] == "GEO-platform" else 1)
    suffix = "_" + "_".join(options.only) if options.only else ""
    manifest = ROOT / "data" / "metadata" / f"manifest_geo_ranges{suffix}.tsv"
    with ThreadPoolExecutor(max_workers=8 if options.only else 20) as pool:
        setup = {pool.submit(size_at_source, task[0], task[3]): task for task in tasks if not task[1].is_file()}
        for task in tasks:
            if task[1].is_file():
                gzip_content(task[1])
                rows.append(geo_record(task))
        jobs = {}
        for future in setup:
            task = setup[future]
            url, target, _, accession, _ = task
            try:
                total = future.result()
                print(f"{accession}: {total} bytes", flush=True)
                folder = ROOT / "logs" / "geo_ranges" / accession
                folder.mkdir(parents=True, exist_ok=True)
                parts = []
                futures = []
                for start in range(0, total, CHUNK):
                    end = min(start + CHUNK, total) - 1
                    part = folder / f"{total}-{start}-{end}.part"
                    metadata = folder / "metadata.gz.response"
                    if start == 0 and not part.exists() and metadata.is_file():
                        part.write_bytes(metadata.read_bytes())
                    parts.append(part)
                    futures.append(pool.submit(get_part, url, part, start, end, total))
                jobs[target] = (task, parts, futures)
            except (OSError, ValueError) as error:
                errors.append(dict(source=url, error=repr(error)))
        for target, (task, parts, futures) in jobs.items():
            try:
                for future in as_completed(futures):
                    future.result()
                assemble(target, parts)
                rows.append(geo_record(task))
                print(f"{target.name}: verified", flush=True)
                tsv(manifest, rows, MANIFEST)
            except (OSError, EOFError, ValueError) as error:
                errors.append(dict(source=task[0], error=repr(error)))
    tsv(manifest, rows, MANIFEST)
    tsv(ROOT / "logs" / f"download_errors_geo_ranges{suffix}.tsv", errors, ["source", "error"])
    return bool(errors)


if __name__ == "__main__":
    sys.exit(main())
