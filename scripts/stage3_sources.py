"""锁定审核输入，并保存第三阶段官方 API 及注释库原始回包。"""
import argparse
import csv
import hashlib
import json
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode

ROOT = Path(__file__).resolve().parents[1]
PLAN = json.loads((ROOT / "scripts/stage3_plan.json").read_bytes())
S2 = ROOT / "results/replication" / PLAN["stage2_run"]
COHORTS = ("GSE32323", "GSE74602", "GSE113513", "TCGA")


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(path, records, columns):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def locations(run):
    if not re.fullmatch(r"stage3[A-Za-z0-9_-]*", run):
        raise ValueError("第三阶段运行名须以 stage3 开头")
    main = ROOT / "results/replication" / run
    sens = ROOT / "results/sensitivity" / run
    for location in (main / "sources", main / "figures", sens):
        location.mkdir(parents=True, exist_ok=True)
    return main, sens


def lock_inputs(main):
    paths = [S2 / "intersection_R" / name for name in (
        "common_all.tsv", "common_up.tsv", "common_down.tsv", "common_per_cohort_statistics.tsv",
        "coverage_and_direction.tsv", "gene_index.tsv")]
    paths += [S2 / "intersection_PySpark/common_all.tsv", S2 / "GSE74602_DE.tsv", S2 / "TCGA_DE.tsv",
              S2 / "qc/GSE74602_GEO_processing.txt", S2 / "qc/GSE74602_quantiles.tsv",
              ROOT / "scripts/stage2_de.R"]
    lock = {path.relative_to(ROOT).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest() for path in paths}
    target = main / "stage2_input_sha256.json"
    if target.exists():
        assert json.loads(target.read_bytes()) == lock, "已锁定的第二阶段输入已变化"
    else:
        target.write_text(json.dumps(lock, indent=2) + "\n", encoding="utf-8")
    common, up, down, stats = (rows(p) for p in paths[:4])
    by_symbol = {row["canonical_symbol"]: row["direction"] for row in common}
    assert len(common) == len(by_symbol) == 202 and len(up) == 49 and len(down) == 153
    assert by_symbol == {r["canonical_symbol"]: r["direction"] for r in up + down}
    assert by_symbol == {r["canonical_symbol"]: r["direction"] for r in rows(paths[6])}
    assert len(stats) == 808
    assert {(r["canonical_symbol"], r["cohort"]) for r in stats} == {
        (gene, cohort) for gene in by_symbol for cohort in COHORTS}
    assert all(by_symbol[r["canonical_symbol"]] == r["direction"] for r in stats)
    bg = sorted(r["canonical_symbol"] for r in rows(paths[4])
                if r["available_cohorts"] == r["tested_cohorts"] == "4")
    assert len(bg) == len(set(bg)) == 13837 and set(by_symbol) <= set(bg)
    write(main / "four_cohort_tested_background.tsv", [{"symbol": g} for g in bg], ["symbol"])
    by_entrez = {}
    for r in stats:
        if r["cohort"] != "TCGA":
            by_entrez.setdefault(r["canonical_symbol"], set()).add(r["gene_id"])
    assert all(len(ids) == 1 and next(iter(ids)).isdigit() for ids in by_entrez.values())
    genes = [{"symbol":g, "direction":by_symbol[g], "entrez_id":next(iter(by_entrez[g]))} for g in sorted(by_symbol)]
    assert len({r["entrez_id"] for r in genes})==202
    write(main / "common_DEG_locked.tsv", genes, ["symbol","direction","entrez_id"])
    src = main / "sources"
    (src / "DAVID_upload_Entrez.txt").write_text("\n".join(r["entrez_id"] for r in genes)+"\n")
    write(src / "DAVID_configuration.tsv", [
        {"parameter":k,"value":",".join(v) if isinstance(v,list) else v} for k,v in PLAN["DAVID"].items()
    ], ["parameter","value"])
    return genes


def fetch(source, name, url, params=None, method="GET", time_limit=75):
    dest = source / name
    meta = dest.with_name(dest.name + ".http.json")
    if dest.is_file() and meta.is_file():
        recorded = json.loads(meta.read_bytes())
        if recorded["exit_code"] == 0 and recorded["http_status"].startswith("2") and dest.stat().st_size:
            print(name, "复用已保存的官方响应", flush=True)
            return dest
    temp = dest.with_name(dest.name + ".part")
    url_used = url + ("?" + urlencode(params) if params and method=="GET" else "")
    command = ["curl.exe","--ssl-revoke-best-effort","-sS","-L","--connect-timeout","15",
               "--max-time",str(time_limit),"-o",str(temp),"-w","%{http_code}",
               "-A","Chen2019-academic-reproduction/1.0",url_used]
    if params and method=="POST":
        command += ["--data",urlencode(params)]
    result = subprocess.run(command, capture_output=True, text=True, errors="replace")
    if temp.is_file():
        temp.replace(dest)
    recorded = dict(url=url, method=method, params=params, accessed_utc=datetime.now(timezone.utc).isoformat(),
                    http_status=result.stdout.strip(), exit_code=result.returncode, stderr=result.stderr.strip())
    meta.write_text(json.dumps(recorded, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(name, recorded["http_status"], result.returncode, dest.stat().st_size if dest.is_file() else 0, flush=True)
    return dest


def fetch_all(main, genes):
    source = main / "sources"
    string = PLAN["STRING"]
    base = string["base"] + "/api/tsv/"
    symbols = [r["symbol"] for r in genes]
    jobs = [
        ("DAVID_chart.html", PLAN["DAVID"]["launch_url"],
         {"type":"ENTREZ_GENE_ID","ids":",".join(r["entrez_id"] for r in genes),
          "tool":"chartReport","annot":",".join(PLAN["DAVID"]["categories"])}, "GET"),
        ("STRING_mapping.tsv", base+"get_string_ids",
         {"identifiers":"\r".join(symbols),"species":9606,"limit":1,"echo_query":1,
          "caller_identity":"Chen2019_course_reproduction"}, "POST"),
        ("Cytoscape_release.json","https://api.github.com/repos/cytoscape/cytoscape/releases/tags/3.10.5",None,"GET"),
        ("cytoHubba_app.html","https://apps.cytoscape.org/apps/cytohubba",None,"GET"),
    ]
    for category,library in PLAN["enrichment_fallback"].items():
        if category in ("GO_BP","GO_CC","GO_MF","KEGG"):
            jobs.append((f"{category}.gmt","https://maayanlab.cloud/Enrichr/geneSetLibrary",
                         {"mode":"text","libraryName":library},"GET"))
    with ThreadPoolExecutor(max_workers=8) as pool:
        futures = [pool.submit(fetch,source,*job) for job in jobs]
        for future in futures:
            future.result()
    mapping = rows(source / "STRING_mapping.tsv")
    assert mapping and {"queryIndex","stringId","preferredName"} <= mapping[0].keys()
    assert all(r["stringId"].startswith("9606.") for r in mapping)
    ids = sorted({r["stringId"] for r in mapping})
    fetch(source,"STRING_network.tsv",base+"network",
          {"identifiers":"\r".join(ids),"species":9606,"required_score":400,
           "network_type":"functional","add_nodes":0,"caller_identity":"Chen2019_course_reproduction"},"POST")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", default="stage3", nargs="?")
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    main, _ = locations(args.run)
    genes = lock_inputs(main)
    if args.fetch:
        fetch_all(main, genes)
