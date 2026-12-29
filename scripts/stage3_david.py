"""使用 DAVID 官方链接启动会话，并保留结果页所用的公开 JSON 回包。"""
import argparse
import json
import subprocess
import tempfile
from datetime import datetime, timezone
from urllib.parse import parse_qs, urlencode, urlparse

from stage3_sources import COHORTS, PLAN, S2, locations, rows, write

HOST = "https://davidbioinformatics.nih.gov"


class Session:
    def __init__(self, folder, cookie):
        self.folder = folder
        self.cookie = cookie

    def request(self, name, route, params, method="GET", json_file=None, form=None):
        dest = self.folder / name
        url = HOST + route + "?" + urlencode(params)
        command = ["curl.exe","--ssl-revoke-best-effort","-sS","--location","--max-time","120",
             "--cookie",self.cookie,"--cookie-jar",self.cookie,"--output",str(dest),
             "--write-out","%{http_code}\n%{url_effective}","-X",method,url]
        if json_file:
            command += ["--header","Content-Type: application/json","--data-binary","@"+str(json_file)]
        if form:
            command += ["--data",urlencode(form)]
        result = subprocess.run(command,capture_output=True,text=True,errors="replace")
        status, _, final = result.stdout.partition("\n")
        meta = dict(url=HOST+route, params=params, method=method,
                    payload_file=json_file.name if json_file else None, form=form,
                    effective_url=final.strip(), status=status,
                    exit_code=result.returncode, time_utc=datetime.now(timezone.utc).isoformat(),
                    stderr=result.stderr.strip())
        dest.with_name(name+".http.json").write_text(json.dumps(meta,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
        print(name,status,result.returncode,dest.stat().st_size if dest.is_file() else 0,flush=True)
        return meta

    def get(self,name,route,params):
        return self.request(name,route,params)


def run(main, custom=False):
    source = main / "sources"
    genes = rows(main / "common_DEG_locked.tsv")
    config = PLAN["DAVID"]
    with tempfile.NamedTemporaryFile() as jar:
        cookie_name = jar.name
    try:
        session = Session(source,cookie_name)
        launch = session.get("DAVID_custom_launch.html" if custom else "DAVID_session_chart.html","/api.jsp",
                             dict(type="ENTREZ_GENE_ID",ids=",".join(r["entrez_id"] for r in genes),
                                  tool="chartReport",annot=",".join(config["categories"]),ease=1,count=1))
        final = parse_qs(urlparse(launch["effective_url"]).query)
        annot = final.get("annot",[""])[0]
        if not annot or not all(part.isdigit() for part in annot.split(",")):
            raise ValueError("官方引导没有返回可用的数值注释类别 ID")
        if custom:
            custom_chart(main,session,annot)
            return
        for action in ("getCurrentListName","getCurrentPopulationName","getCurrentListDIDCount",
                       "getCurrentList","getCurrentPopulation","getCurrentPopulationDIDCount"):
            session.get("DAVID_"+action+".json","/listManager",dict(action=action))
        session.get("DAVID_default_chart.json","/getAnnotationChart",dict(annot=annot,ease=1,count=1))
    finally:
        from pathlib import Path
        Path(cookie_name).unlink(missing_ok=True)


def custom_chart(main,session,annot):
    bg = {r["symbol"] for r in rows(main/"four_cohort_tested_background.tsv")}
    ids = {gene:set() for gene in bg}
    geo = COHORTS[:-1]
    for r in rows(S2/"intersection_R/gene_index.tsv"):
        symbol=r["canonical_symbol"]
        if symbol in bg and r["cohort"] in geo and r["harmonization_status"]=="accepted":
            ids[symbol].add(r["gene_id"])
    assert all(len(group)==1 and next(iter(group)).isdigit() for group in ids.values())
    records=[dict(symbol=g,entrez_id=next(iter(ids[g]))) for g in sorted(ids)]
    assert len({r["entrez_id"] for r in records})==len(bg)
    folder=session.folder
    write(main/"four_cohort_background_Entrez.tsv",records,["symbol","entrez_id"])
    payload=dict(taxonid=9606,identifiers="\n".join(r["entrez_id"] for r in records),
                 list_type=1,list_name="Chen2019_four_cohort_tested",expression=None,numeric_namespace="ENTREZ_GENE_ID")
    body=folder/"DAVID_custom_background_request.json"
    body.write_text(json.dumps(payload)+"\n",encoding="utf-8")
    converted_name="DAVID_custom_background_converted.json"
    response=session.request(converted_name,"/REST/convertToDAVIDListJSONLower",{},"PUT",json_file=body)
    assert response["status"]=="200" and response["exit_code"]==0, "DAVID 背景解析失败"
    converted=folder/converted_name
    details=json.loads(converted.read_bytes())
    assert details["list_type"]==1 and details["taxon_id"]==9606 and details["data"]
    response=session.request("DAVID_custom_background_add.json","/listManager",dict(action="addList"),
                             "PUT",json_file=converted)
    assert response["status"]=="200" and response["exit_code"]==0, "DAVID 背景上传失败"
    name="DAVID_custom_population_options.json"
    session.get(name,"/listManager",dict(action="getAllPopulationNames"))
    options=json.loads((folder/name).read_bytes())
    position=options.index(payload["list_name"])
    session.request("DAVID_custom_population_select.json","/listManager",dict(action="setCurrentPopulation"),
                    "POST",form=dict(position=position))
    name="DAVID_custom_population_name.json"
    session.get(name,"/listManager",dict(action="getCurrentPopulationName"))
    assert json.loads((folder/name).read_bytes())==payload["list_name"]
    session.get("DAVID_custom_list_count.json","/listManager",dict(action="getCurrentListDIDCount"))
    session.get("DAVID_custom_chart.json","/getAnnotationChart",dict(annot=annot,ease=1,count=1))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",default="stage3",nargs="?")
    parser.add_argument("--custom",action="store_true")
    options=parser.parse_args()
    main,_=locations(options.run)
    run(main,options.custom)
