"""使用独立 Cytoscape 会话导入 STRING 网络并保存 CYS。"""
import argparse
import json
from urllib.request import build_opener, ProxyHandler, Request
from zipfile import ZipFile

from stage3_sources import locations, rows


def save_session(run, port):
    main, *_ = locations(run)
    output = main / "Chen2019_STRING12.cys"
    if output.exists():
        raise FileExistsError(output)
    opener = build_opener(ProxyHandler({}))

    def request(path, payload=None):
        body = json.dumps(payload).encode() if payload is not None else None
        req = Request(f"http://127.0.0.1:{port}/v1" + path, data=body,
                      headers={"Content-Type": "application/json"})
        with opener.open(req, timeout=90) as response:
            data = response.read()
            return json.loads(data) if data else None

    version = request("/version")
    if request("/networks"):
        raise RuntimeError("请在空白的专用 Cytoscape 会话中运行。")
    nodes = rows(main / "STRING_nodes.tsv")
    edges = rows(main / "STRING_edges.tsv")
    sub_layout = {r["symbol"]: (r["x"], r["y"]) for r in rows(main / "STRING_Degree_top10_layout.tsv")}

    def import_network(name, subset=None):
        selected = [r for r in nodes if subset is None or r["symbol"] in subset]
        names = {r["symbol"] for r in selected}
        edge_set = [e for e in edges if e["source"] in names and e["target"] in names]
        node_elements = []
        for r in selected:
            x, y = (r["x"], r["y"]) if subset is None else subset[r["symbol"]]
            attributes = {k: r[k] for k in ("direction", "entrez_id", "string_id", "mapping_status", "interaction_status", "mcc")}
            attributes.update({k: int(r[k]) for k in ("degree", "degree_rank", "mcc_rank", "degree_top10") if r[k] != ""})
            attributes.update(id=r["symbol"], name=r["symbol"])
            node_elements.append({"data": attributes, "position": {"x": 650 * float(x), "y": -650 * float(y)}})
        edge_elements = [
            {"data": {"id": f"edge-{i}", "source": r["source"], "target": r["target"],
                      "interaction": "functional association", "combined_score": float(r["combined_score"])}}
            for i, r in enumerate(edge_set)
        ]
        payload = {"data": {"name": name}, "elements": {"nodes": node_elements, "edges": edge_elements}}
        suid = request("/networks?collection=Chen2019_STRING12", payload)["networkSUID"]
        tracked = request(f"/networks/{suid}")
        counts = {kind: len(tracked["elements"][kind]) for kind in ("nodes", "edges")}
        if counts != {"nodes": len(selected), "edges": len(edge_set)}:
            raise RuntimeError(f"CyREST 导入数量核对失败 {counts}")
        return {"name": name, "SUID": suid, **counts}

    full = import_network("STRING 12.0 | 202 inputs | score >= 0.4")
    subset = import_network("Degree Top10 | induced subnetwork", sub_layout)
    saved = request("/commands/session/save%20as", {"file": str(output)})
    with ZipFile(output) as archive:
        if archive.testzip() is not None:
            raise RuntimeError("CYS 会话 CRC 验证失败")
        session_entries = len(archive.namelist())
    audit = {
        "session": output.name, "version": version, "networks": [full, subset],
        "status": "Cytoscape 3.10.5 已导入完整网络及 Degree Top10 子网络并通过 CyREST 保存 CYS",
        "ranking": "NetworkX 3.5，采用锁定规则及同一 STRING 网络",
        "cytohubba": "已部署官方 0.1 App，当前没有插件计算的排名证据",
        "session_entries": session_entries, "save_response": saved,
    }
    (main / "Cytoscape_execution.json").write_text(json.dumps(audit, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(audit, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", nargs="?", default="stage3")
    parser.add_argument("--port", type=int, default=12438)
    args = parser.parse_args()
    save_session(args.run, args.port)


