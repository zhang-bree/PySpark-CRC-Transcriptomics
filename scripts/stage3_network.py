"""审核第二阶段输入，并用 NetworkX 对已保存的 STRING 图重建排名。"""
import argparse
import csv
import gzip
import json
import math
import sys
from collections import Counter

import numpy as np

from stage3_sources import COHORTS, PLAN, ROOT, S2, locations, rows, write


import networkx as nx


def audit_stage2(main):
    input_dir = ROOT / "data/derived/stage2/input"
    samples = rows(input_dir / "GSE74602_samples.tsv")
    raw_paths = {r["local_path"] for r in samples}
    assert len(raw_paths) == 1 and Counter(r["tissue"] for r in samples)=={"tumor":30,"normal":30}
    labels = {}
    with gzip.open(ROOT / next(iter(raw_paths)), "rt", encoding="utf-8-sig") as stream:
        for line in stream:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith(("!Sample_geo_accession\t","!Sample_source_name_ch1\t","!Sample_characteristics_ch1\t")):
                key,*vals = next(csv.reader([line],delimiter="\t"))
                labels.setdefault(key,[]).append(vals)
    sample_ids = labels["!Sample_geo_accession"][0]
    tissue_sources = dict(zip(sample_ids,labels["!Sample_source_name_ch1"][0]))
    tissue_data = next(values for values in labels["!Sample_characteristics_ch1"]
                       if all(v.lower().startswith("tissue type:") for v in values))
    categories = dict(zip(sample_ids,tissue_data))
    audited = []
    for sample in samples:
        sid = sample["sample_id"]
        source = tissue_sources[sid]
        category = categories[sid]
        expected = "tumor" if source.startswith("Primary Tumor") else "normal" if source.startswith("Normal") else ""
        assert expected == sample["tissue"] and expected in category.lower()
        audited.append(dict(sample_id=sid, publisher_source=source, publisher_characteristic=category,
                            stage2_label=expected, patient_mapping="unconfirmed"))
    write(main / "GSE74602_label_audit.tsv", audited, list(audited[0]))
    features = rows(input_dir / "GSE74602_features.tsv")
    stats = rows(S2 / "GSE74602_DE.tsv")
    assert [x["feature_id"] for x in features]==[x["feature_id"] for x in stats]
    matrix = np.memmap(input_dir / "GSE74602_gene_expression.f64",dtype="<f8",mode="r",
                       shape=(len(features),len(samples)),order="F")
    tumor = np.array([r["tissue"]=="tumor" for r in samples])
    difference = matrix[:,tumor].mean(axis=1)-matrix[:,~tumor].mean(axis=1)
    error = float(np.max(np.abs(difference-np.array([float(r["log2FC"]) for r in stats]))))
    assert error < 1e-8
    scales = {r["stage"]:r for r in rows(S2/"qc/GSE74602_quantiles.tsv") if r["sample_id"]=="ALL"}
    assert all(scales["published"][k]==scales["analysis_probe"][k] for k in
               ["min","q01","q05","q25","median","q75","q95","q99","max","neg","zero","missing"])
    stage2_plan = json.loads((ROOT / "scripts/stage2_plan.json").read_bytes())
    assert stage2_plan["geo"]["GSE74602"]["transform"]=="identity"
    focal = set(PLAN["ROC"]["AUC_reference"])
    included = {r["symbol"] for r in rows(main / "common_DEG_locked.tsv")}
    assert focal-included=={"CXCL5","CXCL11"}
    audit = []
    for cohort in COHORTS:
        records = [r for r in rows(S2 / f"{cohort}_DE.tsv") if r["symbol"] in focal]
        assert len(records)==10 and len({r["symbol"] for r in records})==10
        cut = stage2_plan["cutoffs"][cohort]
        for record in records:
            symbol=record["symbol"]
            effect=float(record["log2FC"])
            if symbol in {"CXCL5","CXCL11"}:
                assert effect>0
            audit.append(dict(symbol=symbol,cohort=cohort,effect=effect,FDR=record["FDR"],
                              passes_strict_effect=int(abs(effect)>cut["lfc"]),
                              passes_strict_FDR=int(float(record["FDR"])<cut["fdr"]),
                              stage2_direction=record["direction"],in_locked_202=int(symbol in included)))
    assert all(any(r["symbol"]==g and not r["passes_strict_effect"] for r in audit) for g in focal-included)
    write(main / "original_hubs_stage2_audit.tsv",audit,list(audit[0]))
    (main / "stage2_audit.json").write_text(json.dumps(dict(
        samples=60, tumor=30, normal=30, compared_features=len(features),
        max_abs_difference_vs_saved_GSE74602_coefficient=error, scale_min=float(scales["published"]["min"]),
        scale_median=float(scales["published"]["median"]),scale_max=float(scales["published"]["max"]),
        negative=int(scales["published"]["neg"]), transformation="identity",
        published_scale="signed GeneSpring quantile-normalized values", original_candidates_present=sorted(focal&included),
        original_candidates_absent=sorted(focal-included)),ensure_ascii=False,indent=2)+"\n",encoding="utf-8")


def ranks(graph, values, tag):
    # 生物学网络的 Hub 候选来自有相互作用的节点，孤立和未映射分别留档。
    ordered = sorted((g for g in graph if graph.degree(g)>0), key=lambda g:(-values[g],g))
    counts = Counter(values[g] for g in ordered)
    prior = {}
    output = {}
    for i,gene in enumerate(ordered,1):
        score=values[gene]
        output[gene]=dict(symbol=gene,method=tag,score=score,selection_order=i,
                          tied_rank=prior.setdefault(score,i),ties_at_score=counts[score],
                          top10=int(i<=PLAN["network"]["top"]),status="interacting")
    for gene in sorted(set(graph)-set(ordered)):
        output[gene]=dict(symbol=gene,method=tag,score=values[gene] if graph.nodes[gene]["string_id"] else "",
                          selection_order="",tied_rank="",ties_at_score="",top10=0,
                          status="isolated" if graph.nodes[gene]["string_id"] else "unmapped")
    return output


def score_mcc(graph):
    values = dict.fromkeys(graph,0)
    for clique in nx.find_cliques(graph):
        contribution = math.factorial(len(clique)-1)
        for gene in clique:
            values[gene] += contribution
    return values


def build_network(main):
    src = main/"sources"
    locked = rows(main/"common_DEG_locked.tsv")
    graph = nx.Graph()
    mappings = rows(src/"STRING_mapping.tsv")
    lookup = {}
    mapped = {}
    for hit in mappings:
        gene = locked[int(hit["queryIndex"])]["symbol"]
        assert hit["queryItem"]==gene and hit["ncbiTaxonId"]=="9606"
        protein=hit["stringId"]
        assert protein not in lookup and gene not in mapped
        lookup[protein]=gene
        mapped[gene]=hit
    lineage=[]
    for record in locked:
        gene=record["symbol"]
        hit=mapped.get(gene,{})
        audit=dict(**record,string_id=hit.get("stringId",""),preferred_name=hit.get("preferredName",""),
                   mapping_status="mapped" if hit else "unmatched")
        graph.add_node(gene,**audit)
        lineage.append(audit)
    write(main/"STRING_mapping_audit.tsv",lineage,list(lineage[0]))
    write(main/"STRING_unmatched.tsv",[r for r in lineage if not r["string_id"]],list(lineage[0]))
    raw = rows(src/"STRING_network.tsv")
    evidence = ("nscore","fscore","pscore","ascore","escore","dscore","tscore")
    edges=[]
    for record in raw:
        a,b = sorted([lookup[record["stringId_A"]],lookup[record["stringId_B"]]])
        score = float(record["score"])
        assert a!=b and score>=PLAN["STRING"]["required_score"]/1000 and not graph.has_edge(a,b)
        edge=dict(source=a,target=b,string_id_A=graph.nodes[a]["string_id"],string_id_B=graph.nodes[b]["string_id"],
                  combined_score=score,score_1000=round(1000*score),
                  **{key:float(record[key]) for key in evidence})
        graph.add_edge(a,b,**{k:v for k,v in edge.items() if k not in ("source","target")})
        edges.append(edge)
    assert edges
    write(main/"STRING_edges.tsv",sorted(edges,key=lambda r:(r["source"],r["target"])),list(edges[0]))
    demo=nx.Graph([("a","b"),("a","c"),("b","c"),("a","d")])
    assert score_mcc(demo)==dict(a=3,b=2,c=2,d=1)
    deg=ranks(graph,dict(graph.degree()),"Degree")
    clique=ranks(graph,score_mcc(graph),"MCC")
    for name,data in (("Degree",deg),("MCC",clique)):
        top=list(data.values())
        write(main/f"STRING_{name}_rank.tsv",top,list(top[0]))
    connected=[g for g in graph if graph.degree(g)>0]
    seed=PLAN["network"]["layout_seed"]
    components=sorted(nx.connected_components(graph.subgraph(connected)),key=lambda c:(-len(c),min(c)))
    pos=nx.spring_layout(graph.subgraph(components[0]),seed=seed,iterations=180,scale=.93)
    for i,component in enumerate(components[1:]):
        small=nx.spring_layout(graph.subgraph(component),seed=seed,iterations=90,scale=.056)
        for gene,(x,y) in small.items():
            pos[gene]=(-.87+.25*(i%7)+x,-1.03+.17*(i//7)+y)
    isolated=sorted(set(graph)-set(connected))
    for i,gene in enumerate(isolated):
        pos[gene]=(1.28+0.15*(i%3),0.95-0.09*(i//3))
    node_table=[]
    for gene,attrs in sorted(graph.nodes(data=True)):
        d,m=deg[gene],clique[gene]
        node=dict(**attrs,interaction_status=d["status"],degree=graph.degree(gene),
                  mcc=m["score"],degree_rank=d["selection_order"],mcc_rank=m["selection_order"],
                  degree_tied_rank=d["tied_rank"],mcc_tied_rank=m["tied_rank"],
                  degree_top10=d["top10"],mcc_top10=m["top10"],x=float(pos[gene][0]),y=float(pos[gene][1]))
        attrs.update(node)
        node_table.append(node)
    write(main/"STRING_nodes.tsv",node_table,list(node_table[0]))
    nx.write_graphml(graph,main/"STRING_network.graphml")
    degree_top={g for g in deg if deg[g]["top10"]}
    mcc_top={g for g in clique if clique[g]["top10"]}
    hub_graph=graph.subgraph(degree_top)
    nx.write_graphml(hub_graph,main/"STRING_Degree_top10.graphml")
    hub_pos=nx.circular_layout(sorted(degree_top))
    write(main/"STRING_Degree_top10_layout.tsv",[
        dict(symbol=g,x=float(pos[0]),y=float(pos[1])) for g,pos in hub_pos.items()],["symbol","x","y"])
    compare=[]
    for gene in PLAN["ROC"]["AUC_reference"]:
        d,m = deg.get(gene,{}),clique.get(gene,{})
        compare.append(dict(symbol=gene,in_common_DEG=int(gene in graph),status=d.get("status","not_in_locked_DEG"),
                            degree=d.get("score",""),degree_rank=d.get("selection_order",""),
                            degree_tied_rank=d.get("tied_rank",""),degree_top10=d.get("top10",0),
                            MCC=m.get("score",""),MCC_rank=m.get("selection_order",""),
                            MCC_tied_rank=m.get("tied_rank",""),MCC_top10=m.get("top10",0)))
    write(main/"original_hubs_network_comparison.tsv",compare,list(compare[0]))
    audit=dict(networkx=nx.__version__,species=9606,**PLAN["STRING"],input=len(graph),mapped=len(mapped),
               unmatched=len(graph)-len(mapped),interacting=len(connected),edges=len(edges),
               mapped_isolates=len(mapped)-len(connected),
               interacting_direction=dict(Counter(graph.nodes[g]["direction"] for g in connected)),
               original_in_degree=sorted(degree_top & set(PLAN["ROC"]["AUC_reference"])),
               original_in_mcc=sorted(mcc_top & set(PLAN["ROC"]["AUC_reference"])),
               degree_mcc_common=sorted(degree_top & mcc_top),degree_top10=list(g for g in deg if g in degree_top),
               MCC_top10=list(g for g in clique if g in mcc_top),degree_top10_edges=hub_graph.number_of_edges())
    (main/"network_summary.json").write_text(json.dumps(audit,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print("STRING",len(mapped),"mapped,",len(connected),"interacting,",len(edges),"edges",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",default="stage3",nargs="?")
    main,_=locations(parser.parse_args().run)
    audit_stage2(main)
    build_network(main)
