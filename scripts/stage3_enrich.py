"""整理 DAVID 官方结果，准备同一背景问题的可复现替代分析。"""
import argparse
import json
import math
import re
from collections import Counter

from stage3_sources import PLAN, locations, rows, write

CATEGORIES = dict(GOTERM_BP_DIRECT="GO_BP", GOTERM_CC_DIRECT="GO_CC",
                  GOTERM_MF_DIRECT="GO_MF", KEGG_PATHWAY="KEGG")
TARGETS = [
    ("GO_BP","GO:0030198","extracellular matrix organization"),
    ("GO_BP","GO:0002576","platelet degranulation"),
    ("GO_BP","GO:0009611","response to wounding"),
    ("GO_BP","GO:0022617","extracellular matrix disassembly"),
    ("KEGG","hsa04610","Complement and coagulation cascades"),
    ("KEGG","hsa04512","ECM-receptor interaction"),
    ("KEGG","hsa00600","Sphingolipid metabolism"),
]
COLS = ["method","background","category","term_id","term","count","query_total","term_background",
        "background_total","fold_enrichment","p","BH_FDR","software_FDR","fisher_p",
        "nominal_pass","BH_pass","hit_symbols","hit_entrez"]


def flags(p,bh,k):
    return dict(nominal_pass=int(k>2 and p<.05),BH_pass=int(k>2 and bh<.05))


def collect_david(source,prefix,genes,background):
    raw_path=source/f"DAVID_{prefix}_chart.json"
    http=json.loads(raw_path.with_name(raw_path.name+".http.json").read_bytes())
    assert http["status"]=="200" and http["exit_code"]==0
    raw=json.loads(raw_path.read_bytes())
    assert isinstance(raw,list) and {r["categoryName"] for r in raw}==CATEGORIES.keys()
    by_id={r["entrez_id"]:r["symbol"] for r in genes}
    output=[]
    for term in raw:
        cat=CATEGORIES[term["categoryName"]]
        raw_name=term["termNameRaw"]
        if cat=="KEGG":
            identifier,_,name=raw_name.partition(":")
            assert re.fullmatch(r"hsa\d{5}",identifier), raw_name
        else:
            identifier,_,name=raw_name.partition("~")
            assert re.fullmatch(r"GO:\d{7}",identifier), raw_name
        hit_list=set(str(term["userIds"]).split(","))-{""}
        assert hit_list <= by_id.keys() and len(hit_list)==term["LH"], raw_name
        p,bh=float(term["ease"]),float(term["benjamini"])
        assert 0<=p<=1 and 0<=bh<=1
        output.append(dict(method="DAVID_EASE",background=background,category=cat,term_id=identifier,term=name,
                           count=term["LH"],query_total=term["LT"],term_background=term["PH"],
                           background_total=term["PT"],fold_enrichment=term["foldEnrichment"],
                           p=p,BH_FDR=bh,software_FDR=term["fdr"],fisher_p=term["fisher"],
                           **flags(p,bh,term["LH"]),hit_symbols=";".join(sorted(by_id[i] for i in hit_list)),
                           hit_entrez=";".join(sorted(hit_list))))
    assert len({(r["category"],r["term_id"]) for r in output})==len(output)
    return sorted(output,key=lambda r:(r["category"],r["p"],r["term_id"]))


def summarize(table):
    output=[]
    for c in CATEGORIES.values():
        group=[r for r in table if r["category"]==c]
        assert group and len({r["query_total"] for r in group})==len({r["background_total"] for r in group})==1
        output.append(dict(method=group[0]["method"],background=group[0]["background"],category=c,
                           returned_terms=len(group),query_annotated=group[0]["query_total"],
                           effective_background=group[0]["background_total"],
                           nominal_hits=sum(r["nominal_pass"] for r in group),BH_hits=sum(r["BH_pass"] for r in group)))
    return output


def load_gmt(source,category):
    names=[f"{category}_complete.gmt",f"{category}.gmt"]
    for name in names:
        path=source/name
        if not path.is_file(): continue
        status=json.loads(path.with_name(name+".http.json").read_bytes())
        if status["exit_code"]==0 and status["http_status"]=="200":
            break
    else:
        raise ValueError(f"{category} 没有通过下载完整性检查")
    library={}
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        parts=line.split("\t")
        assert len(parts)>2
        label,*symbols=parts
        members={s.split(",",1)[0].strip().upper() for s in symbols[1:] if s.strip()}
        assert members and label not in library
        library[label]=members
    return library


def upper_tail(k,n,K,N):
    if k<=0: return 1.
    numerator=sum(math.comb(K,i)*math.comb(N-K,n-i)
                  for i in range(max(k,n-(N-K)),min(n,K)+1))
    return numerator/math.comb(N,n)


def fallback(main,sens,genes):
    pool={r["symbol"] for r in rows(main/"four_cohort_tested_background.tsv")}
    focus={r["symbol"] for r in genes}
    by_symbol={r["symbol"]:r["entrez_id"] for r in genes}
    stats={}
    backgrounds=[]
    for use_custom in (False,True):
        name="Enrichr_four_cohort" if use_custom else "Enrichr_library_genes"
        output=[]
        for cat in CATEGORIES.values():
            library=load_gmt(main/"sources",cat)
            universe=set().union(*library.values())
            if use_custom: universe &= pool
            for gene in sorted(universe):
                backgrounds.append(dict(background=name,category=cat,symbol=gene))
            query=focus & universe
            N,n=len(universe),len(query)
            group=[]
            for term,members in library.items():
                annotated=members&universe
                if not annotated: continue
                hit=annotated & query
                k,K=len(hit),len(annotated)
                match=re.search(r"\((GO:\d+)\)$",term)
                term_id=match[1] if match else ""
                label=term[:match.start()].strip() if match else term
                p=upper_tail(k,n,K,N)
                group.append(dict(method="Enrichr_GMT_hypergeometric",background=name,category=cat,term_id=term_id,
                                  term=label,count=k,query_total=n,term_background=K,background_total=N,
                                  fold_enrichment=k*N/(n*K),p=p,software_FDR="",fisher_p=p,
                                  hit_symbols=";".join(sorted(hit)),hit_entrez=";".join(sorted(by_symbol[g] for g in hit))))
            group.sort(key=lambda r:(r["p"],r["term"]))
            prior=1.
            for i in range(len(group),0,-1):
                row=group[i-1]
                prior=min(prior,row["p"]*len(group)/i)
                row.update(BH_FDR=prior,**flags(row["p"],prior,row["count"]))
            output.extend(group)
        stats[name]=output
        write(sens/f"{name}_full_enrichment.tsv",output,COLS)
    write(sens/"Enrichr_effective_background_members.tsv",backgrounds,["background","category","symbol"])
    return stats


def target_row(table,category,identifier,label):
    for r in table:
        if r["category"]==category and (r["term_id"]==identifier or r["term"].casefold()==label.casefold()):
            return r
    return {}


def run(main,sens):
    source=main/"sources"
    genes=rows(main/"common_DEG_locked.tsv")
    selected=json.loads((source/"DAVID_getCurrentList.json").read_bytes())
    population=json.loads((source/"DAVID_getCurrentPopulationName.json").read_bytes())
    assert population=="Homo sapiens" and selected["taxon_id"]==9606 and selected["list_type"]==0
    hits={entry[1]:entry for entry in selected["data"]}
    record=[]
    for gene in genes:
        d=hits.get(gene["entrez_id"])
        record.append(dict(**gene,david_id=d[3] if d else "",mapped=int(bool(d)),
                           david_gene_name=d[4] if d else ""))
    write(main/"DAVID_foreground_mapping.tsv",record,list(record[0]))
    write(main/"DAVID_foreground_unmapped.tsv",[r for r in record if not r["mapped"]],list(record[0]))
    primary=collect_david(source,"default",genes,"Homo sapiens (DAVID default)")
    write(main/"DAVID_GO_KEGG_full.tsv",primary,COLS)
    pop=summarize(primary)
    write(main/"DAVID_default_background_summary.tsv",pop,list(pop[0]))
    status={"primary":"DAVID_EASE","population":population,"mapped":len(hits),"input":len(genes),"categories":pop}
    custom=source/"DAVID_custom_chart.json"
    if custom.is_file():
        background=json.loads((source/"DAVID_custom_population_name.json").read_bytes())
        assert background=="Chen2019_four_cohort_tested"
        mapped=json.loads((source/"DAVID_custom_background_converted.json").read_bytes())
        records=json.loads((source/"DAVID_custom_list_count.json").read_bytes())
        assert records["count"]==len(hits)
        ctable=collect_david(source,"custom",genes,background)
        summary=summarize(ctable)
        original=rows(main/"four_cohort_background_Entrez.tsv")
        accepted={entry[1]:entry[3] for entry in mapped["data"]}
        mapping=[dict(**entry,david_id=accepted.get(entry["entrez_id"],""),
                      mapped=int(entry["entrez_id"] in accepted)) for entry in original]
        write(sens/"DAVID_custom_background_mapping.tsv",mapping,list(mapping[0]))
        write(sens/"DAVID_custom_GO_KEGG_full.tsv",ctable,COLS)
        status.update(sensitivity="DAVID_EASE",background_submitted=len(original),
                      background_mapped=len(accepted),sensitivity_categories=summary)
    else:
        # 若官方自定义背景确实失败，用同一套 GMT 对两种背景都计算，避免将工具变化混进背景对照。
        alternate=fallback(main,sens,genes)
        ctable=alternate["Enrichr_four_cohort"]
        status.update(sensitivity="Enrichr_GMT_hypergeometric",
                      sensitivity_categories=summarize(ctable),
                      supplemental_default_categories=summarize(alternate["Enrichr_library_genes"]))
    comparison=[]
    for category,identifier,label in TARGETS:
        observed=target_row(primary,category,identifier,label)
        alt=target_row(ctable,category,identifier,label)
        state=("BH_and_nominal_support" if observed.get("BH_pass") else
               "nominal_only_partial_support" if observed.get("nominal_pass") else "not_reproduced")
        comparison.append(dict(category=category,term_id=identifier,reference_term=label,
                               status=state,main_row_available=int(bool(observed)),
                               main_count=observed.get("count",""),main_p=observed.get("p",""),
                               main_BH_FDR=observed.get("BH_FDR",""),main_hits=observed.get("hit_symbols",""),
                               sensitivity_method=status["sensitivity"],sensitivity_row_available=int(bool(alt)),
                               sensitivity_count=alt.get("count",""),sensitivity_p=alt.get("p",""),
                               sensitivity_BH_FDR=alt.get("BH_FDR",""),sensitivity_hits=alt.get("hit_symbols","")))
    write(main/"enrichment_original_comparison.tsv",comparison,list(comparison[0]))
    (main/"enrichment_summary.json").write_text(json.dumps(status,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print("R4",len(primary),"DAVID rows; sensitivity:",status["sensitivity"],len(ctable),"rows",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",default="stage3",nargs="?")
    main,sens=locations(parser.parse_args().run)
    run(main,sens)
