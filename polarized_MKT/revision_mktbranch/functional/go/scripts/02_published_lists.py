import csv,re
for sp in ("speltoides","mutica"):
    m={r["gene_id"]:r for r in csv.DictReader(open(f"../../expression/published_sets/{sp}/branch_specific_MKT_results.tsv"),delimiter="\t")}
    for n,c in (("MKT_BS",["pos_branch_specific_MKT"]),("impMKT_BS",["pos_branch_specific_impMKT"]),("BS_union",["pos_branch_specific_MKT","pos_branch_specific_impMKT"])):
        o=sorted({re.sub(r"[.][0-9]+$","",r["gene_id"] if sp=="speltoides" else r["aestivum_ortholog"]) for r in m.values() if any(r[x]=="TRUE" for x in c)})
        o=[x for x in o if x not in("","NA")]
        open(f"lists/published_{sp}_{n}.txt","w",newline="\n").write("gene_id\n"+"\n".join(o)+"\n"); print(sp,n,len(o))
