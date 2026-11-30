"""GO enrichment with the tested genes as background (hypergeometric, BH, as clusterProfiler::enricher), using the gene-GO
memberships returned by TriticeaeExpDB for the list of tested genes. Same term filter as the tool (its own table)."""
import csv,glob
from scipy.stats import hypergeom,false_discovery_control as bh
csv.field_size_limit(10**9)
rd=lambda f:list(csv.DictReader(open(f,encoding="utf-8"),delimiter="\t"))
ids=lambda f:set(open(f).read().split()[1:])
for sp in("speltoides","mutica"):
    t=rd(f"results/tables_{sp}_tested.tsv"); mem={r["ID"]:(r["ONTOLOGY"],r["Description"],set(r["geneID"].split("/"))) for r in t}
    N=int(t[0]["GeneRatio"].split("/")[1]); U=set().union(*[m[2] for m in mem.values()])
    print(sp,"annotated tested (tool)",N,"in terms",len(U),"min/max term",min(len(m[2]) for m in mem.values()),max(len(m[2]) for m in mem.values()))
    for s in("MKT_BS","impMKT_BS","BS_union"):
        # candidates annotated
        g=rd(f"results/tables_{sp}_{s}.tsv"); n=int(g[0]["GeneRatio"].split("/")[1]); c=ids(f"lists/{sp}_{s}.txt")
        for mn in(1,10):
            o=[]
            for k,(on,d,m) in mem.items():
                a=len(m&c)
                if a and len(m)>=mn: o.append([on,k,d,f"{a}/{n}",f"{len(m)}/{N}",hypergeom.sf(a-1,N,len(m),n),"/".join(sorted(m&c))])
            q=bh([x[5] for x in o]); 
            for x,y in zip(o,q): x.insert(6,y)
            o.sort(key=lambda x:x[5])
            print("  ",s,"min size",mn,"ncand annotated",n,"of",len(c),"terms",len(o),"padj<.05:",sum(x[6]<.05 for x in o))
            for x in o[:3]: print("      ",x[1],x[2][:50],x[3],x[4],f"{x[5]:.2g} {x[6]:.3g}",x[7] if sp=="mutica" else "")
            if mn==10: csv.writer(open(f"results/tested_background_{sp}_{s}.tsv","w",newline="",encoding="utf-8"),delimiter="\t").writerows([["ONTOLOGY","ID","Description","GeneRatio","BgRatio","pvalue","p.adjust","geneID"]]+o)
