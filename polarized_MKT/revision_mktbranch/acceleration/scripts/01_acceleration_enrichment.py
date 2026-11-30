"""Candidates x CODEML branch-model acceleration (LRT p<0.05 chi2 df=1 and omega > omega_M0, as in high_dn_ds.Rmd).
LRT from the published tables (article/high_dn) and, as a check, from the codeml re-run (revision_G3/outputs/codeml).
Universe = genes tested by BS MKT or BS impMKT (published Rmd: analyzable) with a usable LRT. Run from acceleration/."""
import csv,re
from scipy.stats import chi2,fisher_exact
A="../../../../"
rd=lambda f,d="\t":list(csv.DictReader(open(f,encoding="utf-8"),delimiter=d))
norm=lambda g:re.sub(r"[.][0-9]+$","",g.replace("transcript:",""))
T=lambda v:v in("True","TRUE","true","1")
def fl(x):
    try: return float(x)
    except: return None
def old(sp):
    o={}
    for r in rd(A+f"high_dn/divergence_table_{sp}."+("tsv" if sp=="speltoides" else "txt")):
        if r["species"]!=sp: continue
        w,m,a,b=(fl(r[k]) for k in("omega","omega_m0","lnL_branch_model","lnL_m0_model"))
        if None in(w,m,a,b): continue
        o[norm(r["id_gene"])]=(chi2.sf(2*(a-b),1),w>m,w,m)
    return o
def rerun(sp):
    o={}
    for r in rd(A+f"Scripts/revision_G3/outputs/reevaluation_A_vs_B/{sp}/tables/shortlist_01_per_gene_all_tests.tsv"):
        w,m,a,b=(fl(r[k]) for k in("omega_F","omega_B","lnL_br","lnL_m0"))
        if None in(w,m,a,b): continue
        o[norm(r["gene_id"])]=(chi2.sf(2*(a-b),1),w>m,w,m)
    return o
def pub(sp):
    d=rd(f"../expression/published_sets/{sp}/branch_specific_MKT_results.tsv"); n=lambda c:{norm(r["gene_id"]) for r in d if r[c]=="TRUE"}
    t={norm(r["gene_id"]) for r in d if r["branch_specific_MKT"]=="ANALYZABLE" or r["branch_specific_impMKT"]=="ANALYZABLE"}
    M,I=n("pos_branch_specific_MKT"),n("pos_branch_specific_impMKT"); return t,{"MKT":M,"impMKT":I,"union":M|I}
def new(sp):
    g=[r for r in rd(f"../../results/four_species/genes_{sp}.tsv") if r["status"]=="OK"]; n=lambda c:{norm(r["gene_id"]) for r in g if T(r[c])}
    M,I=n("candidate_raw_MKT_BS"),n("candidate_raw_impMKT_BS"); return n("tested_MKT_BS")|n("tested_impMKT_BS"),{"MKT":M,"impMKT":I,"union":M|I}
out=[]; genes=[]
for sp in("speltoides","mutica"):
    for ln,L in(("published_codeml",old(sp)),("codeml_rerun",rerun(sp))):
        for cn,(t,S) in(("published_sets",pub(sp)),("mktbranch",new(sp))):
            for u_n,U in(("tested",t),("tested_with_LRT",t&set(L))):
                acc={g for g in U if g in L and L[g][0]<.05 and L[g][1]}
                for s,c in S.items():
                    c=c&U; a=len(c&acc); tab=[[a,len(c)-a],[len(acc)-a,len(U)-len(acc)-len(c)+a]]
                    o2,p2=fisher_exact(tab); _,p1=fisher_exact(tab,alternative="greater")
                    out.append(dict(species=sp,lrt=ln,sets=cn,universe=u_n,cand_set=s,n_universe=len(U),n_accelerated=len(acc),n_candidates=len(c),n_overlap=a,pct_of_accelerated=round(100*a/len(acc),1),pct_of_candidates=round(100*a/len(c),1),OR=round(o2,2),p_one_sided=p1,p_two_sided=p2))
                    if cn=="mktbranch" and u_n=="tested" and s=="union":
                        print(sp,ln,"candidates without LRT:",len(c-set(L)),"tested without LRT:",len(U-set(L)))
                        for g in sorted(c&acc): genes.append(dict(species=sp,lrt=ln,gene=g,omega=L[g][2],omega_ref=L[g][3],p=L[g][0]))
w=csv.DictWriter(open("results/enrichment_acceleration.tsv","w",newline=""),list(out[0]),delimiter="\t");w.writeheader();w.writerows(out)
w=csv.DictWriter(open("results/accelerated_candidates.tsv","w",newline=""),list(genes[0]),delimiter="\t");w.writeheader();w.writerows(genes)
for o in out: print(*[f"{v:.2g}" if isinstance(v,float) and v<.01 else v for v in o.values()])
# BH on LRT within tested universe; overlap sources; LRT negative
for sp in("speltoides","mutica"):
    a,b=({r["gene"] for r in genes if r["species"]==sp and r["lrt"]==k} for k in("published_codeml","codeml_rerun")); print(sp,"accel cand",len(a),len(b),"both",len(a&b))
