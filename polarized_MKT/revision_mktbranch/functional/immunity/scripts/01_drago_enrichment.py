"""DRAGO3 immunity-domain enrichment: old reproduction (published sets, Drago_3.Rmd logic) and mktbranch candidates.
Immunity-related = gene present in DRAGO3 output (*_immunity_all_domains_with_counts_header.txt); variant + LRR classification.
Universe = genes tested by BS MKT or BS impMKT. Fisher two-sided (as in the Rmd) and one-sided. Run from functional/immunity/."""
import csv,sys,collections
from scipy.stats import fisher_exact
sys.stdout.reconfigure(encoding='utf-8')
B='../../../../../../'                 # -> MKT_2024/
I=B+'article/Immunity_enrichment/'; P='../../../'
T=lambda v:v=='True'
def new(sp):
    g=[r for r in csv.DictReader(open(P+f'results/four_species/genes_{sp}.tsv'),delimiter='\t') if r['status']=='OK']
    t={r['gene_id'] for r in g if T(r['tested_MKT_BS']) or T(r['tested_impMKT_BS'])}
    c={r['gene_id'] for r in g if (T(r['tested_MKT_BS']) and T(r['candidate_raw_MKT_BS'])) or (T(r['tested_impMKT_BS']) and T(r['candidate_raw_impMKT_BS']))}
    return t,c
def old(sp):
    S=B+f'MKT_branch_specific/Tables/{sp.capitalize()}/{sp}_stats.csv'
    t={r['gene_id'] for r in csv.DictReader(open(S)) if 'ANALYZABLE' in (r['branch_specific_MKT'],r['branch_specific_impMKT'])}
    c={l.split('\t')[0] for l in list(open(B+f'article/{sp}_bs_candidates.tsv'))[1:]}
    return t,c
out=[];hits=[]
for sp in('speltoides','mutica'):
    dom={}
    for r in csv.DictReader(open(I+f'{sp}_immunity_all_domains_with_counts_header.txt'),delimiter='\t'): dom[r['gene_id']]=r['domain_counts']
    cls=collections.defaultdict(set)
    for l in open(I+f'{sp}_immunity.txt'):
        x=l.rstrip('\n').split('\t'); cls[x[0]].add(x[1])
    lrr={l.split(';')[0]:l.split(';')[1] for l in open(I+f'LRR_classification_{sp}.csv')}
    for setn,(t,c) in (('published',old(sp)),('mktbranch',new(sp))):
        for imm_n,imm in (('DRAGO3',set(dom)),('DRAGO3+LRRclass',set(dom)|set(lrr))):
            c2=c&t; a=len(c2&imm); b=len(c2)-a; ci=len((t-c2)&imm); d=len(t-c2)-ci
            o,p2=fisher_exact([[a,b],[ci,d]]); _,p1=fisher_exact([[a,b],[ci,d]],alternative='greater')
            out.append(dict(species=sp,sets=setn,immunity=imm_n,n_tested=len(t),n_cand=len(c2),cand_imm=a,pct_cand=round(100*a/len(c2),2),other_imm=ci,pct_other=round(100*ci/(len(t)-len(c2)),2),OR=round(o,2),p_two_sided=p2,p_one_sided=p1))
            if setn=='mktbranch' and imm_n=='DRAGO3':
                for g in sorted(c2&imm): hits.append(dict(species=sp,gene=g,drago_class=','.join(sorted(cls[g])),domains=dom[g],LRR_class=lrr.get(g,'')))
        print(sp,setn,'cand not in tested:',len(c-t))
for o in out: print(*o.values())
w=csv.DictWriter(open('results/drago_enrichment.tsv','w',newline=''),list(out[0]),delimiter='\t');w.writeheader();w.writerows(out)
w=csv.DictWriter(open('results/drago_candidates.tsv','w',newline=''),list(hits[0]),delimiter='\t');w.writeheader();w.writerows(hits)
for h in hits: print(h)
