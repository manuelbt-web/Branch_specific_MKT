"""Old PRGdb BLAST tables (web BLAST on the published candidates): reproduce the 28/19 best hits and check which
mktbranch candidates are already covered. Criteria: E<=1e-5, identity>=65, alignment>=50, best hit = lowest E-value."""
import csv,sys,re
sys.stdout.reconfigure(encoding='utf-8')
B='../../../../../../'; P='../../../'
T=lambda v:v=='True'
F={'speltoides':['Speltoides/blast_prgdb_part1.csv','Speltoides/blast_prgdb_part2.csv'],'mutica':['Mutica/blast_prgdb.csv']}
for sp,fs in F.items():
    rows=[r for f in fs for r in csv.DictReader(open(B+'MKT_branch_specific/Tables/'+f,encoding='utf-8'))]
    for r in rows: r['q']=r['Query'].split()[0]
    Q={r['q'] for r in rows}
    ok=[r for r in rows if float(r['E-value'])<=1e-5 and float(r['Identity (%)'])>=65 and int(r['Alignment length'])>=50]
    best={}
    for r in sorted(ok,key=lambda r:float(r['E-value'])): best.setdefault(r['q'],r)
    old={l.split('\t')[0] for l in list(open(B+f'article/{sp}_bs_candidates.tsv'))[1:]}
    g=[r for r in csv.DictReader(open(P+f'results/four_species/genes_{sp}.tsv'),delimiter='\t') if r['status']=='OK']
    new={r['gene_id'] for r in g if (T(r['tested_MKT_BS']) and T(r['candidate_raw_MKT_BS'])) or (T(r['tested_impMKT_BS']) and T(r['candidate_raw_impMKT_BS']))}
    print(sp,'queries',len(Q),'old cand',len(old),'old cand queried',len(old&Q),'best hits (all queries)',len(best),'best hits old cand',len(set(best)&old))
    print('   new cand',len(new),'already queried',len(new&Q),'with best hit',len(new&set(best)),'to BLAST',len(new-Q))
    for q in sorted(new&set(best)): r=best[q]; print('     ',q,r['Identity (%)'],r['Alignment length'],r['E-value'],re.sub(r'\s+',' ',r['PRGdbID_GeneName'])[:110])
