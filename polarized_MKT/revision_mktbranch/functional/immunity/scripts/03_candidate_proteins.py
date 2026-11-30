"""Full reference proteins of all mktbranch candidates (union BS MKT/impMKT) of speltoides and mutica, for PRGdb/PlantASRG BLAST.
Writes candidates_all.fasta and candidates_to_blast.fasta (not covered by the old web BLAST). Usage: script <dir with <sp>/<sp>_CDS_proteins.fasta>"""
import csv,sys,re
D=sys.argv[1]; P='../../../'; B='../../../../../../'
T=lambda v:v=='True'; norm=lambda g:re.sub(r"[.][0-9]+$","",g)
old=set()
for f in ['Speltoides/blast_prgdb_part1.csv','Speltoides/blast_prgdb_part2.csv','Mutica/blast_prgdb.csv']:
    old|={r['Query'].split()[0] for r in csv.DictReader(open(B+'MKT_branch_specific/Tables/'+f,encoding='utf-8'))}
fa=open('candidates_all.fasta','w',newline='\n'); fb=open('candidates_to_blast.fasta','w',newline='\n'); n=[0,0,0]
for sp in('speltoides','mutica'):
    s={};k=None
    for l in open(f'{D}/{sp}/{sp}_CDS_proteins.fasta'):
        if l[0]=='>': k=l[1:].split()[0]; s[k]=''
        else: s[k]+=l.strip()
    idx={norm(x):x for x in s}
    g=[r for r in csv.DictReader(open(P+f'results/four_species/genes_{sp}.tsv'),delimiter='\t') if r['status']=='OK']
    for r in g:
        if not((T(r['tested_MKT_BS']) and T(r['candidate_raw_MKT_BS'])) or (T(r['tested_impMKT_BS']) and T(r['candidate_raw_impMKT_BS']))): continue
        k=idx.get(norm(r['gene_id'])) or idx.get(r['gene_id'])
        if not k: print('MISSING',sp,r['gene_id']); n[2]+=1; continue
        p=s[k].rstrip('*').rstrip('.'); fa.write(f'>{r["gene_id"]}\n{p}\n'); n[0]+=1
        if r['gene_id'] not in old: fb.write(f'>{r["gene_id"]}\n{p}\n'); n[1]+=1
        if '*' in p or 'X' in p: print('note',r['gene_id'],'internal * or X',p.count('*'),p.count('X'))
print('all',n[0],'to blast',n[1],'missing',n[2])
