"""Filter the cluster BLASTp outputs: E <= 1e-5, identity >= 65 %, alignment length >= 50; best hit = lowest E-value (ties: highest bitscore).
Writes immunity/results/prgdb_best_hits.tsv and abiotic/results/pasrga_best_hits.tsv; compares PRGdb hits with the old web BLAST
for the candidates queried in both. Run from functional/."""
import csv,sys,collections
sys.stdout.reconfigure(encoding='utf-8')
C=['qseqid','sseqid','pident','length','mismatch','gapopen','qstart','qend','sstart','send','evalue','bitscore','qlen','slen']
LAB={'1':'drought','2':'salt-alkali','3':'cold','4':'UV','12':'drought; salt-alkali','13':'drought; cold','14':'drought; UV','23':'salt-alkali; cold'}
cand=[l[1:].strip() for l in open('immunity/candidates_all.fasta') if l[0]=='>']
sp=lambda g:'mutica' if g.startswith('Ammut') else 'speltoides'
def best(f):
    b={}
    for r in csv.DictReader(open(f),fieldnames=C,delimiter='\t'):
        if float(r['evalue'])<=1e-5 and float(r['pident'])>=65 and int(r['length'])>=50:
            k=(float(r['evalue']),-float(r['bitscore']))
            if r['qseqid'] not in b or k<b[r['qseqid']][0]: b[r['qseqid']]=(k,r)
    return {q:v[1] for q,v in b.items()}
for db,f,o in (('PRGdb','blast_cluster/blast_prgdb.tsv','immunity/results/prgdb_best_hits.tsv'),('PASRGA','blast_cluster/blast_pasrga.tsv','abiotic/results/pasrga_best_hits.tsv')):
    b=best(f); rows=[]
    for q in cand:
        if q in b:
            r=b[q]; s=r['sseqid']
            if db=='PASRGA': acc,lab=s.split('|label='); extra=dict(subject=acc,stress_type=LAB.get(lab,lab))
            else: extra=dict(subject=s,stress_type='')
            rows.append(dict(species=sp(q),gene=q,**extra,identity=r['pident'],aln_length=r['length'],evalue=r['evalue'],bitscore=r['bitscore'],qcov=round(100*(int(r['qend'])-int(r['qstart'])+1)/int(r['qlen']),1)))
    import os; os.makedirs(os.path.dirname(o),exist_ok=True)
    w=csv.DictWriter(open(o,'w',newline=''),list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
    n=collections.Counter(r['species'] for r in rows); print('==',db,'best hits',dict(n),'of',dict(collections.Counter(map(sp,cand))))
    for r in rows: print('  ',*r.values())
# consistency with old web BLAST (PRGdb)
B='../../../../../'
old={}
for fo in ['Speltoides/blast_prgdb_part1.csv','Speltoides/blast_prgdb_part2.csv','Mutica/blast_prgdb.csv']:
    for r in csv.DictReader(open(B+'MKT_branch_specific/Tables/'+fo,encoding='utf-8')):
        q=r['Query'].split()[0]
        if float(r['E-value'])<=1e-5 and float(r['Identity (%)'])>=65 and int(r['Alignment length'])>=50:
            if q not in old or float(r['E-value'])<old[q][0]: old[q]=(float(r['E-value']),r['PRGdbID_GeneName'].split()[0],r['Identity (%)'])
oldq=set()
for fo in ['Speltoides/blast_prgdb_part1.csv','Speltoides/blast_prgdb_part2.csv','Mutica/blast_prgdb.csv']:
    oldq|={r['Query'].split()[0] for r in csv.DictReader(open(B+'MKT_branch_specific/Tables/'+fo,encoding='utf-8'))}
new=best('blast_cluster/blast_prgdb.tsv')
both=[q for q in cand if q in oldq]
agree=sum((q in old)==(q in new) for q in both)
print('old-web vs cluster, candidates queried in both:',len(both),'same hit/no-hit status:',agree)
for q in both:
    if (q in old)!=(q in new) or (q in old and old[q][1]!=new[q]['sseqid'].split('_')[0]): print('   diff',q,old.get(q),new.get(q,{}).get('sseqid'),new.get(q,{}).get('pident'))
