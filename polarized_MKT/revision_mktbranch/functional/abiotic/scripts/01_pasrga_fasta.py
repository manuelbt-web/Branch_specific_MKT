"""PASRGA training set (Zenodo 10.5281/zenodo.17172764, Dataset.csv) -> FASTA of the stress-resistance proteins (label != 5).
Label codes inferred (not documented): 1 drought, 2 salt-alkali, 3 cold, 4 UV, combinations (12, 13, 14, 23), 5 negative set. Run from functional/abiotic/."""
import csv,collections
n=collections.Counter(); out=open('raw/pasrga_positive.fasta','w',newline='\n')
for r in csv.DictReader(open('raw/PASRGA_Dataset.csv')):
    n[r['label']]+=1
    if r['label']!='5': out.write(f">{r['Entry']}|label={r['label']}\n{r['Amino_Acid_Sequence'].strip()}\n")
print(n, 'positives', sum(v for k,v in n.items() if k!='5'))
