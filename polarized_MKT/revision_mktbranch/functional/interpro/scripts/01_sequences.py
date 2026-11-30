"""Reference protein of each candidate that is also accelerated (18 speltoides + 4 mutica) and of the 2 Ae. tauschii candidates,
from the reference row of the three-species alignment (gaps/masked codons removed or X). Run from functional/interpro."""
import csv,glob,re,hashlib
B="TCAG";AA="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
C={a+b+c:AA[16*i+4*j+k] for i,a in enumerate(B) for j,b in enumerate(B) for k,c in enumerate(B)}
G=[(r["species"],r["gene"]) for r in csv.DictReader(open("../../acceleration/results/accelerated_candidates.tsv"),delimiter="\t") if r["lrt"]=="codeml_rerun"]
G+=[("tauschii","AET3Gv21118800"),("tauschii","AET3Gv21182100")]
NM={"speltoides":"Aegilops_speltoides","mutica":"Aegilops_mutica","tauschii":"Aegilops_tauschii"}
out=open("proteins.fasta","w",newline="\n")
for sp,g in G:
    f=glob.glob(f"../../../../revision_G3/inputs/alignments_branch_specific/{sp}/*{g.replace('.','_')}*") or glob.glob(f"../../../../revision_G3/inputs/alignments_branch_specific/{sp}/*{g}*")
    if len(f)!=1: print(sp,g,"files",f); continue
    s={};k=None
    for l in open(f[0]):
        l=l.strip()
        if l[0]==">": k=l[1:]; s[k]=""
        else: s[k]+=l
    # focal reference row
    r=[k for k in s if k.startswith(NM[sp]+"|")] or [k for k in s if g in k]
    k=r[0]; n=s[k].upper(); p="".join("-" if n[i:i+3]=="---" else C.get(n[i:i+3],"X") for i in range(0,len(n)-2,3))
    q=p.replace("-","").rstrip("*"); print(sp,k,len(n)//3,len(q),"X",q.count("X"),"stops",q.count("*"),"M" if q[:1]=="M" else q[:3],hashlib.md5(q.encode()).hexdigest().upper())
    out.write(f">{sp}|{k.split('|')[1]}\n{q}\n")
