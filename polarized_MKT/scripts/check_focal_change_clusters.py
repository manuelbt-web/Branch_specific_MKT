"""Diagnostic: for each branch-specific candidate, locate the focal-branch fixed differences
(allele base fixed, outgroup1 == outgroup2 != allele, position-level, as in option D) and report
(i) how many fall where the focal reference sequence is a gap/N (region invisible to codeml with cleandata=1),
(ii) the largest number in any 10-codon window (clusters suggest misalignment).
Read-only on the alignments. Usage: python -I scripts/check_focal_change_clusters.py  (from polarized_MKT/)"""
import tarfile,csv,io,re,collections,sys
sys.stdout.reconfigure(encoding='utf-8')
CFG={'speltoides':('Aegilops_mutica','Aegilops_tauschii','Aegilops_speltoides'),'mutica':('Aegilops_speltoides','Aegilops_tauschii','Aegilops_mutica'),
     'tauschii':('Aegilops_longissima','Triticum_urartu','Aegilops_tauschii'),'urartu':('Triticum_monococcum','Aegilops_tauschii','Triticum_urartu')}
A='../../supplemental_pdf/supplemental_files/dataset/alignments_branch_specific/alignments_branch_specific_%s.tar.gz'
out=[]
for sp,(o1,o2,rf) in CFG.items():
    G={r['gene_id']:r for r in csv.DictReader(open(f'results/four_species/genes_{sp}.tsv'),delimiter='\t')}
    cand={r['file']:r for r in G.values() if r['status']=='OK' and 'True' in (r['candidate_raw_MKT_BS'],r['candidate_raw_impMKT_BS'])}
    with tarfile.open(A%sp) as t:
        for m in t.getmembers():
            b=m.name.split('/')[-1]
            if b not in cand: continue
            S=[];
            for l in io.TextIOWrapper(t.extractfile(m)):
                l=l.strip()
                if l.startswith('>'): S.append([l[1:],''])
                elif l: S[-1][1]+=l.upper()
            role=lambda h:h.split('|')[0]
            O1=[s for h,s in S if role(h)==o1][0]; O2=[s for h,s in S if role(h)==o2][0]; R=[s for h,s in S if role(h)==rf]
            R=R[0] if R else ''; al=[s for h,s in S if role(h) not in (o1,o2,rf)]
            pos=[]
            for i in range(len(O1)):
                col={a[i] for a in al if a[i] in 'ACGT'}
                if len(col)!=1 or O1[i] not in 'ACGT' or O2[i]!=O1[i]: continue
                if col!={O1[i]}: pos.append(i)
            ingap=sum(1 for i in pos if not R or R[i] not in 'ACGT')
            cod=collections.Counter(i//3 for i in pos); w=max((sum(cod[c] for c in range(k,k+10)) for k in cod),default=0)
            r=cand[b]; out.append(dict(species=sp,gene=r['gene_id'],Dn_BS=r['Dn_BS'],Ds_BS=r['Ds_BS'],focal_changes=len(pos),in_ref_gap=ingap,max_in_10_codons=w,
                p_MKT=r['p_MKT_BS'],p_imp=r['p_impMKT_BS']))
w=csv.DictWriter(open('results/four_species/diagnostic_focal_change_clusters.tsv','w',newline=''),list(out[0]),delimiter='\t');w.writeheader();w.writerows(out)
for sp in CFG:
    o=[x for x in out if x['species']==sp]; f=[x for x in o if x['in_ref_gap']>=3 or x['max_in_10_codons']>=6]
    print(sp,'candidates',len(o),'flagged',len(f))
    for x in sorted(f,key=lambda x:-x['max_in_10_codons']): print('  ',x)
