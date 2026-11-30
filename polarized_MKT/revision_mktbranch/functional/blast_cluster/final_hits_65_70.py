"""Final best hits, filters E<=1e-5, identity>=65 %, query coverage>=70 %, alignment>=50 aa; best = lowest E-value.
Cluster BLAST first; previous web BLAST hit kept for candidates without a new hit. Writes immunity/results/prgdb_final_65_70.tsv,
abiotic/results/plantasrg_final_65_70.tsv and prints the overlap with the accelerated candidates. Run from functional/."""
import csv, sys, collections, importlib.util
sys.stdout.reconfigure(encoding='utf-8')
spec = importlib.util.spec_from_file_location('fs', 'blast_cluster/filter_scan.py')
src = open('blast_cluster/filter_scan.py', encoding='utf-8').read().split('\nF = {')[0]   # reuse readers, not the scan
ns = {}; exec(src, ns)
LAB = {'1': 'drought', '2': 'salt-alkali', '3': 'cold', '4': 'UV', '12': 'drought; salt-alkali', '13': 'drought; cold',
       '14': 'drought; UV', '23': 'salt-alkali; cold'}
acc = {r['gene'] for r in csv.DictReader(open('../acceleration/results/accelerated_candidates.tsv'), delimiter='\t') if r['lrt'] == 'codeml_rerun'}
f = (1e-5, 65, 70, 50)
for db, gnew, gold, out in (('PRGdb', 'blast_cluster/blast_prgdb.tsv', ns['hits_oldP'], 'immunity/results/prgdb_final_65_70.tsv'),
                            ('PlantASRG', 'blast_cluster/blast_pasrga.tsv', ns['hits_oldA'], 'abiotic/results/plantasrg_final_65_70.tsv')):
    n = ns['best'](ns['hits_new'](gnew), *f); o = ns['best'](gold(), *f)
    fin = dict(n); fin.update({q: v for q, v in o.items() if q not in n})
    rows = []
    for q, v in sorted(fin.items(), key=lambda x: (ns['sp'](x[0]) != 'speltoides', x[0])):
        s = v[0]; lab = ''
        if '|label=' in s: s, lab = s.split('|label=')
        rows.append(dict(species=ns['sp'](q), gene=q, subject=s, stress_type=LAB.get(lab, ''), identity=v[1], aln_length=v[2],
                         qcov=v[3], evalue=v[4], source='this study (local BLAST)' if v[5] == 'new' else 'previous web BLAST',
                         accelerated=q.rsplit('.', 1)[0] in acc))
    w = csv.DictWriter(open(out, 'w', newline=''), list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
    c = collections.Counter(r['species'] for r in rows); a = collections.Counter(r['species'] for r in rows if r['accelerated'])
    print('==', db, dict(c), 'accelerated with hit', dict(a))
    for r in rows: print('  ', *r.values())
