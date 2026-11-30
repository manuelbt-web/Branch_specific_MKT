"""Checked best hits from the v2 cluster BLAST (max_target_seqs 5000, full subject titles).
Checks: (1) every qseqid is one of the 173 candidates; (2) candidate sequences = mktbranch reference proteins (md5);
(3) every subject title is exactly one header of the database (PRGdb headers read by streaming the .gz, no extraction);
(4) qlen in BLAST = candidate length. Best hit per gene: lowest E-value, then highest bitscore, then highest identity,
after filters E<=1e-5, identity>=65 %, query coverage>=70 % (one HSP), alignment>=50 aa.
Candidates without a v2 hit keep their previous web BLAST hit (same filters). Compares with v1. Run from functional/."""
import csv, gzip, hashlib, sys, collections, csv as _csv
sys.stdout.reconfigure(encoding='utf-8')
_csv.field_size_limit(10**8)
P = '../../'
F = ['qseqid', 'sseqid', 'stitle', 'pident', 'length', 'mismatch', 'gapopen', 'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore', 'qlen', 'slen']
seq = {}; k = None
for l in open('immunity/candidates_all.fasta'):
    if l[0] == '>': k = l[1:].strip(); seq[k] = ''
    else: seq[k] += l.strip()
assert len(seq) == 173, len(seq)
# (2) candidate set and sequences = mktbranch candidates / reference proteins
T = lambda v: v == 'True'
mk = set()
for s in ('speltoides', 'mutica'):
    for r in csv.DictReader(open(P + f'results/four_species/genes_{s}.tsv'), delimiter='\t'):
        if r['status'] == 'OK' and ((T(r['tested_MKT_BS']) and T(r['candidate_raw_MKT_BS'])) or (T(r['tested_impMKT_BS']) and T(r['candidate_raw_impMKT_BS']))):
            mk.add(r['gene_id'])
print('check candidates = mktbranch union:', set(seq) == mk, len(mk))


def headers_gz(*fs):
    h = set()
    for f in fs:
        with gzip.open(f, 'rt') as g:
            for l in g:
                if l[0] == '>': h.add(l[1:].strip())
    return h


H = {'prgdb': headers_gz('immunity/raw/ReferenceResistanceGenes.fasta.gz', 'immunity/raw/PutativeResistanceGenes.fasta.gz'),
     'pasrga': {l[1:].strip() for l in open('abiotic/raw/pasrga_positive.fasta') if l[0] == '>'}}
LAB = {'1': 'drought', '2': 'salt-alkali', '3': 'cold', '4': 'UV', '12': 'drought; salt-alkali', '13': 'drought; cold', '14': 'drought; UV', '23': 'salt-alkali; cold'}
acc = {r['gene'] for r in csv.DictReader(open('../acceleration/results/accelerated_candidates.tsv'), delimiter='\t') if r['lrt'] == 'codeml_rerun'}
spf = lambda g: 'mutica' if g.startswith('Ammut') else 'speltoides'
# previous web BLAST readers (from filter_scan.py, without its scan)
ns = {}; exec(open('blast_cluster/filter_scan.py', encoding='utf-8').read().split('\nF = {')[0], ns)
for db, old_reader, out in (('prgdb', ns['hits_oldP'], 'immunity/results/prgdb_final_65_70_v2.tsv'),
                            ('pasrga', ns['hits_oldA'], 'abiotic/results/plantasrg_final_65_70_v2.tsv')):
    rows = list(csv.DictReader(open(f'blast_cluster/v2/blast_{db}_v2.tsv'), fieldnames=F, delimiter='\t'))
    bad_q = {r['qseqid'] for r in rows} - set(seq)
    bad_s = {r['stitle'] for r in rows} - H[db]
    bad_len = {r['qseqid'] for r in rows if int(r['qlen']) != len(seq[r['qseqid']])}
    print(f'== {db}: {len(rows)} HSPs, {len({r["qseqid"] for r in rows})} queries with hits | unknown queries {len(bad_q)} | '
          f'titles not in db {len(bad_s)} | qlen mismatch {len(bad_len)}')
    best = {}
    for r in rows:
        p, a, e, b = float(r['pident']), int(r['length']), float(r['evalue']), float(r['bitscore'])
        cov = 100 * (int(r['qend']) - int(r['qstart']) + 1) / int(r['qlen'])
        if e <= 1e-5 and p >= 65 and cov >= 70 and a >= 50:
            key = (e, -b, -p)
            if r['qseqid'] not in best or key < best[r['qseqid']][0]:
                best[r['qseqid']] = (key, r, round(cov, 1))
    old = ns['best'](old_reader(), 1e-5, 65, 70, 50)
    res = []
    for q in sorted(seq, key=lambda g: (spf(g) != 'speltoides', g)):
        if q in best:
            _, r, cov = best[q]; s = r['stitle']; lab = ''
            if '|label=' in s: s, lab = s.split('|label=')
            res.append(dict(species=spf(q), gene=q, subject=s, stress_type=LAB.get(lab, ''), identity=r['pident'], aln_length=r['length'],
                            qcov=cov, evalue=r['evalue'], bitscore=r['bitscore'], source='this study (local BLAST v2)', accelerated=q.rsplit('.', 1)[0] in acc))
        elif q in old:
            v = old[q]
            res.append(dict(species=spf(q), gene=q, subject=v[0], stress_type='', identity=v[1], aln_length=v[2], qcov=v[3], evalue=v[4],
                            bitscore='', source='previous web BLAST', accelerated=q.rsplit('.', 1)[0] in acc))
    w = csv.DictWriter(open(out, 'w', newline=''), list(res[0]), delimiter='\t'); w.writeheader(); w.writerows(res)
    v1f = 'immunity/results/prgdb_final_65_70.tsv' if db == 'prgdb' else 'abiotic/results/plantasrg_final_65_70.tsv'
    v1 = {r['gene']: r for r in csv.DictReader(open(v1f), delimiter='\t')}
    print('   final', dict(collections.Counter(r['species'] for r in res)), 'accelerated', dict(collections.Counter(r['species'] for r in res if r['accelerated'])),
          '| same genes as v1:', set(v1) == {r['gene'] for r in res})
    for r in res:
        o = v1.get(r['gene'])
        if not o or o['subject'] != r['subject']:
            print('   changed vs v1:', r['gene'], 'v1:', o['subject'] if o else None, '-> v2:', r['subject'], r['identity'], r['qcov'])
    for g in set(v1) - {r['gene'] for r in res}: print('   lost vs v1:', g, v1[g]['subject'])
