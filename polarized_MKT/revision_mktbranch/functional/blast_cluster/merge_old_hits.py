"""Final best hits = cluster BLAST (incomplete local databases) + old web BLAST hits (PRGdb 4.0 web, PlantASRG web) for the
mktbranch candidates that no longer get a hit. Same filters everywhere: E<=1e-5, identity>=65 %, alignment>=50, best = lowest E-value.
Outputs immunity/results/prgdb_final_hits.tsv, abiotic/results/plantasrg_final_hits.tsv. Run from functional/."""
import csv, sys, re, glob, collections
sys.stdout.reconfigure(encoding='utf-8')
B = '../../../../../'
cand = [l[1:].strip() for l in open('immunity/candidates_all.fasta') if l[0] == '>']
sp = lambda g: 'mutica' if g.startswith('Ammut') else 'speltoides'
ok = lambda e, i, l: float(e) <= 1e-5 and float(i) >= 65 and int(l) >= 50


def keep(d, q, e, row):
    if q not in d or float(e) < float(d[q]['evalue']):
        d[q] = row


# old PRGdb web tables
oldP = {}
for f in ['Speltoides/blast_prgdb_part1.csv', 'Speltoides/blast_prgdb_part2.csv', 'Mutica/blast_prgdb.csv']:
    for r in csv.DictReader(open(B + 'MKT_branch_specific/Tables/' + f, encoding='utf-8')):
        if ok(r['E-value'], r['Identity (%)'], r['Alignment length']):
            s = r['PRGdbID_GeneName']
            m = re.search(r'gene_name=[\\"]*([^"\\]+)[\\"]* species=[\\"]*([^"\\]+)', s)
            keep(oldP, r['Query'].split()[0], r['E-value'],
                 dict(subject=s.split()[0] + '_' + (m.group(1) if m else ''), species_hit=m.group(2) if m else '',
                      identity=r['Identity (%)'], aln_length=r['Alignment length'], evalue=r['E-value'],
                      source='PRGdb 4.0 web BLAST (previous analysis)'))
# old PlantASRG web tables (tabular: q s pident len mism gap qs qe ss se e bits)
oldA = {}
files = glob.glob(B + 'MKT_branch_specific/speltoides_immunity/Table_blast_speltoides*.txt') + \
        glob.glob(B + 'MKT_branch_specific/Tables/*/plantASRG_*.txt')
for f in files:
    for l in open(f, encoding='utf-8', errors='replace'):
        x = l.rstrip('\n').split('\t')
        if len(x) < 12:
            continue
        try:
            if ok(x[10], x[2], x[3]):
                keep(oldA, x[0], x[10], dict(subject=x[1], species_hit='', identity=x[2], aln_length=x[3],
                                             evalue=x[10], source='PlantASRG web BLAST (previous analysis)'))
        except ValueError:
            continue
print('old PlantASRG files:', [f.split('/')[-1] for f in files], 'queries with a passing hit:', len(oldA))
for new, old, out, lab in (('immunity/results/prgdb_best_hits.tsv', oldP, 'immunity/results/prgdb_final_hits.tsv', 'PRGdb'),
                           ('abiotic/results/pasrga_best_hits.tsv', oldA, 'abiotic/results/plantasrg_final_hits.tsv', 'PlantASRG')):
    N = {r['gene']: r for r in csv.DictReader(open(new), delimiter='\t')}
    rows = []
    for q in cand:
        if q in N:
            r = N[q]
            rows.append(dict(species=sp(q), gene=q, subject=r['subject'], species_hit='', stress_type=r['stress_type'],
                             identity=r['identity'], aln_length=r['aln_length'], evalue=r['evalue'], qcov=r['qcov'],
                             source='local BLAST 2.17.0 (' + ('PRGdb AllResistanceGenes' if lab == 'PRGdb' else 'PASRGA curated set') + ')'))
        elif q in old:
            r = old[q]
            rows.append(dict(species=sp(q), gene=q, stress_type='', qcov='', **r))
    w = csv.DictWriter(open(out, 'w', newline=''), list(rows[0]), delimiter='\t')
    w.writeheader(); w.writerows(rows)
    print('==', lab, 'final', dict(collections.Counter(r['species'] for r in rows)),
          'of which from old web:', sum('previous' in r['source'] for r in rows))
    for r in rows:
        if 'previous' in r['source']:
            print('   old:', r['gene'], r['subject'][:60], r['species_hit'], r['identity'])
