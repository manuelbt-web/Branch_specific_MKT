"""Best hits under alternative filter sets (cluster BLAST + previous web BLAST for candidates without a new hit).
Query coverage = (qend - qstart + 1) / candidate protein length. Run from functional/."""
import csv, sys, re, glob, collections
sys.stdout.reconfigure(encoding='utf-8')
B = '../../../../../'
seq = {}; k = None
for l in open('immunity/candidates_all.fasta'):
    if l[0] == '>': k = l[1:].strip(); seq[k] = ''
    else: seq[k] += l.strip()
L = {q: len(s) for q, s in seq.items()}
sp = lambda g: 'mutica' if g.startswith('Ammut') else 'speltoides'
C = ['qseqid', 'sseqid', 'pident', 'length', 'mismatch', 'gapopen', 'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore', 'qlen', 'slen']


def hits_new(f):
    for r in csv.DictReader(open(f), fieldnames=C, delimiter='\t'):
        yield r['qseqid'], r['sseqid'], float(r['pident']), int(r['length']), int(r['qstart']), int(r['qend']), float(r['evalue']), 'new'


def hits_oldP():
    for f in ['Speltoides/blast_prgdb_part1.csv', 'Speltoides/blast_prgdb_part2.csv', 'Mutica/blast_prgdb.csv']:
        for r in csv.DictReader(open(B + 'MKT_branch_specific/Tables/' + f, encoding='utf-8')):
            yield r['Query'].split()[0], r['PRGdbID_GeneName'].split()[0], float(r['Identity (%)']), int(r['Alignment length']), \
                int(r['Query alignment start']), int(r['Query alignment end']), float(r['E-value']), 'old'


def hits_oldA():
    for f in glob.glob(B + 'MKT_branch_specific/speltoides_immunity/Table_blast_speltoides*.txt') + glob.glob(B + 'MKT_branch_specific/Tables/*/plantASRG_*.txt'):
        for l in open(f, encoding='utf-8', errors='replace'):
            x = l.rstrip('\n').split('\t')
            try: yield x[0], x[1], float(x[2]), int(x[3]), int(x[6]), int(x[7]), float(x[10]), 'old'
            except (ValueError, IndexError): continue


def best(gen, e, idt, cov, aln):
    b = {}
    for q, s, p, a, qs, qe, ev, src in gen:
        if q not in L: continue
        c = 100 * (qe - qs + 1) / L[q]
        if ev <= e and p >= idt and c >= cov and a >= aln:
            if q not in b or ev < b[q][4]: b[q] = (s, p, a, round(c, 1), ev, src)
    return b


F = {'current (id>=65, no cov)': (1e-5, 65, 0, 50), 'id>=65, cov>=70': (1e-5, 65, 70, 50), 'proposed (id>=50, cov>=70)': (1e-5, 50, 70, 50),
     'id>=40, cov>=70': (1e-5, 40, 70, 50), 'id>=50, cov>=50': (1e-5, 50, 50, 50), 'id>=40, cov>=50': (1e-5, 40, 50, 50)}
out = []
for db, gnew, gold in (('PRGdb', 'blast_cluster/blast_prgdb.tsv', hits_oldP), ('PlantASRG', 'blast_cluster/blast_pasrga.tsv', hits_oldA)):
    for name, f in F.items():
        n = best(hits_new(gnew), *f); o = best(gold(), *f)
        fin = dict(n); fin.update({q: v for q, v in o.items() if q not in n})
        c = collections.Counter(sp(q) for q in fin); co = sum(1 for q in fin if q not in n)
        print(f'{db:9s} {name:28s} speltoides {c["speltoides"]:3d}  mutica {c["mutica"]:3d}   (from old web: {co})')
        if name.startswith('proposed'):
            for q, v in sorted(fin.items(), key=lambda x: (sp(x[0]), x[0])):
                out.append(dict(db=db, species=sp(q), gene=q, subject=v[0], identity=v[1], aln_length=v[2], qcov=v[3], evalue=v[4], source=v[5]))
w = csv.DictWriter(open('blast_cluster/best_hits_proposed_filters.tsv', 'w', newline=''), list(out[0]), delimiter='\t')
w.writeheader(); w.writerows(out)
for r in out: print(*r.values())
