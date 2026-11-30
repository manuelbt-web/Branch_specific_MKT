"""Inspect how the published pathway tables (2DNS/genes_stats_*, input_2DNS_*) were built."""
import csv, collections, sys
ROOT = sys.argv[1]  # .../article/Scripts
for sp in ['speltoides', 'mutica', 'tauschii', 'urartu']:
    r = list(csv.DictReader(open(f'{ROOT}/2DNS/genes_stats_{sp}_pathways.csv')))
    src = collections.Counter(x['source'] for x in r)
    pw = collections.defaultdict(set)
    for x in r: pw[x['pathway_name']].add(x['source'])
    both = [p for p, s in pw.items() if len(s) > 1]
    inp = {x['pathway_name']: x for x in csv.DictReader(open(f'{ROOT}/2DNS/input_2DNS_{sp}.csv'))}
    ng = collections.Counter(x['pathway_name'] for x in r)
    mism = [(p, inp[p]['n_genes'], ng[p]) for p in inp if int(inp[p]['n_genes']) != ng.get(p, 0)]
    dup = sum(v > 1 for v in collections.Counter((x['gene_id'], x['pathway_name']) for x in r).values())
    print(sp, dict(src), 'pathways', len(pw), 'multi-source', len(both), both[:3], '| input rows', len(inp),
          'n_genes mismatch', len(mism), mism[:3], '| Metabolic pathways' , 'Metabolic pathways' in pw,
          '| min n', min(ng.values()), '| dup gene-pathway rows', dup)
    # check aggregated counts equal input
    agg = collections.defaultdict(lambda: [0, 0, 0, 0])
    for x in r:
        for i, k in enumerate(['PN', 'PS', 'DN', 'DS']): agg[x['pathway_name']][i] += float(x[k])
    bad = [p for p in inp if [float(inp[p][k]) for k in ['PN', 'PS', 'DN', 'DS']] != agg[p]]
    print('   input counts == sum of gene rows:', len(inp) - len(bad), '/', len(inp), bad[:2])
