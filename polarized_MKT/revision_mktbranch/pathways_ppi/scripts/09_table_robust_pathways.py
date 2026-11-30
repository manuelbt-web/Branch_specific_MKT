"""Values for the manuscript table of robust pathways (DN/DS > PN/PS, Fisher, permutation and jackknife),
candidates per robust pathway, and checks on pathways cited in the text."""
import csv, collections
rows = {(r["species"], r["pathway"]): r for r in csv.DictReader(open("results/2dns/positive_pathways_by_layer.tsv"), delimiter="\t")}
fis = {(r["species"], r["pathways"]): r for r in csv.DictReader(open("results/2dns/fisher_results.tsv"), delimiter="\t")}
pres = list(csv.DictReader(open("results/2dns/candidate_pathway_presence.tsv"), delimiter="\t"))
mem = collections.defaultdict(set)
for sp in ["speltoides", "mutica"]:
    for r in csv.DictReader(open(f"pathways/genes_stats_{sp}_pathways.csv")):
        mem[(sp, r["pathway_name"])].add(r["gene_id"])
cand = collections.defaultdict(set)
for sp in ["speltoides", "mutica"]:
    for r in csv.DictReader(open(f"pathways/mkt/{sp}/branch_specific_MKT_results.tsv"), delimiter="\t"):
        if r["pos_branch_specific_MKT"] == "TRUE" or r["pos_branch_specific_impMKT"] == "TRUE":
            cand[sp].add(r["gene_id"])
print("species\tpathway\tn_genes\tlength_kb\tDnDs\tPnPs\tp\tq\tperm_p_one\tn_candidates")
rob = [r for r in rows.values() if r["L4_robust"] == "TRUE"]
for r in sorted(rob, key=lambda r: (r["species"] != "speltoides", float(r["fisher_p"]))):
    f = fis[(r["species"], r["pathway"])]
    nc = len(mem[(r["species"], r["pathway"])] & cand[r["species"]])
    print(f"{r['species']}\t{r['pathway']}\t{r['n_genes']}\t{float(f['set_length'])/1000:.2f}\t{int(r['DN'])/int(r['DS']):.2f}\t"
          f"{int(r['PN'])/int(r['PS']):.2f}\t{float(f['p_two_sided']):.2e}\t{float(f['q_bh_two_sided']):.2e}\t{r['perm_p_one_sided']}\t{nc}")
print("--- text checks (speltoides Fisher-positive):")
for p in ["Responses to stimuli: abiotic stimuli and stresses", "Plant-pathogen interaction", "Basal transcription factors",
          "Nucleotide metabolism", "Efferocytosis", "Cadherin signaling", "Carbon fixation by Calvin cycle", "Pyrimidine metabolism"]:
    for sp in ["speltoides", "mutica"]:
        r = rows.get((sp, p)); print(" ", sp, p, "->", "not Fisher-positive" if r is None else f"Fisher p={float(r['fisher_p']):.2g} L3={r['L3_permutation']} L4={r['L4_robust']}")
