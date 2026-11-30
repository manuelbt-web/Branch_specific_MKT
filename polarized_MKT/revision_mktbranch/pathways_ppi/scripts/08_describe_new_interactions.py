"""Full STRING annotation, focal gene and test results of the candidates involved in candidate-candidate
interactions (score >= 0.7), and top STRING functional enrichment terms."""
import csv, collections
G = "../../results/four_species"
for sp in ["speltoides", "mutica"]:
    node = {r["display name"]: r for r in csv.DictReader(open(f"ppi/STRING_network_{sp}_node.csv"))}
    tmap = {r["aestivum_gene"].rsplit(".", 1)[0]: r for r in csv.DictReader(open(f"ppi/{sp}_bs_tested_string_id.tsv"), delimiter="\t")}
    genes = {r["gene_id"].rsplit(".", 1)[0]: r for r in csv.DictReader(open(f"{G}/genes_{sp}.tsv"), delimiter="\t")}
    edges = list(csv.DictReader(open(f"results/ppi/Ae__{sp}/candidate_candidate_interactions.tsv"), delimiter="\t"))
    deg = collections.Counter([e["Protein_1"] for e in edges] + [e["Protein_2"] for e in edges])
    print(f"=== {sp}: {len(edges)} edges among {len(deg)} candidates")
    for w, d in deg.most_common():
        g = genes.get(tmap[w]["gene_id"], {})
        tests = "+".join(t for t in ("MKT_BS", "impMKT_BS") if g.get(f"candidate_raw_{t}") == "True")
        print(f"{w}\tdeg={d}\t{tmap[w]['gene_id']}\t{node[w]['name']}\t{tests}\tp={g.get('p_MKT_BS')}/{g.get('p_impMKT_BS')}\t{node[w]['stringdb::description'][:160]}")
    print("--- functional enrichment (FDR < 0.05)")
    for r in csv.DictReader(open(f"ppi/string_raw/{sp}_functional_enrichment_genome.tsv"), delimiter="\t"):
        if float(r["fdr"]) < 0.05:
            print(f"  {r['category']}\t{r['term']}\t{r['description']}\t{r['number_of_genes']}/{r['number_of_genes_in_background']}\tp={r['p_value']}\tFDR={r['fdr']}\t{r['preferredNames']}")
    for f in ["ppi_enrichment_genome", "ppi_enrichment_genome_score700"]:
        print("  ", f, open(f"ppi/string_raw/{sp}_{f}.tsv").read().strip().replace("\n", " | "))
