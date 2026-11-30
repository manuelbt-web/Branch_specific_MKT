"""Count pathways with Fisher two-sided p < 0.05 (Layer 1 of 2dns_analysis.Rmd) in the mktbranch inputs."""
import csv, sys
from scipy.stats import fisher_exact
for sp in ["speltoides", "mutica", "tauschii", "urartu"]:
    rows = list(csv.DictReader(open(f"pathways/input_2DNS_{sp}.csv")))
    sig = [r["pathway_name"] for r in rows if int(r["n_genes"]) >= 8 and
           fisher_exact([[int(r["DN"]), int(r["DS"])], [int(r["PN"]), int(r["PS"])]])[1] < 0.05]
    print(sp, len(rows), "pathways,", len(sig), "Fisher p<0.05")
