"""Keep only pathways with an excess of non-synonymous divergence (DN/DS > PN/PS), the signal searched for.
For these pathways S_obs > 0, so the one-sided permutation p (S_i >= S_obs) is <= the two-sided one and the
Rmd rule 'one-sided or two-sided p < 0.05' is the one-sided test. Output: results/2dns/positive_pathways_by_layer.tsv"""
import csv, collections, math
rows = list(csv.DictReader(open("results/2dns/comprehensive_summary.tsv"), delimiter="\t"))
S = lambda r: math.log((float(r["DN"]) + .5) / (float(r["DS"]) + .5)) - math.log((float(r["PN"]) + .5) / (float(r["PS"]) + .5))
pos = [r for r in rows if float(r["DN"]) / float(r["DS"]) > float(r["PN"]) / float(r["PS"])]
assert all(S(r) > 0 for r in pos if r["L1 Fisher"] == "TRUE")
out = []
for r in pos:
    if r["L1 Fisher"] == "TRUE":
        out.append(dict(species=r["species"], pathway=r["pathways"], n_genes=r["n_genes"], DN=r["DN"], DS=r["DS"],
                        PN=r["PN"], PS=r["PS"], fisher_p=r["p_two_sided"], perm_p_one_sided=r["perm_p_one_sided"],
                        L3_permutation=r["L3 Permutation"], L4_robust=r["L4 Robust"]))
with open("results/2dns/positive_pathways_by_layer.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, list(out[0]), delimiter="\t"); w.writeheader(); w.writerows(out)
c = collections.defaultdict(collections.Counter)
for r in out:
    c[r["species"]]["L1"] += 1; c[r["species"]]["L3"] += r["L3_permutation"] == "TRUE"; c[r["species"]]["L4"] += r["L4_robust"] == "TRUE"
for sp in ["speltoides", "mutica", "tauschii", "urartu"]:
    print(sp, dict(c[sp]))
