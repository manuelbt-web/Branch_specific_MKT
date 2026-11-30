"""Gene lists (header gene_id) for the TriticeaeExpDB GO tool. Run from functional/go.
speltoides: own gene ids (EVMxxxxxxx); mutica: T. aestivum orthologs. Sets: BS MKT, BS impMKT, union, all tested genes."""
import csv, re
T = lambda v: v in ("True", "TRUE", "true", "1")
norm = lambda g: re.sub(r"[.][0-9]+$", "", g.replace("transcript:", ""))
for sp in ("speltoides", "mutica"):
    g = [r for r in csv.DictReader(open(f"../../../results/four_species/genes_{sp}.tsv"), delimiter="\t") if r["status"] == "OK"]
    orth = {r["gene_id"]: norm(r["aestivum_ortholog"]) for r in csv.DictReader(open(f"../../pathways_ppi/pathways/mkt/{sp}/branch_specific_MKT_results.tsv"), delimiter="\t")}
    S = {"MKT_BS": lambda r: T(r["candidate_raw_MKT_BS"]), "impMKT_BS": lambda r: T(r["candidate_raw_impMKT_BS"]),
         "BS_union": lambda r: T(r["candidate_raw_MKT_BS"]) or T(r["candidate_raw_impMKT_BS"]),
         "tested": lambda r: T(r["tested_MKT_BS"]) or T(r["tested_impMKT_BS"])}
    for n, f in S.items():
        ids = {norm(r["gene_id"]) for r in g if f(r)}
        out = sorted(ids if sp == "speltoides" else {orth[i] for i in ids if orth.get(i) not in (None, "", "NA")})
        pat = re.compile("EVM[0-9]{7}$" if sp == "speltoides" else "TraesCS([0-9][ABD]|U)[0-9]{2}G[0-9]{6}$")
        bad = [x for x in out if not pat.match(x)]
        out = [x for x in out if pat.match(x)]
        open(f"lists/{sp}_{n}.txt", "w", newline="\n").write("gene_id\n" + "\n".join(out) + "\n")
        print(sp, n, len(ids), "->", len(out), "rejected:", bad[:5])
