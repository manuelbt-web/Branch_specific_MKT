"""Compare mktbranch branch-specific candidates (option D) with the codeml-based candidates of the
article (Files S7-S10: Dn/Ds = round(dN*N), round(dS*S) on the focal branch).

Candidate = DoS > 0 and p < 0.05, using raw p or BH-adjusted p (both tools apply BH per species and test
over the tested genes). Gene ids are matched exactly (gene_id column of both tables).

Usage:
  python compare_candidates_codeml.py --results results/four_species \
      --files speltoides=File_S7.csv mutica=File_S8.csv ... --out results/four_species/compare_codeml
"""
import argparse
import csv
from pathlib import Path

TESTS = {  # mktbranch test -> (codeml DoS, p, p_adj columns of Files S7-S10)
    "MKT_BS": ("DoS_branch_specific_MKT", "branch_specific_MKT_pvalue", "branch_specific_MKT_p_adj"),
    "impMKT_BS": ("DoS_branch_specific_impMKT", "branch_specific_impMKT_pvalue", "branch_specific_impMKT_p_adj"),
}


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def cand(dos, p):
    return dos is not None and p is not None and dos > 0 and p < 0.05


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--files", nargs="+", required=True, help="species=File_S*.csv")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    res, out = Path(a.results), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    summary, genes_rows, why = [], [], []
    for spec in a.files:
        sp, path = spec.split("=", 1)
        cm = {r["gene_id"]: r for r in csv.DictReader(open(path, newline=""))}
        mk = {r["gene_id"]: r for r in csv.DictReader(open(res / f"genes_{sp}.tsv"), delimiter="\t")
              if r.get("status") == "OK"}
        common = set(cm) & set(mk)
        for test, (cdos, cp, cpadj) in TESTS.items():
            for level in ("raw", "BH"):
                c_set = {g for g in cm if cand(num(cm[g][cdos]), num(cm[g][cp if level == "raw" else cpadj]))}
                m_set = {g for g in mk if mk[g].get(f"candidate_{level}_{test}") == "True"}
                c_tested = {g for g in cm if num(cm[g][cp]) is not None}
                m_tested = {g for g in mk if mk[g].get(f"tested_{test}") == "True"}
                shared, union = c_set & m_set, c_set | m_set
                summary.append(dict(
                    species=sp, test=test, p_value=level,
                    genes_in_both_tables=len(common),
                    tested_codeml=len(c_tested), tested_mktbranch=len(m_tested),
                    tested_both=len(c_tested & m_tested),
                    candidates_codeml=len(c_set), candidates_mktbranch=len(m_set),
                    shared=len(shared), codeml_only=len(c_set - m_set), mktbranch_only=len(m_set - c_set),
                    jaccard=f"{len(shared) / len(union):.3f}" if union else "NA",
                    # codeml-only candidates that mktbranch could not test (filters) vs tested but not significant
                    codeml_only_not_tested_mktbranch=len((c_set - m_set) - m_tested),
                    mktbranch_only_not_tested_codeml=len((m_set - c_set) - c_tested)))
                for g in sorted(union):
                    c, m = cm.get(g, {}), mk.get(g, {})
                    genes_rows.append(dict(
                        species=sp, test=test, p_value=level, gene_id=g,
                        status=("shared" if g in shared else "codeml_only" if g in c_set else "mktbranch_only"),
                        Dn_codeml=c.get("Dn_branch_specific", "NA"), Ds_codeml=c.get("Ds_branch_specific", "NA"),
                        Dn_mktbranch=m.get("Dn_BS", "NA"), Ds_mktbranch=m.get("Ds_BS", "NA"),
                        Pn_codeml=c.get("num_pol_NS" if test == "MKT_BS" else "PnNeutral", "NA"),
                        Ps_codeml=c.get("num_pol_S", "NA"),
                        Pn_mktbranch=m.get("Pn" if test == "MKT_BS" else "PnNeutral", "NA"),
                        Ps_mktbranch=m.get("Ps", "NA"),
                        DoS_codeml=c.get(cdos, "NA"), p_codeml=c.get(cp if level == "raw" else cpadj, "NA"),
                        DoS_mktbranch=m.get(f"DoS_{test}", "NA"),
                        p_mktbranch=m.get(f"p_{test}" if level == "raw" else f"p_BH_{test}", "NA")))
        # why genes tested with codeml are not tested with mktbranch (filter Pn, Ps, Dn, Ds >= 1, Pn + Ps >= 5)
        for test, (cdos, cp, cpadj) in TESTS.items():
            pk = "Pn" if test == "MKT_BS" else "PnNeutral"
            lost = [g for g in cm if num(cm[g][cp]) is not None and mk.get(g, {}).get(f"tested_{test}") != "True"]
            row = dict(species=sp, test=test, tested_codeml_not_mktbranch=len(lost), gene_absent=0,
                       Pn_undefined=0, Dn_eq_0=0, Ds_eq_0=0, Dn_and_Ds_eq_0=0, Pn_lt_1=0, Ps_lt_1=0, PnPs_lt_5=0)
            for g in lost:
                m = mk.get(g)
                if m is None:
                    row["gene_absent"] += 1; continue
                pn, ps, dn, ds = (num(m.get(k)) for k in (pk, "Ps", "Dn_BS", "Ds_BS"))
                if pn is None:
                    row["Pn_undefined"] += 1; continue
                row["Dn_eq_0"] += dn < 1
                row["Ds_eq_0"] += ds < 1
                row["Dn_and_Ds_eq_0"] += dn < 1 and ds < 1
                row["Pn_lt_1"] += pn < 1
                row["Ps_lt_1"] += ps < 1
                row["PnPs_lt_5"] += pn + ps < 5
            both = [g for g in cm if g in mk and mk[g].get("status") == "OK"]
            for lab, ck, mkk in (("Dn", "Dn_branch_specific", "Dn_BS"), ("Ds", "Ds_branch_specific", "Ds_BS"),
                                 ("Pn", "num_pol_NS" if test == "MKT_BS" else "PnNeutral", pk), ("Ps", "num_pol_S", "Ps")):
                pr = [(num(cm[g][ck]), num(mk[g][mkk])) for g in both]
                pr = [(u, v) for u, v in pr if u is not None and v is not None]
                row[f"total_{lab}_codeml"] = int(sum(u for u, _ in pr))
                row[f"total_{lab}_mktbranch"] = int(sum(v for _, v in pr))
            why.append(row)
    for name, rows in (("candidates_codeml_vs_mktbranch_summary.tsv", summary),
                       ("candidates_codeml_vs_mktbranch_genes.tsv", genes_rows),
                       ("not_tested_by_mktbranch_reasons.tsv", why)):
        with open(out / name, "w", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), delimiter="\t")
            w.writeheader(); w.writerows(rows)
    print(f"written: {out}")


if __name__ == "__main__":
    main()
