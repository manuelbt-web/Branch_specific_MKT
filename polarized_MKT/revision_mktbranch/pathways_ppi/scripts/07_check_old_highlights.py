"""Status, in the mktbranch rerun, of the genes highlighted in the published PPI results."""
import csv, sys
HL = {"speltoides": {"4565.F6M732": "ZFP-1", "4565.A0A3B5YZ52": "Ubiquitin-like domain protein",
                     "4565.U3Q035": "ATG16b", "4565.A0A3B6JPG0": "Protein kinase domain protein",
                     "4565.A0A3B6BZV6": "Uncharacterized (ATG16b partner)"},
      "mutica": {"4565.A0A3B6DI32": "Zeaxanthin epoxidase", "4565.A0A3B6THZ1": "Terpene cyclase/mutase"}}
G = "../../results/four_species"
for sp, hl in HL.items():
    m = {r["STRING_ID"]: r for r in csv.DictReader(open(f"ppi/{sp}_bs_tested_string_id.tsv"), delimiter="\t")}
    old = {}
    for r in csv.DictReader(open(f"../../../../2DNS/protein_protein_interactions/{sp}_bs_analyzable_string_id.txt"), delimiter="\t"):
        old[r["STRING ID"]] = r["gene_id"]
    genes = {r["gene_id"]: r for r in csv.DictReader(open(f"{G}/genes_{sp}.tsv"), delimiter="\t")}
    for sid, name in hl.items():
        gid = old.get(sid)
        g = genes.get(gid, {})
        print(sp, name, sid, gid, "| in mktbranch BS-tested universe:", sid in m,
              "| tested MKT_BS/impMKT_BS:", g.get("tested_MKT_BS"), g.get("tested_impMKT_BS"),
              "| p:", g.get("p_MKT_BS"), g.get("p_impMKT_BS"), "| DoS:", g.get("DoS_MKT_BS"),
              "| Pn Ps Dn_BS Ds_BS:", g.get("Pn"), g.get("Ps"), g.get("Dn_BS"), g.get("Ds_BS"),
              "| candidate:", g.get("candidate_raw_MKT_BS"), g.get("candidate_raw_impMKT_BS"))
