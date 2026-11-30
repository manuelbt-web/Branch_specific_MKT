"""Build the 2DNS (pathway) inputs from the mktbranch counts, with a fresh KEGG + Plant Reactome
annotation of ALL genes analysed by mktbranch (not only the genes of the former pipeline).

Annotation rules (same as the published tables, checked with 00_inspect_old_pathway_tables.py):
  KEGG     : Ae. speltoides, Ae. mutica, Ae. tauschii -> T. aestivum ortholog (transcript) -> NCBI GeneID
             (Ensembl Plants BioMart) -> KEGG organism taes ; T. urartu -> own transcript -> NCBI GeneID -> tua
  Reactome : Plant Reactome, Ensembl gene ids: speltoides/mutica -> T. aestivum ortholog gene (R-TAE),
             tauschii -> own gene (R-ATA), urartu -> own gene (R-TUR)
  A pathway = union, by pathway name, of its KEGG and Reactome genes; pathways with >= MIN_GENES genes kept.
Counts per gene (branch-specific impMKT, as in the manuscript): PN = PnNeutral, PS = Ps, DN = Dn_BS,
DS = Ds_BS, length = 3 x n_codons_used. Genes with an undefined PnNeutral are left out (as in mktbranch totals).

Usage: python -I 01_build_pathway_inputs.py <ARTICLE_DIR> <REACTOME_LEVEL: lowest|all> <OUT_DIR>
Outputs (OUT_DIR): genes_stats_<sp>_pathways.csv, input_2DNS_<sp>.csv,
                   mkt/<sp>/branch_specific_MKT_results.tsv, annotation_report.tsv
"""
import csv, re, sys, collections
from pathlib import Path

ART, LEVEL, OUT = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
MIN_GENES = 8
PPI = ART / "Scripts/polarized_MKT/revision_mktbranch/pathways_ppi"
DL = PPI / "downloads"
MKB = ART / "Scripts/polarized_MKT/results/four_species"
SUPP = ART / "supplemental_pdf/supplemental_files/04_branch_specific_MKT_stats"
OLD = ART / "Scripts/2DNS"
SP = {"speltoides": ("File_S7", "taes", "Triticum aestivum", "aestivum"),
      "mutica":     ("File_S8", "taes", "Triticum aestivum", "aestivum"),
      "tauschii":   ("File_S9", "taes", "Aegilops tauschii", "own"),
      "urartu":     ("File_S10", "tua", "Triticum urartu", "own")}
T = lambda v: "TRUE" if v in ("True", "TRUE", "true", "1") else "FALSE"   # R logical


def norm_focal(g):
    """mktbranch / File S gene id -> id used in the published 2DNS tables."""
    g = g.replace("transcript:", "")
    if g.startswith("TuG"):
        return re.sub(r"\.T\d+$", "", g)          # TuG1812G0100000453.01
    return re.sub(r"\.\d+$", "", g)                # EVM0000024, Ammut_EIv1.0_0003110, AET0Gv20006200


def read_tsv(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def biomart(name):
    tx2ncbi = collections.defaultdict(set)
    for r in read_tsv(DL / f"biomart_{name}.tsv"):
        if r.get("NCBI gene (formerly Entrezgene) ID"):
            tx2ncbi[r["Transcript stable ID"]].add(r["NCBI gene (formerly Entrezgene) ID"])
    return tx2ncbi


def kegg(org):
    names = {}
    for line in open(DL / f"kegg_list_{org}.tsv"):
        pid, name = line.rstrip("\n").split("\t")
        names["path:" + pid] = name.rsplit(" - ", 1)[0].strip()   # drop " - Triticum aestivum (bread wheat)"
    g2p = collections.defaultdict(set)
    for line in open(DL / f"kegg_link_{org}.tsv"):
        g, p = line.rstrip("\n").split("\t")
        g2p[g.split(":", 1)[1]].add(names[p])
    return g2p


def reactome(species):
    f = DL / ("Ensembl2PlantReactome_All_Levels.txt" if LEVEL == "all" else "Ensembl2PlantReactome.txt")
    g2p = collections.defaultdict(set)
    with open(f, encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 6 and p[5] == species:
                g2p[p[0]].add(p[3].strip())
    return g2p


tx2ncbi = {"taes": biomart("taestivum_eg_gene"), "tua": biomart("turartu_eg_gene")}
kegg_g2p = {"taes": kegg("taes"), "tua": kegg("tua")}
report = []
OUT.mkdir(parents=True, exist_ok=True)
for sp, (fs, org, rspecies, rsrc) in SP.items():
    supp = {r["gene_id"]: r for r in csv.DictReader(open(next(SUPP.glob(f"{fs}_*.csv")), newline=""))}
    genes = [r for r in read_tsv(MKB / f"genes_{sp}.tsv") if r["status"] == "OK"]
    r_g2p = reactome(rspecies)
    rows, n_na, n_ann = [], 0, 0
    for g in genes:
        orth = (supp.get(g["gene_id"], {}).get("aestivum_ortholog") or "").strip()
        orth = "" if orth == "NA" else orth
        if org == "tua":
            ktx = g["gene_id"].replace("transcript:", "")
        else:
            ktx = orth
        kp = set().union(*[kegg_g2p[org].get(n, set()) for n in tx2ncbi[org].get(ktx, set())]) if ktx else set()
        rgene = re.sub(r"\.\d+$", "", orth) if rsrc == "aestivum" else norm_focal(g["gene_id"])
        rp = r_g2p.get(rgene, set()) if rgene else set()
        if kp or rp:
            n_ann += 1
        if g["PnNeutral"] in ("NA", ""):
            n_na += 1
            continue
        for pw in sorted(kp | rp):
            src = ";".join(s for s, ok in (("KEGG", pw in kp), ("Reactome", pw in rp)) if ok)
            rows.append(dict(gene_id=norm_focal(g["gene_id"]), PN=int(float(g["PnNeutral"])), PS=int(float(g["Ps"])),
                             DN=int(float(g["Dn_BS"])), DS=int(float(g["Ds_BS"])), length=3 * int(g["n_codons_used"]),
                             pathway_name=pw, source=src))
    with open(OUT / f"genes_stats_{sp}_pathways.csv", "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), quoting=csv.QUOTE_NONNUMERIC); w.writeheader(); w.writerows(rows)
    agg = collections.defaultdict(lambda: dict(PN=0, PS=0, DN=0, DS=0, n_genes=0, set_length=0))
    for r in rows:
        a = agg[r["pathway_name"]]
        for k in ("PN", "PS", "DN", "DS"): a[k] += r[k]
        a["n_genes"] += 1; a["set_length"] += r["length"]
    kept = {p: a for p, a in agg.items() if a["n_genes"] >= MIN_GENES}
    with open(OUT / f"input_2DNS_{sp}.csv", "w", newline="") as f:
        w = csv.writer(f, quoting=csv.QUOTE_NONNUMERIC)
        w.writerow(["pathway_name", "PN", "PS", "DN", "DS", "n_genes", "set_length", "dnds", "pnps"])
        for p in sorted(kept):
            a = kept[p]
            w.writerow([p, a["PN"], a["PS"], a["DN"], a["DS"], a["n_genes"], a["set_length"],
                        a["DN"] / a["DS"] if a["DS"] else "NA", a["PN"] / a["PS"] if a["PS"] else "NA"])
    # gene-level MKT table read by 2dns_analysis.Rmd (candidates + fallback pool) and by the PPI Rmd (lengths)
    (OUT / "mkt" / sp).mkdir(parents=True, exist_ok=True)
    with open(OUT / "mkt" / sp / "branch_specific_MKT_results.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["gene_id", "aestivum_ortholog", "number_sites", "num_pol_NS", "num_pol_S", "PnNeutral",
                    "Dn_branch_specific", "Ds_branch_specific", "pos_standard_MKT", "pos_standard_impMKT",
                    "pos_branch_specific_MKT", "pos_branch_specific_impMKT"])
        for g in genes:
            orth = (supp.get(g["gene_id"], {}).get("aestivum_ortholog") or "NA").strip() or "NA"
            w.writerow([norm_focal(g["gene_id"]), orth, 3 * int(g["n_codons_used"]), g["Pn"], g["Ps"], g["PnNeutral"],
                        g["Dn_BS"], g["Ds_BS"], T(g["candidate_raw_MKT_2sp"]), T(g["candidate_raw_impMKT_2sp"]),
                        T(g["candidate_raw_MKT_BS"]), T(g["candidate_raw_impMKT_BS"])])
    # comparison with the published annotation (genes present in both)
    old = collections.defaultdict(set)
    for r in csv.DictReader(open(OLD / f"genes_stats_{sp}_pathways.csv", newline="")):
        old[r["gene_id"]].add(r["pathway_name"])
    new = collections.defaultdict(set)
    for r in rows: new[r["gene_id"]].add(r["pathway_name"])
    common = set(old) & set(new)
    po = sum(len(old[g]) for g in common); pn = sum(len(new[g]) for g in common)
    pb = sum(len(old[g] & new[g]) for g in common)
    report.append(dict(species=sp, reactome_level=LEVEL, genes_mktbranch_OK=len(genes), genes_annotated=n_ann,
                       genes_PnNeutral_NA=n_na, genes_in_pathways=len(new), pathways_any_size=len(agg),
                       pathways_kept=len(kept), old_genes_in_pathways=len(old), old_genes_also_annotated_now=len(common),
                       old_pathways_input=sum(1 for _ in open(OLD / f"input_2DNS_{sp}.csv")) - 1,
                       memberships_old_common=po, memberships_new_common=pn, memberships_shared=pb,
                       pct_old_memberships_recovered=round(100 * pb / po, 1) if po else None))
with open(OUT / "annotation_report.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, list(report[0]), delimiter="\t"); w.writeheader(); w.writerows(report)
for r in report:
    print(r)
