"""Manuscript figure: UpSet of the impMKT candidates (raw p < 0.05) shared between Ae. speltoides and Ae. mutica, merged with the
branch decomposition of the two-species divergence (mktbranch figures upset_speltoides_mutica_impMKT_raw.pdf and
upset_speltoides_mutica_impMKT_raw_branch_decomposition.pdf). The intersection bars of the UpSet plot are replaced by the
number of pairs printed left of each row; set sizes are drawn above the dot matrix. No title (caption in LaTeX).
Inputs: results/four_species/upset_speltoides_mutica_impMKT_raw_pairs.tsv and *_branch_decomposition.tsv (written by mktbranch).
Run from polarized_MKT:  pixi run python -I revision_mktbranch/figures/scripts/01_upset_branch_decomposition.py"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RES = Path("results/four_species")
OUT = Path("revision_mktbranch/figures")
PARTS = [("decomp_focal_N", "Focal branch, non-synonymous", "#1b6ca8"), ("decomp_focal_S", "Focal branch, synonymous", "#7fb3d5"),
         ("decomp_out1_N", "Outgroup-1 branch, non-synonymous", "#c0392b"), ("decomp_out1_S", "Outgroup-1 branch, synonymous", "#f1948a"),
         ("decomp_unpol", "Unpolarizable (3 different bases)", "#999999")]
keys = ["c2sp_1", "cBS_1", "c2sp_2", "cBS_2"]
short = {"c2sp_1": "Ae. speltoides impMKT 2sp", "cBS_1": "Ae. speltoides BS impMKT", "c2sp_2": "Ae. mutica impMKT 2sp", "cBS_2": "Ae. mutica BS impMKT"}
LONG = {"Ae. speltoides 2-species": "c2sp_1", "Ae. speltoides branch-specific": "cBS_1", "Ae. mutica 2-species": "c2sp_2",
        "Ae. mutica branch-specific": "cBS_2"}

pairs = pd.read_csv(RES / "upset_speltoides_mutica_impMKT_raw_pairs.tsv", sep="\t")
for k in keys:
    pairs[k] = pairs[k].astype(str).isin(["True", "TRUE", "1"])
tab = pd.read_csv(RES / "upset_speltoides_mutica_impMKT_raw_branch_decomposition.tsv", sep="\t")
groups = list(dict.fromkeys(tab.group))                       # order of the mktbranch figure (reference first)


def members(g):
    if g.startswith("All tested"):
        return None
    on = [LONG[x.strip()] for x in g.replace("Candidate in:", "").split("+")]
    return [k in on for k in keys]


sizes = pairs[keys].sum()
n = len(groups)
fig = plt.figure(figsize=(13, 2.3 + 0.42 * n))
gs = fig.add_gridspec(2, 3, width_ratios=[1.35, 4, 4], height_ratios=[1.0, 0.42 * n], wspace=0.16, hspace=0.12)
ax_size = fig.add_subplot(gs[0, 0]); ax_dot = fig.add_subplot(gs[1, 0])
axes = [fig.add_subplot(gs[1, 1], sharey=ax_dot), fig.add_subplot(gs[1, 2], sharey=ax_dot)]
# set sizes above the dot matrix
b = ax_size.bar(range(4), sizes.values, color="#777777", width=0.55)
ax_size.bar_label(b, fontsize=8)
ax_size.set_xlim(-0.5, 3.5); ax_size.set_xticks([]); ax_size.set_ylabel("Set size", fontsize=8); ax_size.tick_params(labelsize=7)
for s in ("top", "right"):
    ax_size.spines[s].set_visible(False)
# dot matrix with the number of pairs of each intersection
for i, g in enumerate(groups):
    m = members(g)
    npairs = int(tab[tab.group == g].n_pairs.iloc[0])
    if m is None:
        ax_dot.text(1.5, 0, "all tested pairs", ha="center", va="center", fontsize=8, fontstyle="italic")
    else:
        on = [j for j, x in enumerate(m) if x]
        ax_dot.scatter(range(4), [i] * 4, s=40, color="#dddddd", zorder=1)
        ax_dot.scatter(on, [i] * len(on), s=40, color="#333333", zorder=2)
        if len(on) > 1:
            ax_dot.plot([min(on), max(on)], [i, i], color="#333333", lw=1.5, zorder=2)
    ax_dot.text(-0.7, i, f"{npairs}", ha="right", va="center", fontsize=8)
ax_dot.text(-0.7, -1.0, "pairs", ha="right", va="center", fontsize=8, fontweight="bold")
ax_dot.set_xticks(range(4), [short[k] for k in keys], rotation=35, ha="right", rotation_mode="anchor", fontsize=8)
ax_dot.set_xlim(-0.5, 3.5); ax_dot.set_ylim(n - 0.5, -0.5)
ax_dot.tick_params(left=False, labelleft=False, bottom=False)
for s in ax_dot.spines.values():
    s.set_visible(False)
ax_dot.axhline(0.5, color="black", lw=0.8)
# branch decomposition
for ax, sp, lab in zip(axes, ("speltoides", "mutica"), ("Ae. speltoides", "Ae. mutica")):
    sub = tab[tab.species == sp].set_index("group").loc[groups].reset_index()
    left = np.zeros(len(sub))
    for col, l, color in PARTS:
        pct = np.where(sub.n_differences > 0, 100 * sub[col] / sub.n_differences.replace(0, np.nan), 0)
        ax.barh(range(len(sub)), pct, left=left, color=color, label=l, height=0.65)
        for i, p in enumerate(pct):
            if p >= 8:
                ax.text(left[i] + p / 2, i, f"{p:.0f} %", ha="center", va="center", color="white", fontsize=7)
        left += np.nan_to_num(pct)
    for i, v in enumerate(sub.n_differences):
        ax.text(101, i, f"{int(v):,}".replace(",", " "), va="center", fontsize=7, clip_on=False)
    ax.axhline(0.5, color="black", lw=0.8)
    ax.set_xlim(0, 100); ax.tick_params(left=False, labelleft=False)
    ax.set_title(f"{lab} (focal species): two-species differences", fontstyle="italic", fontsize=10, pad=8)
    ax.set_xlabel("% of the fixed differences counted by the two-species test\n(number at right: Dn + Ds, summed over the group)", fontsize=8)
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.55, 0.02), ncol=3, frameon=False, fontsize=9)
OUT.mkdir(parents=True, exist_ok=True)
for ext in ("pdf", "png"):
    fig.savefig(OUT / f"fig_upset_branch_decomposition_impMKT.{ext}", bbox_inches="tight", dpi=300)
print("pairs tested by both tests in both species:", int(tab[tab.group.str.startswith('All')].n_pairs.iloc[0]),
      "| union of candidates:", len(pairs), "| set sizes:", dict(sizes),
      "| shared 2sp:", int((pairs.c2sp_1 & pairs.c2sp_2).sum()), "| shared BS:", int((pairs.cBS_1 & pairs.cBS_2).sum()))
