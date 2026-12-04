#!/usr/bin/env python3
"""Fig. 2: (a) KBase species tree (Insert GenomeSet Into SpeciesTree v2.2.0; 49 core COG families, FastTree2; object
187207/584/1) of the 18 chain-elongating genomes in data/chain_elongators.tsv. The 10 public genomes that KBase adds as
nearest neighbours are pruned; the tree is midpoint-rooted and node numbers are FastTree local support values >= 0.9.
(b) FastANI (KBase report 187207/503/1; mean of both directions) between the 10 genomes of the Caproiciproducens pangenome.
Usage: python scripts/04_draw_species_tree.py"""
import argparse, csv, io, json, os, math
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import ListedColormap, BoundaryNorm
from Bio import Phylo
fams = [f.name for f in font_manager.fontManager.ttflist]
plt.rcParams.update({"font.family": next((f for f in ("Arial", "Liberation Sans", "DejaVu Sans") if f in fams)),
                     "font.size": 7, "pdf.fonttype": 42, "svg.fonttype": "none"})
ap = argparse.ArgumentParser()
ap.add_argument("--tree", default="data/kbase_reports/SpeciesTree_CE_kbase.json")
ap.add_argument("--genomes", default="data/chain_elongators.tsv")
ap.add_argument("--ani", default="results/ani/FastANI_pairs_Caproiciproducens_kbase_187207_503.tsv")
ap.add_argument("--out", default="results/figures")
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
J = json.load(open(a.tree)); G = list(csv.DictReader(open(a.genomes), delimiter="\t")); gen = {g["kbase_ref"]: g for g in G}
FOCAL = G[0]["kbase_ref"]
NCBI_MISNAMED = {"GCF_026672255.1"}   # deposited as C. galactitolivorans, but 84.4% ANI to the type strain


def label(g, short=False):
    sp, st, acc = g["species"], g["strain"], g["assembly_accession"]
    st = st.replace("(unnamed)", "").strip()
    if acc in NCBI_MISNAMED: sp = "Caproiciproducens sp."
    if sp.endswith(" sp."): s = r"$\it{" + sp[:-4] + "}$ sp."
    elif sp.startswith("Ruminococcaceae bacterium"): s = r"$\it{Ruminococcaceae}$ bacterium"
    else:
        ge, ep = sp.split(" ", 1)
        s = r"$\it{" + (ge[0] + "." if short and ge == "Caproiciproducens" else ge) + r"\ " + ep + "}$"
    st = st.replace("BS-1T", "BS-1$^{T}$")
    if st.endswith("T") and not st.endswith("$"): st = st[:-1] + "$^{T}$"
    if not st: st = "hot-spring isolate" if not short else "HS"
    out = f"{s} {st}".strip()
    if acc in NCBI_MISNAMED: out += "*"
    return out if short else out + f" ({acc})"


# ---------- a: tree
tree = Phylo.read(io.StringIO(J["tree"]), "newick")
for c in list(tree.get_terminals()):
    if not c.name.startswith("user"): tree.prune(c)
tree.root_at_midpoint(); tree.ladderize(reverse=True)
fig = plt.figure(figsize=(7.2, 7.6))
ax = fig.add_axes([0.02, 0.47, 0.96, 0.52])
Phylo.draw(tree, axes=ax, do_show=False, label_func=lambda c: "", show_confidence=False)
xmax = max(tree.distance(c) for c in tree.get_terminals())
ys = {c: i + 1 for i, c in enumerate(tree.get_terminals())}
for c, y in ys.items():
    g = gen[J["users"][c.name]]; foc = g["kbase_ref"] == FOCAL
    ax.text(tree.distance(c) + xmax * 0.012, y, label(g), va="center", fontsize=6.4,
            color="#d97706" if foc else "black", fontweight="bold" if foc else "normal")
    ax.plot(tree.distance(c), y, "s" if g["set"] == "pangenome" else "o", ms=3.2,
            mfc="#7b3f61" if g["set"] == "pangenome" else "white", mec="#7b3f61", mew=0.7, zorder=5)
def ny(cl): return ys[cl] if cl.is_terminal() else (ny(cl.clades[0]) + ny(cl.clades[-1])) / 2
for cl in tree.get_nonterminals():
    if cl.confidence is not None and cl != tree.root and cl.confidence >= 0.9:
        ax.text(tree.distance(cl) - xmax * 0.008, ny(cl) - 0.3, f"{cl.confidence:.2f}".rstrip("0").rstrip("."), fontsize=5, ha="right", va="bottom", color="#555555")
for l in ax.get_lines(): l.set_linewidth(0.8)
for cc in ax.collections: cc.set_linewidth(0.8)
for s in ("top", "right", "left", "bottom"): ax.spines[s].set_visible(False)
ax.set_yticks([]); ax.set_ylabel(""); ax.set_xticks([]); ax.set_xlabel("")
ax.set_xlim(-xmax * 0.02, xmax * 1.8); ax.set_ylim(len(ys) + 1.2, 0.2)
SB = 0.1 if xmax > 0.4 else 0.05  # scale bar in substitutions per site
yb = len(ys) + 0.7
ax.plot([0, SB], [yb, yb], color="black", lw=0.9, solid_capstyle="butt")
ax.text(SB / 2, yb - 0.25, f"{SB:g}", ha="center", va="bottom", fontsize=6)
ax.plot([], [], "s", ms=3.2, mfc="#7b3f61", mec="#7b3f61", label="Genus pangenome (10 genomes)")
ax.plot([], [], "o", ms=3.2, mfc="white", mec="#7b3f61", label="Other chain-elongating bacteria")
ax.legend(loc="upper left", frameon=False, fontsize=6, handletextpad=0.3)
ax.text(-0.01, 1.0, "a", transform=ax.transAxes, fontsize=10, fontweight="bold", va="top")
Phylo.write(tree, os.path.join(a.out, "Fig2_species_tree.nwk"), "newick")

# ---------- b: ANI heat map (pangenome genomes, tree order)
pg = [J["users"][c.name] for c in tree.get_terminals() if gen[J["users"][c.name]]["set"] == "pangenome"]
def key_of(name):
    if name.endswith("_BS-1"): return "GCA_008807115.1"             # the complete genome of this study (KBase 191240/112)
    return "_".join(name.split("_")[-2:]) if name.split("_")[-2] in ("GCF", "GCA") else None
acc_ref = {gen[r]["assembly_accession"]: r for r in pg}
pairs = {}
for r in csv.DictReader(open(a.ani), delimiter="\t"):
    q, s = key_of(r["query"]), key_of(r["reference"])
    if q in acc_ref and s in acc_ref: pairs.setdefault(frozenset((q, s)), []).append(float(r["ani"]))
n = len(pg); A = np.full((n, n), np.nan)
for i, ri in enumerate(pg):
    for j, rj in enumerate(pg):
        if i == j: A[i, j] = 100; continue
        v = pairs.get(frozenset((gen[ri]["assembly_accession"], gen[rj]["assembly_accession"])))
        if v: A[i, j] = sum(v) / len(v)
with open("results/ani/FastANI_matrix_Caproiciproducens_mean_reciprocal.tsv", "w") as f:
    f.write("genome\t" + "\t".join(gen[r]["assembly_accession"] for r in pg) + "\n")
    for i, r in enumerate(pg): f.write(gen[r]["assembly_accession"] + "\t" + "\t".join("NA" if np.isnan(x) else f"{x:.2f}" for x in A[i]) + "\n")
bounds = [75, 80, 85, 90, 95, 97, 99, 100.01]
cmap = ListedColormap(["#fff7f3", "#fde0dd", "#fcc5c0", "#fa9fb5", "#f768a1", "#c51b8a", "#7a0177"]); cmap.set_bad("#e6e6e6")
norm = BoundaryNorm(bounds, cmap.N)
axb = fig.add_axes([0.30, 0.04, 0.38, 0.36])
axb.imshow(np.ma.masked_invalid(A), cmap=cmap, norm=norm, aspect="equal")
for i in range(n):
    for j in range(n):
        if i == j: continue
        v = A[i, j]
        axb.text(j, i, "n.d." if np.isnan(v) else f"{v:.1f}", ha="center", va="center", fontsize=5.0, color="white" if (not np.isnan(v) and v >= 95) else "black")
labs = [label(gen[r], short=True) for r in pg]
axb.set_xticks(range(n)); axb.set_xticklabels(labs, rotation=55, ha="right", fontsize=5.8)
axb.set_yticks(range(n)); axb.set_yticklabels(labs, fontsize=5.8)
for t, r in zip(axb.get_yticklabels(), pg):
    if r == FOCAL: t.set_color("#d97706")
for t, r in zip(axb.get_xticklabels(), pg):
    if r == FOCAL: t.set_color("#d97706")
axb.tick_params(length=0)
for s_ in axb.spines.values(): s_.set_visible(False)
cax = fig.add_axes([0.71, 0.12, 0.012, 0.22])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, ticks=bounds[:-1] + [100])
cb.ax.tick_params(labelsize=5.5, length=2, direction="in"); cb.set_label("ANI (%)", fontsize=6.5)
axb.text(-0.75, 1.03, "b", transform=axb.transAxes, fontsize=10, fontweight="bold", va="bottom")
for ext in ("png", "pdf", "svg"):
    fig.savefig(os.path.join(a.out, f"Fig2_species_tree.{ext}"), dpi=600 if ext == "png" else None, bbox_inches="tight")
print("tips", len(ys), "ANI", n)
