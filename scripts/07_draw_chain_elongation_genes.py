#!/usr/bin/env python3
"""Fig. 6: genes for galactitol use, pyruvate and lactate metabolism, reverse beta-oxidation (chain elongation), acid and
alcohol formation and energy conservation in the 18 chain-elongating genomes of data/chain_elongators.tsv.
Counts = number of genes per genome whose RASTtk function matches the role (regular expressions in
data/chain_elongation_roles.tsv; counts made by scripts/13_count_chain_elongation_genes.py from the RASTtk annotations
exported from KBase). Columns follow the species tree of Fig. 2a.
Usage: python scripts/07_draw_chain_elongation_genes.py"""
import csv, json, io, gzip
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from Bio import Phylo
fams = [f.name for f in font_manager.fontManager.ttflist]
plt.rcParams.update({"font.family": next((f for f in ("Arial", "Liberation Sans", "DejaVu Sans") if f in fams)),
                     "font.size": 6.5, "pdf.fonttype": 42, "svg.fonttype": "none"})
G = list(csv.DictReader(open("data/chain_elongators.tsv"), delimiter="\t")); gen = {g["kbase_ref"]: g for g in G}
FOCAL = G[0]["kbase_ref"]
C = json.load(open("results/chain_elongation/Chain_elongation_gene_counts_18_genomes.json"))
ref_of = {}
for r in csv.DictReader(gzip.open("data/chain_elongation/RAST_functions_18_chain_elongators.tsv.gz", "rt"), delimiter="\t"):
    ref_of.setdefault(r["genome"], r["kbase_ref"])
counts = {ref_of[g]: c for g, c in C["counts"].items()}
roles = C["roles"]
T = json.load(open("data/kbase_reports/SpeciesTree_CE_kbase.json"))
tree = Phylo.read(io.StringIO(T["tree"]), "newick")
for c in list(tree.get_terminals()):
    if not c.name.startswith("user"): tree.prune(c)
tree.root_at_midpoint(); tree.ladderize(reverse=True)
order = [T["users"][c.name] for c in tree.get_terminals()]
MIS = {"GCF_026672255.1"}


AB = {"Caproiciproducens": "Cp.", "Caproicibacter": "Cb.", "Caproicibacterium": "Cbm.", "Clostridium": "Cl.",
      "Megasphaera": "M.", "Eubacterium": "E.", "Pseudoramibacter": "P."}


def lab(g):
    sp, st = g["species"], g["strain"].replace("(unnamed)", "HS")
    if g["assembly_accession"] in MIS: sp = "Caproiciproducens sp."
    if sp.endswith(" sp."): s = r"$\it{" + AB[sp.split()[0]] + "}$ sp."
    elif sp.startswith("Ruminococcaceae"): s = r"$\it{Ruminococcaceae}$ bact."
    else:
        ge, ep = sp.split(" ", 1); s = r"$\it{" + AB[ge] + "\\ " + ep + "}$"
    if st.endswith("T"): st = st[:-1] + "$^{T}$"
    return s + " " + st + ("*" if g["assembly_accession"] in MIS else "")


groups = list(dict.fromkeys(r["group"] for r in roles))
rows = []
for grp in groups:
    rows.append((grp, None, None))
    rows += [(None, r["gene"], r["description"]) for r in roles if r["group"] == grp]
nR, nC = len(rows), len(order)
fig = plt.figure(figsize=(7.2, 8.4))
ax = fig.add_axes([0.33, 0.02, 0.66, 0.80])
cols = {0: "white", 1: "#7b3f61", 2: "#4a1f3d"}
for i, (grp, gene, desc) in enumerate(rows):
    y = nR - i
    if grp:
        ax.text(-0.3, y - 0.1, grp, ha="right", va="center", fontweight="bold", fontsize=6.4); continue
    ax.text(-0.3, y, f"{desc} ($\\it{{{gene}}}$)", ha="right", va="center", fontsize=5.8)
    for j, g in enumerate(order):
        v = counts[g].get(gene, 0)
        ax.add_patch(plt.Rectangle((j + 0.06, y - 0.42), 0.88, 0.84, fc=cols[min(v, 2)], ec="#b3b3b3", lw=0.4))
        if v >= 2: ax.text(j + 0.5, y, str(v), ha="center", va="center", color="white", fontsize=5.0, fontweight="bold")
# column labels and genus-pangenome bar
for j, g in enumerate(order):
    foc = g == FOCAL
    ax.text(j + 0.5, nR + 1.4, lab(gen[g]), rotation=70, ha="left", va="bottom", fontsize=5.8,
            color="#d97706" if foc else "black", rotation_mode="anchor")
    if gen[g]["set"] == "pangenome":
        ax.add_patch(plt.Rectangle((j + 0.06, nR + 0.6), 0.88, 0.45, fc="#7b3f61", ec="none"))
ax.set_xlim(-0.2, nC + 0.2); ax.set_ylim(0.3, nR + 1.2)
ax.axis("off")
# legend
lx = -0.3
ax.add_patch(plt.Rectangle((nC - 6.0, -0.9), 0.6, 0.6, fc=cols[1], ec="#b3b3b3", lw=0.4, clip_on=False))
ax.text(nC - 5.25, -0.6, "1 copy", va="center", fontsize=5.6)
ax.add_patch(plt.Rectangle((nC - 3.6, -0.9), 0.6, 0.6, fc=cols[2], ec="#b3b3b3", lw=0.4, clip_on=False))
ax.text(nC - 2.85, -0.6, "≥2 copies (number)", va="center", fontsize=5.6)
ax.text(-0.3, nR + 0.82, "Genus pangenome", ha="right", va="center", fontsize=5.8, color="#7b3f61")
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"results/figures/Fig6_chain_elongation_genes.{ext}", dpi=600 if ext == "png" else None, bbox_inches="tight")
print("rows", nR, "cols", nC)
