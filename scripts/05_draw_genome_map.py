#!/usr/bin/env python3
"""Fig. 1: circular maps of the chromosome and plasmid of Caproiciproducens galactitolivorans BS-1T
(GenBank GCA_008807115.1) with the Prokka annotation.
Usage: python scripts/05_draw_genome_map.py <assembly.fasta> <prokka.gff> <out_prefix>
Rings (outside in): scale; CDS forward strand; CDS reverse strand; tRNA and rRNA genes;
GC content (deviation from the replicon mean) and GC skew (G-C)/(G+C) in sliding windows
(chromosome 5-kb windows, 1-kb step; plasmid 500-bp windows, 100-bp step)."""
import sys, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib import font_manager
from pycirclize import Circos
fams = [f.name for f in font_manager.fontManager.ttflist]
plt.rcParams.update({"font.family": next((f for f in ("Arial", "Liberation Sans", "DejaVu Sans") if f in fams)),
                     "pdf.fonttype": 42, "svg.fonttype": "none"})
fa, gff, out = sys.argv[1:4]
seqs, cur = {}, None
for l in open(fa):
    if l.startswith(">"): cur = l[1:].split()[0]; seqs[cur] = []
    else: seqs[cur].append(l.strip().upper())
seqs = {k: "".join(v) for k, v in seqs.items()}
genes, cds = {}, set()
for l in open(gff):
    if l.startswith("#") or l.count("\t") < 8: continue
    c = l.rstrip("\n").split("\t"); a = dict(x.strip().split("=", 1) for x in c[8].split(";") if "=" in x)
    if c[2] == "gene": genes[a["ID"]] = (c[0], int(c[3]) - 1, int(c[4]), c[6], a.get("product", ""))
    if c[2] == "CDS": cds.add(a["Parent"].replace("_mRNA", ""))
C = {"cds": "#7b3f61", "tRNA": "#d97706", "rRNA": "#be185d", "gcp": "#4a1f3d", "gcn": "#9e9e9e", "skp": "#4d7c0f", "skn": "#c2410c"}

def draw(ax, rid, label, W, S, tick, major, fmt, rna_pad, size):
    seq = seqs[rid]; L = len(seq)
    G = [(s, e, st, p) for g, (r, s, e, st, p) in genes.items() if r == rid and g in cds]
    R = [(s, e, "rRNA" if "ribosomal RNA" in p else "tRNA") for g, (r, s, e, st, p) in genes.items() if r == rid and g not in cds]
    print(rid, "CDS", len(G), "tRNA", sum(x[2] == "tRNA" for x in R), "rRNA", sum(x[2] == "rRNA" for x in R))
    pos = np.arange(0, L, S); gc, sk = [], []
    for p in pos:
        w = (seq + seq[:W])[p:p + W]; g, c = w.count("G"), w.count("C")
        gc.append((g + c) / W); sk.append((g - c) / (g + c) if g + c else 0)
    gc = np.array(gc) - np.mean(gc); sk = np.array(sk); x = pos + W / 2; x[x > L] = L
    circos = Circos({rid: L}, space=0); sec = circos.sectors[0]; sec.axis(fc="none", ec="none")
    t0 = sec.add_track((97, 98)); t0.axis(fc="black")
    t0.xticks_by_interval(tick, label_size=6, label_orientation="vertical",
                          label_formatter=lambda v: fmt(v) if v % major == 0 else "", tick_length=1.5)
    t1 = sec.add_track((89, 95.5)); t1.axis(fc="#f4f6f8", ec="none")
    t2 = sec.add_track((82, 88.5)); t2.axis(fc="#f4f6f8", ec="none")
    for s, e, st, p in G: (t1 if st == "+" else t2).rect(s, e, fc=C["cds"], ec="none", lw=0)
    t3 = sec.add_track((76, 81)); t3.axis(fc="none", ec="none")
    for s, e, k in R: t3.rect(s - rna_pad, e + rna_pad, fc=C[k], ec="none", lw=0)
    t4 = sec.add_track((58, 74)); t4.axis(fc="none", ec="none"); v = np.abs(gc).max()
    t4.fill_between(x, np.where(gc > 0, gc, 0), vmin=-v, vmax=v, color=C["gcp"], lw=0)
    t4.fill_between(x, np.where(gc < 0, gc, 0), vmin=-v, vmax=v, color=C["gcn"], lw=0)
    t5 = sec.add_track((38, 56)); t5.axis(fc="none", ec="none"); v = np.abs(sk).max()
    t5.fill_between(x, np.where(sk > 0, sk, 0), vmin=-v, vmax=v, color=C["skp"], lw=0)
    t5.fill_between(x, np.where(sk < 0, sk, 0), vmin=-v, vmax=v, color=C["skn"], lw=0)
    circos.text(label.format(L=L, gc=100 * (seq.count("G") + seq.count("C")) / L), size=size, r=0)
    circos.plotfig(ax=ax)

fig = plt.figure(figsize=(7.2, 5.4))
axa = fig.add_axes([0.0, 0.08, 0.68, 0.9], projection="polar")
axb = fig.add_axes([0.66, 0.36, 0.34, 0.45], projection="polar")
chrom = max(seqs, key=lambda k: len(seqs[k])); plas = min(seqs, key=lambda k: len(seqs[k]))
draw(axa, chrom, "$\\it{{Caproiciproducens}}$\n$\\it{{galactitolivorans}}$ BS-1$^{{T}}$\n\nchromosome\n{L:,} bp\nGC {gc:.1f}%",
     5000, 1000, 100_000, 500_000, lambda v: f"{v/1e6:.1f} Mb", 2500, 7)
draw(axb, plas, "plasmid\n{L:,} bp\nGC {gc:.1f}%", 500, 100, 1000, 5000, lambda v: f"{v/1e3:.0f} kb", 40, 6)
fig.text(0.02, 0.97, "a", fontsize=9, fontweight="bold"); fig.text(0.67, 0.83, "b", fontsize=9, fontweight="bold")
fig.legend(handles=[Patch(color=C["cds"], label="CDS (outer, forward; inner, reverse strand)"), Patch(color=C["tRNA"], label="tRNA gene"),
                    Patch(color=C["rRNA"], label="rRNA gene"), Patch(color=C["gcp"], label="GC content above mean"),
                    Patch(color=C["gcn"], label="GC content below mean"), Patch(color=C["skp"], label="GC skew +"),
                    Patch(color=C["skn"], label="GC skew −")], loc="lower center", ncol=4, frameon=False, fontsize=6.5,
           bbox_to_anchor=(0.5, 0.0))
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"{out}.{ext}", dpi=600 if ext == "png" else None, bbox_inches="tight")
