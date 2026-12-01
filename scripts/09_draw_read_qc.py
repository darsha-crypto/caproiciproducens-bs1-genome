#!/usr/bin/env python3
"""Read-quality figure from FastQC v0.12.1 reports (fastqc_data.txt) produced in KBase.
PacBio RS II subreads (SRA run): a, read-length distribution; b, per-read mean quality; c, per-position base quality.
Optional Illumina RNA-seq reads (read 1 and read 2): d, per-position base quality.
Summary statistics are in Table 1 of the manuscript and are not repeated here.
Usage: python scripts/09_draw_read_qc.py <pacbio_fastqc_data.txt> <out_prefix> [<rna_R1_fastqc_data.txt> <rna_R2_fastqc_data.txt>]"""
import sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
fams = [f.name for f in font_manager.fontManager.ttflist]
plt.rcParams.update({"font.family": next((f for f in ("Arial", "Liberation Sans", "DejaVu Sans") if f in fams)),
                     "font.size": 7, "pdf.fonttype": 42, "svg.fonttype": "none",
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.direction": "in", "ytick.direction": "in"})
def module(path, name):
    rows, on = [], False
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">>" + name): on = True; continue
        if on and line.startswith(">>END_MODULE"): break
        if on and not line.startswith("#"): rows.append(line.split("\t"))
    return rows
def mid(r):
    a, _, b = r.partition("-"); return (float(a) + float(b or a)) / 2
def nice(v, step):
    return step * np.ceil(v / step)
pb, out = sys.argv[1:3]; rna = sys.argv[3:5] if len(sys.argv) > 4 else None
COL = "#2b7a8c"
n = 4 if rna else 3
fig, axs = plt.subplots(1, n, figsize=(7.2, 2.3), gridspec_kw={"width_ratios": [1.4, 1, 1.2] + ([1.1] if rna else []), "wspace": 0.45})
# a
ax = axs[0]
rows = module(pb, "Sequence Length Distribution")
lo = [float(r[0].partition("-")[0]) / 1000 for r in rows]; hi = [float(r[0].partition("-")[2] or r[0]) / 1000 for r in rows]
cnt = np.array([float(r[1]) for r in rows]); cum = np.cumsum(cnt) / cnt.sum()
ax.bar(lo, cnt / 1000, width=[h - l for l, h in zip(lo, hi)], align="edge", color=COL, edgecolor="none")
xm = nice(hi[int(np.searchsorted(cum, 0.999))], 10)       # x-axis ends where 99.9% of reads are included
ym = nice((cnt / 1000).max(), 2)
print(f"read-length axis truncated at {xm:.0f} kb; {100 * cnt[np.array(lo) >= xm].sum() / cnt.sum():.2f}% of reads are longer")
ax.set_xlim(0, xm); ax.set_xticks(np.arange(0, xm + 1, 10)); ax.set_ylim(0, ym); ax.set_yticks(np.arange(0, ym + 0.01, 2))
ax.set_xlabel("Read length (kb)"); ax.set_ylabel("Reads (×1,000)")
# b
ax = axs[1]
Q = [(float(q), float(c)) for q, c in module(pb, "Per sequence quality scores")]; tot = sum(c for _, c in Q)
ax.bar([q for q, _ in Q], [100 * c / tot for _, c in Q], width=0.7, color=COL, edgecolor="none")
ym = nice(max(100 * c / tot for _, c in Q), 10)
qx = int(nice(max(q for q, c in Q if c / tot > 0.001) + 1, 2)); ym = nice(max(100 * c / tot for _, c in Q), 5)
ax.set_xlim(0, qx); ax.set_xticks(range(0, qx + 1, 2)); ax.set_ylim(0, ym); ax.set_yticks(np.arange(0, ym + 1, 5 if ym <= 25 else 10 if ym % 10 == 0 else 5))
ax.set_xlabel("Mean quality of read (Phred)"); ax.set_ylabel("Reads (%)")
# c
ax = axs[2]
B = [r for r in module(pb, "Per base sequence quality") if r[3] != "NaN"]
XMAX = int(5 * np.floor(max(mid(r[0]) for r in B) / 1000 / 5))   # positions with quartiles (enough reads)
B = [r for r in B if mid(r[0]) / 1000 <= XMAX]
x = [mid(r[0]) / 1000 for r in B]
ax.plot(x, [float(r[1]) for r in B], color=COL, lw=1.1)
for j in (3, 4): ax.plot(x, [float(r[j]) for r in B], color=COL, lw=0.6, ls=(0, (3, 2)))
ax.set_xlim(0, XMAX); ax.set_xticks(range(0, XMAX + 1, 5)); QY = int(2 * np.ceil(max(float(r[4]) for r in B) / 2))
ax.set_ylim(0, QY); ax.set_yticks(range(0, QY + 1, 2))
ax.set_xlabel("Position in read (kb)"); ax.set_ylabel("Base quality (Phred)")
# d
if rna:
    ax = axs[3]
    for f, c, lab in zip(rna, ("#2b7a8c", "#b07aa1"), ("Read 1", "Read 2")):
        B = module(f, "Per base sequence quality"); x = [mid(r[0]) for r in B]
        ax.plot(x, [float(r[1]) for r in B], color=c, lw=1.1, label=lab)
        ax.fill_between(x, [float(r[3]) for r in B], [float(r[4]) for r in B], color=c, alpha=0.15, lw=0)
    ax.set_xlim(0, 100); ax.set_xticks(range(0, 101, 20)); ax.set_ylim(0, 40); ax.set_yticks(range(0, 41, 10))
    ax.set_xlabel("Position in read (bp)"); ax.set_ylabel("Base quality (Phred)"); ax.legend(frameon=False, loc="lower left")
for a, l in zip(axs, "abcd"):
    a.text(-0.2, 1.04, l, transform=a.transAxes, fontsize=9, fontweight="bold", va="bottom")
fig.subplots_adjust(left=0.075, right=0.975, bottom=0.19, top=0.9)
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"{out}.{ext}", dpi=600)
