#!/usr/bin/env python3
# Fig S5: schematic of Wagner parsimony orthogroup gains and losses with and without Amphibiicola
# Source: scripts/fig_count_schematic.py
# Output: results/count_paired/Figure_count_schematic.pdf
# Paired Count reconstruction drawn as a rectangular cladogram, like Gonzalez et al. Fig. 3.
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
OUT = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/count_paired/Figure_count_schematic"
GREEN, RED, BLACK = "#1b7837", "#b2182b", "#15181b"
L = dict(color=BLACK, lw=1.3, solid_capstyle="butt")

def tri(ax, x, y, label, h=0.50, w=0.62):
    ax.add_patch(Polygon([[x, y], [x+w, y+h/2], [x+w, y-h/2]], closed=True,
                         fill=False, edgecolor=BLACK, lw=1.3))
    ax.text(x+w+0.07, y, label, va="center", fontsize=8.5, style="italic")

def dot(ax, x, y): ax.plot(x, y, marker="o", color=RED, ms=5.5, zorder=4)

def lab(ax, x, y, name, n, gain=None, loss=None, dy=0.0):
    if gain is not None:
        ax.text(x-0.07, y+0.34+dy, "+%d" % gain, ha="right", fontsize=8, color=GREEN)
        ax.text(x-0.07, y+0.14+dy, "\u2212%d" % loss, ha="right", fontsize=8, color=RED)
    ax.text(x-0.07, y-0.06, name, ha="right", va="top", fontsize=8.5, color=BLACK)
    ax.text(x-0.07, y-0.26, format(n, ","), ha="right", va="top", fontsize=8.5, color=BLACK)

fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.0))

# ---------- A
a = axes[0]
a.set_xlim(0, 5.2); a.set_ylim(0.2, 3.3); a.axis("off")
a.set_title(r"A   without $\it{Amphibiicola}$", fontsize=9.5, loc="left", pad=12)
a.text(0.0, 3.10, "24 Akkermansia + 19 free-living representatives",
       fontsize=7.8, color="#6a6a6a")
xr, xl = 1.35, 2.05
a.plot([xr, 2.25], [2.60, 2.60], **L); tri(a, 2.25, 2.60, "free-living Akkermansiaceae")
a.plot([xr, xr], [2.60, 1.20], **L)
a.plot([xr, xl], [1.20, 1.20], **L)
tri(a, xl, 1.20, "Akkermansia")
dot(a, xr, 2.60); lab(a, xr, 2.60, "reference node", 1344)
dot(a, xl, 1.20); lab(a, xl, 1.20, "LAkkCA", 1227, 152, 269)

# ---------- B
b = axes[1]
b.set_xlim(0, 5.2); b.set_ylim(0.2, 3.3); b.axis("off")
b.set_title(r"B   with $\it{Amphibiicola}$", fontsize=9.5, loc="left", pad=12)
b.text(0.0, 3.10, r"same taxa + 17 $\it{Amphibiicola}$ representatives",
       fontsize=7.8, color="#6a6a6a")
xr, xs, xl = 1.05, 1.80, 2.50
b.plot([xr, 2.55], [2.80, 2.80], **L); tri(b, 2.55, 2.80, "free-living Akkermansiaceae")
b.plot([xr, xr], [2.80, 1.45], **L)
b.plot([xr, xs], [1.45, 1.45], **L)
b.plot([xs, xs], [2.00, 0.80], **L)
b.plot([xs, 2.55], [2.00, 2.00], **L); tri(b, 2.55, 2.00, "Amphibiicola")
b.text(2.48, 2.30, "+132", ha="right", fontsize=8, color=GREEN)
b.text(2.48, 2.12, "\u22128", ha="right", fontsize=8, color=RED)
b.text(2.48, 1.78, "1,392", ha="right", va="top", fontsize=8.5, color=BLACK)
b.plot([xs, xl], [0.80, 0.80], **L)
tri(b, xl, 0.80, "Akkermansia")
dot(b, xr, 2.80); lab(b, xr, 2.80, "reference node", 1358)
dot(b, xs, 1.45); lab(b, xs, 1.45, "shared LCA", 1268, 153, 243)
dot(b, xl, 0.80); lab(b, xl, 0.80, "LAkkCA", 1270, 46, 44)

fig.text(0.5, 0.02, "black: orthogroups reconstructed at the node    green: gained    red: lost",
         ha="center", fontsize=7.8, color="#6a6a6a")
fig.tight_layout(rect=[0, 0.045, 1, 1])
for e in ("pdf", "png"):
    fig.savefig("%s.%s" % (OUT, e), dpi=300, bbox_inches="tight", metadata=({"Author": "Leila Shadmani Asdel", "Creator": None, "Producer": None} if e == "pdf" else ({"Author": "Leila Shadmani Asdel", "Software": None} if e == "png" else None)))
    print("wrote %s.%s" % (OUT, e))
