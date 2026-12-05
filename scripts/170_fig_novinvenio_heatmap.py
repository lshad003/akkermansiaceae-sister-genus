#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# NovInvenio candidate heatmap for slides, 17 novel targets vs 24 Akkermansia.
# Two column blocks only: presence in the 17 novel proteomes, and TBLASTN hits in the
# 24 Akkermansia genomes. The 24 Akkermansia PROTEOMES are deliberately omitted: absence
# there is the selection criterion, not a result.
# Panel A: 244 candidate units, 124 families above, 120 unclustered below.
# Panel B: zwf, gnd, opcA.
import csv, os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

P   = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/novinvenio_full/nf_results/novinvenio_full"
OUT = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/figures"
NOV = ["Nov%02d" % i for i in range(1, 18)]
AKK = ["Akk%02d" % i for i in range(1, 25)]
NN, NA, GAP = len(NOV), len(AKK), 1
WIDTH = NN + GAP + NA

for t in NOV:
    if not os.path.isfile(os.path.join(P, "novelties.%s.tsv" % t)):
        sys.exit("REFUSED: missing novelties.%s.tsv" % t)

units, nrows, tb_raw, disagree = {}, 0, [], 0
for t in NOV:
    with open(os.path.join(P, "novelties.%s.tsv" % t)) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            nrows += 1
            fam = r["family_id"].strip()
            key = fam or r["protein_id"].strip()
            nov = np.array([int(r[c]) for c in NOV], dtype=int)
            raw = (r.get("tblastn_outgroup_hits") or "").strip()
            if raw:
                tb_raw.append(raw)
            tb = np.zeros(NA, dtype=int)
            for m in re.findall(r"Akk(\d{2})", raw):
                i = int(m) - 1
                if 0 <= i < NA:
                    tb[i] = 1
            if key in units:
                u = units[key]
                if not np.array_equal(u["nov"], nov):
                    disagree += 1
                u["nov"] = np.maximum(u["nov"], nov)
                u["tb"]  = np.maximum(u["tb"], tb)
            else:
                units[key] = {"nov": nov, "tb": tb, "fam": bool(fam),
                              "sp": r.get("Best_Swissprot", ""), "pf": r.get("Pfam_Names", "")}

fams  = [k for k, u in units.items() if u["fam"]]
sings = [k for k, u in units.items() if not u["fam"]]
print("rows read                %d" % nrows)
print("units                    %d  (families %d, unclustered %d)" % (len(units), len(fams), len(sings)))
print("units with a TBLASTN hit %d" % sum(1 for u in units.values() if u["tb"].sum() > 0))
print("families whose presence vectors disagreed across rows: %d" % disagree)
if tb_raw and not any(re.search(r"Akk\d{2}", s) for s in tb_raw):
    sys.exit("REFUSED: tblastn_outgroup_hits holds no AkkNN tokens. Examples: %s"
             % " | ".join(tb_raw[:3]))
if len(units) != 244:
    sys.exit("REFUSED: expected 244 units, got %d" % len(units))

def pick(sp, pf):
    h = [k for k, u in units.items()
         if (sp and re.search(sp, u["sp"])) or (pf and re.search(pf, u["pf"]))]
    return h[0] if h else None

ppp = [("zwf", pick(r"GN=zwf\b", None)),
       ("gnd", pick(r"GN=(gnd|GND1)\b", None)),
       ("opcA", pick(None, r"OpcA"))]
miss = [g for g, k in ppp if k is None]
if miss:
    sys.exit("REFUSED: could not locate %s" % ", ".join(miss))

BG = 3
def row(u):
    v = np.full(WIDTH, BG, dtype=int)
    v[0:NN] = u["nov"]
    v[NN + GAP:] = np.where(u["tb"] == 1, 2, 0)
    return v

by = lambda k: (-units[k]["nov"].sum(), -units[k]["tb"].sum())
order = sorted(fams, key=by) + sorted(sings, key=by)
A = np.vstack([row(units[k]) for k in order])
B = np.vstack([row(units[k]) for _, k in ppp])

cmap = ListedColormap(["#E3E7EB", "#2A6EBB", "#D98A2B", "#FFFFFF"])
fig  = plt.figure(figsize=(12.0, 7.2), facecolor="white")
gs   = fig.add_gridspec(2, 1, height_ratios=[6.0, 1.15], hspace=0.22,
                        left=0.105, right=0.775, top=0.845, bottom=0.145)

def frame(ax, n):
    ax.axvline(NN - 0.5, color="white", lw=3.0)
    ax.axvline(NN + GAP - 0.5, color="white", lw=3.0)
    ax.set_xlim(-0.5, WIDTH - 0.5)
    ax.set_ylim(n - 0.5, -0.5)
    for s in ax.spines.values():
        s.set_visible(False)

axA = fig.add_subplot(gs[0])
axA.imshow(A, cmap=cmap, vmin=0, vmax=3, aspect="auto", interpolation="nearest")
frame(axA, A.shape[0])
axA.set_xticks([]); axA.set_yticks([])
axA.axhline(len(fams) - 0.5, color="#555555", lw=1.2)
axA.set_title("A   All lineage-specific candidates", loc="left",
              fontsize=13.5, fontweight="bold", pad=30)
for x, lab in ((NN / 2.0 - 0.5, "Novel genus proteomes (17)"),
               (NN + GAP + NA / 2.0 - 0.5, "Akkermansia genomes, TBLASTN (24)")):
    axA.text(x, 1.012, lab, transform=axA.get_xaxis_transform(),
             ha="center", va="bottom", fontsize=10.5, clip_on=False)
for y, lab in ((len(fams) / 2.0, "124 families"), (len(fams) + len(sings) / 2.0, "120 unclustered")):
    axA.text(-0.012, y, lab, transform=axA.get_yaxis_transform(),
             ha="right", va="center", fontsize=9.5, rotation=90, clip_on=False)

axB = fig.add_subplot(gs[1])
axB.imshow(B, cmap=cmap, vmin=0, vmax=3, aspect="auto", interpolation="nearest")
frame(axB, B.shape[0])
axB.set_yticks(range(3))
axB.set_yticklabels([g for g, _ in ppp], fontsize=12.5, fontweight="bold", fontstyle="italic")
axB.tick_params(axis="y", length=0)
axB.set_xticks(list(range(NN)) + list(range(NN + GAP, WIDTH)))
axB.set_xticklabels(NOV + AKK, fontsize=6.4, rotation=90)
axB.tick_params(axis="x", length=1.5, pad=1.5)
axB.set_title("B   Oxidative pentose phosphate pathway", loc="left",
              fontsize=13.5, fontweight="bold", pad=8)
for i, (_, k) in enumerate(ppp):
    u = units[k]
    axB.text(1.016, i, "%2d/17 present   %d/24 hits" % (u["nov"].sum(), u["tb"].sum()),
             transform=axB.get_yaxis_transform(), va="center", ha="left",
             fontsize=9.5, family="monospace", clip_on=False)

fig.legend(handles=[Patch(facecolor="#2A6EBB", label="Present (protein search)"),
                    Patch(facecolor="#D98A2B", label="TBLASTN hit in genome"),
                    Patch(facecolor="#E3E7EB", label="Absent")],
           loc="upper right", bbox_to_anchor=(0.775, 0.975), ncol=3,
           frameon=False, fontsize=10.5, handlelength=1.5, columnspacing=1.4)
fig.text(0.105, 0.045,
         "The 24 Akkermansia proteomes are not shown: absence there is the selection "
         "criterion, not a result.", fontsize=9, color="#444444")

os.makedirs(OUT, exist_ok=True)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, "fig_novinvenio_heatmap." + ext), dpi=300, facecolor="white")
print("wrote %s/fig_novinvenio_heatmap.pdf and .png" % OUT)
