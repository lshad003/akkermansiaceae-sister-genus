#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Figure 4, two panels: A oxidative pentose phosphate pathway (as repo 139), B PII, GlnD, glutamine synthetase type II and type III, same genome columns
# Source: scripts/fig4_ppp_nitrogen.py
# Output: results/figures/Figure4_ppp_nitrogen.pdf
# Figure 4, two panels on the same genome columns (Amphibiicola, Akkermansia, six largest
# free-living genera). A: oxidative pentose phosphate pathway, same computation and layout as
# repo 139 (scripts/139_fig_ppp_loss_v3.py). B: PII and GlnD from the nitrogen protein search at
# >=30% identity (results/nitrogen_unified/nitrogen_hits.tsv, Amphibiicola queries pooled per
# gene); glutamine synthetase type II and type III from domain architecture
# (results/gs_domains/gs_domain_proteins.tsv; catalytic-domain-only proteins not counted).
# Guarded: refuses if the Amphibiicola set differs from the domain-search set, if a plotted genome
# was not in the domain search, or if the Amphibiicola and Akkermansia totals differ from the
# verified counts. Writes results/figures/Figure4_ppp_nitrogen.pdf and .png, author metadata set.
import os, sys, csv
import re as _re
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

R = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
W = R + "/results/ppp_unified_d3"
CEN = R + "/results/gh75_census_v3/gh75_verru_census_per_genome_familyfilled_v3.tsv"
NOV = R + "/results/novel_akk_tree/novel_size_gc.tsv"
OUT = R + "/results/figures/Figure4_ppp_nitrogen"
AUTHOR = "Leila Shadmani Asdel"
EXPECT = {("Amphibiicola", "PII"): (95, 105), ("Akkermansia", "PII"): (1, 346),
          ("Amphibiicola", "GlnD"): (98, 105), ("Akkermansia", "GlnD"): (0, 346),
          ("Amphibiicola", "GS type II"): (82, 105), ("Akkermansia", "GS type II"): (0, 346),
          ("Amphibiicola", "GS type III"): (55, 105), ("Akkermansia", "GS type III"): (332, 346)}


def die(msg):
    print("REFUSED: " + msg)
    print("Nothing was written.")
    sys.exit(1)


def _it(name):
    if _re.fullmatch(r"[A-Z][a-z]+(_[A-Z])?", name):
        return "$\\it{%s}$" % name.replace("_", "\\_")
    return name


# ---- panel A data, as in repo 139 ----
QN = {"UHM979.41089_R.bin.103_CDS_0654": "zwf",
      "UHM1210.23070_R.bin.101_CDS_0293": "gnd",
      "EHM058980_CDS_1432": "opcA"}


def load(p):
    d = defaultdict(set)
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 5:
            try:
                if float(f[2]) < 30.0:
                    continue
            except ValueError:
                continue
            d[f[1].split("|")[0]].add(QN.get(f[0], f[0]))
    return d


ppp, ctl = load(W + "/ppp_trio.tsv"), load(W + "/control_gh20.tsv")
pgl, sgl = load(W + "/pgl.tsv"), load(W + "/sgl.tsv")
indb = set()
for line in open(R + "/results/ppp_unified/manifest_v2.tsv"):
    indb.add(line.split("\t")[0].strip())
with open(NOV) as f:
    f.readline()
    cand = set(l.split("\t")[0].strip() for l in f if l.strip())
fam, gen = {}, {}
with open(CEN) as f:
    h = f.readline().rstrip("\n").split("\t")
    ifm, ign = h.index("family"), h.index("genus")
    s = lambda v: v[3:] if v[:3] in ("f__", "g__") else v
    for line in f:
        p = line.rstrip("\n").split("\t")
        if ifm < len(p):
            fam[p[0].strip()] = s(p[ifm].strip())
        if ign < len(p):
            gen[p[0].strip()] = s(p[ign].strip())
op = {}
with open(R + "/results/ppp_unified/operon_allgenera.tsv") as f:
    oh = f.readline().rstrip("\n").split("\t")
    for line in f:
        d = dict(zip(oh, line.rstrip("\n").split("\t")))
        if d["same_contig"] == "True" and d["order"] == "zwf-sub":
            op[d["genome"]] = True
cols = defaultdict(list)
for g in indb:
    if g in cand:
        cols["Amphibiicola"].append(g)
    elif gen.get(g) == "Akkermansia":
        cols["Akkermansia"].append(g)
    elif fam.get(g) == "Akkermansiaceae":
        gg = gen.get(g) or "unassigned"
        if gg:
            cols[gg].append(g)
keep = ["Amphibiicola", "Akkermansia"] + \
       sorted([k for k in cols if k not in ("Amphibiicola", "Akkermansia")],
              key=lambda k: -len(cols[k]))[:6]
rowsA = ["zwf", "gnd", "opcA", "SGL-family", "pgl", "zwf-opcA adjacent", "GH20 control"]


def countA(r, g):
    if r == "GH20 control":
        return bool(ctl.get(g))
    if r == "zwf-opcA adjacent":
        return bool(op.get(g))
    if r == "pgl":
        return bool(pgl.get(g))
    if r == "SGL-family":
        return bool(sgl.get(g))
    return r in ppp.get(g, set())


# ---- panel B data ----
qm = {r["query"]: r["gene"] for r in csv.DictReader(open(R + "/results/nitrogen_unified/query_map.tsv"), delimiter="\t")}
nit = defaultdict(set)
for line in open(R + "/results/nitrogen_unified/nitrogen_hits.tsv"):
    f = line.rstrip("\n").split("\t")
    if len(f) < 5:
        continue
    try:
        if float(f[2]) < 30.0:
            continue
    except ValueError:
        continue
    name = {"glnB": "PII", "glnD": "GlnD"}.get(qm.get(f[0], ""))
    if name:
        nit[f[1].split("|")[0]].add(name)
gsg = defaultdict(set)
for r in csv.DictReader(open(R + "/results/gs_domains/gs_domain_proteins.tsv"), delimiter="\t"):
    cl = r["classes"].split("; ")
    if "GS: Gln-synt_N + C (type I or II)" in cl:
        gsg[r["genome"]].add("GS type II")
    if any(c.startswith("GS: GSIII_N") for c in cl):
        gsg[r["genome"]].add("GS type III")
dg = {r["genome"]: r["group"] for r in csv.DictReader(open(R + "/results/gs_domains/genome_groups.tsv"), delimiter="\t")}
rowsB = ["PII", "GlnD", "GS type II", "GS type III"]


def countB(r, g):
    return r in nit.get(g, set()) or r in gsg.get(g, set())


# ---- guards ----
if set(cols["Amphibiicola"]) != set(g for g, x in dg.items() if x == "candidate"):
    die("Amphibiicola genomes in the figure differ from the domain-search candidate set")
for c in keep:
    miss = [g for g in cols[c] if g not in dg]
    if miss:
        die("%d genomes of column %s were not in the domain search, e.g. %s" % (len(miss), c, miss[:3]))
for (c, r), (k, n) in EXPECT.items():
    got = sum(1 for g in cols[c] if countB(r, g))
    if (got, len(cols[c])) != (k, n):
        die("%s %s is %d/%d, expected %d/%d" % (c, r, got, len(cols[c]), k, n))


def matrix(rows, fn):
    M = np.zeros((len(rows), len(keep)))
    lab = []
    for j, c in enumerate(keep):
        gl = cols[c]
        n = len(gl)
        col = []
        for i, r in enumerate(rows):
            k = sum(1 for g in gl if fn(r, g))
            M[i, j] = 100.0 * k / n if n else 0
            col.append("%d/%d" % (k, n))
        lab.append(col)
    return M, lab


MA, labA = matrix(rowsA, countA)
MB, labB = matrix(rowsB, countB)


def draw(ax, rows, M, lab, title, seps, ylab, letter):
    im = ax.imshow(M, cmap="Reds", vmin=0, vmax=100, aspect="auto")
    ax.set_xticks(range(len(keep)))
    ax.set_xticklabels(["%s\n(%d)" % (_it(c.replace("\n", " ")), len(cols[c])) for c in keep], fontsize=9)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([ylab(r) for r in rows], fontsize=10)
    for i in range(len(rows)):
        for j in range(len(keep)):
            ax.text(j, i, lab[j][i], ha="center", va="center", fontsize=8.5,
                    color="white" if M[i, j] > 55 else "black",
                    fontweight="bold" if keep[j] == "Akkermansia" else "normal")
    ja = keep.index("Akkermansia")
    ax.add_patch(plt.Rectangle((ja - 0.5, -0.5), 1, len(rows), fill=False, ec="#1f4e79", lw=2.2))
    for y in seps:
        ax.axhline(y, color="white", lw=3)
    ax.set_title(title, fontsize=11)
    ax.text(-0.09, 1.02, letter, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="right")
    return im


fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 8.4), gridspec_kw={"height_ratios": [7, 4]},
                               constrained_layout=True)
draw(ax1, rowsA, MA, labA, r"Oxidative pentose phosphate pathway across $\it{Akkermansiaceae}$",
     [4.5, 5.5], lambda r: _re.sub(r"\b(zwf|gnd|opcA|pgl)\b", lambda m: "$\\it{%s}$" % m.group(1), r), "A")
im = draw(ax2, rowsB, MB, labB, r"Nitrogen regulation and glutamine synthetase across $\it{Akkermansiaceae}$",
          [1.5], lambda r: r, "B")
fig.colorbar(im, ax=[ax1, ax2], label="% genomes", fraction=0.025, pad=0.015)
print("panel B, genomes with the gene / genomes in column:")
for i, r in enumerate(rowsB):
    print("   %-12s %s" % (r, "  ".join("%s %s" % (keep[j], labB[j][i]) for j in range(len(keep)))))
for ext, md in (("pdf", {"Author": AUTHOR, "Creator": None, "Producer": None}),
                ("png", {"Author": AUTHOR, "Software": None})):
    f = OUT + "." + ext
    fig.savefig(f, bbox_inches="tight", dpi=300, metadata=md)
    print("wrote " + f)
