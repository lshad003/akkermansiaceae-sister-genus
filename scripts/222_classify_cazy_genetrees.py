#!/usr/bin/env python3
# Gene-tree test step 3: closest supported relatives (SH-aLRT >= 80, UFBoot >= 95) of each Akkermansia and Amphibiicola copy under two rootings; tree figures
# Source: scripts/classify_cazy_genetrees.py
# Output: results/cazy_genetrees/genetree_classification.tsv
# Gene-tree test, step 3: classify the six CAZy-family gene trees against the rule fixed before
# the trees were read, and draw each tree colored by group.
# Support = SH-aLRT >= 80 and UFBoot >= 95.
# For each Akkermansia copy, the closest supported relatives are the non-Akkermansia tips in the
# first supported ancestor that contains any. Categories:
#   sister_Amphibiicola        only Amphibiicola copies (expected under inheritance from the
#                              shared gut ancestor)
#   nested_in_Amphibiicola     as above, and the next supported ancestor adds only Amphibiicola
#                              copies (Akkermansia inside Amphibiicola: transfer signal, or
#                              Amphibiicola paralogs; the representative overlap between the
#                              two Amphibiicola sets is printed to tell these apart)
#   sister_one_free_genus      copies of one free-living genus only
#   nested_in_free_genus       as above, and the next supported ancestor adds only that genus
#                              (Akkermansia inside a free-living genus: transfer signal)
#   free_several               copies of two or more free-living genera only
#   mixed                      Amphibiicola and free-living copies
#   unresolved                 no supported ancestor contains a non-Akkermansia tip
# Amphibiicola copies are classified the same way with the two gut genera swapped.
# Supports are read per bipartition before rerooting, so rerooting cannot move them.
# Rooting: on a copy from the free-living genus closest to the root of the OrthoFinder species
# tree (the tree used for Count); repeated with midpoint rooting as a sensitivity check.
# Inputs: results/cazy_genetrees/<F>.treefile and <F>.tips.tsv;
#   results/pangenome/orthofinder_out/run1/Results_novelakk/Species_Tree/SpeciesTree_rooted.txt
# Writes results/cazy_genetrees/genetree_classification.tsv, genetree_summary.txt,
#   figs/<F>_genetree.pdf and .png
import csv, os, sys, collections
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from ete3 import Tree

B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
D = B + "/results/cazy_genetrees"
SP = B + "/results/pangenome/orthofinder_out/run1/Results_novelakk/Species_Tree/SpeciesTree_rooted.txt"
FIG = D + "/figs"
FAMS = ["GH16_3", "GH20", "GH29", "GH33", "GH35", "GH95"]
SH, UFB = 80.0, 95.0
COL = {"Amphibiicola": "#1b9e77", "Akkermansia": "#a6611a", "free-living": "#7570b3"}
INK = "#222222"
META_PDF = {"Author": "Leila Shadmani Asdel", "Creator": "Leila Shadmani Asdel",
            "Producer": "Leila Shadmani Asdel"}
META_PNG = {"Author": "Leila Shadmani Asdel", "Software": "Leila Shadmani Asdel"}
lines = []


def say(s=""):
    print(s)
    lines.append(s)


def die(m):
    print("REFUSED: " + m)
    print("Nothing was written.")
    sys.exit(1)


def fgenus(r):
    return r.split("_rep")[0]


def short(r):
    return "_".join(r.split("_")[:2])


def classify(leaf, focal, other, ok, lset, grp, gen, rep):
    n, first = leaf, None
    while n.up is not None:
        n = n.up
        if ok(n) and any(grp[x] != focal for x in lset[n]):
            first = n
            break
    if first is None:
        return "unresolved", "", ""
    non = [x for x in lset[first] if grp[x] != focal]
    gs = set(grp[x] for x in non)
    gens = sorted(set(gen[x] for x in non if grp[x] == "free-living"))
    m, nxt = first, None
    while m.up is not None:
        m = m.up
        if ok(m):
            nxt = m
            break
    added = sorted(lset[nxt] - lset[first]) if nxt is not None else []
    if gs == {other}:
        if added and all(grp[x] == other for x in added):
            a, b = set(rep[x] for x in non), set(rep[x] for x in added)
            return "nested_in_" + other, other, "%d of %d" % (len(a & b), len(b))
        return "sister_" + other, other, ""
    if gs == {"free-living"}:
        if len(gens) == 1:
            if added and all(gen[x] == gens[0] for x in added):
                return "nested_in_free_genus", gens[0], ""
            return "sister_one_free_genus", gens[0], ""
        return "free_several", ",".join(gens), ""
    return "mixed", ",".join(sorted(gens)), ""


def draw(t, title, grp, gen, rep, ok, flagged, out):
    lv = t.get_leaves()
    X, Y = {}, {}
    for n in t.traverse("preorder"):
        X[n] = 0.0 if n.is_root() else X[n.up] + n.dist
    for i, lf in enumerate(lv):
        Y[lf] = len(lv) - i
    for n in t.traverse("postorder"):
        if not n.is_leaf():
            Y[n] = (Y[n.children[0]] + Y[n.children[-1]]) / 2.0
    xmax = max(X.values()) or 1.0
    fig, ax = plt.subplots(figsize=(8.5, max(4.0, 0.11 * len(lv) + 1.5)))
    for n in t.traverse():
        if not n.is_root():
            ax.plot([X[n.up], X[n]], [Y[n], Y[n]], color="#888888", lw=0.6)
        if not n.is_leaf():
            ax.plot([X[n], X[n]], [Y[n.children[0]], Y[n.children[-1]]], color="#888888", lw=0.6)
            if ok(n):
                ax.plot(X[n], Y[n], "o", ms=2.2, color=INK, zorder=3)
    for lf in lv:
        g = grp[lf.name]
        ax.plot(X[lf], Y[lf], "s", ms=3.2, color=COL[g], zorder=4)
        lab = gen[lf.name] if g == "free-living" else short(rep[lf.name])
        if lf.name in flagged:
            lab += "  [" + flagged[lf.name] + "]"
        ax.text(X[lf] + xmax * 0.012, Y[lf], lab, fontsize=4.2, va="center", color=INK,
                fontstyle="italic" if g == "free-living" else "normal")
    ax.set_xlim(0, xmax * 1.4)
    ax.set_ylim(0, len(lv) + 1)
    ax.set_yticks([])
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("substitutions per site", fontsize=7, color=INK)
    ax.tick_params(axis="x", labelsize=6, colors=INK)
    ax.set_title(title, fontsize=8, color=INK, loc="left", pad=16)
    hd = [Line2D([], [], marker="s", ls="", color=COL[k], label=k)
          for k in ("Amphibiicola", "Akkermansia", "free-living")]
    hd.append(Line2D([], [], marker="o", ls="", color=INK, ms=3, label="SH-aLRT >= 80 and UFBoot >= 95"))
    leg = ax.legend(handles=hd, fontsize=6, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=4, frameon=False)
    for txt in leg.get_texts()[:2]:
        txt.set_style("italic")
    fig.savefig(out + ".pdf", metadata=META_PDF, bbox_inches="tight")
    fig.savefig(out + ".png", dpi=200, metadata=META_PNG, bbox_inches="tight")
    plt.close(fig)


# species tree: free-living genus closest to the root
if not os.path.exists(SP):
    die("missing " + SP)
st = Tree(SP, format=1)
depth = {}
for lf in st.get_leaves():
    if lf.name.startswith("NOVEL") or lf.name.startswith("AKK"):
        continue
    g = fgenus(lf.name)
    depth[g] = min(depth.get(g, 10 ** 6), len(lf.get_ancestors()))
say("species tree: %d leaves, %d free-living genera; closest to the root: %s"
    % (len(st.get_leaves()), len(depth),
       ", ".join("%s %d" % (g, d) for g, d in sorted(depth.items(), key=lambda x: (x[1], x[0]))[:4])))

ORDER = ["sister_{o}", "nested_in_{o}", "sister_one_free_genus", "nested_in_free_genus",
         "free_several", "mixed", "unresolved"]
out_rows = []
figs = {}
for fam in FAMS:
    tf, tp = "%s/%s.treefile" % (D, fam), "%s/%s.tips.tsv" % (D, fam)
    for p in (tf, tp):
        if not os.path.exists(p):
            die("missing " + p)
    info = {r["tip"]: r for r in csv.DictReader(open(tp), delimiter="\t")}
    grp = {k: v["group"] for k, v in info.items()}
    gen = {k: v["genus"] for k, v in info.items()}
    rep = {k: v["representative"] for k, v in info.items()}
    t0 = Tree(tf, format=1)
    leaves = set(t0.get_leaf_names())
    if leaves != set(info):
        die("%s: tree tips differ from %s" % (fam, tp))
    ref = min(leaves)
    allL = frozenset(leaves)
    sup, unl = {}, 0
    for n in t0.traverse():
        if n.is_root() or n.is_leaf():
            continue
        s = frozenset(n.get_leaf_names())
        k = s if ref not in s else allL - s
        try:
            a, b = n.name.split("/")[:2]
            sup[k] = (float(a), float(b))
        except ValueError:
            unl += 1
    if unl:
        die("%s: %d internal nodes without SH-aLRT/UFBoot labels" % (fam, unl))
    fl = [x for x in leaves if grp[x] == "free-living"]
    miss = set(gen[x] for x in fl) - set(depth)
    if not fl or miss:
        die("%s: no free-living tips, or genera missing from the species tree: %s" % (fam, miss))
    rg = min(set(gen[x] for x in fl), key=lambda g: (depth[g], g))
    rtip = sorted(x for x in fl if gen[x] == rg)[0]
    nsup = sum(1 for v in sup.values() if v[0] >= SH and v[1] >= UFB)
    say("")
    say("%s: %d copies (Amphibiicola %d, Akkermansia %d, free-living %d); supported splits %d of %d"
        % (fam, len(leaves), sum(1 for x in leaves if grp[x] == "Amphibiicola"),
           sum(1 for x in leaves if grp[x] == "Akkermansia"), len(fl), nsup, len(sup)))
    for rooting in ("root genus " + rg, "midpoint"):
        t = Tree(tf, format=1)
        if rooting == "midpoint":
            t.set_outgroup(t.get_midpoint_outgroup())
        else:
            t.set_outgroup(t & rtip)
        lset = {n: frozenset(n.get_leaf_names()) for n in t.traverse()}
        missing = 0
        for n in t.traverse():
            if n.is_root() or n.is_leaf():
                continue
            s = lset[n]
            if (s if ref not in s else allL - s) not in sup:
                missing += 1
        if missing > 1:
            die("%s %s: %d nodes without a support after rerooting" % (fam, rooting, missing))

        def ok(n, lset=lset, sup=sup, ref=ref, allL=allL):
            if n.is_root() or n.is_leaf():
                return False
            s = lset[n]
            v = sup.get(s if ref not in s else allL - s)
            return v is not None and v[0] >= SH and v[1] >= UFB

        flagged = {}
        say("  rooting: %s" % rooting)
        for focal, other in (("Akkermansia", "Amphibiicola"), ("Amphibiicola", "Akkermansia")):
            cc, cr, det = collections.Counter(), collections.defaultdict(set), []
            for lf in t.get_leaves():
                if grp[lf.name] != focal:
                    continue
                cat, part, ov = classify(lf, focal, other, ok, lset, grp, gen, rep)
                cc[cat] += 1
                cr[cat].add(rep[lf.name])
                out_rows.append([fam, rooting, lf.name, rep[lf.name], focal, cat, part, ov])
                if cat.startswith("nested") or cat == "sister_one_free_genus":
                    det.append("      %s %s: %s %s%s" % (cat, lf.name, part, "overlap " if ov else "", ov))
                    if not rooting.startswith("midpoint"):
                        flagged[lf.name] = cat.replace("_", " ") + (" " + part if part else "")
            cats = [c.format(o=other) for c in ORDER]
            say("    %s copies %d: %s" % (focal, sum(cc.values()),
                ", ".join("%s %d (%d reps)" % (c, cc[c], len(cr[c])) for c in cats if cc[c])))
            for x in det[:25]:
                say(x)
            if len(det) > 25:
                say("      ... %d more in the TSV" % (len(det) - 25))
        if not rooting.startswith("midpoint"):
            figs[fam] = (t, "%s gene tree, rooted on a %s copy" % (fam, rg), grp, gen, rep, ok, flagged)

os.makedirs(FIG, exist_ok=True)
with open(D + "/genetree_classification.tsv.tmp", "w") as fh:
    fh.write("family\trooting\ttip\trepresentative\tgroup\tcategory\tclosest_supported_relatives\trepresentative_overlap\n")
    for r in out_rows:
        fh.write("\t".join(r) + "\n")
os.replace(D + "/genetree_classification.tsv.tmp", D + "/genetree_classification.tsv")
for fam, (t, title, grp, gen, rep, ok, flagged) in figs.items():
    draw(t, title, grp, gen, rep, ok, flagged, "%s/%s_genetree" % (FIG, fam))
open(D + "/genetree_summary.txt", "w").write("\n".join(lines) + "\n")
print("")
print("written %s/genetree_classification.tsv, genetree_summary.txt, figs/ (6 PDF + 6 PNG)" % D)
