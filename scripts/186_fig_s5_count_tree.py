#!/usr/bin/env python3
# Fig S5: Wagner parsimony orthogroup gains and losses with and without Amphibiicola on the pruned species trees, gut genera collapsed, counts computed from the wagner files
# Source: scripts/fig_s5_count_tree.py
# Output: results/count_paired/FigureS5_count_tree.pdf
"""Fig S5: Wagner parsimony orthogroup gains and losses with and without Amphibiicola, drawn on
the pruned species trees used for the Count runs. Free-living representatives are tips;
Akkermansia and Amphibiicola are collapsed. Every number is computed from the wagner files.
Source: results/count_paired/runA.tre, runB.tre, runA.wagner.txt, runB.wagner.txt
Output: results/count_paired/FigureS5_count_tree.pdf and .png"""
import os, re, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["font.family"] = "DejaVu Sans"

W = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
P = W + "/results/count_paired"
OUT = P + "/FigureS5_count_tree"
INK, MUTED, GAIN, LOSS, DOT = "#0b0b0b", "#52514e", "#1a7f37", "#c0262d", "#b0172a"
EXPECT = {"A": {"Akkermansia": 24, "free-living": 19},
          "B": {"Akkermansia": 24, "free-living": 19, "Amphibiicola": 17}}

def die(msg):
    print("REFUSED: " + msg)
    sys.exit(1)

def parse_newick(text):
    s = "".join(text.split()).rstrip(";")
    parent, children = {}, {}
    anon = [0]
    def read_label(i):
        j = i
        while j < len(s) and s[j] not in ",()":
            j += 1
        return s[i:j].split(":")[0].strip("'"), j
    def node(i):
        kids = []
        if s[i] == "(":
            i += 1
            while True:
                k, i = node(i)
                kids.append(k)
                if s[i] == ",":
                    i += 1
                elif s[i] == ")":
                    i += 1
                    break
                else:
                    raise ValueError("bad newick at %d" % i)
        name, i = read_label(i)
        if not name:
            anon[0] += 1
            name = "_anon%d" % anon[0]
        if kids:
            if name in children:
                raise ValueError("duplicate internal node label %s" % name)
            children[name] = kids
        for k in kids:
            parent[k] = name
        return name, i
    root, _ = node(0)
    return parent, children, root

def read_wagner(path):
    header, rows = None, []
    with open(path) as fh:
        for raw in fh:
            if not raw.startswith("# FAMILY"):
                continue
            f = raw.rstrip("\n").split("\t")
            if header is None:
                header = f[2:]
                continue
            rows.append([float(x) > 0 for x in f[2:]])
    if header is None:
        die("no FAMILY header in " + path)
    idx = {h: i for i, h in enumerate(header)}
    return idx, rows

def group(t):
    if t.startswith("AKK"):
        return "Akkermansia"
    if t.startswith("NOVEL") or t.startswith("CAND"):
        return "Amphibiicola"
    return "free-living"

def tip_label(t, seen):
    g = re.sub(r"rep\d+of\d+$", "", t)
    g = re.sub(r"^([A-Z][a-z]+)([A-Z])$", r"\1_\2", g)   # RoseibacillusB -> Roseibacillus_B
    seen[g] = seen.get(g, 0) + 1
    return g

def draw(ax, letter, run):
    tre, wag = "%s/%s.tre" % (P, run), "%s/%s.wagner.txt" % (P, run)
    for f in (tre, wag):
        if not os.path.isfile(f):
            die("missing " + f)
    parent, children, root = parse_newick(open(tre).read())
    idx, rows = read_wagner(wag)
    def tips(n):
        return [n] if n not in children else [x for c in children[n] for x in tips(c)]
    allt = tips(root)
    gc = {}
    for t in allt:
        gc[group(t)] = gc.get(group(t), 0) + 1
    if gc != EXPECT[letter]:
        die("%s tip groups %s, expected %s" % (run, gc, EXPECT[letter]))
    stem = "AkkermansiaStem"
    if stem not in parent:
        die("AkkermansiaStem not in " + tre)
    collapsed = {stem: ("Akkermansia", 24)}
    if set(group(t) for t in tips(stem)) != {"Akkermansia"} or len(tips(stem)) != 24:
        die("AkkermansiaStem does not hold exactly the 24 Akkermansia tips")
    focal = {stem: "LAkkCA"}
    if letter == "B":
        sga = "SharedGutAncestor"
        if sga not in parent:
            die("SharedGutAncestor not in " + tre)
        amph = [c for c in children[sga] if c != stem]
        if len(amph) != 1 or set(group(t) for t in tips(amph[0])) != {"Amphibiicola"} or len(tips(amph[0])) != 17:
            die("the other child of SharedGutAncestor is not the 17 Amphibiicola tips")
        collapsed[amph[0]] = ("Amphibiicola", 17)
        focal[sga] = "shared LCA"
        focal[amph[0]] = ""
        gut = sga
    else:
        gut = stem
    ref = parent[gut]
    focal[ref] = "reference node"

    # layout: cladogram, x = depth, rows top to bottom
    X, Y = {}, {}
    row = [0]
    STRETCH = 1.4   # extra length on the focal gut branches so their labels have room
    def lay(n, d):
        X[n] = d
        if n in collapsed:
            Y[n] = row[0] + 1.0
            row[0] += 3.0
        elif n not in children:
            Y[n] = row[0]
            row[0] += 1
        else:
            for c in children[n]:
                lay(c, d + 1 + (STRETCH if (c in focal and c != ref) else 0))
            Y[n] = (Y[children[n][0]] + Y[children[n][-1]]) / 2.0
    lay(root, 0)
    nrows = row[0]
    xmax = max(X.values())
    tw = 0.9
    def visible(n):
        p = parent.get(n)
        while p is not None:
            if p in collapsed:
                return False
            p = parent.get(p)
        return True
    for n in X:
        if not visible(n):
            continue
        if n in children and n not in collapsed:
            ys = [Y[c] for c in children[n]]
            ax.plot([X[n], X[n]], [min(ys), max(ys)], color=INK, lw=1.0, solid_capstyle="butt")
        if n in parent:
            ax.plot([X[parent[n]], X[n]], [Y[n], Y[n]], color=INK, lw=1.0, solid_capstyle="butt")
    seen = {}
    for n in X:
        if not visible(n):
            continue
        if n in collapsed:
            name, k = collapsed[n]
            ax.add_patch(Polygon([(X[n], Y[n]), (X[n] + tw, Y[n] - 0.85), (X[n] + tw, Y[n] + 0.85)],
                                 closed=True, fc="#e9e8e4", ec=INK, lw=1.0))
            ax.text(X[n] + tw + 0.15, Y[n], r"$\it{%s}$ (%d)" % (name, k), va="center", fontsize=7.5, color=INK)
        elif n not in children:
            g = tip_label(n, seen)
            txt = g.replace("_", r"\_")
            lab = r"$\it{%s}$" % txt if not re.search(r"\d", g) else g
            ax.text(X[n] + 0.12, Y[n], lab, va="center", fontsize=6.8, color=INK)
    # focal nodes: count at node, gains and losses on the branch into it
    def present(n):
        i = idx[n]
        return sum(1 for r in rows if r[i])
    def events(n):
        i, j = idx[n], idx[parent[n]]
        g = sum(1 for r in rows if r[i] and not r[j])
        l = sum(1 for r in rows if (not r[i]) and r[j])
        return g, l
    for n, name in focal.items():
        if n not in idx or (n != ref and parent.get(n) not in idx):
            die("node %s missing from %s" % (n, wag))
        ax.plot([X[n]], [Y[n]], "o", ms=4.2, color=DOT, zorder=5)
        below = ("%s\n" % name if name else "") + "{:,}".format(present(n))
        ax.text(X[n] - 0.08, Y[n] + 0.35, below, ha="right", va="top", fontsize=6.6, color=INK, linespacing=1.15)
        if n != ref:
            g, l = events(n)
            xm = (X[parent[n]] + X[n]) / 2.0
            ax.text(xm, Y[n] - 0.95, "+{:,}".format(g), ha="center", va="bottom", fontsize=6.6, color=GAIN)
            ax.text(xm, Y[n] - 0.22, "\u2212{:,}".format(l), ha="center", va="bottom", fontsize=6.6, color=LOSS)
            print("  %s %-18s present %5d  gains %4d  losses %4d" % (run, n, present(n), g, l))
        else:
            print("  %s %-18s present %5d  (reference node)" % (run, n, present(n)))
    ax.set_xlim(-0.6, xmax + 3.6)
    ax.set_ylim(nrows + 0.3, -1.6)
    ax.axis("off")
    n_rep = sum(EXPECT[letter].values())
    title = (r"$\bf{A}$   without $\it{Amphibiicola}$ (%d representatives)" % n_rep if letter == "A"
             else r"$\bf{B}$   with $\it{Amphibiicola}$ (%d representatives)" % n_rep)
    ax.set_title(title, loc="left", fontsize=8.5, color=INK, pad=4)

fig, axes = plt.subplots(1, 2, figsize=(8.4, 5.6))
for ax, (letter, run) in zip(axes, [("A", "runA"), ("B", "runB")]):
    draw(ax, letter, run)
fig.text(0.5, 0.015, "black: orthogroups reconstructed at the node     green: gained on the branch     red: lost on the branch",
         ha="center", fontsize=7, color=MUTED)
fig.subplots_adjust(left=0.01, right=0.99, top=0.95, bottom=0.05, wspace=0.05)
for e in ("pdf", "png"):
    md = ({"Author": "Leila Shadmani Asdel", "Creator": None, "Producer": None} if e == "pdf"
          else {"Author": "Leila Shadmani Asdel", "Software": None})
    fig.savefig("%s.%s" % (OUT, e), dpi=300, metadata=md)
    print("wrote %s.%s" % (OUT, e))
