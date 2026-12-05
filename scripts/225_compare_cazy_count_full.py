#!/usr/bin/env python3
# Full comparison of original and filtered CAZy-family Count runs, gains and losses untruncated, no root shortcut; stem and shared-ancestor states with parents
# Source: scripts/compare_cazy_count_full.py
# Output: results/ms_checks/count_cazy_full_comparison.txt
# Read-only full comparison of the original (unfiltered) and filtered CAZy-family Count runs,
# four runs x six families, untruncated. Gains = nodes present whose parent is absent, plus the
# root when present (no root shortcut, so a regain after a loss is still listed). Losses = nodes
# absent whose parent is present. Also SharedGutAncestor and AkkermansiaStem with their parents.
# Writes results/ms_checks/count_cazy_full_comparison.txt
import os, sys
from ete3 import Tree
B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
P = B + "/results/count_paired"
O = B + "/results/count_outgroup_breadth"
W = B + "/results/count_cazy_filtered"
OUT = B + "/results/ms_checks/count_cazy_full_comparison.txt"
FAMS = ["GH16_3", "GH20", "GH29", "GH33", "GH35", "GH95"]
RUNS = [("runA", P + "/runA.tre", P + "/runA.cazy.wagner.txt", W + "/runA.wagner.txt"),
        ("runB", P + "/runB.tre", P + "/runB.cazy.wagner.txt", W + "/runB.wagner.txt"),
        ("narrow", O + "/narrow.tre", O + "/narrow.wagner.txt", W + "/narrow.wagner.txt"),
        ("broad", O + "/broad.tre", O + "/broad.wagner.txt", W + "/broad.wagner.txt")]
SUMMARY = {"Gains", "Losses", "Expansions", "Contractions", "Family", "FAMILY"}
lines = []


def say(s=""):
    print(s)
    lines.append(s)


def read_w(path):
    h, d = None, {}
    for line in open(path):
        if not line.startswith("# FAMILY"):
            continue
        f = line.rstrip("\n").split("\t")
        if h is None:
            h = [x.replace(" ", "") for x in f]
            continue
        d[f[1]] = dict(zip(h[2:], (int(float(v)) if v.strip() else 0 for v in f[2:])))
    return (h[2:] if h else []), d


for tag, tre, op, np_ in RUNS:
    for p in (tre, op, np_):
        if not os.path.exists(p):
            print("REFUSED: missing " + p)
            sys.exit(1)

for tag, tre, op, np_ in RUNS:
    t = Tree(tre, format=1)
    hdr, old = read_w(op)
    _, new = read_w(np_)
    names = set(n.name for n in t.traverse() if n.name)
    rt = t.get_tree_root()
    extra = [h for h in hdr if h not in names and h not in SUMMARY]
    if rt.name and rt.name in hdr:
        rootname = rt.name
    elif len(extra) == 1:
        rootname = extra[0]
    else:
        rootname = None
    say("")
    say("%s: %d tips; root column in the Count output: %s; other unmatched columns: %s"
        % (tag, len(t), rootname, [h for h in extra if h != rootname] or "none"))

    def ev(v, t=t, rootname=rootname):
        g = ["ROOT"] if rootname and v.get(rootname, 0) > 0 else []
        l = []
        for n in t.traverse("preorder"):
            if n.is_root():
                continue
            pn = rootname if n.up.is_root() else n.up.name
            a, b = (v.get(pn, 0) if pn else 0), v.get(n.name, 0)
            if b > 0 and a == 0:
                g.append(n.name)
            if b == 0 and a > 0:
                l.append(n.name)
        return g, l

    for f in FAMS:
        if f not in old or f not in new:
            say("  %s missing from a Wagner output" % f)
            continue
        go, lo = ev(old[f])
        gn, ln = ev(new[f])
        same = (go, lo) == (gn, ln)
        say("  %-7s %s" % (f, "same" if same else "CHANGED"))
        say("      gains  %s: %s" % ("both" if same else "old ", ", ".join(go) or "none"))
        if not same:
            say("      gains  new : %s" % (", ".join(gn) or "none"))
        say("      losses %s: %s" % ("both" if same else "old ", ", ".join(lo) or "none"))
        if not same:
            say("      losses new : %s" % (", ".join(ln) or "none"))
        foc = []
        for name in ("SharedGutAncestor", "AkkermansiaStem"):
            hits = t.search_nodes(name=name)
            if not hits:
                continue
            nd = hits[0]
            pn = rootname if nd.up.is_root() else nd.up.name
            po, pnw = (old[f].get(pn, 0), new[f].get(pn, 0)) if pn else (0, 0)
            gain = " GAIN" if new[f].get(name, 0) > 0 and pnw == 0 else ""
            foc.append("%s %d->%d (parent %s %d->%d)%s" % (name, old[f].get(name, 0), new[f].get(name, 0), pn, po, pnw, gain))
        say("      " + "; ".join(foc))
os.makedirs(os.path.dirname(OUT), exist_ok=True)
open(OUT, "w").write("\n".join(lines) + "\n")
print("")
print("written " + OUT)
