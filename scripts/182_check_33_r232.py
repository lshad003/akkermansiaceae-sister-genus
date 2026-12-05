#!/usr/bin/env python3
# Section 3.3 check: GTDB-Tk r232 genus assignment and RED for the 105 genomes, and the smallest 785-tree clade holding the five low-AAI species clusters
# Source: scripts/check_33_r232.py
# Output: results/ms_checks/section33_checks.txt
import os, re, sys, csv, statistics
from ete3 import Tree

CH3 = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
REPO = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
SUM = CH3 + "/results/gtdbtk_r232_105/classify/gtdbtk.bac120.summary.tsv"
TREE = CH3 + "/results/caznvw_tree/iqtree785/tree785.treefile"
TS1 = REPO + "/tables/TableS1_genome_quality.tsv"
LOW = ["C286", "C294", "C296", "C298", "C300"]
OUT = CH3 + "/results/ms_checks/section33_checks.txt"

lines = []
def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    lines.append(s)

for p in (SUM, TREE, TS1):
    if not os.path.exists(p):
        print("REFUSED: missing " + p)
        sys.exit(1)

s1 = {r["genome"].strip(): r for r in csv.DictReader(open(TS1), delimiter="\t")}
rows = [r for r in csv.DictReader(open(SUM), delimiter="\t") if "CAZNVW01" not in r["user_genome"]]
say("GTDB-Tk r232 summary:", SUM)
say("  columns:", ", ".join(rows[0].keys()))
def base(g):
    for e in (".fa", ".fna", ".fasta"):
        if g.endswith(e):
            g = g[:-len(e)]
    return g
inS1 = [r for r in rows if base(r["user_genome"]) in s1]
say("  genomes (control excluded):", len(rows), "| in Table S1:", len(inS1))
cls = {}
for r in rows:
    g = r["classification"].split(";g__")[-1].split(";")[0] if ";g__" in r["classification"] else "?"
    cls[g] = cls.get(g, 0) + 1
say("  genus assignments:", cls)
for k in ("classification_method", "closest_genome_reference", "closest_placement_reference", "note"):
    if k in rows[0]:
        vals = {}
        for r in rows:
            vals[r[k] or "(empty)"] = vals.get(r[k] or "(empty)", 0) + 1
        say("  %s: %s" % (k, vals))
def redstats(sub, lab):
    v = []
    for r in sub:
        try:
            v.append(float(r["red_value"]))
        except (KeyError, ValueError):
            pass
    if v:
        say("  RED %-12s n %3d  min %.4f  max %.4f  median %.4f" % (lab, len(v), min(v), max(v), statistics.median(v)))
    else:
        say("  RED %-12s no numeric red_value" % lab)
redstats(rows, "all")
redstats([r for r in rows if base(r["user_genome"]).startswith("EHM")], "EHI")
redstats([r for r in rows if not base(r["user_genome"]).startswith("EHM")], "this study")

t = Tree(open(TREE).read().strip(), format=1)
def acc(n):
    return base(n.split("|")[-1])
leaves = t.get_leaves()
nov = [l.name for l in leaves if l.name.split("|")[0] == "NOVEL"]
og = [l.name for l in leaves if l.name.split("|")[0].startswith("OUTGROUP")]
t.set_outgroup(t.search_nodes(name=nov[0])[0])
t.set_outgroup(t.get_common_ancestor(og))
low = [n for n in nov if s1.get(acc(n), {}).get("species_cluster", "").strip() in LOW]
m = t.get_common_ancestor(low)
names = m.get_leaf_names()
other = sorted({s1[acc(n)]["species_cluster"].strip() for n in names if n in nov} - set(LOW))
say("Tree:", TREE)
say("  five low-AAI clusters %s: %d genomes" % (",".join(LOW), len(low)))
say("  smallest clade holding all five: %d tips | other species clusters inside: %d (%s) | contains CAZNVW01: %s"
    % (len(names), len(other), ",".join(other), any("964576595" in n for n in names)))
os.makedirs(os.path.dirname(OUT), exist_ok=True)
open(OUT, "w").write("\n".join(lines) + "\n")
print("wrote", OUT)
