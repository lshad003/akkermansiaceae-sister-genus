#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Where is each family GAINED? A gain is present at a node and absent at its parent.
# Run A: can it be gained on the Akkermansia stem? Run B: does that gain move deeper?
import sys
from ete3 import Tree
B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
W = B + "/results/count_paired"
OUT = W + "/gain_comparison.tsv"

def read(tag):
    hdr = None; d = {}
    for line in open("%s/%s.wagner.txt" % (W, tag)):
        if not line.startswith("# FAMILY"): continue
        f = line.rstrip("\n").split("\t")
        if hdr is None: hdr = [x.replace(" ", "") for x in f]; continue
        d[f[1]] = dict(zip(hdr[2:], (int(v) if v.strip() else 0 for v in f[2:])))
    t = Tree("%s/%s.tre" % (W, tag), format=1)
    return d, t

def gain_node(vals, t):
    """name of the node where the family first appears, walking root to tips"""
    root = t.get_tree_root()
    if vals.get(root.name, 0) > 0: return "ROOT"
    out = []
    for n in t.traverse("preorder"):
        if n.is_root(): continue
        here = vals.get(n.name, 0)
        up = vals.get(n.up.name, 0)
        if here > 0 and up == 0: out.append(n.name)
    return ",".join(out) if out else "NONE"

A, tA = read("runA")
Bd, tB = read("runB")
print("runA %d families, runB %d families" % (len(A), len(Bd)))
if len(A) != 8812: sys.exit("REFUSED")

gA = {og: gain_node(A[og], tA) for og in A}
gB = {og: gain_node(Bd[og], tB) for og in Bd}

stemA = [og for og in gA if "AkkermansiaStem" in gA[og].split(",")]
print()
print("families GAINED on the Akkermansia stem in run A: %d" % len(stemA))
moved = [og for og in stemA if "SharedGutAncestor" in gB[og].split(",")]
kept  = [og for og in stemA if "AkkermansiaStem" in gB[og].split(",")]
other = [og for og in stemA if og not in moved and og not in kept]
print("  of these, gained at the SHARED GUT ANCESTOR in run B: %d" % len(moved))
print("  still gained on the Akkermansia stem in run B:        %d" % len(kept))
print("  gained somewhere else in run B:                       %d" % len(other))
print()
print("families gained at the shared gut ancestor in run B, total: %d"
      % sum(1 for og in gB if "SharedGutAncestor" in gB[og].split(",")))

with open(OUT, "w") as o:
    o.write("orthogroup\tgain_node_runA\tgain_node_runB\tmoved_to_shared\n")
    for og in sorted(stemA):
        o.write("%s\t%s\t%s\t%s\n" % (og, gA[og], gB[og], "yes" if og in moved else "no"))
print("\nwrote", OUT)
