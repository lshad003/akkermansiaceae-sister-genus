#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Families present at each node, and gains/losses on each branch, for both runs.
from ete3 import Tree
W = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/count_paired"
def read(tag):
    hdr = None; d = {}
    for line in open("%s/%s.wagner.txt" % (W, tag)):
        if not line.startswith("# FAMILY"): continue
        f = line.rstrip("\n").split("\t")
        if hdr is None: hdr = [x.replace(" ", "") for x in f]; continue
        d[f[1]] = dict(zip(hdr[2:], (int(v) if v.strip() else 0 for v in f[2:])))
    return d, Tree("%s/%s.tre" % (W, tag), format=1)
for tag in ("runA", "runB"):
    D, t = read(tag)
    print("=== %s ===" % tag)
    pres = {}
    for n in t.traverse():
        pres[n.name] = sum(1 for og in D if D[og].get(n.name, 0) > 0)
    focal = ["AkkermansiaStem"] + (["SharedGutAncestor"] if tag == "runB" else [])
    root = t.get_tree_root()
    print("  root %-18s families %d" % (root.name, pres[root.name]))
    for f in focal:
        n = t.search_nodes(name=f)[0]
        g = sum(1 for og in D if D[og].get(f, 0) > 0 and D[og].get(n.up.name, 0) == 0)
        l = sum(1 for og in D if D[og].get(f, 0) == 0 and D[og].get(n.up.name, 0) > 0)
        print("  %-20s families %5d   gained %4d   lost %4d   (parent %s, %d families)"
              % (f, pres[f], g, l, n.up.name, pres[n.up.name]))
    for g in ("AKK", "NOVEL"):
        tips = [x for x in t.get_leaf_names() if x.startswith(g)]
        if tips: print("  %-20s tips %d, median families %d" % (g, len(tips),
                 sorted(pres[x] for x in tips)[len(tips)//2]))
