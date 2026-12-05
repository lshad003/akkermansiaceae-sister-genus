#!/usr/bin/env python3
# Fig 2A tree: 785-tip IQ-TREE tree pruned to the 58 delim58 representatives; SH-aLRT/UFBoot at the three key nodes from the full tree
# Source: scripts/prune_delim58_tree785.py
# Output: results/delim58_785/delim58_tree.nwk
import os, re, sys, csv
from ete3 import Tree

CH3 = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
TREE = CH3 + "/results/caznvw_tree/iqtree785/tree785.treefile"
MEM = CH3 + "/results/delim58/members.tsv"
OLDORDER = CH3 + "/results/delim58/delim58_tree_order.tsv"
S2TIPS = CH3 + "/results/figures/figS2_785/figS2_785_tips.tsv"
WT = CH3 + "/results/delim58_785"
CAZ_KEY = "964576595"

def stop(msg):
    print("REFUSED: " + msg)
    sys.exit(1)

for p in (TREE, MEM):
    if not os.path.exists(p):
        stop("missing " + p)
os.makedirs(WT, exist_ok=True)

def norm(x):
    return x.replace("GB_", "").replace("RS_", "").strip()
def grp(n):
    return n.split("|")[0]

rows = list(csv.DictReader(open(MEM), delimiter="\t"))
wanted = {norm(r["genome"]): r["label"] for r in rows}
print("wanted:", len(wanted))
if len(wanted) != 58:
    stop("members.tsv does not give 58 genomes")

t = Tree(open(TREE).read().strip(), format=1)
leaves = t.get_leaves()
print("tips:", len(leaves))
if len(leaves) != 785:
    stop("expected 785 tips")

# support by bipartition, read BEFORE rerooting so labels cannot shift
ALL = frozenset(l.name for l in leaves)
REF = sorted(ALL)[0]
def canon(names):
    s = frozenset(names)
    return s if REF not in s else ALL - s
SUP = {}
for n in t.traverse():
    if n.is_leaf() or n.is_root():
        continue
    m = re.match(r"^([0-9.]+)/([0-9.]+)$", (n.name or "").strip())
    if m:
        SUP[canon(n.get_leaf_names())] = "%g/%g" % (float(m.group(1)), float(m.group(2)))
print("support labels read (SH-aLRT/UFBoot):", len(SUP))

nov = [l.name for l in leaves if grp(l.name) == "NOVEL"]
akk = [l.name for l in leaves if grp(l.name) == "Akkermansia"]
og = [l.name for l in leaves if grp(l.name).startswith("OUTGROUP")]
t.set_outgroup(t.search_nodes(name=nov[0])[0])
anc = t.get_common_ancestor(og)
if anc is t:
    stop("outgroup is not monophyletic")
t.set_outgroup(anc)

sup = {}
print("key nodes in the full 785 tree (expect CAND 106, AKK 187, SHARED 293):")
for tag, tips in (("CAND", nov), ("AKK", akk), ("SHARED", nov + akk)):
    nd = t.get_common_ancestor(tips)
    sup[tag] = SUP.get(canon(nd.get_leaf_names()), "NA")
    print("  %-6s %3d tips  %s" % (tag, len(nd), sup[tag]))
with open(WT + "/node_support.tsv", "w") as o:
    o.write("node\tsupport\n")
    for k, v in sup.items():
        o.write("%s\t%s\n" % (k, v))

matched = {}
for leaf in t.iter_leaves():
    hits = [norm(f) for f in leaf.name.split("|") if norm(f) in wanted]
    if hits and hits[0] not in matched:
        matched[hits[0]] = leaf.name
missing = sorted(set(wanted) - set(matched))
if missing:
    stop("%d of 58 not found in the 785 tree, e.g. %s" % (len(missing), missing[:5]))
if any(CAZ_KEY in v for v in matched.values()):
    stop("CAZNVW01 matched a members.tsv row; it should not be among the 58")

if os.path.exists(S2TIPS):
    s2 = {}
    for r in csv.DictReader(open(S2TIPS), delimiter="\t"):
        for m in r["members"].split(","):
            s2[norm(m)] = r["tip_id"]
    bad = []
    for acc, lab in sorted(wanted.items(), key=lambda kv: kv[1]):
        s = s2.get(acc, "?")
        if lab.startswith("AKK_clade") and s != lab:
            bad.append("%s %s is in Fig S2 tip %s" % (lab, acc, s))
        if lab.startswith("CAND_") and not s.startswith("AMPH_" + lab[5:]):
            bad.append("%s %s is in Fig S2 tip %s" % (lab, acc, s))
    print("label check against Fig S2 (same Akk clade numbers, same species clusters):",
          "all agree" if not bad else "%d differ" % len(bad))
    for b in bad:
        print("  " + b)

t.prune(list(matched.values()), preserve_branch_length=True)
rev = {v: wanted[k] for k, v in matched.items()}
for leaf in t.iter_leaves():
    leaf.name = rev[leaf.name]
t.ladderize()
t.write(outfile=WT + "/delim58_tree.nwk", format=1)
order = [l.name for l in t.iter_leaves()]
with open(WT + "/delim58_tree_order.tsv", "w") as o:
    o.write("order\tlabel\n")
    for i, lab in enumerate(order, 1):
        o.write("%d\t%s\n" % (i, lab))

def block(pref):
    ix = [i for i, x in enumerate(order) if x.startswith(pref)]
    return ix[0] + 1, ix[-1] + 1, ix == list(range(ix[0], ix[-1] + 1))
print("tips after pruning:", len(order))
print("CAND block %d-%d contiguous %s" % block("CAND_"))
print("AKK  block %d-%d contiguous %s" % block("AKK_clade"))
if os.path.exists(OLDORDER):
    old = [r["label"] for r in csv.DictReader(open(OLDORDER), delimiter="\t")]
    print("tip order vs the old Fig 2A:", "identical" if old == order else
          "differs at %d of 58 positions" % sum(1 for a, b in zip(old, order) if a != b))
print("wrote", WT + "/delim58_tree.nwk")
print("wrote", WT + "/delim58_tree_order.tsv")
print("wrote", WT + "/node_support.tsv")
