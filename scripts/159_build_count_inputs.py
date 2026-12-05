#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Build paired Count inputs. Run B: 24 AKK + 19 free-living + 17 NOVEL. Run A: same minus NOVEL.
# Same orthogroup matrix, same rooting, internal nodes labelled so Count names them.
import os, sys, csv
from ete3 import Tree

B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = B + "/results/pangenome/orthofinder_out/run1/Results_novelakk"
GC = R + "/Orthogroups/Orthogroups.GeneCount.tsv"
SP = R + "/Species_Tree/SpeciesTree_rooted.txt"
W = B + "/results/count_paired"
os.makedirs(W, exist_ok=True)

r = csv.reader(open(GC), delimiter="\t"); hdr = next(r)
taxa = hdr[1:-1] if hdr[-1].lower().startswith("total") else hdr[1:]
rows = [(x[0], x[1:1+len(taxa)]) for x in r]
print("taxa: %d   orthogroups: %d" % (len(taxa), len(rows)))
if len(taxa) != 60 or len(rows) != 8812: sys.exit("REFUSED: expected 60 taxa and 8812 orthogroups")

NOV = [t for t in taxa if t.startswith("NOVEL")]
AKK = [t for t in taxa if t.startswith("AKK")]
FRE = [t for t in taxa if t not in NOV and t not in AKK]
print("NOVEL %d  AKK %d  free-living %d" % (len(NOV), len(AKK), len(FRE)))
if (len(NOV), len(AKK), len(FRE)) != (17, 24, 19): sys.exit("REFUSED: group sizes wrong")

def write(tag, keep):
    t = Tree(SP, format=1)
    t.prune(keep, preserve_branch_length=True)
    # label internal nodes; name the two focal ones explicitly
    i = 0
    for n in t.traverse("preorder"):
        if n.is_leaf(): continue
        leaves = set(n.get_leaf_names())
        if leaves == set(a for a in AKK if a in keep):
            n.name = "AkkermansiaStem"
        elif tag == "runB" and leaves == set(a for a in AKK if a in keep) | set(NOV):
            n.name = "SharedGutAncestor"
        else:
            i += 1; n.name = "N%02d" % i
    tp = "%s/%s.tre" % (W, tag)
    t.write(outfile=tp, format=1, format_root_node=True)
    safe = {k: k.replace("_", "").replace("-", "").replace(".", "") for k in keep}
    for lf in t.get_leaves():
        lf.name = safe[lf.name]
    t.write(outfile=tp, format=1, format_root_node=True)
    ci = [taxa.index(k) for k in keep]
    mp = "%s/%s.table" % (W, tag)
    with open(mp, "w") as o:
        o.write("Family\t" + "\t".join(safe[k] for k in keep) + "\n")
        for og, vals in rows:
            o.write(og + "\t" + "\t".join(vals[j] for j in ci) + "\n")
    with open("%s/%s.namemap.tsv" % (W, tag), "w") as o:
        for k in keep: o.write("%s\t%s\n" % (safe[k], k))
    named = [n.name for n in t.traverse() if not n.is_leaf()]
    print("%s: %d tips, %d internal nodes, focal = %s"
          % (tag, len(t), len(named), [x for x in named if not x.startswith("N")]))
    print("   %s\n   %s" % (tp, mp))

write("runA", AKK + FRE)
write("runB", AKK + FRE + NOV)
