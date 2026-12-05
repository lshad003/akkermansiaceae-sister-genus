#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Rerun the paired orthogroup comparison rooted on Rubritalea instead of UBA4581.
import os, sys, csv, subprocess
from ete3 import Tree
B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = B + "/results/pangenome/orthofinder_out/run1/Results_novelakk"
GC = R + "/Orthogroups/Orthogroups.GeneCount.tsv"
SP = R + "/Species_Tree/SpeciesTree_rooted.txt"
W = B + "/results/count_rootcheck"
JAR = B + "/tools/Count/Count.jar"
os.makedirs(W, exist_ok=True)

r = csv.reader(open(GC), delimiter="\t"); hdr = next(r)
taxa = hdr[1:-1] if hdr[-1].lower().startswith("total") else hdr[1:]
rows = [(x[0], x[1:1+len(taxa)]) for x in r]
if len(taxa) != 60 or len(rows) != 8812: sys.exit("REFUSED: expected 60 taxa, 8812 orthogroups")
NOV = [t for t in taxa if t.startswith("NOVEL")]
AKK = [t for t in taxa if t.startswith("AKK")]
FRE = [t for t in taxa if t not in NOV and t not in AKK]

def run(tag, keep, with_nov):
    t = Tree(SP, format=1); t.prune(keep, preserve_branch_length=True)
    t.set_outgroup([l for l in t.get_leaves() if l.name.startswith("Rubritalea")][0])
    i = 0
    akkset = set(a for a in AKK if a in keep)
    for n in t.traverse("preorder"):
        if n.is_leaf(): continue
        lv = set(n.get_leaf_names())
        if lv == akkset: n.name = "AkkermansiaStem"
        elif with_nov and lv == akkset | set(NOV): n.name = "SharedGutAncestor"
        else: i += 1; n.name = "P%02d" % i
    safe = {k: k.replace("_","").replace("-","").replace(".","") for k in keep}
    for lf in t.get_leaves(): lf.name = safe[lf.name]
    tp, tb = "%s/%s.tre" % (W, tag), "%s/%s.table" % (W, tag)
    t.write(outfile=tp, format=1, format_root_node=True)
    ci = [taxa.index(k) for k in keep]
    with open(tb, "w") as o:
        o.write("Family\t" + "\t".join(safe[k] for k in keep) + "\n")
        for og, vals in rows:
            o.write(og + "\t" + "\t".join("1" if int(vals[j]) > 0 else "0" for j in ci) + "\n")
    out = "%s/%s.wagner.txt" % (W, tag)
    with open(out, "w") as fo, open("%s/%s.err" % (W, tag), "w") as fe:
        subprocess.run(["java","-Xmx8g","-cp",JAR,
            "ca.umontreal.iro.evolution.genecontent.AsymmetricWagner","-gain","1",tp,tb],
            stdout=fo, stderr=fe, check=True)
    h = None; d = {}
    for line in open(out):
        if not line.startswith("# FAMILY"): continue
        f = line.rstrip("\n").split("\t")
        if h is None: h = [x.replace(" ","") for x in f]; continue
        d[f[1]] = dict(zip(h[2:], (int(v) if v.strip() else 0 for v in f[2:])))
    names = [n.name for n in t.traverse() if not n.is_leaf()]
    print("%s: %d tips, focal %s" % (tag, len(t), [x for x in names if not x.startswith("P")]))
    return d, t

def gains(v, t):
    rt = t.get_tree_root()
    if v.get(rt.name, 0) > 0: return ["ROOT"]
    return [n.name for n in t.traverse("preorder") if not n.is_root()
            and v.get(n.name, 0) > 0 and v.get(n.up.name, 0) == 0]

A, tA = run("runA", AKK + FRE, False)
Bd, tB = run("runB", AKK + FRE + NOV, True)
gA = {og: gains(A[og], tA) for og in A}
gB = {og: gains(Bd[og], tB) for og in Bd}
clean = [og for og in gA if gA[og] == ["AkkermansiaStem"]]
moved = [og for og in clean if gB[og] == ["SharedGutAncestor"]]
stayed = [og for og in clean if gB[og] == ["AkkermansiaStem"]]
other = [og for og in clean if og not in moved and og not in stayed]
print()
print("ROOTED ON RUBRITALEA")
print("  all Akkermansia-stem gain cases: %d" % sum(1 for og in gA if "AkkermansiaStem" in gA[og]))
print("  clean single-gain cases:         %d" % len(clean))
print("    moved to shared ancestor: %d" % len(moved))
print("    stayed on the stem:       %d" % len(stayed))
print("    became multi-gain:        %d" % len(other))
if clean: print("  fraction moved: %.1f%%" % (100*len(moved)/len(clean)))
print()
print("UBA4581 root gave: 150 / 42 / 17 / 12 / 13, 40.5%")
with open(W + "/single_gain_comparison.tsv", "w") as o:
    o.write("orthogroup\tgain_node_runA\tgain_node_runB\tmoved_to_shared\n")
    for og in sorted(clean):
        o.write("%s\t%s\t%s\t%s\n" % (og, ",".join(gA[og]), ",".join(gB[og]),
                "yes" if og in moved else "no"))
print("wrote", W + "/single_gain_comparison.tsv")
