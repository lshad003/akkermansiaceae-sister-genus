#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Does the +132/-8 vs +46/-44 asymmetry survive matching tip numbers?
# Run B has 17 candidate and 24 Akkermansia representatives. Here Akkermansia is
# subsampled to 17, 20 times with different seeds, everything else identical.
import os, sys, csv, random, subprocess, statistics
from ete3 import Tree
B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = B + "/results/pangenome/orthofinder_out/run1/Results_novelakk"
GC = R + "/Orthogroups/Orthogroups.GeneCount.tsv"
SP = R + "/Species_Tree/SpeciesTree_rooted.txt"
W = B + "/results/count_tipcontrol"
JAR = B + "/tools/Count/Count.jar"
NREP = 20
os.makedirs(W, exist_ok=True)

r = csv.reader(open(GC), delimiter="\t"); hdr = next(r)
taxa = hdr[1:-1] if hdr[-1].lower().startswith("total") else hdr[1:]
rows = [(x[0], x[1:1+len(taxa)]) for x in r]
if len(taxa) != 60 or len(rows) != 8812: sys.exit("REFUSED: expected 60 taxa, 8812 orthogroups")
NOV = [t for t in taxa if t.startswith("NOVEL")]
AKK = [t for t in taxa if t.startswith("AKK")]
FRE = [t for t in taxa if t not in NOV and t not in AKK]

def one(tag, akk_keep):
    keep = akk_keep + FRE + NOV
    t = Tree(SP, format=1); t.prune(keep, preserve_branch_length=True)
    t.set_outgroup([l for l in t.get_leaves() if l.name.startswith("Rubritalea")][0])
    aset, nset = set(akk_keep), set(NOV)
    i = 0
    for n in t.traverse("preorder"):
        if n.is_leaf(): continue
        lv = set(n.get_leaf_names())
        if lv == aset: n.name = "AkkStem"
        elif lv == nset: n.name = "NovStem"
        elif lv == aset | nset: n.name = "SharedLCA"
        else: i += 1; n.name = "Q%02d" % i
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
    h = None; D = {}
    for line in open(out):
        if not line.startswith("# FAMILY"): continue
        f = line.rstrip("\n").split("\t")
        if h is None: h = [x.replace(" ","") for x in f]; continue
        D[f[1]] = dict(zip(h[2:], (int(v) if v.strip() else 0 for v in f[2:])))
    def gl(child):
        g = sum(1 for og in D if D[og].get(child,0) > 0 and D[og].get("SharedLCA",0) == 0)
        l = sum(1 for og in D if D[og].get(child,0) == 0 and D[og].get("SharedLCA",0) > 0)
        n = sum(1 for og in D if D[og].get(child,0) > 0)
        return g, l, n
    s = sum(1 for og in D if D[og].get("SharedLCA",0) > 0)
    return s, gl("NovStem"), gl("AkkStem")

print("full run B, 24 Akkermansia:")
s, nv, ak = one("full24", AKK)
print("  shared LCA %d   candidate +%d -%d (%d)   Akkermansia +%d -%d (%d)"
      % (s, nv[0], nv[1], nv[2], ak[0], ak[1], ak[2]))
print()
print("subsampled to 17 Akkermansia, %d replicates:" % NREP)
GA, LA, GN, LN = [], [], [], []
for i in range(NREP):
    random.seed(1000 + i)
    s, nv, ak = one("sub%02d" % i, sorted(random.sample(AKK, 17)))
    GN.append(nv[0]); LN.append(nv[1]); GA.append(ak[0]); LA.append(ak[1])
    print("  rep %2d  shared %4d   candidate +%3d -%3d   Akkermansia +%3d -%3d"
          % (i, s, nv[0], nv[1], ak[0], ak[1]))
print()
print("candidate   gains median %.0f (range %d-%d)   losses median %.0f (range %d-%d)"
      % (statistics.median(GN), min(GN), max(GN), statistics.median(LN), min(LN), max(LN)))
print("Akkermansia gains median %.0f (range %d-%d)   losses median %.0f (range %d-%d)"
      % (statistics.median(GA), min(GA), max(GA), statistics.median(LA), min(LA), max(LA)))
