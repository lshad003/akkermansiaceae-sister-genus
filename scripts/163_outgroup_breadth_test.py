#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Matched outgroup-breadth test. Same 24 Akkermansia, no candidate genus, six CAZy rows.
# narrow = the four Gonzalez genera only; broad = all 19 free-living representatives.
# Both rooted on Rubritalea, identical Count settings.
import os, sys, subprocess, collections
from ete3 import Tree
B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = B + "/results/pangenome/orthofinder_out/run1/Results_novelakk/Species_Tree/SpeciesTree_rooted.txt"
IN = B + "/results/pangenome/orthofinder_in"
W = B + "/results/count_outgroup_breadth"
JAR = B + "/tools/Count/Count.jar"
FAMS = ["GH20", "GH29", "GH33", "GH35", "GH95", "GH16_3"]
FOUR = ("Rubritalea", "Roseibacillus", "Luteolibacter", "Haloferula")
DIRS = [B + "/results/" + d for d in ("dbcan_verru","dbcan_bact_refs","dbcan_ehi_amphibian",
        "dbcan_ehi_nonamph","dbcan_endo_allphyla","dbcan_flavo_refs","dbcan_scaffold")]
DIRS += ["/bigdata/stajichlab/lshad003/ruminococcaceae-agent/results/dbcan_allphyla"]
os.makedirs(W, exist_ok=True)

reps = sorted(f[:-4] for f in os.listdir(IN) if f.endswith(".faa"))
AKK = [r for r in reps if r.startswith("AKK")]
FRE = [r for r in reps if not r.startswith("AKK") and not r.startswith("NOVEL")]
NAR = [r for r in FRE if r.split("_rep")[0] in FOUR]
print("Akkermansia %d, free-living broad %d, narrow %d" % (len(AKK), len(FRE), len(NAR)))
if len(AKK) != 24 or len(FRE) != 19 or len(NAR) != 5: sys.exit("REFUSED: set sizes wrong")

# CAZy states, representative-based
rep_of = {}
for r in reps:
    for line in open("%s/%s.faa" % (IN, r)):
        if line.startswith(">"): rep_of[line[1:].split()[0]] = r
state = {r: {f: 0 for f in FAMS} for r in reps}
for d in DIRS:
    if not os.path.isdir(d): continue
    for fn in os.listdir(d):
        if not fn.endswith(".tsv") or fn.endswith(".cazyme.tsv"): continue
        for line in open(os.path.join(d, fn)):
            p = line.split("\t")
            if len(p) < 3: continue
            fam = p[0].replace(".hmm", "")
            if fam in FAMS and p[2] in rep_of: state[rep_of[p[2]]][fam] = 1

def run(tag, keep):
    t = Tree(R, format=1); t.prune(keep, preserve_branch_length=True)
    t.set_outgroup([l for l in t.get_leaves() if l.name.startswith("Rubritalea")][0])
    i = 0
    for n in t.traverse("preorder"):
        if n.is_leaf(): continue
        if set(n.get_leaf_names()) == set(AKK): n.name = "AkkermansiaStem"
        else: i += 1; n.name = "M%02d" % i
    safe = {k: k.replace("_", "").replace("-", "").replace(".", "") for k in keep}
    for lf in t.get_leaves(): lf.name = safe[lf.name]
    tp, tb = "%s/%s.tre" % (W, tag), "%s/%s.table" % (W, tag)
    t.write(outfile=tp, format=1, format_root_node=True)
    with open(tb, "w") as o:
        o.write("Family\t" + "\t".join(safe[k] for k in keep) + "\n")
        for f in FAMS: o.write(f + "\t" + "\t".join(str(state[k][f]) for k in keep) + "\n")
    out = "%s/%s.wagner.txt" % (W, tag)
    with open(out, "w") as fo, open("%s/%s.err" % (W, tag), "w") as fe:
        subprocess.run(["java", "-Xmx4g", "-cp", JAR,
            "ca.umontreal.iro.evolution.genecontent.AsymmetricWagner", "-gain", "1", tp, tb],
            stdout=fo, stderr=fe, check=True)
    hdr = None; d = {}
    for line in open(out):
        if not line.startswith("# FAMILY"): continue
        f = line.rstrip("\n").split("\t")
        if hdr is None: hdr = [x.replace(" ", "") for x in f]; continue
        d[f[1]] = dict(zip(hdr[2:], (int(v) if v.strip() else 0 for v in f[2:])))
    return d, t

def gains(v, t):
    r = t.get_tree_root()
    if v.get(r.name, 0) > 0: return ["ROOT"]
    return [n.name for n in t.traverse("preorder") if not n.is_root()
            and v.get(n.name, 0) > 0 and v.get(n.up.name, 0) == 0]

N, tN = run("narrow", AKK + NAR)
Bd, tB = run("broad", AKK + FRE)
print()
print("%-8s %-6s %-34s %-6s %s" % ("family", "stemN", "gained, narrow", "stemB", "gained, broad"))
for f in FAMS:
    print("%-8s %-6d %-34s %-6d %s" % (f, N[f].get("AkkermansiaStem", 0),
          ",".join(gains(N[f], tN))[:32], Bd[f].get("AkkermansiaStem", 0),
          ",".join(gains(Bd[f], tB))[:50]))
print()
print("gained ON the Akkermansia stem, narrow: %s" % [f for f in FAMS if "AkkermansiaStem" in gains(N[f], tN)])
print("gained ON the Akkermansia stem, broad:  %s" % [f for f in FAMS if "AkkermansiaStem" in gains(Bd[f], tB)])
