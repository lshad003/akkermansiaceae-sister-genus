#!/usr/bin/env python3
# Validation of the gene-tree classification: six toy trees through the unmodified script, agreement with the classification table, nesting counted as distinct nodes (check, not reported in the manuscript)
# Source: scripts/validate_genetree_classify.py
# Output: results/ms_checks/genetree_validation.txt
# Validation of classify_cazy_genetrees.py (repo 222). Read-only for existing results.
# Part 1: runs the unmodified classification script on six toy trees with known answers. Only
#   its input folder, species tree and family list are swapped (guarded, each line found once).
#   T1 vertical; T2 Akkermansia inside a free-living genus; T3 Akkermansia inside Amphibiicola with
#   the same genomes on both sides (paralog-like, overlap 2 of 2); T4 the same with different
#   genomes (overlap 0 of 2); T5 unsupported nodes; T6 IQ-TREE root placed so that reading support
#   from node labels after rerooting would leave the gut node unsupported (bipartition mapping
#   must give sister_Amphibiicola).
# Part 2: on the real trees, recomputes each copy's category with the script's own classify()
#   and checks it against genetree_classification.tsv, then counts nested copies as distinct
#   nesting nodes (one node = one candidate event) so copies under one node are not counted as
#   independent transfers.
# Writes results/ms_checks/genetree_toy/ and results/ms_checks/genetree_validation.txt
import ast, contextlib, csv, io, os, sys, collections
from ete3 import Tree
B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
S = B + "/scripts/classify_cazy_genetrees.py"
D = B + "/results/cazy_genetrees"
SPR = B + "/results/pangenome/orthofinder_out/run1/Results_novelakk/Species_Tree/SpeciesTree_rooted.txt"
TOY = B + "/results/ms_checks/genetree_toy"
OUT = B + "/results/ms_checks/genetree_validation.txt"
FAMS = ["GH16_3", "GH20", "GH29", "GH33", "GH35", "GH95"]
SH, UFB = 80.0, 95.0
lines = []


def say(s=""):
    print(s)
    lines.append(s)


def die(m):
    print("REFUSED: " + m)
    sys.exit(1)


src = open(S).read()

# Part 1: toy trees through the unmodified script
AM, AK, FL = "Amphibiicola", "Akkermansia", "free-living"
REP = {"X1": ("Xgen_rep1_of2", FL, "Xgen"), "X2": ("Xgen_rep2_of2", FL, "Xgen"),
       "Y1": ("Ygen_rep1_of2", FL, "Ygen"), "Y2": ("Ygen_rep2_of2", FL, "Ygen"),
       "K1": ("AKK_c1", AK, AK), "K2": ("AKK_c2", AK, AK),
       "A1": ("NOVEL_s1", AM, AM), "A2": ("NOVEL_s2", AM, AM), "A3": ("NOVEL_s3", AM, AM),
       "A4": ("NOVEL_s4", AM, AM), "A1a": ("NOVEL_s1", AM, AM), "A2a": ("NOVEL_s2", AM, AM),
       "A1b": ("NOVEL_s1", AM, AM), "A2b": ("NOVEL_s2", AM, AM)}
TOYS = {
    "T1": ("(X1:0.1,X2:0.1,((K1:0.1,K2:0.1)100/100:0.1,(A1:0.1,A2:0.1)100/100:0.1)100/100:0.1);",
           {"K1": ("sister_Amphibiicola", ""), "K2": ("sister_Amphibiicola", ""),
            "A1": ("sister_Akkermansia", ""), "A2": ("sister_Akkermansia", "")}),
    "T2": ("(X1:0.1,X2:0.1,((Y1:0.1,(Y2:0.1,K1:0.1)100/100:0.1)100/100:0.1,(A1:0.1,A2:0.1)100/100:0.1)100/100:0.1);",
           {"K1": ("nested_in_free_genus", ""), "A1": ("mixed", ""), "A2": ("mixed", "")}),
    "T3": ("(X1:0.1,X2:0.1,(((A1a:0.1,A2a:0.1)100/100:0.1,(K1:0.1,K2:0.1)100/100:0.1)100/100:0.1,(A1b:0.1,A2b:0.1)100/100:0.1)100/100:0.1);",
           {"K1": ("nested_in_Amphibiicola", "2 of 2"), "K2": ("nested_in_Amphibiicola", "2 of 2"),
            "A1a": ("sister_Akkermansia", ""), "A2a": ("sister_Akkermansia", ""),
            "A1b": ("sister_Akkermansia", ""), "A2b": ("sister_Akkermansia", "")}),
    "T4": ("(X1:0.1,X2:0.1,(((A1:0.1,A2:0.1)100/100:0.1,K1:0.1)100/100:0.1,(A3:0.1,A4:0.1)100/100:0.1)100/100:0.1);",
           {"K1": ("nested_in_Amphibiicola", "0 of 2"), "A1": ("sister_Akkermansia", ""),
            "A2": ("sister_Akkermansia", ""), "A3": ("sister_Akkermansia", ""), "A4": ("sister_Akkermansia", "")}),
    "T5": ("(X1:0.1,X2:0.1,((K1:0.1,K2:0.1)50/60:0.1,(A1:0.1,A2:0.1)50/60:0.1)40/50:0.1);",
           {"K1": ("unresolved", ""), "K2": ("unresolved", ""), "A1": ("unresolved", ""), "A2": ("unresolved", "")}),
    "T6": ("((K1:0.1,K2:0.1)100/100:0.1,(A1:0.1,A2:0.1)30/40:0.1,(X1:0.1,X2:0.1)100/100:0.1);",
           {"K1": ("sister_Amphibiicola", ""), "K2": ("sister_Amphibiicola", ""),
            "A1": ("sister_Akkermansia", ""), "A2": ("sister_Akkermansia", "")}),
}
os.makedirs(TOY, exist_ok=True)
for fam, (nwk, exp) in TOYS.items():
    open("%s/%s.treefile" % (TOY, fam), "w").write(nwk + "\n")
    with open("%s/%s.tips.tsv" % (TOY, fam), "w") as fh:
        fh.write("tip\trepresentative\tgroup\tgenus\tprotein\tstart\tend\tevalue\tcoverage\n")
        for lf in Tree(nwk, format=1).get_leaf_names():
            r, g, ge = REP[lf]
            fh.write("\t".join([lf, r, g, ge, lf, "1", "100", "0", "1"]) + "\n")
open(TOY + "/species.tre", "w").write(
    "((Xgen_rep1_of2:1,Xgen_rep2_of2:1):1,(Ygen_rep1_of2:1,Ygen_rep2_of2:1):1,"
    "((AKK_c1:1,AKK_c2:1):1,(NOVEL_s1:1,NOVEL_s2:1,NOVEL_s3:1,NOVEL_s4:1):1):1);\n")
swaps = [('D = B + "/results/cazy_genetrees"\n', "D = %r\n" % TOY),
         ('SP = B + "/results/pangenome/orthofinder_out/run1/Results_novelakk/Species_Tree/SpeciesTree_rooted.txt"\n',
          "SP = %r\n" % (TOY + "/species.tre")),
         ('FAMS = ["GH16_3", "GH20", "GH29", "GH33", "GH35", "GH95"]\n', "FAMS = %r\n" % sorted(TOYS))]
toy_src = src
for a, b in swaps:
    if toy_src.count(a) != 1:
        die("line not found exactly once in the classification script: " + a.strip())
    toy_src = toy_src.replace(a, b)
buf = io.StringIO()
try:
    with contextlib.redirect_stdout(buf):
        exec(compile(toy_src, S, "exec"), {"__name__": "__toy__"})
except SystemExit:
    print(buf.getvalue())
    die("the classification script refused on the toy trees")
got = {(r["family"], r["tip"]): (r["category"], r["representative_overlap"])
       for r in csv.DictReader(open(TOY + "/genetree_classification.tsv"), delimiter="\t")
       if r["rooting"].startswith("root genus")}
say("PART 1: toy trees through the unmodified classification script")
npass = nall = 0
for fam in sorted(TOYS):
    for tip, want in TOYS[fam][1].items():
        nall += 1
        have = got.get((fam, tip))
        if have == want:
            npass += 1
        else:
            say("   FAIL %s %s: expected %s, got %s" % (fam, tip, want, have))
say("   %d of %d expectations met" % (npass, nall))

# Part 2: real trees, agreement with the TSV and distinct nesting nodes
fn = [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == "classify"]
if len(fn) != 1:
    die("classify() not found exactly once")
ns = {}
exec(compile(ast.Module(body=fn, type_ignores=[]), S, "exec"), ns)
classify = ns["classify"]
st = Tree(SPR, format=1)
depth = {}
for lf in st.get_leaves():
    if lf.name.startswith("NOVEL") or lf.name.startswith("AKK"):
        continue
    g = lf.name.split("_rep")[0]
    depth[g] = min(depth.get(g, 10 ** 6), len(lf.get_ancestors()))
tsv = {(r["family"], r["tip"]): r for r in csv.DictReader(open(D + "/genetree_classification.tsv"), delimiter="\t")
       if r["rooting"].startswith("root genus")}
say("")
say("PART 2: real trees, rooting on the free-living genus nearest the species-tree root")
for fam in FAMS:
    info = {r["tip"]: r for r in csv.DictReader(open("%s/%s.tips.tsv" % (D, fam)), delimiter="\t")}
    grp = {k: v["group"] for k, v in info.items()}
    gen = {k: v["genus"] for k, v in info.items()}
    rep = {k: v["representative"] for k, v in info.items()}
    tf = "%s/%s.treefile" % (D, fam)
    t0 = Tree(tf, format=1)
    leaves = set(t0.get_leaf_names())
    ref, allL = min(leaves), frozenset(leaves)
    sup = {}
    for n in t0.traverse():
        if n.is_root() or n.is_leaf():
            continue
        s = frozenset(n.get_leaf_names())
        a, b = n.name.split("/")[:2]
        sup[s if ref not in s else allL - s] = (float(a), float(b))
    fl = [x for x in leaves if grp[x] == FL]
    rg = min(set(gen[x] for x in fl), key=lambda g: (depth[g], g))
    t = Tree(tf, format=1)
    t.set_outgroup(t & sorted(x for x in fl if gen[x] == rg)[0])
    lset = {n: frozenset(n.get_leaf_names()) for n in t.traverse()}

    def ok(n, lset=lset, sup=sup, ref=ref, allL=allL):
        if n.is_root() or n.is_leaf():
            return False
        s = lset[n]
        v = sup.get(s if ref not in s else allL - s)
        return v is not None and v[0] >= SH and v[1] >= UFB

    checked = mism = 0
    ev = collections.defaultdict(set)
    nc = collections.Counter()
    for lf in t.get_leaves():
        focal = grp[lf.name]
        if focal == FL:
            continue
        other = AM if focal == AK else AK
        cat, part, ov = classify(lf, focal, other, ok, lset, grp, gen, rep)
        checked += 1
        row = tsv.get((fam, lf.name))
        if row is None or row["category"] != cat or row["representative_overlap"] != ov:
            mism += 1
            continue
        if cat.startswith("nested_in_"):
            n = lf
            while n.up is not None:
                n = n.up
                if ok(n) and any(grp[x] != focal for x in lset[n]):
                    break
            key = (focal, cat, "overlap 0" if ov.startswith("0 ") or not ov else "overlap > 0")
            ev[key].add(lset[n])
            nc[key] += 1
    say("%s: %d gut copies recomputed, %d disagree with the TSV" % (fam, checked, mism))
    for key in sorted(nc):
        say("   %s %s, %s: %d copies at %d distinct nesting nodes" % (key[0], key[1], key[2], nc[key], len(ev[key])))
open(OUT, "w").write("\n".join(lines) + "\n")
print("")
print("written " + OUT)
