#!/usr/bin/env python3
# CAZy-family Count runs (paired runA/runB, outgroup breadth narrow/broad) rerun with presence filtered at dbCAN E <= 1e-10 and coverage >= 0.30 (genome-matched); original tables reproduced first; supersedes the unfiltered CAZy tables of repo 162 and 163
# Source: scripts/rerun_cazy_count_filtered.py
# Output: results/count_cazy_filtered/comparison.txt
# Rerun the four CAZy-family Count runs (paired runA/runB on the UBA4581-rooted trees; outgroup
# breadth narrow/broad on the Rubritalea-rooted trees) with presence filtered as in the rest of
# the paper: dbCAN E <= 1e-10 and coverage >= 0.30, dbCAN files matched to representatives by
# protein ID and length. Presence is read from results/cazy_genetrees/<family>.tips.tsv
# (extract_cazy_domains.py, repo 220). Trees, Count.jar and settings are the originals
# (AsymmetricWagner, -gain 1).
# Guards: the only presence change allowed is GH33 in Roseibacillus_rep1_of5 (1 -> 0); the original
# tables are rerun first and must reproduce the original Wagner output.
# Writes results/count_cazy_filtered/<run>.table, .wagner.txt, .err, <run>.repro.wagner.txt and
# comparison.txt (old versus new gain nodes and changed node states per family).
import os, sys, csv, shutil, subprocess
from ete3 import Tree
B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
JAR = B + "/tools/Count/Count.jar"
GT = B + "/results/cazy_genetrees"
P = B + "/results/count_paired"
O = B + "/results/count_outgroup_breadth"
W = B + "/results/count_cazy_filtered"
IN = B + "/results/pangenome/orthofinder_in"
FAMS = ["GH16_3", "GH20", "GH29", "GH33", "GH35", "GH95"]
EXPECT = {("GH33", "Roseibacillus_rep1_of5")}
RUNS = [("runA", P + "/runA.tre", P + "/runA.cazy.table", P + "/runA.cazy.wagner.txt", P + "/runA.namemap.tsv"),
        ("runB", P + "/runB.tre", P + "/runB.cazy.table", P + "/runB.cazy.wagner.txt", P + "/runB.namemap.tsv"),
        ("narrow", O + "/narrow.tre", O + "/narrow.table", O + "/narrow.wagner.txt", None),
        ("broad", O + "/broad.tre", O + "/broad.table", O + "/broad.wagner.txt", None)]
lines = []


def say(s=""):
    print(s)
    lines.append(s)


def die(m):
    print("REFUSED: " + m)
    print("Nothing was written.")
    sys.exit(1)


def count(tre, tab, out, err):
    with open(out, "w") as fo, open(err, "w") as fe:
        subprocess.run(["java", "-Xmx4g", "-cp", JAR,
                        "ca.umontreal.iro.evolution.genecontent.AsymmetricWagner", "-gain", "1", tre, tab],
                       stdout=fo, stderr=fe, check=True)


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
    return d


def gains(v, t):
    rt = t.get_tree_root()
    if rt.name and v.get(rt.name, 0) > 0:
        return ["ROOT"]
    return [n.name for n in t.traverse("preorder") if not n.is_root()
            and v.get(n.name, 0) > 0 and v.get(n.up.name, 0) == 0]


# inputs
for tag, tre, tab, wag, nm in RUNS:
    for p in (tre, tab, wag) + ((nm,) if nm else ()):
        if not os.path.exists(p):
            die("missing " + p)
if not os.path.exists(JAR):
    die("missing " + JAR)
if shutil.which("java") is None:
    die("java not on PATH (load the Java module used for the original Count runs, then rerun)")
pres = {}
for f in FAMS:
    p = "%s/%s.tips.tsv" % (GT, f)
    if not os.path.exists(p):
        die("missing " + p)
    pres[f] = set(r["representative"] for r in csv.DictReader(open(p), delimiter="\t"))
reps = sorted(x[:-4] for x in os.listdir(IN) if x.endswith(".faa"))
inv = {}
for r in reps:
    inv.setdefault(r.replace("_", "").replace("-", "").replace(".", ""), []).append(r)
if any(len(v) > 1 for v in inv.values()):
    die("two representatives share a safe name")

# filtered tables
diffs, newtab = set(), {}
for tag, tre, tab, wag, nm in RUNS:
    rows = [l.rstrip("\n").split("\t") for l in open(tab) if l.strip()]
    hdr = rows[0]
    if nm:
        mp = dict(l.rstrip("\n").split("\t")[:2] for l in open(nm) if l.strip())
    else:
        mp = {s: v[0] for s, v in inv.items()}
    miss = [s for s in hdr[1:] if s not in mp]
    if miss:
        die("%s: table columns without a representative: %s" % (tag, miss[:5]))
    if sorted(r[0] for r in rows[1:]) != sorted(FAMS):
        die("%s: family rows differ from the six families" % tag)
    out, ch = [hdr], []
    for r in rows[1:]:
        f, new = r[0], [r[0]]
        for s, v in zip(hdr[1:], r[1:]):
            nv = "1" if mp[s] in pres[f] else "0"
            if nv != v.strip():
                diffs.add((f, mp[s]))
                ch.append("%s %s %s->%s" % (f, mp[s], v.strip(), nv))
            new.append(nv)
        out.append(new)
    newtab[tag] = out
    say("%-6s %d taxa; cells changed by the filter: %s" % (tag, len(hdr) - 1, "; ".join(ch) or "none"))
if diffs != EXPECT:
    die("presence changes %s, expected only %s" % (sorted(diffs), sorted(EXPECT)))

# reproduce, then rerun
os.makedirs(W, exist_ok=True)
for tag, tre, tab, wag, nm in RUNS:
    rp = "%s/%s.repro.wagner.txt" % (W, tag)
    count(tre, tab, rp, "%s/%s.repro.err" % (W, tag))
    same = read_w(rp) == read_w(wag)
    say("%-6s original table rerun reproduces the original Wagner output: %s" % (tag, "yes" if same else "NO"))
    if not same:
        die("%s: Count call does not reproduce the original run; not comparing" % tag)
    tb = "%s/%s.table" % (W, tag)
    open(tb, "w").write("\n".join("\t".join(r) for r in newtab[tag]) + "\n")
    count(tre, tb, "%s/%s.wagner.txt" % (W, tag), "%s/%s.err" % (W, tag))

# compare
say("")
say("Gain nodes per family, original (unfiltered) versus filtered. Changed node states listed.")
for tag, tre, tab, wag, nm in RUNS:
    t = Tree(tre, format=1)
    old, new = read_w(wag), read_w("%s/%s.wagner.txt" % (W, tag))
    say("")
    say(tag)
    for f in FAMS:
        go, gn = gains(old[f], t), gains(new[f], t)
        chg = sorted(k for k in set(old[f]) | set(new[f]) if old[f].get(k, 0) != new[f].get(k, 0))
        foc = " ".join("%s %d->%d" % (k, old[f].get(k, 0), new[f].get(k, 0))
                       for k in ("SharedGutAncestor", "AkkermansiaStem") if k in old[f] or k in new[f])
        say("  %-7s %-9s old gains %-40s new gains %-40s %s" % (
            f, "CHANGED" if go != gn else "same", ",".join(go)[:40], ",".join(gn)[:40], foc))
        if chg:
            say("          node states changed: %s" % ", ".join(chg[:15]) + (" ..." if len(chg) > 15 else ""))
open(W + "/comparison.txt", "w").write("\n".join(lines) + "\n")
print("")
print("written %s (tables, wagner outputs, comparison.txt)" % W)
