#!/usr/bin/env python3
# Table S16: the 42 orthogroups whose only gain without Amphibiicola is on the Akkermansia stem, where that gain falls with Amphibiicola, and agreement under the Rubritalea root
# Source: scripts/build_table_s16.py
# Output: results/tables_final/TableS16_count_single_gain.tsv
"""Build Table S16: the 42 orthogroups whose only Wagner-parsimony gain without Amphibiicola
falls on the Akkermansia stem, and where that gain is placed when Amphibiicola is added.
Source: results/count_paired/single_gain_comparison.tsv (UBA4581 root)
        results/count_rootcheck/single_gain_comparison.tsv (Rubritalea root)
        results/count_paired/runB.tre
Output: results/tables_final/TableS16_count_single_gain.tsv, copied to repo tables/"""
import os
import shutil
import sys
import time

CH3 = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
REPO = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
IN_U = CH3 + "/results/count_paired/single_gain_comparison.tsv"
IN_R = CH3 + "/results/count_rootcheck/single_gain_comparison.tsv"
TRE = CH3 + "/results/count_paired/runB.tre"
OUT = CH3 + "/results/tables_final/TableS16_count_single_gain.tsv"
DEST = REPO + "/tables/TableS16_count_single_gain.tsv"
BK = CH3 + "/results/repo_build/backups"

def die(msg):
    print("REFUSED: " + msg)
    sys.exit(1)

for p in (IN_U, IN_R, TRE):
    if not os.path.isfile(p):
        die("missing " + p)
if not os.path.isdir(REPO + "/tables"):
    die("missing " + REPO + "/tables")

def parse_newick(text):
    s = "".join(text.split()).rstrip(";")
    parent = {}
    anon = [0]
    def read_label(i):
        j = i
        while j < len(s) and s[j] not in ",()":
            j += 1
        return s[i:j].split(":")[0].strip("'"), j
    def node(i):
        kids = []
        if s[i] == "(":
            i += 1
            while True:
                k, i = node(i)
                kids.append(k)
                if s[i] == ",":
                    i += 1
                elif s[i] == ")":
                    i += 1
                    break
                else:
                    raise ValueError("bad newick at %d" % i)
        name, i = read_label(i)
        if not name:
            anon[0] += 1
            name = "_anon%d" % anon[0]
        for k in kids:
            parent[k] = name
        return name, i
    root, _ = node(0)
    return parent, root

with open(TRE) as fh:
    parent, root = parse_newick(fh.read())
children = {}
for c, p in parent.items():
    children.setdefault(p, []).append(c)

def tips_under(n):
    if n not in children:
        return [n]
    out = []
    for c in children[n]:
        out.extend(tips_under(c))
    return out

def group(t):
    if t.startswith("AKK"):
        return "Akkermansia"
    if t.startswith("NOVEL") or t.startswith("CAND"):
        return "Amphibiicola"
    return "free-living"

all_tips = tips_under(root)
gcount = {}
for t in all_tips:
    gcount[group(t)] = gcount.get(group(t), 0) + 1
if gcount != {"Akkermansia": 24, "Amphibiicola": 17, "free-living": 19}:
    die("runB.tre tip groups %s, expected Akkermansia 24, Amphibiicola 17, free-living 19" % gcount)
amph = set(t for t in all_tips if group(t) == "Amphibiicola")

def label(n):
    if n == "AkkermansiaStem":
        return "Akkermansia stem"
    if n == "SharedGutAncestor":
        return "branch to shared gut ancestor"
    if n not in parent and n != root:
        die("gain node %s not in runB.tre" % n)
    tips = tips_under(n)
    if set(tips) == amph:
        return "branch to Amphibiicola common ancestor"
    gs = set(group(t) for t in tips)
    if gs == {"Amphibiicola"}:
        return "within Amphibiicola"
    if gs == {"Akkermansia"}:
        return "within Akkermansia"
    if gs == {"free-living"}:
        return "free-living lineage"
    return "deeper node"

def outcome(nodes):
    if nodes == ["SharedGutAncestor"]:
        return "moved to shared gut ancestor"
    if nodes == ["AkkermansiaStem"]:
        return "remained on Akkermansia stem"
    if "AkkermansiaStem" in nodes:
        return "remained on Akkermansia stem, with additional gains"
    if "SharedGutAncestor" in nodes:
        return "moved to shared gut ancestor, with additional gains"
    return "other"

def read(path):
    rows = {}
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        if hdr[:3] != ["orthogroup", "gain_node_runA", "gain_node_runB"]:
            die("unexpected header in %s: %s" % (path, hdr))
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[1] != "AkkermansiaStem":
                die("%s: %s run A gain is %s, not AkkermansiaStem" % (path, f[0], f[1]))
            rows[f[0]] = f[2].split(",")
    return rows

U = read(IN_U)
RR = read(IN_R)
if len(U) != 42:
    die("expected 42 orthogroups, found %d" % len(U))
if set(U) != set(RR):
    die("orthogroup sets differ between the two roots")

ORDER = ["moved to shared gut ancestor", "remained on Akkermansia stem",
         "remained on Akkermansia stem, with additional gains",
         "moved to shared gut ancestor, with additional gains"]
EXPECT = {ORDER[0]: 17, ORDER[1]: 12, ORDER[2]: 12, ORDER[3]: 1}

out_rows = []
tally = {}
for og in U:
    oc = outcome(U[og])
    tally[oc] = tally.get(oc, 0) + 1
    labs = {}
    for n in U[og]:
        lab = label(n)
        labs[lab] = labs.get(lab, 0) + 1
    gains = "; ".join("%s (%d)" % (k, v) if v > 1 else k for k, v in sorted(labs.items()))
    same = "yes" if outcome(RR[og]) == oc else "no"
    out_rows.append((ORDER.index(oc) if oc in ORDER else 9, og, gains, oc, same))
if tally != EXPECT:
    die("outcome counts %s, expected %s" % (tally, EXPECT))
if any(r[4] != "yes" for r in out_rows):
    die("some outcomes differ under the Rubritalea root")
out_rows.sort()

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w") as fh:
    fh.write("\t".join(["orthogroup", "gain_without_Amphibiicola", "gains_with_Amphibiicola",
                        "outcome", "same_outcome_Rubritalea_root"]) + "\n")
    for _, og, gains, oc, same in out_rows:
        fh.write("\t".join([og, "Akkermansia stem", gains, oc, same]) + "\n")
print("wrote %s (%d rows)" % (OUT, len(out_rows)))
for k in ORDER:
    print("  %-55s %d" % (k, tally[k]))

if os.path.exists(DEST):
    os.makedirs(BK, exist_ok=True)
    b = BK + "/TableS16_count_single_gain.tsv." + time.strftime("%Y%m%d_%H%M%S")
    shutil.copy2(DEST, b)
    print("backed up existing repo copy to " + b)
shutil.copy2(OUT, DEST)
print("copied to " + DEST)
