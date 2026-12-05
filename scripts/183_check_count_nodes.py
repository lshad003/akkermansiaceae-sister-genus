#!/usr/bin/env python3
# Count checks: Wagner parsimony node states and branch gains and losses for the paired runs with and without Amphibiicola, and placement of six mucin-associated CAZy families under both outgroup sets
# Source: scripts/check_count_nodes.py
# Output: results/ms_checks/count_checks.txt
"""Read-only check of the paired Count (AsymmetricWagner) runs.
Reports focal-node states, branch gains and losses, and CAZy family placements.
Output: results/ms_checks/count_checks.txt"""
import os
import sys

R = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
P = R + "/results/count_paired"
O = R + "/results/count_outgroup_breadth"
OUT = R + "/results/ms_checks/count_checks.txt"

RUNS = [
    ("runA_orthogroups", P + "/runA.tre", P + "/runA.wagner.txt", P + "/runA.table", False),
    ("runB_orthogroups", P + "/runB.tre", P + "/runB.wagner.txt", P + "/runB.table", False),
    ("runA_cazy", P + "/runA.tre", P + "/runA.cazy.wagner.txt", P + "/runA.cazy.table", True),
    ("runB_cazy", P + "/runB.tre", P + "/runB.cazy.wagner.txt", P + "/runB.cazy.table", True),
    ("narrow_cazy", O + "/narrow.tre", O + "/narrow.wagner.txt", O + "/narrow.table", True),
    ("broad_cazy", O + "/broad.tre", O + "/broad.wagner.txt", O + "/broad.table", True),
]

lines = []
def say(s=""):
    print(s)
    lines.append(s)

missing = [p for r in RUNS for p in r[1:4] if not os.path.isfile(p)]
if missing:
    print("REFUSED: missing files:")
    for m in missing:
        print("  " + m)
    sys.exit(1)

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

def read_wagner(path):
    header = None
    rows = {}
    meta = []
    with open(path) as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if line.startswith("#| Arguments") or line.startswith("#| Gain penalty"):
                meta.append(line)
            if not line.startswith("# FAMILY"):
                continue
            f = line.split("\t")
            if header is None:
                header = f[2:]
                continue
            if len(f) - 2 != len(header):
                raise ValueError("%s: row %s has %d values, header %d" % (path, f[1], len(f) - 2, len(header)))
            rows[f[1]] = dict(zip(header, [float(x) for x in f[2:]]))
    if header is None:
        raise ValueError("no FAMILY header in " + path)
    return header, rows, meta

def table_info(path):
    n = 0
    mx = 0.0
    with open(path) as fh:
        ncol = len(fh.readline().rstrip("\n").split("\t"))
        for line in fh:
            n += 1
            for x in line.rstrip("\n").split("\t")[1:]:
                try:
                    v = float(x)
                except ValueError:
                    continue
                if v > mx:
                    mx = v
    return n, ncol - 1, mx

for label, tre, wag, tab, is_cazy in RUNS:
    say("=" * 72)
    say(label)
    with open(tre) as fh:
        parent, root = parse_newick(fh.read())
    children = {}
    for c, p in parent.items():
        children.setdefault(p, []).append(c)
    header, rows, meta = read_wagner(wag)
    for m in meta:
        say("  " + m)
    n, ntax, mx = table_info(tab)
    say("  input table: %d rows, %d taxon columns, max value %g" % (n, ntax, mx))
    say("  wagner rows: %d   root: %s" % (len(rows), root))
    absent = [x for x in list(parent) + [root] if x not in header]
    if absent:
        say("  WARNING tree nodes not in wagner header: " + ", ".join(absent[:10]))
    stem = "AkkermansiaStem"
    if stem not in parent:
        say("  SKIPPED: AkkermansiaStem not labelled in this tree")
        continue
    focal = [stem]
    sga = "SharedGutAncestor"
    say("  parent of AkkermansiaStem: " + parent[stem])
    if sga in parent:
        sib = [c for c in children.get(sga, []) if c != stem]
        say("  parent of SharedGutAncestor: " + parent[sga])
        say("  other child of SharedGutAncestor (Amphibiicola crown): " + ", ".join(sib))
        focal = [sga] + sib + [stem]
    if not is_cazy:
        for v in focal:
            u = parent[v]
            pres_u = sum(1 for r in rows.values() if r[u] > 0)
            pres_v = sum(1 for r in rows.values() if r[v] > 0)
            g = sum(1 for r in rows.values() if r[v] > 0 and r[u] == 0)
            l = sum(1 for r in rows.values() if r[v] == 0 and r[u] > 0)
            say("  %-18s parent %-18s present_parent %5d  present_node %5d  gains %4d  losses %4d" % (v, u, pres_u, pres_v, g, l))
        def gain_nodes(r):
            gl = [v for v in parent if r.get(v, 0) > 0 and r.get(parent[v], 0) == 0]
            if r.get(root, 0) > 0:
                gl.append(root)
            return gl
        any_stem = sum(1 for r in rows.values() if stem in gain_nodes(r))
        only_stem = sum(1 for r in rows.values() if gain_nodes(r) == [stem])
        say("  orthogroups gained on AkkermansiaStem: %d (any), %d (only gain node)" % (any_stem, only_stem))
    else:
        for fam in sorted(rows):
            r = rows[fam]
            parts = []
            for v in focal:
                u = parent[v]
                tag = "GAIN" if (r[v] > 0 and r[u] == 0) else ("LOSS" if (r[v] == 0 and r[u] > 0) else "-")
                parts.append("%s=%g(par %s=%g)%s" % (v, r[v], u, r[u], tag))
            say("  %-7s %s" % (fam, "  ".join(parts)))

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w") as fh:
    fh.write("\n".join(lines) + "\n")
print("wrote " + OUT)
