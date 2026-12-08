#!/usr/bin/env python3
# Read-only check for Fable Prompt 3 (2026-12-07). Writes nothing.
# 1. bac120 785-tip tree: Amphibiicola cluster-level topology, splits for the
#    low-AAI clusters, C294+C296+C300, C287, the 17 other genera, the gut pair.
# 2. Tortoise bins: in the tree? GTDB-Tk summary rows.
# 3. GCF_040616545.1 identity (NCBI datasets API via curl, repo grep).
# 4. CAZNVW01 (GCA_964576595.1) lines in repo tables/docs; tables with AAI columns.
import os, sys, csv, json, time, subprocess

C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
TREE = C + "/results/caznvw_tree/iqtree785/tree785.treefile"
S2 = R + "/tables/TableS2_genome_quality.tsv"
S13 = R + "/tables/TableS13_nitrogen_genes.tsv"
TORT = ["UHM893.23051_R.bin.46", "UHM893.41075_R.bin.111"]
LOW = ["C298", "C286", "C294", "C296", "C300"]

def die(m):
    print("STOP: " + m); sys.exit(1)

for p in (TREE, S2, S13):
    if not os.path.isfile(p):
        die("missing " + p)

def read_tsv(p):
    with open(p) as f:
        r = csv.DictReader(f, delimiter="\t")
        return r.fieldnames, list(r)

h2, s2 = read_tsv(S2)
h13, s13 = read_tsv(S13)
for col, h, p in (("species_cluster", h2, S2), ("genome", h2, S2), ("group", h13, S13), ("genus", h13, S13)):
    if h.count(col) != 1:
        die("column %s found %d times in %s" % (col, h.count(col), p))
cluster = {r["genome"]: r["species_cluster"] for r in s2}
group = {}
for r in s13:
    g = r["group"]
    group[r["genome"]] = "Amphibiicola" if g == "Amphibiicola" else ("Akkermansia" if g == "Akkermansia" else "FL:" + r["genus"])

def norm_keys(x):
    x = x.strip().strip("'\"")
    ks = [x] + [q.strip() for q in x.split("|") if q.strip()][::-1] if "|" in x else [x]
    for pre in ("RS_", "GB_"):
        for k in list(ks):
            if k.startswith(pre):
                ks.append(k[len(pre):])
    for suf in (".fa", ".fna", ".fasta", "_genomic", "_protein", ".faa"):
        for k in list(ks):
            if k.endswith(suf):
                ks.append(k[: -len(suf)])
    return ks

lookup = {}
for g in group:
    for k in norm_keys(g):
        lookup[k] = g

# ---- parse newick (iterative) ----
s = open(TREE).read().strip().rstrip(";")
par, kids, name = [None], [[]], [""]
cur, i, n = 0, 0, len(s)
while i < n:
    c = s[i]
    if c == "(":
        par.append(cur); kids.append([]); name.append(""); kids[cur].append(len(par) - 1); cur = len(par) - 1; i += 1
    elif c == ",":
        p = par[cur]; par.append(p); kids.append([]); name.append(""); kids[p].append(len(par) - 1); cur = len(par) - 1; i += 1
    elif c == ")":
        cur = par[cur]; i += 1
    elif c == ":":
        j = i + 1
        while j < n and s[j] not in ",():": j += 1
        i = j
    elif c == "'":
        j = s.index("'", i + 1); name[cur] += s[i + 1:j]; i = j + 1
    else:
        j = i
        while j < n and s[j] not in ",():": j += 1
        name[cur] += s[i:j].strip(); i = j
N = len(par)
tips = [v for v in range(N) if not kids[v]]
print("== tree: %d nodes, %d tips, root children %d" % (N, len(tips), len(kids[0])))

# label each tip with genome id and group
tipgen, tipgrp = {}, {}
unmatched = []
for v in tips:
    g = None
    for k in norm_keys(name[v]):
        if k in lookup:
            g = lookup[k]; break
    if g is None:
        lab = name[v]
        if "964576595" in lab:
            tipgen[v] = lab; tipgrp[v] = "CAZNVW01"
        elif any(t in lab for t in TORT):
            tipgen[v] = lab; tipgrp[v] = "TORTOISE"
        else:
            tipgen[v] = lab; tipgrp[v] = "X"; unmatched.append(lab)
    else:
        tipgen[v] = g; tipgrp[v] = group[g]
from collections import Counter
cnt = Counter(tipgrp.values())
print("tips by group:", dict(sorted(cnt.items())))
print("unmatched (X) tips: %d; first 12: %s" % (len(unmatched), unmatched[:12]))
print("X tips by first label field:", Counter(u.split("|")[0] for u in unmatched).most_common(30))
print("matched tips by first label field and group:", Counter((name[v].split("|")[0], tipgrp[v]) for v in tips if tipgrp[v] != "X").most_common(40))
intree = set(tipgen.values())
miss = Counter("free-living" if group[g].startswith("FL:") else group[g] for g in group if g not in intree)
print("S13 genomes not in tree:", dict(miss))
print("tortoise bins in tree:", [t for t in TORT if any(t in name[v] for v in tips)])

# undirected adjacency with edge labels (label of original child)
adj = {v: [] for v in range(N)}
elab = {}
for v in range(1, N):
    p = par[v]
    adj[v].append(p); adj[p].append(v)
    elab[frozenset((v, p))] = name[v] if kids[v] else ""
bit = {v: 1 << k for k, v in enumerate(tips)}
ALL = (1 << len(tips)) - 1

def orient(root):
    # returns children dict and mask dict for tree rooted at node `root`
    ch = {root: []}; order = [root]; parent = {root: None}; k = 0
    while k < len(order):
        u = order[k]; k += 1
        for w in adj[u]:
            if w != parent[u]:
                parent[w] = u; ch.setdefault(u, []).append(w); ch.setdefault(w, []); order.append(w)
    mask = {}
    for u in reversed(order):
        mask[u] = bit.get(u, 0)
        for w in ch[u]:
            mask[u] |= mask[w]
    return ch, mask, parent

ch0, mask0, par0 = orient(0)
def mask_of(pred):
    m = 0
    for v in tips:
        if pred(v): m |= bit[v]
    return m
def split(m, label):
    if m == 0:
        print("  %-45s EMPTY" % label); return
    for v in range(1, N):
        if mask0[v] == m or mask0[v] == (ALL ^ m):
            print("  %-45s SPLIT  support %s  (%d tips)" % (label, elab[frozenset((v, par0[v]))] or "-", bin(m).count("1"))); return
    print("  %-45s NOT a split (%d tips)" % (label, bin(m).count("1")))

def clus(v):
    return cluster.get(tipgen[v], tipgrp[v])
amph = mask_of(lambda v: tipgrp[v] in ("Amphibiicola", "CAZNVW01"))
akk = mask_of(lambda v: tipgrp[v] == "Akkermansia")
fl = mask_of(lambda v: tipgrp[v].startswith("FL:"))
xx = mask_of(lambda v: tipgrp[v] == "X")
print("\n== splits (unrooted; a split is a clade under any root outside it)")
split(amph, "Amphibiicola + CAZNVW01")
split(mask_of(lambda v: tipgrp[v] == "Amphibiicola"), "Amphibiicola 105 only")
split(akk, "Akkermansia")
split(amph | akk, "gut pair (Amphibiicola + CAZNVW01 + Akkermansia)")
split(fl, "17 other genera (all free-living tips)")
split(xx, "X (unmatched tips, outgroup families?)")
split(fl | amph | akk, "gut pair + 17 other genera")
high = mask_of(lambda v: tipgrp[v] == "CAZNVW01" or (tipgrp[v] == "Amphibiicola" and clus(v) not in LOW))
split(high, "12 high-AAI clusters + CAZNVW01")
split(mask_of(lambda v: tipgrp[v] == "Amphibiicola" and clus(v) in LOW), "5 low-AAI clusters together")
for cl in LOW + ["C287", "C289", "C288"]:
    split(mask_of(lambda v, cl=cl: tipgrp[v] == "Amphibiicola" and clus(v) == cl), cl)
split(mask_of(lambda v: tipgrp[v] == "Amphibiicola" and clus(v) in ("C294", "C296", "C300")), "C294 + C296 + C300")
split(mask_of(lambda v: tipgrp[v] == "Amphibiicola" and clus(v) in ("C287", "C289")), "C287 + C289")
for cl in sorted(set(cluster.values())):
    m = mask_of(lambda v, cl=cl: tipgrp[v] == "Amphibiicola" and clus(v) == cl)
    ok = any(mask0[v] == m or mask0[v] == (ALL ^ m) for v in range(1, N))
    if not ok:
        print("  cluster %s not monophyletic (%d tips)" % (cl, bin(m).count("1")))

# collapsed views
def show(ch, mask, v, key, parent):
    labs = set(key(t) for t in tips if mask[v] & bit[t])
    if len(labs) == 1:
        return "%s[%d]" % (labs.pop(), bin(mask[v]).count("1"))
    sup = elab.get(frozenset((v, parent[v])), "") if parent[v] is not None else ""
    return "(" + ", ".join(show(ch, mask, w, key, parent) for w in ch[v]) + ")" + sup

akk_tip = next((v for v in tips if tipgrp[v] == "Akkermansia"), None)
if akk_tip is None:
    die("no tree tip matched an Akkermansia genome in Table S13")
chA, mA, pA = orient(akk_tip)
node_amph = next((v for v in chA if mA[v] == amph), None)
print("\n== Amphibiicola subtree by species cluster (rooted outside it; support = SH-aLRT/UFBoot)")
print(show(chA, mA, node_amph, lambda t: clus(t) if tipgrp[t] == "Amphibiicola" else tipgrp[t], pA) if node_amph is not None else "Amphibiicola not a clade")

def gkey(t):
    g = tipgrp[t]
    return "Amphibiicola+CAZNVW01" if g in ("Amphibiicola", "CAZNVW01") else g
if xx:
    x_tip = next(v for v in tips if tipgrp[v] == "X")
    chX, mX, pX = orient(x_tip)
    ing = next((v for v in chX if mX[v] == (fl | amph | akk)), None)
    print("\n== rooted on an X tip (%s): ingroup by genus" % name[x_tip])
    print(show(chX, mX, ing, gkey, pX) if ing is not None else "gut pair + 17 genera not a clade; whole tree:\n" + show(chX, mX, x_tip, gkey, pX))
uba = [v for v in tips if tipgrp[v] == "FL:UBA4581"]
if uba:
    chU, mU, pU = orient(uba[0])
    print("\n== rooted on UBA4581 tip (%s, the Count root); everything else, by genus" % name[uba[0]])
    print(show(chU, mU, uba[0], gkey, pU))

# ---- 2. tortoise bins: GTDB-Tk rows ----
print("\n== tortoise bins: repo grep")
def grep_dir(d, pats, maxlines=15, maxmb=50):
    out = 0
    for root, dirs, files in os.walk(d):
        dirs[:] = [x for x in dirs if x not in (".git",)]
        for fn in files:
            p = os.path.join(root, fn)
            try:
                if os.path.getsize(p) > maxmb * 1e6: continue
                with open(p, errors="replace") as f:
                    for ln in f:
                        if any(q in ln for q in pats):
                            print("  %s: %s" % (p.replace(R, "REPO"), ln.rstrip()[:300])); out += 1
                            if out >= maxlines: return
            except (OSError, UnicodeDecodeError):
                pass
grep_dir(R + "/tables", TORT); grep_dir(R + "/docs", TORT)
print("== tortoise bins: GTDB-Tk summary files (time cap 240 s)")
SKIP = {"bins", "proteins", "faa", "prodigal", "dbcan", "OrthoFinder", "WorkingDirectory", "Orthologues", "Gene_Trees",
        "Resolved_Gene_Trees", "Orthogroup_Sequences", "Single_Copy_Orthologue_Sequences", "MultipleSequenceAlignments",
        "tmp", "scratch", ".git", "metabat2", "assembly", "megahit", "reads", "trimmed"}
t0 = time.time(); found = 0
for base in (C + "/results", "/bigdata/stajichlab/lshad003/Fecal/results", C + "/Fecal/results"):
    if not os.path.isdir(base):
        print("  (not a dir: %s)" % base); continue
    for root, dirs, files in os.walk(base):
        dirs[:] = [x for x in dirs if x not in SKIP]
        if time.time() - t0 > 240:
            print("  TIME CAP reached at", root); break
        for fn in files:
            if "summary" in fn and fn.endswith(".tsv"):
                p = os.path.join(root, fn)
                try:
                    with open(p, errors="replace") as f:
                        hdr = f.readline().rstrip("\n")
                        for ln in f:
                            if any(t in ln for t in TORT):
                                if found < 6: print("  FILE " + p + "\n  HDR  " + hdr[:400])
                                print("  ROW  " + ln.rstrip("\n")[:900]); found += 1
                except OSError:
                    pass
print("  rows found: %d" % found)

# ---- 3. GCF_040616545.1 ----
print("\n== GCF_040616545.1")
grep_dir(R + "/tables", ["040616545"], 8); grep_dir(R + "/docs", ["040616545"], 8)
try:
    out = subprocess.run(["curl", "-s", "-m", "40", "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCF_040616545.1/dataset_report"],
                         capture_output=True, text=True).stdout
    rep = json.loads(out).get("reports", [{}])[0]
    o = rep.get("organism", {}); a = rep.get("assembly_info", {}); bs = a.get("biosample", {})
    print("  organism:", o.get("organism_name"), "| strain/isolate:", o.get("infraspecific_names"))
    print("  assembly:", a.get("assembly_name"), "| level:", a.get("assembly_level"), "| type material:", rep.get("type_material"))
    print("  biosample attrs:", [(x.get("name"), x.get("value")) for x in bs.get("attributes", []) if x.get("name") in ("host", "isolation_source", "strain", "isolate", "geo_loc_name")])
except Exception as e:
    print("  NCBI lookup failed:", repr(e)[:200])

# ---- 4. CAZNVW01 and AAI tables ----
print("\n== GCA_964576595.1 lines in repo tables/docs")
grep_dir(R + "/tables", ["964576595"], 12); grep_dir(R + "/docs", ["964576595"], 12)
print("\n== repo tables whose header has AAI")
for fn in sorted(os.listdir(R + "/tables")):
    p = R + "/tables/" + fn
    if os.path.isfile(p) and fn.endswith(".tsv"):
        with open(p, errors="replace") as f:
            hdr = f.readline().rstrip("\n")
        if "AAI" in hdr:
            print("  %s: %s" % (fn, hdr[:250]))
print("\nDONE")
