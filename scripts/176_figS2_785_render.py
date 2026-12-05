#!/usr/bin/env python3
# Fig S2 from the 785-tip IQ-TREE tree: one tip per species cluster with unsupported cluster-splitting nodes as polytomies, CAZNVW01 tip, Akkermansia by branch distance numbered as in Fig 2, all free-living genera
# Source: scripts/figS2_785_render.py
# Output: results/figures/figS2_785/FigureS2_placement_785tip.pdf
import os, re, sys, csv, collections

BASE = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
REPO = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
TREE = BASE + "/results/caznvw_tree/iqtree785/tree785.treefile"
TS1  = REPO + "/tables/TableS1_genome_quality.tsv"
OUTD = BASE + "/results/figures/figS2_785"
TYPE_GENOME  = "UHM1073.23039_R.bin.125"
TYPE_CLUSTER = "C288"
CAZ_KEY      = "964576595"
AMPH_WORDS   = ("amphib", "frog", "toad", "salamander", "newt", "caecilian")

LOG = []
def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOG.append(s)

def die(msg):
    print("STOP: " + msg)
    sys.exit(1)

for p in (TREE, TS1):
    if not os.path.exists(p):
        die("missing " + p)

try:
    from ete3 import Tree
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
except ImportError as e:
    die("import failed in this python: %s" % e)
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42

if os.path.exists(OUTD + "/FigureS2_placement_785tip.pdf"):
    say("NOTE: overwriting previous output in", OUTD)
os.makedirs(OUTD, exist_ok=True)

# ---------------------------------------------------------------- tree
t = Tree(open(TREE).read().strip(), format=1)

def fld(n, i):
    p = n.split("|")
    return p[i] if i < len(p) else ""
def grp(n):
    return fld(n, 0)
def acc(n):
    x = n.split("|")[-1]
    for e in (".fa", ".fna", ".fasta"):
        if x.endswith(e):
            x = x[:-len(e)]
    return x

leaves = t.get_leaves()
NOV = [l.name for l in leaves if grp(l.name) == "NOVEL"]
AKK = [l.name for l in leaves if grp(l.name) == "Akkermansia"]
CZL = [l.name for l in leaves if CAZ_KEY in l.name]
OUTG = [l.name for l in leaves if grp(l.name).startswith("OUTGROUP")]
say("tips:", len(leaves), "| NOVEL:", len(NOV), "| Akkermansia:", len(AKK),
    "| CAZNVW01:", len(CZL), "| outgroup:", len(OUTG))
if len(leaves) != 785 or len(NOV) != 105 or len(AKK) != 187 or len(CZL) != 1 or not OUTG:
    die("tip counts differ from expected 785 / 105 / 187 / 1 / outgroup>0")
CAZ = CZL[0]
say("CAZNVW01 tip:", CAZ)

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
        SUP[canon(n.get_leaf_names())] = (float(m.group(1)), float(m.group(2)))
say("support labels read (SH-aLRT/UFBoot):", len(SUP))
if not SUP:
    die("no SH/UF support labels found in the tree")

# root on the outgroup
t.set_outgroup(t.search_nodes(name=NOV[0])[0])
anc = t.get_common_ancestor(OUTG)
if anc is t:
    die("outgroup is not monophyletic; cannot root on it")
t.set_outgroup(anc)
for n in t.traverse():
    if n.is_leaf():
        continue
    n.name = ""
    if n.is_root():
        continue
    s = SUP.get(canon(n.get_leaf_names()))
    if s:
        n.name = "%g/%g" % s

def sp_of(node):
    m = re.match(r"^([0-9.]+)/([0-9.]+)$", (node.name or "").strip())
    return (float(m.group(1)), float(m.group(2))) if m else None
def sp_txt(node):
    s = sp_of(node)
    return "%g/%g" % s if s else "?"

k1 = t.get_common_ancestor(NOV)
k2 = t.get_common_ancestor(AKK)
k3 = t.get_common_ancestor(NOV + AKK)
say("FULL TREE key nodes (tips, SH-aLRT/UFBoot):")
say("  Amphibiicola MRCA      ", len(k1), sp_txt(k1), "| contains CAZNVW01:", CAZ in k1.get_leaf_names())
say("  Akkermansia MRCA       ", len(k2), sp_txt(k2), "| non-Akkermansia tips inside:",
    len([x for x in k2.get_leaf_names() if grp(x) != "Akkermansia"]))
say("  Amphibiicola+Akkermansia", len(k3), sp_txt(k3))

# ---------------------------------------------------------------- Table S1 clusters
rows = list(csv.DictReader(open(TS1), delimiter="\t"))
for c in ("genome", "species_cluster", "completeness"):
    if c not in rows[0]:
        die("Table S1 lacks column " + c)
S1 = {r["genome"].strip(): r for r in rows}
miss = [n for n in NOV if acc(n) not in S1 or not S1[acc(n)]["species_cluster"].strip()]
if miss:
    die("%d NOVEL tips not matched to a Table S1 species_cluster, e.g. %s" % (len(miss), miss[:3]))
CL = collections.defaultdict(list)
cl_of = {}
for n in NOV:
    c = S1[acc(n)]["species_cluster"].strip()
    CL[c].append(n)
    cl_of[n] = c
if TYPE_GENOME not in S1 or S1[TYPE_GENOME]["species_cluster"].strip() != TYPE_CLUSTER:
    die("type genome %s is not in cluster %s in Table S1" % (TYPE_GENOME, TYPE_CLUSTER))
if not any(acc(n) == TYPE_GENOME for n in NOV):
    die("type genome not found among tree tips")
say("species clusters from Table S1:", len(CL), "|",
    ", ".join("%s %d" % (c, len(m)) for c, m in sorted(CL.items())))

def lab_of(x):
    if x == CAZ:
        return "CAZNVW01"
    if x in cl_of:
        return cl_of[x]
    return grp(x)

def mono(names):
    if len(names) == 1:
        return True, []
    a = t.get_common_ancestor(names)
    ns = set(names)
    return len(a) == len(names), [x for x in a.get_leaf_names() if x not in ns]

say("CLUSTER MONOPHYLY in the 785 tree (collapsing to one tip assumes it):")
nonmono = 0
for c in sorted(CL):
    ok, extra = mono(CL[c])
    if not ok:
        nonmono += 1
        say("  NOT monophyletic:", c, "n=%d" % len(CL[c]), "| intruders:",
            dict(collections.Counter(lab_of(x) for x in extra)))
say("  clusters not monophyletic:", nonmono, "of", len(CL))
OLD = BASE + "/results/novel_akk_tree/iqtree_placement/akk_placement_iqtree.treefile"
if os.path.exists(OLD):
    o = Tree(open(OLD).read().strip(), format=1)
    onov = [l.name for l in o.get_leaves() if grp(l.name) == "NOVEL"]
    oout = [l.name for l in o.get_leaves() if grp(l.name).startswith("OUTGROUP")]
    o.set_outgroup(o.search_nodes(name=onov[0])[0])
    oa = o.get_common_ancestor(oout)
    if oa is not o:
        o.set_outgroup(oa)
    ocl = collections.defaultdict(list)
    for n in onov:
        if acc(n) in S1:
            ocl[S1[acc(n)]["species_cluster"].strip()].append(n)
    obad = [c for c in sorted(ocl) if len(ocl[c]) > 1 and len(o.get_common_ancestor(ocl[c])) != len(ocl[c])]
    say("784 tree (old Fig S2) for comparison: NOVEL tips matched", sum(len(v) for v in ocl.values()),
        "| clusters not monophyletic:", len(obad), obad)

cn = t.search_nodes(name=CAZ)[0]
sis = [x for x in cn.up.get_leaf_names() if x != CAZ]
say("CAZNVW01 sister group: %d tips, support %s, clusters %s, hosts %s" % (
    len(sis), sp_txt(cn.up), dict(collections.Counter(lab_of(x) for x in sis)),
    dict(collections.Counter(fld(x, 2) for x in sis))))

# ---------------------------------------------------------------- collapse
DSN = {"herptile_MAG": "UHM", "EHI_2025": "EHI", "GTDB_r226_rep": "GTDB", "GTDB_r232": "GTDB"}
C_EHI, C_UHM, C_MIX = "#c96a3f", "#4a7ebb", "#7a5ea8"
C_CAZ = "#2e8b57"
C_AKK_AMPH, C_AKK_OTHER = "#d9a441", "#b8b6ac"
C_FREE, C_OUT = "#5c5c5c", "#000000"

def it(s):
    return r"$\it{" + s.replace(" ", r"\ ") + "}$"
def ngen(n):
    return "%d genome%s" % (n, "" if n == 1 else "s")

keep, TIPS = [], []   # TIPS rows: id, category, display, colour, n, representative, members

def pure_parts(names):
    if len(names) == 1:
        return [list(names)]
    ns = set(names)
    parts, done = [], set()
    for nd in t.get_common_ancestor(names).traverse("preorder"):
        if id(nd) in done:
            continue
        lv = nd.get_leaf_names()
        if set(lv) <= ns:
            parts.append(lv)
            for x in nd.traverse():
                done.add(id(x))
    return sorted(parts, key=len, reverse=True)

say("NON-MONOPHYLETIC CLUSTERS are drawn as their largest single-cluster subclades:")
for c in sorted(CL):
    parts = pure_parts(CL[c])
    if len(parts) > 1:
        say("  %s drawn as %d parts" % (c, len(parts)))
    for k, mem in enumerate(parts, 1):
        if len(parts) > 1:
            nd = t.get_common_ancestor(mem) if len(mem) > 1 else t.search_nodes(name=mem[0])[0]
            say("    part %d: %d genomes | own node %s | parent node %s holds %s" % (
                k, len(mem), sp_txt(nd) if len(mem) > 1 else "tip", sp_txt(nd.up),
                dict(collections.Counter(lab_of(x) for x in nd.up.get_leaf_names()))))
        tg = [n for n in mem if acc(n) == TYPE_GENOME]
        rep = tg[0] if tg else sorted(mem, key=lambda n: (-float(S1[acc(n)]["completeness"]), acc(n)))[0]
        ehi = sum(1 for n in mem if acc(n).startswith("EHM"))
        ds = "EHI" if ehi == len(mem) else ("UHM" if ehi == 0 else "mixed")
        col = {"EHI": C_EHI, "UHM": C_UHM, "mixed": C_MIX}[ds]
        part = "" if len(parts) == 1 else " (part %d of %d)" % (k, len(parts))
        if c == TYPE_CLUSTER:
            disp = "%s %s%s, type species, %s" % (it("Amphibiicola occulta"), c, part, ngen(len(mem)))
        else:
            disp = "%s sp. %s%s, %s" % (it("Amphibiicola"), c, part, ngen(len(mem)))
        keep.append(rep)
        TIPS.append(("AMPH_" + c + ("" if len(parts) == 1 else "_p%d" % k), "Amphibiicola_" + ds,
                     disp, col, len(mem), acc(rep), ",".join(sorted(acc(n) for n in mem))))

host = fld(CAZ, 2).replace("_", " ")
cacc = re.sub(r"^(GB|RS)_", "", acc(CAZ))
keep.append(CAZ)
TIPS.append(("CAZNVW01", "CAZNVW01", "CAZNVW01 (%s, %s)" % (cacc, it(host)), C_CAZ, 1, cacc, cacc))

akkset = set(AKK)
def collapse(node, thr):
    groups, done = [], set()
    for nd in node.traverse("preorder"):
        if id(nd) in done:
            continue
        lv = nd.get_leaf_names()
        if not lv or not set(lv) <= akkset:
            continue
        if max(nd.get_distance(l) for l in nd.get_leaves()) <= thr:
            groups.append(lv)
            for x in nd.traverse():
                done.add(id(x))
    return groups
best = None
for thr in [x / 2000.0 for x in range(1, 800)]:
    g = collapse(k2, thr)
    if sum(len(x) for x in g) == len(akkset) and 14 <= len(g) <= 24:
        best = (thr, g)
        break
if best is None:
    say("WARNING: no threshold gave 14 to 24 Akkermansia clades; using 0.05")
    best = (0.05, collapse(k2, 0.05))
thr, groups = best
if sum(len(x) for x in groups) != len(akkset):
    die("Akkermansia collapse does not cover all %d tips" % len(akkset))
say("Akkermansia clades:", len(groups), "| max root-to-tip distance threshold", thr)
n_amph = 0
MEM58 = BASE + "/results/delim58/members.tsv"
def _n(x):
    return x.replace("GB_", "").replace("RS_", "").strip()
akk_rep = {_n(r["genome"]): int(r["label"][len("AKK_clade"):])
           for r in csv.DictReader(open(MEM58), delimiter="\t") if r["label"].startswith("AKK_clade")}
numbered = []
for g in groups:
    hit = [akk_rep[_n(acc(x))] for x in g if _n(acc(x)) in akk_rep]
    if len(hit) != 1:
        die("an Akkermansia group of %d genomes holds %d Fig. 1 representatives" % (len(g), len(hit)))
    numbered.append((hit[0], g))
if sorted(i for i, _ in numbered) != list(range(1, len(groups) + 1)):
    die("Fig. 1 Akkermansia numbering does not cover 1 to %d" % len(groups))
say("Akkermansia clade numbers taken from results/delim58/members.tsv, so they match Fig. 1")
for i, g in sorted(numbered, key=lambda x: x[0]):
    hosts = collections.Counter(fld(x, 2) for x in g)
    dss = collections.Counter(DSN.get(fld(x, 1), fld(x, 1)) for x in g)
    amph = any(w in h.lower() for h in hosts for w in AMPH_WORDS)
    n_amph += amph
    htxt = ", ".join("%s %d" % (h.replace("_", " "), n) for h, n in hosts.most_common(2))
    dtxt = ", ".join("%s %d" % (d, n) for d, n in dss.most_common(2))
    disp = "%s clade %02d, n = %d (%s; %s)" % (it("Akkermansia"), i, len(g), htxt, dtxt)
    keep.append(g[0])
    TIPS.append(("AKK_clade%02d" % i, "Akkermansia_amph" if amph else "Akkermansia_other", disp,
                 C_AKK_AMPH if amph else C_AKK_OTHER, len(g), acc(g[0]),
                 ",".join(sorted(acc(x) for x in g))))
    say("  clade %02d n=%d amphibian=%s hosts=%s" % (i, len(g), amph, dict(hosts.most_common(4))))
say("Akkermansia clades containing amphibian-derived genomes:", n_amph)

byg = collections.defaultdict(list)
for l in t.get_leaves():
    if grp(l.name) not in ("NOVEL", "Akkermansia") and l.name != CAZ:
        byg[grp(l.name)].append(l.name)
dropped = []
for g, mem in sorted(byg.items(), key=lambda kv: -len(kv[1])):
    isout = g.startswith("OUTGROUP")
    nm = re.sub(r"^OUTGROUP_?", "", g) if isout else g
    msuf = re.fullmatch(r"([A-Z][a-z]+)_([A-Z]+)", nm)
    nm_d = it(nm) if re.fullmatch(r"[A-Z][a-z]+", nm) else (
        it(msuf.group(1)) + "_" + msuf.group(2) if msuf else nm.replace("_", " "))
    ok, extra = mono(mem)
    if not ok:
        say("  NOT monophyletic:", g, "n=%d" % len(mem), "| intruders:",
            dict(collections.Counter(lab_of(x) for x in extra)))
    keep.append(mem[0])
    tid = re.sub(r"[^A-Za-z0-9_.-]", "", ("OUT_" if isout else "FREE_") + nm)
    TIPS.append((tid, "outgroup" if isout else "free_living",
                 "%s, %s" % (nm_d, ngen(len(mem))), C_OUT if isout else C_FREE, len(mem),
                 acc(mem[0]), ",".join(sorted(acc(x) for x in mem))))
say("other groups kept:", sum(1 for r in TIPS if r[1] in ("outgroup", "free_living")),
    "| dropped:", len(dropped), dropped)

ids = [r[0] for r in TIPS]
if len(set(ids)) != len(ids) or len(set(keep)) != len(keep):
    die("duplicate tip ids or representatives")
rep2id = dict(zip(keep, ids))
t.prune(keep, preserve_branch_length=True)
for l in t.get_leaves():
    l.name = rep2id[l.name]
say("collapsed tips:", len(t), "| genomes represented:", sum(r[4] for r in TIPS))

# collapse unsupported nodes that split a species cluster (SH-aLRT >= 80 and UFBoot >= 95 required)
say("UNSUPPORTED NODES SPLITTING A SPECIES CLUSTER, drawn as polytomies:")
ncoll = 0
for c in sorted(CL):
    pids = [x for x in ids if x.startswith("AMPH_" + c + "_p")]
    if len(pids) < 2:
        continue
    M = t.get_common_ancestor(pids)
    pset = set(pids)
    for nd in list(M.traverse("postorder")):
        if nd is M or nd.is_leaf():
            continue
        lv = set(nd.get_leaf_names())
        s = sp_of(nd)
        if lv & pset and lv - pset and not (s and s[0] >= 80 and s[1] >= 95):
            say("  %s: collapsed node %s holding %s" % (c, sp_txt(nd), sorted(lv)))
            nd.delete(prevent_nondicotomic=False, preserve_branch_length=True)
            ncoll += 1
    say("  %s: smallest clade holding all parts %s, now %d children: %s" % (
        c, sp_txt(M), len(M.children), sorted(M.get_leaf_names())))
say("  nodes collapsed:", ncoll)

nwk = OUTD + "/figS2_785_collapsed.nwk"
t.write(outfile=nwk, format=1)
with open(OUTD + "/figS2_785_tips.tsv", "w") as fh:
    fh.write("tip_id\tcategory\tdisplay\tcolour\tn_genomes\trepresentative\tmembers\n")
    for r in TIPS:
        fh.write("\t".join(str(x) for x in r) + "\n")

# ---------------------------------------------------------------- draw
D = {r[0]: r for r in TIPS}
t.ladderize()
lv = t.get_leaves()
for i, l in enumerate(lv):
    l.y = i
for nd in t.traverse("postorder"):
    if not nd.is_leaf():
        nd.y = sum(c.y for c in nd.children) / float(len(nd.children))
t.x = 0.0
for nd in t.traverse("preorder"):
    if nd.up is not None:
        nd.x = nd.up.x + (nd.dist or 0.0)
xmax = max(nd.x for nd in t.traverse())

amph_tips = [l.name for l in lv if l.name.startswith("AMPH_") or l.name == "CAZNVW01"]
akk_tips = [l.name for l in lv if l.name.startswith("AKK_")]
key = [(it("Amphibiicola"), t.get_common_ancestor(amph_tips)),
       (it("Akkermansia"), t.get_common_ancestor(akk_tips)),
       ("shared ancestor", t.get_common_ancestor(amph_tips + akk_tips))]
say("COLLAPSED TREE key nodes:", "; ".join("%s %s" % (k.replace("$\\it{", "").replace("}$", ""),
    sp_txt(v)) for k, v in key))

fig, ax = plt.subplots(figsize=(12, max(8.0, 0.21 * len(lv) + 2.0)))
for nd in t.traverse():
    if nd.up is not None:
        ax.plot([nd.up.x, nd.x], [nd.y, nd.y], color="#333333", lw=0.9, zorder=1)
    if not nd.is_leaf():
        ys = [c.y for c in nd.children]
        ax.plot([nd.x, nd.x], [min(ys), max(ys)], color="#333333", lw=0.9, zorder=1)

keyset = {id(v) for _, v in key}
for nd in t.traverse():
    if nd.is_leaf() or nd.up is None or id(nd) in keyset:
        continue
    s = sp_of(nd)
    if s and s[0] >= 80 and s[1] >= 95:
        ax.plot([nd.x], [nd.y], marker="o", ms=3.4, color="#333333", mec="none", zorder=4)

for lab, nd in key:
    ax.plot([nd.x], [nd.y], marker="o", ms=9, color="#ffffff", mec="#b03030", mew=1.9, zorder=5)
    up = nd.up is None or nd.y >= nd.up.y
    ax.annotate("%s\n%s" % (lab, sp_txt(nd)), (nd.x, nd.y), xytext=(-7, 7 if up else -7),
                textcoords="offset points", ha="right", va="bottom" if up else "top",
                fontsize=8.5, color="#b03030", linespacing=1.3, zorder=6)

for l in lv:
    r = D[l.name]
    ax.plot([l.x, xmax * 1.015], [l.y, l.y], color="#d5d5d5", lw=0.5, ls=":", zorder=0)
    ax.text(xmax * 1.03, l.y, r[2], va="center", ha="left", fontsize=7.5, color=r[3])

ybase = -2.0
sc = xmax * 0.2
ax.plot([0, sc], [ybase, ybase], color="#333333", lw=1.5)
ax.text(sc / 2.0, ybase - 0.7, "%.2f substitutions per site" % sc, ha="center", va="top",
        fontsize=8, color="#333333")

LEG = [(C_EHI, "%s, EHI genomes only" % it("Amphibiicola")),
       (C_UHM, "%s, this study only" % it("Amphibiicola")),
       (C_MIX, "%s, both sources" % it("Amphibiicola")),
       (C_CAZ, "GTDB placeholder genus CAZNVW01"),
       (C_AKK_AMPH, "%s, clades with amphibian-derived genomes" % it("Akkermansia")),
       (C_AKK_OTHER, "%s, other clades" % it("Akkermansia")),
       (C_FREE, "free-living genera"),
       (C_OUT, "outgroup")]
handles = [Line2D([], [], color=c, lw=3.2, label=lab) for c, lab in LEG]
handles += [Line2D([], [], marker="o", ls="none", ms=3.4, color="#333333",
                   label="SH-aLRT \u2265 80 and UFBoot \u2265 95"),
            Line2D([], [], marker="o", ls="none", ms=9, color="#ffffff", mec="#b03030",
                   mew=1.9, label="key nodes (SH-aLRT/UFBoot)")]
ax.legend(handles=handles, loc="upper left", fontsize=8, frameon=False,
          bbox_to_anchor=(0.0, -0.035), ncol=2, handlelength=1.6, labelspacing=0.55,
          columnspacing=2.2)
ax.set_xlim(-xmax * 0.03, xmax * 1.60)
ax.set_ylim(ybase - 1.5, len(lv) + 0.5)
ax.axis("off")
fig.subplots_adjust(bottom=0.16)
for ext in ("pdf", "png"):
    out = OUTD + "/FigureS2_placement_785tip." + ext
    plt.savefig(out, dpi=300, bbox_inches="tight")
    say("wrote", out)
say("wrote", nwk)
say("wrote", OUTD + "/figS2_785_tips.tsv")
open(OUTD + "/figS2_785_log.txt", "w").write("\n".join(LOG) + "\n")
print("wrote", OUTD + "/figS2_785_log.txt")
