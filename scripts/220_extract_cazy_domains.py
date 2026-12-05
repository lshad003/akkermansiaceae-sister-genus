#!/usr/bin/env python3
# Gene-tree test step 1: GH16_3, GH20, GH29, GH33, GH35 and GH95 domains from the 60 Count representatives (dbCAN E <= 1e-10, coverage >= 0.30); dbCAN files matched to representatives by protein ID and length; checks the repo 162 presence calls
# Source: scripts/extract_cazy_domains.py
# Output: results/cazy_genetrees/extract_summary.txt
# Gene-tree test, step 1 (v2): extract the domains of six CAZy families (GH16_3, GH20, GH29,
# GH33, GH35, GH95) from the 60 Count representatives, one FASTA per family.
# v2: a dbCAN file is assigned to a representative only when >= 90% of the file's
# (protein ID, protein length) pairs match that representative's proteome, with >= 10 matches.
# Matching on protein ID alone (build_cazy_count_matrix.py, repo 162) picks up other genomes'
# proteins, because contig-based IDs such as k141_42731_1 recur across assemblies.
# Reports, per family, where repo 162's Count table differs from genome-matched presence with
# no filter (ID-collision effect), and where the paper's filter changes presence.
# Tree filter, as in the rest of the paper: E <= 1e-10 and HMM coverage >= 0.30.
# Parser columns: 0 family.hmm, 2 protein, 3 protein length, 4 E-value, 7-8 domain start-end,
# 9 coverage.
# Guards (refuses, writes nothing): 60 proteomes in groups 17/24/19; every representative has a
# matched dbCAN file; retained hits match the FASTA length; coordinates inside the protein;
# unique tip names.
# Writes results/cazy_genetrees/<family>.domains.faa, <family>.tips.tsv, extract_summary.txt
import os, re, sys, collections
B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
IN = B + "/results/pangenome/orthofinder_in"
CT = B + "/results/count_paired/runB.cazy.table"
NM = B + "/results/count_paired/runB.namemap.tsv"
OUT = B + "/results/cazy_genetrees"
FAMS = ["GH16_3", "GH20", "GH29", "GH33", "GH35", "GH95"]
DIRS = [B + "/results/" + d for d in ("dbcan_verru", "dbcan_bact_refs", "dbcan_ehi_amphibian",
        "dbcan_ehi_nonamph", "dbcan_endo_allphyla", "dbcan_flavo_refs", "dbcan_scaffold")]
DIRS += ["/bigdata/stajichlab/lshad003/ruminococcaceae-agent/results/dbcan_allphyla"]
EMAX, CMIN, MATCH, MINK = 1e-10, 0.30, 0.90, 10
lines = []


def say(s=""):
    print(s)
    lines.append(s)


def die(m):
    print("REFUSED: " + m)
    print("Nothing was written.")
    sys.exit(1)


def group(r):
    if r.startswith("NOVEL"):
        return "Amphibiicola"
    if r.startswith("AKK"):
        return "Akkermansia"
    return "free-living"


def genus(r):
    g = group(r)
    return r.split("_rep")[0] if g == "free-living" else g


# 1. proteomes
reps = sorted(f[:-4] for f in os.listdir(IN) if f.endswith(".faa"))
if len(reps) != 60:
    die("expected 60 .faa files in %s, found %d" % (IN, len(reps)))
gc = collections.Counter(group(r) for r in reps)
say("representatives: %d (Amphibiicola %d, Akkermansia %d, free-living %d)"
    % (len(reps), gc["Amphibiicola"], gc["Akkermansia"], gc["free-living"]))
if (gc["Amphibiicola"], gc["Akkermansia"], gc["free-living"]) != (17, 24, 19):
    die("group sizes differ from 17/24/19")
parts = {}
for r in reps:
    pid = None
    for l in open("%s/%s.faa" % (IN, r)):
        l = l.rstrip("\n")
        if l.startswith(">"):
            pid = l[1:].split()[0]
            parts[(r, pid)] = []
        elif pid is not None:
            parts[(r, pid)].append(l.strip())
seq = {k: "".join(v).rstrip("*") for k, v in parts.items()}
idx = collections.defaultdict(list)
for (r, pid), s in seq.items():
    idx[pid].append((r, len(s)))
say("proteins: %d" % len(seq))

# 2. assign dbCAN files to representatives by protein ID and length
files_of = collections.defaultdict(list)
famrows = collections.defaultdict(list)
nfiles, partial = 0, []
for d in DIRS:
    if not os.path.isdir(d):
        say("   missing folder " + d)
        continue
    for fn in os.listdir(d):
        if not fn.endswith(".tsv") or fn.endswith(".cazyme.tsv"):
            continue
        nfiles += 1
        path = os.path.join(d, fn)
        rows = []
        for l in open(path):
            p = l.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            try:
                int(p[3])
            except ValueError:
                continue
            rows.append(p)
        keys = set((p[2], int(p[3])) for p in rows)
        if not keys:
            continue
        c = collections.Counter()
        for pid, ql in keys:
            for r, L in idx.get(pid, ()):
                if ql in (L, L + 1):
                    c[r] += 1
        if not c:
            continue
        r, k = c.most_common(1)[0]
        f = k / len(keys)
        if f >= MATCH and k >= MINK:
            files_of[r].append(path)
            famrows[r] += [p for p in rows if p[0].replace(".hmm", "") in FAMS]
        elif f >= 0.5:
            partial.append("%s -> %s (%.2f of %d)" % (path, r, f, len(keys)))
say("dbCAN files read: %d; matched to a representative: %d"
    % (nfiles, sum(len(v) for v in files_of.values())))
multi = {r: v for r, v in files_of.items() if len(v) > 1}
say("representatives with more than one matched file: %d" % len(multi))
for r, v in sorted(multi.items()):
    say("   %s: %s" % (r, ", ".join(v)))
if partial:
    say("files matching a representative at 50 to 90%% (not used): %d" % len(partial))
    for x in partial[:10]:
        say("   " + x)
nofile = [r for r in reps if r not in files_of]
if nofile:
    die("%d representatives have no matched dbCAN file: %s" % (len(nofile), nofile))

# 3. presence without filter, and filtered domains
raw = collections.defaultdict(set)
hits = collections.defaultdict(list)
unmatched = 0
for r, rows in famrows.items():
    for p in rows:
        fam, pid, ql = p[0].replace(".hmm", ""), p[2], int(p[3])
        if (r, pid) not in seq or ql not in (len(seq[(r, pid)]), len(seq[(r, pid)]) + 1):
            unmatched += 1
            continue
        raw[fam].add(r)
        ev, cov = float(p[4]), float(p[9])
        if ev > EMAX or cov < CMIN:
            continue
        hits[(fam, r, pid)].append((ev, int(p[7]), int(p[8]), cov))
say("family rows in matched files that do not match the representative's proteome (skipped): %d" % unmatched)
dom = collections.defaultdict(list)
badco = []
for (fam, r, pid), hs in hits.items():
    L = len(seq[(r, pid)])
    kept = []
    for ev, s, e, cov in sorted(hs):
        if not (1 <= s < e <= L):
            badco.append("%s %s %s %d-%d of %d" % (fam, r, pid, s, e, L))
            continue
        if any(min(e, e2) - max(s, s2) + 1 > 0.5 * min(e - s + 1, e2 - s2 + 1)
               for _, s2, e2, _ in kept):
            continue
        kept.append((ev, s, e, cov))
    for ev, s, e, cov in sorted(kept, key=lambda x: x[1]):
        dom[fam].append((r, pid, s, e, ev, cov))
if badco:
    die("%d hits with coordinates outside the protein, e.g. %s" % (len(badco), badco[:3]))

# 4. compare with repo 162's Count table
safe = dict(l.rstrip("\n").split("\t")[:2] for l in open(NM) if l.strip())
trows = [l.rstrip("\n").split("\t") for l in open(CT) if l.strip()]
table = {}
for row in trows[1:]:
    for s, v in zip(trows[0][1:], row[1:]):
        table[(row[0], safe[s])] = int(v)
if set(o for _, o in table) != set(reps):
    die("Count table representatives differ from the 60 proteomes")

# 5. tip names
tips_all = []
for fam in FAMS:
    n = collections.Counter()
    for r, pid, s, e, ev, cov in dom[fam]:
        n[r] += 1
        tips_all.append("%s|%s__%d" % (fam, re.sub(r"[^A-Za-z0-9_]", "", r), n[r]))
if len(tips_all) != len(set(tips_all)):
    die("tip names are not unique")

# 6. report and write
os.makedirs(OUT, exist_ok=True)
say("")
say("Presence per family. count162 = repo 162 Count table; matched = genome-matched, no filter;")
say("filtered = genome-matched, E <= 1e-10 and coverage >= 0.30 (used for the trees).")
for fam in FAMS:
    have = set(x[0] for x in dom[fam])
    for lab, S in (("count162", set(r for r in reps if table[(fam, r)])), ("matched", raw[fam]), ("filtered", have)):
        b = collections.Counter(group(r) for r in S)
        say("%-7s %-9s Amphibiicola %2d/17  Akkermansia %2d/24  free-living %2d/19"
            % (fam, lab, b["Amphibiicola"], b["Akkermansia"], b["free-living"]))
    cp = collections.Counter(x[0] for x in dom[fam])
    say("        domains %d, max copies per representative %d, coverage < 0.5: %d"
        % (len(dom[fam]), max(cp.values()) if cp else 0, sum(1 for x in dom[fam] if x[5] < 0.5)))
    for r in reps:
        if bool(table[(fam, r)]) != (r in raw[fam]):
            say("        ID-COLLISION %s: count162 %d, matched %d" % (r, table[(fam, r)], int(r in raw[fam])))
    for r in reps:
        if (r in raw[fam]) != (r in have):
            say("        FILTER %s: matched %d, filtered %d" % (r, int(r in raw[fam]), int(r in have)))
    n = collections.Counter()
    fa_p, tp_p = "%s/%s.domains.faa" % (OUT, fam), "%s/%s.tips.tsv" % (OUT, fam)
    with open(fa_p + ".tmp", "w") as fa, open(tp_p + ".tmp", "w") as tp:
        tp.write("tip\trepresentative\tgroup\tgenus\tprotein\tstart\tend\tevalue\tcoverage\n")
        for r, pid, s, e, ev, cov in dom[fam]:
            n[r] += 1
            tip = "%s__%d" % (re.sub(r"[^A-Za-z0-9_]", "", r), n[r])
            fa.write(">%s\n%s\n" % (tip, seq[(r, pid)][s - 1:e]))
            tp.write("\t".join(map(str, [tip, r, group(r), genus(r), pid, s, e, ev, cov])) + "\n")
    os.replace(fa_p + ".tmp", fa_p)
    os.replace(tp_p + ".tmp", tp_p)
open(OUT + "/extract_summary.txt", "w").write("\n".join(lines) + "\n")
print("")
print("written %s (6 FASTA, 6 tip tables, extract_summary.txt)" % OUT)
