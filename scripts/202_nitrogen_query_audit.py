#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Nitrogen search audit: searchable proteomes by group, and per-query length, Swiss-Prot, Pfam and hits by group
# Source: scripts/nitrogen_query_audit.py
# Output: results/ms_checks/nitrogen_query_audit.txt
# Read-only audit of the nitrogen search (scripts/nitrogen_unified.sh, repo 200):
# 1) which manifest proteomes were searchable. The job skips a missing or empty $DIR/$B.faa
#    silently while the report takes denominators from the manifest, so count, by group, the
#    proteomes that exist and are non-empty.
# 2) per query: length, Swiss-Prot best hit, Pfam domains at E <= 1e-5, and genomes with a hit
#    at >=30% identity by group, so fragment queries are visible.
# Writes results/ms_checks/nitrogen_query_audit.txt.
import csv, os, re
from collections import Counter, defaultdict
C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
MAN = C + "/results/ppp_unified/manifest_v2.tsv"
CEN = C + "/results/gh75_census_v3/gh75_verru_census_per_genome_familyfilled_v3.tsv"
W = C + "/results/nitrogen_unified"
NV = C + "/results/novinvenio_full/nf_results/novinvenio_full"
OUT = C + "/results/ms_checks/nitrogen_query_audit.txt"
GROUPS = ("candidate", "Akkermansia", "free-living")
lines = []


def say(s=""):
    print(s)
    lines.append(s)


def norm(x):
    return x.strip().split("::")[-1]


grp = {}
for r in csv.DictReader(open(CEN), delimiter="\t"):
    if r["family"] != "Akkermansiaceae":
        continue
    a = r["accession"]
    if r["genus"] == "Akkermansia":
        grp[a] = "Akkermansia"
    elif not r["genus"].strip() or r["genus"] in ("unknown", "NO_GENUS"):
        if r["host_class"] == "amphibian":
            grp[a] = "candidate"
    else:
        grp[a] = "free-living"
say("census Akkermansiaceae by group: %s" % dict(Counter(grp.values())))

# ---- 1) searchable proteomes ----
inman, ok, bad = Counter(), Counter(), defaultdict(list)
for line in open(MAN):
    f = line.rstrip("\n").split("\t")
    if len(f) < 2 or f[0].strip() not in grp:
        continue
    b, d = f[0].strip(), f[1].strip()
    g = grp[b]
    inman[g] += 1
    p = d + "/" + b + ".faa"
    if os.path.exists(p) and os.path.getsize(p) > 0:
        ok[g] += 1
    else:
        bad[g].append(b)
say("")
say("proteomes: in manifest / searchable (file exists, non-empty)")
for g in GROUPS:
    say("   %-12s %4d / %4d   missing or empty: %d %s"
        % (g, inman[g], ok[g], len(bad[g]), bad[g][:10]))
not_in_man = Counter(v for k, v in grp.items() if k not in set(
    l.split("\t")[0].strip() for l in open(MAN) if l.strip()))
say("census genomes not in the manifest: %s" % (dict(not_in_man) or "none"))

# ---- 2) per query ----
qm = list(csv.DictReader(open(W + "/query_map.tsv"), delimiter="\t"))
sp = {}
for line in open(NV + "/candidates.swissprot.tsv"):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 4:
        try:
            ev = float(f[3])
        except ValueError:
            continue
        q = norm(f[0])
        if q not in sp or ev < sp[q][1]:
            m = re.search(r"\bGN=(\S+)", f[2])
            sp[q] = (m.group(1) if m else "?", ev)
pf = defaultdict(dict)
for line in open(NV + "/candidates.pfam.tblout"):
    if line.startswith("#") or not line.strip():
        continue
    f = line.split(None, 18)
    if len(f) < 5:
        continue
    try:
        ev = float(f[4])
    except ValueError:
        continue
    q = norm(f[0])
    if ev <= 1e-5 and (f[2] not in pf[q] or ev < pf[q][f[2]]):
        pf[q][f[2]] = ev
hits = defaultdict(lambda: defaultdict(set))
for line in open(W + "/nitrogen_hits.tsv"):
    c = line.rstrip("\n").split("\t")
    if len(c) < 7 or float(c[2]) < 30:
        continue
    g = c[1].split("|", 1)[0].split("::")[-1]
    if g in grp:
        hits[c[0]][grp[g]].add(g)
say("")
say("per query, genomes with a hit at >=30% identity")
say("   %-8s %5s  %-18s %-40s %-9s %-9s %-9s"
    % ("query", "aa", "Swiss-Prot", "Pfam E<=1e-5", "cand", "Akk", "free"))
for r in qm:
    u = r["unit_id"]
    s = "%s %.0e" % sp[u] if u in sp else "-"
    p = ",".join(sorted(pf[u], key=pf[u].get)) if pf.get(u) else "-"
    n = hits[r["query"]]
    say("   %-8s %5s  %-18s %-40s %-9s %-9s %-9s"
        % (r["query"], r["length_aa"], s, p[:40],
           *["%d/%d" % (len(n[g]), ok[g]) for g in GROUPS]))
say("")
say("written " + OUT)
open(OUT, "w").write("\n".join(lines) + "\n")
