#!/usr/bin/env python3
# Tables S7 and S15 final: readable group labels (Amphibiicola; Akkermansia and its host groups; free-living Akkermansiaceae); also writes results/tables_final/TableS15_gh16_3_prevalence.tsv
# Source: scripts/format_tables_s7_s15.py
# Output: results/tables_final/TableS7_mucin_pfam.tsv
"""Tables S7 and S15 final: replace internal group labels (candidate, NOVEL, AKK_*, FREE) with
readable ones. Input is the upstream results file named in the manifest whose header matches the
repo copy, never the repo copy itself.
Output: results/tables_final/TableS7_mucin_pfam.tsv, results/tables_final/TableS15_gh16_3_prevalence.tsv"""
import os, re, sys, shutil, datetime

W = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
MAN = W + "/results/repo_build/manifest.psv"
BK = W + "/results/repo_build/backups"
TS = datetime.datetime.now().strftime("%Y-%m-%d_%H%M%S")
TABLES = [("TableS7_mucin_pfam.tsv", ["Table S7", "TableS7", "mucin_pfam", "M60"]),
          ("TableS15_gh16_3_prevalence.tsv", ["Table S15", "TableS15", "gh16_3", "GH16_3"])]
HOST = {"amph": "amphibian-associated", "amphibian": "amphibian-associated",
        "rept": "reptile-associated", "reptile": "reptile-associated",
        "mamm": "mammal-associated", "mammal": "mammal-associated",
        "gtdb": "GTDB reference", "ref": "GTDB reference", "gtdbref": "GTDB reference"}

def die(msg):
    print("REFUSED, nothing written: " + msg)
    sys.exit(1)

def readable(v):
    k = v.strip()
    low = k.lower().replace("-", "_")
    if low in ("candidate", "novel", "amphibiicola"):
        return "Amphibiicola"
    if low in ("free", "free_living", "freeliving", "free_living_akkermansiaceae"):
        return "free-living Akkermansiaceae"
    if low in ("akk", "akkermansia", "akkermansia_all"):
        return "Akkermansia"
    m = re.match(r"^akk(?:ermansia)?_(.+)$", low)
    if m and m.group(1).replace("_", "") in HOST:
        return "Akkermansia, " + HOST[m.group(1).replace("_", "")]
    if m and m.group(1) in HOST:
        return "Akkermansia, " + HOST[m.group(1)]
    return None

if not os.path.exists(MAN):
    die("missing " + MAN)
man = [l for l in open(MAN).read().splitlines() if l.strip()]
plan = []
for name, keys in TABLES:
    repo = R + "/tables/" + name
    if not os.path.exists(repo):
        die("missing repo " + repo)
    rhead = open(repo).readline()
    cands = set()
    for l in man:
        if any(k in l for k in keys):
            for tok in re.split(r"[|;, ]+", l):
                if tok.endswith(".tsv") and os.path.exists(W + "/" + tok) and "tables_final" not in tok:
                    cands.add(W + "/" + tok)
    match = sorted(c for c in cands if open(c).readline() == rhead)
    print("%s: manifest candidates %s; header matches %s" % (name, sorted(cands), match))
    if len(match) != 1:
        die("need exactly one upstream file with the repo header for " + name)
    src = match[0]
    rows = [l.rstrip("\n").split("\t") for l in open(src)]
    hdr = rows[0]
    if "group" not in hdr:
        die("no group column in " + src)
    gi = hdr.index("group")
    out_rows, mapping = [hdr], {}
    for r in rows[1:]:
        new = readable(r[gi])
        if new is None:
            die("unknown group label '%s' in %s; tell Claude" % (r[gi], src))
        mapping[r[gi]] = new
        r = list(r)
        r[gi] = new
        out_rows.append(r)
    plan.append((name, src, repo, out_rows, mapping))

os.makedirs(W + "/results/tables_final", exist_ok=True)
os.makedirs(BK, exist_ok=True)
for name, src, repo, out_rows, mapping in plan:
    out = W + "/results/tables_final/" + name
    with open(out, "w") as fh:
        for r in out_rows:
            fh.write("\t".join(r) + "\n")
    shutil.copy(repo, "%s/%s.bak_%s" % (BK, name, TS))
    shutil.copy(out, repo)
    print("\n%s  (from %s, %d rows)" % (name, src.replace(W + "/", ""), len(out_rows) - 1))
    for k, v in mapping.items():
        print("  %-22s -> %s" % (k, v))
    print("  copied to repo tables/ (old copy backed up)")
    for r in out_rows:
        print("    " + "\t".join(r))
