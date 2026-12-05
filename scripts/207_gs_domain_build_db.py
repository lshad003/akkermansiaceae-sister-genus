#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Nitrogen domain search database: the 740 Akkermansiaceae proteomes (346 Akkermansia, 105 Amphibiicola, 289 free-living)
# Source: scripts/gs_domain_build_db.py
# Output: results/gs_domains/genome_groups.tsv
# Concatenate the Akkermansiaceae proteomes (census groups as in scripts/ppp_unified_d3.sh,
# paths from results/ppp_unified/manifest_v2.tsv) into results/gs_domains/akkfam.faa with
# headers prefixed "genome|", and write genome_groups.tsv. Refuses if a proteome is missing
# or the group counts are not candidate 105, Akkermansia 346, free-living 289.
import csv, os, sys
from collections import Counter
C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
MAN = C + "/results/ppp_unified/manifest_v2.tsv"
CEN = C + "/results/gh75_census_v3/gh75_verru_census_per_genome_familyfilled_v3.tsv"
W = C + "/results/gs_domains"
EXPECT = {"candidate": 105, "Akkermansia": 346, "free-living": 289}


def die(msg):
    print("REFUSED: " + msg)
    if os.path.exists(W + "/akkfam.faa.tmp"):
        os.remove(W + "/akkfam.faa.tmp")
    sys.exit(1)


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
rows = []
with open(W + "/akkfam.faa.tmp", "w") as out:
    for line in open(MAN):
        f = line.rstrip("\n").split("\t")
        if len(f) < 2 or f[0].strip() not in grp:
            continue
        b, d = f[0].strip(), f[1].strip()
        p = d + "/" + b + ".faa"
        if not (os.path.exists(p) and os.path.getsize(p) > 0):
            die("missing or empty proteome " + p)
        n = 0
        for l in open(p):
            if l.startswith(">"):
                out.write(">" + b + "|" + l[1:])
                n += 1
            else:
                out.write(l)
        rows.append((b, grp[b], n))
cnt = Counter(g for _, g, _ in rows)
if dict(cnt) != EXPECT:
    die("group counts %s, expected %s" % (dict(cnt), EXPECT))
os.replace(W + "/akkfam.faa.tmp", W + "/akkfam.faa")
with open(W + "/genome_groups.tsv", "w") as fh:
    fh.write("genome\tgroup\tn_proteins\n")
    for b, g, n in rows:
        fh.write("%s\t%s\t%d\n" % (b, g, n))
print("proteomes %s, proteins %d" % (dict(cnt), sum(n for _, _, n in rows)))
