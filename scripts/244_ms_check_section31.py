#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Read-only checks behind the manuscript Section 3.1 edits (2026-11-16, v2: exact paths).
# 1. Table S1: completeness and contamination by source; are all genomes below 70% from EHI?
# 3. Do the 20 herptile animals that yielded MAGs also appear among the amplicon host samples?
import csv, re, statistics
from collections import Counter, defaultdict
REPO = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
CH3 = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
S1 = REPO + "/tables/TableS1_genome_quality.tsv"
S3 = REPO + "/tables/TableS3_host_metadata.tsv"
PSA = CH3 + "/results/rurik_16s/per_sample_abundance.tsv"
OUT = CH3 + "/results/ms_checks/section31_checks.txt"
log = []
def say(s=""):
    log.append(str(s))
    print(s)
def read_tsv(p):
    with open(p) as f:
        r = csv.DictReader(f, delimiter="\t")
        return r.fieldnames, list(r)
def col(cols, *keys):
    for c in cols:
        if all(k in c.lower() for k in keys):
            return c
    return None
def num(x):
    try:
        return float(x)
    except (ValueError, TypeError):
        return None
def animal(tok):
    m = re.match(r"([A-Za-z]+)0*(\d+)$", tok)
    return m.group(1).upper() + m.group(2) if m else tok.upper()

say("== 1. %s" % S1)
cols, rows = read_tsv(S1)
gid, comp, cont = cols[0], col(cols, "complet"), col(cols, "contam")
say("columns: %s" % cols)
say("rows %d | id %s | completeness %s | contamination %s" % (len(rows), gid, comp, cont))
by = defaultdict(list)
for r in rows:
    by["EHI" if r[gid].startswith("EHM") else "this_study"].append(r)
for src in sorted(by):
    rs = by[src]
    cv = [num(r[comp]) for r in rs if num(r[comp]) is not None]
    tv = [num(r[cont]) for r in rs if cont and num(r[cont]) is not None]
    low = sorted((num(r[comp]), r[gid]) for r in rs if num(r[comp]) is not None and num(r[comp]) < 70)
    tmax = ("%.2f" % max(tv)) if tv else "NA"
    say("%s n=%d | completeness min %.2f median %.2f max %.2f | contamination max %s | below 70: %d %s"
        % (src, len(rs), min(cv), statistics.median(cv), max(cv), tmax, len(low), low))
mim = col(cols, "mimag")
if mim:
    yes = [r[gid] for r in rows if r[mim].strip().lower() in ("yes", "true", "1")]
    say("MIMAG column %s: %s; yes = %s" % (mim, dict(Counter(r[mim] for r in rows)), yes))

say("\n== 3. MAG animals (Table S3, non-EHI rows) in %s" % PSA)
c3, r3 = read_tsv(S3)
mag = {}
for r in r3:
    if r["dataset"] != "EHI_2025":
        mag[animal(r["animal_id"])] = r["animal_id"]
say("MAG animals: %d %s" % (len(mag), sorted(mag.values())))
cols, amp = read_tsv(PSA)
for r in amp:
    r["animal"] = animal(r["sample"].split("-")[0])
shared = sorted(set(mag) & set(r["animal"] for r in amp))
say("amplicon rows %d | MAG animals with amplicon samples: %d" % (len(amp), len(shared)))
for r in amp:
    if r["animal"] in shared:
        say("  %s %s %s %s reads %s percent %s" % (r["animal"], r["sample"], r["host_order"],
            r["host_species"], r["genus_reads"], r["percent"]))
def prev(rs):
    c = defaultdict(lambda: [0, 0])
    for r in rs:
        c[r["host_order"]][1] += 1
        if (num(r["genus_reads"]) or 0) > 0:
            c[r["host_order"]][0] += 1
    return ", ".join("%s %d/%d" % (k, v[0], v[1]) for k, v in sorted(c.items()))
say("prevalence, all host samples: %s" % prev(amp))
say("prevalence, MAG animals removed: %s" % prev([r for r in amp if r["animal"] not in shared]))
open(OUT, "w").write("\n".join(log) + "\n")
say("wrote %s" % OUT)
