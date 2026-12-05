#!/usr/bin/env python3
# 16S section checks: prevalence, medians, maximum and host taxa by order, SILVA labels of the 29 variants, genome-animal overlap
# Source: scripts/check_16s_section.py
# Output: results/ms_checks/check_16s_section.txt
# Checks for the 16S Results section: per-order numbers and the maximum from
# per_sample_abundance.tsv, SILVA labels of the 29 variants, overlap between the animals that
# contributed genomes (Table S3) and the amplicon samples, and the amplicon metadata columns.
import os, re, csv, statistics

C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
PSA = C + "/results/rurik_16s/per_sample_abundance.tsv"
TAX = C + "/results/rurik_16s/taxonomy_check.txt"
S3 = R + "/tables/TableS3_host_metadata.tsv"
XLSX = C + "/data/251027_16S_metadata_final.xlsx"
OUT = C + "/results/ms_checks/check_16s_section.txt"

lines = []


def say(s=""):
    print(s)
    lines.append(s)


for p in (PSA, TAX, S3, XLSX):
    say("%s %s" % ("OK     " if os.path.exists(p) else "MISSING", p))

# ---- 1. per-order numbers and maximum ----
rows = list(csv.DictReader(open(PSA), delimiter="\t"))
hdr = list(rows[0].keys())
say("\n== per_sample_abundance.tsv: %d rows" % len(rows))
say("columns: " + " | ".join(hdr))
ordc = next((h for h in hdr if any(r[h] == "Caudata" for r in rows)), None)
spc = next((h for h in hdr if "species" in h.lower()), None)
if "percent" not in hdr or "genus_reads" not in hdr or ordc is None:
    say("STOP: expected columns percent, genus_reads and an order column")
else:
    pos = [r for r in rows if float(r["genus_reads"] or 0) > 0]
    say("order column: %s   species column: %s" % (ordc, spc))
    say("positive samples (genus_reads > 0): %d" % len(pos))
    for o in sorted(set(r[ordc] for r in rows)):
        n = [r for r in rows if r[ordc] == o]
        p = [float(r["percent"]) for r in n if float(r["genus_reads"] or 0) > 0]
        med = "%.3f" % statistics.median(p) if p else "NA"
        say("  %-12s pos %4d of %4d  (%.1f%%)  median %s  >1%% %d" %
            (o, len(p), len(n), 100.0 * len(p) / len(n), med, sum(1 for x in p if x > 1)))
    if spc:
        say("distinct host species among positives: %d" %
            len(set(r[spc] for r in pos if r[spc].strip())))
    say("top 3 positives by percent:")
    for r in sorted(pos, key=lambda r: -float(r["percent"]))[:3]:
        say("  " + " | ".join("%s=%s" % (k, r[k]) for k in hdr))

# ---- 2. SILVA labels of the 29 variants ----
say("\n== taxonomy_check.txt (first 60 lines)")
for l in open(TAX).read().splitlines()[:60]:
    say("  " + l)

# ---- 3. genome-contributing animals in the amplicon set ----
say("\n== overlap: Table S3 animals vs amplicon samples")
s3 = list(csv.DictReader(open(S3), delimiter="\t"))
say("Table S3 columns: " + " | ".join(s3[0].keys()))
ids = set()
for r in s3:
    for v in r.values():
        ids.update(re.findall(r"UHM\d+", v or ""))
say("UHM animal ids in Table S3: %d" % len(ids))
hit = {}
for r in rows:
    found = set()
    for v in r.values():
        found.update(re.findall(r"UHM\d+", v or ""))
    for a in found & ids:
        hit.setdefault(a, []).append(r)
say("of these, found in per_sample_abundance.tsv: %d" % len(hit))
if "percent" in hdr and ordc:
    for a in sorted(hit):
        for r in hit[a]:
            say("  %s  order=%s  genus_reads=%s  percent=%s" %
                (a, r[ordc], r["genus_reads"], r["percent"]))

# ---- 4. amplicon metadata columns (for a positives table) ----
say("\n== 251027_16S_metadata_final.xlsx columns")
try:
    import pandas as pd
    df = pd.read_excel(XLSX)
    say("%d rows" % len(df))
    for c in df.columns:
        ex = df[c].dropna().astype(str).head(2).tolist()
        say("  %s   e.g. %s" % (c, ex))
except Exception as e:
    say("could not read xlsx: %r" % e)

open(OUT, "w").write("\n".join(lines) + "\n")
print("\nwritten " + OUT)
