#!/usr/bin/env python3
# 16S section follow-up: host-taxon count against host_summary.txt, STP248 genome animal in the amplicon set
# Source: scripts/check_16s_section2.py
# Output: results/ms_checks/check_16s_section2.txt
# Follow-up checks for the 16S section: 86 vs 87 host species among positives, and whether the
# non-UHM genome animal(s) in Table S3 are in the amplicon set.
import csv, re
import pandas as pd

C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
PSA = C + "/results/rurik_16s/per_sample_abundance.tsv"
HS = C + "/results/rurik_16s/host_summary.txt"
S3 = R + "/tables/TableS3_host_metadata.tsv"
XLSX = C + "/data/251027_16S_metadata_final.xlsx"

rows = list(csv.DictReader(open(PSA), delimiter="\t"))
pos = [r for r in rows if float(r["genus_reads"] or 0) > 0]
sp = [r["host_species"].strip() for r in pos]
print("== species among %d positives" % len(pos))
print("distinct non-blank: %d   distinct incl. blank: %d   positives with blank species: %d"
      % (len(set(s for s in sp if s)), len(set(sp)), sum(1 for s in sp if not s)))
odd = sorted(set(s for s in sp if len(s.split()) != 2 or re.search(r"\bsp\b|sp\.|nan|NA", s)))
print("odd species names: %s" % (odd if odd else "none"))
print("\n== host_summary.txt lines mentioning species")
for i, l in enumerate(open(HS).read().splitlines(), 1):
    if "species" in l.lower():
        print("  %d: %s" % (i, l))

s3 = list(csv.DictReader(open(S3), delimiter="\t"))
print("\n== Table S3 dataset values: %s" % sorted(set(r["dataset"] for r in s3)))
other = [r for r in s3 if "UHM" not in r["animal_id"] and "ehi" not in r["dataset"].lower()]
print("non-UHM, non-EHI animals: %d" % len(other))
df = pd.read_excel(XLSX)
an = set(df["animal_number"].astype(str))
for r in other:
    a = r["animal_id"]
    m = [x for x in rows if x["sample"].split("-")[0] == a]
    print("  %s  host=%s  dataset=%s  in xlsx animal_number: %s  in per_sample_abundance: %d"
          % (a, r["host_species"], r["dataset"], a in an, len(m)))
    for x in m:
        print("     %s  genus_reads=%s  percent=%s" % (x["sample"], x["genus_reads"], x["percent"]))
