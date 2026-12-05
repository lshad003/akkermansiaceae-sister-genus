#!/usr/bin/env python3
# Table S17: the 277 amplicon samples with Amphibiicola-matching variants, host and collection metadata, genome-animal flag
# Source: scripts/build_table_s17.py
# Output: results/tables_final/TableS17_amplicon_positive_samples.tsv
# Table S17: the 277 herptile amplicon samples with Amphibiicola-matching variants, with host,
# collection metadata (no GPS), read counts, relative abundance, and a flag for the 20 animals
# that also contributed Amphibiicola genomes (Table S3, dataset "This study").
# Source: results/rurik_16s/per_sample_abundance.tsv, data/251027_16S_metadata_final.xlsx,
#         repo tables/TableS3_host_metadata.tsv
# Output: results/tables_final/TableS17_amplicon_positive_samples.tsv (copied to repo tables/)
import os, sys, csv, shutil, time
import pandas as pd

C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
PSA = C + "/results/rurik_16s/per_sample_abundance.tsv"
XLSX = C + "/data/251027_16S_metadata_final.xlsx"
S3 = R + "/tables/TableS3_host_metadata.tsv"
OUT = C + "/results/tables_final/TableS17_amplicon_positive_samples.tsv"
REPO = R + "/tables/TableS17_amplicon_positive_samples.tsv"
BAK = C + "/results/repo_build"
STAMP = time.strftime("%Y%m%d_%H%M%S")

EXPECT_POS = {"Caudata": 168, "Anura": 62, "Squamata": 44, "Testudines": 3}
EXPECT_TAXA = 86
EXPECT_GENOME_ANIMALS = 20
EXPECT_GENOME_POS = 19
ORDER = ["Caudata", "Anura", "Squamata", "Testudines"]


def die(msg):
    print("REFUSED: " + msg)
    print("Nothing was written.")
    sys.exit(1)


for p in (PSA, XLSX, S3, os.path.dirname(OUT), os.path.dirname(REPO)):
    if not os.path.exists(p):
        die("missing " + p)
others = [f for f in os.listdir(R + "/tables")
          if f.startswith("TableS17") and f != os.path.basename(REPO)]
if others:
    die("repo tables/ already has a different Table S17: %s" % others)

rows = list(csv.DictReader(open(PSA), delimiter="\t"))
pos = [r for r in rows if float(r["genus_reads"] or 0) > 0]
counts = {o: sum(1 for r in pos if r["host_order"] == o) for o in EXPECT_POS}
if counts != EXPECT_POS or len(pos) != sum(EXPECT_POS.values()):
    die("positives by order %s, total %d; expected %s" % (counts, len(pos), EXPECT_POS))
taxa = set(r["host_species"].strip() for r in pos)
if len(taxa) != EXPECT_TAXA:
    die("%d distinct host taxa among positives, expected %d" % (len(taxa), EXPECT_TAXA))

s3 = list(csv.DictReader(open(S3), delimiter="\t"))
gen_animals = set(r["animal_id"] for r in s3 if r["dataset"] == "This study")
if len(gen_animals) != EXPECT_GENOME_ANIMALS:
    die("%d 'This study' animals in Table S3, expected %d" % (len(gen_animals), EXPECT_GENOME_ANIMALS))

df = pd.read_excel(XLSX)
for col in ("sample_name", "animal_number", "Family", "sample_type", "state", "county",
            "ecoregion_III", "collection_date"):
    if col not in df.columns:
        die("xlsx has no column " + col)
df = df.fillna("")
meta = {}
dups = set()
for _, m in df.iterrows():
    k = str(m["sample_name"]).strip()
    if k in meta:
        dups.add(k)
    meta[k] = m
missing = [r["sample"] for r in pos if r["sample"] not in meta]
dupl = [r["sample"] for r in pos if r["sample"] in dups]
if missing or dupl:
    die("positives not matched once in the xlsx: missing %s, duplicated %s" % (missing[:10], dupl[:10]))


def txt(v):
    s = str(v).strip()
    if s.lower() in ("nan", "nat", "none") or (s and set(s) == {"#"}):
        return ""
    return s


out = []
for r in pos:
    m = meta[r["sample"]]
    animal = txt(m["animal_number"])
    out.append({
        "sample": r["sample"],
        "host_order": r["host_order"],
        "host_family": txt(m["Family"]),
        "host_taxon": r["host_species"].strip(),
        "wild_or_captive": r["env"],
        "sample_type": txt(m["sample_type"]),
        "state": txt(m["state"]),
        "county": txt(m["county"]),
        "ecoregion_III": txt(m["ecoregion_III"]),
        "collection_date": txt(m["collection_date"])[:10],
        "read_depth": r["depth"],
        "Amphibiicola_reads": r["genus_reads"],
        "relative_abundance_percent": "%.3f" % float(r["percent"]),
        "genome_animal": "yes" if animal in gen_animals else "no",
    })

n_gen = sum(1 for x in out if x["genome_animal"] == "yes")
if n_gen != EXPECT_GENOME_POS:
    die("%d positive samples flagged as genome animals, expected %d" % (n_gen, EXPECT_GENOME_POS))

out.sort(key=lambda x: (ORDER.index(x["host_order"]), -float(x["relative_abundance_percent"]), x["sample"]))
cols = list(out[0].keys())
text = "\t".join(cols) + "\n" + "".join("\t".join(x[c] for c in cols) + "\n" for x in out)

if os.path.exists(REPO) and open(REPO).read() == text:
    print("Repo Table S17 already current. No change.")
    sys.exit(0)
open(OUT, "w").write(text)
print("wrote %s (%d rows)" % (OUT, len(out)))
if os.path.exists(REPO):
    b = BAK + "/bak_" + STAMP + "_" + os.path.basename(REPO)
    shutil.copy2(REPO, b)
    print("backup " + b)
shutil.copy2(OUT, REPO)
print("copied -> " + REPO)
print("positives by order: %s" % counts)
print("host taxa: %d   genome-animal samples: %d" % (len(taxa), n_gen))
print("rows missing state: %d   missing county: %d   missing ecoregion_III: %d   missing date: %d" % (
    sum(1 for x in out if not x["state"]), sum(1 for x in out if not x["county"]),
    sum(1 for x in out if not x["ecoregion_III"]), sum(1 for x in out if not x["collection_date"])))
print("columns: " + " | ".join(cols))
