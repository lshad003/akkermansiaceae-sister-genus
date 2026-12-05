#!/usr/bin/env python3
# Table S3 final: formats the v2 table for publication (NA for missing values, readable dataset and locality labels, n_Amphibiicola_genomes, semicolon separators)
# Source: scripts/format_table_s3.py
# Output: results/tables_final/TableS3_host_metadata.tsv
import os, sys, csv, glob, shutil, datetime

CH3 = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
REPO = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
IN = CH3 + "/results/table_s3_v2/TableS3_host_metadata.tsv"
OUT = CH3 + "/results/tables_final/TableS3_host_metadata.tsv"

def stop(msg):
    print("REFUSED: " + msg)
    sys.exit(1)

if not os.path.exists(IN):
    stop("missing " + IN)
rows = list(csv.DictReader(open(IN), delimiter="\t"))
cols = list(rows[0].keys())
need = ["animal_id", "dataset", "host_animal_type", "n_candidate_genomes", "sample_id", "locality_source"]
miss = [c for c in need if c not in cols]
if miss:
    stop("input lacks columns %s" % miss)
if len(rows) != 66 or len({r["animal_id"] for r in rows}) != 66:
    stop("input is not 66 rows of unique animal_id")

DATASET = {"EHI_2025": "EHI", "herptile_MAG": "This study"}
ANIMAL = {"salamander_caudate": "Salamander", "Salamander": "Salamander", "Frog": "Frog"}
def locality(v):
    if v == "ENA":
        return "ENA sample metadata"
    if v == "16S metadata":
        return "Sampling records (this study)"
    if v.startswith("16S metadata site 'Knoxville Zoo'"):
        return "Sampling records (this study); Knoxville Zoo, location of the zoo"
    return None

out = []
for r in rows:
    r = dict(r)
    if r["dataset"] not in DATASET:
        stop("unexpected dataset value %r" % r["dataset"])
    if r["host_animal_type"] not in ANIMAL:
        stop("unexpected host_animal_type %r" % r["host_animal_type"])
    loc = locality(r["locality_source"])
    if loc is None:
        stop("unexpected locality_source %r for %s" % (r["locality_source"], r["animal_id"]))
    r["dataset"] = DATASET[r["dataset"]]
    r["host_animal_type"] = ANIMAL[r["host_animal_type"]]
    r["locality_source"] = loc
    r["sample_id"] = r["sample_id"].replace("|", ";")
    for k in cols:
        if (r[k] or "").strip() == "":
            r[k] = "NA"
    out.append(r)

newcols = ["n_Amphibiicola_genomes" if c == "n_candidate_genomes" else c for c in cols]
total = sum(int(r["n_candidate_genomes"]) for r in out)
if total != 105:
    stop("genome counts sum to %d, not 105" % total)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w") as fh:
    fh.write("\t".join(newcols) + "\n")
    for r in out:
        fh.write("\t".join(r[c] for c in cols) + "\n")

print("rows:", len(out), "| genomes:", total)
for c in ("dataset", "host_animal_type", "locality_source", "diet"):
    if c in cols:
        vals = {}
        for r in out:
            vals[r[c]] = vals.get(r[c], 0) + 1
        print("  %-16s %s" % (c, vals))
print("cells still empty:", sum(1 for r in out for c in cols if r[c] == ""))
print("wrote", OUT)
