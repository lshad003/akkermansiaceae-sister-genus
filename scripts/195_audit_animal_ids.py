#!/usr/bin/env python3
# Audit of the 20 genome-contributing animals: genome catalogue record beside the amplicon metadata record
# Source: scripts/audit_animal_ids.py
# Output: results/ms_checks/animal_id_audit.tsv
# Audit: for each of the 20 "This study" animals in Table S3, show the genome-side record
# (Table S3 sample_id and genomes, plus every host/sample field the GH75 census holds for the
# animal's genomes) next to Alex's amplicon record (xlsx rows with that animal_number, plus
# reads and percent from per_sample_abundance.tsv). Read-only; writes one TSV.
import os, re, csv
import pandas as pd

C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
S3 = R + "/tables/TableS3_host_metadata.tsv"
CENSUS = C + "/results/gh75_census_v3/gh75_verru_census_per_genome_familyfilled_v3.tsv"
XLSX = C + "/data/251027_16S_metadata_final.xlsx"
PSA = C + "/results/rurik_16s/per_sample_abundance.tsv"
OUT = C + "/results/ms_checks/animal_id_audit.tsv"

ALEX_COLS = ["sample_name", "animal_number", "animal_biosample", "sequence_biosample",
             "dataset", "host_taxon", "Clade_Order", "env_broad_scale", "sample_type",
             "collection_date", "state", "county", "site"]
CENSUS_KEYS = ("host", "captiv", "env", "sample", "animal", "species", "site", "state",
               "date", "source", "dataset", "genome_type")

for p in (S3, CENSUS, XLSX, PSA):
    print("%s %s" % ("OK     " if os.path.exists(p) else "MISSING", p))

s3 = [r for r in csv.DictReader(open(S3), delimiter="\t") if r["dataset"] == "This study"]
print("\nTable S3 'This study' animals: %d" % len(s3))

cen = list(csv.DictReader(open(CENSUS), delimiter="\t"))
chdr = list(cen[0].keys())
print("census rows: %d" % len(cen))
print("census columns: " + " | ".join(chdr))


def gen_ids(txt):
    return [t for t in re.split(r"[,;\s]+", txt or "") if re.match(r"^(UHM|STP)\d+\.", t)]


all_gen = [g for r in s3 for g in gen_ids(r["genomes"])]
best, best_n = None, 0
for h in chdr:
    vals = set(x[h] for x in cen)
    n = sum(1 for g in all_gen if any(g in v for v in vals))
    if n > best_n:
        best, best_n = h, n
print("census genome-ID column: %s (%d of %d Table S3 genomes found)" % (best, best_n, len(all_gen)))
hostcols = [h for h in chdr if any(k in h.lower() for k in CENSUS_KEYS)]
print("census host/sample columns shown: " + (" | ".join(hostcols) if hostcols else "none"))

df = pd.read_excel(XLSX).fillna("")
df["animal_number"] = df["animal_number"].astype(str).str.strip()
missing_cols = [c for c in ALEX_COLS if c not in df.columns]
if missing_cols:
    print("xlsx columns absent: %s" % missing_cols)
acols = [c for c in ALEX_COLS if c in df.columns]
psa = {r["sample"]: r for r in csv.DictReader(open(PSA), delimiter="\t")}

out = []
for r in sorted(s3, key=lambda x: x["animal_id"]):
    a = r["animal_id"]
    gens = gen_ids(r["genomes"])
    print("\n" + "=" * 78)
    print("ANIMAL %s" % a)
    print("-- MINE (genome side)")
    print("   Table S3: sample_id=%s  n_Amphibiicola_genomes=%s  host_species=%s  host_order=%s  "
          "captivity=%s  locality_source=%s"
          % (r["sample_id"], r["n_Amphibiicola_genomes"], r["host_species"], r["host_order"],
             r["captivity_status"], r["locality_source"]))
    print("   genomes: %s" % ", ".join(gens))
    crow = [x for x in cen if best and x[best].split(".")[0].split("/")[-1] == a]
    cvals = {}
    for h in hostcols:
        vs = sorted(set(x[h] for x in crow if x[h] != ""))
        cvals[h] = ";".join(vs)
        print("   census %-24s %s" % (h + ":", cvals[h] if vs else "(empty)"))
    print("   census rows for this animal (all genera): %d" % len(crow))
    print("-- ALEX (amplicon side)")
    arows = df[df["animal_number"] == a]
    if len(arows) == 0:
        print("   NOT FOUND in xlsx animal_number")
    for _, m in arows.iterrows():
        print("   " + "  ".join("%s=%s" % (c, str(m[c])[:40]) for c in acols))
        p = psa.get(str(m["sample_name"]).strip())
        if p:
            print("   per_sample_abundance: genus_reads=%s percent=%s host_species=%s"
                  % (p["genus_reads"], p["percent"], p["host_species"]))
    rec = {"animal_id": a, "S3_sample_id": r["sample_id"], "n_genomes": len(gens),
           "S3_host_species": r["host_species"], "S3_locality_source": r["locality_source"]}
    for h in hostcols:
        rec["census_" + h] = cvals.get(h, "")
    rec["alex_n_samples"] = len(arows)
    for c in acols:
        rec["alex_" + c] = ";".join(str(v)[:40] for v in arows[c]) if len(arows) else ""
    out.append(rec)

cols = list(out[0].keys())
with open(OUT, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for x in out:
        fh.write("\t".join(str(x.get(c, "")) for c in cols) + "\n")
print("\nwritten " + OUT)
