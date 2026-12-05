#!/usr/bin/env python3
# Table S12: skani ANI of CAZNVW01 against all 105 Amphibiicola genomes, with species cluster and source; 97 below the reporting threshold marked NA
# Source: scripts/build_table_s12.py
# Output: results/caznvw_ani/TableS12_caznvw01_ani_vs_105.tsv
import os, sys, csv, collections

CH3 = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
REPO = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
RAW = CH3 + "/results/caznvw_ani/caznvw01_ani_vs_105.tsv"
TS1 = REPO + "/tables/TableS1_genome_quality.tsv"
OUT = CH3 + "/results/caznvw_ani/TableS12_caznvw01_ani_vs_105.tsv"

def stop(msg):
    print("REFUSED: " + msg)
    sys.exit(1)

for p in (RAW, TS1):
    if not os.path.exists(p):
        stop("missing " + p)

def gid(path):
    b = os.path.basename(path.strip())
    for e in (".fa", ".fna", ".fasta"):
        if b.endswith(e):
            b = b[:-len(e)]
    return b

raw = list(csv.DictReader(open(RAW), delimiter="\t"))
s1 = {r["genome"].strip(): r for r in csv.DictReader(open(TS1), delimiter="\t")}
print("raw skani rows:", len(raw), "| Table S1 genomes:", len(s1))
if len(s1) != 105:
    stop("Table S1 does not have 105 genomes")
if not all("CAZNVW01" in r["Query_file"] for r in raw):
    stop("not every raw row has CAZNVW01 as the query")

hit = {}
for r in raw:
    g = gid(r["Ref_file"])
    if g not in s1:
        stop("raw genome %s not in Table S1" % g)
    hit[g] = r

def src(g):
    return "EHI" if g.startswith("EHM") else "this study"

rows = []
for g, r in s1.items():
    if g in hit:
        h = hit[g]
        rows.append((g, r["species_cluster"].strip(), src(g), "%.2f" % float(h["ANI"]),
                     "%.2f" % float(h["Align_fraction_ref"]), "%.2f" % float(h["Align_fraction_query"]),
                     "reported"))
    else:
        rows.append((g, r["species_cluster"].strip(), src(g), "NA", "NA", "NA",
                     "below skani reporting threshold"))
rows.sort(key=lambda x: (x[3] == "NA", -float(x[3]) if x[3] != "NA" else 0, x[1], x[0]))

with open(OUT, "w") as fh:
    fh.write("genome\tspecies_cluster\tsource\tANI_percent\t"
             "aligned_fraction_of_Amphibiicola_genome_percent\taligned_fraction_of_CAZNVW01_percent\tnote\n")
    for x in rows:
        fh.write("\t".join(x) + "\n")

n_rep = sum(1 for x in rows if x[3] != "NA")
print("rows written:", len(rows), "| reported:", n_rep, "| below threshold:", len(rows) - n_rep)
print("max ANI: %s | max aligned fraction (Amphibiicola genome): %s | (CAZNVW01): %s" % (
    max(float(x[3]) for x in rows if x[3] != "NA"),
    max(float(x[4]) for x in rows if x[4] != "NA"),
    max(float(x[5]) for x in rows if x[5] != "NA")))
print("species clusters of the reported genomes:",
      dict(collections.Counter(x[1] for x in rows if x[3] != "NA")))
print("Table S1 'source' values, for reference:",
      dict(collections.Counter(r.get("source", "").strip() for r in s1.values())))
print("wrote", OUT)
