#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Table S9: NovInvenio 17v24 candidates by OrthoFinder orthogroup (118), with name, status against the 24 Akkermansia representatives, representative counts and orthogroup category
# Source: scripts/build_table_s9.py
# Output: results/tables_final/TableS9_novinvenio_orthogroups.tsv
# Table S9: NovInvenio 17v24 candidates by OrthoFinder orthogroup, one row per orthogroup (118
# orthogroups containing at least one of the 1,185 candidate proteins). No new searches. Sources:
#   results/novinvenio_full/candidate_orthogroups.tsv (repo 198): name, status, units, proteins,
#     TBLASTN-flagged proteins, OrthoFinder occupancy
#   results/novinvenio_full/og_overlap/candidate_og_category.tsv: protein to orthogroup
#   results/novinvenio_full/nf_results/novinvenio_full/novelties.NovNN.tsv: per-protein presence
#     in the 17 Amphibiicola representatives (Nov01 to Nov17), unioned per orthogroup
#   results/pangenome/orthogroup_polarity.tsv: category totals, to fix the category labels
# NovInvenio criterion: candidate protein in >= 13 of 17 Amphibiicola representatives and 0 of
# 24 Akkermansia representative proteomes. Status is relative to the 24 representatives.
# Guarded: refuses and writes nothing if counts, statuses, category totals or the six genes
# named in the Results differ from their verified values. Prints the Amphibiicola
# representative counts for zwf, gnd and opcA against the Results text (15, 16, 16).
# Writes results/tables_final/TableS9_novinvenio_orthogroups.tsv.
import csv, glob, os, sys
from collections import Counter, defaultdict
csv.field_size_limit(10**9)
C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
OGT = C + "/results/novinvenio_full/candidate_orthogroups.tsv"
OGC = C + "/results/novinvenio_full/og_overlap/candidate_og_category.tsv"
NOVD = C + "/results/novinvenio_full/nf_results/novinvenio_full"
POL = C + "/results/pangenome/orthogroup_polarity.tsv"
OUT = C + "/results/tables_final/TableS9_novinvenio_orthogroups.tsv"
NOV = ["Nov%02d" % i for i in range(1, 18)]
STATUS = {"supported": "supported",
          "conflict: Akkermansia in orthogroup": "Akkermansia proteins in orthogroup",
          "conflict: TBLASTN": "TBLASTN signal in an Akkermansia genome",
          "unpolarized": "not in orthogroup analysis"}
STATUS_N = {"supported": 49, "conflict: Akkermansia in orthogroup": 19,
            "conflict: TBLASTN": 8, "unpolarized": 42}
CAT = {"A_lost_in_Akkermansia": ("consistent with loss on the Akkermansia branch", 57),
       "D_novel_specific": ("Amphibiicola-specific", 55),
       "shared_gut": ("retained across both gut genera", 1026)}
SRC = {"Swiss-Prot gene": "Swiss-Prot gene", "Swiss-Prot product": "Swiss-Prot product",
       "Pfam only": "Pfam (E <= 1e-5)", "Pfam only, DUF/UPF": "Pfam DUF or UPF (E <= 1e-5)",
       "weak Pfam only": "Pfam, not supported at E <= 1e-5", "none": "none"}
NAMED = {"OG0001441": "zwf", "OG0001319": "gnd", "OG0001442": "opcA",
         "OG0001443": "glnB", "OG0001339": "glnD", "OG0001381": "glnII"}
TEXT = {"OG0001441": 15, "OG0001319": 16, "OG0001442": 16}


def die(msg):
    print("REFUSED: " + msg)
    print("Nothing was written.")
    sys.exit(1)


def norm(x):
    return x.strip().split("::")[-1]


for p in (OGT, OGC, POL):
    if not os.path.exists(p) or os.path.getsize(p) == 0:
        die("missing or empty " + p)
files = sorted(glob.glob(NOVD + "/novelties.Nov*.tsv"))
if len(files) != 17:
    die("found %d novelties.NovNN.tsv files in %s, expected 17" % (len(files), NOVD))

# orthogroup table
ogt = list(csv.DictReader(open(OGT), delimiter="\t"))
need = ["orthogroup", "status", "best_name_source", "best_name", "swissprot_genes", "n_units",
        "n_proteins", "tblastn_flagged_proteins", "pct_novel", "pct_akk", "n_free_genera",
        "polarity_table_category", "unit_ids"]
miss = [c for c in need if c not in ogt[0]]
if miss:
    die("candidate_orthogroups.tsv columns missing: %s" % miss)
if len(ogt) != 118 or len(set(r["orthogroup"] for r in ogt)) != 118:
    die("candidate_orthogroups.tsv holds %d rows, expected 118 distinct orthogroups" % len(ogt))
sc = Counter(r["status"] for r in ogt)
if dict(sc) != STATUS_N:
    die("status counts %s, expected %s" % (dict(sc), STATUS_N))
bad_src = set(r["best_name_source"] for r in ogt) - set(SRC)
if bad_src:
    die("unknown name sources %s" % bad_src)

# polarity category totals fix the labels
pc = Counter(r["category"].strip() for r in csv.DictReader(open(POL), delimiter="\t"))
print("orthogroup analysis categories: %s (total %d)" % (dict(pc), sum(pc.values())))
for k, (lab, n) in CAT.items():
    if pc.get(k) != n:
        die("%s holds %s orthogroups, expected %d ('%s' in the Results)" % (k, pc.get(k), n, lab))
other = set(r["polarity_table_category"] for r in ogt if r["polarity_table_category"]) - set(CAT)
if other:
    die("candidate orthogroups carry categories without a label: %s" % other)

# per-protein presence across the 17 Amphibiicola representatives
pres = {}
for f in files:
    for r in csv.DictReader(open(f), delimiter="\t"):
        pres[norm(r["protein_id"])] = set(c for c in NOV if r[c].strip() == "1")
if len(pres) != 1185:
    die("%d distinct candidate proteins in novelties files, expected 1185" % len(pres))
p2og = {}
for r in csv.DictReader(open(OGC), delimiter="\t"):
    p2og[norm(r["protein_id"])] = r["orthogroup"].strip()
if set(p2og) != set(pres):
    die("candidate_og_category.tsv proteins differ from the novelties proteins")
og_reps = defaultdict(set)
og_np = Counter()
for p, o in p2og.items():
    og_reps[o] |= pres[p]
    og_np[o] += 1
if set(og_reps) != set(r["orthogroup"] for r in ogt):
    die("orthogroups in candidate_og_category.tsv differ from candidate_orthogroups.tsv")
badn = [r["orthogroup"] for r in ogt if int(r["n_proteins"]) != og_np[r["orthogroup"]]]
if badn:
    die("protein counts differ for %d orthogroups, e.g. %s" % (len(badn), badn[:3]))

# the six genes named in the Results
row = {r["orthogroup"]: r for r in ogt}
bad = []
for o, g in NAMED.items():
    r = row.get(o)
    if r is None:
        bad.append("%s (%s) not in the table" % (o, g))
        continue
    if g not in r["swissprot_genes"].split(","):
        bad.append("%s Swiss-Prot genes '%s', expected %s" % (o, r["swissprot_genes"], g))
    if r["status"] != "supported" or r["polarity_table_category"] != "A_lost_in_Akkermansia":
        bad.append("%s (%s) is %s, %s; expected supported, A_lost_in_Akkermansia"
                   % (o, g, r["status"], r["polarity_table_category"]))
if bad:
    for b in bad:
        print("   " + b)
    die("%d check(s) failed on the named genes" % len(bad))

# summary
print("")
uc = Counter(u for r in ogt for u in r["unit_ids"].split(",") if u)
print("proteins %d, orthogroups %d, distinct units %d, units in more than one orthogroup %d"
      % (len(pres), len(ogt), len(uc), sum(1 for v in uc.values() if v > 1)))
print("status: %s" % ", ".join("%s %d" % (STATUS[k], sc[k]) for k in STATUS))
cc = Counter(r["polarity_table_category"] for r in ogt)
print("orthogroup analysis category: %s"
      % ", ".join("%s %d" % (CAT[k][0] if k in CAT else "not in analysis", v) for k, v in cc.items()))
sup = [r for r in ogt if r["status"] == "supported"]
print("supported, by name source: %s" % dict(Counter(SRC[r["best_name_source"]] for r in sup)))
print("")
print("TEXT CHECK, Amphibiicola representatives (Results: zwf 15, gnd 16, opcA 16 of 17)")
for o, n in TEXT.items():
    got = len(og_reps[o])
    print("   %-5s %s  %d of 17  %s" % (NAMED[o], o, got, "matches" if got == n else "DIFFERS from %d" % n))
print("   (nitrogen, not in the text) %s"
      % ", ".join("%s %d of 17" % (NAMED[o], len(og_reps[o])) for o in ("OG0001443", "OG0001339", "OG0001381")))

# write
cols = ["orthogroup", "name", "name_source", "swissprot_genes", "status",
        "Amphibiicola_representatives_of_17", "NovInvenio_units", "candidate_proteins",
        "TBLASTN_flagged_proteins", "orthogroup_category",
        "orthogroup_Amphibiicola_percent", "orthogroup_Akkermansia_percent",
        "orthogroup_free_living_genera", "NovInvenio_unit_ids"]
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT + ".tmp", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in ogt:
        k = r["polarity_table_category"]
        fh.write("\t".join([
            r["orthogroup"], r["best_name"], SRC[r["best_name_source"]], r["swissprot_genes"],
            STATUS[r["status"]], str(len(og_reps[r["orthogroup"]])), r["n_units"],
            r["n_proteins"], r["tblastn_flagged_proteins"],
            CAT[k][0] if k else "not in orthogroup analysis",
            r["pct_novel"] or "NA", r["pct_akk"] or "NA", r["n_free_genera"] or "NA",
            r["unit_ids"]]) + "\n")
os.replace(OUT + ".tmp", OUT)
print("")
print("written %s (%d orthogroups, %d columns)" % (OUT, len(ogt), len(cols)))
