#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Overlap between NovInvenio 17v24 candidates and the OrthoFinder polarity categories.
# Each NovInvenio candidate protein is mapped to its orthogroup by (species, protein ID),
# because bare k141_ contig IDs are only unique within one genome.
import csv, os, sys
from collections import Counter, defaultdict

B   = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
NV  = B + "/results/novinvenio_full/nf_results/novinvenio_full"
GM  = B + "/results/novinvenio_full/genome_map.tsv"
PG  = B + "/results/pangenome"
OUT = B + "/results/novinvenio_full/og_overlap"
NOV = ["Nov%02d" % i for i in range(1, 18)]

def locate(name, must_contain=None):
    hits = []
    for root, dirs, files in os.walk(PG):
        if name in files:
            p = os.path.join(root, name)
            if must_contain is None or must_contain in p:
                hits.append(p)
    return hits

# 1. genome name -> orthofinder species name (proteome file stem)
g2sp = {}
with open(GM) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        g2sp[r["source_genome"]] = r["proteome"].rsplit(".", 1)[0]
print("genome_map rows: %d" % len(g2sp))

# 2. NovInvenio candidates
cand = []
for t in NOV:
    with open(os.path.join(NV, "novelties.%s.tsv" % t)) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g, pid = r["protein_id"].split("|", 1)
            unit = r["family_id"].strip() or r["protein_id"].strip()
            cand.append({"pid": r["protein_id"], "sp": g2sp.get(g), "orig": pid,
                         "unit": unit, "fam": bool(r["family_id"].strip()),
                         "flag": r["other_signal_class"].strip() != "none"})
if len(cand) != 1185:
    sys.exit("REFUSED: expected 1185 candidate rows, got %d" % len(cand))
nosp = [c for c in cand if c["sp"] is None]
if nosp:
    sys.exit("REFUSED: %d candidates have a genome missing from genome_map.tsv, e.g. %s"
             % (len(nosp), nosp[0]["pid"]))

# 3. orthogroups
og_files = locate("Orthogroups.tsv", must_contain="Orthogroups")
print("Orthogroups.tsv found: %s" % og_files)
if len(og_files) != 1:
    sys.exit("REFUSED: need exactly one Orthogroups.tsv under %s" % PG)
p2og = {}
def load_og(path):
    with open(path) as fh:
        rd = csv.reader(fh, delimiter="\t")
        hdr = next(rd)
        for row in rd:
            og = row[0]
            for sp, cell in zip(hdr[1:], row[1:]):
                for pid in cell.split(", "):
                    if pid:
                        p2og[(sp, pid)] = og
    return hdr
hdr = load_og(og_files[0])
un = os.path.join(os.path.dirname(og_files[0]), "Orthogroups_UnassignedGenes.tsv")
if os.path.isfile(un):
    load_og(un)
    print("unassigned genes file loaded")
species = set(hdr[1:])
missing_sp = sorted(set(c["sp"] for c in cand) - species)
if missing_sp:
    sys.exit("REFUSED: species not in OrthoFinder header: %s" % missing_sp)

# 4. polarity table, columns detected and printed
pol_files = locate("orthogroup_polarity.tsv")
print("orthogroup_polarity.tsv found: %s" % pol_files)
if len(pol_files) != 1:
    sys.exit("REFUSED: need exactly one orthogroup_polarity.tsv")
with open(pol_files[0]) as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
cols = list(rows[0].keys())
og_col = [c for c in cols if all(r[c].startswith("OG") for r in rows[:50])]
cat_col = [c for c in cols if c not in og_col
           and 3 <= len(set(r[c] for r in rows)) <= 12
           and not all(r[c].replace(".", "").replace("-", "").isdigit() for r in rows[:50])]
print("polarity columns: %s" % cols)
print("orthogroup column chosen: %s   category column candidates: %s" % (og_col, cat_col))
if len(og_col) != 1 or len(cat_col) != 1:
    sys.exit("REFUSED: could not pick one orthogroup and one category column. Paste this output.")
og_col, cat_col = og_col[0], cat_col[0]
og2cat = {r[og_col]: r[cat_col] for r in rows}
print("category totals in polarity table:")
for k, v in Counter(og2cat.values()).most_common():
    print("   %-40s %d" % (k, v))

# 5. map candidates to orthogroups and categories
for c in cand:
    c["og"] = p2og.get((c["sp"], c["orig"]))
    c["cat"] = og2cat.get(c["og"], "not polarized") if c["og"] else "no orthogroup"
unmapped = sum(1 for c in cand if c["og"] is None)
print("")
print("candidate proteins mapped to an orthogroup: %d of %d" % (len(cand) - unmapped, len(cand)))

def tab(sub, label):
    print("")
    print("=== %s: candidate proteins by polarity category (n=%d) ===" % (label, len(sub)))
    for k, v in Counter(c["cat"] for c in sub).most_common():
        print("   %-40s %5d  %5.1f%%" % (k, v, 100.0 * v / len(sub)))
tab(cand, "ALL 1,185")
tab([c for c in cand if not c["flag"]], "CLEAN, no TBLASTN signal")

# 6. per NovInvenio unit, majority orthogroup and its category
units = defaultdict(list)
for c in cand:
    units[c["unit"]].append(c)
ucat, split = Counter(), 0
for u, members in units.items():
    ogs = Counter(m["og"] for m in members if m["og"])
    if len(ogs) > 1:
        split += 1
    top = ogs.most_common(1)[0][0] if ogs else None
    ucat[og2cat.get(top, "not polarized") if top else "no orthogroup"] += 1
print("")
print("=== %d NovInvenio units by majority-orthogroup category ===" % len(units))
for k, v in ucat.most_common():
    print("   %-40s %5d" % (k, v))
print("units whose proteins fall in more than one orthogroup: %d" % split)

# 7. reverse view: how many orthogroups in each category contain a candidate
hit_ogs = set(c["og"] for c in cand if c["og"])
print("")
print("=== orthogroups per category containing at least one NovInvenio candidate ===")
for k, v in Counter(og2cat.values()).most_common():
    n = sum(1 for og, cat in og2cat.items() if cat == k and og in hit_ogs)
    print("   %-40s %4d of %5d" % (k, n, v))

os.makedirs(OUT, exist_ok=True)
with open(OUT + "/candidate_og_category.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["protein_id", "species", "nvi_unit", "nvi_is_family", "tblastn_flagged",
                "orthogroup", "polarity_category"])
    for c in cand:
        w.writerow([c["pid"], c["sp"], c["unit"], int(c["fam"]), int(c["flag"]),
                    c["og"] or "", c["cat"]])
print("")
print("wrote %s/candidate_og_category.tsv" % OUT)
