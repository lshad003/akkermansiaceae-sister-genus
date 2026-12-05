#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Are the unpolarized NovInvenio units disproportionately the 120 unclustered singletons?
import csv, sys
from collections import Counter, defaultdict

F = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/novinvenio_full/og_overlap/candidate_og_category.tsv"
units = defaultdict(list)
with open(F) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        units[r["nvi_unit"]].append(r)
if len(units) != 244:
    sys.exit("REFUSED: expected 244 units, got %d" % len(units))

rowsum = defaultdict(Counter)
for u, m in units.items():
    kind = "family" if m[0]["nvi_is_family"] == "1" else "unclustered"
    cat = Counter(x["polarity_category"] for x in m).most_common(1)[0][0]
    rowsum[kind][cat] += 1

cats = ["A_lost_in_Akkermansia", "D_novel_specific", "shared_gut", "not polarized"]
print("%-14s %s  %s" % ("", "  ".join("%-22s" % c for c in cats), "total"))
for kind in ("family", "unclustered"):
    c = rowsum[kind]
    print("%-14s %s  %5d" % (kind, "  ".join("%-22d" % c[k] for k in cats), sum(c.values())))
tot = Counter()
for c in rowsum.values():
    tot.update(c)
print("%-14s %s  %5d" % ("total", "  ".join("%-22d" % tot[k] for k in cats), sum(tot.values())))
print("")
for kind in ("family", "unclustered"):
    n = sum(rowsum[kind].values())
    print("%s: %.1f%% unpolarized" % (kind, 100.0 * rowsum[kind]["not polarized"] / n))
