#!/usr/bin/env python3
# Gene-tree test summary table; nested copies split by representative overlap
# Source: scripts/tabulate_genetrees.py
# Output: results/cazy_genetrees/genetree_table.tsv
# Gene-tree test, summary table from genetree_classification.tsv, rooting on the free-living
# genus. Nested copies are split by representative overlap: overlap > 0 means the other gut
# genus has copies from the same genomes on both sides (paralog-like); overlap 0 does not
# (transfer-like or unresolved paralogs).
# Writes results/cazy_genetrees/genetree_table.tsv
import csv, collections
D = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/cazy_genetrees"
rows = [r for r in csv.DictReader(open(D + "/genetree_classification.tsv"), delimiter="\t")
        if r["rooting"].startswith("root genus")]
FAMS = ["GH16_3", "GH20", "GH29", "GH33", "GH35", "GH95"]
COLS = ["sister", "nested_overlap0", "nested_overlap_gt0", "one_free_genus",
        "nested_in_free_genus", "free_several", "mixed", "unresolved"]
out = ["family\tgroup\tcopies\twith_other_gut_genus\t" + "\t".join(COLS)]
print("%-7s %-13s %6s %10s  %s" % ("family", "group", "copies", "with_gut", "  ".join(COLS)))
for fam in FAMS:
    for g in ("Akkermansia", "Amphibiicola"):
        c = collections.Counter()
        sub = [r for r in rows if r["family"] == fam and r["group"] == g]
        for r in sub:
            cat = r["category"]
            if cat in ("sister_Amphibiicola", "sister_Akkermansia"):
                c["sister"] += 1
            elif cat in ("nested_in_Amphibiicola", "nested_in_Akkermansia"):
                ov = int(r["representative_overlap"].split(" of ")[0])
                c["nested_overlap0" if ov == 0 else "nested_overlap_gt0"] += 1
            elif cat == "sister_one_free_genus":
                c["one_free_genus"] += 1
            else:
                c[cat] += 1
        wg = c["sister"] + c["nested_overlap0"] + c["nested_overlap_gt0"]
        print("%-7s %-13s %6d %10d  %s" % (fam, g, len(sub), wg, "  ".join("%d" % c[k] for k in COLS)))
        out.append("\t".join([fam, g, str(len(sub)), str(wg)] + [str(c[k]) for k in COLS]))
open(D + "/genetree_table.tsv", "w").write("\n".join(out) + "\n")
print("written " + D + "/genetree_table.tsv")
