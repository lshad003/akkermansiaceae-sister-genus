#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Map the five Gonzalez families to orthogroups, then ask where Count gains them.
import os, sys, csv, collections
B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = B + "/results/pangenome/orthofinder_out/run1/Results_novelakk"
W = B + "/results/count_paired"
DIRS = [B + "/results/" + d for d in ("dbcan_verru","dbcan_bact_refs","dbcan_ehi_amphibian",
        "dbcan_ehi_nonamph","dbcan_endo_allphyla","dbcan_flavo_refs","dbcan_scaffold")]
DIRS += ["/bigdata/stajichlab/lshad003/ruminococcaceae-agent/results/dbcan_allphyla"]
FAMS = {"GH20","GH29","GH33","GH35","GH95","GH16"}
OUT = W + "/cazy_gain_mapping.tsv"

# protein -> orthogroup, from Orthogroups.tsv
prot2og = {}
with open(R + "/Orthogroups/Orthogroups.tsv") as f:
    next(f)
    for line in f:
        p = line.rstrip("\n").split("\t")
        og = p[0]
        for cell in p[1:]:
            for pid in (x.strip() for x in cell.split(",") if x.strip()):
                prot2og[pid] = og
print("proteins mapped to orthogroups: %d" % len(prot2og))

# protein -> CAZy families, from every dbCAN tsv
fam2prot = collections.defaultdict(set)
nfiles = 0
for d in DIRS:
    if not os.path.isdir(d): print("  missing", d); continue
    for fn in os.listdir(d):
        if not fn.endswith(".tsv") or fn.endswith(".cazyme.tsv"): continue
        nfiles += 1
        for line in open(os.path.join(d, fn)):
            p = line.split("\t")
            if len(p) < 3: continue
            fam = p[0].replace(".hmm","").split("_")[0]
            if fam in FAMS: fam2prot[fam].add(p[2])
print("dbCAN files read: %d" % nfiles)

gain = {}
with open(W + "/gain_comparison.tsv") as f:
    next(f)
    for line in f:
        og, ga, gb, mv = line.rstrip("\n").split("\t")
        gain[og] = (ga, gb, mv)

print()
print("%-7s %8s %10s %10s   %s" % ("family","proteins","orthogrps","in150","moved to shared"))
rows = []
for fam in sorted(FAMS):
    ogs = collections.Counter(prot2og[p] for p in fam2prot[fam] if p in prot2og)
    in150 = [og for og in ogs if og in gain]
    moved = [og for og in in150 if gain[og][2] == "yes"]
    print("%-7s %8d %10d %10d   %d  %s" % (fam, len(fam2prot[fam]), len(ogs), len(in150),
          len(moved), ",".join(sorted(moved)[:6])))
    for og in sorted(in150):
        rows.append((fam, og, ogs[og], gain[og][0], gain[og][1], gain[og][2]))

with open(OUT, "w") as o:
    o.write("family\torthogroup\tn_proteins\tgain_node_runA\tgain_node_runB\tmoved_to_shared\n")
    for r in rows: o.write("%s\t%s\t%d\t%s\t%s\t%s\n" % r)
print("\nwrote", OUT)
