#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Binary presence/absence of the Gonzalez CAZy families across the 60 representatives,
# scored from each representative's own proteome. Exact subfamily names, no collapsing.
import os, sys, collections
B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
IN = B + "/results/pangenome/orthofinder_in"
W = B + "/results/count_paired"
FAMS = ["GH20", "GH29", "GH33", "GH35", "GH95", "GH16_3"]
DIRS = [B + "/results/" + d for d in ("dbcan_verru","dbcan_bact_refs","dbcan_ehi_amphibian",
        "dbcan_ehi_nonamph","dbcan_endo_allphyla","dbcan_flavo_refs","dbcan_scaffold")]
DIRS += ["/bigdata/stajichlab/lshad003/ruminococcaceae-agent/results/dbcan_allphyla"]

# 1. protein -> representative, and collision check
rep_of = {}
collide = collections.Counter()
reps = sorted(f[:-4] for f in os.listdir(IN) if f.endswith(".faa"))
if len(reps) != 60: sys.exit("REFUSED: expected 60 .faa files, found %d" % len(reps))
for r in reps:
    for line in open("%s/%s.faa" % (IN, r)):
        if not line.startswith(">"): continue
        pid = line[1:].split()[0]
        if pid in rep_of and rep_of[pid] != r: collide[pid] += 1
        rep_of[pid] = r
print("proteins across the 60 representatives: %d" % len(rep_of))
print("protein IDs occurring in more than one representative: %d" % len(collide))
if len(collide) > 0:
    print("  examples:", list(collide)[:5])
    print("  WARNING: shared IDs are assigned to the LAST representative read.")

# 2. protein -> exact families
pfam = collections.defaultdict(set)
nfiles = 0
for d in DIRS:
    if not os.path.isdir(d): print("  missing", d); continue
    for fn in os.listdir(d):
        if not fn.endswith(".tsv") or fn.endswith(".cazyme.tsv"): continue
        nfiles += 1
        for line in open(os.path.join(d, fn)):
            p = line.split("\t")
            if len(p) < 3: continue
            fam = p[0].replace(".hmm", "")
            if fam in FAMS and p[2] in rep_of: pfam[p[2]].add(fam)
print("dbCAN files read: %d" % nfiles)

# 3. score
state = {r: {f: 0 for f in FAMS} for r in reps}
for pid, fams in pfam.items():
    r = rep_of[pid]
    for f in fams: state[r][f] = 1

def group(r): return "NOVEL" if r.startswith("NOVEL") else ("AKK" if r.startswith("AKK") else "FREE")
print()
print("%-8s %s" % ("", "  ".join("%-6s" % f for f in FAMS)))
for g in ("NOVEL", "AKK", "FREE"):
    sub = [r for r in reps if group(r) == g]
    print("%-8s %s   (n=%d)" % (g, "  ".join("%-6d" % sum(state[r][f] for r in sub) for f in FAMS), len(sub)))

# 4. write tables using the same safe names as the orthogroup run
for tag in ("runA", "runB"):
    nm = "%s/%s.namemap.tsv" % (W, tag)
    if not os.path.exists(nm): sys.exit("REFUSED: missing " + nm)
    safe = [l.rstrip("\n").split("\t") for l in open(nm)]
    out = "%s/%s.cazy.table" % (W, tag)
    with open(out, "w") as o:
        o.write("Family\t" + "\t".join(s for s, _ in safe) + "\n")
        for f in FAMS:
            o.write(f + "\t" + "\t".join(str(state[orig][f]) for _, orig in safe) + "\n")
    print("wrote %s  (%d taxa)" % (out, len(safe)))
