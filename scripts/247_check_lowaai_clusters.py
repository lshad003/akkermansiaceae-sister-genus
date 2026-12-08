#!/usr/bin/env python3
# Read-only. Which species clusters fall below 65% AAI to the proposed type genome?
# Finds files with "aai" in the name (repo + ch3 results), reads every row that pairs
# the type genome with an Amphibiicola genome, and reports AAI per species cluster.
import os, sys, csv, time
C = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
R = "/bigdata/stajichlab/lshad003/akkermansiaceae-sister-genus"
if len(sys.argv) > 2:
    C, R = sys.argv[1], sys.argv[2]
S2 = R + "/tables/TableS2_genome_quality.tsv"
TYPE = "UHM1073.23039_R.bin.125"
if not os.path.isfile(S2):
    print("STOP: missing " + S2); sys.exit(1)

def norm(x):
    x = os.path.basename(x.strip().strip("'\""))
    changed = True
    while changed:
        changed = False
        for ext in (".gz", ".faa", ".fna", ".fasta", ".fa", ".db", ".prot", ".tsv"):
            if x.endswith(ext):
                x = x[: -len(ext)]; changed = True
    for pre in ("RS_", "GB_"):
        if x.startswith(pre):
            x = x[len(pre):]
    return x

with open(S2) as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
clus = {norm(r["genome"]): r["species_cluster"] for r in rows}
if norm(TYPE) not in clus:
    print("STOP: type genome not in Table S2"); sys.exit(1)
print("type genome cluster:", clus[norm(TYPE)], "| genomes in S2:", len(clus))

SKIP = {".git", "bins", "proteins", "faa", "prodigal", "dbcan", "OrthoFinder", "WorkingDirectory", "Orthologues",
        "Gene_Trees", "Resolved_Gene_Trees", "Orthogroup_Sequences", "Single_Copy_Orthologue_Sequences",
        "MultipleSequenceAlignments", "tmp", "scratch", "metabat2", "assembly", "megahit", "reads", "trimmed"}
cands, t0 = [], time.time()
for base in (R, C + "/results"):
    for root, dirs, files in os.walk(base):
        dirs[:] = [d for d in dirs if d not in SKIP]
        if time.time() - t0 > 180:
            print("TIME CAP at", root); break
        for fn in files:
            if "aai" in fn.lower() and fn.lower().endswith((".tsv", ".txt", ".csv", ".tab")):
                p = os.path.join(root, fn)
                try:
                    if os.path.getsize(p) < 300e6:
                        cands.append(p)
                except OSError:
                    pass
print("candidate files:", len(cands))

def num(x):
    try:
        v = float(x.strip().rstrip("%"))
        return v if 20 <= v <= 100 else None
    except ValueError:
        return None

for p in cands:
    with open(p, errors="replace") as f:
        hdr = f.readline().rstrip("\n")
        d = "\t" if "\t" in hdr else ","
        H = hdr.split(d)
        Hn = [norm(h) for h in H]
        matrix = sum(1 for h in Hn if h in clus) >= 5
        per = {}
        nrow = 0
        for ln in f:
            if TYPE not in ln:
                continue
            F = ln.rstrip("\n").split(d)
            ids = [norm(x) for x in F]
            if matrix and ids and ids[0] == norm(TYPE):
                for j, h in enumerate(Hn):
                    if j < len(F) and h in clus and h != norm(TYPE) and num(F[j]) is not None:
                        per.setdefault("matrix", {}).setdefault(clus[h], []).append(num(F[j]))
                nrow += 1
                continue
            if norm(TYPE) not in ids:
                continue
            others = [i for i in ids if i in clus and i != norm(TYPE)]
            if len(others) != 1:
                continue
            nrow += 1
            for j, x in enumerate(F):
                v = num(x)
                if v is not None and ids[j] not in clus:
                    col = H[j] if j < len(H) else "col%d" % j
                    per.setdefault(col, {}).setdefault(clus[others[0]], []).append(v)
    if not per:
        continue
    print("\n== FILE", p.replace(R, "REPO").replace(C, "CH3"))
    print("   header:", hdr[:220])
    print("   rows pairing the type genome with an Amphibiicola genome:", nrow)
    cols = [c for c in per if "aai" in c.lower()] or list(per)
    for c in cols:
        print("   column:", c)
        for cl, v in sorted(per[c].items(), key=lambda kv: min(kv[1])):
            flag = "  <65" if min(v) < 65 else ""
            print("     %s  n=%-3d min %.2f  max %.2f%s" % (cl, len(v), min(v), max(v), flag))
print("\nDONE")
