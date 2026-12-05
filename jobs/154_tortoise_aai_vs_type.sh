#!/bin/bash -l
#SBATCH -p short -c 8 --mem 24G -t 01:00:00
#SBATCH -J tortaai -o /bigdata/stajichlab/lshad003/ch3-chitin-evolution/logs/tortaai_%j.out

CH3=/bigdata/stajichlab/lshad003/ch3-chitin-evolution
W=$CH3/results/tortoise
PY=/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
mkdir -p $W/aai_tmp

module unload diamond 2>/dev/null
module load diamond/2.2.6
diamond --version

$PY - << 'PYEOF'
import os, subprocess, shutil

CH3 = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
W = CH3 + "/results/tortoise"
T = W + "/aai_tmp"
BP = "/bigdata/stajichlab/lshad003/ruminococcaceae-agent/results/bin_proteins"
D = shutil.which("diamond")

TYPE = "UHM1073.23039_R.bin.125"
DIRS = [CH3 + "/results/pangenome/" + d for d in ("gff199","akkfam","outgroups","gtdb_akk")]
DIRS += [CH3 + "/results/" + d for d in ("dbcan_scaffold","dbcan_ehi_amphibian","dbcan_ehi_nonamph")]
DIRS += [BP]
idx = {}
for d in DIRS:
    if os.path.isdir(d):
        for f in os.listdir(d):
            if f.endswith(".faa"): idx.setdefault(f[:-4], os.path.join(d, f))

tp = idx.get(TYPE)
if not tp:
    print("REFUSED: no proteome for", TYPE); raise SystemExit(1)
print("type genome:", tp)

QUERIES = ["UHM893.23051_R.bin.46", "UHM893.41075_R.bin.111"]
for q in QUERIES:
    if q not in idx:
        print("REFUSED: no proteome for", q); raise SystemExit(1)

def blast(q, s, tag):
    db = "%s/db_%s" % (T, tag); o = "%s/h_%s.tsv" % (T, tag)
    subprocess.run([D,"makedb","--in",s,"-d",db,"--quiet"], check=True)
    subprocess.run([D,"blastp","-q",q,"-d",db,"-o",o,"--outfmt","6","qseqid","sseqid",
        "pident","length","evalue","bitscore","--evalue","1e-5","--max-target-seqs","1",
        "--more-sensitive","--quiet","--threads","8"], check=True)
    best = {}
    for line in open(o):
        f = line.rstrip("\n").split("\t")
        if len(f) < 6: continue
        if f[0] not in best or float(f[5]) > best[f[0]][2]:
            best[f[0]] = (f[1], float(f[2]), float(f[5]))
    os.remove(o); os.remove(db + ".dmnd")
    return best

rows = []
for g in QUERIES:
    gp = idx[g]
    fwd = blast(gp, tp, "f"); rev = blast(tp, gp, "r")
    ids = [v[1] for q_, v in fwd.items() if rev.get(v[0]) and rev[v[0]][0] == q_]
    aai = sum(ids)/len(ids) if ids else float("nan")
    rows.append((g, TYPE, aai, len(ids)))
    print("  %-28s AAI %6.2f  RBH %5d" % (g, aai, len(ids)))

with open(W + "/tortoise_aai_vs_type.tsv", "w") as o:
    o.write("query_genome\treference_type_genome\tAAI_pct\tn_RBH\n")
    for r in rows:
        o.write("%s\t%s\t%.2f\t%d\n" % r)
print()
print("old EHM058340-anchored values were 53.26 and 53.28 over 1,193 and 1,037 RBH")
print("WROTE", W + "/tortoise_aai_vs_type.tsv")
PYEOF
rm -rf $W/aai_tmp
