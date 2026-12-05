#!/bin/bash
# Nitrogen TBLASTN: full-length Amphibiicola PII, GlnD, GlnII against the Table S8 set of 154 Akkermansia plus 105 Amphibiicola assemblies, E <= 1e-3, GH20 control
# Source: scripts/nitrogen_tblastn.sh
# Output: results/nitrogen_tblastn/nitrogen_tblastn_hits.tsv
#SBATCH --job-name=nitroTB
#SBATCH --partition=short
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/logs/nitroTB_%j.out
#SBATCH --error=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/logs/nitroTB_%j.err
# TBLASTN check of the nitrogen absences, matching the PPP TBLASTN behind Table S8
# (scripts/ppp_tblastn_akk.sh): the same 154 Akkermansia assemblies (results/ppp_tblastn/genomes.tsv),
# tblastn E <= 1e-3, max_target_seqs 100000, the same GH20 control. Adds the 105 Amphibiicola
# assemblies as a positive check. Queries: full-length Amphibiicola PII (glnB_2), GlnD (glnD_6)
# and GlnII (glnII_3) from results/nitrogen_unified/nitrogen_query.faa.
# Report: scripts/nitrogen_tblastn_report.py.
module load ncbi-blast
CH3=/bigdata/stajichlab/lshad003/ch3-chitin-evolution
W=$CH3/results/nitrogen_tblastn
PY=/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
mkdir -p $W
rm -f $W/genomes.tsv $W/queries.faa
$PY - << 'PY'
import csv, os, sys
B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
W = B + "/results/nitrogen_tblastn"
CEN = B + "/results/gh75_census_v3/gh75_verru_census_per_genome_familyfilled_v3.tsv"


def die(m):
    print("REFUSED: " + m)
    sys.exit(1)


want = {"glnB_2": "PII", "glnD_6": "GlnD", "glnII_3": "GlnII"}
out, keep = [], None
for line in open(B + "/results/nitrogen_unified/nitrogen_query.faa"):
    if line.startswith(">"):
        keep = want.get(line[1:].split()[0])
        if keep:
            out.append(">" + keep + "\n")
    elif keep:
        out.append(line)
if sum(1 for l in out if l.startswith(">")) != 3:
    die("expected 3 nitrogen queries")
keep, n0 = None, len(out)
for line in open(B + "/results/pangenome/control_gh20.faa"):
    if line.startswith(">"):
        keep = (len(out) == n0)
        if keep:
            out.append(">GH20_control\n")
    elif keep:
        out.append(line)
akk = [l.rstrip("\n").split("\t")[:2] for l in open(B + "/results/ppp_tblastn/genomes.tsv") if l.strip()]
if len(akk) != 154:
    die("results/ppp_tblastn/genomes.tsv lists %d genomes, expected 154" % len(akk))
miss = [g for g, p in akk if not os.path.exists(p)]
if miss:
    die("missing Akkermansia assemblies: %s" % miss[:5])
cand = set()
for r in csv.DictReader(open(CEN), delimiter="\t"):
    if r["family"] == "Akkermansiaceae" and r["host_class"] == "amphibian" and \
            (not r["genus"].strip() or r["genus"] in ("unknown", "NO_GENUS")):
        cand.add(r["accession"])
paths = {}
d = B + "/data/amphibia_gtdbtk_input"
for f in os.listdir(d):
    for e in (".fa", ".fna", ".fasta"):
        if f.endswith(e) and f[:-len(e)] in cand:
            paths.setdefault(f[:-len(e)], os.path.join(d, f))
if len(paths) != 105:
    die("found %d Amphibiicola assemblies, expected 105" % len(paths))
open(W + "/queries.faa", "w").writelines(out)
with open(W + "/genomes.tsv", "w") as fh:
    for g, p in akk:
        fh.write("%s\tAkkermansia\t%s\n" % (g, p))
    for g, p in sorted(paths.items()):
        fh.write("%s\tcandidate\t%s\n" % (g, p))
print("queries: PII, GlnD, GlnII, GH20_control; genomes: 154 Akkermansia, 105 candidate")
PY
[ -s $W/genomes.tsv ] && [ -s $W/queries.faa ] || { echo "REFUSED: setup failed"; exit 1; }
: > $W/all.fna
while IFS=$'\t' read -r G X P; do
  sed "s/^>/>${G}|/" "$P" >> $W/all.fna
done < $W/genomes.tsv
echo "contigs in database: $(grep -c '^>' $W/all.fna)"
makeblastdb -in $W/all.fna -dbtype nucl -out $W/db > /dev/null
tblastn -query $W/queries.faa -db $W/db -out $W/nitrogen_tblastn_hits.tsv \
  -outfmt "6 qseqid sseqid pident length evalue bitscore qlen" \
  -evalue 1e-3 -num_threads 16 -max_target_seqs 100000
echo "hits: $(wc -l < $W/nitrogen_tblastn_hits.tsv)"
$PY $CH3/scripts/nitrogen_tblastn_report.py
rm -f $W/db.n* $W/all.fna
