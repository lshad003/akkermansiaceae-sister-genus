#!/bin/bash
# Nitrogen-regulation search: glnB, glnD, glnII queries against the 7,631-proteome PPP manifest, DIAMOND 2.2.6 --more-sensitive, E <= 1e-5, GH20 control
# Source: scripts/nitrogen_unified.sh
# Output: results/nitrogen_unified/nitrogen_hits.tsv
#SBATCH --job-name=nitroU
#SBATCH --partition=epyc
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/logs/nitroU_%j.out
#SBATCH --error=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/logs/nitroU_%j.err
# glnB, glnD, glnII unit representatives searched exactly as the PPP genes were in
# scripts/ppp_unified_d3.sh: same manifest, DIAMOND 2.2.6 blastp --more-sensitive, E <= 1e-5,
# GH20 positive control. Report: scripts/nitrogen_unified_report.py.
module load diamond/2.2.6
CH3=/bigdata/stajichlab/lshad003/ch3-chitin-evolution
W=$CH3/results/nitrogen_unified
Q=$W/nitrogen_query.faa
[ -s "$Q" ] || { echo "REFUSED: $Q missing; run scripts/nitrogen_query_build.py first"; exit 1; }
M=$CH3/results/ppp_unified/manifest_v2.tsv
N=$(wc -l < $M); [ "$N" -eq 7631 ] || { echo "REFUSED: manifest has $N rows"; exit 1; }
D=$(which diamond); echo "diamond: $D"; $D --version
echo "queries: $(grep -c '^>' $Q)"
: > $W/all.faa
while IFS=$'\t' read -r B DIR; do
  F="$DIR/$B.faa"
  [ -s "$F" ] && sed "s/^>/>${B}|/" "$F" >> $W/all.faa
done < "$M"
echo "proteins: $(grep -c '^>' $W/all.faa)"
diamond makedb --in $W/all.faa -d $W/db --threads 16 --quiet
diamond blastp -q $Q -d $W/db -o $W/nitrogen_hits.tsv \
  --outfmt 6 qseqid sseqid pident length evalue qlen slen --evalue 1e-5 \
  --max-target-seqs 100000 --more-sensitive --threads 16 --quiet
echo "nitrogen hits: $(wc -l < $W/nitrogen_hits.tsv)"
diamond blastp -q $CH3/results/pangenome/control_gh20.faa -d $W/db -o $W/control_gh20.tsv \
  --outfmt 6 qseqid sseqid pident length evalue qlen slen --evalue 1e-5 \
  --max-target-seqs 100000 --more-sensitive --threads 16 --quiet
echo "control hits: $(wc -l < $W/control_gh20.tsv)"
/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3 $CH3/scripts/nitrogen_unified_report.py
rm -f $W/db.dmnd $W/all.faa
