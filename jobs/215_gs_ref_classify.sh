#!/bin/bash
# Glutamine synthetase classification: DIAMOND 2.2.6 --more-sensitive, E <= 1e-5, every GS protein against the type I, II and III references
# Source: scripts/gs_ref_classify.sh
# Output: results/gs_refs/gs_refs_hits.tsv
#SBATCH --job-name=gsRef
#SBATCH --partition=short
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/logs/gsRef_%j.out
#SBATCH --error=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/logs/gsRef_%j.err
# Classify every glutamine synthetase protein from the domain search by its best hit among
# reviewed bacterial type I, II and III references (scripts/gs_ref_fetch.sh).
# DIAMOND 2.2.6 blastp --more-sensitive, E <= 1e-5. Helper: scripts/gs_ref_classify.py.
module load diamond/2.2.6
CH3=/bigdata/stajichlab/lshad003/ch3-chitin-evolution
W=$CH3/results/gs_refs
PY=/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
[ -s $W/gs_refs.faa ] || { echo "REFUSED: run scripts/gs_ref_fetch.sh first"; exit 1; }
$PY $CH3/scripts/gs_ref_classify.py extract || exit 1
diamond makedb --in $W/gs_refs.faa -d $W/refs --quiet
diamond blastp -q $W/gs_proteins.faa -d $W/refs -o $W/gs_refs_hits.tsv \
  --outfmt 6 qseqid sseqid pident length evalue bitscore qlen qstart qend \
  --evalue 1e-5 --max-target-seqs 25 --more-sensitive --threads 8 --quiet
echo "hits: $(wc -l < $W/gs_refs_hits.tsv)"
$PY $CH3/scripts/gs_ref_classify.py report
rm -f $W/refs.dmnd
