#!/bin/bash
#SBATCH --job-name=optA_outgroup
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/optionA_outgroup/optA_%j.log
PY=/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
DM=/bigdata/stajichlab/lshad003/condaenvs/diamond/bin/diamond
S=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/scripts/optionA_outgroup.py
W=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/optionA_outgroup
$PY $S prep || exit 1
$DM makedb --in $W/ref_60.faa -d $W/ref_60 --threads 16 || exit 1
$DM blastp -q $W/outgroup.faa -d $W/ref_60 -o $W/outgroup_vs_ref60.tsv --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore --max-target-seqs 1 --evalue 1e-5 --sensitive --threads 16 || exit 1
$PY $S summary > $W/summary.txt || exit 1
cat $W/summary.txt
