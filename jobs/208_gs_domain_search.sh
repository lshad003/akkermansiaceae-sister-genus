#!/bin/bash
# Nitrogen domain search: hmmsearch 3.4 --cut_ga of the seven Pfam models against the 740 Akkermansiaceae proteomes
# Source: scripts/gs_domain_search.sh
# Output: results/gs_domains/gs_domains.domtbl
#SBATCH --job-name=gsDom
#SBATCH --partition=epyc
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/logs/gsDom_%j.out
#SBATCH --error=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/logs/gsDom_%j.err
# hmmsearch --cut_ga of seven Pfam models (glutamine synthetase, GltB, glutamate
# dehydrogenase family) against the 740 Akkermansiaceae proteomes. HMMs:
# scripts/gs_domain_hmms.sh. Database: scripts/gs_domain_build_db.py. Report:
# scripts/gs_domain_report.py.
module load hmmer
CH3=/bigdata/stajichlab/lshad003/ch3-chitin-evolution
W=$CH3/results/gs_domains
H=$W/nitrogen_pfam.hmm
PY=/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
[ -s "$H" ] || { echo "REFUSED: $H missing; run scripts/gs_domain_hmms.sh first"; exit 1; }
hmmsearch -h | head -2
$PY $CH3/scripts/gs_domain_build_db.py || { echo "REFUSED: database build failed"; exit 1; }
hmmsearch --cut_ga --cpu 16 --noali -o /dev/null --domtblout $W/gs_domains.domtbl $H $W/akkfam.faa
echo "domain hits: $(grep -vc '^#' $W/gs_domains.domtbl)"
$PY $CH3/scripts/gs_domain_report.py
rm -f $W/akkfam.faa
