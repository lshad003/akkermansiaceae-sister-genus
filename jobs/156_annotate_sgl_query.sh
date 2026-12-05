#!/bin/bash
#SBATCH --job-name=sglann
#SBATCH --partition=short
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/logs/sglann_%j.out
module load hmmer/3.3.2
CH3=/bigdata/stajichlab/lshad003/ch3-chitin-evolution
Q=$CH3/results/sgl_prevalence/query.faa
DB=$CH3/db/pfam37/Pfam-A.hmm
W=$CH3/results/ppp_query_annotation
mkdir -p $W

[ -s "$Q" ] || { echo "REFUSED: missing $Q"; exit 1; }
[ -s "$DB" ] || { echo "REFUSED: missing $DB"; exit 1; }
grep "^>" $Q
echo "length: $(grep -v '^>' $Q | tr -d '\n' | wc -c) aa"

hmmscan --domtblout $W/sgl_query_pfam.domtbl -E 1e-5 --cpu 8 -o /dev/null $DB $Q
echo "rows: $(grep -vc '^#' $W/sgl_query_pfam.domtbl)"
echo
echo "=== domains ==="
awk '!/^#/ {printf "%-24s %-14s %12s %10s\n", $1, $2, $7, $13}' $W/sgl_query_pfam.domtbl | sort -k3,3g | head
