#!/bin/bash
#SBATCH --job-name=pppann
#SBATCH --partition=short
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/logs/pppann_%j.out
module load hmmer/3.3.2
CH3=/bigdata/stajichlab/lshad003/ch3-chitin-evolution
Q=$CH3/results/pangenome/ppp_trio.faa
DB=$CH3/db/pfam37/Pfam-A.hmm
W=$CH3/results/ppp_query_annotation
mkdir -p $W

[ -s "$Q" ] || { echo "REFUSED: missing $Q"; exit 1; }
[ -s "$DB" ] || { echo "REFUSED: missing $DB"; exit 1; }
echo "queries: $(grep -c '^>' $Q)"
grep "^>" $Q
hmmscan -h | head -2

hmmscan --domtblout $W/ppp_trio_pfam.domtbl -E 1e-5 --cpu 8 -o /dev/null $DB $Q
echo "rows: $(grep -vc '^#' $W/ppp_trio_pfam.domtbl)"
echo
echo "=== best domains per query ==="
awk '!/^#/ {printf "%-40s %-22s %-12s %10s %8s\n", $4, $1, $2, $7, $13}' $W/ppp_trio_pfam.domtbl \
  | sort -k1,1 -k4,4g | awk '!seen[$1]++ || c[$1]++ < 3'
