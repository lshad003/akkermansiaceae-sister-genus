#!/bin/bash
# Nitrogen panel queries: E. coli K-12 glnA, glnK, glnE, amtB, glnB, glnD fetched from UniProt with gene-name check
# Source: scripts/nitrogen_panel_queries.sh
# Output: results/nitrogen_panel/panel_query_map.tsv
# Fetch E. coli K-12 reference proteins for the nitrogen panel from UniProt: glnA (type I
# glutamine synthetase), glnK, glnE, amtB, plus glnB and glnD as outside queries for genes
# already searched with Amphibiicola queries. Writes results/nitrogen_panel/panel_query.faa
# and panel_query_map.tsv. Refuses if a download fails or a header lacks the expected gene.
W=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/nitrogen_panel
mkdir -p $W
: > $W/panel_query.faa.tmp
printf "query\tgene\taccession\tlength_aa\n" > $W/panel_query_map.tsv.tmp
for P in glnA:P0A9C5 glnK:P0AC55 glnE:P30870 amtB:P69681 glnB:P0A9Z1 glnD:P27249; do
  G=${P%%:*}; A=${P##*:}
  curl -s -f "https://rest.uniprot.org/uniprotkb/$A.fasta" -o $W/_$A.fa || { echo "REFUSED: download failed for $A"; rm -f $W/*.tmp $W/_*.fa; exit 1; }
  head -1 $W/_$A.fa | grep -q "GN=$G " || { echo "REFUSED: $A header lacks GN=$G: $(head -1 $W/_$A.fa)"; rm -f $W/*.tmp $W/_*.fa; exit 1; }
  L=$(grep -v '^>' $W/_$A.fa | tr -d '\n' | wc -c)
  printf ">ecoli_%s\n" $G >> $W/panel_query.faa.tmp
  grep -v '^>' $W/_$A.fa >> $W/panel_query.faa.tmp
  printf "ecoli_%s\t%s\t%s\t%s\n" $G $G $A $L >> $W/panel_query_map.tsv.tmp
  echo "$G $A $L aa: $(head -1 $W/_$A.fa | cut -c1-90)"
  rm -f $W/_$A.fa
done
mv $W/panel_query.faa.tmp $W/panel_query.faa
mv $W/panel_query_map.tsv.tmp $W/panel_query_map.tsv
echo "written $W/panel_query.faa and panel_query_map.tsv"
