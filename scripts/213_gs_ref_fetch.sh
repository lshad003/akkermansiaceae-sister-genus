#!/bin/bash
# Glutamine synthetase references: reviewed bacterial glnA (type I) and glnII (type II), Q5LGP1 (type III, PDB 3O6X); P15623 and Q05650 relabeled type III
# Source: scripts/gs_ref_fetch.sh
# Output: results/gs_refs/gs_refs.faa
# Fetch glutamine synthetase references from UniProt: reviewed bacterial glnA (type I, first
# 100) and glnII (type II); Q5LGP1 (Bacteroides fragilis GlnN, type III structure PDB 3O6X).
# Two reviewed glnA entries are type III enzymes listed under glnA: P15623 (GLNA3_BACFR, 729 aa)
# and Q05650 (GLNA3_BUTFI, 700 aa); relabeled typeIII (see results/ms_checks/gs_ref_diagnose.txt).
# Refuses if a set is empty, a header lacks "lutamine synthetase", Q5LGP1 is not 729 aa, the two
# relabeled entries are missing or not 729 and 700 aa, or any typeI reference of 600 aa or more
# remains. Writes results/gs_refs/gs_refs.faa and ref_lengths.tsv.
W=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/gs_refs
mkdir -p $W
: > $W/gs_refs.faa.tmp
fail() { echo "REFUSED: $1"; rm -f $W/_*.fa $W/*.tmp; exit 1; }
add() {
  B=$(grep '^>' $2 | grep -vc 'lutamine synthetase')
  [ "$B" -eq 0 ] || { grep '^>' $2 | grep -v 'lutamine synthetase' | head -5; fail "$1 headers are not glutamine synthetase"; }
  sed "s/^>[a-z][a-z]|\([^|]*\)|.*/>${1}|\1/" $2 >> $W/gs_refs.faa.tmp
}
for P in typeI:glnA typeII:glnII; do
  T=${P%%:*}; G=${P##*:}
  curl -s -f "https://rest.uniprot.org/uniprotkb/search?query=gene_exact:${G}%20AND%20reviewed:true%20AND%20taxonomy_id:2&format=fasta&size=100" -o $W/_$G.fa || fail "download failed for $G"
  N=$(grep -c '^>' $W/_$G.fa)
  [ "$N" -gt 0 ] || fail "no reviewed bacterial $G entries"
  add $T $W/_$G.fa
  echo "$T $G: $N reviewed bacterial entries"
done
curl -s -f "https://rest.uniprot.org/uniprotkb/Q5LGP1.fasta" -o $W/_Q5LGP1.fa || fail "download failed for Q5LGP1"
L=$(grep -v '^>' $W/_Q5LGP1.fa | tr -d '\n' | wc -c)
[ "$L" -eq 729 ] || fail "Q5LGP1 is $L aa, expected 729"
add typeIII $W/_Q5LGP1.fa
for A in P15623 Q05650; do
  [ "$(grep -cx ">typeI|$A" $W/gs_refs.faa.tmp)" -eq 1 ] || fail "$A not found once among typeI references"
  sed -i "s/^>typeI|$A\$/>typeIII|$A/" $W/gs_refs.faa.tmp
done
awk '/^>/{if(h!="")print h"\t"n; h=substr($0,2); n=0; next}{n+=length($0)}END{if(h!="")print h"\t"n}' $W/gs_refs.faa.tmp > $W/ref_lengths.tsv
[ "$(awk -F'\t' '$1=="typeIII|P15623"{print $2}' $W/ref_lengths.tsv)" = "729" ] || fail "P15623 is not 729 aa"
[ "$(awk -F'\t' '$1=="typeIII|Q05650"{print $2}' $W/ref_lengths.tsv)" = "700" ] || fail "Q05650 is not 700 aa"
[ "$(awk -F'\t' 'index($1,"typeI|")==1 && $2>=600' $W/ref_lengths.tsv | wc -l)" -eq 0 ] || fail "a typeI reference of 600 aa or more remains"
rm -f $W/_*.fa
mv $W/gs_refs.faa.tmp $W/gs_refs.faa
echo "written $W/gs_refs.faa ($(grep -c '^>' $W/gs_refs.faa) sequences)"
grep '^>' $W/gs_refs.faa | cut -d'|' -f1 | sort | uniq -c
