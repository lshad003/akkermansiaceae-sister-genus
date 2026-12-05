#!/bin/bash
# Nitrogen domain search HMMs: Pfam Gln-synt_C, Gln-synt_N, GSIII_N, Glu_synthase, Glu_syn_central, ELFV_dehydrog, ELFV_dehydrog_N from InterPro with name and GA checks
# Source: scripts/gs_domain_hmms.sh
# Output: results/gs_domains/nitrogen_pfam.hmm
# Fetch Pfam HMMs for the nitrogen-assimilation domain search from InterPro and concatenate
# them: Gln-synt_C PF00120, Gln-synt_N PF03951, GSIII_N PF12437 (glutamine synthetase);
# Glu_synthase PF01645, Glu_syn_central PF04898 (GltB); ELFV_dehydrog PF00208,
# ELFV_dehydrog_N PF02812 (glutamate dehydrogenase family). Refuses if a download fails, the
# NAME line differs, or the model has no GA threshold. Writes results/gs_domains/nitrogen_pfam.hmm.
W=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/gs_domains
mkdir -p $W
: > $W/nitrogen_pfam.hmm.tmp
for P in Gln-synt_C:PF00120 Gln-synt_N:PF03951 GSIII_N:PF12437 Glu_synthase:PF01645 Glu_syn_central:PF04898 ELFV_dehydrog:PF00208 ELFV_dehydrog_N:PF02812; do
  N=${P%%:*}; A=${P##*:}
  curl -s -f "https://www.ebi.ac.uk/interpro/api/entry/pfam/$A?annotation=hmm" -o $W/_$A.raw || { echo "REFUSED: download failed for $A"; rm -f $W/_*.raw $W/*.tmp; exit 1; }
  if gzip -t $W/_$A.raw 2>/dev/null; then gunzip -c $W/_$A.raw > $W/_$A.hmm; else cp $W/_$A.raw $W/_$A.hmm; fi
  G=$(grep -m1 "^NAME " $W/_$A.hmm | awk '{print $2}')
  [ "$G" = "$N" ] || { echo "REFUSED: $A NAME is '$G', expected $N"; rm -f $W/_*.raw $W/_*.hmm $W/*.tmp; exit 1; }
  grep -q "^GA " $W/_$A.hmm || { echo "REFUSED: $A has no GA line"; rm -f $W/_*.raw $W/_*.hmm $W/*.tmp; exit 1; }
  echo "$A $N $(grep -m1 '^LENG ' $W/_$A.hmm) $(grep -m1 '^GA ' $W/_$A.hmm)"
  cat $W/_$A.hmm >> $W/nitrogen_pfam.hmm.tmp
  rm -f $W/_$A.raw $W/_$A.hmm
done
mv $W/nitrogen_pfam.hmm.tmp $W/nitrogen_pfam.hmm
echo "written $W/nitrogen_pfam.hmm ($(grep -c '^NAME ' $W/nitrogen_pfam.hmm) models)"
