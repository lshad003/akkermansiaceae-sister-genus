#!/bin/bash
# Gene-tree test step 2: MAFFT 7.505 --auto, trimAl 1.5.1 -automated1, IQ-TREE 2.2.2.6 ModelFinder with 1,000 UFBoot and 1,000 SH-aLRT; one tree per family, SLURM array of 6
# Source: scripts/cazy_genetrees.sbatch
# Output: results/cazy_genetrees/GH20.treefile
#SBATCH --job-name=cazy_gt
#SBATCH --array=0-5
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00
#SBATCH --output=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/logs/cazy_gt_%A_%a.out
# Gene-tree test, step 2: one gene tree per CAZy family from extract_cazy_domains.py output.
# MAFFT 7.505 (--auto), trimAl 1.5.1 (-automated1), IQ-TREE 2.2.2.6 (ModelFinder,
# 1,000 ultrafast bootstrap and 1,000 SH-aLRT replicates), same IQ-TREE version as the
# species phylogeny.
module load mafft/7.505 trimal/1.5.1 iqtree/2.2.2.6
FAMS=(GH16_3 GH20 GH29 GH33 GH35 GH95)
F=${FAMS[$SLURM_ARRAY_TASK_ID]}
D=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/cazy_genetrees
IN=$D/$F.domains.faa
if [ ! -s $IN ]; then echo "REFUSED: missing $IN"; exit 1; fi
N=$(grep -c ">" $IN)
if [ $N -lt 4 ]; then echo "REFUSED: $F has $N sequences, fewer than 4"; exit 1; fi
IQ=$(command -v iqtree2 || command -v iqtree)
if [ -z "$IQ" ]; then echo "REFUSED: no IQ-TREE binary after module load"; exit 1; fi
echo "family $F, $N domains"
mafft --version 2>&1 | head -1
trimal --version 2>&1 | head -1
$IQ --version 2>&1 | head -1
mafft --auto --thread $SLURM_CPUS_PER_TASK $IN > $D/$F.aln.faa 2> $D/$F.mafft.log
if [ ! -s $D/$F.aln.faa ]; then echo "REFUSED: MAFFT produced no alignment"; exit 1; fi
trimal -in $D/$F.aln.faa -out $D/$F.trim.faa -automated1
if [ ! -s $D/$F.trim.faa ]; then echo "REFUSED: trimAl produced no alignment"; exit 1; fi
$IQ -s $D/$F.trim.faa -m MFP -B 1000 -alrt 1000 -T $SLURM_CPUS_PER_TASK --prefix $D/$F -redo
echo "done $F"
