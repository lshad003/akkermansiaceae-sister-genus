#!/bin/bash
#SBATCH --job-name=nvi_full
#SBATCH --partition=stajichlab
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=7-00:00:00
#SBATCH --output=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/novinvenio_full/logs/nvi_full_%j.out
# NovInvenio phase 1: 17 NOVEL DISCOVERY_TARGET vs 24 AKK DISCOVERY_OUT, novelty_discovery mode.
module load nextflow/26.04.6
OUT=/bigdata/stajichlab/lshad003/ch3-chitin-evolution/results/novinvenio_full
NI_REV=34afbd0af05bf7a8ed12ec8f9d6ffcc3622a699f
export NXF_SINGULARITY_CACHEDIR=/bigdata/stajichlab/lshad003/.singularity_cache
mkdir -p $NXF_SINGULARITY_CACHEDIR
cd $OUT
nextflow pull stajichlab/NovInvenio -r $NI_REV
[ -f $HOME/.nextflow/assets/.repos/stajichlab/NovInvenio/clones/$NI_REV/conf/ucr_hpcc_slurm.config ] || { echo "REFUSED: pinned NovInvenio checkout not found"; exit 1; }
NI_DIR=$HOME/.nextflow/assets/.repos/stajichlab/NovInvenio/clones/$NI_REV
nextflow run stajichlab/NovInvenio -r $NI_REV \
    -profile slurm,singularity \
    -c $NI_DIR/conf/ucr_hpcc_slurm.config \
    -c /bigdata/stajichlab/lshad003/ch3-chitin-evolution/scripts/novinvenio_full.config \
    -work-dir $OUT/work \
    -resume \
    --config $OUT/samples.csv \
    --data_dir $OUT \
    --project novinvenio_full \
    --outdir $OUT/nf_results \
    --cluster_tool novelty_discovery \
    --run_tool diamond \
    --pfam_hmm /srv/projects/db/pfam/2026-01-27-Pfam38.2/Pfam-A.hmm \
    --swissprot_dmnd /srv/projects/db/Uniprot/2025_03/uniprot_sprot.dmnd \
    --max_cpus 16
