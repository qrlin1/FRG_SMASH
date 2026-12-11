#!/bin/bash
#SBATCH --job-name=b-50
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --cpus-per-task=1
#SBATCH --output=/dev/null  
#SBATCH --error=/dev/null
#SBATCH --partition=long
#SBATCH --time=0-12:00:00

export LUSTRE_HOME=/lustre/hyihp/$USER
#export CONTAINER=${LUSTRE_HOME}/containers/smash-3.2-max.sif
export CONTAINER=/lustre/hyihp/jhammelm/smash_container_latest.sif

SQRTS=$1
FOLD=$2
OUTPUT_DIR=$LUSTRE_HOME/hamm/CriticalFluctuations_frg/energyscan/${SQRTS}/${FOLD}

mkdir -p $OUTPUT_DIR

#exec > ${OUTPUT_DIR}/gen_${SLURM_JOB_ID}.out 2> ${OUTPUT_DIR}/gen_${SLURM_JOB_ID}.err

echo "Job started at: $(date)"
echo "Output directory: $OUTPUT_DIR"

singularity exec $CONTAINER smash -i $LUSTRE_HOME/hamm/CriticalFluctuations_frg/config/config_sphere_init_s-${SQRTS}.yaml \
                                             -o $OUTPUT_DIR

echo "Job finished at: $(date)"
wait
