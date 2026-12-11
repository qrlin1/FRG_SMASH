#!/bin/bash
#SBATCH --job-name=analysis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --cpus-per-task=1
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null
#SBATCH --partition=main
#SBATCH --time=0-02:00:00

export LUSTRE_HOME=/lustre/hyihp/$USER
export CONTAINER=${LUSTRE_HOME}/containers/smash-3.2-max.sif

sqrts=$1
foldernumber=$2

OUTPUT_DIR=$LUSTRE_HOME/hamm/CriticalFluctuations_frg/energyscan/${SQRTS}/${FOLD}

mkdir -p $OUTPUT_DIR

#exec > ${OUTPUT_DIR}/gen_${SLURM_JOB_ID}.out 2> ${OUTPUT_DIR}/gen_${SLURM_JOB_ID}.err

echo "Job started at: $(date)"

singularity exec $CONTAINER python3 $LUSTRE_HOME/hamm/Codes/CriticalFluctuations/particle_file_analysis_frg/boost_particles_fpl.py $sqrts $foldernumber

echo "Job finished at: $(date)"

wait
