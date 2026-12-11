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

singularity exec $CONTAINER python3 $LUSTRE_HOME/hamm/Codes/CriticalFluctuations/particle_file_analysis_frg/multi_folder_collision_analyzer.py $sqrts

wait
