#!/bin/bash
#SBATCH --job-name=cumulants-decays
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=40G
#SBATCH --cpus-per-task=1
#SBATCH --output=gen_%j.out
#SBATCH --error=gen_%j.err
#SBATCH --partition=long
#SBATCH --time=0-24:00:00

export LUSTRE_HOME_ME=/lustre/hyihp/$USER
export LUSTRE_HOME=/lustre/hyihp/jhammelm
export SLURM_WORKING_DIR=$LUSTRE_HOME
export CONTAINER=${LUSTRE_HOME}/smash_container_latest.sif

sqrts=$1

singularity exec $CONTAINER python3 $LUSTRE_HOME_ME/hamm/Codes/CriticalFluctuations/particle_file_analysis_frg_GCE/calculate_and_plot_baryon_covariance_final_all.py $sqrts --nfolder 400
wait
