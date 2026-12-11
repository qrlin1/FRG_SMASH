#!/bin/bash
#SBATCH --job-name=sample_particles
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=5G
#SBATCH --cpus-per-task=1
#SBATCH --output=./gen_%j.out
#SBATCH --error=./gen_%j.err
#SBATCH --partition=long
#SBATCH --time=0-12:00:00

export LUSTRE_HOME=/lustre/hyihp/$USER
export SLURM_WORKING_DIR=$LUSTRE_HOME
export CONTAINER=${LUSTRE_HOME}/smash-2.2-jammy_2022.10.05.sif
export JULIA_DEPOT_PATH=$LUSTRE_HOME/julia_dir


# singularity exec $CONTAINER julia $LUSTRE_HOME/Codes/CriticalFluctuations/analysis/search_for_pairs_mod.jl $particle $sqrts
singularity exec $CONTAINER python3 $LUSTRE_HOME/hamm/Codes/CriticalFluctuations/analysis/write_particle_cumulants.py
wait
