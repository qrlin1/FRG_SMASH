#!/bin/bash
#SBATCH --job-name=cumulants
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=5G
#SBATCH --cpus-per-task=1
#SBATCH --output=./samples/gen_%j.out
#SBATCH --error=./samples/gen_%j.err
#SBATCH --partition=main
#SBATCH --time=0-02:00:00

export LUSTRE_HOME=/lustre/hyihp/$USER
export SLURM_WORKING_DIR=$LUSTRE_HOME
export CONTAINER=${LUSTRE_HOME}/smash-2.2-jammy_2022.10.05.sif

singularity exec $CONTAINER python3 RunCumulantsSamples.py
wait
