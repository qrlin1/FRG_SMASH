#!/bin/bash
#SBATCH --job-name=neutrons-array
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=128G
#SBATCH --cpus-per-task=1
#SBATCH --output=neutrons_%A_%a.out
#SBATCH --error=neutrons_%A_%a.err
#SBATCH --partition=long
#SBATCH --time=0-24:00:00

# 设置路径
export LUSTRE_HOME=/lustre/hyihp/$USER
export CONTAINER=/lustre/hyihp/jhammelm/smash_container_latest.sif
sqrts=$1
python_script="cal_other_baryons_timeevol_GCE_parallel.py"

singularity exec $CONTAINER python3 $LUSTRE_HOME/hamm/Codes/CriticalFluctuations/particle_file_analysis_frg_GCE/${python_script} $sqrts --start 201 --end 300
