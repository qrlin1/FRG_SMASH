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
#SBATCH --array=0-3

# 设置路径
export LUSTRE_HOME=/lustre/hyihp/$USER
export CONTAINER=/lustre/hyihp/jhammelm/smash_container_latest.sif
sqrts=$1
script_num=${SLURM_ARRAY_TASK_ID}
python_script="cal_neutrons_timeevol_fpl_GCE_cutp_${script_num}.py"

#echo "Running $python_script (array task $script_num)"
singularity exec $CONTAINER python3 $LUSTRE_HOME/hamm/Codes/CriticalFluctuations/particle_file_analysis_frg_GCE/${python_script} $sqrts
