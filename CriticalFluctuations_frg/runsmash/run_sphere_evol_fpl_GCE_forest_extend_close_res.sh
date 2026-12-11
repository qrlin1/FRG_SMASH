#!/bin/bash
#SBATCH --job-name=b-50
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --cpus-per-task=1
#SBATCH --partition=long
#SBATCH --time=0-12:00:00

export LUSTRE_HOME=/lustre/hyihp/$USER
export LUSTRE_HOME_JAN=/lustre/hyihp/jhammelm
export CONTAINER=${LUSTRE_HOME}/containers/smash-3.2-max.sif
#export CONTAINER=${LUSTRE_HOME_JAN}/smash_container_latest.sif

SQRTS=$1
FOLD=$2
OUTPUT_DIR=$LUSTRE_HOME/hamm/CriticalFluctuations_frg/energyscan/${SQRTS}/${FOLD}

mkdir -p $OUTPUT_DIR

#echo "Job started at: $(date)"
#echo "Output directory: $OUTPUT_DIR"

singularity exec $CONTAINER smash -i $LUSTRE_HOME/hamm/CriticalFluctuations_frg/config/config_sphere_evol_s_frg_GCE_forest_extend_close_res.yaml \
                                  -o $OUTPUT_DIR/critical_only_nucleons_timeevol_GCE_forest_extend_close_res \
		                  -c "Modi: {List: {File_Directory: "$LUSTRE_HOME/hamm/CriticalFluctuations_frg/energyscan/${SQRTS}/${FOLD}"}}" 
		       #           -c "Modi: {List: {Filename: "particle_lists_critical_g-4.0_only_protons_0"}}"  
#		                  -c "Modi: {List: {File_Directory: \"$LUSTRE_HOME/hamm/CriticalFluctuations/energyscan/${SQRTS}/${FOLD}\"}}" \
#                                  -c "Modi: {List: {File_Prefix: \"particle_lists_critical_g-4.0_only_protons_\"}}" \
#                                  -n 

#echo "Job finished at: $(date)"
wait
