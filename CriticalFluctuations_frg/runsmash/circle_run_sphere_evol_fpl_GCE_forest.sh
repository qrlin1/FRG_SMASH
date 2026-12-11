#!/bin/bash

if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <number_of_jobs>"
    exit 1
fi

sqrts=$1
NUM_JOBS=$2

for ((i=1; i<=NUM_JOBS; i++)); do
    sbatch run_sphere_evol_fpl_GCE_forest.sh $sqrts $i
    #echo "Submitted job $i of $NUM_JOBS (running in background)"
done

#echo "All $NUM_JOBS jobs submitted!"
