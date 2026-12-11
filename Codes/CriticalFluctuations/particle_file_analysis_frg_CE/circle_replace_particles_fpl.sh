#!/bin/bash

if [ "$#" -ne 3 ]; then
    echo "Usage: $0 <number_of_jobs>"
    exit 1
fi

sqrts=$1
particle=$2
NUM_JOBS=$3

for ((i=1; i<=NUM_JOBS; i++)); do
    sbatch sbatch_replace_particles_fpl.sh $sqrts $particle $i
#    echo "Submitted job $i of $NUM_JOBS (running in background)"
done

#echo "All $NUM_JOBS jobs submitted!"
