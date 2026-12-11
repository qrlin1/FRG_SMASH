#!/bin/bash
  
sqrts=$1

for i in {1..400}
do
        sbatch sbatch_boost_file_fpl.sh $sqrts $i
        wait
done
