#!/bin/bash -l
 
# load Singularity
module load singularity
module load openmpi/4.1.4
 

export singularityDir=/home/565/jug565/

# Define the container to use
#export containerImage=$singularityDir/underworld-215.sif
export containerImage=$singularityDir/underworld2_2.17.1-gadi.sif
 
env
cat timed_model.py
echo ""
echo "---------- Running Job ----------"
echo ""
export TIME_LAUNCH_MPI=`date +%s%N | cut -b1-13`
#$PBS_NCPUS vs $NTASKS
mpiexec -n $NTASKS singularity exec -B /opt/pbs/default/lib/,/half-root/ --bind /lib64:/glib64 \
  $containerImage \
  bash -c "TIME_LAUNCH_PYTHON=\`date +%s%N | cut -b1-13\` LD_LIBRARY_PATH=/apps/openmpi/4.1.4/lib:/glib64:$LD_LIBRARY_PATH python3 timed_model.py"
