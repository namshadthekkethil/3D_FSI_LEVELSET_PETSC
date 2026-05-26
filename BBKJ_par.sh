#!/bin/sh
# 
# MPICH2 SCRIPT FOR SGE
# To use, change "MPICH2_JOB", "NUM_PROCS" 
# and MYPROG PATH to real values. 
#
# Your job name 
#$ -N MPICH2_JOB
#
# Use current working directory
#$ -cwd
#
# Join stdout and stderr
#$ -j y
#
# pe request for MPICH2. Set your number of processors here. 
# Make sure you use the "mpich" parallel environemnt.
#$ -pe mpich 10
#
# Run job through bash shell
#$ -S /bin/bash
#
MYPROG="/home/charu/Ellipsoid/Spheroid/Fully_developed/AR_0.75/main"
MPICH2_ROOT="/opt/mpich2/gnu"
#
# The following is for reporting only. It is not really needed
# to run the job. It will show up in your output file.
#
echo "NHOSTS(CLUSTER NODES)=$NHOSTS, NSLOTS(TOTAL CORES)=$NSLOTS, TMPDIR/machines=$TMPDIR/machines"
cat $TMPDIR/machines
echo ""
#
#
# Use full pathname to make sure we are using the right mpirun
$MPICH2_ROOT/bin/mpiexec.hydra -n $NHOSTS -f $TMPDIR/machines
$MPICH2_ROOT/bin/mpirun -machinefile $TMPDIR/machines -np $NSLOTS $MYPROG

