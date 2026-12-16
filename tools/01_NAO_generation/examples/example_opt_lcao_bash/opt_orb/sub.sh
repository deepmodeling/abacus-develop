#!/bin/sh
#BSUB -q renxg
#BSUB -oo job.log
#BSUB -n 24
#BSUB -m node151
export OMP_NUM_THREADS=8
EXEC=/path/to/opt_orb_pytorch/main.py
python3 $EXEC > running_stdout.log
