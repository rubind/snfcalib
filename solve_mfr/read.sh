#!/bin/bash
#SBATCH --job-name=example
#SBATCH --partition=shared
#SBATCH --time=0-3:00:00 ## time format is DD-HH:MM:SS
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G # Memory per node my job requires
#SBATCH --error=phot-%A.err # %A - filled with jobid, where to write the stderr
#SBATCH --output=phot-%A.out # %A - filled with jobid, wher to write the stdout
source ~/.bash_profile
cd /home/drubin/nfs_fs02/snf-calib/solve_mfr
python ../step3B_solve_mfr.py 124 10
