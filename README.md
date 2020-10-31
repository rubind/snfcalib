# README #

Author: David Rubin
Requires pystan

python ../calib.py paramfile.txt > log_read.txt

python ../slurm_queue.py A[BCDE]

python ../find_bad.py 1

python ../find_best.py

python convert_to_standards.py  filt_iter=3_more_CALSPEC_10-20_not_blinded_fundoffset_NERSC | tail &