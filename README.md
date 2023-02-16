# README #

Author: David Rubin
Requires pystan

python ../calib.py paramfile.txt > log_read.txt

python ../slurm_queue.py A[BCDE]

python ../find_bad.py 1

python ../find_best.py

python convert_to_standards.py  filt_iter=3_more_CALSPEC_10-20_not_blinded_fundoffset_NERSC | tail &


import glob
import subprocess
for dr in glob.glob("LOO_*NERSC"):
     subprocess.getoutput("cd " + dr + "\npython ../find_bad.py 1\npython ../slurm_queue.py AB 1 40")



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


plot_relative_standards_txt.py


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


diff gd71_stiswfcnic_003_air.ascii  GD71.ascii

diff g191b2b_stiswfcnic_003_air.ascii  G191B2B.ascii

diff gd153_stiswfcnic_003_air.ascii  GD153.ascii

diff feige34_stis_006_air.ascii  Feige34.ascii

diff feige110_stisnic_008_air.ascii  Feige110.ascii

diff bd_75d325_stis_005_air.ascii  BD+75325.ascii

diff gj7541a_stis_004_air.ascii  EG131.ascii

diff p177d_stisnic_008_air.ascii  P177D.ascii

diff p330e_stiswfcnic_003_air.ascii  P330E.ascii

diff lds749b_stisnic_008_air.ascii  LDS749B.ascii

diff hd031128_stis_005_air.ascii  HD031128.ascii

diff hd074000_stis_005_air.ascii  HD074000.ascii

diff hz4_stis_007_air.ascii  HZ4.ascii

diff hz44_stis_006_air.ascii  HZ44.ascii

diff hd93521_stis_006_air.ascii  HD93521.ascii

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

In filtered_extractions:

03-03/ # Used in sort_from_photometric_nights.py but checks against Pnights.txt. So maybe this is all nights? 34746 files, so probably phot+non-phot. All 038_100 files

sorted/ # Made by sort_from_photometric_nights.py

040-100/

Gregs_cal_set_including_nonphoto/

Gregs_cal_set_only_nonphoto/ # Made by make_Gregs_set_only_nonphoto.py from Gregs_cal_set_including_nonphoto and Gregs_cal_set


Gregs_cal_set_only_nonphoto_notflagged/


039-100/

Gregs_cal_set/


Gregs_set/


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

compute_basis.py calls LBLRTM through TellFit. Installs from Git (not pip) under Python2, with something recent about changes for Python3 compatibility. On David's laptop, has to run with sudo. Locks are in ~/.TelFit.

atmosphere_fit_lbl.py # Makes atmosphere model

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Solving MFR network:

python step3_make_synth_MFRs_to_include_short.py
python step3B_solve_mfr.py 2
python step3C_solve_mfr.py whatever.pickle 2000
python step4_apply_mfr.py

Setting up calibration run:

python step1_find_targets.py
python step1_dummy_targets.py

After running on HPC:

python step3_rsync_from_hpc.py tmp.sh SNeII_nights_calib
source tmp.sh

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
MFR filters:

F1 is bluest (generally not used)	3971A
F2 is used (V)					5853A
F3 is used					7252A
F4 is used					8409A
F5 is reddest (not used, fringing)	9458A

grep 12_123 ~aldering/Cosmo_Analysis/BLACKSTONE/MFRvals.txt 
12_123_027_003  1.053   0.763    0.029    0.294     0.041
12_123_027_003  1.053   0.763    0.029    0.294     0.041

Airmass
Scalar ratio
Scalar uncertainty
Magnitude
Magnitude Uncertainty
