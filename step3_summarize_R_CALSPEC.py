from FileRead import readcol
import numpy as np
import matplotlib.pyplot as plt
import glob
from FileRead import read_param, writecol

wvs = []
Rs = []

for fl in np.sort(glob.glob("filt_iter=3_more_CALSPEC_6-21_not_blinded_fundoffset_bin40_NERSC/log*[0-9].txt")):
    wvs.append(read_param(fl, "Wavelength"))
    Rs.append(read_param(fl, "R_inter_fund_offsets"))

writecol("R_CALSPEC_vs_wave_binned40.txt", [wvs, Rs])
