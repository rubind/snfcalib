from FileRead import readcol, writecol
from numpy import *
import glob
import sys
import subprocess
import tqdm
from astropy.io import fits

for basepath in sys.argv[1:]:
    print("Reading individual logs!")
    
    val = array([], dtype=float64)
    err = array([], dtype=float64)
    wv = array([], dtype=float64)
    st = []

    for lg in tqdm.tqdm(glob.glob(basepath + "/log_*.txt")):
        if lg.count("log_resid") == 0:
            [v, e, s, w] = readcol(lg, 'ffaf')
            val = concatenate((val, v))
            err = concatenate((err, e))
            wv = concatenate((wv, w))
            st.extend([item.replace("b'", "").replace("'", "") for item in s])
    
        
    st = array(st)
    standards = {}
    
    for s in unique(st):
        print(s)
        standards[s] = []

    for i in range(len(val)):
        print(i)
    
    subprocess.getoutput("rm -fr " + basepath + "/standards_txt")
    subprocess.getoutput("mkdir " + basepath + "/standards_txt")
    subprocess.getoutput("rm -fr " + basepath + "/standards_fits")
    subprocess.getoutput("mkdir " + basepath + "/standards_fits")

    calibrate_these_targets = subprocess.getoutput("grep calibrate_these_targets " + basepath + "/paramfile.txt").split(None)


    for key in tqdm.tqdm(standards):
        if calibrate_these_targets.count(key) == 0 and key != "BinTableHDU":
            inds = where(st == key)
            x = wv[inds]
            y = val[inds]
            dy = err[inds]
            
            inds = argsort(x)
            x = x[inds]
            y = y[inds]
            dy = dy[inds]
        
            writecol(basepath + "/standards_txt/" + key + ".txt", [x, y, dy])

            f = fits.open("standards/LTT9239.fits")
            f[1].header["OBJECT"] = key
            f[1].data = concatenate((f[1].data, f[1].data, f[1].data))
            f[1].data = f[1].data[:len(x)]

            f[1].data["WAVELENGTH"] = x
            AB_scale = 10**(-0.4*(f[1].header["ABMAG0"] - 2.5*log(2.99792458e18)))
            AB_ref = AB_scale/x**2.

            f[1].data["ABMAG"] = -2.5*log10(y*1e-15/AB_ref)
            f[1].data["FLUX"] = y*1e-15
            f[1].data["FWHM"] = ones(len(y), dtype=float64)*3.

            f.writeto(basepath + "/standards_fits/" + key + ".fits")
            f.close()

