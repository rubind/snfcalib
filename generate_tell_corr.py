from astropy.io import fits
import glob
from DavidsNM import miniLM_new
from FileRead import readcol
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import interp1d
import tqdm

def modelfn(P, passdata):
    [all_obs, all_airmasses] = passdata[0]
    
    all_model = []
    for i in range(len(all_obs)):
        model = 
        model *= 10.**(-0.4*(all_airmasses[i]*P)**p)
        
        all_model.append(model)
    all_model = np.array(all_model)

def pullfn(P, passdata):
    all_model = modelfn(P, passdata)
    [all_obs, all_airmasses] = passdata[0]

    resid = all_obs - all_model
    return resid.flatten()


all_standard_fns = {}

for fl in glob.glob("*/standards_txt/*txt"):
    [x, y] = readcol(fl, 'ff')
    ifn = interp1d(x, y, kind = 'linear')
    all_standard_fns[fl.split("/")[-1]] = ifn

for nt in tqdm.tqdm(glob.glob("*/*")):
    all_obs = []
    all_airmasses = []
    all_fls = []

    for fl in glob.glob(nt + "/*02*fits"):
        f = fits.open(fl)
        dat = f[1].data/all_standard_fns[]
        f.close()

        dat = dat[inds]

        all_obs.append(dat)
        all_airmasses.append(airmass)
        all_fls.append(fl)
        
    
    P, F, NA = miniLM_new()
    
    for fl in all_fls:
        f = fits.open(fl)
        f.writeto()
        f.close()
