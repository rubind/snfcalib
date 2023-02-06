import pickle
import numpy as np
from subprocess import getoutput
from FileRead import readcol

n_night = 20
n_targ = 20
n_stars_per_targ_filt = 5
filts = ["122", "123", "124"]

true_mags = {}
true_xs = {}
true_ys = {}

for targ in range(n_targ):
    for filt in filts:
        true_mags[("%03i" % targ, filt)] = np.random.random(size = n_stars_per_targ_filt)*2 - 5.
        true_xs[("%03i" % targ, filt)] = np.random.random(size = n_stars_per_targ_filt)*1000
        true_ys[("%03i" % targ, filt)] = np.random.random(size = n_stars_per_targ_filt)*1000
        

getoutput("rm -fr MFR_phot")

[nights] = readcol("../filtered_extractions/Pnights_incomplete.txt", 'a')
if len(nights) > n_night:
    print("Real file found!")
    assert 0
    
f = open("../filtered_extractions/Pnights_incomplete.txt", 'w')

for night in range(n_night):
    if np.random.random() < 0.5:
        f.write("10_%03i" % night + '\n')
    
    wd = "MFR_phot/10/%03i/" % night
    getoutput("mkdir -p " + wd)

    for target in range(n_targ):
        airmass = np.random.random() + 1
        
        for filt in filts:
            
            pfl = ("10_%03i" % night) + "_" + ("%03i" % target) + "_003_1_" + filt + "_000_03-00_000.pickle"
            
            all_instr_mags = true_mags[("%03i" % target, filt)]
            
            this_data = dict(nights = ["10_%03i" % night]*n_stars_per_targ_filt,
                             objects = ["%03i" % target]*n_stars_per_targ_filt,
                             airmasses = [airmass]*n_stars_per_targ_filt,
                             exptimes = [1.0]*n_stars_per_targ_filt,
                             xs = true_xs[("%03i" % target, filt)],
                             ys = true_ys[("%03i" % target, filt)],
                             fluxes = 10.**(-0.4*(all_instr_mags + np.random.normal(size = n_stars_per_targ_filt)*0.02 + airmass*0.05)),
                             )
            this_data["dfluxes"] = this_data["fluxes"]/50.
            this_data["fluxes"] += np.random.normal(size = n_stars_per_targ_filt)*this_data["dfluxes"]
            
            pickle.dump(this_data, open(wd + pfl, 'wb'))
            
f.close()
