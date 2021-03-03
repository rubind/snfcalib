import pickle
import numpy as np
from DavidsNM import save_img
import sys

all_stan = pickle.load(open(sys.argv[1], 'rb'))
fitsfl_name = sys.argv[1].replace("all_stan", "mag_meas").split(".")[0] + ".fits"
assert sys.argv[1] != fitsfl_name



for key in all_stan:
    print(key)


all_mags = np.zeros([len(all_stan["all_ZP_names"]),
                     len(all_stan["obj_star_unique_enough_nights"])], dtype=np.float64) - np.sqrt(-1.)

for i in range(len(all_stan["fluxes"])):
    all_mags[all_stan["zp_inds"][i], all_stan["obj_star_inds"][i]] = -2.5*np.log10(all_stan["fluxes"][i])

save_img(all_mags, fitsfl_name)



