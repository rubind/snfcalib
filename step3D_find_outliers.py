import pickle
import numpy as np
import sys
import tqdm
import matplotlib.pyplot as plt
from DavidsNM import save_img

def NMAD(vals):
    return 1.4826*np.median(np.abs(vals - np.median(vals)))

all_stan, fit_params = pickle.load(open(sys.argv[1], 'rb'))


for key in all_stan:
    print("all_stan", key)

for key in fit_params:
    print("fit_params", key)

    

to_sort = []
    
for i in range(len(all_stan["all_instr_mags"])):
    err = all_stan["all_instr_mags"][i] - np.median(fit_params["model_mags"][:,i])

    if np.abs(err) > 1:
        to_sort.append(
            (all_stan["all_ZP_names"][all_stan["all_ZP_inds"][i]], err)
             )
to_sort.sort()

for item in to_sort:
    print(item)
    

        
"""
plt.scatter(fit_params["sig_in"], fit_params["lp__"])
plt.savefig("sig_in.pdf")
plt.close()


atm_k = np.median(fit_params["atm_k"])
zps = np.median(fit_params["zps"], axis = 0)
mags = np.median(fit_params["mags"], axis = 0)

the_mod = []
for i in range(stan_data["n_obs"]):
    the_mod.append(zps[stan_data["zp_inds"][i]] + mags[stan_data["star_inds"][i]] + atm_k*stan_data["obs_airmasses"][i])

print("HACKING ZP WRONG SIGN!!!"*100)
the_mod = np.array(the_mod)

the_resid = stan_data["obs_mags"] - the_mod
the_pulls = the_resid/np.sqrt(stan_data["obs_dmags"]**2. + np.median(fit_params["sig_in"]**2.))

plt.hist(the_pulls, bins = 40)
plt.yscale('log')
plt.savefig("pull_hist.pdf", bbox_inches = 'tight')
plt.close()

assert len(the_pulls) == len(all_stan["all_resids"])
inds = np.where((np.abs(the_pulls) > 10)*(stan_data["incl"] == 1))

all_outl_resid = []
for ind in inds[0]:
    all_outl_resid.append(all_stan["all_resids"][ind])


print("all_outl_resid", len(all_outl_resid))

sqrtn = int(np.ceil(np.sqrt(len(all_outl_resid))))
all_2d = np.zeros([sqrtn*31, sqrtn*31], dtype=np.float64)

for i in range(len(all_outl_resid)):
    j = i % sqrtn
    k = int(np.floor(i/sqrtn))

    all_2d[j*31:(j+1)*31, k*31:(k+1)*31] = all_outl_resid[i]

save_img(all_2d, "all_2d_outl_resid.fits")
"""
