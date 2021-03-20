import pickle
import numpy as np
import matplotlib.pyplot as plt
import sys
import tqdm
from scipy.stats import scoreatpercentile

all_stan, stan_data, fit_params = pickle.load(open(sys.argv[1], 'rb'))

for key in all_stan:
    print(key)

mod_mags = []
for i in tqdm.trange(stan_data["n_obs"]):
    if stan_data["incl"][i]:
        mod_mags.append(
            np.median(fit_params["mags"][:, stan_data["star_inds"][i]]) - np.median(fit_params["zps"][:, stan_data["zp_inds"][i]]) + stan_data["obs_airmasses"][i]*np.median(fit_params["atm_k"])
            )
    else:
        mod_mags.append(-99)

mod_mags = np.array(mod_mags)
assert len(mod_mags) == len(all_stan["all_fwhmxs"])

keys_to_plot = ["all_fwhmxs", "all_fwhmys", "fluxes", "airmasses", "xs % 1", "ys % 1"]

all_stan["xs % 1"] = all_stan["xs"] % 1.
all_stan["ys % 1"] = all_stan["ys"] % 1.

plt.figure(figsize = (8, 4*len(keys_to_plot)))

for subp, key in enumerate(keys_to_plot):
    bins = scoreatpercentile(all_stan[key][np.where(stan_data["incl"])], np.linspace(0, 100., 50))
    bins[0] -= (bins[1] - bins[0])*0.01
    bins[-1] += (bins[-1] - bins[-2])*0.01

    plt.subplot(len(keys_to_plot),1,1+subp)
    for i in range(len(bins) - 1):
        inds = np.where((all_stan[key] >= bins[i])*(all_stan[key] < bins[i+1])*stan_data["incl"])
        print(len(inds[0]))
        plt.plot(np.median(all_stan[key][inds]), np.median(stan_data["obs_mags"][inds] - mod_mags[inds]), '.', color = 'b')

    if bins[0] > 0 and bins[-2]/bins[1] > 30:
        plt.xscale('log')

    plt.xlabel(key + ", 50 equally populated bins")
    plt.ylabel("Binned Magnitude Residual")
    plt.axhline(0)
plt.savefig("resid_plot_" + sys.argv[1].split(".")[0] + ".pdf", bbox_inches = 'tight')
plt.close()
