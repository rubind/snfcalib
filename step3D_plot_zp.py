import numpy as np
import matplotlib.pyplot as plt
import pickle
import sys

def NMAD(vals):
    return 1.4826*np.median(np.abs(vals - np.median(vals)))

all_stan, stan_data, fit_params = pickle.load(open(sys.argv[1], 'rb'))


#plt.hist(fit_params["zps"][:, 50], bins = 30)
#plt.plot(fit_params["zps"][:, 50])
#plt.savefig("zp_tmp.pdf")
#plt.close()




plt.figure(figsize = (48, 24))
plt_count = 0
for i in range(len(fit_params["zps"][0])):
    med = np.median(fit_params["zps"][:,i])
    unc = NMAD(fit_params["zps"][:,i])

    if unc < 0.3:
        inds = np.where(all_stan["zp_inds"] == i)
        
        if all_stan["all_ZP_names"][i].count("pickle"):
            assert np.all(all_stan["photos"][inds] == 0)
            this_photo = 0
        else:
            assert np.all(all_stan["photos"][inds] == 1)
            this_photo = 1



        plt.errorbar(plt_count, -med, yerr = unc, fmt = '.', color = 'rb'[this_photo])
        plt_count += 1

        if np.abs(med) > 0.5:
            print(-med, i, all_stan["all_ZP_names"][i])

            plt.text(plt_count, -med,
                     str(i) + " " + all_stan["all_ZP_names"][i] + ": " + "+".join(list(np.unique(all_stan["objects"][inds]))),
                     fontsize = 2)

ylim = plt.ylim()
for i in np.arange(np.ceil(ylim[0]), np.floor(ylim[1]) + 0.1, 1.):
    plt.axhline(i, color = [0.8]*3)
plt.ylim(ylim)
plt.savefig(sys.argv[1].replace("fit_params", "zps").split(".")[0] + ".pdf", bbox_inches = 'tight')
plt.close()
