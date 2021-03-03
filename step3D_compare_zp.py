import numpy as np
import matplotlib.pyplot as plt
import pickle
import sys

def NMAD(vals):
    return 1.4826*np.median(np.abs(vals - np.median(vals)))

fit_params1 = pickle.load(open(sys.argv[1], 'rb'))
all_stan1 = pickle.load(open(sys.argv[1].replace("fit_params", "all_stan"), 'rb'))

fit_params2 = pickle.load(open(sys.argv[2], 'rb'))
all_stan2 = pickle.load(open(sys.argv[2].replace("fit_params", "all_stan"), 'rb'))


plt.figure(figsize = (24, 24))

for i in range(len(fit_params["zps"][0])):
    med1 = np.median(fit_params1["zps"][:,i])
    unc1 = NMAD(fit_params1["zps"][:,i])

    med2 = np.median(fit_params2["zps"][:,i])
    unc2 = NMAD(fit_params2["zps"][:,i])

    if unc1 < 0.8 and unc2 < 0.8:
        plt.errorbar(-med1, -med2, xerr = unc1, yerr = unc2, fmt = '.', color = 'b')

        #if np.abs(med) > 0.5:
        #    print(-med, i, all_stan["all_ZP_names"][i])
        #    inds = np.where(all_stan["zp_inds"] == i)
        #    plt.text(plt_count, -med,
        #             all_stan["all_ZP_names"][i] + ": " + "+".join(list(np.unique(all_stan["objects"][inds]))),
        #             fontsize = 4)



plt.savefig(sys.argv[1].replace("fit_params", "zps").split(".")[0] + 
            "_" + sys.argv[2].replace("fit_params", "zps").split(".")[0]+ ".pdf", bbox_inches = 'tight')
plt.close()
