import sys
import pickle
import matplotlib.pyplot as plt
import numpy as np
import tqdm

def get_NMAD(vals):
    return 1.4826*np.median(np.abs(vals - np.median(vals)))



plt.figure(figsize = (18, 8))

comb_count = 0
for f1 in range(1, len(sys.argv)):
    for f2 in range(f1+1, len(sys.argv)):
        all_stan2, stan_data2, fit_params2 = pickle.load(open(sys.argv[f2], 'rb'))
        all_stan1, stan_data1, fit_params1 = pickle.load(open(sys.argv[f1], 'rb'))

        for key in all_stan1:
            print("all_stan1", key)
        
        assert len(fit_params1["zps"][0]) == len(all_stan1["all_ZP_names"])
        assert len(fit_params2["zps"][0]) == len(all_stan2["all_ZP_names"])


        plt_count = 0

        for i in tqdm.trange(len(fit_params1["zps"][0])):
            zp_names2 = list(all_stan2["all_ZP_names"])
            if zp_names2.count(all_stan1["all_ZP_names"][i]):
                j = zp_names2.index(all_stan1["all_ZP_names"][i])

                unc1 = get_NMAD(fit_params1["zps"][:,i])
                unc2 = get_NMAD(fit_params2["zps"][:,j])
                if unc1 < 0.25 and unc2 < 0.25:
                    zp1 = np.median(fit_params1["zps"][:,i])
                    zp2 = np.median(fit_params2["zps"][:,j])
                    
                    plt.errorbar(plt_count, zp1 - zp2, yerr = np.sqrt(unc1**2. + unc2**2.), fmt = '.', color = 'brgm'[comb_count], label = (sys.argv[f1] + " $-$\n" + sys.argv[f2])*(plt_count == 0))
                    plt_count += 1
                
                    if np.abs(zp1 - zp2) > 0.2:
                        plt.text(plt_count, zp1 - zp2, zp_names2[j], fontsize = 4)
        comb_count += 1
plt.axhline(0)
plt.legend(loc = 'best')
plt.xlabel("ZP index")
plt.ylabel("Relative ZPs")
plt.savefig("zp_diff.pdf", bbox_inches = 'tight')
plt.close()

