import glob
from scipy.stats import scoreatpercentile
import numpy as np
import tqdm
import pickle

f = open("all_atm_hyperparams.txt", 'w')
f.write("#wave\tatm_k_0\tatm_k_0_unc\tatm_sig_k\tatm_sig_k_unc\n")

for pfl in tqdm.tqdm(np.sort(glob.glob("pickle_files/*"))):
    try:
        fit_params = pickle.load(open(pfl, 'rb'))
    except:
        fit_params = pickle.load(open(pfl, 'rb'), encoding="bytes")

    wv = pfl.split("wv=")[-1].split(".txt")[0]

    f.write("%s\t%f\t%f\t%f\t%f\n" % (wv,
                                      np.median(fit_params["atm_k_0"]), 
                                      0.5*(scoreatpercentile(fit_params["atm_k_0"], 84.1345) - scoreatpercentile(fit_params["atm_k_0"], 15.8655)),
                                      np.median(fit_params["atm_k_sig"]),
                                      0.5*(scoreatpercentile(fit_params["atm_k_sig"], 84.1345) - scoreatpercentile(fit_params["atm_k_sig"], 15.8655)),
                                      )
            )
    f.flush()
f.close()

