# David Rubin
# iteration variables: i for night, j for lamb, k for spectra

from copy import deepcopy
from numpy import *
import pystan
from matplotlib import use
use("PDF")
import matplotlib.pyplot as plt
import time
from os import getcwd
import cPickle as pickle
from DavidsNM import save_img
import commands

def NMAD(vals):
    return 1.426*median(abs(array(vals) - median(vals)))
    

commands.getoutput("mkdir standards_txt")
commands.getoutput("mkdir pickle_files")
(orig_stan_data, settings, aux_info) = pickle.load(open("save.pickle", 'rb'))


winds = arange(0, orig_stan_data["n_lamb"], 20)

wvals = []
standard_measures = {}
standard_dmeasures = {}

for key in aux_info["standard_names"]:
    standard_measures[key] = []
    standard_dmeasures[key] = []

for ind in winds:
    stan_data = deepcopy(orig_stan_data)
    stan_data["student_t_nu"] = settings["student_t_nu"][0]

    for key in ["obs_fluxes", "obs_errs", "obs_fundstandard"]:
        stan_data[key] = array(stan_data[key])[:,ind]


    stan_data["obs_errs"] = 2.5/log(10.) * stan_data["obs_errs"]/stan_data["obs_fluxes"]
    inds = where(isnan(stan_data["obs_errs"]) + isinf(stan_data["obs_errs"]))
    stan_data["obs_fluxes"] = -2.5*log10(stan_data["obs_fluxes"])
    
    stan_data["obs_errs"][inds] = 100
    stan_data["obs_fluxes"][inds] = 0
    
    
    stan_data["obs_fundstandard"] = -2.5*log10(stan_data["obs_fundstandard"])

    
    fit = pystan.stan(file="../stan_mono.txt", data=stan_data,
                      iter=2000, chains=4, n_jobs = 4,# sample_file = getcwd() + "/calib_samples.dat",
                  refresh = 10)

    fit_params = fit.extract(permuted=True)
    pickle.dump(fit_params, open("pickle_files/pickle_%04i_wv=%.2f.txt" % (ind, stan_data["lambs"][ind]), 'wb'))

    est_standards = 10.**(-0.4*fit_params["est_standards"])

    for i in range(stan_data["n_standard"]):
        print median(est_standards[:,i]), std(est_standards[:,i]), aux_info["standard_names"][i], stan_data["lambs"][ind]
        standard_measures[aux_info["standard_names"][i]].append(median(est_standards[:,i]))
        standard_dmeasures[aux_info["standard_names"][i]].append(NMAD(est_standards[:,i]))

    wvals.append(stan_data["lambs"][ind])

    for key in fit_params:
        print key, median(fit_params[key])

    print fit

for key in standard_measures:
    f = open("standards_txt/" + key + ".txt", 'w')
    for x, y, dy in zip(wvals, standard_measures[key], standard_dmeasures[key]):
        f.write("%f  %f  %f\n" % (x, y, dy))
        f.flush()

    f.close()

