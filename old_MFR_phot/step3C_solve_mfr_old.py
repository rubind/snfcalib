import pystan
import pickle
import numpy as np
import sys
from subprocess import getoutput


stan_code = """
data {
    int the_max;

    int n_zps;
    int n_stars;
    int n_obs;

    int <lower = 0, upper = n_stars - 1> star_inds[n_obs];
    int <lower = 0, upper = n_zps - 1> zp_inds[n_obs];
    

    vector [n_obs] obs_mags;
    vector [n_obs] obs_dmags;
    vector [n_obs] obs_airmasses;

    int incl [n_obs]; // 1 for include, 0 for exclude
}

parameters {
    vector [n_stars] mags;
    vector [n_zps] zps;
    

    real<lower = 0.002, upper = 0.05> sig_in;
    real<lower = 0.1, upper = 1> sig_out;
    real<lower = 0.005, upper = 0.15> out_frac;
    real<lower = -0.9, upper = 0.9> atm_k;
}


model {
    vector [n_obs] model_mags;

    for (i in 1:n_obs) {
        if (incl[i] == 1) {
            model_mags[i] = mags[star_inds[i] + 1] - zps[zp_inds[i] + 1] + obs_airmasses[i]*atm_k;
        }
    }

    for (i in 1:n_obs) {
        if (incl[i] == 1) {
            target += log_sum_exp(   log(1 - out_frac) + normal_lpdf(obs_mags[i] | model_mags[i], sqrt(obs_dmags[i]^2 + sig_in^2)),
                                     log(out_frac) + normal_lpdf(obs_mags[i] | model_mags[i], sqrt(obs_dmags[i]^2 + sig_out^2))   );
        }
    }

    zps[the_max + 1] ~ normal(0, 0.001);
    zps ~ normal(0, 1);
    mags ~ normal(-5, 10);
}
"""


all_stan = pickle.load(open(sys.argv[1], 'rb'))
n_iter = int(sys.argv[2])
include_nonphoto = int(sys.argv[3])
fitbeta = int(sys.argv[4])
assert fitbeta != 0

pfl_name = sys.argv[1].replace("all_stan", "fit_params").replace(".", "_it=" + str(n_iter) + "_includeNP=" + str(include_nonphoto) + "_fitbeta=" + str(fitbeta) + ".")
assert sys.argv[1] != pfl_name


print("sys.argv[1], pfl_name", sys.argv[1], pfl_name)

for key in all_stan:
    print(key)

if include_nonphoto:
    incl = [1]*len(all_stan["airmasses"])
else:
    incl = all_stan["photos"]


stan_data = dict(n_zps = len(all_stan["all_ZP_names"]),
                 n_stars = len(all_stan["obj_star_unique_enough_nights"]),
                 n_obs = len(all_stan["airmasses"]),
            
                 the_max = all_stan["the_max"],
     
                 star_inds = all_stan["obj_star_inds"],
                 zp_inds = all_stan["zp_inds"],
                 
                 obs_mags = -2.5*np.log10(all_stan["fluxes"]/all_stan["exptimes"]),
                 obs_dmags = 2.5/np.log(10.) * all_stan["dfluxes"]/all_stan["fluxes"],
                 obs_airmasses = all_stan["airmasses"],
                 incl = incl)

#if fitbeta:
#    stan_data["obs_mags"] = -2.5*np.log10(all_stan["betafluxes"]/all_stan["exptimes"])
#    stan_data["obs_dmags"] = -2.5*np.log10(all_stan["betadfluxes"]/all_stan["betafluxes"])


hostname = getoutput("hostname")

try:
    sm, sc = pickle.load(open("stan_" + hostname + ".pickle", 'rb'))
    if sc != stan_code:
        time_to_raise
except:
    sm = pystan.StanModel(model_code=stan_code)
    pickle.dump([sm, stan_code], open("stan" + hostname + ".pickle", 'wb'))
    
fit = sm.sampling(data=stan_data, iter=n_iter, chains=4, refresh = 10)
fit_params = fit.extract(permuted = True)

pickle.dump((all_stan, stan_data, fit_params), open(pfl_name, 'wb'))

print(fit)
