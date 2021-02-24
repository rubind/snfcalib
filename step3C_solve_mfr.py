import pystan
import pickle
import numpy as np
import sys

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
}

parameters {
    vector [n_stars] mags;
    vector [n_zps] zps;
    

    real<lower = 0.002, upper = 0.03> sig_in;
    real<lower = 0.03, upper = 1> sig_out;
    real<lower = 0.005, upper = 0.05> out_frac;
    real<lower = -0.9, upper = 0.9> atm_k;
}


model {
    real mod_mag;

    for (i in 1:n_obs) {
        mod_mag = mags[star_inds[i] + 1] + zps[zp_inds[i] + 1] + obs_airmasses[i]*atm_k;
        target += log_sum_exp(   log(1 - out_frac) + normal_lpdf(obs_mags[i] | mod_mag, sqrt(obs_dmags[i]^2 + sig_in^2)),
                               log(out_frac) + normal_lpdf(obs_mags[i] | mod_mag, sqrt(obs_dmags[i]^2 + sig_out^2))   );
    }

    zps[the_max + 1] ~ normal(0, 0.001);
    zps ~ normal(0, 1);
    mags ~ normal(0, 10);
}
"""


all_stan = pickle.load(open(sys.argv[1], 'rb'))
pfl_name = sys.argv[1].replace("all_stan", "fit_params")
assert sys.argv[1] != pfl_name


print("sys.argv[1], pfl_name", sys.argv[1], pfl_name)

for key in all_stan:
    print(key)

stan_data = dict(n_zps = len(np.unique(all_stan["zp_inds"])),
                 n_stars = len(all_stan["obj_star_unique"]),
                 n_obs = len(all_stan["airmasses"]),
            
                 the_max = all_stan["the_max"],
     
                 star_inds = all_stan["obj_star_inds"],
                 zp_inds = all_stan["zp_inds"],
                 
                 obs_mags = -2.5*np.log10(all_stan["fluxes"]),
                 obs_dmags = 2.5/np.log(10.) * all_stan["dfluxes"]/all_stan["fluxes"],
                 obs_airmasses = all_stan["airmasses"])


try:
    sm, sc = pickle.load(open("stan.pickle", 'rb'))
    if sc != stan_code:
        time_to_raise
except:
    sm = pystan.StanModel(model_code=stan_code)
    pickle.dump([sm, stan_code], open("stan.pickle", 'wb'))
    
fit = sm.sampling(data=stan_data, iter=1000, chains=4, refresh = 10)
fit_params = fit.extract(permuted = True)

pickle.dump(fit_params, open(pfl_name, 'wb'))

print(fit)
