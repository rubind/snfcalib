import multiprocessing
multiprocessing.set_start_method("fork")
import pystan
import pickle
import numpy as np
import sys
from subprocess import getoutput
import tqdm


def initfn():
    init_mags = []
    print("Init")
    
    for i in tqdm.trange(stan_data["n_stars"]):
        inds = np.where(np.array(stan_data["all_star_inds"]) == i)
        init_mags.append(
            np.median(np.array(stan_data["all_instr_mags"])[inds])
            )

    print("init_mags", init_mags)
        
    return dict(mags = init_mags,
                ZPs = np.random.normal(size = stan_data["n_ZP"])*0.05,
                delta_grays = [0.0]*stan_data["n_delta_gray"],
                sig_in = 0.02 + np.random.random(size = stan_data["n_filt"])*0.01,
                sig_out = 0.5 + np.random.random(size = stan_data["n_filt"])*0.2,
                out_frac = [0.05]*stan_data["n_filt"],
                atm_k = [0.05]*stan_data["n_filt"])


stan_code = """
data {
    int n_filt;
    int ref_ZP_inds[n_filt];

    int n_ZP;
    int n_stars;
    int n_obs;
    int n_delta_gray;
    int n_night;

    int <lower = 0, upper = n_stars - 1> all_star_inds[n_obs];
    int <lower = 0, upper = n_ZP - 1> all_ZP_inds[n_obs];
    int <lower = 0, upper = n_delta_gray - 1> all_delta_gray_inds[n_obs];
    int <lower = 0, upper = n_filt - 1> all_filt_inds[n_obs];
    int <lower = 0, upper = n_night - 1> all_delta_gray_night_inds[n_delta_gray];

    vector [n_obs] all_instr_mags;
    vector [n_obs] all_instr_dmags;
    vector [n_obs] all_airmasses;

    int synth_mag_ind [n_stars];
}

parameters {
    vector [n_stars] mags;
    vector [n_ZP] ZPs;
    vector [n_delta_gray] delta_grays;
    

    vector <lower = 0.002, upper = 0.05> [n_filt] sig_in;
    vector <lower = 0.1> [n_filt] sig_out;
    vector <lower = 0.005, upper = 0.15> [n_filt] out_frac;
    vector <lower = -0.9, upper = 0.9> [n_filt] atm_k;

    vector [5] synth_mag_0;
    real <lower = 0.001> R_synth_mag;
}


XXXXX

    vector [n_obs] model_mags;
    vector [n_night] delta_gray_sums;
    vector [n_ZP] tmp_ZPs;

    for (i in 1:n_ZP) {
        tmp_ZPs[i] = ZPs[i];
    }

    for (i in 1:n_filt) {
        tmp_ZPs[ref_ZP_inds[i]+1] = 0;
    }


    for (i in 1:n_night) {
        delta_gray_sums[i] = 0;
    }

    for (i in 1:n_delta_gray) {
        delta_gray_sums[all_delta_gray_night_inds[i] + 1] += delta_grays[i];
    }

    for (i in 1:n_obs) {
        model_mags[i] = mags[all_star_inds[i] + 1] - tmp_ZPs[all_ZP_inds[i] + 1] + all_airmasses[i]*atm_k[all_filt_inds[i] + 1] + delta_grays[all_delta_gray_inds[i] + 1];
    }

YYYYY

    for (i in 1:n_obs) {
        target += log_sum_exp(   log(1 - out_frac[all_filt_inds[i] + 1]) + normal_lpdf(all_instr_mags[i] | model_mags[i], sqrt(all_instr_dmags[i]^2 + sig_in[all_filt_inds[i] + 1]^2)),
                                     log(out_frac[all_filt_inds[i] + 1]) + normal_lpdf(all_instr_mags[i] | model_mags[i], sqrt(all_instr_dmags[i]^2 + sig_out[all_filt_inds[i] + 1]^2))   );
    }

    for (i in 1:n_stars) {
        if (synth_mag_ind[i] < 10) {
            mags[i] ~ normal(synth_mag_0[synth_mag_ind[i] + 1], R_synth_mag);
        }
    }


    for (i in 1:n_filt) {
        ZPs[ref_ZP_inds[i]+1] ~ normal(0., 0.001);
    }


    delta_gray_sums ~ normal(0, 0.001);
    ZPs ~ normal(0, 1);
    mags ~ normal(-5, 10);
    delta_grays ~ normal(0, 2);
    R_synth_mag ~ normal(0., 0.1);
    sig_out ~ normal(0, 1);
}
"""


all_stan = pickle.load(open(sys.argv[1], 'rb'))

n_iter = int(sys.argv[2])
verbose = int(sys.argv[3])

if verbose:
    stan_code = stan_code.replace("XXXXX", "transformed parameters {").replace("YYYYY", "}\nmodel {")
else:
    stan_code = stan_code.replace("XXXXX", "model {").replace("YYYYY", "")
    


pfl_name = sys.argv[1].replace(".pickle", "_n_iter=%05i%s.pickle" % (n_iter, "_verbose"*verbose))
print("sys.argv", sys.argv)


all_stan["synth_mag_ind"] = []
for item in all_stan["all_star_names"]:
    if "UBVRI".count(item[1][-1]):
        print(item)
        all_stan["synth_mag_ind"].append("UBVRI".index(item[1][-1]))
    else:
        all_stan["synth_mag_ind"].append(10)

all_stan["n_filt"] = len(set(all_stan["all_filt_inds"]))

stan_data = {}

for key in all_stan:

    try:
        all_stan[key][0] + 1
        good_key = 1
    except:
        try:
            all_stan[key] + 1
            good_key = 1
        except:
            good_key = 0

    print(key, "copying to Stan"*good_key)
    if good_key:
        stan_data[key] = all_stan[key]
    

hostname = getoutput("hostname")

assert sum(np.isnan(np.array(stan_data["all_instr_mags"]))) == 0
assert sum(np.isnan(np.array(stan_data["all_instr_dmags"]))) == 0

assert sum(np.isinf(np.array(stan_data["all_instr_mags"]))) == 0
assert sum(np.isinf(np.array(stan_data["all_instr_dmags"]))) == 0


try:
    sm, sc = pickle.load(open("stan_" + hostname + ".pickle", 'rb'))
    if sc != stan_code:
        time_to_raise
except:
    sm = pystan.StanModel(model_code=stan_code)
    pickle.dump([sm, stan_code], open("stan_" + hostname + ".pickle", 'wb'))
    
fit = sm.sampling(data=stan_data, iter=n_iter, chains=4, refresh = 10, init = initfn)
fit_params = fit.extract(permuted = True)

pickle.dump((all_stan, fit_params), open(pfl_name, 'wb'))

for i in range(stan_data["n_delta_gray"]):
    print("all_delta_gray_names", all_stan["all_delta_gray_names"][i], np.median(fit_params["delta_grays"][:,i]), np.std(fit_params["delta_grays"][:,i], ddof=1))

print(fit)

