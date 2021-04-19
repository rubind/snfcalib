import pickle
import numpy as np
try:
    import pystan
except:
    print("Weird pystan problem!")
    import pystan

import subprocess
import sys
from DavidsNM import save_img
import tqdm

stan_code = """
data {
    int n_obs; // Combination of image and star
    int n_filt; // E.g., F2, F3, F4 => 3
    int n_img; // Number of unique MFR images (each gets its own gray scale)
    int n_star; // Unique stars

    vector [n_obs] atm_k;
    vector [n_obs] obs_mag;
    vector [n_obs] obs_dmag;
    vector [n_obs] airmasses;
    vector [n_obs] sig_in;
    vector [n_obs] sig_out;
    vector [n_obs] out_frac;

    int <lower = 0, upper = n_img - 1> im_inds [n_obs];
    int <lower = 0, upper = n_star - 1> star_inds [n_obs];
    int <lower = 0, upper = n_filt - 1> filt_inds [n_obs];

    vector [n_star] mags;
    matrix [n_star, n_star] mags_cov;
}

transformed data {
    matrix [n_star, n_star] L;
    L = cholesky_decompose(mags_cov);
}

parameters {
    vector [n_img] gray_zp;
    vector [n_filt - 1] rel_filt_zp;
    vector [n_star] true_mags;
}

transformed parameters {
    vector [n_filt] filt_zp;
    filt_zp[1] = 0.;
    for (i in 1:n_filt-1) {
        filt_zp[i+1] = rel_filt_zp[i];
    }
}

model {
    real mod_mag;

    for (i in 1:n_obs) {
        mod_mag = true_mags[star_inds[i] + 1] - (gray_zp[im_inds[i] + 1] + filt_zp[filt_inds[i] + 1]) + airmasses[i]*atm_k[filt_inds[i] + 1];
        target += log_sum_exp(   log(out_frac[i]) + normal_lpdf(obs_mag[i] | mod_mag, sqrt(sig_out[i]^2 + obs_dmag[i]^2)),
                                 log(1. - out_frac[i]) + normal_lpdf(obs_mag[i] | mod_mag, sqrt(sig_in[i]^2 + obs_dmag[i]^2))   );
    }

    true_mags ~ multi_normal_cholesky(mags, L);
}
"""

night_to_solve = sys.argv[1]

all_stan_data = dict(atm_k = [], obs_mag = [], obs_dmag = [], airmasses = [], sig_in = [], sig_out = [], out_frac = [],
                     im_inds = [], star_inds = [], filt_inds = [])

unique_stars = []
unique_images = [] # Combining all MFR filters, i.e., F2 and F3 are the same
unique_filters = [] # Note: some nights may be missing a filter, so cannot assume it matches with sys.argv
stan_star_samples = [] # Should match in length with unique_stars


for fit_params_pfl in tqdm.tqdm(sys.argv[2:]):
    all_stan, stan_data, fit_params = pickle.load(open(fit_params_pfl, 'rb'))


    for key in all_stan:
        print("all_stan", key)

    inds = np.where(all_stan["nights"] == night_to_solve)
    

    n_obs = len(inds[0])
    print("obs found ", n_obs)
    if n_obs > 0:
        all_stan_data["atm_k"] += [np.median(fit_params["atm_k"])]*n_obs
        all_stan_data["obs_mag"].extend(   -2.5*np.log10((all_stan["fluxes"][inds])/(all_stan["exptimes"][inds]))   )
        all_stan_data["obs_dmag"].extend(   2.5/np.log(10.) * (all_stan["dfluxes"][inds])/(all_stan["fluxes"][inds])   )
        all_stan_data["airmasses"].extend(all_stan["airmasses"][inds])
        all_stan_data["sig_in"] += [np.median(fit_params["sig_in"])]*n_obs
        all_stan_data["sig_out"] += [np.median(fit_params["sig_out"])]*n_obs
        all_stan_data["out_frac"] += [np.median(fit_params["out_frac"])]*n_obs
        
        assert len(all_stan["obj_star_inds"]) == len(all_stan["fluxes"])

        print("mags", fit_params["mags"].shape)
        print(len(set(all_stan["obj_star_inds"])))
        assert len(fit_params["mags"][0]) == len(set(all_stan["obj_star_inds"])), str(len(fit_params["mags"][0])) + " " + str(len(set(all_stan["obj_star_inds"])))

        for ind in inds[0]:
            star_ind = all_stan["obj_star_inds"][ind]
            star_key = (star_ind, fit_params_pfl)
            if unique_stars.count(star_key) == 0:
                unique_stars.append(star_key)
                stan_star_samples.append(fit_params["mags"][:, star_ind])
            all_stan_data["star_inds"].append(unique_stars.index(star_key))


            this_im = all_stan["images"][ind].split("/")[-1][:14]
            if unique_images.count(this_im) == 0:
                unique_images.append(this_im)
            all_stan_data["im_inds"].append(unique_images.index(this_im))

            
            if unique_filters.count(fit_params_pfl) == 0:
                unique_filters.append(fit_params_pfl)
            all_stan_data["filt_inds"].append(unique_filters.index(fit_params_pfl))
            
            



all_stan_data["n_obs"] = len(all_stan_data["obs_mag"])
all_stan_data["n_filt"] = len(unique_filters)
all_stan_data["n_star"] = len(unique_stars)
all_stan_data["n_img"] = len(unique_images)


stan_star_samples = np.array(stan_star_samples)
print("stan_star_samples", stan_star_samples.shape)

stan_star_cov = np.cov(stan_star_samples)
print("stan_star_cov", stan_star_cov.shape)

all_stan_data["mags"] = np.median(stan_star_samples, axis = 1)
all_stan_data["mags_cov"] = stan_star_cov


pickle.dump(all_stan_data, open("logs/all_stan_data_" + night_to_solve + ".pickle", 'wb'))

try:
    sm, sc = pickle.load(open("stan_NP.pickle", 'rb'))
    if sc != stan_code:
        time_to_raise
except:
    sm = pystan.StanModel(model_code=stan_code)
    pickle.dump([sm, stan_code], open("stan_NP.pickle", 'wb'))

fit = sm.sampling(data=all_stan_data, iter=1000, chains=4, refresh = 10)
fit_params = fit.extract(permuted = True)

print(fit)

for i in range(len(unique_images)):
    print("gray_zp", unique_images[i], np.median(fit_params["gray_zp"][:, i]), np.std(fit_params["gray_zp"][:, i]))
