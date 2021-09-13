import glob
import numpy as np
from astropy.io import fits
import pickle
import pystan
import tqdm
import subprocess
import sys

def get_mag_bins(fl):
    f = fits.open(fl)
    flux = f[0].data*1.
    errs = np.sqrt(f[1].data)

    crval = f[0].header["CRVAL1"]
    cdelt = f[0].header["CDELT1"]
    lambs = crval + cdelt*np.arange(float(len(f[0].data)))
    airmass = f[0].header["AIRMASS"]
    exptime = f[0].header["EFFTIME"]
    is_phot = f[0].header["ISPHOTO"]

    f.close()


    flux_sums = []
    flux_sum_uncs = []
    
    if lambs.min() < 4000:
        for filt in filts[:2]:
            inds = np.where((lambs >= filt[0])*(lambs <= filt[1]))
            flux_sums.append(flux[inds].sum())
            flux_sum_uncs.append(np.sqrt(np.dot(errs[inds], errs[inds])))
    else:
        for filt in filts[2:]:
            inds = np.where((lambs >= filt[0])*(lambs <= filt[1]))
            len_inds = float(len(inds[0]))
            assert len_inds > 100

            flux_sums.append(flux[inds].sum()/len_inds)
            flux_sum_uncs.append(np.sqrt(np.dot(errs[inds], errs[inds])) / len_inds)
    flux_sums = np.array(flux_sums)/exptime
    flux_sum_uncs = np.array(flux_sum_uncs)/exptime


    mags = -2.5*np.log10(flux_sums)
    mag_uncs = (2.5/np.log(10.)) * (flux_sum_uncs/flux_sums)
    
    return mags, mag_uncs, airmass, exptime, is_phot

def init():
    return dict(delta_gray = np.random.normal(size = stan_data["n_obs"])*0.02,
                calib = np.random.normal(size = [stan_data["n_night"], 5])*0.02,
                atm_k_0 = [0.5, 0.3, 0.2, 0.1, 0.05])


stan_code = """
data {
    int n_obs;
    int n_night;
    int n_lamb;

    vector [n_lamb] obs_mags [n_obs];
    vector [n_lamb] obs_dmags [n_obs];
    vector [n_obs] obs_airmasses;
    int <lower = 0, upper = n_night - 1> obs_nights [n_obs];
    int <lower = 0, upper = 1> obs_mask [n_obs, n_lamb];
    int <lower = 0, upper = 3> exp_time_cat [n_obs];
    int <lower = 0, upper = 1> is_phot [n_obs];
}

parameters {
    vector [n_obs] delta_gray;
    vector [n_lamb] calib [n_night];
    vector [n_lamb] atm_k [n_night];

    vector <lower = -0.2, upper = 1.0> [n_lamb] atm_k_0;
    vector <lower = 0.001, upper = 0.2> [n_lamb] atm_k_sig;

    vector <lower = 0.002, upper = 0.03> [n_lamb] sig_in [4];
    vector <lower = 0.04, upper = 1.0> [n_lamb] sig_out [4];
    real <lower = 0.001, upper = 0.15> out_frac [4];
}

model {
    vector [n_lamb] the_model;
    vector [n_lamb] in_uncs;
    vector [n_lamb] out_uncs;
    real in_lpdf;
    real out_lpdf;
    vector [n_night] gray_night_sum;

    for (i in 1:n_night) {
        gray_night_sum[i] = 0.;
    }

    for (i in 1:n_obs) {
        the_model = delta_gray[i]*(1. - is_phot[i]) + calib[obs_nights[i] + 1] + obs_airmasses[i] * atm_k[obs_nights[i] + 1];
        in_uncs = sqrt(obs_dmags[i] .* obs_dmags[i] + sig_in[exp_time_cat[i] + 1] .* sig_in[exp_time_cat[i] + 1]);
        out_uncs = sqrt(obs_dmags[i] .* obs_dmags[i] + sig_out[exp_time_cat[i] + 1] .* sig_out[exp_time_cat[i] + 1]);

        in_lpdf = 0.;
        out_lpdf = 0.;

        for (j in 1:n_lamb) {
            if (obs_mask[i][j] == 1) {
                in_lpdf += normal_lpdf(obs_mags[i][j] | the_model[j], in_uncs[j]);
                out_lpdf += normal_lpdf(obs_mags[i][j] | the_model[j], out_uncs[j]);
            }
        }

        target += log_sum_exp(  log(1. - out_frac[exp_time_cat[i] + 1]) + in_lpdf,
                                log(out_frac[exp_time_cat[i] + 1]) + out_lpdf);
        // obs_mags[i] ~ normal(the_model, in_uncs);

        if (is_phot[i] == 1) {
            delta_gray[i] ~ normal(0, 0.001);
        }
        gray_night_sum[obs_nights[i] + 1] += delta_gray[i];
    }

    gray_night_sum ~ normal(0., 0.001);
    
    for (i in 1:n_night) {
        atm_k[i] ~ normal(atm_k_0, atm_k_sig);
        calib[i] ~ normal(0, 5); // sanity prior just in case
    }
}
"""

filts = [[3300,4102],
         [4102,5100],
         [5200,6289],
         [6289,7607],
         [7607,9200]]

stan_data = dict(obs_mags = [], obs_dmags = [], obs_airmasses = [], obs_nights = [], obs_mask = [], exp_time_cat = [], is_phot = [])
aux_info = dict(blue_red = [], nights_by_file = [])

all_fls = glob.glob("../filtered_extractions/039-100/*/*/*fits")

n_iterations = int(sys.argv[1])
include_non_phot = int(sys.argv[2])

for i in tqdm.tqdm(range(len(all_fls))[::-1]):
    mags, mag_uncs, NA, NA, this_is_phot = get_mag_bins(all_fls[i])
    if any(np.isnan(mags)) or any(np.isinf(mags)) or any(mag_uncs > 0.05):
        print("Deleting ", all_fls[i])
        del all_fls[i]
    else:
        if (this_is_phot == 1) or (include_non_phot == 1):
            pass
        else:
            print("Deleting ", all_fls[i])
            del all_fls[i]

        


all_prefix = [item[:-25] for item in all_fls]
all_prefix = np.sort(np.unique(all_prefix))
print("first all_prefix ", all_prefix[:5], len(all_prefix))

for prefix in tqdm.tqdm(all_prefix):
    blue_glob = []#glob.glob(prefix + "*_4_039_100_*fits")
    red_glob = []#glob.glob(prefix + "*_2_039_100_*fits")

    for fl in all_fls:
        if fl.count(prefix) == 1:
            if fl.count("_4_039_100_") == 1:
                blue_glob.append(fl)
            else:
                red_glob.append(fl)

    assert len(blue_glob) < 2, '\n'.join(blue_glob)
    assert len(red_glob) < 2, '\n'.join(red_glob)

    assert (len(blue_glob) > 0) or (len(red_glob) > 0), "prefix " + prefix
    
    if blue_glob == []:
        blue_glob = ["None"]
    if red_glob == []:
        red_glob = ["None"]
    
    aux_info["blue_red"].append((blue_glob[0], red_glob[0]))
    parsed = prefix.split("/")
    aux_info["nights_by_file"].append("_".join(parsed[-3:-1]))

print("nights_by_file", aux_info["nights_by_file"][:5])
aux_info["nights_list"] = list(np.sort(np.unique(aux_info["nights_by_file"])))
print("nights_list", aux_info["nights_list"][:5])

stan_data["n_obs"] = len(aux_info["blue_red"])
stan_data["n_night"] = len(aux_info["nights_list"])
stan_data["n_lamb"] = 5

for i in tqdm.tqdm(range(len(aux_info["blue_red"]))):
    is_phot = None

    if aux_info["blue_red"][i][0] == "None":
        Bmags = np.zeros(2, dtype=np.float64)
        Bmag_uncs = Bmags*0.
        Bmask = np.zeros(2, dtype=np.int32)
    else:
        Bmags, Bmag_uncs, airmass, exptime, is_phot = get_mag_bins(aux_info["blue_red"][i][0])
        Bmask = np.ones(2, dtype=np.int32)
      

    if aux_info["blue_red"][i][1] == "None":
        Rmags = np.zeros(3, dtype=np.float64)
        Rmag_uncs = Rmags*0.
        Rmask = np.zeros(3, dtype=np.int32)
    else:
        Rmags, Rmag_uncs, airmass, exptime, is_phot = get_mag_bins(aux_info["blue_red"][i][1])
        Rmask = np.ones(3, dtype=np.int32)
        
    assert is_phot != None, str(aux_info["blue_red"][i])

    stan_data["obs_mags"].append( np.concatenate((Bmags, Rmags)) )
    stan_data["obs_dmags"].append( np.concatenate((Bmag_uncs, Rmag_uncs)) )
    stan_data["obs_mask"].append( np.concatenate((Bmask, Rmask)) )
    stan_data["exp_time_cat"].append(int(exptime > 15) + int(is_phot*2))

    stan_data["obs_airmasses"].append(airmass)
    stan_data["obs_nights"].append(  aux_info["nights_list"].index(aux_info["nights_by_file"][i])  )
    stan_data["is_phot"].append(is_phot)

stan_data["obs_mags"] = np.array(stan_data["obs_mags"])

for i in range(5):
    stan_data["obs_mags"][:,i] -= np.median(stan_data["obs_mags"][:,i])


pfl = subprocess.getoutput("hostname") + "_cal_non_phot.pickle"

try:
    sc, sm = pickle.load(open(pfl, 'rb'))
    if sc != stan_code:
        raise something
except:
    sm = pystan.StanModel(model_code=stan_code)
    pickle.dump([stan_code, sm], open(pfl, 'wb'))

fit = sm.sampling(data = stan_data, iter=n_iterations, chains=4, init = init)
fit_params = fit.extract(permuted = True)

pickle.dump((stan_data, aux_info, fit_params), open("fit_params_%i_NP=%i.pickle" % (n_iterations, include_non_phot), 'wb'))
print(fit)
