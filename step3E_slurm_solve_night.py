from subprocess import getoutput
import glob
import time
import sys
import pickle
import tqdm
import numpy as np


def make_stan_data(night_to_solve):
    all_stan_data = dict(atm_k = [], obs_mag = [], obs_dmag = [], airmasses = [], sig_in = [], sig_out = [], out_frac = [],
                     im_inds = [], star_inds = [], filt_inds = [])

    unique_stars = []
    unique_images = [] # Combining all MFR filters, i.e., F2 and F3 are the same
    unique_filters = [] # Note: some nights may be missing a filter, so cannot assume it matches with all_pickles
    stan_star_samples = [] # Should match in length with unique_stars

    for pfl in all_pickles: # (all_stan, stan_data, fit_params)

        for key in all_pickles[pfl][0]:
            print("all_stan", key)

        inds = np.where(all_pickles[pfl][0]["nights"] == night_to_solve)

        n_obs = len(inds[0])
        print("obs found ", n_obs)
        if n_obs == 0:
            return 0


        all_stan_data["atm_k"] += [np.median(all_pickles[pfl][2]["atm_k"])]*n_obs
        all_stan_data["obs_mag"].extend(   -2.5*np.log10((all_pickles[pfl][0]["fluxes"][inds])/(all_pickles[pfl][0]["exptimes"][inds]))   )
        all_stan_data["obs_dmag"].extend(   2.5/np.log(10.) * (all_pickles[pfl][0]["dfluxes"][inds])/(all_pickles[pfl][0]["fluxes"][inds])   )
        all_stan_data["airmasses"].extend(all_pickles[pfl][0]["airmasses"][inds])
        all_stan_data["sig_in"] += [np.median(all_pickles[pfl][2]["sig_in"])]*n_obs
        all_stan_data["sig_out"] += [np.median(all_pickles[pfl][2]["sig_out"])]*n_obs
        all_stan_data["out_frac"] += [np.median(all_pickles[pfl][2]["out_frac"])]*n_obs

        assert len(all_pickles[pfl][0]["obj_star_inds"]) == len(all_pickles[pfl][0]["fluxes"])
        
        print("mags", all_pickles[pfl][2]["mags"].shape)
        print(len(set(all_pickles[pfl][0]["obj_star_inds"])))
        assert len(all_pickles[pfl][2]["mags"][0]) == len(set(all_pickles[pfl][0]["obj_star_inds"])), str(len(all_pickles[pfl][2]["mags"][0])) + " " + str(len(set(all_pickles[pfl][0]["obj_star_inds"])))
        
        for ind in inds[0]:
            star_ind = all_pickles[pfl][0]["obj_star_inds"][ind]
            star_key = (star_ind, pfl)
            if unique_stars.count(star_key) == 0:
                unique_stars.append(star_key)
                stan_star_samples.append(all_pickles[pfl][2]["mags"][:, star_ind])
            all_stan_data["star_inds"].append(unique_stars.index(star_key))


            this_im = all_pickles[pfl][0]["images"][ind].split("/")[-1][:14]
            if unique_images.count(this_im) == 0:
                unique_images.append(this_im)
            all_stan_data["im_inds"].append(unique_images.index(this_im))


            if unique_filters.count(pfl) == 0:
                unique_filters.append(pfl)
            all_stan_data["filt_inds"].append(unique_filters.index(pfl))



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


    pickle.dump((all_stan_data, unique_images), open("logs/all_stan_data_" + night_to_solve + ".pickle", 'wb'))
    return 1


def get_all_nights():
    nts = []

    for pfl in all_pickles:

        for key in all_pickles[pfl][0]:
            print("all_stan", key)
            #print(all_stan["all_ZP_names"])
            for zp in all_pickles[pfl][0]["all_ZP_names"]:
                if zp.count("/") > 0:
                    assert len(zp) > 6
                    nts.append(zp.split("/")[-1][:6])

    nts = list(set(nts))
    print("nts", nts, len(nts))

    return nts


pwd = getoutput("pwd")
assert pwd.count("/solve_mfr")

getoutput("mkdir logs")

all_pickles = {}
for pfl in tqdm.tqdm(glob.glob("fit_params*minphot=2*pickle")):
    all_pickles[pfl] = pickle.load(open(pfl, 'rb')) # (all_stan, stan_data, fit_params)


nts = get_all_nights()

for nt in tqdm.tqdm(nts):
    #globstr = "MFR_phot/" + fl.split("/03-00/")[-1] + "*"

    logfl = "logs/log_" + nt + ".txt"
    #if glob.glob(globstr) == []:
    print("logfl", logfl)
    if (glob.glob(logfl) == []) or (getoutput("grep 'gray_zp ' " + logfl) == ""):
        nobs_gt_zero = make_stan_data(nt)

        if nobs_gt_zero:
            f = open("phot.sh", 'w')
            f.write("""#!/bin/bash
#SBATCH --job-name=example
#SBATCH --partition=shared
#SBATCH --time=1-00:00:00 ## time format is DD-HH:MM:SS
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G # Memory per node my job requires
#SBATCH --error=phot-%A.err # %A - filled with jobid, where to write the stderr
#SBATCH --output=phot-%A.out # %A - filled with jobid, wher to write the stdout
source ~/.bash_profile
pip install --user pystan==2.19.1.1
""")
            f.write("cd " + pwd + '\n')
            f.write("python ../step3E_solve_night.py " + nt + " > " + logfl + "\n")
            f.close()
        

            print(getoutput("sbatch phot.sh"), nt)
            time.sleep(0.5)
