# David Rubin
# iteration variables: i for night, j for lamb, k for spectra

from copy import deepcopy
from numpy import *
import pystan
from matplotlib import use
use("PDF")
import matplotlib.pyplot as plt
import time
import calib_functions
from os import getcwd
import cPickle as pickle
from DavidsNM import save_img, miniNM_new, miniLM_new
from FileRead import readcol
import sys
import multiprocessing as mp
import gzip

def unparseP(parsed):
    P = array([], dtype=float64)

    for i in range(stan_data["n_standard"]):
        P = concatenate((P, parsed["est_standards"][i]))
        
    for i in range(stan_data["n_standard"]):
        P = append(P, parsed["est_standards_gray"][i])

    P = concatenate((P, parsed["est_grays"]))
    P = concatenate((P, parsed["shutter_time_coeffs"]))

    P = append(P, parsed["est_ray"])
    P = append(P, parsed["est_o2"])
    
    for key in ["est_h2o", "est_o3", "est_tau4000"] + ["est_p"]*p_per_night:
        P = concatenate((P, parsed[key]))
    if 1 - p_per_night:
        P = append(P, parsed["est_p"])
    
    for i in range(5):
        P = concatenate((P, parsed["flat_terms"][0][i]))
    for i in range(5):
        P = concatenate((P, parsed["flat_terms"][1][i]))

    P = concatenate((P, parsed["dxdy_control"][0]))
    P = concatenate((P, parsed["dxdy_control"][1]))

    return P


def parseP(P, stan_data):
    parsed = {}
    ind = 0

    parsed["est_standards"] = []
    for i in range(stan_data["n_standard"]):
        parsed["est_standards"].append(P[ind:ind+stan_data["n_lamb"]])
        ind += stan_data["n_lamb"]
    parsed["est_standards"] = array(parsed["est_standards"])

    parsed["est_standards_gray"] = []
    for i in range(stan_data["n_standard"]):
        parsed["est_standards_gray"].append(P[ind])
        ind += 1
    parsed["est_standards_gray"] = array(parsed["est_standards_gray"])

    assert all(parsed["est_standards_gray"]) < 1e9

    parsed["est_grays"] = P[ind:ind+stan_data["n_obs"]]
    ind += stan_data["n_obs"]

    parsed["shutter_time_coeffs"] = P[ind:ind+4] # Cubic in HA => 4
    ind += 4

    parsed["est_ray"] = P[ind]
    ind += 1
    parsed["est_o2"] = P[ind]
    ind += 1

    for key in ["est_h2o", "est_o3", "est_tau4000"] + ["est_p"]*p_per_night:
        parsed[key] = P[ind:ind+stan_data["n_night"]]
        ind += stan_data["n_night"]

    if 1 - p_per_night:
        parsed["est_p"] = P[ind]
        ind += 1

    parsed["flat_terms"] = []
    for j in range(2):
        parsed["flat_terms"].append([])

        for i in range(5):
            parsed["flat_terms"][-1].append(P[ind: ind+stan_data["n_lamb"]])
            ind += stan_data["n_lamb"]

    parsed["flat_terms"] = array(parsed["flat_terms"])
    
    parsed["dxdy_control"] = []
    for j in range(2):
        parsed["dxdy_control"].append(  P[ind:ind + stan_data["n_lamb"]]  )
        ind += stan_data["n_lamb"]
    parsed["dxdy_control"] = array(parsed["dxdy_control"])

    return parsed


def make_mod(parsed, stan_data, wv = None, nt = None): # wv = None => all wavelengths, nt = None => all nights
    

    the_model = []
    for i in range(stan_data["n_obs"]):
        this_night = stan_data["obs_nights"][i]
        this_stand = stan_data["obs_standards"][i]
        this_airmass = stan_data["obs_airmasses"][i]
        this_XC = stan_data["ES_XC"][i][wv]
        this_YC = stan_data["ES_YC"][i][wv]

        if p_per_night:
            this_p = parsed["est_p"][this_night]
        else:
            this_p = parsed["est_p"]

        long_exp = int(stan_data["obs_gray_errs"][i] < 0.025)

        if this_night == nt or nt == None:
            this_model =  (parsed["est_standards"][this_stand][wv]) * 10.**(-0.4*(
                parsed["est_standards_gray"][this_stand] +
                parsed["est_grays"][i] +
                
                parsed["flat_terms"][long_exp,0][wv]*this_XC + parsed["flat_terms"][long_exp,1][wv]*this_XC**2. +
                parsed["flat_terms"][long_exp,2][wv]*this_YC + parsed["flat_terms"][long_exp,3][wv]*this_YC**2. +
                parsed["flat_terms"][long_exp,4][wv]*this_YC*this_XC +

                parsed["dxdy_control"][long_exp,wv]*stan_data["obs_dxdy"][i][wv] + 

                stan_data["h2o_template"][wv] * (parsed["est_h2o"][this_night] * this_airmass) ** stan_data["h2o_power"][wv] +
                stan_data["o2_template"][wv] * (parsed["est_o2"] * this_airmass) ** stan_data["o2_power"][wv] +
                stan_data["o3_template"][wv] * this_airmass * parsed["est_o3"][this_night] +
                stan_data["rayleigh_template"][wv] * this_airmass * parsed["est_ray"] +
                parsed["est_tau4000"][this_night] * this_airmass * (stan_data["lambs"][wv]/4000.) ** this_p
            ))
            
            this_model *= (stan_data["obs_exptime"][i] - 0.0192 + (parsed["shutter_time_coeffs"][0] +
                                                                   parsed["shutter_time_coeffs"][1]*stan_data["scaled_HAs"][i] +
                                                                   parsed["shutter_time_coeffs"][2]*stan_data["scaled_HAs"][i]**2 +
                                                                   parsed["shutter_time_coeffs"][3]*stan_data["scaled_HAs"][i]**3))

            the_model.append(this_model)

    """
        parsed["the_second_model"][i]
    """
    the_model = array(the_model)
    if wv == None:
        the_model = the_model[:,0,:]

    est_calib = []

    if nt == None: # If all nights:
        for i in range(stan_data["n_night"]):
            inds = where(stan_data["obs_nights"] == i)[0]
            
            if wv == None: # If all waves
                tmp_my = sum(the_model[inds]/stan_data["obs_errs"][inds] * stan_data["obs_fluxes"][inds]/stan_data["obs_errs"][inds], axis = 0)
                tmp_mm = sum(the_model[inds]/stan_data["obs_errs"][inds] * the_model[inds]/stan_data["obs_errs"][inds], axis = 0)
            else:
                tmp_my = sum(the_model[inds]/stan_data["obs_errs"][inds,wv] * stan_data["obs_fluxes"][inds,wv]/stan_data["obs_errs"][inds,wv], axis = 0)
                tmp_mm = sum(the_model[inds]/stan_data["obs_errs"][inds,wv] * the_model[inds]/stan_data["obs_errs"][inds,wv], axis = 0)

            est_calib.append(tmp_my / tmp_mm)

            for ind in inds:
                the_model[ind] *= est_calib[i]
    else: # If a specific night
        inds = where(stan_data["obs_nights"] == nt)[0]

        if wv == None:
            tmp_my = sum(the_model/stan_data["obs_errs"][inds] * stan_data["obs_fluxes"][inds]/stan_data["obs_errs"][inds], axis = 0)
            tmp_mm = sum(the_model/stan_data["obs_errs"][inds] * the_model/stan_data["obs_errs"][inds], axis = 0)
        else:
            tmp_my = sum(the_model[:,wv]/stan_data["obs_errs"][inds,wv] * stan_data["obs_fluxes"][inds,wv]/stan_data["obs_errs"][inds,wv], axis = 0)
            tmp_mm = sum(the_model[:,wv]/stan_data["obs_errs"][inds,wv] * the_model[:,wv]/stan_data["obs_errs"][inds,wv], axis = 0)

        est_calib = tmp_my / tmp_mm


        the_model *= est_calib

    
    return the_model, array(est_calib)


quick_test = int(sys.argv[1])
p_per_night = int(sys.argv[2])
fit_for_shutter = int(sys.argv[3])
fit_for_dxdy = int(sys.argv[4])

#reject_large_pulls = int(sys.argv[5])


print "Loading...", time.asctime()
(stan_data, settings, aux_info) = pickle.load(open("save.pickle", 'rb'))
print "Loaded", time.asctime()

for key in stan_data:
    print "stan_data ", key

for key in aux_info:
    print "aux_info ", key

assert stan_data["n_night"] > 1, "The following won't work with n_night = 1!"

stan_data["obs_fluxes"] = array(stan_data["obs_fluxes"])
stan_data["obs_errs"] = array(stan_data["obs_errs"])
stan_data["obs_nights"] = array(stan_data["obs_nights"])
stan_data["obs_gray_errs"] = array(stan_data["obs_gray_errs"])


print stan_data["obs_fluxes"].shape

plt.plot(stan_data["shutter_HAs"], stan_data["shutter_meas"], '.')
plt.savefig("shutter.pdf")
plt.close()


def add_prior(quantity, x0, dx): # x0 is mean, dx is half-width
    return ((quantity - x0)/dx)**5.


def pullfn(*args):
    if len(args) == 1:
        P, passdata = args[0]
    elif len(args) == 2:
        P, passdata = args
    else:
        assert 0

    wv, nt, binpulls = passdata[0]
    parsed = parseP(P, stan_data)


    the_model, est_calib = make_mod(parsed, stan_data, wv = wv, nt = nt)

    if nt == None: # All nights
        if wv == None: # All waves
            assert stan_data["obs_fluxes"].shape == the_model.shape
            pulls = (stan_data["obs_fluxes"] - the_model)/stan_data["obs_errs"]

            if binpulls:
                newpulls = zeros([stan_data["n_obs"], 4], dtype=float64)
                for i in range(4):
                    newpulls[:,i] = mean(pulls[:,i*600:(i+1)*600], axis = 1)*sqrt(600)
                pulls = newpulls
        else:
            assert stan_data["obs_fluxes"][:,wv].shape == the_model.shape
            assert binpulls == 0

            pulls = (stan_data["obs_fluxes"][:,wv] - the_model)/stan_data["obs_errs"][:,wv]
        pulls = pulls.flatten()
        pulls = concatenate((pulls, parsed["est_grays"]/array(stan_data["obs_gray_errs"])))
    else:
        assert wv == None
        assert binpulls == 0

        inds = where(array(stan_data["obs_nights"]) == nt)
        assert stan_data["obs_fluxes"][inds].shape == the_model.shape
        pulls = (stan_data["obs_fluxes"][inds] - the_model)/stan_data["obs_errs"][inds]
        pulls = pulls.flatten()
        pulls = concatenate((pulls, parsed["est_grays"][inds]/stan_data["obs_gray_errs"][inds]))

    if 1 - binpulls:
        pulls = append(pulls, add_prior(parsed["est_ray"], 1, 0.5))
        pulls = append(pulls, add_prior(parsed["est_o2"], 1, 0.5))
        pulls = concatenate((pulls, add_prior(parsed["est_h2o"], 0.5, 0.5)))
        pulls = concatenate((pulls, add_prior(parsed["est_o3"], 1, 0.5)))
        pulls = concatenate((pulls, add_prior(parsed["est_tau4000"], 0.05, 0.05)))
        if p_per_night:
            pulls = concatenate((pulls, add_prior(parsed["est_p"], -1.5, 0.5)))
        else:
            pulls = append(pulls, add_prior(parsed["est_p"], -1.5, 0.5))

        pulls = concatenate((pulls, parsed["flat_terms"].flatten()/0.1))
        pulls = concatenate((pulls, parsed["dxdy_control"].flatten()/0.1));


    shutter_model = (parsed["shutter_time_coeffs"][0] +
                     parsed["shutter_time_coeffs"][1]*stan_data["shutter_HAs"] +
                     parsed["shutter_time_coeffs"][2]*stan_data["shutter_HAs"]**2 +
                     parsed["shutter_time_coeffs"][3]*stan_data["shutter_HAs"]**3)


    pulls = concatenate((pulls, (stan_data["shutter_meas"] - shutter_model)/0.006))
    
    return pulls.flatten()

def get_miniscale_dict():
    miniscale = {}


    miniscale["est_standards"] = zeros([stan_data["n_standard"], stan_data["n_lamb"]], dtype=float64)
    miniscale["est_standards_gray"] = zeros(stan_data["n_standard"], dtype=float64)
    miniscale["est_grays"] = zeros(stan_data["n_obs"], dtype=float64)
    miniscale["shutter_time_coeffs"] = zeros(4, dtype=float64)

    miniscale["est_ray"] = 0
    miniscale["est_o2"] = 0
    miniscale["est_h2o"] = [0]*stan_data["n_night"]
    miniscale["est_o3"] = [0]*stan_data["n_night"]
    miniscale["est_tau4000"] = [0]*stan_data["n_night"]
    if p_per_night:
        miniscale["est_p"] = [0]*stan_data["n_night"]
    else:
        miniscale["est_p"] = 0

    miniscale["flat_terms"] = zeros([2, 5, stan_data["n_lamb"]], dtype=float64)
    miniscale["dxdy_control"] = zeros([2, stan_data["n_lamb"]], dtype=float64)

    return miniscale


def make_pulls(parsedP, global_iter, suffix = ""):
    print "Making pulls"
    current_model = make_mod(parsedP, stan_data, wv = None, nt = None)[0]

    print "current_model", current_model.shape
    print "obs_fluxes", stan_data["obs_fluxes"].shape
    assert current_model.shape == stan_data["obs_fluxes"].shape
    save_img((stan_data["obs_fluxes"] - current_model)/stan_data["obs_errs"], "pulls_%03i%s.fits" % (global_iter, suffix))
    save_img(current_model, "model_%03i%s.fits" % (global_iter, suffix))


print time.asctime()

pool = mp.Pool(processes = 12)


ministart = {}

ministart["est_standards"] = array([aux_info["initial_standards"][item] for item in aux_info["standard_names"]])
ministart["est_standards_gray"] = zeros(stan_data["n_standard"], dtype=float64)
ministart["est_grays"] = zeros(stan_data["n_obs"], dtype=float64)
ministart["est_ray"] = 1.
ministart["est_o2"] = 1.
ministart["est_h2o"] = [0.5]*stan_data["n_night"]
ministart["est_o3"] = [0.8]*stan_data["n_night"]
ministart["est_tau4000"] = [0.05]*stan_data["n_night"]
if p_per_night:
    ministart["est_p"] = [-1.5]*stan_data["n_night"]
else:
    ministart["est_p"] = -1.5

ministart["flat_terms"] = zeros([2, 5, stan_data["n_lamb"]], dtype=float64)
ministart["dxdy_control"] = zeros([2, stan_data["n_lamb"]], dtype=float64)
ministart["shutter_time_coeffs"] = zeros(4, dtype=float64)

make_pulls(ministart, global_iter = 0)
P = unparseP(ministart)

print "Using initial for fundamental!!!"*10

print time.asctime()


for global_iter in range(1,300):
    wvs = range(stan_data["n_lamb"])*(1 - quick_test) + [0,1]*quick_test

    for wv in wvs:
        print "wv ", wv
        miniscale = get_miniscale_dict()
        miniscale["est_standards"] = []
        for i in range(stan_data["n_standard"]):
            miniscale["est_standards"].append(zeros(stan_data["n_lamb"], dtype=float64))
            if list(stan_data["nonfund_stand_inds"]).count(i):
                miniscale["est_standards"][i][wv] = 1.

        miniscale["est_standards"] = array(miniscale["est_standards"])
        miniscale["flat_terms"][:,:,wv] = 1.
        if fit_for_dxdy:
            miniscale["dxdy_control"][:,wv] = 1.
        miniscale = unparseP(miniscale)
    
        P, NA, NA = miniLM_new(ministart = P, miniscale = miniscale, residfn = pullfn, passdata = [wv, None, 0], verbose = (wv % 20) == 0, maxiter = 2, pool = pool)

    pickle.dump(parseP(P, stan_data), open("fit_results_iter=%03iA.pickle" % global_iter, 'wb'))

    nts = range(stan_data["n_night"])*(1 - quick_test) + [0, 1]*quick_test

    for nt in nts:
        print "nt ", nt
        
        miniscale = get_miniscale_dict()
        
        inds = where(array(stan_data["obs_nights"]) == nt)
        miniscale["est_grays"][inds] += 1.
        
        miniscale["est_h2o"][nt] = 1.
        miniscale["est_o3"][nt] = 1.
        miniscale["est_tau4000"][nt] = 1.
        if p_per_night:
            miniscale["est_p"][nt] = 1.
        
        miniscale = unparseP(miniscale)
    
        P, NA, NA = miniLM_new(ministart = P, miniscale = miniscale, residfn = pullfn, passdata = [None, nt, 0], verbose = False, maxiter = 2, pool = pool)

    pickle.dump(parseP(P, stan_data), open("fit_results_iter=%03iB.pickle" % global_iter, 'wb'))

    miniscale = get_miniscale_dict()

    miniscale["est_ray"] = 1
    miniscale["est_o2"] = 1
    if 1 - p_per_night:
        miniscale["est_p"] = 1

    miniscale = unparseP(miniscale)
    P, NA, NA = miniLM_new(ministart = P, miniscale = miniscale, residfn = pullfn, passdata = [None, None, 0], verbose = False, maxiter = 2)

    pickle.dump(parseP(P, stan_data), open("fit_results_iter=%03iC.pickle" % global_iter, 'wb'))

    miniscale = get_miniscale_dict()
    if 1 - quick_test:
        miniscale["est_grays"] += 1.
    else:
        miniscale["est_grays"][:4] += 1

    if fit_for_shutter:
        miniscale["shutter_time_coeffs"] += 1

    for i in range(stan_data["n_standard"])*(1 - quick_test) + [0, 1, 2]*quick_test:
        if list(stan_data["nonfund_stand_inds"]).count(i):
            miniscale["est_standards_gray"][i] = 1.

    miniscale = unparseP(miniscale)
    P, NA, NA = miniLM_new(ministart = P, miniscale = miniscale, residfn = pullfn, passdata = [None, None, 1], verbose = True, maxiter = 2, pool = pool)
    # Note: the binning implies that the shutter measurements are given more weight than in other fits.

    make_pulls(parseP(P, stan_data), global_iter = global_iter, suffix = "A")

    parsedP = parseP(P, stan_data)
    for i in range(stan_data["n_standard"]):
        if list(stan_data["nonfund_stand_inds"]).count(i):
            parsedP["est_standards"][i] *= 10**(-0.4*(parsedP["est_standards_gray"][i]))
            parsedP["est_standards_gray"][i] = 0
    assert all(abs(parsedP["est_standards_gray"]) < 0.00001)
    P = unparseP(parsedP)

    pickle.dump(parseP(P, stan_data), open("fit_results_iter=%03i.pickle" % global_iter, 'wb'))
    make_pulls(parseP(P, stan_data), global_iter = global_iter)

    #if reject_large_pulls and (global_iter > 1) and (global_iter % 10) == 0:
    


"""
wv_init = array([aux_info["initial_standards"][item] for item in aux_info["standard_names"]])


save_img(wv_results, "wv_results.fits")
save_img(wv_init, "wv_init.fits")
save_img(-2.5*log10(wv_results/wv_init), "wv_vs_init.fits")
"""

print "Done!"







