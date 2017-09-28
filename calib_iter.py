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

def unparseP(parsed):
    P = array([], dtype=float64)

    for i in range(stan_data["n_standard"]):
        P = concatenate((P, parsed["est_standards"][i]))
        
    for i in range(stan_data["n_standard"]):
        P = append(P, parsed["est_standards_gray"][i])

    P = concatenate((P, parsed["est_grays"]))
    P = append(P, parsed["est_ray"])
    P = append(P, parsed["est_o2"])
    
    for key in ["est_h2o", "est_o3", "est_tau4000", "est_p"]:
        P = concatenate((P, parsed[key]))
    
    for i in range(5):
        P = concatenate((P, parsed["flat_terms"][i]))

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

    parsed["est_ray"] = P[ind]
    ind += 1
    parsed["est_o2"] = P[ind]
    ind += 1

    for key in ["est_h2o", "est_o3", "est_tau4000", "est_p"]:
        parsed[key] = P[ind:ind+stan_data["n_night"]]
        ind += stan_data["n_night"]

    parsed["flat_terms"] = []
    for i in range(5):
        parsed["flat_terms"].append(P[ind: ind+stan_data["n_lamb"]])
        ind += stan_data["n_lamb"]
    parsed["flat_terms"] = array(parsed["flat_terms"])

    return parsed


def make_submodel(args):
    i, parsed, wv, nt = args

    this_night = stan_data["obs_nights"][i]
    
    this_stand = stan_data["obs_standards"][i]
    this_airmass = stan_data["obs_airmasses"][i]
    this_XC = stan_data["ES_XC"][i][wv]
    this_YC = stan_data["ES_YC"][i][wv]
    
    
    this_model =  (parsed["est_standards"][this_stand][wv]) * 10.**(-0.4*(
            parsed["est_standards_gray"][this_stand] +
            parsed["est_grays"][i] +
            
            parsed["flat_terms"][0][wv]*this_XC + parsed["flat_terms"][1][wv]*this_XC**2. +
            parsed["flat_terms"][2][wv]*this_YC + parsed["flat_terms"][3][wv]*this_YC**2. +
            parsed["flat_terms"][4][wv]*this_YC*this_XC +
            
            stan_data["h2o_template"][wv] * (parsed["est_h2o"][this_night] * this_airmass) ** stan_data["h2o_power"][wv] +
            stan_data["o2_template"][wv] * (parsed["est_o2"] * this_airmass) ** stan_data["o2_power"][wv] +
            stan_data["o3_template"][wv] * this_airmass * parsed["est_o3"][this_night] +
            stan_data["rayleigh_template"][wv] * this_airmass * parsed["est_ray"] +
            parsed["est_tau4000"][this_night] * this_airmass * (stan_data["lambs"][wv]/4000.) ** parsed["est_p"][this_night]
            ))
    
    this_model *= (stan_data["obs_exptime"][i] - 0.0192)
    return this_model


def make_mod(parsed, stan_data, wv = None, nt = None): # wv = None => all wavelengths, nt = None => all nights
    

    the_model = []
    for i in range(stan_data["n_obs"]):
        this_night = stan_data["obs_nights"][i]
        this_stand = stan_data["obs_standards"][i]
        this_airmass = stan_data["obs_airmasses"][i]
        this_XC = stan_data["ES_XC"][i][wv]
        this_YC = stan_data["ES_YC"][i][wv]

        if this_night == nt or nt == None:
            this_model =  (parsed["est_standards"][this_stand][wv]) * 10.**(-0.4*(
                parsed["est_standards_gray"][this_stand] +
                parsed["est_grays"][i] +
                
                parsed["flat_terms"][0][wv]*this_XC + parsed["flat_terms"][1][wv]*this_XC**2. +
                parsed["flat_terms"][2][wv]*this_YC + parsed["flat_terms"][3][wv]*this_YC**2. +
                parsed["flat_terms"][4][wv]*this_YC*this_XC +
                
                stan_data["h2o_template"][wv] * (parsed["est_h2o"][this_night] * this_airmass) ** stan_data["h2o_power"][wv] +
                stan_data["o2_template"][wv] * (parsed["est_o2"] * this_airmass) ** stan_data["o2_power"][wv] +
                stan_data["o3_template"][wv] * this_airmass * parsed["est_o3"][this_night] +
                stan_data["rayleigh_template"][wv] * this_airmass * parsed["est_ray"] +
                parsed["est_tau4000"][this_night] * this_airmass * (stan_data["lambs"][wv]/4000.) ** parsed["est_p"][this_night]
            ))
            
            this_model *= (stan_data["obs_exptime"][i] - 0.0192)
            the_model.append(this_model)

    """
        parsed["the_second_model"][i]
        this_model *= (merged["obs_exptime"][i] + (merged["shutter_time"][0] +
                                                   merged["shutter_time"][1]*stan_data["scaled_HAs"][i] +
                                                   merged["shutter_time"][2]*stan_data["scaled_HAs"][i]**2 +
                                                   merged["shutter_time"][3]*stan_data["scaled_HAs"][i]**3 - 0.0192))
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
    else:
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



def add_prior(quantity, x0, dx): # x0 is mean, dx is half-width
    return ((quantity - x0)/dx)**5.

def pullfn(P, passdata):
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
                    newpulls[:,i] = mean(pulls[:,i*600:(i+1)*600], axis = 1)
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
        pulls = concatenate((pulls, add_prior(parsed["est_p"], -1.5, 0.5)))
        pulls = concatenate((pulls, parsed["flat_terms"].flatten()/0.1))

    

    return pulls.flatten()

def get_miniscale_dict():
    miniscale = {}


    miniscale["est_standards"] = zeros([stan_data["n_standard"], stan_data["n_lamb"]], dtype=float64)
    miniscale["est_standards_gray"] = zeros(stan_data["n_standard"], dtype=float64)
    miniscale["est_grays"] = zeros(stan_data["n_obs"], dtype=float64)

    miniscale["est_ray"] = 0
    miniscale["est_o2"] = 0
    miniscale["est_h2o"] = [0]*stan_data["n_night"]
    miniscale["est_o3"] = [0]*stan_data["n_night"]
    miniscale["est_tau4000"] = [0]*stan_data["n_night"]
    miniscale["est_p"] = [0]*stan_data["n_night"]
    miniscale["flat_terms"] = zeros([5, stan_data["n_lamb"]], dtype=float64)

    return miniscale


def make_pulls(parsedP, global_iter, suffix = ""):
    print "Making pulls"
    current_model = make_mod(parsedP, stan_data, wv = None, nt = None)[0]

    print "current_model", current_model.shape
    print "obs_fluxes", stan_data["obs_fluxes"].shape
    assert current_model.shape == stan_data["obs_fluxes"].shape
    save_img((stan_data["obs_fluxes"] - current_model)/stan_data["obs_errs"], "pulls_%03i%s.fits" % (global_iter, suffix))


def run_wv_fit(args):
    P, wv = args
    print "wv ", wv

    miniscale = get_miniscale_dict()
    
    miniscale["est_standards"] = []
    for i in range(stan_data["n_standard"]):
        miniscale["est_standards"].append(zeros(stan_data["n_lamb"], dtype=float64))
        if list(stan_data["nonfund_stand_inds"]).count(i):
            miniscale["est_standards"][i][wv] = 1.

    miniscale["est_standards"] = array(miniscale["est_standards"])
    miniscale["flat_terms"][:,wv] = 1.
    miniscale = unparseP(miniscale)
    
    P, NA, NA = miniLM_new(ministart = P, miniscale = miniscale, residfn = pullfn, passdata = [wv, None, 0], verbose = False, maxiter = 2)
    
    return parseP(P, stan_data)

def run_nt_fit(args):
    P, nt = args

    print "nt ", nt
    
    miniscale = get_miniscale_dict()
    
    inds = where(array(stan_data["obs_nights"]) == nt)
    miniscale["est_grays"][inds] += 1.
    
    miniscale["est_h2o"][nt] = 1.
    miniscale["est_o3"][nt] = 1.
    miniscale["est_tau4000"][nt] = 1.
    miniscale["est_p"][nt] = 1.
    
    miniscale = unparseP(miniscale)
    
    P, NA, NA = miniLM_new(ministart = P, miniscale = miniscale, residfn = pullfn, passdata = [None, nt, 0], verbose = False, maxiter = 2)
    return parseP(P, stan_data)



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
ministart["est_p"] = [-1.5]*stan_data["n_night"]
ministart["flat_terms"] = zeros([5, stan_data["n_lamb"]], dtype=float64)

make_pulls(ministart, global_iter = 0)
P = unparseP(ministart)

print "Using initial for fundamental!!!"*10

print time.asctime()


for global_iter in range(1,15):
    wvs = range(stan_data["n_lamb"])*(1 - quick_test) + [0,1]*quick_test

    parsedP = parseP(P, stan_data)
    parsedPs = pool.map(run_wv_fit, [(P, wv) for wv in wvs])

    for wv in wvs:
        parsedP["flat_terms"][:,wv] = parsedPs[wv]["flat_terms"][:,wv]
        for i in range(stan_data["n_standard"]):
            parsedP["est_standards"][i][wv] = parsedPs[wv]["est_standards"][i][wv]
    P = unparseP(parsedP)

    nts = range(stan_data["n_night"])*(1 - quick_test) + [0, 1]*quick_test
    parsedP = parseP(P, stan_data)

    parsedPs = pool.map(run_nt_fit, [(P, nt) for nt in nts])
    
    for nt in nts:
        inds = where(array(stan_data["obs_nights"]) == nt)
        parsedP["est_grays"][inds] = parsedPs[nt]["est_grays"][inds]
        
        parsedP["est_h2o"][nt] = parsedPs[nt]["est_h2o"][nt]
        parsedP["est_o3"][nt] = parsedPs[nt]["est_o3"][nt]
        parsedP["est_tau4000"][nt] = parsedPs[nt]["est_tau4000"][nt]
        parsedP["est_p"][nt] = parsedPs[nt]["est_p"][nt]


    P = unparseP(parsedP)


    miniscale = get_miniscale_dict()

    miniscale["est_ray"] = 1
    miniscale["est_o2"] = 1

    miniscale = unparseP(miniscale)
    P, NA, NA = miniLM_new(ministart = P, miniscale = miniscale, residfn = pullfn, passdata = [None, None, 0], verbose = False, maxiter = 2)




    miniscale = get_miniscale_dict()
    if 1 - quick_test:
        miniscale["est_grays"] += 1.
    else:
        miniscale["est_grays"][:4] += 1

    for i in range(stan_data["n_standard"])*(1 - quick_test) + [0, 1, 2]*quick_test:
        if list(stan_data["nonfund_stand_inds"]).count(i):
            miniscale["est_standards_gray"][i] = 1.

    miniscale = unparseP(miniscale)
    P, NA, NA = miniLM_new(ministart = P, miniscale = miniscale, residfn = pullfn, passdata = [None, None, 1], verbose = True, maxiter = 2)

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



"""
wv_init = array([aux_info["initial_standards"][item] for item in aux_info["standard_names"]])


save_img(wv_results, "wv_results.fits")
save_img(wv_init, "wv_init.fits")
save_img(-2.5*log10(wv_results/wv_init), "wv_vs_init.fits")
"""

print "Done!"







