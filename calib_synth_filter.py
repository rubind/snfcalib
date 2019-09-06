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
import sys
import argparse
from scipy.interpolate import interp1d, RectBivariateSpline
from FileRead import readcol
from calib_functions import get_xy_lambda, isNone


def NMAD(vals):
    return 1.426*median(abs(array(vals) - median(vals)))
    

if commands.getstatusoutput("ls save.pickle")[0] != 0:
    print "Couldn't find save.pickle!"
    assert 0

parser = argparse.ArgumentParser()

parser.add_argument("--lmin", help="Min Wavelength", type=float)
parser.add_argument("--lmax", help="Max Wavelength", type=float)
parser.add_argument("--stan", help="Stan File", type=str)
parser.add_argument("--snnodes", help="Nodes of S/N", type=int, default = 0)



opts = parser.parse_args()

print "opts:"
print opts

print "This isn't real synthetic photometry. I'm just taking the average in the range, not multipled by lambda * dlambda. This code is intended to be used over small enough ranges that second-order terms are negligible. E.g., the atmospheric extinction or lamp slope for each night."


(orig_stan_data, settings, aux_info) = pickle.load(open("save.pickle", 'rb'))


stan_data = deepcopy(orig_stan_data)


winds = where((stan_data["lambs"] >= opts.lmin)*(stan_data["lambs"] <= opts.lmax))
n_lamb = len(winds[0])

print("n_lamb", n_lamb)


stan_data["obs_fluxes"] = array([mean(stan_data["obs_fluxes"][k][winds]) for k in range(stan_data["n_obs"])], dtype=float64)
stan_data["obs_errs"] = array([sqrt(   sum(stan_data["obs_errs"][k][winds]**2.)  )/n_lamb for k in range(stan_data["n_obs"])], dtype=float64)
stan_data["obs_fundstandard"] = array([mean(stan_data["obs_fundstandard"][k][winds]) for k in range(stan_data["n_fundstandard"])], dtype=float64)


bad_mask = isnan(stan_data["obs_fluxes"]) + isinf(stan_data["obs_fluxes"]) + isnan(stan_data["obs_errs"]) + isinf(stan_data["obs_errs"]) + (stan_data["obs_exptime"] < 0.2)
bad_inds = where(bad_mask)
good_inds = where(1 - bad_mask)

stan_data["obs_errs"][bad_inds] = mean(stan_data["obs_errs"][good_inds])*100
stan_data["obs_fluxes"][bad_inds] = 0

S_to_Ns = stan_data["obs_fluxes"]/stan_data["obs_errs"]

d_obs_d_S_to_N = zeros([stan_data["n_obs"], opts.snnodes], dtype=float64)
if opts.snnodes > 1:
    basis_fns = []
    good_SN_inds = where(S_to_Ns > 1)
    basis_nodes = exp(linspace(log(S_to_Ns[good_SN_inds].min()*0.99), log(S_to_Ns[good_SN_inds].max()*1.01), opts.snnodes))

    for i in range(opts.snnodes):
            basis_yvals = zeros(opts.snnodes, dtype=float64)
            basis_yvals[i] = 1.
            basis_fns.append(interp1d(basis_nodes, basis_yvals, kind = 'linear', fill_value = 0, bounds_error = False))
        

    for i in range(stan_data["n_obs"]):
        for j in range(opts.snnodes):
            if j != (opts.snnodes - 2):
                d_obs_d_S_to_N[i, j] = basis_fns[j](S_to_Ns[i])
            
    save_img(d_obs_d_S_to_N, "d_obs_d_S_to_N.fits")
    stan_data["basis_nodes"] = basis_nodes


stan_data["StoN_nodes"] = opts.snnodes
stan_data["d_d_StoN"] = d_obs_d_S_to_N

stan_data["n_exptime_cat"] = 1
stan_data["n_season"] = 1

stan_data["obs_seasons"] = [0]*stan_data["n_night"]
stan_data["obs_exptime_cat"] = [0]*stan_data["n_obs"]

stan_data["scaled_HAs"] = zeros(stan_data["n_obs"], dtype=float64)
stan_data["scaled_seeing"] = zeros([stan_data["n_obs"], 4], dtype=float64)
stan_data["scaled_E0"] = zeros([stan_data["n_obs"], 3], dtype=float64)
stan_data["scaled_XY"] = zeros([stan_data["n_obs"], 4], dtype=float64)
stan_data["scaled_SFLUX"] = zeros([stan_data["n_obs"], 3], dtype=float64)
stan_data["JD_wrt_mid"] = zeros(stan_data["n_obs"], dtype=float64)
stan_data["obs_dxdy"] = zeros(stan_data["n_obs"], dtype=float64)
stan_data["ES_XC"] = zeros(stan_data["n_obs"], dtype=float64)
stan_data["ES_YC"] = zeros(stan_data["n_obs"], dtype=float64)

stan_data["uncertainty_model"] = 1 # 0 -> Gaussian, 1 -> Student's t, 2 -> Mixture-Model, 3 -> Laplacian
stan_data["hierch_atm"] = 1
stan_data["atmlim"] = -0.1
stan_data["fit_for_atm"] = 1

for key in ["fit_for_flat", "fit_for_night_slope", "fit_for_seeing", "fit_for_XY", "fit_for_SFLUX", "fit_for_HA", "fit_for_dxdy", "fit_for_E0"]:
    stan_data[key] = 0

stan_data["atm_k_B13"] = 1.
stan_data["atm_k_B13_noaero"] = 1.

stan_data["n_shutter"] = 1
stan_data["apply_shutter"] = 0
stan_data["shutter_HAs"] = [1.]
stan_data["shutter_meas"] = [10.]

stan_data["log_not_linear_flux"] = 0


pickle.dump(stan_data, open("stan_data_wv=%.3f_%.3f_%i.txt" % (opts.lmin, opts.lmax, opts.snnodes), 'wb'))


fit = pystan.stan(file=opts.stan, data=stan_data,
                  iter=5000, chains=4, n_jobs = 8,# sample_file = getcwd() + "/calib_samples.dat",
                  refresh = 10)

fit_params = fit.extract(permuted=True)

pickle.dump(fit_params, open("pickle_wv=%.3f_%.3f_%i.txt" % (opts.lmin, opts.lmax, opts.snnodes), 'wb'))





for key in fit_params:
    print key, median(fit_params[key])

print fit

