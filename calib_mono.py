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
from scipy.interpolate import interp1d
from FileRead import readcol


def NMAD(vals):
    return 1.426*median(abs(array(vals) - median(vals)))
    

def get_seeing_basis():
    seeing_nodes = [0.5, 0.8, 1.0, 1.5, 2.0] # SEEING_R
    
    ifns = []
    for i in range(len(seeing_nodes)):
        if i != 2:
            ytmp = zeros(len(seeing_nodes), dtype=float64)
            ytmp[i] = 1
            
            ifns.append(interp1d(seeing_nodes, ytmp, kind = 'quadratic', fill_value = 0, bounds_error = False))
            plot_x = linspace(seeing_nodes[0], seeing_nodes[-1], 100)
            plt.plot(plot_x, ifns[-1](plot_x))
    plt.savefig("seeing_basis.pdf")
    plt.close()

    return ifns


def get_XY_basis():
    XY_nodes = [-0.3, -0.15, 0, 0.15, 0.3] # ES_XY_B

    ifns = []
    for i in range(len(XY_nodes)):
        if i != 2:
            ytmp = zeros(len(XY_nodes),dtype=float64)
            ytmp[i] = 1
            
            ifns.append(interp1d(XY_nodes, ytmp,kind = 'quadratic', fill_value = 0, bounds_error =False))
            plot_x = linspace(XY_nodes[0], XY_nodes[-1], 100)
            plt.plot(plot_x, ifns[-1](plot_x))
    plt.savefig("XY_basis.pdf")
    plt.close()

    return ifns


def get_SFLUX_basis():
    SFLUX_nodes = [-300000, 0, 300000, 800000] # SFLUX_B
    ifns = []
    for i in range(len(SFLUX_nodes)):
        if i != 1:
            ytmp = zeros(len(SFLUX_nodes),dtype=float64)
            ytmp[i] = 1

            ifns.append(interp1d(SFLUX_nodes, ytmp,kind = 'quadratic', fill_value = 0, bounds_error =False))
            plot_x = linspace(SFLUX_nodes[0], SFLUX_nodes[-1], 100)
            plt.plot(plot_x, ifns[-1](plot_x))
    plt.savefig("SFLUX_basis.pdf")
    plt.close()

    return ifns

            

parser = argparse.ArgumentParser()

parser.add_argument("--ind", help="Wavelength Index", type=int)
parser.add_argument("--suff", help="Pickle Suffix", type=str, default = "")
parser.add_argument("--uncmod", help="Uncertainty Model: 1=Student's t, 2=Mixture Model, 3=Laplacian", type=int, default = 1)
parser.add_argument("--fitflat", help="Fit for Flat-Field", type=int, default = 0)
parser.add_argument("--fitnight", help="Fit for Night Slope", type=int, default = 0)
parser.add_argument("--fitxy", help="Fit for XY", type=int, default = 0)
parser.add_argument("--fitseeing", help="Fit for Seeing", type=int, default = 0)
parser.add_argument("--fitsflux", help="Fit for SfLUX", type=int, default = 0)
parser.add_argument("--stan", help="Stan File Location, NOTE: Bypasses other flags!", type=str, default = None)
parser.add_argument("--atmpop", help="Model atmopshere population distribution", type=int, default=1)
parser.add_argument("--atmlim", help="Min atmospheric extinction/airmass", type=float, default=0)
parser.add_argument("--nseason", help="Number of seasons for atmosphere", type=int, default=1)


opts = parser.parse_args()

print "opts:"
print opts

ind = opts.ind

commands.getoutput("mkdir standards_txt")
commands.getoutput("mkdir pickle_files")
(orig_stan_data, settings, aux_info) = pickle.load(open("save.pickle", 'rb'))


#winds = arange(0, orig_stan_data["n_lamb"])#, 20)

seeing_R_basis = get_seeing_basis()
XY_B_basis = get_XY_basis()
SFLUX_B_basis = get_SFLUX_basis()

wvals = []
standard_measures = {}
standard_dmeasures = {}

for key in aux_info["standard_names"]:
    standard_measures[key] = []
    standard_dmeasures[key] = []

if 1:
    stan_data = deepcopy(orig_stan_data)
    stan_data["uncertainty_model"] = opts.uncmod
    stan_data["hierch_atm"] = opts.atmpop
    stan_data["atmlim"] = opts.atmlim
    stan_data["fit_for_flat"] = opts.fitflat
    stan_data["fit_for_night_slope"] = opts.fitnight

    stan_data["obs_exptime_cat"] = [int(exptime > 12.5) for exptime in aux_info["EFFTIME"]]

    stan_data["obs_exptime"] = array(aux_info["EFFTIME"])
    stan_data["n_exptime_cat"] = 2

    stan_data["fit_for_seeing"] = opts.fitseeing
    stan_data["fit_for_XY"] = opts.fitxy
    stan_data["fit_for_SFLUX"] = opts.fitsflux

    for key in ["obs_fluxes", "obs_errs", "obs_fundstandard"]:
        stan_data[key] = array(stan_data[key])[:,ind]


    [shutter_HAs, shutter_meas] = readcol("../latency_all_points.dat", 'ff')
    shutter_HAs /= 6. # Maximum is 6 hours or 90 degrees
    stan_data["n_shutter"] = len(shutter_HAs)
    stan_data["shutter_HAs"] = shutter_HAs
    stan_data["shutter_meas"] = shutter_meas
    

    print stan_data["obs_fluxes"].shape
    low_SN_inds = where((stan_data["obs_fluxes"] < stan_data["obs_errs"]*19.)*(stan_data["obs_fluxes"] != 0))
    if len(low_SN_inds[0]) > 0:
        print "Low S/N found! "
        print low_SN_inds
        print stan_data["obs_fluxes"][low_SN_inds]/stan_data["obs_errs"][low_SN_inds]
        assert 0

    stan_data["obs_errs"] = 2.5/log(10.) * stan_data["obs_errs"]/stan_data["obs_fluxes"]
    inds = where(isnan(stan_data["obs_errs"]) + isinf(stan_data["obs_errs"]) + (stan_data["obs_exptime"] < 0.2))
    stan_data["obs_fluxes"] = -2.5*log10(stan_data["obs_fluxes"])

    stan_data["obs_errs"][inds] = 100
    stan_data["obs_fluxes"][inds] = 0

    ES_XC = array(aux_info["ES_XC_B"], dtype=float64)
    ES_YC = array(aux_info["ES_YC_B"], dtype=float64)

    missing_inds = where(isnan(ES_XC) | isnan(ES_YC))
    ES_XC[missing_inds] = 0
    ES_YC[missing_inds] = 0

    

    stan_data["ES_XC"] = ES_XC # _B has somewhat more of a correlation than R
    stan_data["ES_YC"] = ES_YC

    
    scaled_seeing = []
    scaled_XY = []
    scaled_SFLUX = []


    for i in range(len(aux_info["ES_XY_B"])):

        tmp = []
        for j in range(len(seeing_R_basis)):
            if aux_info["SEEING_R"][i] != None:
                tmp.append(aux_info["SEEING_R"][i])
            else:
                tmp.append(0.)
        scaled_seeing.append(tmp)

        tmp = []
        for j in range(len(XY_B_basis)):
            if aux_info["ES_XY_B"][i] != None:
                tmp.append(aux_info["ES_XY_B"][i])
            else:
                tmp.append(0.)
        scaled_XY.append(tmp)

        tmp = []
        for j in range(len(SFLUX_B_basis)):
            if aux_info["ES_SFLUX_B"][i] != None:
                tmp.append(aux_info["ES_SFLUX_B"][i])
            else:
                tmp.append(0.)
        scaled_SFLUX.append(tmp)


    stan_data["scaled_seeing"] = scaled_seeing
    stan_data["scaled_XY"] = scaled_XY
    stan_data["scaled_SFLUX"] = scaled_SFLUX


    stan_data["obs_fundstandard"] = -2.5*log10(stan_data["obs_fundstandard"])

    nonfund_stand_inds = []
    j = 0
    for i in range(stan_data["n_standard"] - stan_data["n_fundstandard"]):
        while list(stan_data["fund_stand_inds"]).count(i+j) > 0:
            j += 1
        nonfund_stand_inds.append(i+j)
    
    stan_data["nonfund_stand_inds"] = nonfund_stand_inds
    print stan_data["nonfund_stand_inds"], stan_data["fund_stand_inds"]

    JD_wrt_mid = []
 
    for i in range(stan_data["n_obs"]):
        night_inds = where(array(stan_data["obs_nights"]) == stan_data["obs_nights"][i])
        JD_night = array(aux_info["JD"])[night_inds]
        JD_night = mean(JD_night)

        JD_wrt_mid.append(aux_info["JD"][i] - JD_night)
    
    stan_data["JD_wrt_mid"] = JD_wrt_mid
    print "JD_wrt_mid", JD_wrt_mid

    obs_seasons = []
    for i in range(stan_data["n_night"]):
        night_inds = where(array(stan_data["obs_nights"]) == i)
        JD_night = array(aux_info["JD"])[night_inds]
        JD_night = mean(JD_night)

        obs_seasons.append(array(floor(
                    ((JD_night - 2453371.5)/365.2422 % 1.)*opts.nseason
                    ), dtype=int16))
        

    stan_data["n_season"] = opts.nseason

    stan_data["obs_seasons"] = array(obs_seasons)
    stan_data["obs_seasons"] -= stan_data["obs_seasons"].min() # Just in case no Winter data!

    print 'list(stan_data["obs_seasons"])', list(stan_data["obs_seasons"]), len(stan_data["obs_seasons"])

    [B12_x, B12_y, NA, NA, NA, B12_aero] = readcol("../atmosphere/atmosphericExtinction.txt", 'ff,fff,f')
    B12_fn = interp1d(B12_x, B12_y, kind = 'linear')
    stan_data["B12_atm_k"] = B12_fn(stan_data["lambs"][ind])
    B12_fn = interp1d(B12_x, B12_y - B12_aero, kind = 'linear')
    stan_data["B12_atm_k_noaero"] = B12_fn(stan_data["lambs"][ind])


    if opts.stan == None:
        stanfl = "../stan_mono.txt"
    else:
        stanfl = opts.stan

    fit = pystan.stan(file=stanfl, data=stan_data,
                      iter=2000, chains=4, n_jobs = 8,# sample_file = getcwd() + "/calib_samples.dat",
                  refresh = 10)

    fit_params = fit.extract(permuted=True)
    if ind % 20 == 0:
        pickle.dump(fit_params, open("pickle_files/pickle_%04i_wv=%.3f%s.txt" % (ind, stan_data["lambs"][ind], opts.suff), 'wb'))

    est_standards = 10.**(-0.4*fit_params["est_standards"])

    for i in range(stan_data["n_standard"]):
        print median(est_standards[:,i]), std(est_standards[:,i]), aux_info["standard_names"][i], stan_data["lambs"][ind]
        standard_measures[aux_info["standard_names"][i]].append(median(est_standards[:,i]))
        standard_dmeasures[aux_info["standard_names"][i]].append(NMAD(est_standards[:,i]))

    wvals.append(stan_data["lambs"][ind])

    for key in fit_params:
        print key, median(fit_params[key])

    print fit

"""
for key in standard_measures:
    f = open("standards_txt/" + key + ".txt", 'w')
    for x, y, dy in zip(wvals, standard_measures[key], standard_dmeasures[key]):
        f.write("%f  %f  %f\n" % (x, y, dy))
        f.flush()

    f.close()
"""
