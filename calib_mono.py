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

            

if commands.getstatusoutput("ls save.pickle")[0] != 0:
    print "Couldn't find save.pickle!"
    assert 0

parser = argparse.ArgumentParser()

parser.add_argument("--ind", help="Wavelength Index", type=int)
parser.add_argument("--suff", help="Pickle Suffix", type=str, default = "")
parser.add_argument("--uncmod", help="Uncertainty Model: 1=Student's t, 2=Mixture Model, 3=Laplacian", type=int, default = 1)
parser.add_argument("--fitflat", help="Fit for Flat-Field", type=int, default = 0)
parser.add_argument("--fitnight", help="Fit for Night Slope", type=int, default = 0)
parser.add_argument("--fitxy", help="Fit for XY", type=int, default = 0)
parser.add_argument("--fitseeing", help="Fit for Seeing", type=int, default = 0)
parser.add_argument("--fitsflux", help="Fit for SfLUX", type=int, default = 0)
parser.add_argument("--fitHA", help="Fit HA cubic", type=int, default = 0)
parser.add_argument("--stan", help="Stan File Location, NOTE: Bypasses other flags!", type=str, default = None)
parser.add_argument("--atmpop", help="Model atmopshere population distribution", type=int, default=1)
parser.add_argument("--atmlim", help="Min atmospheric extinction/airmass", type=float, default=0)
parser.add_argument("--nseason", help="Number of seasons for atmosphere", type=int, default=1)
parser.add_argument("--fitatm", help="Fit for atmosphere. 1=Yes, 0=B13, -1=B13 No Aerosols", type=int, default=1)
parser.add_argument("--fitdxdy", help="Fit Red dx and Blue dx", type=int, default = 0)
parser.add_argument("--lightpickles", help="Just save median for each parameter", type=int, default = 0)
parser.add_argument("--applyshutter", help="Apply shutter latency model. Should be 0 for newer productions, e.g., 03-00", type = int, default = 0)

opts = parser.parse_args()

print "opts:"
print opts

ind = opts.ind


assert opts.fitsflux == 0
assert opts.fitxy == 0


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


stan_data = deepcopy(orig_stan_data)
stan_data["uncertainty_model"] = opts.uncmod
stan_data["hierch_atm"] = opts.atmpop
stan_data["atmlim"] = opts.atmlim
stan_data["fit_for_flat"] = opts.fitflat
stan_data["fit_for_night_slope"] = opts.fitnight
stan_data["fit_for_HA"] = opts.fitHA

stan_data["obs_exptime_cat"] = [int(exptime > 12.5) for exptime in aux_info["EFFTIME"]]
stan_data["n_exptime_cat"] = 2

stan_data["fit_for_seeing"] = opts.fitseeing
stan_data["fit_for_XY"] = opts.fitxy
stan_data["fit_for_SFLUX"] = opts.fitsflux
stan_data["fit_for_atm"] = opts.fitatm
stan_data["fit_for_dxdy"] = opts.fitdxdy
stan_data["apply_shutter"] = opts.applyshutter


for key in ["obs_fluxes", "obs_errs", "obs_fundstandard"]:
    stan_data[key] = array(stan_data[key])[:,ind]

print stan_data["obs_fluxes"].shape
low_SN_inds = where((stan_data["obs_fluxes"] < stan_data["obs_errs"]*19.)*(stan_data["obs_fluxes"] != 0))
if len(low_SN_inds[0]) > 0:
    print "Low S/N found! "
    print low_SN_inds
    print stan_data["obs_fluxes"][low_SN_inds]/stan_data["obs_errs"][low_SN_inds]
    assert 0

stan_data["obs_errs"] = 2.5/log(10.) * stan_data["obs_errs"]/stan_data["obs_fluxes"]
inds = where((stan_data["obs_fluxes"] <= 0) + isnan(stan_data["obs_fluxes"]) + isinf(stan_data["obs_fluxes"]) + isnan(stan_data["obs_errs"]) + isinf(stan_data["obs_errs"]) + (stan_data["obs_exptime"] < 0.2))
stan_data["obs_fluxes"] = -2.5*log10(stan_data["obs_fluxes"])

stan_data["obs_errs"][inds] = 100
stan_data["obs_fluxes"][inds] = 0



stan_data["ES_XC"] = []
stan_data["ES_YC"] = []

for i in range(len(aux_info["ALTITUDE"])):
    if ind < len(aux_info["blue_lambs"]):
        if isNone(aux_info["blue_files"][i]):
            lambx = 0
            lamby = 0
        else:
            lambx, lamby = get_xy_lambda(lamb = stan_data["lambs"][ind],
                                         zenith_angle = 90. - aux_info["ALTITUDE"][i],
                                         parallactic_angle = aux_info["ES_PARAN_B"][i],
                                         x0 = aux_info["ES_XC_B"][i], y0 = aux_info["ES_YC_B"][i],
                                         lref = 5000.)
    else:
        if isNone(aux_info["red_files"][i]):
            lambx = 0
            lamby = 0
        else:
            lambx, lamby = get_xy_lambda(lamb = stan_data["lambs"][ind],
                                         zenith_angle = 90. - aux_info["ALTITUDE"][i],
                                         parallactic_angle = aux_info["ES_PARAN_R"][i],
                                         x0 = aux_info["ES_XC_R"][i], y0 = aux_info["ES_YC_R"][i],
                                         lref = 5000.)

    stan_data["ES_XC"].append(lambx/4.)
    stan_data["ES_YC"].append(lamby/4.)


stan_data["dairmass_dt"] = array(stan_data["obs_airmasses"]) - 1./sin(array(aux_info["ALTITUDE"])/(180./pi))
print "dairmass_dt", std(stan_data["dairmass_dt"]), len(stan_data["dairmass_dt"])
stan_data["obs_EWNS"] = array([min(az, abs(180 - az), abs(360 - az))/90. for az in aux_info["AZIMUTH"]])

plt.figure()
plt.plot(aux_info["AZIMUTH"], stan_data["obs_EWNS"], '.')
plt.savefig("az.pdf")
plt.close()



if ind < len(aux_info["blue_lambs"]):
    (x1d, y1d, pltz) = pickle.load(open("../blue_dx.pickle", 'rb'))
else:
    (x1d, y1d, pltz) = pickle.load(open("../red_dy.pickle", 'rb'))

ifndxdy = RectBivariateSpline(x1d, y1d, pltz, kx = 1, ky = 1)

stan_data["obs_dxdy"] = []

plt.figure()
for i in range(len(aux_info["ALTITUDE"])):
    tmpx = cos(aux_info["ALTITUDE"][i]/57.2957795)*cos(aux_info["AZIMUTH"][i]/57.2957795)
    tmpy = cos(aux_info["ALTITUDE"][i]/57.2957795)*sin(aux_info["AZIMUTH"][i]/57.2957795)
    stan_data["obs_dxdy"].append(float(ifndxdy(tmpx, tmpy)))
    if random.random() < 0.1:
        scaledc = (stan_data["obs_dxdy"][i] + 10)/20.
        plt.plot(tmpx, tmpy, 'o', color = (scaledc, 1 - scaledc, 1 - scaledc))

stan_data["obs_dxdy"] = array(stan_data["obs_dxdy"])
stan_data["obs_dxdy"] -= median(stan_data["obs_dxdy"])

plt.savefig("obs_dxdy.pdf")
plt.close()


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
stan_data["atm_k_B13"] = B12_fn(stan_data["lambs"][ind])
B12_fn = interp1d(B12_x, B12_y - B12_aero, kind = 'linear')
stan_data["atm_k_B13_noaero"] = B12_fn(stan_data["lambs"][ind]) # 2013, not 2012


if opts.stan == None:
    stanfl = "../stan_mono.txt"
else:
    stanfl = opts.stan

fit = pystan.stan(file=stanfl, data=stan_data,
                  iter=2000, chains=4, n_jobs = 8,# sample_file = getcwd() + "/calib_samples.dat",
              refresh = 10)

fit_params = fit.extract(permuted=True)


if opts.lightpickles == 0:
    if ind % 20 == 0:
        pickle.dump(fit_params, open("pickle_files/pickle_%04i_wv=%.3f%s.txt" % (ind, stan_data["lambs"][ind], opts.suff), 'wb'))
else:
    light_params = {}
    for key in fit_params:
        light_params[key] = array([median(fit_params[key], axis = 0)])
    
    pickle.dump(light_params, open("pickle_files/pickle_%04i_wv=%.3f%s.txt" % (ind, stan_data["lambs"][ind], opts.suff), 'wb'))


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
