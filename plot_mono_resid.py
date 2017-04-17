from numpy import *
from matplotlib import use
use("PDF")
import matplotlib.pyplot as plt
import sys
import cPickle as pickle
from scipy.stats import gaussian_kde
from scipy.interpolate import interp1d
from FileRead import writecol
from DavidsNM import save_img
import matplotlib.patches as patches
from matplotlib.backends.backend_pdf import PdfPages
import commands
import glob
import time
import pyfits


def val_to_rgb(val):
    xvals = [-1e-6, 0.1, 0.325, 0.55, 0.775, 1.0 + 1.e-6]
    rvals = [0.5, 0., 0., 0., 0.8, 1.] #indigo, blue, cyan, green, yellow, red
    gvals = [0.,  0., 0.8, 1., 0.8, 0.]
    bvals = [1., 1., 0.8, 0., 0., 0.]
    
    return (float(interp1d(xvals, rvals, kind = 'linear')(val)),
            float(interp1d(xvals, gvals, kind = 'linear')(val)),
            float(interp1d(xvals, bvals, kind = 'linear')(val)))


def bin_points(x, y, bins, robust):
    assert len(x) == len(y)

    xvals = [[] for i in range(len(bins) - 1)]
    yvals = [[] for i in range(len(bins) - 1)]

    for j in range(len(bins) - 1):
        inds = where((x >= bins[j])*(x < bins[j+1])*(1 - isnan(array(y))))
        xvals[j] = array(x)[inds]
        yvals[j] = array(y)[inds]


    if robust:
        return [median(item) for item in xvals if len(item) > 1], [median(item) for item in yvals if len(item) > 1], [NMAD(item)/sqrt(len(item)*1.) for item in yvals if len(item) > 1]
    else:
        return [mean(item) for item in xvals if len(item) > 1], [mean(item) for item in yvals if len(item) > 1], [std(item, ddof=1)/sqrt(len(item)*1.) for item in yvals if len(item) > 1]




def NMAD(vals):
    inds = where(1 - isnan(vals) - isinf(vals))
    good_vals = vals[inds]

    return 1.4826*median(abs(good_vals - median(good_vals)))


def str_to_HA(thestr):
    if thestr[0] == "-":
        thesign = -1
        parsed = thestr[1:].split(":")
    else:
        thesign = 1
        parsed = thestr.split(":")
    return thesign*15.*(float(parsed[0]) + float(parsed[1])/60. + float(parsed[1])/3600.)

print "Loading save.pickle..."
(stan_data, settings, aux_info) = pickle.load(open( "save.pickle", "rb" ) )



for key in stan_data:
    print "stan_data", key,
    try:
        print stan_data[key].shape
    except:

        print
for key in aux_info:
    print "aux_info", key,
    try:
        print aux_info[key].shape
    except:
        print


aux_info["HA"] = [str_to_HA(item) for item in aux_info["HA"]]

mono_pickles = glob.glob("pickle_files/*")
mono_pickles.sort()

nwave = len(mono_pickles)
waves = array([float(item.split("wv=")[-1].split(".txt")[0]) for item in mono_pickles])



print waves

label_inds = list(around(linspace(0, nwave - 1, 5.)))

scaled_waves = (waves - waves.min())/(waves.max() - waves.min())

all_wave_model = zeros([stan_data["n_obs"], nwave], dtype=float64)
stan_data["obs_fluxes"] = -2.5*log10(stan_data["obs_fluxes"])
all_wave_data = array(stan_data["obs_fluxes"])[:,::20]

print all_wave_model.shape
print all_wave_data.shape

if 0:
    for i in range(nwave):
        print "Loading ", mono_pickles[i], time.asctime()
        fit_results = pickle.load(open(mono_pickles[i], "rb" ) )
        #for key in fit_results:
        #    print key
        
        all_wave_model[:, i] = median(fit_results["the_model"], axis = 0)

    all_wave_resid = all_wave_data - all_wave_model
    save_img(all_wave_resid, "all_wave_resid.fits")

else:
    f = pyfits.open("all_wave_resid.fits")
    all_wave_resid = f[0].data
    f.close()

save_img(all_wave_model, "all_wave_model.fits")
save_img(all_wave_data, "all_wave_data.fits")



for key in ["ALTITUDE", "AZIMUTH", "ES_CHI2", "ES_XC", "ES_YC", "ES_XY", "ES_E0", "ES_A0", "ES_A1", "ES_A2", "SEEING", "HA"]:
    print "Plotting ", key

    for robust in [0, 1]:
        plt.figure(figsize = (8,12))

        plt.subplot(2,1,1)
        x = aux_info[key]
        xscatter = (array(x).max() - array(x).min())/60.


        for i in range(nwave):
            the_color = val_to_rgb(scaled_waves[i])
            if label_inds.count(i):
                the_label = "%.2f" % waves[i]
            else:
                the_label = ""

            y = all_wave_resid[:, i]
            binx, biny, bindy = bin_points(array(x), array(y), bins = linspace(array(x).min()*0.99, array(x).max()*1.01, 15), robust = robust)
            #plt.errorbar(binx + random.normal(size = len(binx))*xscatter, biny, yerr=bindy, fmt = '.', color= the_color, capsize = 0, zorder = 3, linewidth = 2)
            plt.plot(binx + random.normal(size = len(binx))*xscatter, biny, '.', color= the_color, label = the_label)


        plt.legend(loc = 'best')
        plt.xlabel(key)
        plt.ylabel("Binned Residual (mag)")
        xlim = plt.xlim()

        plt.subplot(2,1,2)
        plt.hist(x, bins = linspace(array(x).min()*0.99, array(x).max()*1.01, 15))
        plt.title(key)
        plt.xlim(xlim)

        plt.savefig("resid_vs_%s_%s.pdf" % (key, "mean"*(1 - robust) + "median"*robust))
        plt.close()
