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
import sys
import multiprocessing as mp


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

def read_pickle(pfl):
    print "Loading ", pfl
    fit_results = pickle.load(open(pfl, "rb" ) )
    return  median(fit_results["the_model"], axis = 0)
  

reread = int(sys.argv[1])

plot_resid_waves = [0, 760, 780]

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
pickle_inds = [int(item.split("_")[-2]) for item in mono_pickles]


print waves

label_inds = list(around(linspace(0, nwave - 1, 5.)))

scaled_waves = (waves - waves.min())/(waves.max() - waves.min())

all_wave_model = zeros([stan_data["n_obs"], nwave], dtype=float64)
stan_data["obs_fluxes"] = -2.5*log10(stan_data["obs_fluxes"])
all_wave_data = array(stan_data["obs_fluxes"])[:,::20]

print all_wave_model.shape
print all_wave_data.shape


if reread:
    thread_count = 12
    print "Reading using %i threads..." % thread_count
    pool = mp.Pool(processes = thread_count)
    all_wave_model = pool.map(read_pickle, mono_pickles)

    all_wave_model = transpose(array(all_wave_model))

    all_wave_resid = all_wave_data - all_wave_model
    save_img(all_wave_resid, "all_wave_resid.fits")

else:
    f = pyfits.open("all_wave_resid.fits")
    all_wave_resid = f[0].data
    f.close()

save_img(all_wave_model, "all_wave_model.fits")
save_img(all_wave_data, "all_wave_data.fits")


keys_to_plot = ["ALTITUDE", "AZIMUTH", "HA",
                "ES_CHI2_B", "ES_CHI2_R", "ES_XC_B", "ES_XC_R",
                "ES_YC_B", "ES_YC_R", "ES_XY_B", "ES_XY_R",
                "ES_E0_B", "ES_E0_R", "ES_A0_B", "ES_A0_R",
                "ES_A1_B", "ES_A1_R", "ES_A2_B", "ES_A2_R",
                "SEEING_B", "SEEING_R",
                "DETTEMP_B", "DETTEMP_R", "SPECRES_B", "SPECRES_R"]

for key in keys_to_plot:
           
    print "Plotting ", key


    for robust in [0, 1]:
        plt.figure(1, figsize = (8,18))
        plt.figure(2, figsize = (8, 18))

        x = array(aux_info[key])
        
        good_inds = where(1 - equal(x, None))
        x = x[good_inds]

        xscatter = (x.max() - x.min())/60.
        xlimrange = [1e100, -1e100]


        for i in range(nwave):
            the_color = val_to_rgb(scaled_waves[i])
            if label_inds.count(i):
                the_label = "%.2f" % waves[i]
            else:
                the_label = ""

            y = all_wave_resid[:, i][good_inds]
            shortinds = where(array(stan_data["obs_gray_errs"])[good_inds] > 0.025)
            longinds = where(array(stan_data["obs_gray_errs"])[good_inds] < 0.025)

            plt.figure(1)
            plt.subplot(3,1,1)
            binx, biny, bindy = bin_points(array(x)[shortinds], array(y)[shortinds], bins = linspace(array(x).min()*0.99, array(x).max()*1.01, 15), robust = robust)
            plt.plot(binx + random.normal(size = len(binx))*xscatter, biny, '.', color= the_color, label = the_label)
            plt.title("Short")
            xlimrange[0] = min(xlimrange[0], plt.xlim()[0])
            xlimrange[1] = max(xlimrange[1], plt.xlim()[1])

            plt.subplot(3,1,2)
            binx, biny, bindy = bin_points(array(x)[longinds], array(y)[longinds], bins = linspace(array(x).min()*0.99, array(x).max()*1.01, 15), robust = robust)
            plt.plot(binx + random.normal(size = len(binx))*xscatter, biny, '.', color= the_color, label = the_label)
            plt.title("Long")
            xlimrange[0] = min(xlimrange[0], plt.xlim()[0])
            xlimrange[1] = max(xlimrange[1], plt.xlim()[1])

            if plot_resid_waves.count(pickle_inds[i]) and robust == 1:
                plt.figure(2)
                plt.subplot(3,1,1+plot_resid_waves.index(pickle_inds[i]))
               
                plt.plot(array(x)[shortinds], array(y)[shortinds], '.', color = 'r')
                plt.plot(array(x)[longinds], array(y)[longinds], '.', color = 'b')
                plt.title("wave=" + str(waves[i]))
                plt.axhline(0)

        plt.figure(1)
        plt.legend(loc = 'best')
        plt.xlabel(key)
        plt.ylabel("Binned Residual (mag)")


        plt.subplot(3,1,3)
        plt.hist(x, bins = linspace(array(x).min()*0.99, array(x).max()*1.01, 15))
        plt.title(key)


        for i in range(3):
            plt.subplot(3,1,i+1)
            plt.xlim(xlimrange)

        plt.savefig("resid_vs_%s_%s.pdf" % (key, "mean"*(1 - robust) + "median"*robust))
        plt.close()

        if robust == 1:
            plt.figure(2)
            plt.savefig("selected_resid_vs_%s.pdf" % (key))
            plt.close()

        
        

plt.figure(figsize = (20000, 5))
colors = {0: 'r', 30: 'b', 60: 'g', 90: 'k'}

for i in arange(0, nwave, 30):
    print i
    y = all_wave_resid[:, i]
    inds = where(1 - equal(y, None))
    plt.plot(array(aux_info["JD"])[inds] - median(aux_info["JD"]), y[inds], '.', color = colors[i])
plt.axhline(0)
plt.ylim(-0.1, 0.1)
plt.xticks(arange(plt.xlim()[0], plt.xlim()[1]))
plt.savefig("resid_vs_JD.pdf", bbox_inches = 'tight')
plt.close()

plt.figure(figsize = (24, 24))
for i in range(len(keys_to_plot)):
    plt.subplot(ceil(sqrt(len(keys_to_plot))), ceil(sqrt(len(keys_to_plot))), i+1)
    plt.plot(aux_info["HA"], aux_info[keys_to_plot[i]], '.')
    plt.title("%s vs. HA" % (keys_to_plot[i]))
    
plt.savefig("grid_of_independent.png", bbox_inches = 'tight')
plt.close()
