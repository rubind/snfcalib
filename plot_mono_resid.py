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

def val_to_rgb(val):
    xvals = [-1e-6, 0.15, 0.3, 0.65, 1.0 + 1.e-6]
    rvals = [0.5, 0., 0., 0.8, 1.] #indigo, blue, green, yellow, red
    gvals = [0.,  0., 1., 0.8, 0.]
    bvals = [1., 1., 0., 0., 0.]
    
    return (interp1d(xvals, rvals, kind = 'linear')(val),
            interp1d(xvals, gvals, kind = 'linear')(val),
            interp1d(xvals, bvals, kind = 'linear')(val))


def bin_points(x, y, bins):
    xvals = [[] for i in range(len(bins) - 1)]
    yvals = [[] for i in range(len(bins) - 1)]

    for j in range(len(bins) - 1):
        inds = where((x >= bins[j])*(x < bins[j+1])*(1 - isnan(array(y))))
        xvals[j] = array(x)[inds]
        yvals[j] = array(y)[inds]



    return [mean(item) for item in xvals if len(item) > 1], [mean(item) for item in yvals if len(item) > 1], [std(item, ddof=1)/sqrt(len(item)*1.) for item in yvals if len(item) > 1]



def NMAD(vals):
    inds = where(1 - isnan(vals) - isinf(vals))
    good_vals = vals[inds]

    return 1.4826*median(abs(good_vals - median(good_vals)))


def plot_vs(x, y, pltname, xlabel = "", ylabel = "", hline = None, ylim = None, coloring = None, show_bins = False):
    if coloring == None:
        nplots = 1
    else:
        coloringarray = array(coloring)
        unique_coloring = unique(coloringarray)
        nplots = len(unique_coloring)


    plt.figure(figsize = (8, 6*nplots)
               )

    xlimmax = [1e10, -1e10]
    ylimmax = [1e10, -1e10]

    if coloring == None:
        plt.subplot(1, 1, 1)
        plt.plot(x, y, '.', color = 'b', alpha = 1 - 0.8*show_bins, markeredgewidth = 0)

        if show_bins:
            binx, biny, bindy = bin_points(array(x), array(y), bins = linspace(array(x).min()*0.99, array(x).max()*1.01, 15))
            plt.errorbar(binx, biny, yerr=bindy, fmt = '.', color= 'k', capsize = 0, zorder = 3, linewidth = 2)
            xlimmax[0] = min(xlimmax[0], plt.xlim()[0])
            xlimmax[1] = max(xlimmax[1], plt.xlim()[1])
            ylimmax[0] = min(ylimmax[0], plt.ylim()[0])
            ylimmax[1] = max(ylimmax[1], plt.ylim()[1])


    else:
        for i in range(nplots):
            inds = where(coloringarray == unique_coloring[i])
            plt.subplot(nplots, 1, i+1)
            plt.plot(array(x)[inds], array(y)[inds], '.', label = str(unique_coloring[i]), alpha = 1 - 0.8*show_bins, markeredgewidth = 0)
            if show_bins:
                binx, biny, bindy = bin_points(array(x)[inds], array(y)[inds], bins = linspace(array(x).min()*0.99, array(x).max()*1.01, 15))
                plt.errorbar(binx, biny, yerr=bindy, fmt = '.', color = 'k', capsize = 0, zorder = 3, linewidth = 2)



            plt.legend(loc = 'best')
            xlimmax[0] = min(xlimmax[0], plt.xlim()[0])
            xlimmax[1] = max(xlimmax[1], plt.xlim()[1])
            ylimmax[0] = min(ylimmax[0], plt.ylim()[0])
            ylimmax[1] = max(ylimmax[1], plt.ylim()[1])

    for i in range(nplots):
        plt.subplot(nplots, 1, i+1)
        plt.xlabel(xlabel)
        plt.ylabel(ylabel)
        plt.xlim(xlimmax)
        plt.ylim(ylimmax)
        
    
        if hline != None:
            plt.axhline(hline, color = 'k')
        if ylim != None:
            plt.ylim(ylim)
    plt.savefig(working_dir + pltname)
    plt.close()


def str_to_HA(thestr):
    if thestr[0] == "-":
        thesign = -1
        parsed = thestr[1:].split(":")
    else:
        thesign = 1
        parsed = thestr.split(":")
    return thesign*15.*(float(parsed[0]) + float(parsed[1])/60. + float(parsed[1])/3600.)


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
waves = [float(item.split("wv=")[-1].split(".txt")[0]) for item in mono_pickles]

print waves
print sorted(waves)
assert sorted(waves) == waves


print mono_pickles

all_wave_resid = zeros([n_obs, nwave], dtype=float64)
for i in range(nwave):
    fit_results = pickle.load(open(mono_pickles[i], "rb" ) )
    for key in fit_results:
        print key
    fslkjfsd


for key in ["ALTITUDE", "AZIMUTH", "ES_CHI2", "ES_XC", "ES_YC", "ES_XY", "ES_E0", "ES_A0", "ES_A1", "ES_A2", "SEEING", "HA"]:
    print "Plotting ", key

    plot_vs(aux_info[key], fit_params["est_grays"], "gray_vs_" + key + ".pdf", key, "Gray Scale", 0, coloring = stan_data["obs_gray_errs"], show_bins = True)
    plot_vs(aux_info[key], fit_params["est_grays"], "gray_vs_" + key + "_clipped.pdf", key, "Gray Scale", 0, ylim = [-0.2, 0.2], coloring = stan_data["obs_gray_errs"], show_bins = True)



