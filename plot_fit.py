from numpy import *
from matplotlib import use
use("PDF")
import matplotlib.pyplot as plt
import cPickle as pickle
from FileRead import readcol
import sys
from scipy.interpolate import interp1d

def get_mag_diff(x, y, filt):
    ilambs = linspace(filt[0], filt[1], 1000.)
    ifn = interp1d(x, y, kind = 'linear', bounds_error = False)
    return mean(ifn(ilambs))

compare_with_init = int(sys.argv[1])

filts = [[3300,4102],
         [4102,5100],
         [5200,6289],
         [6289,7607],
         [7607,9200]]

filtnames = "UBVRI"


(stan_data, settings, aux_info) = pickle.load(open(sys.argv[2] + "/save.pickle", 'rb'))

labels = {"test_calib_stages_newestinit_fixedfund_wdmodels_badfrompipe_HAfit_highSN_studentt_02-03_noBD+28": "Student T, 02-03, No BD+28",
          "test_calib_stages_newestinit_fixedfund_wdmodels_badfrompipe_HAfit_highSN_mixture": "Two-Gaussian Mixture",
          "test_calib_stages_newestinit_fixedfund_wdmodels_badfrompipe_HAfit_highSN_mixture_02-03": "Two-Gaussian Mixture, 02-03",
          "test_calib_stages_newestinit_fixedfund_wdmodels_badfrompipe_HAfit_highSN_mixture_goodseeing": "Two-Gaussian Mixture, Bad Obs Cut",
          "test_calib_stages_newestinit_fixedfund_wdmodels_badfrompipe_HAfit_highSN_mixture_goodseeing_flat_02-03_noBD+28": "Two-Gaussian Mixture, Bad Obs Cut, XC+YC Flat, 02-03, No BD+28",
          "test_calib_stages_newestinit_fixedfund_wdmodels_badfrompipe_HAfit_highSN_mixture_goodseeing_strict": "Two-Gaussian Mixture, Strict Bad Obs Cut",
          "test_calib_stages_newestinit_fixedfund_wdmodels_badfrompipe_HAfit2_highSN_mixture_goodseeing_strict": "Two-Gaussian Mixture, Strict Bad Obs Cut, Long HA Fit",
          "test_calib_stages_newestinit_fixedfund_wdmodels_badfrompipe_HAfit_highSN_laplace_goodseeing_strict": "Laplace, Strict Bad Obs Cut",
          "test_calib_stages_newestinit_fixedfund_wdmodels_badfrompipe_HAfit_highSN_mixture_goodseeing_nightslope": "Two-Gaussian Mixture, Bad Obs Cut, Slope Cal"}

clrs = ['b', 'r', 'g', 'k', 'orange', 'c', 'gray', 'm', 'brown']

plt.figure(figsize = (10, stan_data["n_standard"]*4))

mag_diffs = [[], [], [], [], []]

for fl, clr in zip(sys.argv[2:], clrs):
    standard_diffs = {}
    for filt in filtnames:
        standard_diffs[filt] = []

    for i in range(stan_data["n_standard"]):
        plt.subplot(stan_data["n_standard"], 1, i+1)

        print fl
        [x, y, dy] = readcol(fl + "/standards_txt/" + aux_info["standard_names"][i] + ".txt", 'fff')

        if compare_with_init:
            init_stand = aux_info["initial_standards"][aux_info["standard_names"][i]]
            
            orig = []
            for j in range(len(x)):
                ind = argmin(abs(x[j] - stan_data["lambs"]))
                assert abs(x[j] - stan_data["lambs"][ind]) < 0.1
                orig.append(aux_info["initial_standards"][aux_info["standard_names"][i]][ind])
            orig = array(orig)

        else:
            [xorig, yorig, NA] = readcol(sys.argv[2] + "/standards_txt/" + aux_info["standard_names"][i] + ".txt", 'fff')

            orig = interp1d(concatenate(([2*xorig[0] - xorig[1]], xorig, [2*xorig[-1] - xorig[-2]])),
                            concatenate(([yorig[0]], yorig, [yorig[-1]])), kind = 'linear')(x)

            print orig
            
        y = array(y)
        dy = array(dy)

        the_label = labels.get(fl.split("/")[-1], fl.split("/")[-1])
        print "the_label ", the_label
        plt.fill_between(x, -2.5*log10(y/orig) - (2.5/log(10.))*dy/y, -2.5*log10(y/orig) + (2.5/log(10.))*dy/y, color = clr, alpha = 0.5, linewidth = 0,
                         label = the_label, zorder = random.random()
        )
       
        if len(y) > 1:
            for j in range(len(filts)):
                mag_diffs[j].append(get_mag_diff(x, -2.5*log10(y/orig), filts[j]))


        plt.title(aux_info["standard_names"][i], size = 10)
        plt.axhline(0)
        plt.legend(loc = 'best', fontsize = 5)
        plt.ylim(-0.1, 0.1)
        plt.xlabel("Wavelength", size = 10)
        if compare_with_init:
            plt.ylabel("-2.5*log$_{10}$ (new/original)", size = 10)
        else:
            plt.ylabel("-2.5*log$_{10}$ (Run/%s)" % sys.argv[2], size = 8)

        plt.xticks(size = 8)
        plt.yticks(size = 8)

    for j in range(len(mag_diffs)):
        print "Comparing",sys.argv[2],fl, "in", filtnames[j] +  ":"
        print "Median=%.4f, Mean=%.4f, RMS=%.4f, Min=%.4f, Max=%.4f" % (
            median(mag_diffs[j]), mean(mag_diffs[j]), std(mag_diffs[j], ddof=1), min(mag_diffs[j]), max(mag_diffs[j])
            )

plt.savefig("compare_with_init.pdf"*compare_with_init + "compare_runs.pdf"*(1 - compare_with_init), bbox_inches = 'tight')
plt.close()

for j in range(len(mag_diffs)):
    print j, median(mag_diffs[j]), mean(mag_diffs[j]), std(mag_diffs[j], ddof=1)


