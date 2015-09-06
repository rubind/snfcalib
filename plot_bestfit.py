from numpy import *
import matplotlib.pyplot as plt
from matplotlib.colors import hsv_to_rgb
import sys
import cPickle as pickle
from scipy.stats import gaussian_kde

def kde_plot(vals, pltname, pad):
    for i in range(len(vals)):
        plt.subplot(len(vals), 1, i+1)
        kde = gaussian_kde(vals[i], bw_method = 0.05)
        xvals = arange(min(vals[i]) - pad[i], max(vals[i]) + pad[i], 0.001)
        plt.plot(xvals, kde(xvals))
    
    plt.savefig(pltname)
    plt.close()





(stan_data, settings, aux_info) = pickle.load(open( "save.pickle", "rb" ) )
fit_params = pickle.load(open("fit_output.pickle", "rb"))

for key in fit_params:
    print key,
    try:
        print fit_params[key].shape
    except:
        print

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


for i in range(stan_data["n_night"]):
    plt.plot(stan_data["lambs"],  fit_params["est_calibs"][i])
plt.yscale('log')
plt.savefig("calibs.pdf")
plt.close()


plt.figure(figsize = (10, stan_data["n_standard"]*4))
for i in range(stan_data["n_standard"]):
    plt.subplot(stan_data["n_standard"], 1, i+1)
    plt.plot(stan_data["lambs"],  fit_params["est_standards"][i])
    plt.plot(stan_data["lambs"],  aux_info["initial_standards"][aux_info["standard_names"][i]])
    ylim = plt.ylim()
    plt.ylim([0, ylim[1]])
plt.savefig("standards.pdf", bbox_inches = 'tight')
plt.close()


plt.figure(figsize = (10, stan_data["n_standard"]*4))
for i in range(stan_data["n_standard"]):
    plt.subplot(stan_data["n_standard"], 1, i+1)
    plt.plot(stan_data["lambs"],  -2.5*log10(fit_params["est_standards"][i] / aux_info["initial_standards"][aux_info["standard_names"][i]]))
    plt.ylim([-0.1, 0.1])
    xlim = plt.xlim()
    plt.plot(xlim, [0]*2)
    plt.xlim(xlim)
    plt.title(aux_info["standard_names"][i])
plt.savefig("standards_from0.pdf", bbox_inches = 'tight')
plt.close()

kde_plot([fit_params["est_grays"]], "gray_scales.pdf", pad = [0.05])

kde_plot([fit_params["est_h2o"], fit_params["est_o2"], fit_params["est_o3"], fit_params["est_tau4000"], fit_params["est_p"]], "atms.pdf", pad = [0.05]*5)
