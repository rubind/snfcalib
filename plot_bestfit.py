from numpy import *
import matplotlib.pyplot as plt
from matplotlib.colors import hsv_to_rgb
import sys
import cPickle as pickle
from scipy.stats import gaussian_kde
from FileRead import writecol
from DavidsNM import save_img
import matplotlib.patches as patches

def kde_plot(vals, pltname, pad):
    for i in range(len(vals)):
        plt.subplot(len(vals), 1, i+1)
        kde = gaussian_kde(vals[i], bw_method = 0.05)
        xvals = arange(min(vals[i]) - pad[i], max(vals[i]) + pad[i], 0.001)
        plt.plot(xvals, kde(xvals))
    
    plt.savefig(pltname)
    plt.close()

def NMAD(vals):
    inds = where(1 - isnan(vals) - isinf(vals))
    good_vals = vals[inds]

    return 1.4826*median(abs(good_vals - median(good_vals)))


def jacobian_to_nodes(jacobian, waves):
    node_waves_blue = []
    node_waves_red = []

    
    for i in range(len(jacobian) - 1):
        for j in range(len(jacobian[0]) - 1):
            if all(abs(jacobian[i:i+2,j:j+2] - array([[1,0],[0,1]])) < 1.e-6):
                n_nodes_blue = j+1
    
    for i in range(len(jacobian[0])):
        if i < n_nodes_blue:
            node_waves_blue.append(waves[argmax(jacobian[:,i])])
        else:
            node_waves_red.append(waves[argmax(jacobian[:,i])])

    return node_waves_blue, node_waves_red


def plot_resid_by_quantity(resid):
    node_waves_blue, node_waves_red = jacobian_to_nodes(stan_data["calib_coeff_matrix"], stan_data["lambs"])
    print "node_waves ", node_waves_blue, node_waves_red
    
    
    fig = plt.figure(figsize = (8, stan_data["n_night"]))
    ax = fig.add_subplot(111)
    
    for k in range(stan_data["n_night"]):
        inds = where(array(stan_data["obs_nights"]) == k)
        
        for ind in inds[0]:
            plt.plot(stan_data["lambs"], mag_resid[ind] + 0.2*k)
            plt.plot(node_waves_blue, [0.2*k - 0.01]*len(node_waves_blue), '.', color = 'k', markersize = 1)
            plt.plot(node_waves_red, [0.2*k + 0.01]*len(node_waves_red), '.', color = 'k', markersize = 1)
            plt.plot(stan_data["lambs"], (stan_data["h2o_template"] + stan_data["o2_template"])*0.1 + 0.2*k + 0.1, color = 'gray')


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



mag_resid = -2.5*log10(stan_data["obs_fluxes"]/fit_params["the_model"])
save_img(mag_resid, "resid.fits")
pulls = (stan_data["obs_fluxes"] - fit_params["the_model"])/stan_data["obs_errs"]
save_img(pulls, "pulls.fits")



"""
tell_region = array(stan_data["h2o_template"] + stan_data["o2_template"] > 0.05, dtype=int16)

tell_starts = where(tell_region[1:] - tell_region[:-1] == 1)[0]
tell_ends = where(tell_region[1:] - tell_region[:-1] == -1)[0]

if len(tell_ends) + 1 == len(tell_starts):
    tell_starts = tell_starts[:-1]

print tell_starts
print tell_ends

for i in range(len(tell_starts)):
    plt.plot([stan_data["lambs"][tell_starts[i]]]*2, [-0.2, 0.2*stan_data["n_night"] + 0.2], color = (0.9, 0.9, 0.9))
    plt.plot([stan_data["lambs"][tell_ends[i]]]*2, [-0.2, 0.2*stan_data["n_night"] + 0.2], color = (0.9, 0.9, 0.9))
    ax.add_patch(
        patches.Rectangle(
            (stan_data["lambs"][tell_starts[i]], -0.2),
            stan_data["lambs"][tell_ends[i]] - stan_data["lambs"][tell_starts[i]],
            0.2*stan_data["n_night"] + 0.4, facecolor = (0.9, 0.9, 0.9), zorder = 0, linewidth = 0)    )
"""

plt.ylim(-0.2, 0.2*stan_data["n_night"] + 0.2)
plt.savefig("resid_by_night.pdf", bbox_inches = 'tight')
plt.close()



for i in range(len(stan_data["lambs"])):
    plt.plot(stan_data["lambs"][i], NMAD(mag_resid[:, i]), '.', color = 'k')
plt.savefig("NMAD_by_wave.pdf")
plt.close()


for i in range(stan_data["n_night"]):
    plt.plot(fit_params["est_calibs"][i])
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
    plt.title(aux_info["standard_names"][i])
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


if fit_params.has_key("sec_order_frac"):
    plt.figure(figsize = (10, 5))
    plt.plot(stan_data["lambs"][-100:],  fit_params["sec_order_frac"])
    writecol("second-order_to_5050A.txt", [stan_data["lambs"][-100:],  fit_params["sec_order_frac"]])
    xlim = plt.xlim()
    plt.plot(xlim, [0]*2, color = 'k')
    plt.xlim(xlim)
    plt.ylim(-0.005, 0.02)
    plt.xlabel("Wavelength")
    plt.ylabel("Fraction of $f_{\lambda}$ Relatve to 5050$\AA$")
    plt.savefig("sec_order_frac.pdf", bbox_inches = 'tight')
    plt.close()

    plt.figure(figsize = (10, stan_data["n_standard"]*4))
    for i in range(stan_data["n_standard"]):
        plt.subplot(stan_data["n_standard"], 1, i+1)
        plt.plot(stan_data["lambs"],  fit_params["est_standards"][i], color = 'r', label = "First Order")
        plt.plot(stan_data["lambs"][-100:],  fit_params["sec_order_frac"]*stan_data["mean_first_order"][i], color = 'b', label = "Second Order")
        plt.title(aux_info["standard_names"][i])
        plt.legend(loc = 'best')
        plt.yscale('log')
    plt.savefig("standards_with_second.pdf", bbox_inches = 'tight')
    plt.close()


kde_plot([fit_params["est_grays"]], "gray_scales.pdf", pad = [0.05])

kde_plot([fit_params["est_h2o"], fit_params["est_o2"], fit_params["est_o3"], fit_params["est_tau4000"], fit_params["est_p"]], "atms.pdf", pad = [0.05]*5)
