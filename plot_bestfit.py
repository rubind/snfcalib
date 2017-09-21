from numpy import *
from matplotlib import use
use("PDF")
import matplotlib.pyplot as plt
from matplotlib.colors import hsv_to_rgb
import sys
import cPickle as pickle
from scipy.stats import gaussian_kde
from FileRead import writecol
from DavidsNM import save_img
import matplotlib.patches as patches
from matplotlib.backends.backend_pdf import PdfPages
import commands

def bin_points(x, y, bins):
    xvals = [[] for i in range(len(bins) - 1)]
    yvals = [[] for i in range(len(bins) - 1)]

    for j in range(len(bins) - 1):
        inds = where((x >= bins[j])*(x < bins[j+1])*(1 - isnan(array(y))))
        xvals[j] = array(x)[inds]
        yvals[j] = array(y)[inds]



    return [mean(item) for item in xvals if len(item) > 1], [mean(item) for item in yvals if len(item) > 1], [std(item, ddof=1)/sqrt(len(item)*1.) for item in yvals if len(item) > 1]


def kde_plot(vals, pltname, pad, dolog = False, title = ""):
    plt.figure()
    for i in range(len(vals)):
        plt.subplot(len(vals), 1, i+1)
        kde = gaussian_kde(vals[i], bw_method = 0.05)
        xvals = arange(min(vals[i]) - pad[i], max(vals[i]) + pad[i], 0.001)
        plt.plot(xvals, kde(xvals))
    

    if dolog:
        plt.yscale('log')
        plt.ylim(plt.ylim()[-1]/100000., plt.ylim()[-1])

    if title != "":
        plt.title(title)

    plt.savefig(working_dir + pltname)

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

def pull_by_night(pulls):
    night_set = unique(stan_data["obs_nights"])
    assert all(night_set == arange(len(night_set)))

    plt.figure()
    for i in range(len(night_set)):
        inds = where(array(stan_data["obs_nights"]) == i)
        
        #print inds
        #print pulls.shape
        #print pulls[inds].shape
        plt.plot(i, std(pulls[inds]), '.', color = 'b')
        if std(pulls[inds]) > 2:
            plt.text(i, std(pulls[inds]), "%s: %.2g" % (aux_info["night_names"][i], std(pulls[inds])))
    plt.savefig(working_dir + "pull_by_night.pdf")
    plt.close()

(stan_data, settings, aux_info) = pickle.load(open( "save.pickle", "rb" ) )
try:
    fit_params = pickle.load(open(sys.argv[1], "rb"))
    if sys.argv[1].count("/") > 0:
        path_to = sys.argv[1][:sys.argv[1].rfind("/")] + "/"
    else:
        path_to = ""
    working_dir = path_to + "output" + sys.argv[1].split("fit_output")[1].split(".pickle")[0] + "/"
except:
    fit_params = pickle.load(open("fit_output.pickle", "rb"))
    working_dir = "output/"

commands.getoutput("mkdir " + working_dir)
txt_dir = working_dir + "/standards_txt/"
commands.getoutput("mkdir " + txt_dir)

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


"""
fHA = open(working_dir + "HA_pars.txt", 'w')
fHA.write(str(fit_params["HA_pars"]))
fHA.close()

aux_info["HA"] = [str_to_HA(item) for item in aux_info["HA"]]
"""

mag_resid = -2.5*log10(stan_data["obs_fluxes"]/fit_params["the_model"])
save_img(mag_resid, working_dir + "resid.fits")
pulls = (stan_data["obs_fluxes"] - fit_params["the_model"])/stan_data["obs_errs"]
save_img(pulls, working_dir + "pulls.fits")
pull_by_night(pulls)



pdf = PdfPages(working_dir + "resid_by_night.pdf")

for i in range(stan_data["n_night"]):
    print i
    plt.figure(figsize=(10,7))

    plt.plot(stan_data["lambs"], 0.05*(stan_data["o2_template"] + stan_data["h2o_template"]), color = 'gray')

    inds = where(array(stan_data["obs_nights"]) == i)
    assert len(inds[0]) > 1, "Couldn't find " + str(i)

    for ind in inds[0]:
        print ind

        thelabel = "%s_%s gray=%.2g %s  RMS pull=%.2g %s" % (
            str(aux_info["blue_files"][ind]),
            str(aux_info["red_files"][ind]),
            fit_params["est_grays"][ind],
            "!!!"*int(abs(fit_params["est_grays"][ind]) > 0.25),
            std(pulls[ind]),
            "!!!"*int(abs(std(pulls[ind])) > 3)
            )

            
        plt.plot(stan_data["lambs"], mag_resid[ind], label = thelabel)

    plt.ylabel("Magnitude Residual")
    plt.legend(loc = 'best', fontsize = 4)
    plt.title("Night " + str(i))
    pdf.savefig(plt.gcf())
    
pdf.close()
plt.close()


print "Making NMAD..."

plt.figure()
for i in range(len(stan_data["lambs"])):
    plt.plot(stan_data["lambs"][i], NMAD(mag_resid[:, i]), '.', color = 'k')
plt.savefig(working_dir + "NMAD_by_wave.pdf")
plt.close()

"""
plt.figure()
for i in range(stan_data["n_night"]):
    plt.plot(fit_params["est_calibs"][i])
plt.yscale('log')
plt.savefig(working_dir + "calibs.pdf")
plt.close()
"""

plt.figure(figsize = (10, stan_data["n_standard"]*4))
for i in range(stan_data["n_standard"]):
    plt.subplot(stan_data["n_standard"], 1, i+1)
    plt.plot(stan_data["lambs"],  fit_params["est_standards"][i])
    plt.plot(stan_data["lambs"],  aux_info["initial_standards"][aux_info["standard_names"][i]])
    ylim = plt.ylim()
    plt.ylim([0, ylim[1]])
    plt.title(aux_info["standard_names"][i])
    writecol(txt_dir + aux_info["standard_names"][i] + ".txt", [stan_data["lambs"],  fit_params["est_standards"][i]])
plt.savefig(working_dir + "standards.pdf", bbox_inches = 'tight')
plt.close()


plt.figure(figsize = (10, stan_data["n_standard"]*4))
for i in range(stan_data["n_standard"]):
    plt.subplot(stan_data["n_standard"], 1, i+1)
    inds = where(array(stan_data["obs_standards"]) == i)
    assert len(inds[0]) > 0, inds
    print mag_resid.shape
    print mag_resid[inds].shape
    
    plt.plot(stan_data["lambs"], median(mag_resid[inds], axis = 0))
    plt.axhline(0)
    
    plt.title(aux_info["standard_names"][i])
    
plt.savefig(working_dir + "median_resid.pdf", bbox_inches = 'tight')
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
plt.savefig(working_dir + "standards_from0.pdf", bbox_inches = 'tight')
plt.close()


if fit_params.has_key("sec_order_frac"):
    plt.figure(figsize = (10, 5))
    plt.plot(stan_data["lambs"][-100:],  fit_params["sec_order_frac"])
    writecol(working_dir + "second-order_to_5050A.txt", [stan_data["lambs"][-100:],  fit_params["sec_order_frac"]])
    xlim = plt.xlim()
    plt.plot(xlim, [0]*2, color = 'k')
    plt.xlim(xlim)
    plt.ylim(-0.005, 0.02)
    plt.xlabel("Wavelength")
    plt.ylabel("Fraction of $f_{\lambda}$ Relatve to 5050$\AA$")
    plt.savefig(working_dir + "sec_order_frac.pdf", bbox_inches = 'tight')
    plt.close()

    plt.figure(figsize = (10, stan_data["n_standard"]*4))
    for i in range(stan_data["n_standard"]):
        plt.subplot(stan_data["n_standard"], 1, i+1)
        plt.plot(stan_data["lambs"],  fit_params["est_standards"][i], color = 'r', label = "First Order")
        plt.plot(stan_data["lambs"][-100:],  fit_params["sec_order_frac"]*stan_data["mean_first_order"][i], color = 'b', label = "Second Order")
        plt.title(aux_info["standard_names"][i])
        plt.legend(loc = 'best')
        plt.yscale('log')
    plt.savefig(working_dir + "standards_with_second.pdf", bbox_inches = 'tight')
    plt.close()



grays_names = zip(abs(fit_params["est_grays"]), aux_info["blue_files"], aux_info["red_files"])
grays_names.sort()

for item in grays_names[-len(grays_names)/10:]:
    print item


kde_plot([fit_params["est_grays"]], "gray_scales.pdf", pad = [0.05], dolog = True, title = "NMAD: %.4f" % NMAD(fit_params["est_grays"]))

kde_plot([fit_params["est_h2o"], fit_params["est_o2"], fit_params["est_o3"], fit_params["est_tau4000"], fit_params["est_p"]], "atms.pdf", pad = [0.05]*5)

plot_vs(aux_info["ES_XC"], aux_info["HA"], "xc_vs_HA.pdf", "ES_XC", "HA", 0, coloring = stan_data["obs_gray_errs"])

for key in ["ALTITUDE", "AZIMUTH", "ES_CHI2", "ES_XC", "ES_YC", "ES_XY", "ES_E0", "ES_A0", "ES_A1", "ES_A2", "SEEING", "HA"]:
    print "Plotting ", key

    plot_vs(aux_info[key], fit_params["est_grays"], "gray_vs_" + key + ".pdf", key, "Gray Scale", 0, coloring = stan_data["obs_gray_errs"], show_bins = True)
    plot_vs(aux_info[key], fit_params["est_grays"], "gray_vs_" + key + "_clipped.pdf", key, "Gray Scale", 0, ylim = [-0.2, 0.2], coloring = stan_data["obs_gray_errs"], show_bins = True)



if fit_params.has_key("azimuth_pars"):
    plt.figure()
    scaled_azimuths = linspace(-1., 1., 100)
    
    plt.plot(scaled_azimuths, fit_params["azimuth_pars"][0]*scaled_azimuths + fit_params["azimuth_pars"][1]*scaled_azimuths**2. + fit_params["azimuth_pars"][2]*scaled_azimuths**3.)
    plt.savefig(working_dir + "azimuth_pars.pdf")
    plt.close()

