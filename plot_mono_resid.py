from numpy import *
from matplotlib import use
use("PDF")
import matplotlib.pyplot as plt
import sys
import cPickle as pickle
from scipy.stats import gaussian_kde, scoreatpercentile
from scipy.interpolate import interp1d
from FileRead import readcol, writecol
from DavidsNM import save_img
import matplotlib.patches as patches
from matplotlib.backends.backend_pdf import PdfPages
import commands
import glob
import time
import pyfits
import sys
import multiprocessing as mp
from calib_functions import get_xy_lambda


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
        return ([median(item) for item in xvals if len(item) > 1],
                [median(item) for item in yvals if len(item) > 1],
                [NMAD(item) for item in yvals if len(item) > 1],
                [NMAD(item)/sqrt(len(item)*1.) for item in yvals if len(item) > 1])
    else:
        return ([mean(item) for item in xvals if len(item) > 1],
                [mean(item) for item in yvals if len(item) > 1],
                [std(item) for item in yvals if len(item) > 1],
                [std(item, ddof=1)/sqrt(len(item)*1.) for item in yvals if len(item) > 1])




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


    return  dict(the_model = median(fit_results["the_model"], axis = 0),
                 atm_k_0 = median(fit_results["atm_k_0"], axis = 0),
                 atm_k_sig = median(fit_results["atm_k_sig"], axis = 0),
                 atm_k_50 = scoreatpercentile(median(fit_results["atm_k"], axis = 0), 50),
                 atm_k_16 = scoreatpercentile(median(fit_results["atm_k"], axis = 0), 15.8655),
                 atm_k_84 = scoreatpercentile(median(fit_results["atm_k"], axis = 0), 84.1345),
                 est_calibs = median(fit_results["est_calibs"], axis = 0),
                 shutter_time = median(fit_results["shutter_time"], axis = 0)
                 )


reread = int(sys.argv[1])
skip = int(sys.argv[2])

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

stan_data["obs_errs"] = 2.5/log(10.) * stan_data["obs_errs"]/stan_data["obs_fluxes"]
stan_data["obs_fluxes"] = -2.5*log10(stan_data["obs_fluxes"])

all_wave_data = array(stan_data["obs_fluxes"])[:,::skip]
all_wave_unc = array(stan_data["obs_errs"])[:,::skip]

print all_wave_model.shape
print all_wave_data.shape


if reread:
    thread_count = 12
    print "Reading using %i threads..." % thread_count
    pool = mp.Pool(processes = thread_count)
    combined = pool.map(read_pickle, mono_pickles)
    print "combined[0]", combined[0]

    all_wave_model = [item["the_model"] for item in combined]
    all_wave_atm_k_0 = array([item["atm_k_0"] for item in combined])
    all_wave_atm_k_sig = array([item["atm_k_sig"] for item in combined])
    est_calibs = array([item["est_calibs"] for item in combined])
    all_wave_atm_k_50 = array([item["atm_k_50"] for item in combined])
    all_wave_atm_k_16 = array([item["atm_k_16"] for item in combined])
    all_wave_atm_k_84 = array([item["atm_k_84"] for item in combined])
    shutter_time = array([item["shutter_time"] for item in combined])

    all_wave_model = transpose(array(all_wave_model))

    all_wave_resid = all_wave_data - all_wave_model
    save_img(all_wave_resid, "all_wave_resid.fits")
    save_img(est_calibs, "est_calibs.fits")
    save_img(shutter_time, "shutter_time.fits")

    writecol("all_wave_atm.txt", [all_wave_atm_k_0, all_wave_atm_k_sig, all_wave_atm_k_16, all_wave_atm_k_50, all_wave_atm_k_84])
    

else:
    f = pyfits.open("all_wave_resid.fits")
    all_wave_resid = f[0].data
    f.close()

    f = pyfits.open("est_calibs.fits")
    est_calibs = f[0].data
    f.close()

    f = pyfits.open("shutter_time.fits")
    shutter_time = f[0].data
    f.close()
    
    [all_wave_atm_k_0, all_wave_atm_k_sig, all_wave_atm_k_16, all_wave_atm_k_50, all_wave_atm_k_84] = readcol("all_wave_atm.txt", 'ff,fff')




save_img(all_wave_model, "all_wave_model.fits")
save_img(all_wave_data, "all_wave_data.fits")


plt.figure()
plotHA = linspace(-1, 1, 100)
for i in range(len(shutter_time)):
    plt.plot(plotHA, shutter_time[i][0] + shutter_time[i][1]*plotHA + shutter_time[i][2]*plotHA**2. + shutter_time[i][3]*plotHA**3., color = val_to_rgb(scaled_waves[i]), alpha = 0.2)
plt.ylabel("Adjustment to Exposure Time")
plt.xlabel("HA")
plt.savefig("shutter.pdf", bbox_inches = 'tight')
plt.close()


plt.figure(figsize = (8, 12))
plt.subplot(2,1,1)
plt.fill_between(waves, all_wave_atm_k_0 - all_wave_atm_k_sig, all_wave_atm_k_0 + all_wave_atm_k_sig, alpha = 0.5, label = "Monochromatic Fit Hyperparam", linewidth = 0, color = 'b')
plt.fill_between(waves, all_wave_atm_k_16, all_wave_atm_k_84, alpha = 0.5, label = "Monochromatic Fit", linewidth = 0, color = 'g')

[atm_lamb, atm_k, atm_dk] = readcol("../atmosphere/atmosphericExtinction.txt", 'fff')
linds = where(atm_lamb > 3295)
plt.fill_between(atm_lamb[linds], atm_k[linds] - atm_dk[linds], atm_k[linds] + atm_dk[linds], alpha = 0.5, label = "Buton", linewidth = 0, color = 'r')

plt.legend(loc = 'best')
plt.xlabel("Wavelength")
plt.ylabel("Atmosphere Model (mag/airmass)")
plt.subplot(2,1,2)

plt.axhline(0)
ifn = interp1d(atm_lamb[linds], atm_k[linds], kind = 'linear')
plt.fill_between(waves, all_wave_atm_k_0 - all_wave_atm_k_sig - ifn(waves), all_wave_atm_k_0 + all_wave_atm_k_sig - ifn(waves), alpha = 0.5, label = "Monochromatic Fit Hyperparam", linewidth = 0, color = 'b')
plt.fill_between(waves, all_wave_atm_k_16 - ifn(waves), all_wave_atm_k_84 - ifn(waves), alpha = 0.5, label = "Monochromatic Fit", linewidth = 0, color = 'g')

plt.xlabel("Wavelength")
plt.ylabel("Atmosphere Model (mag/airmass) Residual")

plt.savefig("atm_model.pdf", bbox_inches = 'tight')
plt.close()


print "est_calibs", est_calibs.shape

plt.figure()
for i in range(len(est_calibs)):
    plt.plot(est_calibs[i], color = val_to_rgb(scaled_waves[i]))
    

plt.xlabel("Night Index")
plt.ylabel("-2.5*log10(Calib)")
plt.savefig("est_calib_vs_time.pdf", bbox_inches = 'tight')
plt.close()

f = open("calib_table.txt", 'w')
for i in range(len(est_calibs[0])):
    if i == 0:
        f.write("#Night\t")
        for j in range(len(est_calibs))[::6]:
            f.write("wv=%.2f\t" % waves[j])
        f.write('\n')

    f.write(aux_info["night_names"][i] + '\t')
    for j in range(len(est_calibs))[::6]:
        f.write("%.3f\t" % est_calibs[j,i])
    f.write('\n')
f.close()


aux_info["JDmod365.24"] = array(aux_info["JD"]) % 365.24
aux_info["JD_cent"] = array(aux_info["JD"]) - median(aux_info["JD"])

keys_to_plot = ["ALTITUDE", "AZIMUTH", "HA", "JD_cent", "JDmod365.24",
                "ES_CHI2_B", "ES_CHI2_R", 
                "XC", "YC",
                "ES_XC_B", "ES_XC_R",
                "ES_YC_B", "ES_YC_R", "ES_XY_B", "ES_XY_R",
                "ES_E0_B", "ES_E0_R", "ES_A0_B", "ES_A0_R",
                "ES_A1_B", "ES_A1_R", "ES_A2_B", "ES_A2_R",
                "SEEING_B", "SEEING_R", "SEEING_B_div_SEEING_R",
                "ES_SFLUX_B", "ES_SFLUX_R", "ES_TFLUX_B", "ES_TFLUX_R",
                "DETTEMP_B", "DETTEMP_R", "SPECRES_B", "SPECRES_R"]





print all_wave_unc

all_wave_pull = all_wave_resid/all_wave_unc

print all_wave_pull

save_img(all_wave_pull, "all_wave_pull.fits")

print all_wave_pull.shape

plt.figure(figsize = (12, 8))
for i in range(all_wave_pull.shape[1]):
    shortinds = where(array(stan_data["obs_gray_errs"]) > 0.025)
    plt.plot(waves[i], NMAD(all_wave_pull[:,i][shortinds]), '.', color = 'r', label = 'Short'*int(i == 0))
    longinds = where(array(stan_data["obs_gray_errs"]) < 0.025)
    plt.plot(waves[i], NMAD(all_wave_pull[:,i][longinds]), '.', color = 'b', label = 'Long'*int(i == 0))
plt.xlabel("Wavelength")
plt.ylabel("NMAD(Pull)")
plt.legend(loc = 'best')
plt.savefig("NMAD_vs_wave.pdf", bbox_inches = 'tight')
plt.close()



aux_info["SEEING_B_div_SEEING_R"] = []
for i in range(len(aux_info["SEEING_B"])):
    try:
        aux_info["SEEING_B_div_SEEING_R"].append(aux_info["SEEING_B"][i]/aux_info["SEEING_R"][i])
    except:
        aux_info["SEEING_B_div_SEEING_R"].append(None)

max_abs_resid_short_key = []
max_abs_resid_long_key = []

for robust in [0, 1]:
    pdf = PdfPages("resid_vs_all_%s.pdf" % ("median"*robust + "mean"*(1 - robust)))

           
    for key in keys_to_plot:
        print "Plotting ", key
        
        if robust:
            plt.figure(2, figsize = (8, 24))

        if key == "XC" or key == "YC":
            the_bins = arange(-10., 10.1, 0.5)
            xscatter = 0.125
            xlimrange = [-10, 10]
        else:
            x = array(aux_info[key])
        
            good_inds = where(1 - equal(x, None))
            x = x[good_inds]

            xscatter = (x.max() - x.min())/60.
            xlimrange = [1e100, -1e100]
            the_bins = linspace(array(x).min()*0.99, array(x).max()*1.01, 15)

            iter_count = 0
            while sum(x > the_bins[1])/float(sum(x < the_bins[1])) < 0.6:
                iter_count += 1
                the_bins = linspace(array(x).min()*0.99, array(x).max()*1.01, 15*2.**iter_count)
                xscatter /= 2.


        plt.figure(1, figsize = (16*1.5**iter_count, 24))

        xc_yc_hist = []
        for i in range(nwave):
            if key == "XC" or key == "YC":
                x = []
                for j in range(len(aux_info["ALTITUDE"])):
                    if i < len(aux_info["blue_lambs"]):
                        if aux_info["blue_files"][j] == None:
                            x.append(None)
                        else:

                            lambx, lamby = get_xy_lambda(lamb = waves[i],
                                                         zenith_angle = 90. - aux_info["ALTITUDE"][j],
                                                         parallactic_angle = aux_info["ES_PARAN_B"][j],
                                                         x0 = aux_info["ES_XC_B"][j], y0 = aux_info["ES_YC_B"][j],
                                                         lref = 5000.)
                            
                            if key == "XC":
                                x.append(lambx)
                            else:
                                x.append(lamby)

                    else:
                        if aux_info["red_files"][j] == None:
                            x.append(None)
                        else:
                            lambx, lamby = get_xy_lambda(lamb = waves[i],
                                                         zenith_angle = 90. - aux_info["ALTITUDE"][j],
                                                         parallactic_angle = aux_info["ES_PARAN_R"][j],
                                                         x0 = aux_info["ES_XC_R"][j], y0 = aux_info["ES_YC_R"][j],
                                                         lref = 5000.)
                            if key == "XC":
                                x.append(lambx)
                            else:
                                x.append(lamby)
                            
                good_inds = where(1 - equal(x, None))
                x = array(x)[good_inds]
                xc_yc_hist.extend(x)

            the_color = val_to_rgb(scaled_waves[i])
            if label_inds.count(i):
                the_label = "%.2f" % waves[i]
            else:
                the_label = ""

            y = all_wave_resid[:, i][good_inds]
            shortinds = where(array(stan_data["obs_gray_errs"])[good_inds] > 0.025)
            longinds = where(array(stan_data["obs_gray_errs"])[good_inds] < 0.025)

            plt.figure(1)
            plt.subplot(3,2,1)
        
            binx, biny, bindisp, bindy = bin_points(array(x)[shortinds], array(y)[shortinds], bins = the_bins, robust = robust)

            if robust:
                max_abs_resid_short_key.append([abs(array(biny)).max(), key])

            plt.plot(binx + random.normal(size = len(binx))*xscatter, biny, '.', color= the_color, label = the_label)
            for b in the_bins:
                plt.axvline(b, color = (0.9, 0.9, 0.9), linewidth = 0.5, zorder = -1)
            plt.title("Short " + key)
            xlimrange[0] = min(xlimrange[0], plt.xlim()[0])
            xlimrange[1] = max(xlimrange[1], plt.xlim()[1])
            plt.ylabel("%s Residual (mag)" % ("Mean"*(1 - robust) + "Median"*robust))

            plt.subplot(3,2,2)
            plt.plot(binx + random.normal(size = len(binx))*xscatter, bindisp, '.', color= the_color, label = the_label)
            for b in the_bins:
                plt.axvline(b, color = (0.9, 0.9, 0.9), linewidth = 0.5, zorder = -1)

            plt.title("Short " + key)
            xlimrange[0] = min(xlimrange[0], plt.xlim()[0])
            xlimrange[1] = max(xlimrange[1], plt.xlim()[1])
            plt.ylabel("%s Residual (mag)" % ("RMS"*(1 - robust) + "NMAD"*robust))



            plt.subplot(3,2,3)
            binx, biny, bindisp, bindy = bin_points(array(x)[longinds], array(y)[longinds], bins = the_bins, robust = robust)
            plt.plot(binx + random.normal(size = len(binx))*xscatter, biny, '.', color= the_color, label = the_label)
            plt.title("Long " + key)
            plt.ylabel("%s Residual (mag)" % ("Mean"*(1 - robust) + "Median"*robust))

            xlimrange[0] = min(xlimrange[0], plt.xlim()[0])
            xlimrange[1] = max(xlimrange[1], plt.xlim()[1])
            for b in the_bins:
                plt.axvline(b, color = (0.9, 0.9, 0.9), linewidth = 0.5, zorder = -1)


            plt.subplot(3,2,4)
            plt.plot(binx + random.normal(size = len(binx))*xscatter, bindisp, '.', color= the_color, label = the_label)
            plt.ylabel("%s Residual (mag)" % ("RMS"*(1 - robust) + "NMAD"*robust))
            plt.title("Long " + key)
            xlimrange[0] = min(xlimrange[0], plt.xlim()[0])
            xlimrange[1] = max(xlimrange[1], plt.xlim()[1])
            for b in the_bins:
                plt.axvline(b, color = (0.9, 0.9, 0.9), linewidth = 0.5, zorder = -1)



            if robust:
                max_abs_resid_long_key.append([abs(array(biny)).max(),key])


            if plot_resid_waves.count(pickle_inds[i]) and robust == 1:
                plt.figure(2)
                plt.subplot(4,1,1+plot_resid_waves.index(pickle_inds[i]))
               
                plt.plot(array(x)[shortinds], array(y)[shortinds], '.', color = 'r')
                plt.plot(array(x)[longinds], array(y)[longinds], '.', color = 'b')
                plt.title("wave=" + str(waves[i]))
                plt.axhline(0)

        plt.figure(1)
        plt.legend(loc = 'best')
        plt.xlabel(key)



        shortinds = where(array(stan_data["obs_gray_errs"])[good_inds] > 0.025)


        plt.subplot(3,2,5)
        if key == "XC" or key == "YC":
            plt.hist(xc_yc_hist, bins = the_bins)
        else:
            plt.hist(x, bins = the_bins)
            plt.hist(x[shortinds], bins = the_bins, label = 'short')
        plt.title(key)
        ylim = plt.ylim()
        plt.legend(loc = 'best')

        plt.subplot(3,2,6)
        if key == "XC" or key == "YC":
            plt.hist(xc_yc_hist, bins =the_bins)
        else:
            plt.hist(x, bins = the_bins)
            plt.hist(x[shortinds], bins = the_bins, label = 'short')
        plt.title(key)
        plt.yscale('log')
        plt.ylim(0.1, ylim[1])


        for i in range(6):
            plt.subplot(3,2,i+1)
            plt.xlim(xlimrange)

        pdf.savefig(plt.gcf())
        plt.close()

        if robust == 1:
            plt.figure(2)
            plt.savefig("selected_resid_vs_%s.pdf" % (key))
            plt.close()
    pdf.close()

max_abs_resid_short_key = [item for item in max_abs_resid_short_key if 1 - isnan(item[0]) - isinf(item[0])]
max_abs_resid_long_key = [item for item in max_abs_resid_long_key if 1 - isnan(item[0]) - isinf(item[0])]


max_abs_resid_short_key.sort()
max_abs_resid_long_key.sort()

printed_keys = []
for item in max_abs_resid_short_key[::-1]:
    if printed_keys.count(item[1]) == 0:
        print "short", item
        printed_keys.append(item[1])

printed_keys = []
for item in max_abs_resid_long_key[::-1][:50]:
    if printed_keys.count(item[1]) == 0:
        print "long", item
        printed_keys.append(item[1])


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


if len(all_wave_resid[0]) < 25:
    possible_bad_spectra_inds = []
    print "Possibly bad:"
    for i in range(len(all_wave_resid)):
        good_inds = where(1 - isnan(all_wave_resid[i]) - isinf(all_wave_resid[i]))
        if abs(median(all_wave_resid[i][good_inds])) > 0.25:
            possible_bad_spectra_inds.append(i)
            print str(aux_info["blue_files"][i]).split("/")[-1]
            print str(aux_info["red_files"][i]).split("/")[-1]
        elif abs(median(all_wave_resid[i][good_inds])) > 0.2:
            print "0.2, not 0.25:"
            print str(aux_info["blue_files"][i]).split("/")[-1]
            print str(aux_info["red_files"][i]).split("/")[-1]

    print "Looking for bad wavelengths:"
    
    for i in range(len(all_wave_resid)):
        blue_inds = where((array(waves) < 5100.)*(1 - isnan(all_wave_resid[i]) - isinf(all_wave_resid[i])))
        tmp_resid = sort(abs(all_wave_resid[i][blue_inds]))
        if len(tmp_resid) > 2 and tmp_resid[-2] > 0.35:
            print aux_info["blue_files"][i].split("/")[-1]
        red_inds = where((array(waves) >= 5100.)*(1 - isnan(all_wave_resid[i]) - isinf(all_wave_resid[i])))
        tmp_resid = sort(abs(all_wave_resid[i][red_inds]))
        if len(tmp_resid) > 2 and tmp_resid[-2] > 0.35:
            print aux_info["red_files"][i].split("/")[-1]


    possible_bad_spectra_mask = where([possible_bad_spectra_inds.count(i) for i in range(len(all_wave_resid))])


    print "Making pairwise wavelength plots..."

    pdf = PdfPages("multi_wave_resid.pdf")

    for i in range(len(all_wave_resid[0])):
        print i, len(all_wave_resid[0])
        for j in range(i+1, len(all_wave_resid[0])):
            plt.figure(figsize = (6, 6))

            plt.plot(all_wave_resid[:,i], all_wave_resid[:,j], '.', color = 'b')
            plt.plot(all_wave_resid[:,i][possible_bad_spectra_mask], all_wave_resid[:, j][possible_bad_spectra_mask], '.', color = 'r', zorder = 3)
            plt.title("Residual %.2f vs %.2f" % (waves[j], waves[i])) 
            xlim = plt.xlim()
            ylim = plt.ylim()

            lim = [min(xlim[0], ylim[0]), max(xlim[1], ylim[1])]
            plt.plot(lim, lim, color = 'gray')
            plt.xlim(xlim)
            plt.ylim(ylim)

            pdf.savefig(plt.gcf())
    pdf.close()            
            
print "Done!"
