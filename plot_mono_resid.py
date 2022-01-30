from numpy import *
from matplotlib import use
use("PDF")
import matplotlib.pyplot as plt
import sys
import pickle as pickle
from scipy.stats import gaussian_kde, scoreatpercentile
from scipy.interpolate import interp1d
from FileRead import readcol, writecol
from DavidsNM import save_img
import matplotlib.patches as patches
from matplotlib.backends.backend_pdf import PdfPages
import subprocess
import glob
import time
from astropy.io import fits as pyfits
import sys
import multiprocessing as mp
from calib_functions import get_xy_lambda, isNone
import tqdm


def val_to_rgb(val):
    xvals = [-1e-6, 0.1, 0.325, 0.55, 0.775, 1.0 + 1.e-6]
    rvals = [0.5, 0., 0., 0., 0.8, 1.] #indigo, blue, cyan, green, yellow, red
    gvals = [0.,  0., 0.8, 1., 0.8, 0.]
    bvals = [1., 1., 0.8, 0., 0., 0.]
    
    return (float(interp1d(xvals, rvals, kind = 'linear')(val)),
            float(interp1d(xvals, gvals, kind = 'linear')(val)),
            float(interp1d(xvals, bvals, kind = 'linear')(val)))

def rand_to_add(binx, the_bins):
    vals_to_add = []

    for i in range(len(binx)):
        match = 0
        for j in range(len(the_bins) - 1):
            if binx[i] > the_bins[j] and binx[i] <= the_bins[j+1]:
                vals_to_add.append(
                    (random.random() - 0.5)*(the_bins[j+1] - the_bins[j])*0.85
                    )
                match += 1
        assert match < 2
        if match == 0:
            vals_to_add.append(0.)
            print("Something weird happened")

    return array(vals_to_add)


def bin_points(x, y, bins, robust):
    assert len(x) == len(y)

    xvals = [[] for i in range(len(bins) - 1)]
    yvals = [[] for i in range(len(bins) - 1)]

    for j in range(len(bins) - 1):
        inds = where((x >= bins[j])*(x < bins[j+1])*(1 - isnan(array(y)))*(1 - isinf(array(y))))
        xvals[j] = array(x)[inds]
        yvals[j] = array(y)[inds]


    if robust:
        return (array([median(item) for item in xvals if len(item) > 1]),
                array([median(item) for item in yvals if len(item) > 1]),
                array([NMAD(item) for item in yvals if len(item) > 1]),
                array([NMAD(item)/sqrt(len(item)*1.) for item in yvals if len(item) > 1]))
    else:
        return (array([mean(item) for item in xvals if len(item) > 1]),
                array([mean(item) for item in yvals if len(item) > 1]),
                array([std(item) for item in yvals if len(item) > 1]),
                array([std(item, ddof=1)/sqrt(len(item)*1.) for item in yvals if len(item) > 1]))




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
    print("Loading ", pfl)
    fit_results = pickle.load(open(pfl, "rb" ) )

    summary = {}
    for key in fit_results:
        summary[key] = scoreatpercentile(fit_results[key], [50, 15.8655, 84.1345], axis = 0)
    
    return summary

def get_all_XCYC(i):
    xc = []
    yc = []

    for j in range(len(aux_info["ALTITUDE"])):
        if i < len(aux_info["blue_lambs"])/skip:
            if isNone(aux_info["blue_files"][j]):
                xc.append(None)
                yc.append(None)
            else:

                lambx, lamby = get_xy_lambda(lamb = waves[i],
                                             zenith_angle = 90. - aux_info["ALTITUDE"][j],
                                             parallactic_angle = aux_info["ES_PARAN_B"][j],
                                             x0 = aux_info["ES_XC_B"][j], y0 = aux_info["ES_YC_B"][j],
                                             lref = 5000.)

                xc.append(lambx)
                yc.append(lamby)

        else:
            if isNone(aux_info["red_files"][j]):
                xc.append(None)
                yc.append(None)
            else:
                lambx, lamby = get_xy_lambda(lamb = waves[i],
                                             zenith_angle = 90. - aux_info["ALTITUDE"][j],
                                             parallactic_angle = aux_info["ES_PARAN_R"][j],
                                             x0 = aux_info["ES_XC_R"][j], y0 = aux_info["ES_YC_R"][j],
                                             lref = 5000.)
                xc.append(lambx)
                yc.append(lamby)
    return xc, yc


def get_x_for_XCYC(xc_yc_hist):
    xc, yc = get_all_XCYC(i)
    if key == "XC":
        x = xc
    elif key == "YC":
        x = yc
    else:
        assert 0

    good_inds = where(1 - equal(x, None))
    x = array(x)[good_inds]
    z = array(aux_info["ALTITUDE"])[good_inds]
    xc_yc_hist.extend(x)
    return good_inds, x, xc_yc_hist, z

def add_focus_vals(aux_info):
    [NA, filename, sigma] = readcol("../Spec_Focus_cleaned.dat", 'aaf')
    filesigdict = {}
    for i in range(len(filename)):
        filesigdict[filename[i]] = sigma[i]
    
    aux_info["Spec_Focus_B"] = []    
    aux_info["Spec_Focus_R"] = []

    #aux_info["blue_files"][i]
    #print(aux_info["blue_files"])
    # 18
    # 05/201 05_201_051_011_03_R.fits 1.063679
    # ../filtered_extractions/Gregs_set/03-03/18/139/18_139_076_003_4_038_100_03-03_002.fits



    for i in range(len(aux_info["red_files"])):
        try:
            blue_file = aux_info["blue_files"][i].split("/")[-1][:16] + "B.fits"
            red_file = aux_info["blue_files"][i].split("/")[-1][:15] + "R.fits"
        except:
            blue_file = "A"
            red_file = "A"

        print(blue_file, aux_info["blue_files"][i])

        aux_info["Spec_Focus_B"].append(filesigdict.get(blue_file, None))
        aux_info["Spec_Focus_R"].append(filesigdict.get(red_file, None))

    print(aux_info["Spec_Focus_B"])
    lfdklsjfd
    return aux_info



reread = int(sys.argv[1])
skip = int(sys.argv[2])
if len(sys.argv) >= 4 and sys.argv[3] == "-w":
    lmin = float(sys.argv[4])
    lmax = float(sys.argv[5])
    del sys.argv[5]
    del sys.argv[4]
    del sys.argv[3]
else:
    lmin = -1000
    lmax = 1000000

print("lmin, lmax", lmin, lmax)

plot_resid_waves = [0, 720, 760, 780, 2040]

print("Loading save.pickle...")
(stan_data, settings, aux_info) = pickle.load(open( "save.pickle", "rb" ) )


good_observations = array(stan_data["good_observations"])


for key in stan_data:
    print("stan_data", key, end=' ')
    try:
        print(stan_data[key].shape)
    except:

        print()
for key in aux_info:
    print("aux_info", key, end=' ')
    try:
        print(array(aux_info[key]).shape)
    except:
        print()


aux_info["HA"] = [str_to_HA(item) for item in aux_info["HA"]]
aux_info = add_focus_vals(aux_info)

mono_pickles = glob.glob("pickle_files/*")
mono_pickles.sort()

nwave = len(mono_pickles)
waves = array([float(item.split("wv=")[-1].split(".txt")[0]) for item in mono_pickles])
pickle_inds = [int(item.split("_")[-2]) for item in mono_pickles]


print(waves)

label_inds = list(around(linspace(0, nwave - 1, 5)))

scaled_waves = (waves - waves.min())/(waves.max() - waves.min())

save_img(array(stan_data["obs_fluxes"])[:, ::skip], "all_wave_linear_fluxes.fits")

stan_data["obs_errs"] = 2.5/log(10.) * stan_data["obs_errs"]/stan_data["obs_fluxes"]
stan_data["obs_fluxes"] = -2.5*log10(stan_data["obs_fluxes"])

all_wave_data = array(stan_data["obs_fluxes"])[:,::skip]
all_wave_unc = array(stan_data["obs_errs"])[:,::skip]


print(all_wave_data.shape)

thread_count = 12
pool = mp.Pool(processes = thread_count)


if reread:
    print("Reading using %i threads..." % thread_count)

    combined = pool.map(read_pickle, mono_pickles)
    print("combined[0]", combined[0])
    
    for key in combined[0]:
        print(key, combined[0][key].shape)

    combined_merged = {}
    for i in range(len(combined)):
        for key in combined[0]:
            is_1D = len(combined[i][key].shape) == 1
            if key in combined_merged:
                combined_merged[key] = concatenate((combined_merged[key], [combined[i][key]]))
            else:
                combined_merged[key] = [combined[i][key]]

    

    for key in combined_merged:
        print(key, combined_merged[key].shape)
    
    pickle.dump(combined_merged, open("combined_merged.pickle", 'wb'))
else:
    combined_merged = pickle.load(open("combined_merged.pickle", 'rb'))

all_wave_model = transpose(combined_merged["the_model"][:,0])
all_wave_resid = all_wave_data - all_wave_model


all_wave_calib = transpose(combined_merged["est_calibs"][:,0])

try:
    combined_merged["atm_k"]
except:
    combined_merged["atm_k"] = zeros([len(all_wave_model[0]), 5, stan_data["n_night"]], dtype=float64)

all_wave_atmk = transpose(combined_merged["atm_k"][:,0])

save_img(all_wave_model, "all_wave_model.fits")
save_img(all_wave_data, "all_wave_data.fits")
save_img(all_wave_calib, "all_wave_calib.fits")
save_img(all_wave_atmk, "all_wave_atmk.fits")


plt.figure()
plotHA = linspace(-1, 1, 100)
shutter_time = combined_merged["shutter_time"]
for i in range(len(shutter_time)):
    plt.plot(plotHA, shutter_time[i][0][0] + shutter_time[i][0][1]*plotHA + shutter_time[i][0][2]*plotHA**2. + shutter_time[i][0][3]*plotHA**3., color = val_to_rgb(scaled_waves[i]), alpha = 0.2)
plt.ylabel("Adjustment to Exposure Time")
plt.xlabel("HA")
plt.savefig("shutter.pdf", bbox_inches = 'tight')
plt.close()


plt.figure(figsize = (8, 12))
plt.subplot(2,1,1)
#plt.fill_between(waves, all_wave_atm_k_0 - all_wave_atm_k_sig, all_wave_atm_k_0 + all_wave_atm_k_sig, alpha = 0.5, label = "Monochromatic Fit Hyperparam", linewidth = 0, color = 'b')
print(combined_merged["atm_k"].shape)

median_nightly_atm_k_range = scoreatpercentile(combined_merged["atm_k"][:,0,:], [50, 15.8655, 84.1345], axis = 1)
print("median_nightly_atm_k_range", median_nightly_atm_k_range.shape)

plt.fill_between(waves, median_nightly_atm_k_range[1], median_nightly_atm_k_range[2], alpha = 0.5, label = "Monochromatic Fit", linewidth = 0, color = 'g')

[atm_lamb, atm_k, atm_dk] = readcol("../atmosphere/atmosphericExtinction.txt", 'fff')
linds = where(atm_lamb > 3295)
plt.fill_between(atm_lamb[linds], atm_k[linds] - atm_dk[linds], atm_k[linds] + atm_dk[linds], alpha = 0.5, label = "Buton", linewidth = 0, color = 'r')

plt.legend(loc = 'best')
plt.xlabel("Wavelength")
plt.ylabel("Atmosphere Model (mag/airmass)")
plt.subplot(2,1,2)

plt.axhline(0)
ifn = interp1d(atm_lamb[linds], atm_k[linds], kind = 'linear')
plt.fill_between(waves, median_nightly_atm_k_range[1] - ifn(waves), median_nightly_atm_k_range[2] - ifn(waves), alpha = 0.5, label = "Monochromatic Fit", linewidth = 0, color = 'g')


plt.xlabel("Wavelength")
plt.ylabel("Atmosphere Model (mag/airmass) Residual")

plt.savefig("atm_model.pdf", bbox_inches = 'tight')
plt.close()

print("est_calibs", combined_merged["est_calibs"].shape)

plt.figure()
for i in range(len(combined_merged["est_calibs"])):
    plt.plot(combined_merged["est_calibs"][i][0], color = val_to_rgb(scaled_waves[i]))
    

plt.xlabel("Night Index")
plt.ylabel("-2.5*log10(Calib)")
plt.savefig("est_calib_vs_time.pdf", bbox_inches = 'tight')
plt.close()

f = open("calib_table.txt", 'w')
for i in range(len(aux_info["night_names"])):
    if i == 0:
        f.write("#Night\t")
        for j in range(len(waves))[::6]:
            f.write("wv=%.2f\t" % waves[j])
        f.write('\n')

    f.write(aux_info["night_names"][i] + '\t')
    for j in range(len(waves))[::6]:
        f.write("%.3f\t" % combined_merged["est_calibs"][j,0,i])
    f.write('\n')
f.close()


aux_info["JDmod365.24"] = array(aux_info["JD"]) % 365.24
aux_info["JD_cent"] = array(aux_info["JD"]) - median(aux_info["JD"])




keys_to_plot = ["ALTITUDE", "AZIMUTH", "ES_PARAN_B", "ES_PARAN_R",
                "HA", "JD_cent", "JDmod365.24",
                "ES_CHI2_B", "ES_CHI2_R", "EFFTIME",
                "XC", "YC", "HUMIDITY", "WINDSPD", "WINDDIR", "TINSID", "TOUTSD", "INSTTEMP",
                "ES_XC_B", "ES_XC_R",# "DICHR_NT", "DICHR_DF",
                "OFFMASK1", "OFFMASK2", "SIGMASK", "ARCOFF", "ARCSCA", "SCIOFF", "SCISCA", "SATURAT1", "SATURAT2",
                "ES_YC_B", "ES_YC_R", #"ES_XY_B", "ES_XY_R",
                #"ES_E0_B", "ES_E0_R", #"ES_A0_B", "ES_A0_R",
                #"ES_A1_B", "ES_A1_R", #"ES_A2_B", "ES_A2_R",
                "ES_SRWID", "ES_SRPOW",
                "OBSERVERIND",
                "SEEING_B", "SEEING_R", "SEEING_B_div_SEEING_R",
                "ES_SFLUX_B", "ES_SFLUX_R", "ES_TFLUX_B", "ES_TFLUX_R",
                "DETTEMP_B", "DETTEMP_R", "SPECRES_B", "SPECRES_R"]


for key in keys_to_plot + []:
    if (key != "XC") and (key != "YC") and (key != "SEEING_B_div_SEEING_R"):
        aux_info[key] # Check if key exists

        new_key = key + "_wrt_mid"
        aux_info[new_key] = []

        for i in range(len(stan_data["obs_nights"])):
            night_inds = where(
                (array(stan_data["obs_nights"]) == stan_data["obs_nights"][i])*
                (1 - equal(array(aux_info[key]), None))
                               )
            night_val = array(aux_info[key])[night_inds]
            try:
                night_val = mean(night_val)
            except:
                print("Can't take mean of ", night_val)
                night_val = 0.

            if aux_info[key][i] != None:
                aux_info[new_key].append(aux_info[key][i] - night_val)
            else:
                aux_info[new_key].append(None)

        aux_info[new_key] = array(aux_info[new_key])
        keys_to_plot.append(new_key)

keys_to_plot.sort()


print(all_wave_unc)

all_wave_pull = all_wave_resid/all_wave_unc

print(all_wave_pull)

save_img(all_wave_pull, "all_wave_pull.fits")

print(all_wave_pull.shape)

plt.figure(figsize = (12, 8))
for i in range(all_wave_pull.shape[1]):
    shortinds = where((array(stan_data["obs_gray_errs"]) > 0.025)*good_observations)
    plt.plot(waves[i], NMAD(all_wave_pull[:,i][shortinds]), '.', color = 'r', label = 'Short'*int(i == 0))
    longinds = where((array(stan_data["obs_gray_errs"]) < 0.025)*good_observations)
    plt.plot(waves[i], NMAD(all_wave_pull[:,i][longinds]), '.', color = 'b', label = 'Long'*int(i == 0))
plt.xlabel("Wavelength")
plt.ylabel("NMAD(Pull)")
plt.legend(loc = 'best')
plt.savefig("NMAD_vs_wave.pdf", bbox_inches = 'tight')
plt.close()


pdf2d = PdfPages("spatial_flat.pdf")
pdfaa = PdfPages("altaz_flat.pdf")
pdfaasig = PdfPages("altaz_flat_sigma.pdf")

colorfnvals = [[-10000,   1, 1, 1],
               [ -0.05, 1, 1, 1],
               [-0.025, 0.5, 0, 1],
               [-0.01, 0, 0, 1],
               [0,     0, 0.8, 0],
               [0.01,  1, 0.8, 0],
               [0.025, 1, 0, 0],
               [0.05,  0, 0, 0],
               [10000,   0, 0, 0]]
colorfnvals = array(colorfnvals)

colorfn = lambda x: (float(interp1d(colorfnvals[:,0], colorfnvals[:,1], kind = 'linear', bounds_error = False)(x)),
                     float(interp1d(colorfnvals[:,0], colorfnvals[:,2], kind = 'linear', bounds_error = False)(x)),
                     float(interp1d(colorfnvals[:,0], colorfnvals[:,3], kind = 'linear', bounds_error = False)(x)))


array_aa = zeros([nwave, 40, 40], dtype=float64)

for i in tqdm.trange(nwave):
    print(i)

    xc, yc = get_all_XCYC(i)
    
    good_xc = []
    good_yc = []
    good_res = []
    good_alt = []
    good_az = []
    good_aares = []

    assert len(good_observations) == len(xc)
    assert len(xc) == len(yc)

    for j in range(len(xc)):
        if all(xc[j] != None) and all(yc[j] != None) and (1 - isinf(all_wave_resid[j, i])) and (1 - isnan(all_wave_resid[j, i])) and good_observations[j]:
            good_xc.append(xc[j])
            good_yc.append(yc[j])
            good_res.append(all_wave_resid[j, i])
        if (1 - isinf(all_wave_resid[j, i])) and (1 - isnan(all_wave_resid[j, i])):
            good_aares.append(all_wave_resid[j, i])
            good_az.append(aux_info["AZIMUTH"][j])
            good_alt.append(aux_info["ALTITUDE"][j])

    [good_xc, good_yc, good_res, good_alt, good_az, good_aares] = [array(item) for item in [good_xc, good_yc, good_res, good_alt, good_az, good_aares]]
    good_xsky = cos(good_az/57.2958)*cos(good_alt/57.2958)
    good_ysky = sin(good_az/57.2958)*cos(good_alt/57.2958)


    assert len(all_wave_resid) == len(xc), str(all_wave_resid) + " " + str(xc)
    assert all_wave_resid.shape[1] == nwave, str(all_wave_resid.shape[1]) + " " + str(nwave)
    
    dr = 1.

    xvals = linspace(good_xc.min(), good_xc.max(), 40)
    yvals = linspace(good_yc.min(), good_yc.max(), 40)

    plt.figure(1, figsize = (5,5))

    for xv in xvals:
        for yv in yvals:
            inds = where((good_xc - xv)**2. + (good_yc - yv)**2. < dr**2.)
            if len(inds[0]) > 2:
                med_good_res = median(good_res[inds])
                
                plt.plot(xv, yv, 's', color = colorfn(med_good_res))


    for add_to_legend in colorfnvals[1:-1,0]:
        plt.plot(-100, -100, 's', color = colorfn(add_to_legend), label = "%.3f" % add_to_legend)
    plt.legend(loc = 'best', fontsize = 8)
    
    plt.title("wave=%.2f" % waves[i])
    plt.xlabel("XC")
    plt.ylabel("YC")
    plt.xlim(-6, 6)
    plt.ylim(-6, 6)
    pdf2d.savefig(plt.gcf())
    plt.close()

    plt.figure(2, figsize = (5,5))
    
    xvals = linspace(good_xsky.min(), good_xsky.max(), 40)
    yvals = linspace(good_ysky.min(), good_ysky.max(), 40)

    plt.figure(2, figsize = (5,5))
    plt.figure(3, figsize = (5,5))
    dr = 0.1

    for jj, xv in enumerate(xvals):
        for kk, yv in enumerate(yvals):
            inds = where((good_xsky - xv)**2. + (good_ysky - yv)**2. < dr**2.)
            if len(inds[0]) > 2:
                med_good_res = median(good_aares[inds])
                NMAD_good_res = NMAD(good_aares[inds])/sqrt(float(len(good_aares[inds])))

                plt.figure(2)
                plt.plot(xv, yv, 's', color = colorfn(med_good_res))
                array_aa[i,jj,kk] = med_good_res
                plt.figure(3)
                plt.plot(xv, yv, 's', color = colorfn(med_good_res*0.01/NMAD_good_res))


    plt.figure(2)

    for add_to_legend in colorfnvals[1:-1,0]:
        plt.plot(-100, -100, 's', color = colorfn(add_to_legend), label = "%.3f" % add_to_legend)

    plt.legend(loc = 'best', fontsize = 8)

    plt.title("wave=%.2f" % waves[i])
    plt.xlabel("COS(AZ)*COS(ALT)")
    plt.ylabel("SIN(AZ)*COS(ALT)")
    plt.xlim(-1, 1)
    plt.ylim(-1, 1)
    pdfaa.savefig(plt.gcf())
    plt.close()


    plt.figure(3)

    for add_to_legend in colorfnvals[1:-1,0]:
        plt.plot(-100, -100, 's', color = colorfn(add_to_legend), label = "%.1f" % (add_to_legend*100.))

    plt.legend(loc = 'best', fontsize = 8)

    plt.title("wave=%.2f" % waves[i])
    plt.xlabel("COS(AZ)*COS(ALT)")
    plt.ylabel("SIN(AZ)*COS(ALT)")
    plt.xlim(-1, 1)
    plt.ylim(-1, 1)
    pdfaasig.savefig(plt.gcf())
    plt.close()


pdf2d.close()
pdfaa.close()
pdfaasig.close()
save_img(array_aa, "array_altaz.fits")



aux_info["SEEING_B_div_SEEING_R"] = []
for i in range(len(aux_info["SEEING_B"])):
    try:
        aux_info["SEEING_B_div_SEEING_R"].append(aux_info["SEEING_B"][i]/aux_info["SEEING_R"][i])
    except:
        aux_info["SEEING_B_div_SEEING_R"].append(None)

max_abs_resid_short_key = []
max_abs_resid_long_key = []

for robust in [1, 0]:
    lamblabel = "_lmin=%.2f_lmax=%.2f" % (lmin, lmax)
    lamblabel *= int(lmin > 0)
    pdf = PdfPages("resid_vs_all_%s%s.pdf" % ("median"*robust + "mean"*(1 - robust), lamblabel))
    
        
    for key in tqdm.tqdm(keys_to_plot):
        print("Plotting ", key)
        
        if robust:
            plt.figure(2, figsize = (16, 32))

        if key == "XC" or key == "YC":
            the_bins = arange(-10., 10.1, 0.5)
            xlimrange = [-10, 10]
        else:
            x = array(aux_info[key], dtype=float64)
            z = array(aux_info["ALTITUDE"])

            good_inds = where((1 - equal(x, None))*(1 - isnan(x))*(1 - isinf(x))*good_observations)

            x = x[good_inds]
            z = z[good_inds]

            if len(x) > 0:

                xlimrange = [1e100, -1e100]
                the_bins = list(linspace(x.min()*0.99, x.max()*1.01, 15))

                iter_count = 0
                frac_per_bin = [sum((x > the_bins[bin_ind])*(x <= the_bins[bin_ind+1]))/float(len(x)) for bin_ind in range(len(the_bins) - 1)]
                
                while (max(frac_per_bin) > 0.25) and iter_count < 3:
                    iter_count += 1
                    
                    new_bins = the_bins + []

                    for bin_ind in range(len(the_bins) - 1):
                        if frac_per_bin[bin_ind] > 0.25:
                            new_bins.append(0.5*(the_bins[bin_ind] + the_bins[bin_ind+1]))
                    new_bins.sort()
                    the_bins = new_bins

                    frac_per_bin = [sum((x > the_bins[bin_ind])*(x <= the_bins[bin_ind+1]))/float(len(x)) for bin_ind in range(len(the_bins) - 1)]

            else:
                print("No good values of x!", key, list(x))
                assert 0


        plt.figure(1, figsize = (16*1.5**iter_count, 24))

        xc_yc_hist = []
        plot_lambs = list(range(nwave))
        plot_lambs = [item for item in plot_lambs if waves[item] >= lmin and waves[item] <= lmax]

        for i in plot_lambs:
            if key == "XC" or key == "YC":
                good_inds, x, xc_yc_hist, z = get_x_for_XCYC(xc_yc_hist)

            the_color = val_to_rgb(scaled_waves[i])
            if label_inds.count(i):
                the_label = "%.2f" % waves[i]
            else:
                the_label = ""

            y = all_wave_resid[:, i][good_inds]
            shortinds = where(array(aux_info["EFFTIME"])[good_inds] <= 12.5)
            longinds = where(array(aux_info["EFFTIME"])[good_inds] > 12.5)

            plt.figure(1) # Main figure of different wavelengths and residuals
            plt.subplot(3,2,1)
        
            if len(shortinds[0]) > 5:
                binx, biny, bindisp, bindy = bin_points(array(x)[shortinds], array(y)[shortinds], bins = the_bins, robust = robust)
                
                if robust:
                    if len(biny) > 0:
                        max_abs_resid_short_key.append([abs(array(biny)).max(), key])

                plt.plot(binx + rand_to_add(binx, the_bins), 0.03*arcsinh(biny/0.03), '.', color= the_color, label = the_label, zorder = random.random())

                ytick_uniform = linspace(plt.ylim()[0], plt.ylim()[1], 7)
                ytick_lin_vals = sinh(ytick_uniform/0.03)*0.03
                ytick_lin_vals = array([float("%.0g" % val) for val in ytick_lin_vals])
                ytick_asinh_vals = 0.03*arcsinh(ytick_lin_vals/0.03)
                
                plt.yticks(ytick_asinh_vals, ["%.0g" % val for val in ytick_lin_vals])
                
                for b in the_bins:
                    try:
                        plt.axvline(b, color = (0.9, 0.9, 0.9), linewidth = 0.5, zorder = -1)
                    except:
                        pass

                plt.title("Short " + key)
                xlimrange[0] = min(xlimrange[0], plt.xlim()[0])
                xlimrange[1] = max(xlimrange[1], plt.xlim()[1])
                plt.ylabel("%s Residual (mag)" % ("Mean"*(1 - robust) + "Median"*robust))
                for vpos in 0.03*arcsinh(arange(-0.1, 0.101, 0.02)/0.03):
                    if vpos > plt.ylim()[0] and vpos < plt.ylim()[1]:
                        plt.axhline(vpos)
                
                            


                plt.subplot(3,2,2)
                plt.plot(binx + rand_to_add(binx, the_bins), bindisp, '.', color= the_color, label = the_label, zorder = random.random())
                for b in the_bins:
                    try:
                        plt.axvline(b, color = (0.9, 0.9, 0.9), linewidth = 0.5, zorder = -1)
                    except:
                        pass

                plt.title("Short " + key)
                xlimrange[0] = min(xlimrange[0], plt.xlim()[0])
                xlimrange[1] = max(xlimrange[1], plt.xlim()[1])
                plt.ylabel("%s Residual (mag)" % ("RMS"*(1 - robust) + "NMAD"*robust))



            plt.subplot(3,2,3)
            binx, biny, bindisp, bindy = bin_points(array(x)[longinds], array(y)[longinds], bins = the_bins, robust = robust)
            plt.plot(binx + rand_to_add(binx, the_bins), 0.03*arcsinh(biny/0.03), '.', color= the_color, label = the_label, zorder = random.random())
            plt.title("Long " + key)
            plt.ylabel("%s Residual (mag)" % ("Mean"*(1 - robust) + "Median"*robust))
            
            ytick_uniform = linspace(plt.ylim()[0], plt.ylim()[1], 7)
            ytick_lin_vals = sinh(ytick_uniform/0.03)*0.03
            ytick_lin_vals = array([float("%.0g" % val) for val in ytick_lin_vals])
            ytick_asinh_vals = 0.03*arcsinh(ytick_lin_vals/0.03)

            plt.yticks(ytick_asinh_vals, ["%.0g" % val for val in ytick_lin_vals])
            
            for vpos in 0.03*arcsinh(arange(-0.1, 0.101, 0.02)/0.03):
                if vpos > plt.ylim()[0] and vpos < plt.ylim()[1]:
                    plt.axhline(vpos)



            xlimrange[0] = min(xlimrange[0], plt.xlim()[0])
            xlimrange[1] = max(xlimrange[1], plt.xlim()[1])
            for b in the_bins:
                try:
                    plt.axvline(b, color = (0.9, 0.9, 0.9), linewidth = 0.5, zorder = -1)
                except:
                    pass

            plt.subplot(3,2,4)
            plt.plot(binx + rand_to_add(binx, the_bins), bindisp, '.', color= the_color, label = the_label, zorder = random.random())
            plt.ylabel("%s Residual (mag)" % ("RMS"*(1 - robust) + "NMAD"*robust))
            plt.title("Long " + key)
            xlimrange[0] = min(xlimrange[0], plt.xlim()[0])
            xlimrange[1] = max(xlimrange[1], plt.xlim()[1])
            for b in the_bins:
                try:
                    plt.axvline(b, color = (0.9, 0.9, 0.9), linewidth = 0.5, zorder = -1)
                except:
                    pass


            if robust:
                if len(biny) > 0:
                    max_abs_resid_long_key.append([abs(array(biny)).max(),key])


            if plot_resid_waves.count(pickle_inds[i]) and robust == 1:
                plt.figure(2)

                long_mask = array(aux_info["EFFTIME"])[good_inds] > 12.5

                for long_not_short in [0,1]:
                    plt.subplot(len(plot_resid_waves),2,2 - long_not_short + 2*plot_resid_waves.index(pickle_inds[i]))
                    if long_not_short:
                        scatterinds = where(long_mask)
                    else:
                        scatterinds = where(1 - long_mask)

                    assert len(array(aux_info["EFFTIME"])[good_inds]) == len(x)
                    assert len(z) == len(x), "Bad length " + str(len(z)) + " " + str(len(x)) + " " + key
                    
                    if len(scatterinds[0]) > 2:
                        plt.scatter(array(x)[scatterinds], array(y)[scatterinds], c = z[scatterinds])


                        for high_alt in [0,1]:
                            med_alt = median(z[scatterinds])
                            high_alt_mask = z[scatterinds] > med_alt

                            if high_alt:
                                inds_for_binning = where(high_alt_mask)
                            else:
                                inds_for_binning = where(1 - high_alt_mask)
                            
                            binx, biny, bindisp, bindy = bin_points(array(x)[scatterinds][inds_for_binning], array(y)[scatterinds][inds_for_binning], bins = the_bins, robust = robust)
                            if len(binx) > 0:
                                plt.errorbar(binx, biny, yerr = bindy, fmt = '.', color = 'rb'[high_alt], label = ["low alt", "high alt"][high_alt])
                    plt.legend(loc = 'best')
                    plt.title("Short"*(1 - long_not_short) + "Long"*long_not_short + ", wave=" + str(waves[i]))
                    plt.axhline(0)
                    plt.ylim(-0.2, 0.2)

                    #print "array(y)[longinds]", list(array(y)[longinds])

        plt.figure(1)
        plt.legend(loc = 'best')
        plt.xlabel(key)



        shortinds = where(array(aux_info["EFFTIME"])[good_inds] < 12.5)


        plt.subplot(3,2,5)
        if key == "XC" or key == "YC":
            plt.hist(xc_yc_hist, bins = the_bins)
        else:
            plt.hist(x, bins = the_bins, label = "long", zorder = 1)
            plt.hist(x[shortinds], bins = the_bins, label = "short", zorder = 2)
        plt.title(key)
        ylim = plt.ylim()
        plt.legend(loc = 'best')
        plt.title("Histogram of " + key)

        plt.subplot(3,2,6)
        if key == "XC" or key == "YC":
            plt.hist(xc_yc_hist, bins =the_bins)
        else:
            plt.hist(x, bins = the_bins)
            plt.hist(x[shortinds], bins = the_bins, label = 'short')
        plt.title("Log Histogram of " + key)
        plt.yscale('log')
        plt.ylim(0.5, ylim[1])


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
        print("short", item)
        printed_keys.append(item[1])

printed_keys = []
for item in max_abs_resid_long_key[::-1]:
    if printed_keys.count(item[1]) == 0:
        print("long", item)
        printed_keys.append(item[1])


plt.figure(figsize = (20000, 5))
colors = {0: 'r', 30: 'b', 60: 'g', 90: 'k'}

for i in arange(0, nwave, 30):
    print(i)
    y = all_wave_resid[:, i]
    inds = where(1 - equal(y, None))
    plt.plot(array(aux_info["JD"])[inds] - median(aux_info["JD"]), y[inds], '.', color = colors[i])
plt.axhline(0)
plt.ylim(-0.1, 0.1)
plt.xticks(arange(plt.xlim()[0], plt.xlim()[1]))
plt.savefig("resid_vs_JD.pdf", bbox_inches = 'tight')
plt.close()

"""
plt.figure(figsize = (24, 24))
for i in range(len(keys_to_plot)):
    plt.subplot(ceil(sqrt(len(keys_to_plot))), ceil(sqrt(len(keys_to_plot))), i+1)
    plt.plot(aux_info["HA"], aux_info[keys_to_plot[i]], '.')
    plt.title("%s vs. HA" % (keys_to_plot[i]))
    
plt.savefig("grid_of_independent.png", bbox_inches = 'tight')
plt.close()

"""


"""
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
    """

print("Done!")
subprocess.getoutput('echo "Done plotting" | mailx -s "Done" davidrubinlbl@gmail.com')
