# David Rubin
from numpy import *
from FileRead import readcol, writecol
import sys
from copy import deepcopy
import glob
from scipy.interpolate import interp1d, RectBivariateSpline
import time
import pickle as pickle
import subprocess
import astropy.io.fits as pyfits
import os
from DavidsNM import save_img
import tqdm

def read_params(the_file, single_vals, list_vals):
    f = open(the_file)
    lines = f.read().split('\n')
    f.close()

    the_dict = {}

    for line in lines:
        parsed = line.split(None)

        if len(parsed) > 1 and parsed[0][0] != "#":
            try:
                if single_vals.count(parsed[0]):
                    the_dict[parsed[0]] = eval(parsed[1])
                    print("Read %s as number" % parsed[0])
                elif list_vals.count(parsed[0]):
                    the_dict[parsed[0]] = [eval(item) for item in parsed[1:]]
                    print("Read %s as list of numbers" % parsed[0])
            except:
                if single_vals.count(parsed[0]):
                    the_dict[parsed[0]] = parsed[1]
                    print("Read %s as string" % parsed[0])
                elif list_vals.count(parsed[0]):
                    the_dict[parsed[0]] = [item for item in parsed[1:]]
                    print("Read %s as a list of strings" % parsed[0])
    return the_dict



def read_file(the_file, columns_or_keys, wavelengths, norm=1):
    print("Reading ", the_file)
    if the_file.count(".fits"):
        f = pyfits.open(the_file)
        print(f.info())
        x_vals = f[1].data[columns_or_keys[0]]
        y_vals = f[1].data[columns_or_keys[1]]
        f.close()
    else:
        the_data = readcol(the_file, 'f'*(columns_or_keys[1] + 1))
        x_vals = the_data[columns_or_keys[0]]
        y_vals = the_data[columns_or_keys[1]]
        
    interpfn = interp1d(x_vals, y_vals*norm, kind = 'linear', bounds_error = False, fill_value = 0.)
    return interpfn(wavelengths)


def read_snf_fits(the_file2, the_file4, nlamb, settings, blue_lambs, red_lambs):
    
    fluxes = zeros([nlamb], dtype=float64)
    weights = zeros([nlamb], dtype=float64)

    if not isNone(the_file2):
        f = pyfits.open(the_file2)

        if settings["fix_XY"]:
            the_scale = sqrt(f[0].header["ES_E0"]/(f[0].header["ES_E0"] - f[0].header["ES_XY"]**2.))
        else:
            the_scale = 1.


        fluxes[-len(f[0].data):] = f[0].data*the_scale
        weights[-len(f[0].data):] = 1. / (f[1].data*the_scale**2.)
            
        
        zenith_angle = 90. - f[0].header["ALTITUDE"]
        parallactic_angle = f[0].header["ES_PARAN"]
        xc = f[0].header["ES_XC"]
        yc = f[0].header["ES_YC"]

        for i in range(len(red_lambs)):
            xclamb, yclamb = get_xy_lambda(red_lambs[i], zenith_angle = zenith_angle, parallactic_angle = parallactic_angle, x0 = xc, y0 = yc)

            if (abs(xclamb) <= settings["max_centroid"]) and (abs(yclamb) <= settings["max_centroid"]):
                pass
            else:
                fluxes[len(blue_lambs) + i] = 0.
                weights[len(blue_lambs) + i] = 0.

        f.close()

        
    if not isNone(the_file4):
        f = pyfits.open(the_file4)
        
        if settings["fix_XY"]:
            the_scale = sqrt(f[0].header["ES_E0"]/(f[0].header["ES_E0"] - f[0].header["ES_XY"]**2.))
        else:
            the_scale = 1.

            
        fluxes[:len(f[0].data)] = f[0].data*the_scale
        weights[:len(f[0].data)] = 1. /(f[1].data*the_scale**2.)

            
        zenith_angle = 90. - f[0].header["ALTITUDE"]
        parallactic_angle = f[0].header["ES_PARAN"]
        xc = f[0].header["ES_XC"]
        yc = f[0].header["ES_YC"]

        for i in range(len(blue_lambs)):
            xclamb, yclamb = get_xy_lambda(blue_lambs[i], zenith_angle = zenith_angle, parallactic_angle = parallactic_angle, x0 = xc, y0 = yc)
            if (abs(xclamb) <= settings["max_centroid"]) and (abs(yclamb) <= settings["max_centroid"]):
                pass
            else:
                fluxes[i] = 0.
                weights[i] = 0.


        f.close()

    return fluxes, weights


def raytracex():
    """Units are 15 micron pixels. Theta's are in milliradians, dx and dy are in meters. Theta1 coefficient is 1500, i.e., 0.1375 arcsec/pixel."""
    0.3654257658514408*Ay*dy + dx**3*(3.4805392812371307 - 0.0420541595490376*dy**2) - 1499.9824521606424*theta1 - 0.00688354826387534*Ax*theta1 - 0.0071954327178591175*dx**4*theta1 + 0.2143201292315823*dz*theta1 - 0.0068838402245505045*Ay*theta2 - 0.24207989829506815*dy*theta1*theta2 + dx*(1.5506746195021166 + 0.3654166366421041*Ax + 3.5123700809268965*dy**2 - 0.021158431656348092*dy**4 + 2.9627753383663737*dz - 0.5989231150591795*theta1**2 - 0.007787164643039534*dy*theta2 - 0.3568320474526771*theta2**2 + 0.2705463082805234*dy*Tx) + dx**2*((-0.009803308107532886 - 0.008571499007400374*dy**2)*theta1 + 0.13528046653529008*Ty) - 0.13526686946160657*dy**2*Ty

def raytracey():
    """Units are 15 micron pixels"""
    (3.480539281227156 - 0.04205415951264444*dx**2)*dy**3 + Ay*(0.3654257658517785*dx - 0.006883840224307669*theta1) - 1499.982452160418*theta2 + 0.0068835482639063895*Ax*theta2 - 0.0071954326752685345*dy**4*theta2 + 0.21432012922987717*dz*theta2 - 0.24207989831635082*dx*theta1*theta2 + dy**2*(-0.009803308112108921*theta2 - 0.008571498914118889*dx**2*theta2 - 0.135280466536968*Tx) + 0.13526686946093916*dx**2*Tx + dy*(1.5506746195058163 - 0.3654166366418348*Ax + 3.5123700809115843*dx**2 - 0.021158431646757424*dx**4 + 2.962775338366883*dz - 0.007787164633530274*dx*theta1 - 0.35683204745537916*theta1**2 - 0.598923115063275*theta2**2 - 0.2705463082807153*dx*Ty)



def glob_most_recent(globstr):
    print("Globbing...")
    fls = glob.glob(globstr)
    print("Total matching", len(fls))
    prefixes = [item[:-8] for item in fls]
    unique_prefixes = list(set(prefixes))


    all_fls_to_return = []
    for prefix in tqdm.tqdm(unique_prefixes):
        fls = glob.glob(prefix + "*")
        fls.sort()

        versions = [int(item[-8:-5]) for item in fls]
        assert versions[-1] == max(versions)

        all_fls_to_return.append(fls[-1])
    print("Latest", len(all_fls_to_return))
    return all_fls_to_return



def str_to_HA(thestr):
    if thestr[0] == "-":
        thesign = -1
        parsed = thestr[1:].split(":")
    else:
        thesign = 1
        parsed = thestr.split(":")
    return thesign*15.*(float(parsed[0]) + float(parsed[1])/60. + float(parsed[1])/3600.)

def isNone(item):

    if type(item) == str or type(item) == string_:
        return item == "None"
    try:
        len(item)
        haslength = 1
    except:
        haslength = 0
    if haslength == 0:
        return item == None
    else:
        return [(subitem == None) | (subitem == "None") for subitem in item]

"""
print isNone(None)
print isNone("None")
print isNone([None, "None", "1"])
print isNone(array([None, 1]))
"""


def select_nights_and_files(settings):
    if not isNone(settings["bad_list_file"]):
        print("Reading bad_list_file")
        assert os.path.isfile(settings["bad_list_file"]), settings["bad_list_file"] + " doesn't exist!"
        bad_fits_files = readcol(settings["bad_list_file"], 'a')[0]
        print("bad_fits_files ", bad_fits_files)
    else:
        bad_fits_files = []
    
    # Inputs
    possible_inputs = {}

    fl_list = glob.glob(settings["input_files"])
    print("Read ", len(fl_list))
    for i in range(len(fl_list))[::-1]:
        if any([fl_list[i].count(item) for item in bad_fits_files]):
            print("Bad file! ", fl_list[i])
            del fl_list[i]

    print("Excluding bad ", len(fl_list))
    


    print("Checking SNR...")
    for i in tqdm.tqdm(list(range(len(fl_list)))[::-1]):
        f = pyfits.open(fl_list[i])
        SNR = f[0].data/sqrt(f[1].data)
        assert all(SNR > -100) and all(SNR < 10000), "Weird SNR!" + fl_list[i]
        OBJECT = f[0].header["OBJECT"]
        f.close()

        if settings["calibrate_these_targets"].count(OBJECT) == 0:
            if any(SNR < settings["minimum_SNR"]) or (sqrt(dot(SNR, SNR)) < settings["minimum_quadSNR"]):
                print(fl_list[i], "has a low SNR!", "median(SNR)", median(SNR), "min(SNR)", min(SNR), OBJECT)
                del fl_list[i]
    print("Remaining files ", len(fl_list))


    possible_inputs["red_files"] = []
    possible_inputs["blue_files"] = []
    possible_inputs["nights"] = []

    for fl in fl_list:
        if fl.count(settings["blue_name"]): # Blue file
            redfl = fl.replace(settings["blue_name"], settings["red_name"])
            bluefl = fl + ""
        elif fl.count(settings["red_name"]):
            redfl = fl + ""
            bluefl = fl.replace(settings["red_name"], settings["blue_name"])
        else:
            assert 0, "Bad file " + fl
        
        # Have we already done this?
        if possible_inputs["red_files"].count(redfl) or possible_inputs["blue_files"].count(bluefl):
            pass
        else:
            # New file
            if fl_list.count(redfl):
                possible_inputs["red_files"].append(redfl)
            else:
                possible_inputs["red_files"].append(None)

            if fl_list.count(bluefl):
                possible_inputs["blue_files"].append(bluefl)
            else:
                possible_inputs["blue_files"].append(None)
            possible_inputs["nights"].append(redfl.split("/")[-1].replace("spec_P", "")[:6])

    
    print("Reading targets from fits files...")
    possible_inputs["targets"] = []
    possible_inputs["airmasses"] = []
    header_keys = ["ALTITUDE", "AZIMUTH", "JD", "HA", "EFFTIME",#"EXPTPIPE",
                   "ES_CHI2_B", "ES_CHI2_R", "ES_PARAN_B", "ES_PARAN_R",
                   "ES_XC_B", "ES_XC_R", "ES_YC_B", "ES_YC_R",
                   #"ES_XY_B", "ES_XY_R", "ES_E0_B", "ES_E0_R",
                   #"ES_A0_B", "ES_A0_R",
                   "ES_SRWID", "ES_SRPOW", #"ES_A1_B", "ES_A1_R",
                   #"ES_A2_B", "ES_A2_R",
                   "SEEING_B", "SEEING_R",
                   "DICHR_NT", "DICHR_DF",
                   "OBSERVER",
                   "HUMIDITY", "WINDSPD", "WINDDIR", "INSTTEMP", "TINSID", "TOUTSD",
                   "OFFMASK1", "OFFMASK2", "SIGMASK", "ARCOFF", "ARCSCA", "SCIOFF", "SCISCA", "SATURAT1", "SATURAT2",
                   "ES_SFLUX_B", "ES_SFLUX_R", "ES_TFLUX_B", "ES_TFLUX_R",
                   "DETTEMP_B", "DETTEMP_R", "SPECRES_B", "SPECRES_R"]

    for key in header_keys:
        possible_inputs[key] = []

    red_lambs = None
    blue_lambs = None


    for i in tqdm.tqdm(list(range(len(possible_inputs["red_files"])))):

        if not isNone(possible_inputs["red_files"][i]):
            # If red file found, load target from that
            f = pyfits.open(possible_inputs["red_files"][i])
            possible_inputs["targets"].append(f[0].header["OBJECT"])
            
            possible_inputs["airmasses"].append(f[0].header[settings["airmass_key"]])

            for key in header_keys:
                if key[-2:] != "_B" and key[-2:] != "_R":
                    try:
                        possible_inputs[key].append(f[0].header[key])
                    except:
                        possible_inputs[key].append(None)
            f.close()
        else:
            f = pyfits.open(possible_inputs["blue_files"][i])
            possible_inputs["targets"].append(f[0].header["OBJECT"])
            possible_inputs["airmasses"].append(f[0].header[settings["airmass_key"]])

            for key in header_keys:
                if key[-2:] != "_B" and key[-2:] != "_R":
                    try:
                        possible_inputs[key].append(f[0].header[key])
                    except:
                        possible_inputs[key].append(None)
                        
            f.close()


        # Load and check wavelengths

        if not isNone(possible_inputs["red_files"][i]):
            f = pyfits.open(possible_inputs["red_files"][i])
            crval = f[0].header["CRVAL1"]
            cdelt = f[0].header["CDELT1"]
            lambs = crval + cdelt*arange(float(len(f[0].data)))
            assert all(red_lambs == lambs) or isNone(red_lambs), "red_lambs weird! " + possible_inputs["red_files"][i]
            red_lambs = lambs
            f.close()

        if not isNone(possible_inputs["blue_files"][i]):
            f = pyfits.open(possible_inputs["blue_files"][i])
            crval = f[0].header["CRVAL1"]
            cdelt = f[0].header["CDELT1"]
            lambs = crval + cdelt*arange(float(len(f[0].data)))
            assert all(blue_lambs == lambs) or isNone(blue_lambs), "blue_lambs weird! " + possible_inputs["blue_files"][i]
            blue_lambs = lambs
            f.close()
        
        # Now, load header_keys for both _B and _R

        if not isNone(possible_inputs["red_files"][i]):
            f = pyfits.open(possible_inputs["red_files"][i])
            for key in header_keys:
                if key[-2:] == "_R":
                    possible_inputs[key].append(f[0].header[key[:-2]])
            f.close()
        else:
            for key in header_keys:
                if key[-2:] == "_R":
                    possible_inputs[key].append(None)

        if not isNone(possible_inputs["blue_files"][i]):
            f = pyfits.open(possible_inputs["blue_files"][i])
            for key in header_keys:
                if key[-2:] == "_B":
                    possible_inputs[key].append(f[0].header[key[:-2]])
            f.close()
        else:
            for key in header_keys:
                if key[-2:] == "_B":
                    possible_inputs[key].append(None)

        print(".", end=' ')
    print()


    for key in possible_inputs:
        possible_inputs[key] = array(possible_inputs[key])
        assert len(possible_inputs[key]) == len(possible_inputs["targets"]), "Weird length for " + key + " " + str(len(possible_inputs[key])) + str(possible_inputs[key])

    print("Selecting stars...")

    print('settings["use_only_these_stars"]', settings["use_only_these_stars"]) 
    if settings["use_only_these_stars"] != [None]:
        print("Selecting only these stars...")
        inds = where(
            [settings["use_only_these_stars"].count(item) > 0 for item in possible_inputs["targets"]])

        for key in possible_inputs:
            possible_inputs[key] = array(possible_inputs[key][inds])

    for key in possible_inputs:
        assert len(possible_inputs[key]) == len(possible_inputs["targets"]), "Weird length for " + key + " " + str(len(possible_inputs[key]))

    if settings["exclude_these_stars"] != [None]:
        print("Removing these stars...")

        good_mask = [settings["exclude_these_stars"].count(item) == 0 for item in possible_inputs["targets"]]
        inds = where(good_mask)

        for key in possible_inputs:
            possible_inputs[key] = array(possible_inputs[key][inds])
       

    print("Filtering based on ES parameters?")
    if settings["cuts_to_apply"] != None:
        print("Filtering based on ES parameters... files now", len(possible_inputs["red_files"]))
        [parname, minval, maxval, shortlong, redblue] = readcol(settings["cuts_to_apply"], 'affaa')
        
        for i in range(len(possible_inputs["targets"])):
            for j in range(len(parname)):
                if not isNone(possible_inputs[ parname[j] ][i]):
                    if (possible_inputs[ parname[j] ][i] < minval[j]) or (possible_inputs[ parname[j] ][i] > maxval[j]):
                        # Falls in bad range!
                        if (possible_inputs["EFFTIME"][i] > 12.5 and shortlong[j].count("L")) or (possible_inputs["EFFTIME"][i] <= 12.5 and shortlong[j].count("S")):
                            # Bad range + expsoure time!
                            
                            if redblue[j].count("B"):
                                possible_inputs["blue_files"][i] = None
                            
                            if redblue[j].count("R"):
                                possible_inputs["red_files"][i] = None
                            
                            
        good_mask = []
        for i in range(len(possible_inputs["red_files"])):
            if (not isNone(possible_inputs["red_files"][i])) or (not isNone(possible_inputs["blue_files"][i])):
                good_mask.append(1)
            else:
                good_mask.append(0)

        inds = where(good_mask)
        for key in possible_inputs:
            possible_inputs[key] = array(possible_inputs[key][inds])

        print("Files left ", len(possible_inputs["red_files"]))

 


    for targ in unique(possible_inputs["targets"]):
        # After filtering is done
        inds = where(possible_inputs["targets"] == targ)
        print("For ", targ, ", ", len(inds[0]), " observations")
        
        these_red = possible_inputs["red_files"][inds]
        these_blue = possible_inputs["blue_files"][inds]

        
        these_red = [item for item in these_red if not isNone(item)]
        these_blue = [item for item in these_blue if not isNone(item)]

        
        print(len(these_blue), len(these_red), " blue/red found")

        if len(these_blue) == 0 or len(these_red) == 0:
            print("Deleting ", targ)

            inds = where(possible_inputs["targets"] != targ)
            for key in possible_inputs:
                possible_inputs[key] = array(possible_inputs[key][inds])



    for key in possible_inputs:
        assert len(possible_inputs[key]) == len(possible_inputs["targets"]), "Weird length for " + key + " " + str(len(possible_inputs[key]))


    print("Sorting...")
    
    inds = argsort(possible_inputs["nights"])

    print("Argsorted")
    for key in possible_inputs:
        possible_inputs[key] = array(possible_inputs[key][inds])
        assert len(possible_inputs[key]) == len(possible_inputs["targets"]), "Weird length for " + key + " " + str(len(possible_inputs[key]))


    for i in range(len(possible_inputs["red_files"])):
        assert (not isNone(possible_inputs["red_files"][i])) or (not isNone(possible_inputs["blue_files"][i])), "None for " + str(i)

    # Outputs
    aux_info = {"night_names": [], "red_files": [], "blue_files": [], "obs_standard_names": [],
                "blue_lambs": blue_lambs, "red_lambs": red_lambs}
    for key in header_keys:
        aux_info[key] = []
    stan_data = {"obs_nights": [], "obs_airmasses": [], "n_night": 0, "uncertainty_on_fundamental": settings["uncertainty_on_fundamental"]}

    
    
    are_calib_targets = array([settings["calibrate_these_targets"].count(item) for item in possible_inputs["targets"]])

    for night in tqdm.tqdm(sort(list(set(list(possible_inputs["nights"]))))):

        non_calib_inds = where((possible_inputs["nights"] == night)*(1 - are_calib_targets))


        this_night_red = possible_inputs["red_files"][non_calib_inds] # For counting purposes only
        this_night_blue = possible_inputs["blue_files"][non_calib_inds]

        this_night_red = [item for item in this_night_red if not isNone(item)]
        this_night_blue = [item for item in this_night_blue if not isNone(item)]

        if len(non_calib_inds[0]) > 0:
            dairmass = max(possible_inputs["airmasses"][non_calib_inds]) - min(possible_inputs["airmasses"][non_calib_inds])
        else:
            dairmass = 0
        is_this_a_good_night = [len(this_night_red) >= settings["min_obs_per_night"], len(this_night_blue) >= settings["min_obs_per_night"], dairmass >= settings["min_airmass_range"]]

        if all(is_this_a_good_night):
            print("Found useful night ", night)
            aux_info["night_names"].append(night)

            inds = where(possible_inputs["nights"] == night)

            for ind in inds[0]:
                aux_info["obs_standard_names"].append(possible_inputs["targets"][ind])
                stan_data["obs_airmasses"].append(possible_inputs["airmasses"][ind])
                stan_data["obs_nights"].append(stan_data["n_night"])
                for key in header_keys:
                    aux_info[key].append(possible_inputs[key][ind])

                aux_info["blue_files"].append(possible_inputs["blue_files"][ind])
                aux_info["red_files"].append(possible_inputs["red_files"][ind])

            stan_data["n_night"] += 1
        else:
            print("Not enough data for night ", night, possible_inputs["red_files"][non_calib_inds], possible_inputs["blue_files"][non_calib_inds], len(this_night_red), len(this_night_blue), dairmass, is_this_a_good_night)

    for key in header_keys:
        assert len(aux_info[key]) == len(stan_data["obs_airmasses"])


    aux_info["observer_names"] = list(unique(aux_info["OBSERVER"]))
    aux_info["OBSERVERIND"] = array([aux_info["observer_names"].index(item) for item in aux_info["OBSERVER"]])
    
    
    print("Ready to read:")
    for i in range(len(aux_info["red_files"])):
        print(aux_info["blue_files"][i], aux_info["red_files"][i], stan_data["obs_nights"][i], stan_data["obs_airmasses"][i], aux_info["obs_standard_names"][i])
        
    


    return aux_info, stan_data, header_keys
    
    
def read_data():
    settings = read_params("paramfile.txt", single_vals = ["uncertainty_floor", "SNIFS_in_counts", "uncertainty_on_fundamental",
                                                           "bad_list_file", "start_from_samples", "input_files", "blue_name", "red_name", "run_mcmc", "robust_gray",
                                                           "fix_XY", "minimum_SNR", "minimum_quadSNR", "cuts_to_apply", "airmass_key", "min_obs_per_night",
                                                           "min_airmass_range", "max_centroid", "BD+17_bin_count", "fund_standard_prefix", "standard_prefix"],
                           list_vals = ["use_only_these_stars", "exclude_these_stars", "fund_standard_list", "fund_standard_suffix", "calibrate_these_targets"])

    if "blue_name" not in settings:
        settings["blue_name"] = "_4_038_100_"
        settings["red_name"] = "_2_038_100_"
    if "run_mcmc" not in settings:
        settings["run_mcmc"] = True
    if "bad_list_file" not in settings:
        settings["bad_list_file"] = None
    if settings["calibrate_these_targets"] == [None]:
        settings["calibrate_these_targets"] = []


    settings["fund_standard_list"] = settings["fund_standard_list"] + settings["calibrate_these_targets"]
    assert len(unique(settings["fund_standard_list"])) == len(settings["fund_standard_list"])


    aux_info, stan_data, header_keys = select_nights_and_files(settings)
    

    stan_data["lambs"] = concatenate((aux_info["blue_lambs"], aux_info["red_lambs"]))
    stan_data["n_lamb"] = len(stan_data["lambs"])

    
    # This is the place to add BD+17 epochs
    if settings.get("BD+17_bin_count", 0) > 0:
        BD17_count = 0.
        
        for i in range(len(aux_info["obs_standard_names"])):
            if aux_info["obs_standard_names"][i] == "BD+174708":
                aux_info["obs_standard_names"][i] = "BD+174708_%03i" % int(floor(BD17_count/settings["BD+17_bin_count"]))
                BD17_count += 1.


    print(aux_info["obs_standard_names"])
    aux_info["standard_names"] = list(unique(list(aux_info["obs_standard_names"])))
    stan_data["n_standard"] = len(aux_info["standard_names"])
    stan_data["n_fundstandard"] = len(settings["fund_standard_list"])
    

    stan_data["obs_fundstandard"] = []
    stan_data["fund_stand_inds"] = []

    if "robust_gray" in settings:
        stan_data["robust_gray"] = settings["robust_gray"]
    else:
        stan_data["robust_gray"] = 1
                

    for fund_standard in settings["fund_standard_list"]:
        print("Reading ", fund_standard)
        found_fund = 0
        for suff in settings["fund_standard_suffix"]:
            if glob.glob(settings["fund_standard_prefix"] + "/" + fund_standard + suff) != []:
                if suff.count("fits"):
                    flux = read_file(settings["fund_standard_prefix"] + "/" + fund_standard + suff, ["WAVELENGTH", "FLUX"], stan_data["lambs"], norm =1.e15) # Absolute calibration of a star
                else:
                    flux = read_file(settings["fund_standard_prefix"] + "/" + fund_standard + suff, [0, 1], stan_data["lambs"], norm =1.e15) # Absolute calibration of a star
                found_fund = 1
        assert found_fund, fund_standard + " missing file"

        #bad_flux_inds = where((flux == 0) + (isnan(flux)))
        #good_flux_inds = where((flux != 0)*(1 - isnan(flux)))
        #flux[bad_flux_inds] = median(flux[good_flux_inds])
        aux_info[fund_standard] = flux

        if settings["calibrate_these_targets"].count(fund_standard):
            print(fund_standard, "is to be calibrated. Substituting ones.")
            stan_data["obs_fundstandard"].append(ones(len(stan_data["lambs"]), dtype=float64))
        else:
            print("Appending ", fund_standard)
            stan_data["obs_fundstandard"].append(flux)

    stan_data = get_ES_XCYC_of_lamb(stan_data, aux_info)
    stan_data = get_dxdy_of_lamb(stan_data, aux_info)

    for key in ["ES_XC", "ES_YC"]:
        save_img(stan_data[key], key + ".fits")

    stan_data["fund_stand_inds"] = [aux_info["standard_names"].index(item) for item in settings["fund_standard_list"]]
    stan_data["obs_standards"] = [aux_info["standard_names"].index(item) for item in aux_info["obs_standard_names"]]

    # Now read atmosphere components


    stan_data["rayleigh_template"] = read_file("../atmosphere/atmosphericExtinction.txt", [0, 3], wavelengths = stan_data["lambs"])
    stan_data["o3_template"] = read_file("../atmosphere/atmosphericExtinction.txt", [0, 4], wavelengths = stan_data["lambs"])
    stan_data["h2o_template"] = read_file("../atmosphere/h2os.txt", [0, 1], wavelengths = stan_data["lambs"])
    stan_data["h2o_power"] = read_file("../atmosphere/h2os.txt", [0, 2], wavelengths = stan_data["lambs"])
    stan_data["o2_template"] = read_file("../atmosphere/nonh2o.txt", [0, 1], wavelengths = stan_data["lambs"])
    stan_data["o2_power"] = read_file("../atmosphere/nonh2o.txt", [0, 2], wavelengths = stan_data["lambs"])
    aux_info["C12_atm"] = read_file("../atmosphere/atmosphericExtinction.txt", [0, 1], wavelengths = stan_data["lambs"])
   

    print("Reading in spectra...")

    stan_data["obs_fluxes"] = []
    stan_data["obs_gray_errs"] = []
    stan_data["scaled_HAs"] = []
    stan_data["good_observations"] = []
    weights = []

    obs_count = 0
    for blue_file, red_file, standard_name, HA in tqdm.tqdm(list(zip(aux_info["blue_files"], aux_info["red_files"], aux_info["obs_standard_names"], aux_info["HA"]))):
        print("Reading ", obs_count, blue_file, red_file, HA)
        #snf_fits(the_file2, the_file4, SNIFS_in_counts, nlamb)
        flux, weight = read_snf_fits(the_file2 = red_file, the_file4 = blue_file, nlamb = stan_data["n_lamb"], settings = settings, blue_lambs = aux_info["blue_lambs"], red_lambs = aux_info["red_lambs"])

        stan_data["obs_fluxes"].append(flux)
        weights.append(weight/(1. + weight*(flux*settings["uncertainty_floor"])**2.)
                                   )
        stan_data["obs_gray_errs"].append(0.02 + 0.01*(standard_name[:2] == "HR") + 0.01*(standard_name[:2] == "HD"))

        stan_data["scaled_HAs"].append(str_to_HA(HA)/90.)

        if settings["calibrate_these_targets"].count(standard_name):
            stan_data["good_observations"].append(0)
        else:
            stan_data["good_observations"].append(1)


        obs_count += 1

    stan_data["good_observations"] = array(stan_data["good_observations"])

    print("Total Observations", len(stan_data["good_observations"]))
    print("Total (Minus Calibration)", sum(stan_data["good_observations"]))



    for key in tqdm.tqdm(header_keys):
        if ["HA", "OBSERVER"].count(key) == 0:
            new_key = key + "_wrt_mid"
            aux_info[new_key] = []
            print(key)
            
            for i in range(len(stan_data["obs_nights"])):
                night_inds = where(
                    (array(stan_data["obs_nights"]) == stan_data["obs_nights"][i])*
                    (1 - equal(array(aux_info[key]), None))
                    )
                print("night_inds", night_inds)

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



    # Set settings



    stan_data["obs_errs"] = 1./sqrt(array(weights))

    stan_data["n_obs"] = len(stan_data["obs_fluxes"])
    stan_data["n_lamb_second"] = 100
    print("HACK!!!!"*100)


    print("Reading initial standards...")
    aux_info["initial_standards"] = {}
    stan_data["mean_first_order"] = []

    for standard in tqdm.tqdm(aux_info["standard_names"]):
        if (settings.get("BD+17_bin_count", 0) > 0) and standard.count("BD+174708"):
            read_standard = standard.split("_")[0]
        else:
            read_standard = standard

        try:
            print("Reading initial standard ", standard, read_standard)
            std_flux = read_file(settings["standard_prefix"] + "/" + read_standard + ".fits", ["WAVELENGTH", "FLUX"], stan_data["lambs"], norm =1.e15)
        except:
            try:
                print("Something went wrong! Trying ascii file! ", standard, read_standard)
                std_flux = read_file(settings["standard_prefix"] + "/" + read_standard + ".ascii", [0,1], stan_data["lambs"], norm =1.e15)
            except:
                print("Something went wrong! Trying txt file! ", standard, read_standard)
                std_flux = read_file(settings["standard_prefix"] + "/" + read_standard + ".txt", [0,1], stan_data["lambs"], norm =1.e15)

                
        good_inds = where(std_flux > 0)
        bad_inds = where(std_flux == 0)
        std_flux[bad_inds] = std_flux[good_inds].min()

        if settings["calibrate_these_targets"].count(standard) == 0:
            aux_info["initial_standards"][standard] = std_flux
            inds = where((stan_data["lambs"] > 5000)*(stan_data["lambs"] < 5100))
            stan_data["mean_first_order"].append(mean(std_flux[inds]))
        else:
            stan_data["mean_first_order"].append(1.0)


    f = pyfits.open("../atmosphere/calibration_basis.fits")
    stan_data["calib_coeff_matrix"] = transpose(f[0].data)
    f.close()
    stan_data["n_calibcoeff"] = len(stan_data["calib_coeff_matrix"][0])
 

    return stan_data, settings, aux_info




def model_fn(parsed, the_data, settings):
    models = []
    

    for k in range(the_data["n_obs"]):
        std_estimate = parsed["est_standards"][0][  the_data["obs_standards"][k]   ]
        airmass = the_data["obs_airmasses"][k]
        this_night = the_data["obs_nights"][k]
        
        calib = parsed["est_calibs"][0][this_night]
        ps4 = parsed["est_tau4000"][0][this_night]
        psP = parsed["est_p"][0][this_night]
        O3 = parsed["est_o3"][0][this_night]
        O2 = parsed["est_o2"][0][this_night]
        H2O = parsed["est_h2o"][0][this_night]
        rayl = parsed["est_ray"][0]

        power_law = ps4*(the_data["lambs"]/4000.)**psP

        this_model = std_estimate*10.**(-0.4*(calib
            + parsed["est_grays"][0][k]
            + airmass*the_data["rayleigh_template"]*rayl
            + airmass*O3*the_data["o3_template"]
            + airmass*power_law
            + O2*the_data["o2_template"]*airmass**0.6
            + H2O*the_data["h2o_template"]*airmass**0.6
            
            ))

        models.append(this_model)
    return array(models)


def read_from_samples(sample_file, line_indices = [-7]):
    f = open(sample_file)
    lines = f.read().split('\n')
    f.close()


    headings = []
    dimensions = {}

    ind = 0
    while headings == []:
        line = lines[ind]
        ind += 1
        parsed = line.split(",")
        
        if len(parsed) > 10:
            for item in parsed[6:]:
                base_var = item.split(".")[0]
                
                if item.count("."):
                    item_pos = array([int(pos) for pos in item.split(".")[1:]])
                else:
                    item_pos = 1
                    

                if (base_var in dimensions) == False:
                    dimensions[base_var] = item_pos
                else:
                    dimensions[base_var] = maximum(dimensions[base_var], item_pos)

                headings.append(item)

    samples = {}
    for key in dimensions:
        try:
            this_dim = concatenate(([len(line_indices)], dimensions[key]))
        except:
            this_dim = [len(line_indices), 1]
        print("key, this_dim ", key, this_dim)
        samples[key] = zeros(this_dim, dtype=float64)
        print("key, shape ", key, samples[key].shape)


    for i in range(len(line_indices)):
        parsed = lines[line_indices[i]].split(",")

        for item, heading in zip(parsed[6:], headings):
            if heading.count("."):
                item_pos = tuple([i] + [int(pos)-1 for pos in heading.split(".")[1:]])
            else:
                item_pos = (i, 1-1)
            
            samples[heading.split(".")[0]][item_pos] = float(item)

    return samples


def standards_to_txt(sample_file, stan_data, aux_info, line_indices = [-7]):
    samples = read_from_samples(sample_file, line_indices)

    import subprocess
    subprocess.getoutput("rm -fr standards_txt")
    subprocess.getoutput("mkdir standards_txt")

    for i in range(stan_data["n_standard"]):
        stand = aux_info["standard_names"][i]
        mean_stand = samples["est_standards"][:,i,:]
        print(mean_stand.shape)
        mean_stand = mean(mean_stand, axis = 0)
        print(mean_stand.shape)
        writecol("standards_txt/%s.txt" % stand, [stan_data["lambs"], mean_stand])

        



def refractiveIndex(lbda, P=617., T=2., RH=0):
    """Compute refractive index at vacuum wavelength *lbda* [Ang] for
    pressure *P* [mbar], temperature *T* [C] and relative humidity
    *RH* [%] according to (modified) Edln Calculation of the Index of
    Refraction from NIST 'Refractive Index of Air Calculator'.  CO2
    concentration is fixed to 450 A micro mol/mol.

    Note that *Mauna-Loa* CO2 concentration rises steadily from 370 to
    390 ppm between 2000 and 2010.

    Source: http://emtoolbox.nist.gov/Wavelength/Documentation.asp
    """

    A = 8342.54
    B = 2406147.
    C = 15998.
    D = 96095.43
    E = 0.601
    F = 0.00972
    G = 0.003661

    iml2 = (lbda * 1e-4)**-2              # 1/(lambda in microns)**2
    nsm1e2 = 1e-6 * (A + B / (130. - iml2) + C / (38.9 - iml2))  # (ns - 1)*1e2
    # P in mbar = 1e2 Pa
    X = (1. + 1e-6 * (E - F * T) * P) / (1. + G * T)
    n = 1. + P * nsm1e2 * X / D             # ref. index corrected for P,T

    if RH:                              # Humidity correction
        pv = RH / 100. * saturationVaporPressure(T)  # [Pa]
        n -= 1e-10 * (292.75 / (T + 273.15)) * (3.7345 - 0.0401 * iml2) * pv

    return n

def get_xy_lambda(lamb, zenith_angle, parallactic_angle, x0, y0, lref = 5000., spaxnotarcsec = 1):
    RAD2ARC = 206264.80624709636
    deg_to_rad = 180./pi
    
    get_scale = RAD2ARC * (refractiveIndex(lamb)**-2. -  refractiveIndex(lref)**-2.) * 0.5
    
    if spaxnotarcsec:
        get_scale /= 0.43

    dz = tan(zenith_angle/deg_to_rad) * get_scale
    x = x0 + dz * sin(parallactic_angle/deg_to_rad)
    y = y0 - dz * cos(parallactic_angle/deg_to_rad)

    return x, y

def get_xy_lambda_hack(lamb, zenith_angle, parallactic_angle, x0, y0, lref = 5000., spaxnotarcsec = 1, options = None):
    RAD2ARC = 206264.80624709636
    deg_to_rad = 180./pi

    get_scale = RAD2ARC * (refractiveIndex(lamb)**-2. -  refractiveIndex(lref)**-2.) * 0.5

    if spaxnotarcsec:
        get_scale /= 0.43

    dz = tan(zenith_angle/deg_to_rad) * get_scale

    assert all([(item == -1 or item == 1) for item in options])
    if options[0] == 1:
        x = x0 + options[1] * dz * sin(parallactic_angle/deg_to_rad)
        y = y0 + options[2] * dz * cos(parallactic_angle/deg_to_rad)
    else:
        x = x0 + options[1] * dz * cos(parallactic_angle/deg_to_rad)
        y = y0 + options[2] * dz * sin(parallactic_angle/deg_to_rad)

    return x, y

def get_ES_XCYC_of_lamb(stan_data, aux_info):
    stan_data["ES_XC"] = []
    stan_data["ES_YC"] = []

    for i in tqdm.trange(len(aux_info["ALTITUDE"])):
        stan_data["ES_XC"].append([])
        stan_data["ES_YC"].append([])

        for ind in range(len(stan_data["lambs"])):
    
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

            stan_data["ES_XC"][-1].append(lambx/4.)
            stan_data["ES_YC"][-1].append(lamby/4.)

    stan_data["ES_XC"] = array(stan_data["ES_XC"])
    stan_data["ES_YC"] = array(stan_data["ES_YC"])

    return stan_data

def get_dxdy_of_lamb(stan_data, aux_info):
    try:
        (x1d, y1d, pltz) = pickle.load(open("../blue_dx.pickle", 'rb'))
    except:
        (x1d, y1d, pltz) = pickle.load(open("../blue_dx.pickle", 'rb'), encoding = 'latin1')

    ifndxdy_blue = RectBivariateSpline(x1d, y1d, pltz, kx = 1, ky = 1)

    try:
        (x1d, y1d, pltz) = pickle.load(open("../red_dy.pickle", 'rb'))
    except:
        (x1d, y1d, pltz) = pickle.load(open("../red_dy.pickle", 'rb'), encoding = 'latin1')

    ifndxdy_red = RectBivariateSpline(x1d, y1d, pltz, kx = 1, ky = 1)


    stan_data["obs_dxdy"] = []

    tmpxs = []
    tmpys = []
    for i in tqdm.trange(len(aux_info["ALTITUDE"])):
        tmpx = cos(aux_info["ALTITUDE"][i]/57.2957795)*cos(aux_info["AZIMUTH"][i]/57.2957795)
        tmpy = cos(aux_info["ALTITUDE"][i]/57.2957795)*sin(aux_info["AZIMUTH"][i]/57.2957795)
        
        this_dxdy = []
        for ind in range(len(stan_data["lambs"])):
            if ind < len(aux_info["blue_lambs"]):
                this_dxdy.append(float(ifndxdy_blue(tmpx, tmpy)))
            else:
                this_dxdy.append(float(ifndxdy_red(tmpx, tmpy)))

        stan_data["obs_dxdy"].append(this_dxdy)
        
    stan_data["obs_dxdy"] = array(stan_data["obs_dxdy"])
    stan_data["obs_dxdy"] -= median(stan_data["obs_dxdy"], axis = 0)
    
    save_img(stan_data["obs_dxdy"], "obs_dxdy.fits")
    return stan_data


def vac_to_air(wave):
    s = 1e4/wave

    # Ciddor - from APOGEE docs
    #return wave/(1 + 5.792105e-2/(238.0185 - s**2) + 1.67917e-03/(57.362 - s**2))
    # Birch and Downs (1994, Metrologia, 31, 315)
    return  wave/(1 + 0.0000834254 + 0.02406147 / (130 - s**2) + 0.00015998 / (38.9 - s**2))


def new_buton13(Rayleigh_norm, ozone_norm, aerosol_norm):
    [B13_Wavelength, B13_k_Total, B13_k_Rayleigh, B13_k_Ozone, B13_k_Aerosol] = readcol("../atmosphere/new_MK_extinction/buton13.dat", 'fffff')
    [O14_Wavelength, O14_k] = readcol("../atmosphere/new_MK_extinction/Ozone_SerdyuchenkoGorshelevVersionJuly2013_223k.dat", 'ff')
    O14_Wavelength = vac_to_air(O14_Wavelength)
    
    new_ozone = interp1d(O14_Wavelength, O14_k, kind = 'linear')(B13_Wavelength)

    new_ext = B13_k_Rayleigh*Rayleigh_norm + B13_k_Aerosol*aerosol_norm + new_ozone*ozone_norm

    return B13_Wavelength, new_ext
