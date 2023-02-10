import numpy as np
import pickle
from astropy.io import fits
import tqdm
from calib_functions import glob_most_recent
import glob
import subprocess


def get_mag_bins(fl):
    f = fits.open(fl)
    flux = f[0].data*1.
    errs = np.sqrt(f[1].data)

    crval = f[0].header["CRVAL1"]
    cdelt = f[0].header["CDELT1"]
    lambs = crval + cdelt*np.arange(float(len(f[0].data)))
    airmass = f[0].header["AIRMASS"]
    exptime = f[0].header["EFFTIME"]


    f.close()


    flux_sums = []
    flux_sum_uncs = []
    
    if lambs.min() < 4000:
        for filt in filts[:2]:
            inds = np.where((lambs >= filt[0])*(lambs <= filt[1]))
            flux_sums.append(flux[inds].sum())
            flux_sum_uncs.append(np.sqrt(np.dot(errs[inds], errs[inds])))
    else:
        for filt in filts[2:]:
            inds = np.where((lambs >= filt[0])*(lambs <= filt[1]))
            len_inds = float(len(inds[0]))
            assert len_inds > 100

            flux_sums.append(flux[inds].sum()/len_inds)
            flux_sum_uncs.append(np.sqrt(np.dot(errs[inds], errs[inds])) / len_inds)

    flux_sums = np.array(flux_sums)/1000.
    flux_sum_uncs = np.array(flux_sum_uncs)/1000.

    return dict(flux_sums = flux_sums, flux_sum_uncs = flux_sum_uncs, airmass = airmass, exptime = exptime)


filts = [[3300,4102],
         [4102,5100],
         [5200,6289],
         [6289,7607],
         [7607,9200]]

standards_list = glob.glob("standards_txt_R22/*")
standards_list = [item.split("/")[-1].split(".txt")[0] for item in standards_list]
print("standards_list", standards_list)


for fl in tqdm.tqdm(glob_most_recent("/home/scpdata08/snfactory/snf-0303/sps/snovae/SRBregister/Prod/03-03/??/???/*_038_100_*fits")):
    f = fits.open(fl)
    OBJECT = f[0].header["OBJECT"]
    f.close()

    print("OBJECT", OBJECT)

    if standards_list.count(OBJECT):
        just_fl = fl.split("/")[-1]

        mag_bins = get_mag_bins(fl)
        if len(mag_bins) == 2:
            mag_names = "UB"
        else:
            mag_names = "VRI"
            
        # MFR_phot/10/209/10_209_060_003_1_124_000_03-00_000.pickle

        for i in range(len(mag_bins["flux_sums"])):
            all_data = dict(objects = [OBJECT], nights = [just_fl[:6]], xs = [np.random.random()*0.1], ys = [np.random.random()*0.1],
                            all_airmasses = [mag_bins["airmass"]],
                            fluxes = [mag_bins["flux_sums"][i]], dfluxes = [mag_bins["flux_sum_uncs"][i]], exptimes = [mag_bins["exptime"]])
            
            print("all_data", all_data)

            wd = "MFR_phot/" + "/".join(just_fl.split("_")[:2]) + "/"
            subprocess.getoutput("mkdir -p " + wd)
            
            print(wd)

            new_code = "_1_12" + mag_names[i] + "_000_"
            newpfl = just_fl.replace("_2_038_100_", new_code).replace("_4_038_100_", new_code).split(".")[0] + ".pickle"
            print("newpfl", newpfl)

            pickle.dump(all_data, open(wd + newpfl, 'wb'))
