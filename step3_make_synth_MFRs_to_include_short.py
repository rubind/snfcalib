import numpy as np
import pickle
from astropy.io import fits
import tqdm
import matplotlib.pyplot as plt
from calib_functions import glob_most_recent
import glob
import subprocess
from FileRead import file_to_fn

def NMAD(vals):
    return 1.4826*np.median(np.abs(vals - np.median(vals)))

def load_fl(fl):
    f = fits.open(fl)
    flux = f[0].data/f[0].header["EFFTIME"]
    crval = f[0].header["CRVAL1"]
    cdelt = f[0].header["CDELT1"]
    lambs = crval + cdelt*np.arange(float(len(f[0].data)))
    obj = f[0].header["OBJECT"]
    f.close()

    return lambs, flux, obj
    

def get_mag_bins(fl, median_B_response, median_R_response):
    f = fits.open(fl)
    flux = f[0].data*1.
    errs = np.sqrt(f[1].data)
    obj = f[0].header["OBJECT"]

    crval = f[0].header["CRVAL1"]
    cdelt = f[0].header["CDELT1"]
    lambs = crval + cdelt*np.arange(float(len(f[0].data)))
    airmass = f[0].header["AIRMASS"]
    exptime = f[0].header["EFFTIME"]

    if exptime <= 0:
        print("Weird EFFTIME!", fl)

    f.close()

    flux /= standard_fns[obj](lambs)
    errs /= standard_fns[obj](lambs)

    flux_sums = []
    flux_sum_uncs = []
    
    if lambs.min() < 4000:
        flux *= median_B_response*lambs
        errs *= median_B_response*lambs

        for filt in filts[:2]:
            inds = np.where((lambs >= filt[0])*(lambs <= filt[1]))
            flux_sums.append(flux[inds].sum())
            flux_sum_uncs.append(np.sqrt(np.dot(errs[inds], errs[inds])))
    else:
        flux *= median_R_response*lambs
        errs *= median_R_response*lambs


        for filt in filts[2:]:
            inds = np.where((lambs >= filt[0])*(lambs <= filt[1]))
            flux_sums.append(flux[inds].sum())
            flux_sum_uncs.append(np.sqrt(np.dot(errs[inds], errs[inds])))


    flux_sums = np.array(flux_sums)/10000.
    flux_sum_uncs = np.array(flux_sum_uncs)/10000.

    return dict(flux_sums = flux_sums, flux_sum_uncs = flux_sum_uncs, airmass = airmass, exptime = exptime)


filts = [[3300,4102],
         [4102,5100],
         [5200,6289],
         [6289,7607],
         [7607,9200]]

filt_names = "UBVRI"

standards_list = glob.glob("standards_txt_R22/*")
standards_list = [item.split("/")[-1].split(".txt")[0] for item in standards_list]
print("standards_list", standards_list)

standard_fns = {}
for fl in glob.glob("standards_txt_R22/*"):
    standard_fns[fl.split("/")[-1].split(".txt")[0]] = file_to_fn(fl, kind = 'linear')

all_fls = glob_most_recent("/home/scpdata08/snfactory/snf-0303/sps/snovae/SRBregister/Prod/03-03/??/???/*_038_100_*fits")

all_B_channels = []
all_R_channels = []

for fl in tqdm.tqdm(all_fls):
    lambs, flux, obj = load_fl(fl)

    if standards_list.count(obj):
        if len(flux) < 1000:
            assert min(lambs) < 4000
            
            all_B_channels.append(standard_fns[obj](lambs) / flux)
        else:
            assert min(lambs) > 4000
            all_R_channels.append(standard_fns[obj](lambs) / flux)

all_B_channels = np.array(all_B_channels).T
all_R_channels = np.array(all_R_channels).T

median_B_response = np.median(all_B_channels, axis = 1) # Multiply ADU by this to get ergs/cm^2/A (or ADU/s to get ergs/cm^2/s/A)
median_R_response = np.median(all_R_channels, axis = 1)

print("all_B_channels", median_B_response)
print("all_R_channels", median_R_response)

print("all_B_channels", [NMAD(item) for item in all_B_channels])
print("all_R_channels", [NMAD(item) for item in all_R_channels])


plt.fill_between(np.arange(len(median_B_response)),
                 median_B_response - [NMAD(item) for item in all_B_channels],
                 median_B_response + [NMAD(item) for item in all_B_channels])

plt.fill_between(np.arange(len(median_R_response)),
                 median_R_response - [NMAD(item) for item in all_R_channels],
                 median_R_response + [NMAD(item) for item in all_R_channels])

plt.savefig("flux_per_ADU.pdf", bbox_inches = 'tight')
plt.close()


print("Removing old photometry!")
fls_to_remove = glob.glob("MFR_phot/*/*/*_12[UBVRI]_*")

for i in tqdm.trange(100):
    subprocess.getoutput("rm -f " + " ".join(fls_to_remove[i::100]))

fls_to_remove = glob.glob("MFR_phot/*/*/*_12[UBVRI]_*")
assert len(fls_to_remove) == 0


for fl in tqdm.tqdm(all_fls):
    f = fits.open(fl)
    OBJECT = f[0].header["OBJECT"]
    SNR = f[0].data/np.sqrt(f[1].data)
    
    f.close()

    print("OBJECT", OBJECT)

    if standards_list.count(OBJECT) and np.median(SNR) > 15:
        just_fl = fl.split("/")[-1]

        mag_bins = get_mag_bins(fl, median_B_response = median_B_response, median_R_response = median_R_response)

        if len(mag_bins["flux_sums"]) == 2:
            mag_names = "UB"
        else:
            mag_names = "VRI"
            
        # MFR_phot/10/209/10_209_060_003_1_124_000_03-00_000.pickle

        for i in range(len(mag_bins["flux_sums"])):
            if (mag_bins["flux_sum_uncs"][i] < mag_bins["flux_sums"][i]*0.05) and (mag_bins["flux_sum_uncs"][i] > 0) and (mag_bins["flux_sums"][i] > 0) and (mag_bins["exptime"] > 0.25):

                all_data = dict(objects = [OBJECT], nights = [just_fl[:6]], xs = [np.random.random()*0.1], ys = [np.random.random()*0.1],
                                airmasses = [mag_bins["airmass"]],
                                fluxes = [mag_bins["flux_sums"][i]],
                                dfluxes = [mag_bins["flux_sum_uncs"][i]], exptimes = [mag_bins["exptime"]])
            
                print("all_data", all_data)

                wd = "MFR_phot/" + "/".join(just_fl.split("_")[:2]) + "/"
                subprocess.getoutput("mkdir -p " + wd)
                
                print(wd)
                
                new_code = "_1_12" + mag_names[i] + "_000_"
                newpfl = just_fl.replace("_2_038_100_", new_code).replace("_4_038_100_", new_code).split(".")[0] + ".pickle"
                print("newpfl", newpfl)
                
                pickle.dump(all_data, open(wd + newpfl, 'wb'))
            else:
                print("Too noisy!", just_fl)
