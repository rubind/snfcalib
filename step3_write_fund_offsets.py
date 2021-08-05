import glob
import pickle
import numpy as np
import subprocess
import tqdm
from matplotlib import use
use("PDF")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import sys
import multiprocessing as mp
from FileRead import writecol


def get_NMAD(vals):
    return 1.4826*np.median(np.abs(vals - np.median(vals, axis = 0)), axis = 0)

def read_data_for_pickle(sfl):
    print(sfl)
    ifl = "stan_data_ind=" + sfl.split("_")[2] + ".pickle"
    print(ifl)
    ind = int(sfl.split("_")[2])
    wave = float(sfl.replace("_A", "")[-12:-4])


    #stan_data = pickle.load(open(ifl, 'rb'))
    try:
        fit_params = pickle.load(open(sfl, 'rb'), encoding="bytes")
    except:
        print("Couldn't load ", sfl)
        fit_params = pickle.load(open(sfl, 'rb'))
        print("Now it worked")

    return np.concatenate(([wave], np.median(fit_params["inter_fund_offsets"], axis = 0)))


print("Recommend running this on a node with at least 12 cores")

pool = mp.Pool(processes = 6)

(orig_stan_data, settings, aux_info) = pickle.load(open("save.pickle", 'rb'), encoding="bytes")

for key in aux_info:
    print("aux_info", key)

for key in orig_stan_data:
    print("stan_data", key)


   
fund_offsets = pool.map(read_data_for_pickle, np.sort(glob.glob("pickle_files/*")))
fund_offsets = np.array(fund_offsets)

print(fund_offsets.shape)
print(len(orig_stan_data["fund_stand_inds"]))

assert len(orig_stan_data["fund_stand_inds"]) == len(fund_offsets[0]) - 1

subprocess.getoutput("rm -fr fund_offsets")
subprocess.getoutput("mkdir fund_offsets")

print("settings fund_standard_list", settings["fund_standard_list"])

for i in range(len(fund_offsets[0]) - 1):
    star_name = aux_info["standard_names"][orig_stan_data["fund_stand_inds"][i]]

    if list(settings["fund_standard_list"]).count(star_name) == 1 and list(settings["calibrate_these_targets"]).count(star_name) == 0:
        writecol("fund_offsets/" + star_name + "_offset.txt", [fund_offsets[:,0], fund_offsets[:,i+1]])
