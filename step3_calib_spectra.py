import glob
import pickle
import numpy as np
import subprocess
import tqdm
from FileRead import readcol, writecol
import sys
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

for this_dr in sys.argv[1:]:

    subprocess.getoutput("rm -fr " + this_dr + "/calibrated_spectra")
    subprocess.getoutput("mkdir " + this_dr + "/calibrated_spectra")
    
    wavelengths = []
    spectra = []
    dspectra = []
    
    (orig_stan_data, settings, aux_info) = pickle.load(open(this_dr + "/save.pickle", 'rb'))
    
    for key in aux_info:
        print("aux_info", key)
        

    for pfl in tqdm.tqdm(np.sort(glob.glob(this_dr + "/pickle_files/*"))):
        targets = []
        fl_names = []
        dates = []
        
        fit_params = pickle.load(open(pfl, 'rb'))  # pickle_files/pickle_0840_wv=5276.930.txt
        ind = int(pfl.split("_wv=")[0].split("_")[-1])
        stan_data = pickle.load(open(this_dr + "/stan_data_ind=%04i.pickle" % ind, 'rb'))
        
        wavelengths.append(orig_stan_data["lambs"][ind])
        assert len(aux_info["obs_standard_names"]) == len(fit_params["the_model"][0])
        
        the_model = np.median(fit_params["the_model"], axis = 0)
        if stan_data["log_not_linear_flux"]:
            the_model = 10.**(-0.4*the_model)
        
        spectra.append([])
        dspectra.append([])

        for i in range(len(aux_info["red_files"])):
            if settings["calibrate_these_targets"].count(aux_info["obs_standard_names"][i]):
                spectra[-1].append(orig_stan_data["obs_fluxes"][i][ind]/the_model[i])
                dspectra[-1].append(orig_stan_data["obs_errs"][i][ind]/the_model[i])
                targets.append(aux_info["obs_standard_names"][i])
                dates.append(aux_info["JD"][i])
                if aux_info["red_files"][i] == "None" or aux_info["red_files"][i] == None:
                    fl_names.append(aux_info["blue_files"][i].split("/")[-1].split(".")[0])
                else:
                    fl_names.append(aux_info["red_files"][i].split("/")[-1].split(".")[0])

    spectra = np.transpose(np.array(spectra))
    dspectra = np.transpose(np.array(dspectra))
    
    print(spectra.shape)
    print(len(targets))
    
    assert len(spectra) == len(targets)
    assert len(spectra) == len(dates)


        
    for i in range(len(spectra)):
        writecol(this_dr + "/calibrated_spectra/" + targets[i] + ":" + fl_names[i] + ".txt", [wavelengths, spectra[i], dspectra[i]])
        f = open(this_dr + "/calibrated_spectra/" + targets[i] + ":" + fl_names[i] + ".txt", 'r')
        lines = f.read()
        f.close()
        
        lines = "#date " + str(dates[i]) + '\n' + lines
        
        f = open(this_dr + "/calibrated_spectra/" + targets[i] + ":" + fl_names[i] + ".txt", 'w')
        f.write(lines)
        f.close()

    pdf = PdfPages(this_dr + "/calibrated_spectra/all_spectra.pdf")
    
    for targ in np.unique(targets):
        plt.figure(figsize = (12, 8))
        
        for fl in glob.glob(this_dr + "/calibrated_spectra/" + targ + ":*txt"):
            [x, y, sigy] = readcol(fl, 'fff')
            
            plt.fill_between(x, y-sigy, y+sigy, alpha = 0.25)
        plt.title(targ)
        
        pdf.savefig()
        plt.close()
    pdf.close()
