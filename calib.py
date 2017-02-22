# David Rubin
# iteration variables: i for night, j for lamb, k for spectra

from numpy import *
import pystan
from matplotlib import use
use("PDF")
import matplotlib.pyplot as plt
import time
import calib_functions
from os import getcwd
import cPickle as pickle

def initfn():

    if the_file == None:

        print "Estimating calibration..."
        
        J = stan_data["calib_coeff_matrix"]
        JtJinv = linalg.inv(dot(transpose(J), J))

        calibs = []
        for i in range(len(stan_data["obs_fluxes"])):            
            yvect = stan_data["obs_fluxes"][i]*10**(0.4*aux_info["C12_atm"])/aux_info["initial_standards"][aux_info["obs_standard_names"][i]]
            calibs.append(dot(JtJinv, dot(transpose(J), yvect)))
            plt.subplot(2,1,1)
            plt.plot(calibs[-1])
            plt.subplot(2,1,2)
            plt.plot(calibs[-1])
            plt.yscale('log')
        try:
            plt.savefig("init_calibs.pdf")
            plt.close()
        except:
            print "Couldn't save figure!"
            plt.close()
            
        calibs = array(calibs)
        print "calibs.shape ", calibs.shape
        calibs[where(isnan(calibs) + isinf(calibs))] = 0.

        
        calib_by_night = []
        for i in range(stan_data["n_night"]):
            inds = where(array(stan_data["obs_nights"]) == i)
            calib_by_night.append(median(calibs[inds], axis = 0))

        init_standards = []
        for i in range(stan_data["n_standard"]):
            if stan_data["fund_stand_inds"].count(i) == 0:
                init_standards.append(aux_info["initial_standards"][aux_info["standard_names"][i]])
        init_standards = array(init_standards)
        print "init_standards.shape ", init_standards.shape


        init = {
            "est_grays": random.normal(size = stan_data["n_obs"])*0.02,
            "est_h2o": ones(stan_data["n_night"]*1.)*0.6,
            "est_o2": ones(stan_data["n_night"]*1.)*0.6,
            "est_o3": ones(stan_data["n_night"]*1.),
            "est_tau4000": ones(stan_data["n_night"]*1.)*0.1 + random.random(size = stan_data["n_night"])*0.01,
            "est_p": ones(stan_data["n_night"]*1.)*-1.,
            "est_ray":  1.,
            "sec_order_frac": random.normal(size = stan_data["n_lamb_second"])*0.01,
            
            "est_standards_par": init_standards,
            "est_calibs": array(calib_by_night),
            "est_nu": random.random() + 2.,
            "HA_pars": [0.,0.,0.],
        }
        
        for i in range(len(init["est_standards_par"])):
            if any(isinf(init["est_standards_par"][i]) + isnan(init["est_standards_par"][i])):
                print init["est_standards_par"].shape
                print init["est_standards_par"][i].shape
                
                print init["est_standards_par"][i]
                inds = where(isinf(init["est_standards_par"][i]) + isnan(init["est_standards_par"][i]))
                inds_good = where(1 - isinf(init["est_standards_par"][i]) - isnan(init["est_standards_par"][i]))
                init["est_standards_par"][i][inds] = max(init["est_standards_par"][i][inds_good])
                print init["est_standards_par"][i]


        for key in init:
            assert not any(isnan(init[key])), "NaN found in key " + key
            assert not any(isinf(init[key])), "inf found in key " + key

    else:
        f = open(the_file)
        lines = f.read().split('\n')
        f.close()

        headings = None
        for line in lines:
            if len(line.split(",")) > 1000:
                if headings == None:
                    headings = line.split(",")
                else:
                    parsed = line.split(",")
        
        init = {
            "est_grays": zeros(settings["n_spectra"], dtype=float64),
            "est_h2o": zeros(settings["n_night"], dtype=float64),
            "est_o2": zeros(settings["n_night"], dtype=float64),
            "est_o3": zeros(settings["n_night"], dtype=float64),
            "est_tau4000": zeros(settings["n_night"], dtype=float64),
            "est_p": zeros(settings["n_night"], dtype=float64),
            
            "est_standards": zeros([len(settings["standard_names"]), settings["n_lamb"]], dtype=float64),
            "est_nu": random.random() + 2.
        }

        for i in range(len(parsed)):
            subparsed = headings[i].split(".")
            if init.has_key(subparsed[0]):
                try:
                    init[subparsed[0]][tuple([int(item) - 1 for item in subparsed[1:]])] = float(parsed[i])
                except:
                    print "Failed to index ", headings[i], init[subparsed[0]].shape
                    sys.exit(1)
    return init
            

the_file = None
stan_data, settings, aux_info = calib_functions.read_data()

pickle.dump( (stan_data, settings, aux_info), open( "save.pickle", "wb" ) )


if settings["run_mcmc"]:
    pystan.stan(file="../stan_code.txt", data=stan_data,
                iter=4000, chains=2, n_jobs = 2, sample_file = getcwd() + "/calib_samples.dat",
                init = initfn, refresh = 1)

else:
    m = pystan.StanModel(file="../stan_code.txt")
    
    init = initfn()

    iter_count = 1
    
    assert stan_data["n_night"] > 1, "The following won't work with n_night = 1!"
    last_est_standards = init["est_standards_par"]*0


    while 1 - all(isclose(last_est_standards, init["est_standards_par"])):
        last_est_standards = init["est_standards_par"]
        fit = m.optimizing(data=stan_data,
                           #sample_file = getcwd() + "/calib_samples.dat",
                           init = init, verbose = True, iter = 5000, algorithm = "LBFGS")

        pickle.dump(fit, open("fit_output_iter=%03i.pickle" % iter_count, 'wb'))
        iter_count += 1
        init = fit
        
        print init["est_standards_par"]
