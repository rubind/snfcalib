# David Rubin
# iteration variables: i for night, j for lamb, k for spectra

from copy import deepcopy
from numpy import *
import pystan
from matplotlib import use
use("PDF")
import matplotlib.pyplot as plt
import time
import calib_functions
from os import getcwd
import pickle as pickle
from DavidsNM import save_img
from FileRead import readcol

def get_stan_code(all_not_gray, gray_lim = 10):
    

    stan_code = """
data {
    int <lower=1> n_obs;
    int <lower=1> n_night;
    int <lower=1> n_lamb;
    int <lower=1> n_standard;
    int <lower=1> n_calibcoeff;

    int <lower=0> n_lamb_second;
    vector [n_standard] mean_first_order; 

    int <lower=1> n_fundstandard;
    int <lower=0> fund_stand_inds[n_fundstandard];
    int <lower=0> nonfund_stand_inds [n_standard - n_fundstandard];

    vector [n_lamb] h2o_template;
    vector [n_lamb] h2o_power;
    vector [n_lamb] o2_template; // Strictly speaking, there's more than O2 in this one.
    vector [n_lamb] o2_power;
    vector [n_lamb] o3_template;
    vector [n_lamb] rayleigh_template;

    vector [n_lamb] lambs;


    int <lower=0> obs_standards[n_obs];
    int <lower=0> obs_nights[n_obs];
    real <lower=0> obs_gray_errs[n_obs];
    real <lower=0> obs_airmasses[n_obs];
    real obs_exptime [n_obs];

    vector [n_lamb] obs_fluxes[n_obs];
    vector [n_lamb] obs_errs[n_obs];
    vector [n_lamb] obs_fundstandard[n_fundstandard];

    int robust_gray;
    matrix [n_lamb, n_calibcoeff] calib_coeff_matrix;
    real uncertainty_on_fundamental;

    vector [n_obs] scaled_HAs;
    vector [n_lamb] ES_XC [n_obs];
    vector [n_lamb] ES_YC [n_obs];

    int n_shutter;
    vector [n_shutter] shutter_HAs;
    vector [n_shutter] shutter_meas;

    int fit_for_flat; // 1-> yes


    """

    if all_not_gray:
        stan_code += """
vector [n_standard - n_fundstandard] est_standards_par_gray;
vector [n_night] est_calibs_gray;
"""
    else:
        stan_code += """
vector [n_lamb] est_standards_par [n_standard - n_fundstandard];
vector <lower = -0.1, upper = 5> [n_lamb_second] sec_order_frac;
vector [n_calibcoeff] est_calibs [n_night];
"""

    stan_code += """
}


transformed data {
    print ("n_standard", n_standard);
    print ("n_fundstandard", n_fundstandard);
    print ("nonfund_stand_inds ", nonfund_stand_inds);
    print ("fund_stand_inds ", fund_stand_inds);

    print ("fit_for_flat ", fit_for_flat);
}


parameters {

    real <lower = 0, upper = 1> est_h2o [n_night];
    real <lower = 0, upper = 1> est_o2 [n_night];
    real <lower = -1, upper = 2> est_o3 [n_night];
    real <lower = 0, upper = 1> est_tau4000 [n_night];
    real <lower=-4, upper=2> est_p [n_night];
    real < lower = 0, upper = 1.5> est_ray;
    

    vector [4] shutter_time;
    vector [n_lamb] XC_pars [5];
    """

    if all_not_gray:
        stan_code += """
vector [n_lamb] est_standards_par [n_standard - n_fundstandard];
vector <lower = -0.1, upper = 5> [n_lamb_second] sec_order_frac;
vector [n_calibcoeff] est_calibs [n_night];
"""
    else:
        stan_code += """
vector [n_standard - n_fundstandard] est_standards_par_gray;
vector [n_night] est_calibs_gray;
"""

    stan_code += """
    real <lower=1, upper = 10> est_nu;
    real <lower = -""" + str(gray_lim) + """, upper = """ + str(gray_lim) + """> est_grays [n_obs];    

}

transformed parameters {
    vector [n_lamb] the_model[n_obs];
    vector [n_lamb] the_second_model [n_obs];
    vector [n_lamb] flat_term;
    vector [n_lamb] est_standards [n_standard];
    vector [n_standard] est_standards_gray;
    real loglike;
    

    //    int <lower=0> n_lamb_second;
    //    vector [n_standard] mean_first_order;
    //	  vector <lower = -0.1, upper = 5> [n_lamb_second] sec_order_frac;
    //    vector [n_lamb] the_second_model;

    loglike <- 0;

    for (i in 1:n_standard - n_fundstandard) {
        est_standards[nonfund_stand_inds[i] + 1] <- est_standards_par[i];
        est_standards_gray[nonfund_stand_inds[i] + 1] <- est_standards_par_gray[i];
    }

    for (i in 1:n_fundstandard) {
        est_standards[fund_stand_inds[i] + 1] <- obs_fundstandard[i];
        est_standards_gray[fund_stand_inds[i] + 1] <- 0;
    }

    
    for (i in 1:n_obs) {
        
        for (j in 1:n_lamb) {
            if (j > n_lamb - n_lamb_second) {   // e.g., 10 - 4 => j > 6
                the_second_model[i][j] <- mean_first_order[obs_standards[i] + 1] * sec_order_frac[-n_lamb + n_lamb_second + j]; // e.g., -6 + j
            } else {  // e.g., j = 6 or less
                the_second_model[i][j] <- 0; 
            }
        }

        if (fit_for_flat == 1) {
            flat_term <- XC_pars[1] .* ES_XC[i] + XC_pars[2] .* ES_XC[i] .* ES_XC[i] +
                         XC_pars[3] .* ES_YC[i] + XC_pars[4] .* ES_YC[i] .* ES_YC[i] + 
                         XC_pars[5] .* ES_XC[i] .* ES_YC[i];
        } else {
            for (j in 1:n_lamb) {
                flat_term[j] <- 0.;
            }
        }


        the_model[i] <- (est_standards[obs_standards[i] + 1] + the_second_model[i]) .* exp(-0.4*log(10.)*(
                        est_standards_gray[obs_standards[i] + 1] + est_calibs_gray[obs_nights[i] + 1] + 
 		        est_grays[i] + 
                        flat_term + 
		        h2o_template .* exp(log(est_h2o[obs_nights[i] + 1] * obs_airmasses[i]) * h2o_power) + 
		        o2_template .* exp(log(obs_airmasses[i]*est_o2[obs_nights[i] + 1]) * o2_power) +
		        o3_template * obs_airmasses[i] * est_o3[obs_nights[i] + 1] + 
		        rayleigh_template * obs_airmasses[i] * est_ray +
		        est_tau4000[obs_nights[i] + 1]* obs_airmasses[i] *exp(est_p[obs_nights[i] + 1]*log(lambs/4000.))
		        //Strange parameterization is for vectorization. Exp is vectorized.
		        )) .* (calib_coeff_matrix * est_calibs[obs_nights[i] + 1]);

        the_model[i] = the_model[i] * (obs_exptime[i] + (shutter_time[1] + shutter_time[2]*scaled_HAs[i] + shutter_time[3]*scaled_HAs[i]^2 + shutter_time[4]*scaled_HAs[i]^3 - 0.0192));

    }

    
    loglike <- loglike + normal_log(est_grays, 0, obs_gray_errs);
    for (i in 1:n_obs) {
        loglike <- loglike + normal_log(obs_fluxes[i], the_model[i], obs_errs[i]);
    }
}

model {
    for (i in 1:n_obs) {
        obs_fluxes[i] ~ normal(the_model[i], obs_errs[i]);
    }

    for (i in 1:n_obs) {
        0 ~ normal(est_grays[i], obs_gray_errs[i]); 
    }

    for (i in 1:n_shutter) {
        shutter_meas[i] ~ normal(shutter_time[1] + shutter_time[2]*shutter_HAs[i] + shutter_time[3]*shutter_HAs[i]^2 + shutter_time[4]*shutter_HAs[i]^3, 0.006);
    }

    //for (i in 1:n_fundstandard) {
    //    est_standards[fund_stand_inds[i] + 1] ~ normal(obs_fundstandard[i], obs_fundstandard[i]*uncertainty_on_fundamental);
    //}

    sec_order_frac ~ normal(0, 0.2);
    est_nu ~ normal(7., 3.);
    for (i in 1:5) {
        XC_pars[i] ~ normal(0., 0.1);
    }
}

"""
    return stan_code




def initfn():

    if the_file == None:

        print("Estimating calibration...")
        
        J = stan_data["calib_coeff_matrix"]
        JtJinv = linalg.inv(dot(transpose(J), J))

        calibs = []
        for i in range(len(stan_data["obs_fluxes"])):            
            yvect = (stan_data["obs_fluxes"][i]/stan_data["obs_exptime"][i])*10**(0.4*aux_info["C12_atm"])/aux_info["initial_standards"][aux_info["obs_standard_names"][i]]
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
            print("Couldn't save figure!")
            plt.close()
            
        calibs = array(calibs)
        print("calibs.shape ", calibs.shape)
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
        print("init_standards.shape ", init_standards.shape)


        init = {
            "est_grays": clip(random.normal(size = stan_data["n_obs"])*0.02, -gray_lim*0.99, gray_lim*0.99),
            "est_h2o": ones(stan_data["n_night"], dtype=float64)*0.6,
            "est_o2": ones(stan_data["n_night"], dtype=float64)*0.6,
            "est_o3": ones(stan_data["n_night"], dtype=float64),
            "est_tau4000": ones(stan_data["n_night"], dtype=float64)*0.1 + random.random(size = stan_data["n_night"])*0.01,
            "est_p": ones(stan_data["n_night"], dtype=float64)*-1.,
            "est_ray":  1.,
            "sec_order_frac": random.normal(size = stan_data["n_lamb_second"])*0.01,
            
            "est_standards_par": init_standards,
            "est_calibs": array(calib_by_night),
            "est_nu": random.random() + 2.,
            "shutter_time": random.normal(size = 4)*0.01,
            "XC_pars": random.normal(size = [5, stan_data["n_lamb"]])*0.01,
        }
        
        for i in range(len(init["est_standards_par"])):
            if any(isinf(init["est_standards_par"][i]) + isnan(init["est_standards_par"][i])):
                print(init["est_standards_par"].shape)
                print(init["est_standards_par"][i].shape)
                
                print(init["est_standards_par"][i])
                inds = where(isinf(init["est_standards_par"][i]) + isnan(init["est_standards_par"][i]))
                inds_good = where(1 - isinf(init["est_standards_par"][i]) - isnan(init["est_standards_par"][i]))
                init["est_standards_par"][i][inds] = max(init["est_standards_par"][i][inds_good])
                print(init["est_standards_par"][i])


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
            if subparsed[0] in init:
                try:
                    init[subparsed[0]][tuple([int(item) - 1 for item in subparsed[1:]])] = float(parsed[i])
                except:
                    print("Failed to index ", headings[i], init[subparsed[0]].shape)
                    sys.exit(1)
    return init
            
def loglike(stan_data, fit):
    the_model = []
    merged = {}
    for key in stan_data:
        merged[key] = stan_data[key]
    for key in fit:
        merged[key] = fit[key]


    for i in range(stan_data["n_obs"]):
        this_night = merged["obs_nights"][i]
        this_stand = merged["obs_standards"][i]

        this_model =  (merged["est_standards"][this_stand] + merged["the_second_model"][i]) * exp(-0.4*log(10.)*(
                        merged["est_standards_gray"][this_stand] + merged["est_calibs_gray"][this_night] + 
                        merged["est_grays"][i] + 
                        merged["h2o_template"] * (merged["est_h2o"][this_night] * merged["obs_airmasses"][i]) ** merged["h2o_power"] + 
                        merged["o2_template"] * (merged["est_o2"][this_night] * merged["obs_airmasses"][i]) ** merged["o2_power"] + 
                        merged["o3_template"] * merged["obs_airmasses"][i] * merged["est_o3"][this_night] + 
                        merged["rayleigh_template"] * merged["obs_airmasses"][i] * merged["est_ray"] + 
                        merged["est_tau4000"][this_night] * merged["obs_airmasses"][i] * (merged["lambs"]/4000.) ** merged["est_p"][this_night]
                        )) * dot(merged["calib_coeff_matrix"], merged["est_calibs"][this_night])

        this_model *= (merged["obs_exptime"][i] + (merged["shutter_time"][0] +
                                                   merged["shutter_time"][1]*merged["scaled_HAs"][i] +
                                                   merged["shutter_time"][2]*merged["scaled_HAs"][i]**2 +
                                                   merged["shutter_time"][3]*merged["scaled_HAs"][i]**3 - 0.0192))

        the_model.append(this_model)

    the_model = array(the_model)

    pulls = (stan_data["obs_fluxes"] - the_model)/stan_data["obs_errs"]
    gray_pulls = fit["est_grays"]/stan_data["obs_gray_errs"]
    LL1 = -0.5*sum(pulls**2.) + -0.5*sum(gray_pulls**2.)
    LL2 = LL1 - sum(log(stan_data["obs_errs"])) - sum(log(stan_data["obs_gray_errs"]))
    ND = stan_data["n_obs"] + stan_data["n_lamb"]*stan_data["n_obs"]
    LL3 = LL2 - 0.5*ND*log(2.*pi)
    return LL1, LL2, LL3


the_file = None
stan_data, settings, aux_info = calib_functions.read_data()

stan_data["fit_for_flat"] = 0

[shutter_HAs, shutter_meas] = readcol("../latency_all_points.dat", 'ff')
shutter_HAs /= 6. # Maximum is 6 hours or 90 degrees
stan_data["n_shutter"] = len(shutter_HAs)
stan_data["shutter_HAs"] = shutter_HAs
stan_data["shutter_meas"] = shutter_meas



nonfund_stand_inds = []
j = 0
for i in range(stan_data["n_standard"] - stan_data["n_fundstandard"]):
    while list(stan_data["fund_stand_inds"]).count(i+j) > 0:
        j += 1
    nonfund_stand_inds.append(i+j)
    
stan_data["nonfund_stand_inds"] = nonfund_stand_inds
print('stan_data["nonfund_stand_inds"], stan_data["fund_stand_inds"]', stan_data["nonfund_stand_inds"], stan_data["fund_stand_inds"])




if settings["SNIFS_in_counts"] == 0: 
    print("Not using exposure times!")
    stan_data["obs_fluxes"] = array(stan_data["obs_fluxes"])*1e15
    stan_data["obs_errs"] = array(stan_data["obs_errs"])*1e15
    stan_data["obs_exptime"] = ones(len(aux_info["EFFTIME"]), dtype=float64)
else:
    stan_data["obs_exptime"] = array(aux_info["EFFTIME"])



pickle.dump( (stan_data, settings, aux_info), open( "save.pickle", "wb" ) )



if settings["run_mcmc"]:
    assert 0, "Done!"

gray_lim = 0.02
init = initfn()

iter_count = 1

assert stan_data["n_night"] > 1, "The following won't work with n_night = 1!"
last_est_standards = init["est_standards_par"]*0


last_loglike = 1e100



while 1 - all(isclose(last_est_standards, init["est_standards_par"])):
    last_est_standards = init["est_standards_par"]


    m = pystan.StanModel(model_code = get_stan_code(all_not_gray = 1, gray_lim = gray_lim))



    stan_data["est_standards_par_gray"] = zeros(stan_data["n_standard"] - stan_data["n_fundstandard"], dtype=float64)
    stan_data["est_calibs_gray"] = zeros(stan_data["n_night"], dtype=float64)


    print("Running full fit...")
    fit = m.optimizing(data=stan_data,
                       #sample_file = getcwd() + "/calib_samples.dat",
                       init = init, verbose = True, iter = 1000, algorithm = "LBFGS")
    for key in fit:
        print("key ", key)


    save_img(fit["the_model"], "the_model_%03iA.fits" % iter_count)
    print("part 1 lp", fit["loglike"], log10(abs(fit["loglike"])), fit["loglike"] - last_loglike, time.asctime())
    last_loglike = fit["loglike"]

    print("loglike", loglike(stan_data, fit))


    init = deepcopy(fit)

    m = pystan.StanModel(model_code = get_stan_code(all_not_gray = 0, gray_lim = gray_lim))



    stan_data["est_standards_par"] = deepcopy(fit["est_standards_par"])
    stan_data["sec_order_frac"] = deepcopy(fit["sec_order_frac"])
    stan_data["est_calibs"] = deepcopy(fit["est_calibs"])
    init["est_standards_par_gray"] = zeros(stan_data["n_standard"] - stan_data["n_fundstandard"], dtype=float64)
    init["est_calibs_gray"] = zeros(stan_data["n_night"], dtype=float64)


    print("Running gray fit...")
    fit = m.optimizing(data=stan_data,
                       #sample_file = getcwd() + "/calib_samples.dat",             
                       init = init, verbose = True, iter = 200, algorithm = "LBFGS")
    save_img(fit["the_model"], "the_model_%03iB.fits" % iter_count)
    save_img((stan_data["obs_fluxes"] - fit["the_model"])/stan_data["obs_errs"], "pulls_%03iB.fits" % iter_count)

    print("part 2 lp", fit["loglike"], log10(abs(fit["loglike"])), fit["loglike"] - last_loglike, time.asctime())
    last_loglike = fit["loglike"]


    fit["sec_order_frac"] = deepcopy(stan_data["sec_order_frac"])

    print("loglike", loglike(stan_data, fit))

    for i in range(stan_data["n_night"]):
        print("Night", i, "rescaling by", 10**(-0.4*fit["est_calibs_gray"][i]), fit["est_calibs_gray"][i])
        stan_data["est_calibs"][i] = stan_data["est_calibs"][i]*10**(-0.4*fit["est_calibs_gray"][i])
        assert len(stan_data["est_calibs"][i]) == stan_data["n_calibcoeff"]
    fit["est_calibs"] = deepcopy(stan_data["est_calibs"])
    fit["est_calibs_gray"] = zeros(stan_data["n_night"], dtype=float64)

    print("loglike", loglike(stan_data, fit))


    for i in range(stan_data["n_standard"] - stan_data["n_fundstandard"]):
        print("Standard ", i, 10**(-0.4*fit["est_standards_par_gray"][i]), fit["est_standards_par_gray"][i])
        stan_data["est_standards_par"][i] = stan_data["est_standards_par"][i]*10**(-0.4*fit["est_standards_par_gray"][i])
        assert len(stan_data["est_standards_par"][i]) == stan_data["n_lamb"]
    fit["est_standards_par"] = deepcopy(stan_data["est_standards_par"])
    fit["est_standards_par_gray"] = zeros(stan_data["n_standard"] - stan_data["n_fundstandard"], dtype=float64)

    print("loglike", loglike(stan_data, fit))


    init = deepcopy(fit)


    pickle.dump(fit, open("fit_output_iter=%03i.pickle" % iter_count, 'wb'))
    iter_count += 1
    gray_lim *= 1.5

print("Done!")
