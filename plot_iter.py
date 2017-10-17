from numpy import *
import matplotlib.pyplot as plt
import cPickle as pickle
import time
import sys
from FileRead import readcol, writecol
import glob
import commands
import pyfits
from scipy.interpolate import interp1d

def NMAD(vals, axis = None):
    return 1.4826*median(abs(vals - median(vals, axis = axis)), axis = axis)

pfls = sys.argv[1:]
assert len(pfls) > 0


commands.getoutput("mkdir standards_txt")


print "Loading...", time.asctime()
(stan_data, settings, aux_info) = pickle.load(open("save.pickle", 'rb'))
print "Loaded", time.asctime()

for key in aux_info:
    print "aux_info ", key


[stdname, stdRA, stdDec] = readcol("../standards/RA_Dec.txt", 'aff')


parsed = pickle.load(open(pfls[0], 'rb'))

shutter_model = (parsed["shutter_time_coeffs"][0] +
                 parsed["shutter_time_coeffs"][1]*stan_data["shutter_HAs"] +
                 parsed["shutter_time_coeffs"][2]*stan_data["shutter_HAs"]**2 +
                 parsed["shutter_time_coeffs"][3]*stan_data["shutter_HAs"]**3)


plt.figure()
plt.plot(stan_data["shutter_HAs"], stan_data["shutter_meas"], 'o')
plt.plot(stan_data["shutter_HAs"], shutter_model, '^')
plt.savefig("shutter_model.pdf")
plt.close()




mean_Vs = {}
Nobs = {}
median_grays = {}

stan_data["obs_standards"] = array(stan_data["obs_standards"])

assert stan_data["obs_standards"].min() == 0 # Indexed from 0

iternum = sys.argv[1].split("=")[-1].split(".")[0]

f = pyfits.open("pulls_" + iternum + ".fits")
pulls = f[0].data
f.close()


med_pulls = median(pulls, axis = 1)

plt.figure()
plt.hist(med_pulls)
plt.title("N_obs = %i" % len(med_pulls))
plt.savefig("pulls_by_spec.pdf")
plt.close()    


plt.figure(figsize = (12, 16))

for i in range(stan_data["n_standard"]):
    inds = where(stan_data["obs_standards"] == i)

    plt.subplot(2,1,1)
    plt.plot(stan_data["lambs"], median(pulls[inds], axis = 0))
    plt.subplot(2,1,2)
    plt.plot(stan_data["lambs"], NMAD(pulls[inds], axis = 0))


plt.savefig("median_pull_all_standards.pdf")
plt.close()


plt.figure(figsize = (12, 3*stan_data["n_standard"]))


for i in range(stan_data["n_standard"]):
    inds = where(stan_data["obs_standards"] == i)

    plt.subplot(stan_data["n_standard"],1,i+1)
    plt.plot(stan_data["lambs"], median(pulls[inds], axis = 0))
    plt.title(aux_info["standard_names"][i])
plt.savefig("median_pull_by_standard.pdf")
plt.close()



plt.figure(figsize = (16, 6*len(pfls)))
for i, pfl in enumerate(pfls):
    parsed = pickle.load(open(pfl, 'rb'))
    plt.subplot(len(pfls), 2, 2*i+1)
    plt.hist(parsed["est_grays"], bins = arange(-0.1 + parsed["est_grays"].min(), 0.1 + parsed["est_grays"].max(), 0.01))
    plt.yscale('log')
    plt.title("Gray Scales for " + pfl)
    plt.subplot(len(pfls), 2, 2*i+2)
    plt.hist(parsed["est_grays"])
    plt.yscale('log')
plt.ylim(0.1, plt.ylim()[1])
plt.savefig("gray_hist.pdf", bbox_inches = 'tight')
plt.close()



for not_robust in [0, 1]:
    plt.figure(figsize = (8, 3*stan_data["n_standard"]))

    for pfl in pfls:
        parsed = pickle.load(open(pfl, 'rb'))

        for i in range(stan_data["n_standard"]):
            plt.subplot(stan_data["n_standard"], 1, i+1)
            stand_name = aux_info["standard_names"][i]
            if not_robust:
                [x, y1] = readcol("../data_selection_iter=5_maxcent=4_XCYCflat_notrobust/standards_txt/" + stand_name + ".txt", 'ff')
            else:
                [x, y1] = readcol("../data_selection_iter=5_maxcent=4_XCYCflat/standards_txt/" + stand_name + ".txt", 'ff')

            try:
                ifn = interp1d(x, y1, kind = 'linear', bounds_error = False)
                y = ifn(stan_data["lambs"])
            except:
                print "Couldn't make interpolation!"
                y = y1

            writecol("standards_txt/" + stand_name + ".txt", [stan_data["lambs"], parsed["est_standards"][i]])

            if len(x) > 0:
                logratio = -2.5*log10(parsed["est_standards"][i]/y)
                plt.plot(stan_data["lambs"], logratio, label = "-2.5*log10(" + pfl + "/mono)")
                inds = where((stan_data["lambs"] > 5200)*(stan_data["lambs"] < 6289))
                mean_V = mean(logratio[inds])
                mean_Vs[stand_name] = mean_V
                Nobs[stand_name] = sum(array(stan_data["obs_standards"]) == i)
                inds = where(stan_data["obs_standards"] == i)
                median_grays[stand_name] = median(parsed["est_grays"][inds])


                if pfl == pfls[-1]:
                    plt.title(stand_name)
                    plt.ylim(-0.1, 0.1)
                    plt.axhline(0, color = 'gray')
                    plt.legend(loc = 'best', fontsize = 8)

    plt.savefig("new_to_init" + not_robust*"_not_robust" + ".pdf", bbox_inches = 'tight')
    plt.close()

    plt.figure(figsize = (12, 8))
    for stand_name in mean_Vs:
        ind = stdname.index(stand_name)
        if mean_Vs.has_key(stand_name):
            print stdDec[ind], mean_Vs[stand_name]
            plt.plot(stdDec[ind], mean_Vs[stand_name], 'o', color = 'b')
            plt.text(stdDec[ind], mean_Vs[stand_name], stand_name, fontsize = 8, rotation = 45)
    plt.xlabel("Dec")
    plt.ylabel("Mean -2.5*log10 Ratio, 5200-6289")
    plt.savefig("V_diff_vs_Dec" + not_robust*"_not_robust" + ".pdf", bbox_inches = 'tight')
    plt.close()


    plt.figure(figsize = (12, 8))
    for stand_name in mean_Vs:
        ind = stdname.index(stand_name)
        if mean_Vs.has_key(stand_name):
            print median_grays[stand_name], mean_Vs[stand_name]
            plt.plot(median_grays[stand_name], mean_Vs[stand_name], 'o', color = 'b')
    plt.xlabel("Median(Gray Scales)")
    plt.ylabel("Mean -2.5*log10 Ratio, 5200-6289")
    plt.savefig("V_diff_med_gray" + not_robust*"_not_robust" + ".pdf", bbox_inches = 'tight')
    plt.close()


    plt.figure(figsize = (12, 8))
    pltx = []
    plty = []
    pltc = []
    for stand_name in mean_Vs:
        ind = stdname.index(stand_name)
        if mean_Vs.has_key(stand_name):
            print Nobs[stand_name], mean_Vs[stand_name]
            pltx.append(Nobs[stand_name])
            plty.append(mean_Vs[stand_name])
            pltc.append(stdDec[ind])
            plt.text(Nobs[stand_name], mean_Vs[stand_name], stand_name, fontsize = 8, rotation = 45)
    plt.scatter(pltx, plty, c = pltc)
    plt.colorbar()
    plt.xlabel("N_obs")
    plt.ylabel("Mean -2.5*log10 Ratio, 5200-6289")
    plt.savefig("V_diff_vs_Nobs" + not_robust*"_not_robust" + ".pdf", bbox_inches = 'tight')
    plt.close()

    plt.figure(figsize = (12, 8))
    plt.scatter(pltx, pltc, c = plty)
    plt.xlabel("N_obs")
    plt.ylabel("Dec")
    plt.colorbar()
    plt.savefig("Nobs_and_Dec" + not_robust*"_not_robust" + ".pdf", bbox_inches = 'tight')
    plt.close()



try:
    parsed["est_p"][0]
except:
    parsed["est_p"] = array([parsed["est_p"]]*stan_data["n_night"])
    print "Cloning est_p"
    print len(parsed["est_p"]), len(parsed["est_tau4000"])

plt.figure(figsize = (8*5, 6*len(pfls)))
for i, pfl in enumerate(pfls):
    parsed = pickle.load(open(pfl, 'rb'))

    for j, key in enumerate(["est_h2o", "est_o3", "est_tau4000", "est_p"]):
        plt.subplot(len(pfls), 5, 5*i+1+j)
        plt.hist(parsed[key], bins = 20)
        plt.yscale('log')
        plt.title(key + " for " + pfl)
    plt.subplot(len(pfls), 5, 5*i+5)
    plt.title("est_p vs. est_tau4000")
    plt.scatter(parsed["est_tau4000"], parsed["est_p"])
    

plt.savefig("atm_hist.pdf", bbox_inches = 'tight')
plt.close()



for i in range(stan_data["n_obs"]):
    print i, parsed["est_grays"][i], stan_data["obs_nights"][i], aux_info["standard_names"][stan_data["obs_standards"][i]], "large!"*int(abs(parsed["est_grays"][i]) > 0.5)

if parsed.has_key("dxdy_control"):
    plt.figure()
    plt.plot(stan_data["lambs"], parsed["dxdy_control"])
    plt.savefig("dxdy_control.pdf")
    plt.close()

if parsed.has_key("flat_terms"):
    plt.figure(figsize = (8, 6*5))
    for i in range(5):
        plt.subplot(5, 1, i+1)
        plt.plot(stan_data["lambs"], parsed["flat_terms"][i])
    plt.savefig("flat_terms.pdf")
    plt.close()



