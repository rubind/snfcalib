from numpy import *
import matplotlib.pyplot as plt
import cPickle as pickle
import time
import sys
from FileRead import readcol
import glob


pfls = sys.argv[1:]
assert len(pfls) > 0





print "Loading...", time.asctime()
(stan_data, settings, aux_info) = pickle.load(open("save.pickle", 'rb'))
print "Loaded", time.asctime()

for key in aux_info:
    print "aux_info ", key


[stdname, stdRA, stdDec] = readcol("../standards/RA_Dec.txt", 'aff')

plt.figure(figsize = (8, 3*stan_data["n_standard"]))

mean_Vs = {}
Nobs = {}

for pfl in pfls:
    parsed = pickle.load(open(pfl, 'rb'))

    for i in range(stan_data["n_standard"]):
        plt.subplot(stan_data["n_standard"], 1, i+1)
        stand_name = aux_info["standard_names"][i]
        [x, y] = readcol("../data_selection_iter=5_maxcent=4_noshort_XCYCflat_dxdy/standards_txt/" + stand_name + ".txt", 'ff')

        if len(x) > 0:
            logratio = -2.5*log10(parsed["est_standards"][i]/y)
            plt.plot(stan_data["lambs"], logratio, label = "-2.5*log10(" + pfl + "/mono)")
            inds = where((stan_data["lambs"] > 5200)*(stan_data["lambs"] < 6289))
            mean_V = mean(logratio[inds])
            mean_Vs[stand_name] = mean_V
            Nobs[stand_name] = sum(array(stan_data["obs_standards"]) == i)
            
            if pfl == pfls[-1]:
                plt.title(stand_name)
                plt.ylim(-0.1, 0.1)
                plt.axhline(0, color = 'gray')
                plt.legend(loc = 'best', fontsize = 8)

plt.savefig("new_to_init.pdf", bbox_inches = 'tight')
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
plt.savefig("V_diff_vs_Dec.pdf", bbox_inches = 'tight')
plt.close()


plt.figure(figsize = (12, 8))
for stand_name in mean_Vs:
    if mean_Vs.has_key(stand_name):
        print Nobs[stand_name], mean_Vs[stand_name]
        plt.plot(Nobs[stand_name], mean_Vs[stand_name], 'o', color = 'b')
        plt.text(Nobs[stand_name], mean_Vs[stand_name], stand_name, fontsize = 8, rotation = 45)
plt.xlabel("N_obs")
plt.ylabel("Mean -2.5*log10 Ratio, 5200-6289")
plt.savefig("V_diff_vs_Nobs.pdf", bbox_inches = 'tight')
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
plt.savefig("gray_hist.pdf", bbox_inches = 'tight')
plt.close()

for i in range(stan_data["n_obs"]):
    print i, parsed["est_grays"][i], stan_data["obs_nights"][i], aux_info["standard_names"][stan_data["obs_standards"][i]], "large!"*int(abs(parsed["est_grays"][i]) > 0.5)
