try:
    from subprocess import getoutput
except:
    from commands import getoutput

import glob
import time
import sys
import pickle
import tqdm


pwd = getoutput("pwd")
assert pwd.count("/solve_mfr")

getoutput("mkdir logs")

nts = []

for pfl in tqdm.tqdm(glob.glob("fit_params*minphot=2*pickle")):
    (all_stan, stan_data, fit_params) = pickle.load(open(pfl, 'rb'))

    for key in all_stan:
        print("all_stan", key)
    #print(all_stan["all_ZP_names"])
    for zp in all_stan["all_ZP_names"]:
        if zp.count("/") > 0:
            assert len(zp) > 6
            nts.append(zp.split("/")[-1][:6])
            
nts = list(set(nts))
print("nts", nts, len(nts))

for nt in tqdm.tqdm(nts):
    #globstr = "MFR_phot/" + fl.split("/03-00/")[-1] + "*"

    logfl = "logs/log_" + nt + ".txt"
    #if glob.glob(globstr) == []:
    if (glob.glob(logfl) == []) or (getoutput("grep gray_zp " + logfl) == ""):

        f = open("phot.sh", 'w')
        f.write("""#!/bin/bash
#SBATCH --job-name=example
#SBATCH --partition=shared
#SBATCH --time=1-00:00:00 ## time format is DD-HH:MM:SS
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=15G # Memory per node my job requires
#SBATCH --error=phot-%A.err # %A - filled with jobid, where to write the stderr
#SBATCH --output=phot-%A.out # %A - filled with jobid, wher to write the stdout
source ~/.bash_profile
""")
        f.write("cd " + pwd + '\n')
        f.write("python ../step3E_solve_night.py " + nt + " fit_params_122_minphot=2_it=2000_includeNP=0_fitbeta=1.pickle fit_params_123_minphot=2_it=2000_includeNP=0_fitbeta=1.pickle fit_params_124_minphot=2_it=2000_includeNP=0_fitbeta=1.pickle > " + logfl + "\n")
        f.close()
        

        print(getoutput("sbatch phot.sh"), nt)
        time.sleep(0.5)
