#import subprocess
try:
    from commands import getoutput
except:
    from subprocess import getoutput
import time
import sys
import glob
import random
try:
    from tqdm import tqdm
except:
    def tqdm(vals):
        return vals



pwd = getoutput("pwd")

suffixes = sys.argv[1]
n_cores = int(sys.argv[2])

fitfundoffsets = sys.argv[3]
averagenotindex = int(sys.argv[4]) # 0 for no averaging
fit_night_slope = sys.argv[5]
fit_temp_slope = sys.argv[6]
fit_HA = sys.argv[7]


if len(sys.argv) == 8:
    all_waves = list(range(0, 2351))
    if averagenotindex > 0:
        all_waves = all_waves[::averagenotindex]

else:
    all_waves = list(set([int(item) for item in sys.argv[8:]]))


random.shuffle(all_waves)

print("all_waves", all_waves)

for ind in tqdm(all_waves):

    logfl = "log_%04i_*.txt" % (ind)

    if glob.glob(logfl) == [] and glob.glob("log_%04i.txt" % ind) == []:

        for suffix in suffixes:
            this_file = "cal.sh"
            f = open(this_file, 'w')
            # shared or kill-shared
            f.write("""#!/bin/bash
#SBATCH --job-name=example
#SBATCH --partition=shared
#SBATCH --time=00-""" + ("%02i" % int(20./n_cores)) +  """:00:00 ## time format is DD-HH:MM:SS
#SBATCH --nodes=1
#SBATCH --cpus-per-task=""" + str(n_cores) + """
#SBATCH --mem=5G # Memory per node my job requires
#SBATCH --error=example-%A.err # %A - filled with jobid, where to write the stderr
#SBATCH --output=example-%A.out # %A - filled with jobid, wher to write the stdout
source ~/.bash_profile
cd """ + pwd + """
python ../calib_mono.py --ind %i --uncmod 2 --fitflat 1 --fitnight %s --fittemp %s --fitseeing 0 --fitsflux 0 --fitxy 0 --fitdxdy 0 --lightpickles 0 --applyshutter 0 --lognotlinearflux 1 --fitE0 0 --atmlim -0.2 --dumpstandata 1  --fitfundoffsets %s  --averagenotindex %i --fitHA %s --fitsecondorder 0 --iter %i --suff '_%s' > log_%04i_%s.txt
""" % (ind, fit_night_slope, fit_temp_slope, fitfundoffsets, averagenotindex, fit_HA, 4000 + 1000*(len(suffixes) > 3), suffix, ind, suffix))
            f.close()
        
        
            print((getoutput("sbatch " + this_file)))
            time.sleep(0.25)

#SBATCH --cpus-per-task=4                                                                                                                                                
#SBATCH --time=00-05:00:00 ## time format is DD-HH:MM:SS                                                                                                                 #SBATCH --mem=12G # Memory per node my job requires                                                                                                                       
 
