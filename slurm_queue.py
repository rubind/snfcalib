#import subprocess
import commands
import time
import sys
import glob



pwd = commands.getoutput("pwd")

suffixes = sys.argv[1]

if len(sys.argv) == 2:
    all_waves = range(0, 2351)
else:
    all_waves = list(set([int(item) for item in sys.argv[2:]]))

print("all_waves", all_waves)

for ind in all_waves:

    logfl = "log_%04i_*.txt" % (ind)

    if glob.glob(logfl) == []:

        for suffix in suffixes:
            this_file = "cal.sh"
            f = open(this_file, 'w')
            f.write("""#!/bin/bash
#SBATCH --job-name=example
#SBATCH --partition=shared
#SBATCH --time=0-8:00:00 ## time format is DD-HH:MM:SS
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G # Memory per node my job requires
#SBATCH --error=example-%A.err # %A - filled with jobid, where to write the stderr
#SBATCH --output=example-%A.out # %A - filled with jobid, wher to write the stdout
source ~/.bash_profile
cd """ + pwd + """
python ../calib_mono.py --ind %i --uncmod 2 --fitflat 1 --fitnight 0 --fitseeing 0 --fitsflux 0 --fitxy 0 --fitdxdy 0 --lightpickles 0 --applyshutter 0 --lognotlinearflux 1 --fitE0 0 --atmlim -0.2 --dumpstandata 1  --fitfundoffsets 0  --fitsecondorder 0 --iter 3500 --suff '_%s' > log_%04i_%s.txt
""" % (ind, suffix, ind, suffix))
            f.close()
        
        
            print((commands.getoutput("sbatch " + this_file)))
            time.sleep(0.25)

