#import subprocess
import commands
import time
import sys
import glob



pwd = commands.getoutput("pwd")


for dr in sys.argv[1:]:
    for ind in range(0, 2351, 60):
        logfl = "log_%04i.txt" % ind

        if glob.glob(dr + "/" + logfl) == []:

            this_file = "cal.sh"
            f = open(this_file, 'w')
            f.write("""#!/bin/bash
#SBATCH --job-name=example
#SBATCH --partition=shared
#SBATCH --time=0-6:00:00 ## time format is DD-HH:MM:SS
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G # Memory per node my job requires
#SBATCH --error=example-%A.err # %A - filled with jobid, where to write the stderr
#SBATCH --output=example-%A.out # %A - filled with jobid, wher to write the stdout
source ~/.bash_profile
cd """ + pwd + "/" + dr + """
python ../calib_mono.py --ind %i --uncmod 2 --fitflat 1 --fitnight 0 --fitseeing 0 --fitsflux 0 --fitxy 0 --fitdxdy 0 --lightpickles 0 --applyshutter 0 --lognotlinearflux 1 --fitE0 0 --atmlim -0.1 --dumpstandata 1 --fitfundoffsets 1 --fitsecondorder 0 --averagenotindex 0 --suff '' --iter 2000 > log_%04i.txt

""" % (ind, ind))
            f.close()
    
    
            print((commands.getoutput("sbatch " + this_file)))
            #time.sleep(1)
    
