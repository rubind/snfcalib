try:
    from subprocess import getoutput
except:
    from commands import getoutput

import sys
import time

the_pickle = sys.argv[1]
compute = sys.argv[2]
n_iter = sys.argv[3]
include_nonphoto = sys.argv[4]
fitbeta = sys.argv[5]

the_log = the_pickle.replace("all_stan", "log")
assert the_log != the_pickle
the_log = the_log.split(".")[0] + "_it=" + n_iter + "_includeNP=" + include_nonphoto + "_fitbeta=" + fitbeta + ".txt"

pwd = getoutput("pwd")


f = open("phot.sh", 'w')
f.write("""#!/bin/bash
#SBATCH --job-name=example
#SBATCH --partition=shared
#SBATCH --time=1-20:00:00 ## time format is DD-HH:MM:SS
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G # Memory per node my job requires
#SBATCH --error=phot-%A.err # %A - filled with jobid, where to write the stderr
#SBATCH --output=phot-%A.out # %A - filled with jobid, wher to write the stdout
source ~/.bash_profile
""")
f.write("cd " + pwd + '\n')
f.write("python ../step3C_solve_mfr.py " + " ".join([the_pickle, n_iter, include_nonphoto, fitbeta]) + " > " + the_log)
f.close()

print(getoutput("sbatch phot.sh"))

#f = open("solve.sh", 'w')
#f.write("cd " + pwd + '\n')
#f.write("python ../step3C_solve_mfr.py " + " ".join([the_pickle, n_iter, include_nonphoto, fitbeta]) + " > " + the_log + "\n")
#f.close()

#print(subprocess.getoutput("qsub -l h=" + compute + " solve.sh"))
#time.sleep(0.5)
