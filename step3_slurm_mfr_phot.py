try:
    from subprocess import getoutput
except:
    from commands import getoutput

import glob
import time
import sys


pwd = getoutput("pwd")
assert pwd.count("/solve_mfr")
print("Glob...")
fls = glob.glob("/home/drubin/supernova_lts/MFRs/03-00/*/*/*_1_12[234]_000_03-??_???.fits")
fls = list(set([item[:-22] for item in fls]))
fls.sort()

print(fls[:10])


print(len(fls), "fls found")



for fl in fls:
    globstr = "MFR_phot/" + fl.split("/03-00/")[-1] + "*"

    if glob.glob(globstr) == []:

        f = open("phot.sh", 'w')
        f.write("""#!/bin/bash
#SBATCH --job-name=example
#SBATCH --partition=shared
#SBATCH --time=0-09:00:00 ## time format is DD-HH:MM:SS
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G # Memory per node my job requires
#SBATCH --error=phot-%A.err # %A - filled with jobid, where to write the stderr
#SBATCH --output=phot-%A.out # %A - filled with jobid, wher to write the stdout
source ~/.bash_profile
""")
        f.write("cd " + pwd + '\n')
        f.write("python ../step3_mfr_phot.py " + fl + '\n')
        f.close()
        

        print(getoutput("sbatch phot.sh"), fl)
        time.sleep(0.5)
