import subprocess
import sys

the_pickle = sys.argv[1]
compute = sys.argv[2]
n_iter = sys.argv[3]
include_nonphoto = sys.argv[4]

the_log = the_pickle.replace("all_stan", "log")
assert the_log != the_pickle
the_log = the_log.split(".")[0] + "_it=" + n_iter + "_includeNP=" + include_nonphoto + ".txt"

pwd = subprocess.getoutput("pwd")

f = open("solve.sh", 'w')
f.write("cd " + pwd + '\n')
f.write("python ../step3C_solve_mfr.py " + " ".join([the_pickle, n_iter, include_nonphoto]) + " > " + the_log + "\n")
f.close()

print(subprocess.getoutput("qsub -l h=" + compute + " solve.sh"))
