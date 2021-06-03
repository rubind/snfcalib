import glob
import subprocess

pwd = subprocess.getoutput("pwd")

for dr in glob.glob("LOO*NERSC"):
    print(subprocess.getoutput("cd " + pwd + "\" + dr + "\npython ../slurm_queue.py A 1 40"))

