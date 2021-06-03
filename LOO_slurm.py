import glob
import subprocess
import tqdm
import sys

pwd = subprocess.getoutput("pwd")

suffixes = sys.argv[1]
find_incomplete = sys.argv[2]

for dr in tqdm.tqdm(glob.glob("LOO*NERSC")):
    print(subprocess.getoutput("cd " + pwd + "/" + dr + "\npython ../find_bad.py " + find_incomplete))
    print(subprocess.getoutput("cd " + pwd + "/" + dr + "\npython ../slurm_queue.py " + sys.argv[1] + " 1 40"))

