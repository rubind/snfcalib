import glob
import subprocess
import tqdm
import sys

pwd = subprocess.getoutput("pwd")

suffixes = sys.argv[1]
find_incomplete = sys.argv[2]

for dr in tqdm.tqdm(glob.glob("LOO*INSTTEMP")):
    print(subprocess.getoutput("cd " + pwd + "/" + dr + "\npython ../find_bad.py " + find_incomplete))
    #print(subprocess.getoutput("cd " + pwd + "/" + dr + "\npython ../slurm_queue.py " + sys.argv[1] + " 4 1 0 0 1 " + " ".join([str(i) for i in range(0, 2351, 20)])))
    print(subprocess.getoutput("cd " + pwd + "/" + dr + "\npython ../slurm_queue.py " + sys.argv[1] + " 4 1 40 0 1"))
