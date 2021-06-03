import glob
import subprocess
import tqdm

pwd = subprocess.getoutput("pwd")

for dr in tqdm.tqdm(glob.glob("LOO*NERSC")):
    print(subprocess.getoutput("cd " + pwd + "/" + dr + "\npython ../slurm_queue.py A 1 40"))

