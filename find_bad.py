import glob
import subprocess
import numpy as np
import tqdm
import sys

def check_bad(find_incomplete = 0):
    bad_inds = []

    for fl in tqdm.tqdm(glob.glob("log_[0-9][0-9][0-9][0-9]*.txt")):
        print(fl + ":")
        lines = subprocess.getoutput("grep " + find_par + " " + fl + " | grep '\['").split('\n')
    
        if len(lines) <= 1:
            if find_incomplete:
                lines = ["fdsa 2", "fdsf 2"]

        if len(lines) > 1:
            lines = np.array([float(item.split(None)[-1]) for item in lines])
    
            if any(lines > 1.05) or all(np.isnan(lines)):
                print("Bad! ", "*"*42, fl)
                try:
                    associated_pickle = subprocess.getoutput("grep fit_params_pfl_name " + fl).split(None)[1]
                except:
                    associated_pickle = ""

                subprocess.getoutput("rm " + fl)
                bad_inds.append(fl.split("_")[1].replace(".txt", ""))
                print("associated_pickle", associated_pickle)

                subprocess.getoutput("rm " + associated_pickle)
    return bad_inds

find_incomplete = int(sys.argv[1])

try:
    find_par = sys.argv[2]
except:
    find_par = "est_standards_par"
print("finding", find_par)

bad_inds = check_bad(find_incomplete = find_incomplete)

print(" ".join(bad_inds))
