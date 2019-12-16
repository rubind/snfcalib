import glob
import subprocess
import numpy as np

def check_bad():
    bad_inds = []

    for fl in glob.glob("log_[0-9][0-9][0-9][0-9]*.txt"):
        print(fl + ":")
        lines = subprocess.getoutput("grep est_standards_par " + fl + " | grep '\['").split('\n')
    
        if len(lines) > 1:
            lines = np.array([float(item.split(None)[-1]) for item in lines])
    
            if any(lines > 1.05) or all(np.isnan(lines)):
                print("Bad! ", "*"*42, fl)
                associated_pickle = subprocess.getoutput("grep fit_params_pfl_name " + fl).split(None)[1]
                subprocess.getoutput("rm " + fl)
                bad_inds.append(fl.split("_")[1].replace(".txt", ""))
                print("associated_pickle", associated_pickle)

                subprocess.getoutput("rm " + associated_pickle)
    return bad_inds

bad_inds = check_bad()

print(" ".join(bad_inds))
