from numpy import *
import glob
import subprocess
from FileRead import readcol
import sys

def do_it(cmd):
    print(cmd)
    print(subprocess.getoutput(cmd))
    

if len(sys.argv) == 1:
    key_to_grep = "est_standards"
else:
    key_to_grep = sys.argv[1]

print("key_to_grep", key_to_grep)
    

for ind in arange(0., 2400.):
    globs = glob.glob("log_%04i_?.txt" % ind)


    if len(globs) > 1:
        lowest_eff = 1e100
        best_fl = None

        for fl in globs:
            grepout = subprocess.getoutput("grep " + key_to_grep + " " + fl + " | grep '  '").split('\n')
            
            for line in grepout:
                parsed = line.split(None)
                
                if parsed[-1] != "nan":
                    if float(parsed[-2]) < lowest_eff:
                        lowest_eff = float(parsed[-2])
                        best_fl = fl

        
        print(ind, lowest_eff, "best_fl", best_fl)
        target_fl = best_fl[:-6] + ".txt"
        print("target:", target_fl)


        for fl in globs:
            if fl != best_fl:
                pfl = subprocess.getoutput("grep fit_params_pfl_name " + fl).split(None)[1]
                print(fl, pfl)
                do_it("rm -f " + pfl) # pickle_files/pickle_0600_wv=4726.680_A.txt
                do_it("rm -f " + fl) # log_2080_A.txt                                                                                            

        pfl = subprocess.getoutput("grep fit_params_pfl_name " + best_fl).split(None)[1]
        do_it("mv -f " + best_fl + " " + target_fl)
        do_it("mv -f " + pfl + " " + pfl[:-6] + ".txt")
    elif len(globs) == 1:
        fl = globs[0]
        pfl = subprocess.getoutput("grep fit_params_pfl_name " + fl).split(None)[1]

        do_it("mv -f " + fl + " " + fl[:-6] + ".txt")
        do_it("mv -f " + pfl + " " + pfl[:-6] + ".txt")

