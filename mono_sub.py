from numpy import *
import subprocess
import time
import sys
import glob


def find_available():

    while 1:
        running = subprocess.getoutput("qstat | grep compute")#.split('\n')
        #running = [item.split(None) for item in running]
        
        print(running)
        
        if subprocess.getoutput("qstat").count("qw") > 0:
            print("Jobs queued!")
            time.sleep(1 + random.randint(0,3))
        else:
            fraction_full = {} # With one more added
            min_fraction_full = 1000.
            for key in nodes:
                fraction_full[key] = float(running.count(key) + 1.)/float(nodes[key])
                min_fraction_full = min(fraction_full[key], min_fraction_full)

            for key in nodes:
                if fraction_full[key] == min_fraction_full and (fraction_full[key] <= 1.):
                    print("Returning ", key)
                    return key
                
            print("No nodes free!")
            time.sleep(10 + random.randint(0, 2))




def run_all_remaining():
    possible_inds_to_run = list(range(0, 2351, int(sys.argv[1])))
    random.shuffle(possible_inds_to_run)
    
    
    ilist = []

    for const in [100, 50, 20, 30, 10, 5, 2, 1]:
        for i in possible_inds_to_run:
            if (i % const == 0) and (ilist.count(i) == 0):
                ilist.append(i)

    assert len(ilist) == len(possible_inds_to_run)

    print("ilist ", ilist)

    anything_to_do = 0
    for i in ilist:
        if glob.glob("log_%04i*.txt" % i) == []:
            print("Didn't find ", i)
            anything_to_do = 1

            for suffix in ["_A", "_B", "_C", "_D", "_E", "_F", "_G", "_H", "_I", "_J"][:clip(rounds_done*2 - 1, 1, 10)]:
                logfl = "log_%04i%s.txt" % (i, suffix)
        

                f = open("calib" + identstr + ".sh", 'w')
                f.write("""cd """ + subprocess.getoutput("pwd") + """
source activate py3
python ../calib_mono.py --ind %i %s --suff %s --iter %i > %s
""" % (i, " ".join(sys.argv[2:]), suffix, n_iter, logfl))
                f.close()
                
                node = find_available()
                print(subprocess.getoutput("qsub -l h=" + node + " calib" + identstr + ".sh"))
                #print commands.getoutput("qsub -l mem=7000 calib.sh")                                                                                                   
                #print commands.getoutput("qsub -l num_proc=4 calib.sh")
                #print commands.getoutput("qsub -l mem=7000 calib.sh")
                time.sleep(5)
        else:
            print("Found ", i)
    
    return anything_to_do


def check_bad():
    for fl in glob.glob("log_[0-9][0-9][0-9][0-9]*.txt"):
        print(fl + ":")
        lines = subprocess.getoutput("grep est_standards_par " + fl + " | grep '\['").split('\n')
    
        if len(lines) > 1:
            lines = array([float(item.split(None)[-1]) for item in lines])
    
            if any(lines > 1.05) or all(isnan(lines)):
                print("Bad! ", "*"*42, fl)
                associated_pickle = subprocess.getoutput("grep fit_params_pfl_name " + fl).split(None)[1]
                subprocess.getoutput("rm " + fl)
                print("associated_pickle", associated_pickle)

                subprocess.getoutput("rm " + associated_pickle)

print("python ../mono_sub.py 1 20 --uncmod 2 --fitflat 1 --fitnight 0 --fitseeing 0 --fitsflux 0 --fitxy 0 --fitdxdy 0 --lightpickles 0 --applyshutter 0 --lognotlinearflux 1 --fitE0 0 --atmlim -0.2 --dumpstandata 1  --fitfundoffsets 1  --averagenotindex 0 --fitsecondorder 0 --fittemp 1")

rounds_done = 0
anything_to_do = 1
identstr = "%02i" % random.randint(100)
n_iter = 4000
scale_jobs = float(sys.argv[1])
print("sys.argv", sys.argv)
del sys.argv[1]
print("sys.argv", sys.argv)


nodes = {#"compute-0-0": int(around(2*scale_jobs)),
    "compute-0-1": int(around(2*scale_jobs)),
    "compute-0-2": int(around(2*scale_jobs)),
    "compute-2-1": int(around(8*scale_jobs)),
    "compute-2-2": int(around(4*scale_jobs))
    }


#print commands.getoutput("rm -fv log_[0-9][0-9][0-9][0-9]_?.txt") Commenting out, as sometimes want to resume, not start from scratch



while anything_to_do:
    anything_to_do = run_all_remaining()

    while subprocess.getoutput("qstat | grep rubind | grep calib" + identstr) != "":
        print("Waiting for jobs to finish...")
        time.sleep(60)
    check_bad()
    rounds_done += 1
    n_iter += 250


print("Done with sampling!")

f = open("plot.sh", 'w')

f.write("""cd """ + subprocess.getoutput("pwd") + """
python ../plot_mono_resid.py 1 %i > log_resid.txt""" % int(sys.argv[1]))
f.close()

print("Don't forget to clean up any duplicate runs!")
print("qsub -l h=compute-2-1 plot.sh")

subprocess.getoutput('echo "Done sampling ' + subprocess.getoutput("pwd") + '" | mailx -s "Done" davidrubinlbl@gmail.com')
