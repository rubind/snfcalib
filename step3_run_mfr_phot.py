import subprocess
import glob
import time
import tqdm


def number_running():
    qstat = subprocess.getoutput("qstat")
    if qstat == "":
        return 0
    else:
        running = int(len(qstat.split('\n')))
    print("jobs running ", running)
    return running

pwd = subprocess.getoutput("pwd")
fls = glob.glob("/home/scpdata08/snfactory/snf-0300/sps/snovae/SRBregister/Prod/03-00/*/*/*_1_122_000_03-??_???.fits")

print(len(fls), "fls found")


files_that_ran = 1

while files_that_ran > 0:
    files_that_ran = 0

    for fl in tqdm.tqdm(fls):
        globstr = "MFR_phot/" + fl.split("/03-00/")[-1].replace(".fits", "_stars.fits")
        
        
        if glob.glob(globstr) == []:

            f = open("run.sh", 'w')
            f.write("cd " + pwd + '\n')
            f.write("python ../mfr_phot.py " + fl + '\n')
            f.close()
        
            while number_running() > 50:
                time.sleep(0.5)

            print(subprocess.getoutput("qsub run.sh"))
            files_that_ran += 1

    while number_running() > 0:
        time.sleep(1)
        print("Waiting for all jobs to be done before checking!")

    print("files_that_ran", files_that_ran)
