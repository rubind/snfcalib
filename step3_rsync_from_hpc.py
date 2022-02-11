import subprocess
import sys
import tqdm

pwd = subprocess.getoutput("pwd")

f = open("tmp.sh", 'w')
for dr in sys.argv[1:]:
    f.write("cd " + pwd + "/" + dr + '\n')
    f.write("read -n 1 -s\n")
    f.write("rsync -chavzP --stats  drubin@uhhpc.its.hawaii.edu:/home/drubin/supernova_lts/snf-calib/" + dr + "/* .\n")
f.close()
