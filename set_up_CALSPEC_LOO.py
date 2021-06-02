import subprocess
import glob
import sys

def do_it(cmd):
    print(cmd)
    print(subprocess.getoutput(cmd))


#standards = glob.glob("filt_iter=3_more_CALSPEC_9-19_not_blinded_fundoffset_average40/stand*t/*txt")
#standards = [item.split("/")[-1].split(".txt")[0] for item in standards]


orig_dir = sys.argv[1]

standards = subprocess.getoutput("grep fund_standard_list " + orig_dir + "/paramfile.txt").split(None)[1:]

print(standards, len(standards))


f = open(orig_dir + "/paramfile.txt", 'r')
orig_lines = f.read().split('\n')
f.close()

subprocess.getoutput("mkdir LOO_CALSPEC")


f_all = open("run.sh", 'w')
pwd = subprocess.getoutput("pwd")




for standard in standards:
    wd = "LOO_" + standard + "_" + orig_dir + "/"
    assert len(wd.split(None)) == 1

    do_it("rm -fr " + wd)
    do_it("mkdir -p " + wd)

    lines = []
    for line in orig_lines:
        parsed = line.split(None)
        if parsed.count(standard):
            del parsed[parsed.index(standard)]
            lines.append(" ".join(parsed))
        else:
            lines.append(line)
    
    f = open(wd + "/paramfile.txt", 'w')
    f.write('\n'.join(lines))
    f.close()

    for fl in ["bad_fits_files.txt", "cuts_to_apply.txt"]:
        do_it("cp filt_iter=3_more_CALSPEC_9-19_not_blinded_fundoffset_average40/" + fl + " " + wd)
    f_all.write("cd " + pwd + "/" + wd + '\n')
    f_all.write("python ../calib.py paramfile.txt > log_read.txt \n")
f_all.close()

