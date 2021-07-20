import glob
from FileRead import readcol, read_param
import subprocess
import tqdm
from astropy.io import fits

def write_paramfile(wd, files, orig_lines):
    all_objs = []
    for fl in tqdm.tqdm(files):
        f = fits.open(fl)
        all_objs.append(f[0].header["OBJECT"])
        f.close()

    all_objs = list(set(all_objs))

    new_lines = orig_lines.split('\n')

    for i in range(len(new_lines)):
        if new_lines[i].count("calibrate_these_targets") == 1 or new_lines[i].count("fund_standard_list") == 1:
            parsed = new_lines[i].split(None)
            for j in range(1, len(parsed))[::-1]:
                if all_objs.count(parsed[j]) == 0:
                    print("Couldn't find", parsed[j])
                    del parsed[j]
            new_lines[i] = " ".join(parsed)

        if new_lines[i].count("input_files") == 1:
            new_lines[i] = "input_files\tfits_fls/*/*/*"


    f = open(wd + "/paramfile.txt", 'w')
    f.write('\n'.join(new_lines))
    f.close()

    f = open(wd + "/bad_fits_files.txt", 'w')
    f.close()

    f = open(wd + "/cuts_to_apply.txt", 'w')
    f.write("ALTITUDE25 91 SL RB\n")
    f.close()


def do_it(cmd):
    print(cmd)
    print(subprocess.getoutput(cmd))

def filter_bad(these_files, bad_files):
    for i in tqdm.tqdm(range(len(these_files))[::-1]):
        found = 0
        for item in bad_files:
            if these_files[i].count(item) == 1:
                found = 1
        if found == 1:
            del these_files[i]
    return these_files


def match_files(fls1, fls2):
    for i in tqdm.tqdm(range(len(fls1))[::-1]):
        fl1 = fls1[i].split("/")[-1][:20]

        found = 0
        for j in range(len(fls2)):
            fl2 = fls2[j].split("/")[-1][:20]
            
            if fl1 == fl2:
                found = 1
               
        if found == 0:
            del fls1[i]
    return fls1


    
param_files = ["data_selection_iter=5_maxcent=4_allfund_NOTBLINDED/paramfile.txt", "filt_iter=3_more_CALSPEC_6-21_not_blinded_fundoffset_bin40_NERSC/paramfile.txt"]

f = open(param_files[1], 'r')
orig_lines = f.read()
f.close()

input("Erasing old directories. Enter to continue.")

do_it("rm -fr old_PSF_CALSPEC_6-21")
do_it("mkdir old_PSF_CALSPEC_6-21")

do_it("rm -fr new_PSF_CALSPEC_6-21")
do_it("mkdir new_PSF_CALSPEC_6-21")


files_old = glob.glob(read_param(param_files[0], "input_files").replace("../", ""))
files_new = glob.glob(read_param(param_files[1], "input_files").replace("../", ""))

print("files_old", len(files_old))
print("files_new", len(files_new))


[bad_files_old] = readcol(param_files[0].split("/")[0] + "/" + read_param(param_files[0], "bad_list_file"), 'a')
[bad_files_new] = readcol(param_files[1].split("/")[0] + "/" + read_param(param_files[1], "bad_list_file"), 'a')

print("bad_files_old", len(bad_files_old))
print("bad_files_new", len(bad_files_new))

files_old = filter_bad(files_old, bad_files_old)
files_new = filter_bad(files_new, bad_files_new)

print("files_old", len(files_old))
print("files_new", len(files_new))


files_old = match_files(files_old, files_new)

print("files_old", len(files_old))
print("files_new", len(files_new))

files_new = match_files(files_new, files_old)

print("files_old", len(files_old))
print("files_new", len(files_new))

print("files_old", files_old[:5])
print("files_new", files_new[:5])

for item in tqdm.tqdm(files_old):
    wd = "old_PSF_CALSPEC_6-21/fits_fls/" + "/".join(item.split("/")[-3:-1])
    do_it("mkdir -p " + wd)
    do_it("cp " + item + " " + wd)

write_paramfile("old_PSF_CALSPEC_6-21", files_old, orig_lines)


for item in tqdm.tqdm(files_new):
    wd = "new_PSF_CALSPEC_6-21/fits_fls/" + "/".join(item.split("/")[-3:-1])
    do_it("mkdir -p " + wd)
    do_it("cp "+ item + " " + wd)

write_paramfile("new_PSF_CALSPEC_6-21", files_new, orig_lines)

