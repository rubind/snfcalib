import glob
from astropy.io import fits
import tqdm
import pickle
from FileRead import readcol
import numpy as np
import sys

print("python ../step3A_read_mfr.py 122 apfl7")
fl_key = sys.argv[1]
phot_key = sys.argv[2]


all_data = dict(xs = [], ys = [], fls = [], airmasses = [], objs = [], star_inds = [], zp_inds = [], fluxes = [], dfluxes = [], photos = [], nights = []) # zp_inds is every night if photometric, every image if non-photometric

cur_zp = 0


[all_P_nights] = readcol("../filtered_extractions/Pnights_incomplete.txt", 'a')

for nt in tqdm.tqdm(np.sort(glob.glob("/home/scpdata08/snfactory/snf-0300/sps/snovae/SRBregister/Prod/03-00/[0-9][0-9]/[0-9][0-9][0-9]/"))):
    all_fls = glob.glob(nt + "/*_1_" + fl_key + "_101_03-00_000.list*")

    nt_space = "_".join(nt.split("/")[-3:-1])
    print("nt_space", nt_space)

    if all_P_nights.count(nt_space):
        photo = 1
    else:
        photo = 0
    print("photo", photo)


    for fl in all_fls:
        f = open(fl, 'r')
        lines = f.read().split('\n')
        f.close()
        
        comments = []
        for line in lines:
            if len(line) > 1:
                if line[0] == "#":
                    if line.count(":"):
                        comments.append(line.split(":")[0].replace("#", "").replace(" ", ""))

        print("comments ", comments, len(comments))

        # 10_155_075_003_2_121_106_03-00_000.list 
        fitsfl = fl.replace("_101_03-00_000.list", "_000_03-00_000.fits")

        assert fl != fitsfl

        f = fits.open(fitsfl)
        
        airmass = f[0].header["AIRMASS"]
        OBJECT = f[0].header["OBJECT"]
        f.close()

        for line in lines:
            parsed = line.split(None)
            if len(parsed) > 100:
                all_data["xs"].append(float(parsed[comments.index("x")]))
                all_data["ys"].append(float(parsed[comments.index("y")]))
                all_data["fls"].append(fl)
                all_data["fluxes"].append(float(parsed[comments.index(phot_key)]))
                all_data["dfluxes"].append(float(parsed[comments.index("e" + phot_key)]))
                all_data["star_inds"].append(int(parsed[comments.index("num")]))
                all_data["airmasses"].append(airmass)
                all_data["objs"].append(OBJECT)
                all_data["zp_inds"].append(cur_zp)
                all_data["photos"].append(photo)
                all_data["nights"].append(nt_space)
                
        if photo == 0:
            cur_zp += 1
    
    if photo == 1:
        cur_zp += 1


for key in all_data:
    all_data[key] = np.array(all_data[key])

pickle.dump(all_data, open("all_data_" + fl_key + "_" + phot_key + ".pickle", 'wb'))

