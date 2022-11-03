import tqdm
import glob
from astropy.io import fits
import numpy as np
from scipy.stats import scoreatpercentile
from FileRead import format_file

all_RA_Dec_obj = []
all_obj_exptime = []
all_obj_SNR = []

for fl in tqdm.tqdm(glob.glob("filtered_extractions/Gregs_set/03-03/*/*/*")):
    
    f = fits.open(fl)

    SNR = f[0].data/np.sqrt(f[1].data)

    if np.median(SNR) > 20:
        RA = f[0].header["RA"]
        Dec = f[0].header["DEC"]
        obj = f[0].header["OBJECT"]
        all_obj_exptime.append([f[0].header["OBJECT"], f[0].header["EFFTIME"]])
        all_obj_SNR.append([obj, np.median(SNR)])

        found = 0
        for i in range(len(all_RA_Dec_obj)):
            if all_RA_Dec_obj[i][2] == obj:
                if Dec[:4] == all_RA_Dec_obj[i][1][:4]:
                    found = 1
        if found == 0:
            parsed = [float(item) for item in RA.split(":")]
            RAdeg = (360./24.)*(parsed[0] + parsed[1]/60. + parsed[2]/3600.)

            parsed = [float(item) for item in Dec.split(":")]
            Decdeg = np.abs(parsed[0]) + parsed[1]/60. + parsed[2]/3600.
            if Dec.count("-"):
                the_sign = -1.
            else:
                the_sign = 1.
            Decdeg *= the_sign

            all_RA_Dec_obj.append([RA, Dec, obj, str(RAdeg), str(Decdeg)])

    f.close()

all_obj_exptime = np.array(all_obj_exptime)
all_obj_SNR = np.array(all_obj_SNR)


f = open("all_RA_Dec_obj.txt", 'w')
f.write("#RA Dec Star RA Dec MedianExp 10%Exp 90%Exp MedianSNR\n")
for item in all_RA_Dec_obj:
    inds = np.where(all_obj_exptime[:,0] == item[2])
    median_exp = np.median(np.array(all_obj_exptime[:,1][inds], dtype=np.float64))
    median_SNR = np.median(np.array(all_obj_SNR[:,1][inds], dtype=np.float64))
    low10 = scoreatpercentile(np.array(all_obj_exptime[:,1][inds], dtype=np.float64), 10.)
    high90 = scoreatpercentile(np.array(all_obj_exptime[:,1][inds], dtype=np.float64), 90.)



    f.write(" ".join(item) + ' ' + str(median_exp) + ' ' + str(low10) + ' ' + str(high90) + ' ' + str(median_SNR) + '\n')
f.close()

format_file("all_RA_Dec_obj.txt")
