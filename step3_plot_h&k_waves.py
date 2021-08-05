from FileRead import readcol
import numpy as np
import matplotlib.pyplot as plt
import glob
from FileRead import read_param

for fl in np.sort(glob.glob("filt_iter=3_more_CALSPEC_6-21_not_blinded_fundoffset_NERSC/log*[0-9].txt")):
    wv = read_param(fl, "Wavelength")
    atm_k_0 = read_param(fl, "atm_k_0")

    if np.abs(wv - 3950) < 60:
        plt.subplot(2,1,1)
        plt.plot(wv, atm_k_0, '.', color = 'b')

    if np.abs(wv - 5889.950) < 60:
        plt.subplot(2,1,2)
        plt.plot(wv, atm_k_0, '.', color = 'b')
        

plt.subplot(2,1,1)
plt.axvline(3933.6614) # Air wavelengths, from NIST, L99
plt.axvline(3968.4673)


plt.ylabel("Atm k_0")

plt.subplot(2,1,2)
plt.axvline(5889.950) # Air wavelengths, from NIST, R56
plt.axvline(5895.924)


plt.xlabel("Wavelength")
plt.ylabel("Atm k_0")

plt.savefig("calcium_h&k.pdf", bbox_inches = 'tight')
plt.close()


