from scipy.interpolate import interp1d
import matplotlib.pyplot as plt
from numpy import *
import pyfits
from FileRead import readcol, writecol
from string import upper
import glob
import sys

vacuum_to_air = array([[3000, 10.*299.914164],
                       [3500, 10.*349.901739],
                       [4000, 10.*399.889025],
                       [4500, 10.*449.876141],
                       [5000, 10.*499.863147],
                       [5500, 10.*549.850077],
                       [6000, 10.*599.836953],
                       [6500, 10.*649.823788],
                       [7000, 10.*699.810591],
                       [8000, 10.*799.784129],
                       [9000, 10.*899.757603],
                       [10000, 10.*999.731031],
                       [11000, 10.*1099.704427],
                       [14000, 10.*1399.624493],
                       [17000, 10.*1699.544453]]
                      )

rindex = vacuum_to_air[:,0]/vacuum_to_air[:,1]

plt.plot(vacuum_to_air[:,0], rindex - 1)
plt.plot(5000, 0)
plt.savefig("index.pdf")
plt.close()

ifn = interp1d(x = vacuum_to_air[:,0], y = vacuum_to_air[:,1], kind = 'linear')
ifnr = interp1d(x = vacuum_to_air[:,0], y = rindex, kind = 'linear')


if len(sys.argv) > 1:
    files = sys.argv[1:]
else:
    files = glob.glob("standards/*ascii")
    
for file in files:
    [l,f] = readcol(file, 'ff')
    inds = where((l >= 3000.)*(l <= 17000.))

    newfl = file[:file.find("/") + 1] + upper(file[file.find("/"):file.find("_")]) + file[file.find("_"):]
    
    writecol(newfl.replace(".ascii", "_air.ascii"), [ifn(l[inds]), f[inds]*ifnr(l[inds])])
    

