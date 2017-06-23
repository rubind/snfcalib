import pyfits
import glob
from FileRead import writecol
import sys
import matplotlib.pyplot as plt
from numpy import *

def NMAD(vals):
    return 1.4826*median(abs(vals - median(vals)))

bad_fls = []

exptimes = []
darktimes = []
exptpipes = []
efftimes = []


for fl in glob.glob("SRBregister/Prod/02-03/*/*/*"):
    print fl
    f = pyfits.open(fl)
    hd = f[0].header
    exptime = hd["EXPTIME"]
    darktime = hd["DARKTIME"]
    exptpipe = hd["EXPTPIPE"]
    efftime = hd["EFFTIME"]
    
    plt.plot(exptime, exptime - darktime, '.', color = 'b')

    exptimes.append(exptime)
    darktimes.append(darktime)
    exptpipes.append(exptpipe)
    efftimes.append(efftime)
    
    if exptime < 19:
        bad_fls.append(fl.split("/")[-1])


exptimes = array(exptimes)
darktimes = array(darktimes)
exptpipes = array(exptpipes)
efftimes = array(efftimes)

print "EXPTIME", median(exptimes - exptpipes), NMAD(exptimes - exptpipes)
print "DARKTIME", median(darktimes - exptpipes), NMAD(darktimes - exptpipes)
print "EFFTIME", median(efftimes - exptpipes), NMAD(efftimes - exptpipes), std(efftimes - exptpipes), abs(efftimes - exptpipes - median(efftimes - exptpipes)).max()


plt.xlabel("EXPTIME")
plt.ylabel("EXPTIME - DARKTIME")
plt.savefig("time.pdf")
plt.close()

for item in sort(unique(exptimes)):
    print item, sum(exptimes == item)

writecol("bad_short.txt", [bad_fls])

