import glob
import pyfits
import pylab
from numpy import *

for stand in ["GD153", "GD71", "G191B2B"]:
    for night in ["13/329", "13/331"]:
        for fl in glob.glob("../sps/snovae/SRBregister/Prod/02-00/" + night + "/*.fits"):
            
            f = pyfits.open(fl)
            
            if f[0].header["OBJECT"] == stand:
                pylab.plot(f[0].header["CRVAL1"] + arange(len(f[0].data)*1.)*f[0].header["CDELT1"], f[0].data, label = stand + ", airmass=%.3f" % f[0].header["AIRMASS"])
                
                pylab.legend(loc = 'best')
                pylab.yscale('log')
        pylab.title(night)

        pylab.show()
        pylab.close()
