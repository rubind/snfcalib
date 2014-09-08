import pyfits
import pylab
from numpy import *


#CRVAL1  =               5098.2                                                  
#CDELT1  =                 2.93                                                  

f = pyfits.open("sps/snovae/SRBregister/Prod/02-00/13/331/13_331_089_003_4_038_100_02-01_000.fits")

crval1 = f[0].header["CRVAL1"]
crdelt1 = f[0].header["CDELT1"]

electrons = f[0].data

lambs = arange(len(electrons)*1.)*crdelt1 + crval1

pylab.plot(lambs,electrons, '.')
pylab.show()

