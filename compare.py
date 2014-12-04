import pyfits
import pylab
from numpy import *

def plot_file(fl, label):
    f = pyfits.open(fl)
    pylab.plot(f[0].data, label = label)
    f.close()

pylab.subplot(1,2,1)
plot_file("test_snls_calibration_priors/stdExtractedWithPriors/13/331/spec_P13_331_091_003_17_B.fits", "SNLS-D2-5109, prior")
plot_file("sps/snovae/SRBregister/Prod/02-00/13/331/13_331_091_003_4_038_100_02-01_000.fits", "SNLS-D2-5109, no prior")
pylab.title("Blue")
pylab.legend(loc = 'best')

pylab.subplot(1,2,2)
plot_file("test_snls_calibration_priors/stdExtractedWithPriors/13/331/spec_P13_331_091_003_17_R.fits", "SNLS-D2-5109, prior")
plot_file("sps/snovae/SRBregister/Prod/02-00/13/331/13_331_091_003_2_038_100_02-01_000.fits", "SNLS-D2-5109, no prior")
pylab.title("Red")
pylab.legend(loc = 'best')

pylab.show()

