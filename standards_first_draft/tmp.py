import glob
import pyfits
from numpy import *


for file in glob.glob("*SNLS*") + glob.glob("D2wd11.fits"):
    print file

    f = pyfits.open(file, 'update')
    print f[1].data

    """
    c1 = pyfits.Column(name = "WAVELENGTH", array = f[1].data["WAVELENGTH"], format = "D")
    c2 = pyfits.Column(name = "FLUX", array = f[1].data["FLUX"]*1.e-15, format = "D")
                       
    hdu = pyfits.new_table([c1, c2])

    f[1] = hdu

    """
    f.close()

    
