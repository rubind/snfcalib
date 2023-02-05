from numpy import *
import matplotlib.pyplot as plt
from telfit import Modeler
# LBLRTM FORTRAN (Line-By-Line Radiative Transfer Model)
import sys
import pickle as pickle
from scipy.ndimage.filters import gaussian_filter1d, convolve1d
from scipy.stats import binned_statistic
from scipy.interpolate import interp1d
from FileRead import readcol, writecol
import tqdm
import subprocess
from astropy.io import fits

def save_img(dat, imname):

    try:
        subprocess.getoutput("rm -f " + imname)
    except:
        subprocess.getoutput("rm -f " + imname)

    fitsobj = fits.HDUList()
    hdu = fits.PrimaryHDU()
    hdu.data = dat
    fitsobj.append(hdu)
    fitsobj.writeto(imname)
    fitsobj.close()


def new_do_bin(xvals, yvals, newbins):
    binedges = 0.5*(newbins[1:] + newbins[:-1])
    binedges = concatenate(([2*binedges[0] - binedges[1]], binedges, [2*binedges[-1] - binedges[-2]]))
    print("binedges ", binedges)
    newvals, NA, NA = binned_statistic(xvals, yvals, statistic = 'mean', bins = binedges)
    print("newvals", len(newvals))
    print("binedges", len(binedges))
    print("newbins", len(newbins))
    return newvals


def run_atm(humidity, airmass, args):
    modeler = Modeler()
    model = modeler.MakeModel(humidity=humidity,
                              pressure=611,
                              lat = 19.8207,
                              alt = alt,
                              angle = arccos(1./airmass)*180./pi,
                              lowfreq=1e7/waveend,
                              highfreq=1e7/wavestart, **args)
    #print(model.x)
    binvals = new_do_bin(model.x*10., model.y, binlambs)
    
    smoothed = gaussian_filter1d(binvals, resl_sigma/binwidth)
    #kernel = ones(int(around(pixel_size/binwidth)), dtype=float64)
    #kernel /= sum(kernel)
    #print "kernel ", kernel

    #pixel_convolved = convolve1d(smoothed, kernel)
    #pixel_convolved = smoothed # Gaussian width includes pixel!
    
    
    return binvals #-2.5*log10(binvals) #-2.5*log10(pixel_convolved) #-2.5*log10(interp1d(binlambs, pixel_convolved, kind = 'linear')(final_lambs))
    


# Set the start and end wavelength, in nm
wavestart = 320.0
waveend = 3000.0
binwidth = 2.93*0.11
resl_sigma = 2.93*1.1
pixel_size = 2.93
binlambs = arange(wavestart*10, waveend*10, binwidth) # 10 samples per width
alt = 4.205

vectors = [concatenate(([0,0], binlambs))]


alt = 0
tmp = run_atm(humidity = 100., airmass = 1., args = {"co2": 0, "o3": 0, "n2o": 0, "co": 0, "ch4": 0, "o2": 0, "no": 0, "so2": 0, "no2": 0, "nh3": 0, "hno3": 0})

alt = 4.205
tmp2 = run_atm(humidity = 100., airmass = 1., args = {"co2": 0, "o3": 0, "n2o": 0, "co": 0, "ch4": 0, "o2": 0, "no": 0, "so2": 0, "no2": 0, "nh3": 0, "hno3": 0})

plt.plot(tmp)
plt.plot(tmp2)
plt.savefig("vs_alt.pdf")
plt.close()


for humidity in tqdm.tqdm(arange(10., 91., 10.)):
    for airmass in arange(1.0, 2.01, 0.1):
        vectors.append(concatenate((
            [humidity, airmass], run_atm(humidity, airmass, {"co2": 0, "o3": 0, "n2o": 0, "co": 0, "ch4": 0, "o2": 0, "no": 0, "so2": 0, "no2": 0, "nh3": 0, "hno3": 0})
                                )))
        print(len(vectors))
vectors = array(vectors)
save_img(vectors, "h2os.fits")


vectors = [concatenate(([0,0], binlambs))]
humidity = 0.
for airmass in tqdm.tqdm(arange(1.0, 3.01, 0.05)):
    vectors.append(concatenate((
        [humidity, airmass], run_atm(humidity, airmass, {"co2": 368.5, "o3": 3.9e-2, "n2o": 0.32, "co": 0.14, "ch4": 1.8, "o2": 2.1e5, "no": 1.1e-19, "so2": 1e-4, "no2": 1e-4, "nh3": 1e-4, "hno3": 5.6e-4})
    )))
    print(len(vectors))
vectors = array(vectors)
save_img(vectors, "nonh2o.fits")

fffffff


"""
plt.plot(binlambs, run_atm(50, 1.2, {}))
plt.plot(binlambs, run_atm(0, 1.2,
                           {"co2": 368.5, "o3": 3.9e-2, "n2o": 0.32, "co": 0.14, "ch4": 1.8, "o2": 2.1e5, "no": 1.1e-19, "so2": 1e-4, "no2": 1e-4, "nh3": 1e-4, "hno3": 5.6e-4}
                       ) + 
         run_atm(50, 1.2,
                           {"co2": 0, "o3": 0, "n2o": 0, "co": 0, "ch4": 0, "o2": 0, "no": 0, "so2": 0, "no2": 0, "nh3": 0, "hno3": 0}
                       ))
plt.show()
"""


alt = 2.635
[final_lambs, NA] = readcol("/Users/rubind/Downloads/SCP15C03_comb1d.dat.txt", 'ff')
wavestart = final_lambs[0]/10. - 5
waveend = final_lambs[-1]/10. + 5
binlambs = arange(wavestart*10, waveend*10, 0.3) # 10 samples per width
for hum in [2., 5., 10., 20., 25., 30., 35., 40., 45., 50., 100., 200.]:
    vec = run_atm(humidity = hum, airmass = 1.2, args = {"co2": 368.5, "o3": 3.9e-2, "n2o": 0.32, "co": 0.14, "ch4": 1.8, "o2": 2.1e5, "no": 1.1e-19, "so2": 1e-4, "no2": 1e-4, "nh3": 1e-4, "hno3": 5.6e-4})
    writecol("water+_%.1f.txt" % hum, [final_lambs, vec])
fdafdsfdsfdsa

#[final_lambs, NA] = readcol("SNLS-D1-2598.ascii", 'ff')
#final_lambs = arange(3200., 12000., 2.)

