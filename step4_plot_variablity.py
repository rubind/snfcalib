from FileRead import readcol, read_param
import numpy as np
import glob
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d
from scipy.stats import scoreatpercentile

def get_AB_mag(waves, fluxes):
    ifn = interp1d(waves, fluxes, kind = 'linear')
    
    int_waves = np.arange(5200,6289+1, 1.)
    
    return -2.5*np.log10(
        (int_waves*ifn(int_waves)).sum() / (0.10884806248/int_waves).sum()
        ) + 15*2.5

for star in ["HD37725", "Feige56", "BD+174708", "LTT377", "BD+75325"]:
    fls = np.sort(glob.glob("filt_iter=3_more_CALSPEC_6-21_not_blinded_fundoffset_bin40_more_tertiaries_NERSC/calibrated_spectra/" + star + ":*"))

    dates = []
    Vmags = []

    for fl in fls:
        [waves, fluxes] = readcol(fl, 'ff')
        f = open(fl, 'r')
        lines = f.read().split(None)
        f.close()
        
        assert lines[0] == "#date"

        dates.append(float(lines[1]))
        Vmags.append(get_AB_mag(waves, fluxes))

    dates = np.array(dates)
    Vmags = np.array(Vmags)
        
    plt.figure(figsize = (8, 12))
    plt.subplot(2,1,1)
    plt.scatter(dates, Vmags)
    plt.axhline(np.median(Vmags))
    xlim = plt.xlim()
    plt.ylabel("AB $V$ Magnitude")

    plt.subplot(2,1,2)

    if len(dates) > 100:
        nbins = 20
    elif len(dates) > 10:
        nbins = 5
    else:
        nbins = 2
        
    bins = scoreatpercentile(dates, np.linspace(0, 100, nbins+1))
    bins[0] -= 1e-3
    bins[-1] += 1e-3

    biny = []
    for i in range(len(bins) - 1):
        inds = np.where((dates >= bins[i])*(dates < bins[i+1]))
        biny.append(np.median(Vmags[inds]))
        plt.plot(bins[i:i+2], [biny[-1]]*2, color = 'b')
    plt.axhline(np.median(Vmags))
    plt.xlim(xlim)
    plt.xlabel("Julian Date")
    plt.ylabel("AB $V$ Magnitude")
    
    plt.savefig("variability_" + star + ".pdf", bbox_inches = 'tight')
    plt.close()


        
