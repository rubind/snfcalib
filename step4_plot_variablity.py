from FileRead import readcol, read_param, writecol
import numpy as np
import glob
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d
from scipy.stats import scoreatpercentile
import multiprocessing
multiprocessing.set_start_method("fork")
import pystan
import pickle

def initfn():
    return dict(a = 0., b = np.mean(Vmags[good_inds]), sig = 0.01 + 0.01*np.random.random())

stan_code = """
data {
    int N_obs;
    vector [N_obs] x;
    vector [N_obs] y;

    int N_mod;
    vector [N_mod] mod_x;
}

parameters {
    real a;
    real b;
    real <lower = 0.002, upper = 0.05> sig;
}

transformed parameters {
    vector [N_mod] mod_y;
    mod_y = a*mod_x + b;
}

model {
    y ~ student_t(7., a*x + b, sig);
}
"""


def get_NMAD(vals):
    return 1.4826*np.median(np.abs(vals - np.median(vals)))


def get_AB_mag(waves, fluxes):
    ifn = interp1d(waves, fluxes, kind = 'linear')
    
    int_waves = np.arange(5200,6289+1, 1.)
    
    return -2.5*np.log10(
        (int_waves*ifn(int_waves)).sum() / (0.10884806248/int_waves).sum()
        ) + 15*2.5

for star, period in [["BD+174708", 219.19], ["EG131", 1e6]]:#[["HD37725", 1e6], ["Feige56", 1e6], ["BD+174708", 219.19], ["LTT377", 999.87], ["BD+75325", 1e6], ["EG131", 1e6]]:
    #fls = np.sort(glob.glob("filt_iter=3_more_CALSPEC_6-21_not_blinded_fundoffset_bin40_more_tertiaries_NERSC/calibrated_spectra/" + star + ":*"))
    #if len(fls) == 0:
    #    fls = np.sort(glob.glob("filt_iter=3_more_CALSPEC_noHD_6-21_EG131_tertiary_not_blinded_fundoffset_INSTTEMP_every20/calibrated_spectra/" + star + ":*"))

    fls = np.sort(glob.glob("*tertiary_not_blinded_fundoffset_INSTTEMP*/calibrated_spectra/" + star + ":*"))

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
        
    plt.figure(figsize = (8, 18))
    plt.subplot(3,1,1)
    plt.scatter(dates, Vmags)
    plt.axhline(np.median(Vmags))
    xlim = plt.xlim()
    plt.ylabel("AB $V$ Magnitude")
    good_inds = np.where(1 - np.isinf(Vmags) - np.isnan(Vmags))
    plt.title("RMS %.3f NMAD %.3f" % (np.std(Vmags[good_inds], ddof=1), get_NMAD(Vmags[good_inds])))

    writecol(star + "_AB_mag.txt", [dates[good_inds], Vmags[good_inds]])

    try:
        sm, sc = pickle.load(open("stan.pickle", 'rb'))
        if sc != stan_code:
            time_to_raise
    except:
        sm = pystan.StanModel(model_code=stan_code)
        pickle.dump([sm, stan_code], open("stan.pickle", 'wb'))

    mod_x = np.linspace(xlim[0], xlim[1], 100)
    fit = sm.sampling(data=dict(N_obs = len(dates[good_inds]), x = (dates[good_inds] - np.mean(dates[good_inds]))/365.24, y = Vmags[good_inds],
                                N_mod = len(mod_x), mod_x = (mod_x - np.mean(dates[good_inds]))/365.24), iter=5000, chains=4, init = initfn)
    fit_params = fit.extract(permuted = True)
    print(fit)
    
    plt.fill_between(mod_x, np.median(fit_params["mod_y"], axis = 0) - np.std(fit_params["mod_y"], axis= 0),
                     np.median(fit_params["mod_y"], axis= 0) + np.std(fit_params["mod_y"], axis= 0), alpha = 0.2, label = "slope: %.3g +- %.3g" % (np.median(fit_params["a"]), np.std(fit_params["a"])))

    plt.legend(loc = 'best')

    plt.subplot(3,1,2)
    plt.scatter(dates % period, Vmags)
    plt.axhline(np.median(Vmags))
    plt.title("Phased with Period %.2f" % period)



    if len(dates) > 100:
        nbins = 20
    elif len(dates) > 10:
        nbins = 5
    else:
        nbins = 0
    
    if nbins > 0:
        plt.subplot(3,1,3)
        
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


