from DavidsNM import miniLM_new, miniNM_new, save_img, save_patches
import multiprocessing
multiprocessing.set_start_method("fork")
from matplotlib import use
use("PDF")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
import astropy.wcs
import lacosmic
import pickle
import sys
import subprocess
import sep
import pystan
import glob
import tqdm
from scipy.stats import scoreatpercentile

def initfn():
    print("InitFN!")
    return dict(fwhmxs = np.random.random() + 6,
                fwhmys = np.random.random() + 6,
                betas = np.random.random() + 4,
                ampls = np.clip(np.sum(stan_data["fluxes"]), 100, 1e8),
                dx0 = np.random.normal()*0.25,
                dy0 = np.random.normal()*0.25,
                )

stan_code = """
data {
    int patch;

    matrix [patch, patch] fluxes;
    matrix [patch, patch] dfluxes;
    matrix [patch, patch] xs;
    matrix [patch, patch] ys;

    real xcent;
    real ycent;
}

parameters {
    real <lower = 1, upper = 30> fwhmx;
    real <lower = 1, upper = 30> fwhmy;
    real <lower = 1.2, upper = 20> beta;
    real <lower = 0> ampl;

    real dx0;
    real dy0;
}

transformed parameters {
    matrix [patch, patch] model_flux;
    real sky_est;
    matrix [patch, patch] r2;

    real x0;
    real y0;

    real alphx;
    real alphy;

    x0 = xcent + dx0;
    y0 = ycent + dy0;

    alphx = fwhmx/(2. * sqrt(2^(1/beta) - 1.));
    alphy = fwhmy/(2. * sqrt(2^(1/beta) - 1.));

    r2 = (xs - x0) .* (xs - x0) / (alphx^2) + 
         (ys - y0) .* (ys - y0) / (alphy^2);

    model_flux = ampl*(beta - 1.)*exp(-beta*log(1. + r2)) / (3.1415926535*alphx*alphy);
    sky_est = sum((fluxes - model_flux) ./ (dfluxes .* dfluxes)) / sum(1 ./ (dfluxes .* dfluxes) );
    model_flux += sky_est;
}

model {
    for (j in 1:patch) {
        fluxes[j] ~ normal(model_flux[j], dfluxes[j]);
    }
    
    dx0 ~ normal(0, 5);
    dy0 ~ normal(0, 5);
}

"""

def NMAD(vals):
    return 1.4826*np.median(np.abs(vals - np.median(vals)))

def modelfn(P, passdata):
    fluxes, dfluxes, xs, ys = passdata[0]
    the_mod = P[0]*0.5**(  4*((xs - P[1])/P[3])**2. + 4*((ys - P[2])/P[4])**2  )
    weights = 1./dfluxes**2.

    the_sky = np.sum(weights*(fluxes - the_mod))/ np.sum(weights)
    the_mod += the_sky
    return the_mod

def chi2fn(P, passdata):
    if P[3] < 0.5 or P[4] < 0.5:
        return 1e100

    fluxes, dfluxes, xs, ys = passdata[0]
    the_mod = modelfn(P, passdata)

    return np.sum(  ((fluxes - the_mod)/dfluxes)**2.  )


fitsprefix = sys.argv[1]
night = fitsprefix.split("/")[-1][:6]


verbose = len(sys.argv) > 2

fitsfls = glob.glob(fitsprefix + "*.fits")
print("fitsfls", fitsfls)


stan_data = dict(n_stars = 0, patch = 31, fluxes = [], dfluxes = [], xs = [], ys = [], xcent = [], ycent = [])
all_data = dict(images = [], airmasses = [], nights = [], objects = [], exptimes = [], JDs = [])

all_good_cutouts = []
all_bad_cutouts = []

for fitsfl in fitsfls:
    f = fits.open(fitsfl)
    dat = f[0].data*1.
    dat_orig = f[0].data*1.

    for i in range(len(dat[0])):
        if any(dat_orig[:,i] != 0):
            dat[:,i] -= np.median(dat[:,i][dat_orig[:,i] != 0])

    dat -= sep.Background(dat, fw = 2, fh = 2, bw=64, bh=64)
    if verbose:
        save_img(dat, "dat.fits")

    sky_nmad = NMAD(dat[dat_orig != 0])

    print("sky_nmad", sky_nmad)
    dat, CRmask = lacosmic.lacosmic(dat, contrast = 1.0, cr_threshold = 10, neighbor_threshold = 2, effective_gain = 1.0, readnoise = sky_nmad)

    #wcs = astropy.wcs.WCS(f[0].header)
    airmass = f[0].header["AIRMASS"]
    exptime = f[0].header["EFFTIME"]
    obj = f[0].header["OBJECT"]
    jd = f[0].header["JD"]
    f.close()

    print("CRmask ", CRmask.sum())

    xs, ys = np.meshgrid(np.arange(len(dat[0]), dtype=np.float64) + 1., np.arange(len(dat), dtype=np.float64) + 1.)

    uncs = np.sqrt(np.abs(dat) + sky_nmad**2.)

    print("sky_nmad", sky_nmad)
    inds = np.where(dat > sky_nmad*8.)


    for i, j in zip(inds[0], inds[1]):
        if i > 15 and i < len(dat) - 15 and j > 15 and j < len(dat[0]) - 15:
            subdat = dat[i-15:i+16, j-15:j+16]
            subdat_orig = dat_orig[i-15:i+16, j-15:j+16] # No sky subtraction or CR rejection

            if (subdat_orig == 0).sum() < 150:
                if dat[i,j] == subdat.max():
                    if dat[i,j] < 60000:
                        subCR = CRmask[i-3:i+4, j-3:j+4]
                        if (subCR == 1).sum() == 0:
                            print(i,j)
                            #f.write("circle(%i,%i,10)\n" % (j+1, i+1))

                            subx = xs[i-15:i+16, j-15:j+16]
                            suby = ys[i-15:i+16, j-15:j+16]
                            subuncs = uncs[i-15:i+16, j-15:j+16]

                            P, F, NA = miniNM_new(ministart = [np.max(subdat)*10., j+1, i+1, 5., 5.],
                                                  miniscale = [np.max(subdat), 0, 0, 0, 0],
                                                  chi2fn = chi2fn, passdata = [subdat, subuncs, subx, suby], verbose = False, compute_Cmat = False)

                            P, F, NA = miniNM_new(ministart = P,
                                                  miniscale = [P[0]/10., 1., 1., 1., 1.],
                                                  chi2fn = chi2fn, passdata = [subdat, subuncs, subx, suby], verbose = False, compute_Cmat = False)

                            old_n_stars = stan_data["n_stars"]

                            if P[3] > 2.5 and P[4] > 2.5 and P[3] < 40 and P[4] < 40:
                                try:
                                    P, F, Cmat = miniNM_new(ministart = [np.max(subdat)*10., j+1, i+1, 5., 5.],
                                                            miniscale = [np.max(subdat), 0, 0, 0, 0],
                                                            chi2fn = chi2fn, passdata = [subdat, subuncs, subx, suby], verbose = False, compute_Cmat = True)
                                    Cmat[0,0]
                                    good_fit = 1
                                except:
                                    pass

                                if good_fit:
                                    if P[0]/np.sqrt(Cmat[0,0]) > 10:
                                        all_good_cutouts.append(np.concatenate((subdat, modelfn(P, [[subdat, subuncs, subx, suby]]))))
                                        
                                        stan_data["n_stars"] += 1
                                        stan_data["fluxes"].append(subdat)
                                        stan_data["dfluxes"].append(subuncs)
                                        stan_data["xs"].append(subx)
                                        stan_data["ys"].append(suby)
                                        stan_data["xcent"].append(np.median(subx))
                                        stan_data["ycent"].append(np.median(suby))
                            
                                        all_data["images"].append(fitsfl)
                                        all_data["airmasses"].append(airmass)
                                        all_data["nights"].append(night)
                                        all_data["objects"].append(obj)
                                        all_data["exptimes"].append(exptime)
                                        all_data["JDs"].append(jd)


                            if stan_data["n_stars"] == old_n_stars:
                                all_bad_cutouts.append(np.concatenate((subdat, modelfn(P, [[subdat, subuncs, subx, suby]]))))
                            



for key in all_data:
    all_data[key] = np.array(all_data[key])

if verbose:
    save_patches(all_good_cutouts, "all_good_cutouts.fits")
    save_patches(all_bad_cutouts, "all_bad_cutouts.fits")


try:
    sm, sc = pickle.load(open("photometry_stan.pickle", 'rb'))
    if sc != stan_code:
        time_to_raise
except:
    sm = pystan.StanModel(model_code=stan_code)
    pickle.dump([sm, stan_code], open("photometry_stan.pickle", 'wb'))

if verbose:
    print(stan_data["fluxes"])
    save_patches(stan_data["fluxes"], "stan_data_fluxes.fits")

all_fit_params = dict(xs = [], ys = [], betas = [], fwhmxs = [], fwhmys = [], fluxes = [], dfluxes = [],
                      all_resids = [], all_models = [], all_fluxes = [], fit_converged = [])


for i in tqdm.trange(stan_data["n_stars"]):
    this_stan_data = {}
    for key in ["fluxes", "dfluxes", "xs", "ys", "xcent", "ycent"]:
        this_stan_data[key] = stan_data[key][i]
    this_stan_data["patch"] = len(this_stan_data["fluxes"])

    enough_samples = 0
    iter_to_run = 1500

    while enough_samples == 0 and iter_to_run < 5000:

        fit = sm.sampling(data=this_stan_data, iter=iter_to_run, chains=4, refresh = 100, init = initfn)
        fit_params = fit.extract(permuted = True)

        if verbose:
            save_img(np.median(fit_params["model_flux"], axis = 0), "model_flux.fits")
            print(fit)
            plt.hist(fit_params["lp__"], bins = 30)
            print("S/N", np.median(fit_params["ampl"])/NMAD(fit_params["ampl"]))

        lp_range = scoreatpercentile(fit_params["lp__"], [80, 99]) # +2.33 sigma vs +0.788 = 1.5 sigma

        min_lp = lp_range[0] - (lp_range[1] - lp_range[0])*4 # About -5 sigma
        good_inds = np.where(fit_params["lp__"] > min_lp)

        for key in ["model_flux", "fwhmx"]:
            print(key, fit_params[key].shape)

        for key in fit_params:
            fit_params[key] = fit_params[key][good_inds]

        for key in ["model_flux", "fwhmx"]:
            print(key, fit_params[key].shape)

        if len(fit_params["lp__"]) > iter_to_run*0.75: # 1.5 good chains
            enough_samples = 1
        else:
            iter_to_run += 1000
            if verbose:
                plt.close() # Throw that histogram away!


    if verbose:
        print("S/N", np.median(fit_params["ampl"])/NMAD(fit_params["ampl"]))
        plt.axvline(min_lp)
        plt.savefig("lp_hist.pdf")
        plt.close()
        pickle.dump(fit_params, open("fit_params.pickle", 'wb'))

    all_fit_params["xs"].append(np.median(fit_params["x0"]))
    all_fit_params["ys"].append(np.median(fit_params["y0"]))
    all_fit_params["betas"].append(np.median(fit_params["beta"]))
    all_fit_params["fwhmxs"].append(np.median(fit_params["fwhmx"]))
    all_fit_params["fwhmys"].append(np.median(fit_params["fwhmy"]))
    all_fit_params["fluxes"].append(np.median(fit_params["ampl"]))
    all_fit_params["dfluxes"].append(NMAD(fit_params["ampl"]))
    all_fit_params["all_models"].append(np.median(fit_params["model_flux"], axis = 0))
    all_fit_params["all_fluxes"].append(this_stan_data["fluxes"])
    all_fit_params["all_resids"].append(this_stan_data["fluxes"] - all_fit_params["all_models"][-1])
    all_fit_params["fit_converged"].append(enough_samples)



for image in np.unique(all_data["images"]):
    this_data = {}

    for key in all_data:
        this_data[key] = []

    for key in all_fit_params:
        this_data[key] = []

    assert len(all_data["images"]) == len(all_fit_params["xs"])
    assert len(all_data["images"]) == len(stan_data["fluxes"])
    patches = []

    for i in range(len(all_data["images"])):
        if all_data["images"][i] == image:

            if ((all_fit_params["fit_converged"][i] == 1)
                and (all_fit_params["fluxes"][i]/all_fit_params["dfluxes"][i] > 10.)
                and (all_fit_params["fwhmxs"][i] > 1.2)
                and (all_fit_params["fwhmxs"][i] < 29)
                and (all_fit_params["fwhmys"][i] > 1.2)
                and (all_fit_params["fwhmys"][i] < 29)):

                for key in all_data:
                    this_data[key].append(all_data[key][i])

                for key in all_fit_params:
                    this_data[key].append(all_fit_params[key][i])
                good_obs = 1
                
            else:
                good_obs = 0
                
            patches.append(np.concatenate((all_fit_params["all_fluxes"][i]*(good_obs*2. - 1.),
                                           all_fit_params["all_models"][i]*(good_obs*2. - 1.),
                                           all_fit_params["all_resids"][i]*(good_obs*2. - 1.)
                                       )))

            patches[-1][-2:,-4:] *= 0.
            patches[-1][-1,-1] = all_fit_params["fluxes"][i]/all_fit_params["dfluxes"][i]
            patches[-1][-1,-2] = all_fit_params["fwhmxs"][i]
            patches[-1][-1,-3] = all_fit_params["fwhmys"][i]


    wd = "MFR_phot/" + "/".join(night.split("_")) + "/"
    subprocess.getoutput("mkdir -p " + wd)

    pfl_name = image.split("/")[-1].replace(".fits", ".pickle")
    starfl_name = image.split("/")[-1].replace(".fits", "_stars.fits")

    assert image != pfl_name
    assert starfl_name != pfl_name
    assert starfl_name != image

    save_patches(patches, wd + starfl_name)
    pickle.dump(this_data, open(wd + pfl_name, 'wb'))
