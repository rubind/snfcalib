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
from scipy.stats import scoreatpercentile

def initfn():
    print("InitFN!")
    return dict(fwhmxs = np.random.random(size = stan_data["n_stars"]) + 6,
                fwhmys = np.random.random(size = stan_data["n_stars"]) + 6,
                betas = np.random.random(size = stan_data["n_stars"]) + 4,
                ampls = np.clip([np.sum(item) for item in stan_data["fluxes"]], 100, 1e8),
                dx0s = np.random.normal(size = stan_data["n_stars"])*0.25,
                dy0s = np.random.normal(size = stan_data["n_stars"])*0.25,
                
                fwhmx_mu = np.random.random() + 6,
                fwhmx_sig = np.random.random() + 0.5,
                fwhmy_mu = np.random.random() + 6,
                fwhmy_sig = np.random.random() + 0.5,
                beta_mu = np.random.random() + 4,
                beta_sig = np.random.random()*0.5 + 0.5,
                logbeta_mu = 1. + np.random.random()*0.1,
                logbeta_sig = 0.3,
                
                outl_scale = np.random.random() + 4,
                outl_frac = np.random.random()*0.05 + 0.02)


stan_code = """
data {
    int n_stars;
    int patch;

    matrix [patch, patch] fluxes [n_stars];
    matrix [patch, patch] dfluxes [n_stars];
    matrix [patch, patch] xs [n_stars];
    matrix [patch, patch] ys [n_stars];

    vector [n_stars] xcent;
    vector [n_stars] ycent;
}

parameters {
    vector <lower = 1, upper = 20> [n_stars] fwhmxs;
    vector <lower = 1, upper = 20> [n_stars] fwhmys;
    vector <lower = 1.2, upper = 20> [n_stars] betas;
    vector <lower = 0> [n_stars] ampls;

    vector [n_stars] dx0s;
    vector [n_stars] dy0s;

    real fwhmx_mu;
    real <lower = 0.1> fwhmx_sig;
    real fwhmy_mu;
    real <lower = 0.1> fwhmy_sig;
    real logbeta_mu;
    real <lower = 0.05> logbeta_sig;

    real <lower = 2> outl_scale;
    real <lower = 0.005, upper = 0.25> outl_frac;
}

transformed parameters {
    matrix [patch, patch] model_flux [n_stars];
    real sky_est;
    vector [n_stars] inl_LL;
    vector [n_stars] outl_LL;
    matrix [patch, patch] r2;

    vector [n_stars] x0s;
    vector [n_stars] y0s;

    real alphx;
    real alphy;

    x0s = xcent + dx0s;
    y0s = ycent + dy0s;

    for (i in 1:n_stars) {
        alphx = fwhmxs[i]/(2. * sqrt(2^(1/betas[i]) - 1.));
        alphy = fwhmys[i]/(2. * sqrt(2^(1/betas[i]) - 1.));

        r2 = (xs[i] - x0s[i]) .* (xs[i] - x0s[i]) / (alphx^2) + 
             (ys[i] - y0s[i]) .* (ys[i] - y0s[i]) / (alphy^2);

        model_flux[i] = ampls[i]*(betas[i] - 1.)*exp(-betas[i]*log(1. + r2)) / (3.1415926535*alphx*alphy);
        sky_est = sum((fluxes[i] - model_flux[i]) ./ (dfluxes[i] .* dfluxes[i])) / sum(1 ./ (dfluxes[i] .* dfluxes[i]) );
        model_flux[i] += sky_est;

        inl_LL[i] = log(1. - outl_frac)
                  + normal_lpdf(fwhmxs[i] | fwhmx_mu, fwhmx_sig)
                  + normal_lpdf(fwhmys[i] | fwhmy_mu, fwhmy_sig)
                  + lognormal_lpdf(betas[i] | logbeta_mu, logbeta_sig);

        outl_LL[i] = log(outl_frac)
                   + normal_lpdf(fwhmxs[i] | fwhmx_mu, fwhmx_sig*outl_scale)
                   + normal_lpdf(fwhmys[i] | fwhmy_mu, fwhmy_sig*outl_scale)
                   + lognormal_lpdf(betas[i] | logbeta_mu, logbeta_sig*outl_scale);
    }
}

model {
    for (i in 1:n_stars) {
        for (j in 1:patch) {
            fluxes[i][j] ~ normal(model_flux[i][j], dfluxes[i][j]);
        }
        target += log_sum_exp(inl_LL[i], outl_LL[i]);
    }

    fwhmx_mu ~ normal(7, 5);
    fwhmx_sig ~ normal(0, 2);

    fwhmy_mu ~ normal(7, 5);
    fwhmy_sig ~ normal(0, 2);

    logbeta_mu ~ normal(0.7, 0.5);
    logbeta_sig ~ normal(0.25, 0.5);

    dx0s ~ normal(0, 5);
    dy0s ~ normal(0, 5);

    outl_scale ~ normal(0, 10);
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
        dat[:,i] -= np.median(dat[:,i])

    dat -= sep.Background(dat, fw = 2, fh = 2, bw=64, bh=64)
    if verbose:
        save_img(dat, "dat.fits")

    sky_nmad = NMAD(dat)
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
    save_patches(stan_data["fluxes"], "stan_data_fluxes.fits")

enough_samples = 0
while enough_samples == 0:
    fit = sm.sampling(data=stan_data, iter=400, chains=4, refresh = 10, init = initfn)
    fit_params = fit.extract(permuted = True)


    if verbose:
        print(fit)
        plt.hist(fit_params["lp__"], bins = 30)

    lp_range = scoreatpercentile(fit_params["lp__"], [90, 99]) # +2.33 sigma vs +1.28

    min_lp = lp_range[0] - (lp_range[1] - lp_range[0])*5 # About -4 sigma
    good_inds = np.where(fit_params["lp__"] > min_lp)

    for key in ["model_flux", "logbeta_mu", "fwhmxs"]:
        print(key, fit_params[key].shape)

    for key in fit_params:
        fit_params[key] = fit_params[key][good_inds]

    for key in ["model_flux", "logbeta_mu", "fwhmxs"]:
        print(key, fit_params[key].shape)

    if len(fit_params["lp__"]) > 300: # 200 samples per chain, so more than one good chain
        enough_samples = 1
    else:
        plt.close() # Throw that histogram away!

if verbose:
    plt.axvline(min_lp)
    plt.savefig("lp_hist.pdf")
    plt.close()
    pickle.dump(fit_params, open("fit_params.pickle", 'wb'))


for image in np.unique(all_data["images"]):
    this_data = dict(xs = [], ys = [], logbeta_mu = [], logbeta_sig = [], outl_frac = [], betas = [], fwhmxs = [], fwhmys = [], fluxes = [], dfluxes = [],
                     all_resids = [], all_models = [], all_fluxes = [])
    for key in all_data:
        this_data[key] = []

    assert len(all_data["images"]) == len(fit_params["inl_LL"][0])
    assert len(all_data["images"]) == len(stan_data["fluxes"])
    patches = []

    for i in range(len(all_data["images"])):
        if all_data["images"][i] == image:
            this_flux = np.median(fit_params["ampls"][:,i])
            this_dflux = NMAD(fit_params["ampls"][:,i])
            this_mod = np.median(fit_params["model_flux"][:,i], axis = 0)
            inl_minus_outl = np.median(fit_params["inl_LL"][:,i]) - np.median(fit_params["outl_LL"][:,i])

            if inl_minus_outl > 0 and (this_flux/this_dflux > 10.):
                for key in ["fwhmxs", "fwhmys", "betas"]:
                    this_data[key].append(np.median(fit_params[key][:,i]))

                for key in ["logbeta_mu", "logbeta_sig", "outl_frac"]:
                    this_data[key].append(np.median(fit_params[key]))

                this_data["xs"].append(np.median(fit_params["x0s"][:,i]))
                this_data["ys"].append(np.median(fit_params["y0s"][:,i]))
                this_data["fluxes"].append(this_flux)
                this_data["dfluxes"].append(this_dflux)
                
                
                this_data["all_resids"].append(  stan_data["fluxes"][i] - this_mod  )
                this_data["all_models"].append(  this_mod  )
                this_data["all_fluxes"].append(  stan_data["fluxes"][i]  )

                for key in all_data:
                    this_data[key].append(all_data[key][i])
                good_obs = 1
                print("good obs", i, inl_minus_outl, "SNR", this_flux/this_dflux)
            else:
                good_obs = -1
                print("bad obs", i, inl_minus_outl)

            patches.append(np.concatenate((stan_data["fluxes"][i]*good_obs,
                                           this_mod*good_obs,
                                           (stan_data["fluxes"][i] - this_mod)*good_obs
                                       )))



    wd = "MFR_phot/" + "/".join(night.split("_")) + "/"
    subprocess.getoutput("mkdir -p " + wd)

    pfl_name = image.split("/")[-1].replace(".fits", ".pickle")
    starfl_name = image.split("/")[-1].replace(".fits", "_stars.fits")

    assert image != pfl_name
    assert starfl_name != pfl_name
    assert starfl_name != image

    save_patches(patches, wd + starfl_name)
    pickle.dump(this_data, open(wd + pfl_name, 'wb'))
