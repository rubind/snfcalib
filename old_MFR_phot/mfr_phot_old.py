from DavidsNM import miniLM_new, miniNM_new, save_img
import numpy as np
from astropy.io import fits
import astropy.wcs
import lacosmic
import pickle
import sys
import subprocess
import sep
import pystan

stan_code = """
data {
    int n_stars;
    int patch;

    matrix [patch, patch] fluxes [n_stars];
    matrix [patch, patch] dfluxes [n_stars];
    matrix [patch, patch] xs [n_stars];
    matrix [patch, patch] ys [n_stars];
}

parameters {
    vector <lower = 1, upper = 20> [n_stars] fwhmxs;
    vector <lower = 1, upper = 20> [n_stars] fwhmys;
    vector <lower = 1.2, upper = 20> [n_stars] betas;
    vector <lower = 1.2, upper = 20> [n_stars] ampls;

    vector [n_stars] x0s;
    vector [n_stars] y0s;

    real fwhmx_mu;
    real <lower = 0.1> fwhmx_sig;
    real fwhmy_mu;
    real <lower = 0.1> fwhmy_sig;
    real beta_mu;
    real <lower = 0.05> beta_sig;

    real <lower = 2> outl_scale;
    real <lower = 0.005, upper = 0.25> outl_frac;
}

transformed parameters {
    matrix [patch, patch] model_flux [n_stars];
    real sky_est;
    vector [n_stars] inl_LL;
    vector [n_stars] outl_LL;

    for (i in 1:n_stars) {
        model_flux[i] = ((xs[i] - x0s[i])/ + (ys[i] - y0s[i])/ );
        sky_est = ()/();
        model_flux[i] -= sky_est;

        inl_LL[i] = log(1. - outl_frac)
                  + normal_lpdf(fwhmxs[i] | fwhmx_mu, fwhmx_sig)
                  + normal_lpdf(fwhmys[i] | fwhmy_mu, fwhmy_sig)
                  + normal_lpdf(betas[i] | beta_mu, beta_sig);

        outl_LL[i] = log(outl_frac)
                   + normal_lpdf(fwhmxs[i] | fwhmx_mu, fwhmx_sig*outl_scale)
                   + normal_lpdf(fwhmys[i] | fwhmy_mu, fwhmy_sig*outl_scale)
                   + normal_lpdf(betas[i] | beta_mu, beta_sig*outl_scale);
    }
}

model {
    for (i in 1:n_stars) {
        fluxes[i] ~ normal(model_flux[i], dfluxes[i]);
        target += log_sum_exp(inl_LL[i], outl_LL[i]);
    }

    fwhmx_mu ~ normal(7, 10);
    fwhmx_sig ~ normal(2, 2);

    fwhmy_mu ~ normal(7, 10);
    fwhmy_sig ~ normal(2, 2);

    beta_mu ~ normal(4, 5);
    beta_sig ~ normal(2, 2);
}

"""



def NMAD(vals):
    return 1.4826*np.median(np.abs(vals - np.median(vals)))

def modelfn(P, alldata):
    xs = alldata[0][0]
    ys = alldata[0][1]
    r2s = (xs - P[1])**2. / P[3]**2. + (ys - P[2])**2. / P[4]**2.

    beta = P[5]
    PSF = (beta - 1.)/(np.pi * P[3] * P[4])  *  (1. + r2s)**(-beta)
    model = P[0]*PSF
    
    sky_mod = ((alldata[0][2] - model)/(alldata[0][3]**2.)).sum() / (1/alldata[0][3]**2.).sum()
    
    return model + sky_mod


def pullfn(P, alldata):
    model = modelfn(P, alldata)
    pulls = (alldata[0][2] - model)/alldata[0][3]
    return pulls.flatten()

def chi2fn(P, alldata):
    if P[3] < 1:
        return 1e100
    if P[4] < 1:
        return 1e100
    if P[5] < 1.2 or P[5] > 12:
        return 1e100

    if P[0] < 0:
        return 1e100

    pulls = pullfn(P, alldata)
    return np.dot(pulls, pulls) + (P[5] - 4.3)**2.


fitsfl = sys.argv[1]
verbose = len(sys.argv) > 2
night = fitsfl.split("/")[-1][:6]
pfl_name = fitsfl.split("/")[-1].replace(".fits", ".pickle")
starfl_name = fitsfl.split("/")[-1].replace(".fits", "_stars.fits")

assert fitsfl != pfl_name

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

#f = open("ds9.reg", 'w')
#f.write("""# Region file format: DS9 version 4.1
#global color=green dashlist=8 3 width=1 font="helvetica 10 normal roman" select=1 highlite=1 dash=0 fixed=0 edit=1 move=1 delete=1 include=1 source=1
#image
#""")

#all_mods = []

all_data = dict(xs = [], ys = [], fluxes = [], dfluxes = [],
                images = [], airmasses = [], nights = [], objects = [], exptimes = [], JDs = [], all_cutouts = [],
                all_models = [], all_resids = [], all_fwhmxs = [], all_fwhmys = [],
                betafluxes = [], betadfluxes = [], betabetas = [], beta_fwhmxs = [], beta_fwhmys = [])

all_cutouts = []

for i, j in zip(inds[0], inds[1]):
    if i > 15 and i < len(dat) - 15 and j > 15 and j < len(dat[0]) - 15:
        subdat = dat[i-15:i+16, j-15:j+16]
        subdat_orig = dat_orig[i-15:i+16, j-15:j+16]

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
                        
                        print(subdat.shape)
                        print(subx.shape)
                        print(suby.shape)
                        print(subuncs.shape)
                        
                        
                        #try:
                        #P, F, Cmat = miniLM_new(ministart = [subdat.max()*25., j+1, i+1, 5.], miniscale = [1000., 1., 1., 1.], residfn = pullfn, passdata = [subx, suby, subdat, subuncs], verbose = True)

                        #P, F, Cmat = miniNM_new(ministart = [subdat.max()*25., j+1, i+1, 5., 5., 4.3],
                        #                        miniscale = [100., 1., 1., 1., 1., 1.], chi2fn = chi2fn, passdata = [subx, suby, subdat, subuncs])


                        try:
                            P, F, Cmat = miniNM_new(ministart = [subdat.max()*25., j+1, i+1, 5., 5., 4.3],
                                                    miniscale = [100., 0., 0., 0., 0., 0.], chi2fn = chi2fn, passdata = [subx, suby, subdat, subuncs])

                            P, F, Cmat = miniNM_new(ministart = P,
                                                    miniscale = [P[0]/10., 1., 1., 1., 1., 0.], chi2fn = chi2fn, passdata = [subx, suby, subdat, subuncs])
                            Cmat[0,0]
                            good_fit = 1
                        except:
                            good_fit = 0

                        if good_fit:
                            if P[0]/np.sqrt(Cmat[0,0]) > 10 and P[3] > 1.5 and P[4] > 1.5:
                                #ra, dec = wcs.all_pix2world(P[1], P[2], 1)

                                star_count = len(all_data["xs"])



                                all_data["xs"].append(P[1])
                                all_data["ys"].append(P[2])
                                all_data["fluxes"].append(P[0])
                                all_data["dfluxes"].append(np.sqrt(Cmat[0,0]))
                                all_data["all_fwhmxs"].append(P[3])
                                all_data["all_fwhmys"].append(P[4])
                                #all_data["RAs"].append(ra)
                                #all_data["Decs"].append(dec)
                                all_data["images"].append(fitsfl)
                                all_data["airmasses"].append(airmass)
                                all_data["nights"].append(night)
                                all_data["objects"].append(obj)
                                all_data["exptimes"].append(exptime)
                                all_data["JDs"].append(jd)
                                

                                

                                tmp_mod = modelfn(P, [[subx, suby, subdat, subuncs]])
                                tmp_resid = subdat - tmp_mod

                                all_cutouts.append(np.concatenate((subdat, tmp_mod, tmp_resid)))
                                all_data["all_cutouts"].append(subdat)
                                all_data["all_models"].append(tmp_mod)
                                all_data["all_resids"].append(tmp_resid)



                                P, F, Cmat = miniNM_new(ministart = P,
                                                        miniscale = [P[0]/10., 1., 1., 1., 1., 1.], chi2fn = chi2fn, passdata = [subx, suby, subdat, subuncs], verbose = False)
                                

                                # betafluxes = [], betadfluxes = [], betabetas = [], beta_fwhmxs = [], beta_fwhmys = []
                                all_data["betafluxes"].append(P[0])
                                try:
                                    Cmat[0,0]
                                    all_data["betadfluxes"].append(np.sqrt(Cmat[0,0]))
                                except:
                                    all_data["betadfluxes"].append(all_data["betafluxes"][-1]*all_data["dfluxes"][-1]/all_data["fluxes"][-1])
                                all_data["betabetas"].append(P[5])
                                all_data["beta_fwhmxs"].append(P[3])
                                all_data["beta_fwhmys"].append(P[4])
                                

                        #tmp_pulls = tmp_resid/subuncs
                        

                        #if (np.abs(tmp_pulls) > 5).sum() > 9:
                        #    tmp_resid *= 0

                        #all_mods.append(np.concatenate((subdat, tmp_mod, tmp_resid, tmp_resid/subuncs)))
                            
                        #except:
                        #    print("Appending 0")
                        #    all_mods.append(np.concatenate((subdat, 0*subdat, 0*subdat)))

#f.close()
for key in all_data:
    all_data[key] = np.array(all_data[key])


subdats_length = int(np.ceil(np.sqrt(len(all_cutouts))))
all_cutouts_merged = np.zeros([subdats_length*31*3, subdats_length*31], dtype=np.float64)

for i in range(len(all_cutouts)):
    all_cutouts_merged[(i % subdats_length)*31*3: (i % subdats_length)*31*3 + 93,
                       int(np.floor(i/subdats_length))*31:(int(np.floor(i/subdats_length)) + 1)*31] = all_cutouts[i]

wd = "MFR_phot/" + "/".join(night.split("_")) + "/"
subprocess.getoutput("mkdir -p " + wd)
save_img(all_cutouts_merged, wd + starfl_name)
pickle.dump(all_data, open(wd + pfl_name, 'wb'))
