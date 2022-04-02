import tqdm
import glob
from DavidsNM import save_img
import numpy as np
import pickle
from astropy.io import fits
from matplotlib import use
use("PDF")
import matplotlib.pyplot as plt
from sklearn.covariance import MinCovDet
import time
import subprocess
from FileRead import writecol

def get_valid_NMAD(vals):
    inds = np.where(1 - np.isnan(vals) - np.isinf(vals))
    return 1.4826*np.median(np.abs(vals[inds] - np.median(vals[inds])))

all_resids = []
all_waves = []
sigmas = []


for outp in tqdm.tqdm(np.sort(glob.glob("pickle_files/pickle_*.txt"))):
    inp = "stan_data_ind=%s.pickle" % outp.split("/")[-1].split("_")[1]
    wave = float(subprocess.getoutput("grep Wavelength log_%s.txt" % (outp.split("/")[-1].split("_")[1])).split(None)[1])
    all_waves.append(wave)
    
    try:
        stan_data = pickle.load(open(inp, 'rb'))
    except:
        stan_data = pickle.load(open(inp, 'rb'), encoding = 'latin1')

        
    long_exp = np.array(stan_data["obs_gray_errs"]) < 0.025

    obs_fluxes = stan_data["obs_fluxes"]
    good_observations = stan_data["good_observations"]
    
    assert len(obs_fluxes) == len(good_observations)

    #print(sum(good_observations))


    try:
        fit_params = pickle.load(open(outp, 'rb'))
    except:
        fit_params = pickle.load(open(outp, 'rb'), encoding = 'latin1')

    #for key in fit_params:
    #    print(key)

    the_model = fit_params["the_model"]
    if len(the_model.shape) == 2:

        if the_model.shape[0] == 1:
            the_model = the_model[0]
        else:
            assert the_model.shape[0] > 50, str(the_model.shape)
            assert the_model.shape[1] > 50, str(the_model.shape)
            
            the_model = np.median(the_model, axis = 0)

    assert len(the_model.shape) == 1, str(the_model.shape)

    resids = obs_fluxes - the_model
    
    for i in range(len(good_observations)):
        if good_observations[i]:
            pass
        else:
            resids[i] = np.sqrt(-1.)

    all_resids.append(resids)
    sigmas.append(np.median(fit_params["sig_in"], axis = 0))

save_img(all_resids, "all_resids.fits")
sigmas = np.array(sigmas)
print("sigmas", sigmas.shape)


f = fits.open("all_resids.fits")
all_resids = f[0].data
f.close()


print("all_resids", all_resids.shape)
print(long_exp, len(long_exp))
assert len(long_exp) == len(all_resids[0])



outl_correlation = np.zeros([len(all_resids)]*2, dtype=np.float64)
for i in tqdm.trange(len(all_resids)):
    for j in range(len(all_resids)):
        outl_inds = np.where((1 - np.isnan(all_resids[i]))
                             *(1 - np.isinf(all_resids[i]))
                             *(np.abs(all_resids[i]) > 0.1))[0]

        bad_count = 0.
        for ind in outl_inds:
            if np.abs(all_resids[j, ind]) > 0.1:
                bad_count += 1.
            assert np.abs(all_resids[i, ind]) > 0.1
        outl_correlation[i,j] = bad_count/len(outl_inds)
save_img(outl_correlation, "outl_correlation.fits")



plt.figure(figsize = (12, 4))

"""
plt.subplot(1,2,1)
plt.plot(waves, 1000*np.array(sig_in_short), "--", label = "$\sigma_{\mathrm{in}}^{\mathrm{short}}$")
plt.plot(waves, 1000*np.array(sig_in_long), label = "$\sigma_{\mathrm{in}}^{\mathrm{long}}$")
plt.plot(waves, 1000*np.array(sig_out_short), "--", label = "$\sigma_{\mathrm{out}}^{\mathrm{short}}$")
plt.plot(waves, 1000*np.array(sig_out_long), label = "$\sigma_{\mathrm{out}}^{\mathrm{long}}$")

plt.legend(loc = 'best')
plt.ylabel("Repeatability Floor (millimag)")
plt.xlim(3300., 9400.)
plt.ylim(0, plt.ylim()[1])

plt.subplot(1,2,2)
plt.plot(waves, out_frac_short, "--", label = "$f_{\mathrm{outl}}^{\mathrm{short}}$")
plt.plot(waves, out_frac_long, label = "$f_{\mathrm{outl}}^{\mathrm{long}}$")
plt.legend(loc = 'best')
plt.xlabel("Wavelength ($\AA$)")
plt.ylabel("Outlier Fraction")
plt.xlim(3300., 9400.)
plt.ylim(0, plt.ylim()[1])
"""





for include_long_exp in [0,1]:
    resid_gt_050 = []
    resid_gt_100 = []
    NMADs = []
    
    for i in range(len(all_resids)):
        all_valid = np.sum(
            (1 - np.isnan(all_resids[i]))
            *(1 - np.isinf(all_resids[i]))
            *(np.abs(all_resids[i]) > 0)
            *(long_exp == include_long_exp)
            )
        
        resid_gt_050.append(np.sum(
                (1 - np.isnan(all_resids[i]))
                *(1 - np.isinf(all_resids[i]))
                *(np.abs(all_resids[i]) > 0.05)
                *(long_exp == include_long_exp)
                )/float(all_valid))
        
        resid_gt_100.append(np.sum(
                (1 - np.isnan(all_resids[i]))
                *(1 - np.isinf(all_resids[i]))
                *(np.abs(all_resids[i]) > 0.1)
                *(long_exp == include_long_exp)
                )/float(all_valid))
        
        NMADs.append(1000.*get_valid_NMAD(all_resids[i][np.where(long_exp == include_long_exp)]))

    #plt.plot(all_waves, resid_gt_050, label = "Fraction of Residuals > 50 mmag, " + ["Short", "Long"][include_long_exp])


    plt.subplot(1,2,2)
    plt.plot(all_waves, resid_gt_100, "-"*(1 - include_long_exp) + "-", label = "Fraction of Residuals > 100 mmag, "*0 + ["Short", "Long"][include_long_exp])
    plt.subplot(1,2,1)
    #plt.plot(all_waves, NMADs, label = "Residual NMAD, " + ["Short", "Long"][include_long_exp])


plt.subplot(1,2,1)
plt.plot(all_waves, 1000*sigmas[:,0], "--", label = "$\sigma_{\mathrm{in}}^{\mathrm{short}}$")
plt.plot(all_waves, 1000*sigmas[:,1], label = "$\sigma_{\mathrm{in}}^{\mathrm{long}}$")

plt.axvspan(5098,5150,color='c',alpha=0.2,label='SNIFS dichroic crossover')

print("Median short", np.median(1000*sigmas[:,0][np.where(np.array(all_waves) < 9500.)]))
print("Median long", np.median(1000*sigmas[:,1][np.where(np.array(all_waves) < 9500.)]))

plt.subplot(1,2,1)
plt.xlim(3300., 9400.)
plt.ylim(0, plt.ylim()[1])
plt.legend(loc = 'best')
plt.xlabel("Wavelength ($\AA$)")
plt.ylabel("Repeatability Floor (millimag)")


plt.subplot(1,2,2)
plt.xlim(3300., 9400.)
plt.axvspan(5098,5150,color='c',alpha=0.2,label='SNIFS dichroic crossover')

plt.ylim(0, plt.ylim()[1])
plt.legend(loc = 'best')
plt.xlabel("Wavelength ($\AA$)")
plt.ylabel("Fraction of Residuals > 100 mmag")

plt.savefig("frac_resid_vs_wavelength.pdf", bbox_inches = 'tight')
plt.close()

filt_resids = []
for i in range(len(all_resids[0])):
    if np.any(np.isnan(all_resids[:,i])):
        pass
    else:
        filt_resids.append(all_resids[:,i])
filt_resids = np.array(filt_resids)

print("filt_resids", filt_resids.shape)

#cmat = np.cov(filt_resids.T)
#filt_resids = filt_resids[:200]

print(time.asctime())
cmat = MinCovDet().fit(filt_resids).covariance_
print(time.asctime())


print(cmat.shape)

evals, evecs = np.linalg.eig(cmat)
inds = np.argsort(evals)
evals = evals[inds][::-1]
evecs = evecs.T
evecs = evecs[inds][::-1]

print(evals[:10]/sum(evals))

new_cmat = 0.

#for i in tqdm.tqdm(range(len(evecs))):
#    new_cmat += np.outer(evecs[i], evecs[i])*evals[i]

print(np.max(np.abs(cmat - new_cmat)))

plt.figure(figsize = (6, 30))

for i in range(5):
    plt.subplot(5, 1, i+1)
    plt.plot(evecs[i]*np.sqrt(evals[i]))
    plt.axhline(0, color = 'k')
    plt.title("Evec %i, frac variance %.3f" % (i, evals[i]/sum(evals)))
plt.savefig("evecs.pdf", bbox_inches = 'tight')
plt.close()

plt.figure(figsize = (7, 5))
colors = 'rgb'
for i in range(3):
    the_sign = np.sign(np.mean(evecs[i]))
    plt.plot(all_waves, 1000*evecs[i]*np.sqrt(evals[i])*the_sign, ["-", "--", ":"][i], label = "Normalized Eigenvector %i\nFraction Variance: %.3f" % (i+1, evals[i]/sum(evals)), color = colors[i])
    plt.axhline(0, color = 'k')
plt.axvspan(5098,5150,color='c',alpha=0.2,label='SNIFS dichroic crossover')

plt.legend(bbox_to_anchor=(1.05, 1.00))# loc = 'best')
plt.xlabel("Wavelength ($\AA$)")
plt.ylabel("Normalized Eigenvector (millimagnitudes)")
plt.savefig("three_evecs.pdf", bbox_inches = 'tight')
plt.close()

print("all_waves", all_waves)
writecol("eigenvectors.txt", [all_waves] + [1000*evecs[i]*np.sqrt(evals[i]) for i in range(3)])

