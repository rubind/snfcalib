import numpy as np
from DavidsNM import miniLM_new
import matplotlib.pyplot as plt
from FileRead import read_param, writecol, file_to_fn
import glob
from calib_functions import new_buton13
from scipy.interpolate import interp1d

# new_buton13(ozone_norm, aerosol_norm)

def modelfn(P, linear_not_quad):
    if linear_not_quad:
        B13_waves, B13_atm = new_buton13(Rayleigh_norm = P[1], ozone_norm = P[2], aerosol_norm = P[3]) + P[0]
    else:
        B13_waves, comp1 = new_buton13(Rayleigh_norm = P[1], ozone_norm = 0, aerosol_norm = 0.)
        B13_waves, comp2 = new_buton13(Rayleigh_norm = 0, ozone_norm = P[2], aerosol_norm = 0.)
        B13_waves, comp3 = new_buton13(Rayleigh_norm = 0, ozone_norm = 0, aerosol_norm = P[3])

        B13_atm = np.sqrt(comp1**2. + comp2**2. + comp3**2. + P[0]**2.)

    return B13_waves, B13_atm


def pullfn(P, passdata):
    mod_waves, mod = modelfn(P, passdata[0][2])
    mod = interp1d(mod_waves, mod, kind = 'linear')(passdata[0][0])

    resid = (passdata[0][1] - mod)*100.
    all_resid = []
    for inds in wave_inds:
        all_resid.extend(resid[inds])
    return np.array(all_resid)


def atm_to_physical(waves, atm_k, linear_not_quad, title, ind):
    P, NA, NA = miniLM_new(ministart = [0.01, 1., 1., 1.], miniscale = [1., 1., 1., 1.], passdata = [waves, atm_k, linear_not_quad], residfn = pullfn, verbose=True)
    
    mod_waves, mod = modelfn(P, linear_not_quad)

    use_mmag = ind > 0
    scale_factor = use_mmag*999. + 1.

    plt.subplot(2,3,1+ind)
    for inds in wave_inds:
        plt.plot(waves[inds], atm_k[inds]*scale_factor, label = "Measured"*(inds == wave_inds[0]), color = 'k')
    plt.plot(mod_waves, mod*scale_factor, label = "Total" + "\n(Quadrature Sum)"*(1 - linear_not_quad), color = 'orange')

    for i, label in enumerate(["Constant", "Rayleigh", "Ozone", "Aerosol"]):
        tmpP = P*0.
        tmpP[i] = P[i]
        mod_waves, mod_just_R = modelfn(tmpP, linear_not_quad)
        plt.plot(mod_waves, mod_just_R*scale_factor, ["-", "--", ":", "-."][i], label = label, color = [(0.7, 0.7, 0.7), "b", "m", "r"][i])


    #plt.title(str(P))
    plt.title(title)
    if ind < 3:
        plt.legend(loc = 'best', ncol = 2)
    plt.xlabel("Wavelength ($\\AA$)")
    plt.ylabel(title + " (m" + "m"*use_mmag + "ag/airmass)")

    #xlim = plt.xlim()
    xlim = [mod_waves[0], mod_waves[-1]]
    plt.xlim(xlim)

    if not linear_not_quad:
        plt.ylim(0, plt.ylim()[1])

    plt.subplot(2,3,4+ind)
    plt.axhline(0, color = 'orange', zorder = 2)#'k', linewidth = 0.8)

    modfn = interp1d(mod_waves, mod, kind = 'linear')
    for inds in wave_inds:
        plt.plot(waves[inds], (atm_k[inds] - modfn(waves[inds]))*1000, label = "Residual", color = 'k', zorder = 0)
    plt.xlabel("Wavelength ($\\AA$)")
    plt.ylabel("Residual (mmag/airmass)")
    #plt.legend(loc = 'best')
    plt.xlim(xlim)

    P[0] = 0.
    mod_waves, mod0 = modelfn(P, linear_not_quad)
    
    return mod_waves, mod0


def read_logs():
    waves = []
    atm_k_0 = []
    atm_k_sig = []
    atm_k_unc = []

    for logfl in np.sort(glob.glob("log_[0-9]*.txt")):
        waves.append(read_param(logfl, "Wavelength"))
        atm_k_0.append(read_param(logfl, "atm_k_0"))
        atm_k_sig.append(read_param(logfl, "atm_k_sig"))
        atm_k_unc.append(read_param(logfl, "atm_k_0[1]", ind = 3))

    waves = np.array(waves)
    atm_k_0 = np.array(atm_k_0)
    atm_k_sig = np.array(atm_k_sig)
    atm_k_unc = np.array(atm_k_unc)

    return waves, atm_k_0, atm_k_sig, atm_k_unc


waves, atm_k_0, atm_k_sig, atm_k_unc = read_logs()

wave_inds = [np.where(waves < 4900),
             np.where((waves > 5300)*(waves < 9400))]

fig = plt.figure(figsize = (18, 8))
mod_waves, mod0 = atm_to_physical(waves, atm_k_0, title = "Mean Atmosphere", linear_not_quad = 1, ind = 0)
#modplus1 = atm_to_physical(waves, atm_k_0 + atm_k_unc, pltsuffix = "_plusunc", linear_not_quad = 1)

mod_waves, modR = atm_to_physical(waves, atm_k_sig, title = "Nightly Dispersion", linear_not_quad = 0, ind = 1)

mod_waves, modunc = atm_to_physical(waves, atm_k_unc, title = "Uncertainty in Mean", linear_not_quad = 1, ind = 2)

#assert np.abs((mod0 + modunc) - modplus1).max() < 1e-4

#modneg1 = atm_to_physical(waves, atm_k_0 - atm_k_sig, pltsuffix = "_subR")

#atmR = (modplus1- modneg1)/2.



fig.align_labels()
plt.savefig("physical_fit.pdf", bbox_inches = 'tight')
plt.close()


#atmR = modplus1 - mod0
"""
plt.figure(figsize = (8, 18))
plt.subplot(3,1,1)
plt.plot(waves, atm_k_0 - mod0)
#plt.plot(waves, atm_k_0 + atm_k_sig - modplus1)
#plt.plot(waves, atm_k_0 - atm_k_sig - modneg1)

plt.subplot(3,1,2)
plt.plot(waves, atm_k_sig)
plt.plot(waves, modR)

plt.subplot(3,1,3)
plt.plot(waves, atm_k_unc)
plt.plot(waves, modplus1 - mod0)

plt.savefig("atm_fit_compare.pdf")
plt.close()

"""
waves, atm_k_0, atm_k_sig, atm_k_unc

ifn0 = interp1d(mod_waves, mod0, kind = 'linear')(waves)
ifnR = interp1d(mod_waves, modR, kind = 'linear')(waves)
ifnuc = interp1d(mod_waves, modunc, kind = 'linear')(waves)

f = open("atm_table.tex", 'w')
for i in np.argsort(waves):
    towrite = ["%.2f" % waves[i],
               "%.4f" % atm_k_0[i], "%.4f" % atm_k_sig[i], "%.4f" % atm_k_unc[i],
               "%.4f" % ifn0[i], "%.4f" % ifnR[i], "%.4f" % ifnuc[i]]
    f.write(" & ".join(towrite) + '\\\\ \n')
f.close()

