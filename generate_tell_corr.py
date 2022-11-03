from astropy.io import fits
import glob
from DavidsNM import miniLM_new, save_img
from FileRead import readcol
from matplotlib import use
use("PDF")
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import interp1d
import tqdm
import subprocess
import pickle

def modelfn(P, passdata):
    [all_obs, all_dobs, all_airmasses, lambs] = passdata[0]
    nonh2o = nonh2o_ifn(lambs*(1. + P[2]*0.0001))
    nonh2o_p = nonh2o_ifn_p(lambs*(1. + P[2]*0.0001))
    h2os = h2os_ifn(lambs*(1. + P[2]*0.0001))
    h2os_p = h2os_ifn_p(lambs*(1. + P[2]*0.0001))
                        

    coeffs = np.reshape(P[3:], [len(all_obs), n_coeff])

    all_model = []
    for i in range(len(all_obs)):
        model = interp1d(np.linspace(-0.01, len(all_obs[i]) - 0.99, n_coeff), coeffs[i], kind = 'quadratic')(np.arange(len(all_obs[i]), dtype=np.float64))
        model *= 10.**(-0.4  *  nonh2o*(all_airmasses[i]*P[0])**nonh2o_p)
        model *= 10.**(-0.4  *  h2os*(all_airmasses[i]*P[1])**h2os_p)

        all_model.append(model)
    all_model = np.array(all_model)

    return all_model

def pullfn(P, passdata):
    all_model = modelfn(P, passdata)
    [all_obs, all_dobs] = passdata[0][:2]

    resid = (all_obs - all_model)/all_dobs
    return np.concatenate((resid.flatten(), [P[2]]))


def read_atm():

    """
    vacuum_to_air = np.array([[3000, 10.*299.914164],
                              [3500, 10.*349.901739],
                              [4000, 10.*399.889025],
                              [4500, 10.*449.876141],
                              [5000, 10.*499.863147],
                              [5500, 10.*549.850077],
                              [6000, 10.*599.836953],
                              [6500, 10.*649.823788],
                              [7000, 10.*699.810591],
                              [8000, 10.*799.784129],
                              [9000, 10.*899.757603],
                              [10000, 10.*999.731031],
                              [11000, 10.*1099.704427],
                              [14000, 10.*1399.624493],
                              [17000, 10.*1699.544453]]
                             )

    ifn = interp1d(x = vacuum_to_air[:,0], y = vacuum_to_air[:,1], kind = 'linear')
    """

    [atm_lamb, atm_mag, atm_pow] = readcol("atmosphere/nonh2o_11.5.txt", 'fff')
    #atm_lamb = ifn(atm_lamb)
    nonh2o_ifn = interp1d(atm_lamb, atm_mag, kind = 'quadratic')
    nonh2o_ifn_p = interp1d(atm_lamb, atm_pow, kind = 'quadratic')

    [atm_lamb, atm_mag, atm_pow] = readcol("atmosphere/h2os_11.5.txt", 'fff')
    #atm_lamb = ifn(atm_lamb)
    h2os_ifn = interp1d(atm_lamb, atm_mag, kind = 'quadratic')
    h2os_ifn_p = interp1d(atm_lamb, atm_pow, kind = 'quadratic')

    return nonh2o_ifn, nonh2o_ifn_p, h2os_ifn, h2os_ifn_p
    


include_wave_shift = 1

std_txt_dir = "filt_iter=3_more_CALSPEC_noHD_6-21_not_blinded_fundoffset_INSTTEMP_bugfix/standards_txt" #"filt_iter=3_more_CALSPEC_10-20_not_blinded_fundoffset_NERSC/standards_txt"
fits_dir = "filtered_extractions/Gregs_set/03-03_tellcorr%s/" % ("_wave_shift"*include_wave_shift)
subprocess.getoutput("rm -fr " + fits_dir)
subprocess.getoutput("cp -r filtered_extractions/Gregs_set/03-03 " + fits_dir)

n_coeff = 20


all_standard_fns = {}

for fl in tqdm.tqdm(glob.glob(std_txt_dir + "/*txt")):
    [x, y] = readcol(fl, 'ff')
    ifn = interp1d(x, y, kind = 'linear')
    all_standard_fns[fl.split("/")[-1].split(".txt")[0]] = ifn


nonh2o_ifn, nonh2o_ifn_p, h2os_ifn, h2os_ifn_p = read_atm()

pdf = PdfPages(fits_dir + "/tell_corr.pdf")
f_all_atm = open(fits_dir + "/all_atm.txt", 'w')

all_nt_grids = {}
grid_airmasses = [1.0, 1.5, 2.0]
grid_lambs = np.arange(6000., 18001., 2.)


for key in grid_airmasses:
    all_nt_grids[key] = []


for nt in tqdm.tqdm(glob.glob(fits_dir + "/*/*")):
    all_obs = []
    all_dobs = []
    all_airmasses = []
    all_fls = []
    
    

    for fl in glob.glob(nt + "/*_2_038_100_*fits"):
        f = fits.open(fl)
        obj = f[0].header["OBJECT"]
        flux = f[0].data*1.
        unc = np.sqrt(f[1].data + (flux*0.01)**2.)

        crval = f[0].header["CRVAL1"]
        cdelt = f[0].header["CDELT1"]
        lambs = crval + cdelt*np.arange(float(len(f[0].data)))
        airmass = f[0].header["AIRMASS"]

        f.close()

        if obj in all_standard_fns:
            flux /= all_standard_fns[obj](lambs)
            unc /= all_standard_fns[obj](lambs)
            

            all_obs.append(flux)
            all_dobs.append(unc)
            all_airmasses.append(airmass)
            all_fls.append(fl)
    
    if len(all_fls) > 0:
        all_data = [np.array(all_obs), np.array(all_dobs), all_airmasses, lambs]
        
        ministart = np.ones(n_coeff*len(all_obs) + 3, dtype=np.float64)
        miniscale = ministart*1.
        miniscale[0:3] = 0
        ministart[2] = 0.

        P, F, NA = miniLM_new(ministart = ministart,
                              miniscale = miniscale, passdata = all_data, residfn = pullfn, maxiter = 1)

        miniscale[0] = 1.
        miniscale[1] = 1.

        P, F, NA = miniLM_new(ministart = P,
                              miniscale = miniscale, passdata = all_data, residfn = pullfn, maxiter = 3)
    
        miniscale[2] = 1.

        P, F, NA = miniLM_new(ministart = P,
                              miniscale = miniscale, passdata = all_data, residfn = pullfn)

        model = modelfn(P, [all_data])

        print("P", P)

        fig = plt.figure(figsize = (8, 24))
        plt.subplot(2,1,1)
        for i in range(len(all_obs)):
            plt.plot(lambs, all_obs[i]/model[i])

        plt.title(str(nt) + " non-h2o h2o: " + str(P[0:2]))
        plt.ylabel("Fractional Residual")
        f_all_atm.write(str(nt) + "  " + str(P[0]) + "  " + str(P[1]))# + '\n')
        if include_wave_shift:
            f_all_atm.write("  " + str(P[2]))
        f_all_atm.write('\n')
        f_all_atm.flush()

        plt.subplot(2,1,2)




        for key in grid_airmasses:
            all_nt_grids[key].append(
                nonh2o_ifn(grid_lambs*(1. + P[2]*0.0001))*(key*P[0])**nonh2o_ifn_p(grid_lambs*(1. + P[2]*0.0001))
                + h2os_ifn(grid_lambs*(1. + P[2]*0.0001))*(key*P[1])**h2os_ifn_p(grid_lambs*(1. + P[2]*0.0001))
                )


            print(nonh2o_ifn(grid_lambs*(1. + P[2]*0.0001))*(key*P[0])**nonh2o_ifn_p(grid_lambs*(1. + P[2]*0.0001))  )




        for fl in glob.glob(nt + "/*_2_038_100_*fits"):
            f = fits.open(fl, 'update')
            airmass = f[0].header["AIRMASS"]
            crval = f[0].header["CRVAL1"]
            cdelt = f[0].header["CDELT1"]
            lambs = crval + cdelt*np.arange(float(len(f[0].data)))

            
          
            model = 1.
            model *= 10.**(0.4  *  nonh2o_ifn(lambs*(1. + P[2]*0.0001))*(airmass*P[0])**nonh2o_ifn_p(lambs*(1. + P[2]*0.0001)))
            model *= 10.**(0.4  *  h2os_ifn(lambs*(1. + P[2]*0.0001))*(airmass*P[1])**h2os_ifn_p(lambs*(1. + P[2]*0.0001)))

            f[0].data *= model

            plt.plot(lambs, f[0].data)
            f[1].data *= model**2.
            f.flush()
            f.close()

        plt.ylabel("Corrected Spectra")
        plt.yscale('log')
        pdf.savefig()
        plt.close()
pdf.close()
f_all_atm.close()

for key in all_nt_grids:
    all_nt_grids[key] = np.array(all_nt_grids[key])
    print("grid", all_nt_grids[key].shape)

pickle.dump([grid_lambs, grid_airmasses, all_nt_grids], open(fits_dir + "/model_grid.pickle", 'wb'))
