# David Rubin
# iteration variables: i for night, j for lamb, k for spectra

from numpy import *
import pystan
from matplotlib import use
use("PDF")
import matplotlib.pyplot as plt
import time
from os import getcwd
import cPickle as pickle


(stan_data, settings, aux_info) = pickle.read(open("save.pickle", 'rb'))

ind = 1500
for key in ["obs_fluxes", "obs_errs", "obs_fundstandard"]:
    stan_data[key] = array(stan_data[key])[:,ind]

pystan.stan(file="../stan_mono.txt", data=stan_data,
                iter=4000, chains=2, n_jobs = 2, sample_file = getcwd() + "/calib_samples.dat",
                refresh = 10)

