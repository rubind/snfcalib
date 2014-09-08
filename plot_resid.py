from numpy import *
from DavidsNM import save_img
import cPickle as pickle
from calib_functions import read_from_samples, standards_to_txt
import sys

samples = read_from_samples(sys.argv[1])

(stan_data, settings, aux_info) = pickle.load(open( "save.pickle", "rb" ) )

if 1:
    standards_to_txt(sys.argv[1], stan_data, aux_info)
    stop_here

print samples["the_model"].shape
print samples["the_model"][0].shape
#save_img((stan_data["obs_fluxes"] - samples["the_model"][0])/stan_data["obs_errs"], "pulls.fits")
#save_img(log(stan_data["obs_fluxes"]/samples["the_model"][0]), "log_frac_resid.fits")

for key in aux_info:
    print "aux_info ", key
for key in stan_data:
    print "stan_data ", key

import pylab
"""

for i in range(stan_data["n_obs"]):
    if aux_info["standard_names"][stan_data["obs_standards"][i]] == "G191B2B":
        pylab.plot(stan_data["lambs"], stan_data["obs_fluxes"][i], label = "G191B2B airmass=%f" % stan_data["obs_airmasses"][i])
pylab.legend(loc = 'best')
pylab.show()
lkfdjsaf
"""


for i in range(stan_data["n_obs"]):
    pylab.subplot(ceil(stan_data["n_obs"]/4.), 4, i+1)
    pylab.title(aux_info["standard_names"][stan_data["obs_standards"][i]] + "  " + str(stan_data["obs_airmasses"][i]))
    pylab.plot(stan_data["lambs"], log(stan_data["obs_fluxes"][i]/samples["the_model"][0][i])
               )
    pylab.plot(pylab.xlim(), [0,0])
    pylab.ylim(-0.05, 0.05)


pylab.show()
pylab.close()

