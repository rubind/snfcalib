from numpy import *
from DavidsNM import save_img
import cPickle as pickle
from calib_functions import read_from_samples, standards_to_txt, model_fn
import sys
import pylab

samples = read_from_samples(sys.argv[1])

(stan_data, settings, aux_info) = pickle.load(open( "save.pickle", "rb" ) )

standards_to_txt(sys.argv[1], stan_data, aux_info)
the_model = model_fn(samples, stan_data, settings)


for key in aux_info:
    print "aux_info ", key
for key in stan_data:
    print "stan_data ", key


for i in range(stan_data["n_obs"])[:12]:
    
    pylab.subplot(4,3,i+1)
    
    pylab.plot(stan_data["lambs"], log(stan_data["obs_fluxes"][i]/the_model[i])
               )
    
pylab.show()
