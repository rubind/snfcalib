import glob
import pickle
import tqdm
import numpy as np
from DavidsNM import save_img, miniLM_new
import sys

def get_NMAD(vals):
    return 1.4826*np.median(np.abs(vals - np.median(vals)))

def pullfn(P, alldata):
    [this_resid, evecs] = alldata[0]
    
    mod = 0.
    for i in range(len(P)):
        mod += P[i]*evecs[i]
    return this_resid - mod


def fit_EVs(this_resid, evecs):
    P, NA, NA = miniLM_new(ministart = np.random.normal(size = 25), miniscale = np.ones(25, dtype=np.float64), residfn = pullfn, passdata = [this_resid, evecs])
    
    return P

all_resids = []
all_2d_resids = []
all_pfls = []
all_fluxes = []

for pfl in tqdm.tqdm(sys.argv[1:]):
    data = pickle.load(open(pfl, 'rb'))
    for i in range(len(data["airmasses"])):
        all_resids.append(np.reshape(data["all_resids"][i], 31**2))
        all_2d_resids.append(data["all_resids"][i])
        all_pfls.append(pfl)
        all_fluxes.append(data["fluxes"][i])

all_pfls = np.array(all_pfls)

all_resids = np.array(all_resids)
all_fluxes = np.array(all_fluxes)

print("all_resids", all_resids.shape)

cmat = np.cov(all_resids.T)

print("cmat", cmat.shape)

evals, evecs = np.linalg.eig(cmat)
evecs = evecs.T

print("evals", evals.shape)
print("evecs", evecs.shape)

print("evals", [1 - sum(evals[:i+1])/sum(evals) for i in range(50)])

save_img([np.reshape(item, [31, 31]) for item in evecs], "evecs.fits")


all_fit_EVs = []
for i in tqdm.trange(len(all_resids)):
    sol = np.linalg.lstsq(evecs[:25].T, all_resids[i])[0]
    
    all_fit_EVs.append(sol/all_fluxes[i])
    #all_fit_EVs.append(fit_EVs(all_resids[i], evecs))

all_fit_EVs = np.array(all_fit_EVs)
print("all_fit_EVs", all_fit_EVs.shape)

save_img(all_fit_EVs, "all_fit_EVs.fits")

for i in range(25):
    this_NMAD = get_NMAD(all_fit_EVs[:,i])
    print("this_NMAD", i, this_NMAD)
    bad_inds = np.where(np.abs(all_fit_EVs[:,i]/this_NMAD) > 5.)

    print("bad fls", all_pfls[bad_inds])
