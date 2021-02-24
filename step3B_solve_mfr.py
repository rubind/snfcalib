import pickle
import numpy as np
import pystan
import time
import tqdm
import sys
from statistics import mode


all_data = pickle.load(open(sys.argv[1], 'rb'))
new_pfl = sys.argv[1].replace("data", "stan")

assert sys.argv[1] != new_pfl


for key in all_data:
    print(key, len(all_data[key]))
    print(all_data[key])

print("Filtering on S/N 10")

good_inds = np.where(all_data["fluxes"]/all_data["dfluxes"] > 10)

for key in all_data:
    all_data[key] = all_data[key][good_inds]
    print(key, len(all_data[key]))
    


obj_star_inds = [(all_data["objs"][i], all_data["star_inds"][i]) for i in range(len(all_data["objs"]))]
obj_star_unique = list(set(obj_star_inds))

print("obj_star_unique", len(obj_star_unique))
print("star_inds unique", len(set(all_data["star_inds"]))) # This line shows that each star_ind is only unique in an image, not globally

print("Filtering stars only seen once...")
print(time.asctime())
obj_star_unique = [item for item in obj_star_unique if obj_star_inds.count(item) > 1]
print(time.asctime())

print("obj_star_unique", len(obj_star_unique))


all_stan = {}
for key in all_data:
    all_stan[key] = []
all_stan["obj_star_inds"] = []


for i in tqdm.trange(len(all_data["star_inds"])):
    if obj_star_unique.count(obj_star_inds[i]) > 0:
        for key in all_data:
            all_stan[key].append(all_data[key][i])
        all_stan["obj_star_inds"].append(obj_star_unique.index(obj_star_inds[i]))


unique_zps = list(np.sort(np.unique(all_stan["zp_inds"])))

all_stan["zp_inds"] = [unique_zps.index(item) for item in all_stan["zp_inds"]]



assert len(all_stan["zp_inds"]) == len(all_stan["fluxes"])

for key in all_stan:
    all_stan[key] = np.array(all_stan[key])

print("zp_inds", all_stan["zp_inds"])

all_stan["obj_star_unique"] = obj_star_unique
all_stan["the_max"] = mode(all_stan["zp_inds"])

print("the_max", all_stan["the_max"])
print(sum(all_stan["zp_inds"] == all_stan["the_max"]))

pickle.dump(all_stan, open(new_pfl, 'wb'))
