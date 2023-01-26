import pickle
import numpy as np
import pystan
import time
import tqdm
import sys
from statistics import mode


all_data = pickle.load(open(sys.argv[1], 'rb'))
min_phot_nights = int(sys.argv[2])
new_pfl = sys.argv[1].replace("data", "stan").replace(".", "_minphot=%i." % min_phot_nights)

assert sys.argv[1] != new_pfl


for key in all_data:
    print(key, len(all_data[key]))
    print(all_data[key])

print("Filtering on S/N 10")

good_inds = np.where(all_data["fluxes"]/all_data["dfluxes"] > 10)

for key in all_data:
    all_data[key] = all_data[key][good_inds]
    print(key, len(all_data[key]))
    


obj_star = np.array([all_data["objs"][i] + "___" + str(all_data["star_inds"][i]) for i in range(len(all_data["objs"]))])

print("obj_star unique", len(np.unique(obj_star)))
print("star_inds unique", len(np.unique(all_data["star_inds"]))) # This line shows that each star_ind is only unique in an image, not globally

print("Filtering stars only seen on fewer than %i photometric nights..." % min_phot_nights)
print("obj_star ", obj_star)

obj_star_unique = []

for item in tqdm.tqdm(np.unique(obj_star)):
    inds = np.where((obj_star == item)*(all_data["photos"] == 1))
      
    #print("item", item)
    #print("inds ", inds)
    #print("obj_star[inds]", obj_star[inds])
    nights_obj_star_seen = all_data["nights"][inds]
    #print("nights_obj_star_seen", nights_obj_star_seen)

    if len(nights_obj_star_seen) >= min_phot_nights:
        obj_star_unique.append(item)

print("obj_star unique", len(obj_star_unique))


all_stan = {}
for key in all_data:
    all_stan[key] = []
all_stan["obj_star_inds"] = []


for i in tqdm.trange(len(all_data["star_inds"])):
    if obj_star_unique.count(obj_star[i]) > 0:
        for key in all_data:
            all_stan[key].append(all_data[key][i])
        all_stan["obj_star_inds"].append(obj_star_unique.index(obj_star[i]))


unique_zps = list(np.sort(np.unique(all_stan["zp_inds"])))

all_stan["zp_inds"] = [unique_zps.index(item) for item in all_stan["zp_inds"]]
print("len(all_stan)", len(all_stan["zp_inds"]))


assert len(all_stan["zp_inds"]) == len(all_stan["fluxes"])

for key in all_stan:
    all_stan[key] = np.array(all_stan[key])

print("zp_inds", all_stan["zp_inds"])

all_stan["obj_star_unique"] = obj_star_unique
all_stan["the_max"] = mode(all_stan["zp_inds"])

print("the_max", all_stan["the_max"])
print(sum(all_stan["zp_inds"] == all_stan["the_max"]))

pickle.dump(all_stan, open(new_pfl, 'wb'))
