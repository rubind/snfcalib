import pickle
import numpy as np
import pystan
import time
import tqdm
import sys
from statistics import mode
import glob
from FileRead import readcol

data_key = sys.argv[1] # Example: 122
min_phot_nights = int(sys.argv[2])
new_pfl = "all_stan_%s_minphot=%i.pickle" % (data_key, min_phot_nights)


[all_P_nights] = readcol("../filtered_extractions/Pnights_incomplete.txt", 'a')



print("Reading and concatenating pickles, assigning zeropoints...")
all_ZP_names = []
all_ZP_inds = []

all_data = {}

for pfl in tqdm.tqdm(np.sort(glob.glob("MFR_phot/*/*/*_%s_000_03-00_000.pickle" % data_key))):
    this_data = pickle.load(open(pfl, 'rb'))

    if len(this_data["nights"]) > 0:

        if all_P_nights.count(this_data["nights"][0]):
            this_ZP_name = this_data["nights"][0]
        else:
            this_ZP_name = pfl

        if all_ZP_names.count(this_ZP_name) == 0:
            all_ZP_names.append(this_ZP_name)

        all_ZP_inds += [all_ZP_names.index(this_ZP_name)]*len(this_data["xs"])

        for key in this_data:
            try:
                all_data[key] += list(this_data[key])
            except:
                all_data[key] = list(this_data[key])

print("Adding photometricity...")
all_data["photos"] = [int(all_P_nights.count(item) == 1) for item in all_data["nights"]]
print("Mean photometric ", np.mean(all_data["photos"]))

for key in all_data:
    all_data[key] = np.array(all_data[key])
    print(key, len(all_data[key]))

all_data["zp_inds"] = all_ZP_inds



print("Matching stars...")

all_obj_x_y = []
all_unique_star_inds = []

for i in tqdm.trange(len(all_data["xs"])):
    found = -10

    for j in range(len(all_obj_x_y)):
        if found == -10:
            if all_data["objects"][i] == all_obj_x_y[j][0]:
                if (all_data["xs"][i] - all_obj_x_y[j][1])**2. + (all_data["ys"][i] - all_obj_x_y[j][2])**2. < 7.**2.:
                    found = j

    if found == -10:
        all_unique_star_inds.append(len(all_obj_x_y)) # Starts with zero and then counts up
        all_obj_x_y.append([all_data["objects"][i], all_data["xs"][i], all_data["ys"][i]])
    else:
        all_unique_star_inds.append(found)

    if i % 5000 == 0:
        print("stars found so far ", len(all_obj_x_y))


print("unique_stars ", len(all_obj_x_y))

print("Identifying stars seen on at least %i photometric nights..." % min_phot_nights)

all_unique_star_inds = np.array(all_unique_star_inds)


assert len(all_obj_x_y) == len(np.unique(all_unique_star_inds))
obj_star_unique_enough_nights = []

for item in tqdm.tqdm(np.unique(all_unique_star_inds)):
    inds = np.where((all_unique_star_inds == item)*(all_data["photos"] == 1))
      
    #print("item", item)
    #print("inds ", inds)
    #print("obj_star[inds]", obj_star[inds])
    nights_obj_star_seen = np.unique(all_data["nights"][inds])
    #print("nights_obj_star_seen", nights_obj_star_seen)

    if len(nights_obj_star_seen) >= min_phot_nights:
        obj_star_unique_enough_nights.append(item)

print("obj_star unique", len(obj_star_unique_enough_nights))



all_stan = {}
for key in all_data:
    all_stan[key] = []


print("Keeping stars seen on at least %i photometric nights..." % min_phot_nights)
all_stan["obj_star_inds"] = []


for i in tqdm.trange(len(all_unique_star_inds)):
    if obj_star_unique_enough_nights.count(all_unique_star_inds[i]) > 0:
        for key in all_data:
            all_stan[key].append(all_data[key][i])
        all_stan["obj_star_inds"].append(obj_star_unique_enough_nights.index(all_unique_star_inds[i]))



for key in all_stan:
    all_stan[key] = np.array(all_stan[key])


all_stan["obj_star_unique_enough_nights"] = obj_star_unique_enough_nights
all_stan["all_ZP_names"] = all_ZP_names
all_stan["the_max"] = mode(all_stan["zp_inds"])

print("the_max", all_stan["the_max"])
print(sum(all_stan["zp_inds"] == all_stan["the_max"]))
print("ZP name for the max", all_ZP_names[all_stan["the_max"]])


print("Observed with this zeropoint: ", np.unique(all_stan["objects"][np.where(all_stan["zp_inds"] == all_stan["the_max"])]))


pickle.dump(all_stan, open(new_pfl, 'wb'))
