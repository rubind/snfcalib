import pickle
import numpy as np
import pystan
import time
import tqdm
import sys
import glob
from FileRead import readcol

def get_objs_pfls(pfl_glob):
    objs_filts_pfls = []
    
    for pfl in tqdm.tqdm(np.sort(pfl_glob)):
        this_data = pickle.load(open(pfl, 'rb'))

        if len(this_data["nights"]) > 0:
            objs_filts_pfls.append((this_data["objects"][0], pfl.split("_")[-4], pfl))
    print("objs_filts_pfls", len(objs_filts_pfls), objs_filts_pfls[:5])
    return objs_filts_pfls

                
            
def get_all_objs_with_phot(all_P_nights, pfl_glob):
    objs_with_phot = []
    all_objs = []
    
    for pfl in tqdm.tqdm(np.sort(pfl_glob)):
        this_data = pickle.load(open(pfl, 'rb'))

        if len(this_data["nights"]) > 0:
            if all_P_nights.count(this_data["nights"][0]):
                objs_with_phot.append(this_data["objects"][0])
            all_objs.append(this_data["objects"][0])
        
    objs_with_phot = list(set(objs_with_phot))
    print("objs_with_phot", len(objs_with_phot), objs_with_phot[:5])

    all_objs = list(set(all_objs))
    print("all_objs", len(all_objs))
    
    return objs_with_phot


def get_stars(obj, filt, objs_with_phot, objs_filts_pfls):
    assert objs_with_phot.count(obj)
    
    print("Matching stars...")

    all_x_y = []

    for k in range(len(objs_filts_pfls)):
        if objs_filts_pfls[k][0] == obj and objs_filts_pfls[k][1] == filt:
            this_data = pickle.load(open(objs_filts_pfls[k][2], 'rb'))

            for i in range(len(this_data["xs"])):
                found = -10

                for j in range(len(all_x_y)):
                    if found == -10:
                        if (this_data["xs"][i] - np.mean(all_x_y[j][0]))**2. + (this_data["ys"][i] - np.mean(all_x_y[j][1]))**2. < 7.**2.:
                            found = j
                            all_x_y[j][0].append(this_data["xs"][i]) # Update x position list
                            all_x_y[j][1].append(this_data["ys"][i]) # Update y position list


                if found == -10:
                    all_x_y.append([[this_data["xs"][i]], [this_data["ys"][i]]])


    print("unique_stars ", len(all_x_y), all_x_y[:5])

    print("Identifying stars seen at least %i times..." % min_obs_per_star)
    for i in range(len(all_x_y))[::-1]:
        if len(all_x_y[i][0]) < min_obs_per_star:
            del all_x_y[i]

    print("unique_stars ", len(all_x_y), all_x_y[:5])            
    
    print("averaging positions...")

    for i in range(len(all_x_y)):
        if np.random.random() < 0.001:
            print("RMS x", len(all_x_y[i][0]), np.std(all_x_y[i][0], ddof=1))
            print("RMS y", len(all_x_y[i][1]), np.std(all_x_y[i][1], ddof=1))

        all_x_y[i][0] = np.mean(all_x_y[i][0])
        all_x_y[i][1] = np.mean(all_x_y[i][1])

    return all_x_y

def add_to_all_stan(all_stan, prefix, item):
    if all_stan[prefix + "_names"].count(item) == 0:
        all_stan[prefix + "_names"].append(item)
    all_stan[prefix + "_inds"].append(all_stan[prefix + "_names"].index(item))
    return all_stan
    

def make_all_stan(all_stars_to_use, objs_filts_pfls):
    all_stan = dict(all_ZP_names = [], all_ZP_inds = [],
                    all_delta_gray_names = [], all_delta_gray_inds = [],
                    all_instr_mags = [], all_instr_dmags = [],
                    all_star_names = [], all_star_inds = [],
                    all_filt_names = [], all_filt_inds = [],
                    all_airmasses = [])

    
    # Want zeropoint per filter per night, so ZP_names will be (night, filter)
    # Also want delta_grays (shared between filters) per observation for non-photometric nights, so delta_gray_names will be (night) or (observation)
    # star_names should be (target, filt, x, y)

    for obj, filt in tqdm.tqdm(all_stars_to_use):
        for objs_filts_pfl in objs_filts_pfls:
            if objs_filts_pfl[0] == obj and objs_filts_pfl[1] == filt:
                print("objs_filts_pfl", obj, filt, objs_filts_pfl)

                this_data = pickle.load(open(objs_filts_pfl[2], 'rb'))

                #for key in this_data:
                #    print("this_data", key)

                if all_P_nights.count(this_data["nights"][0]):
                    delta_gray_name = this_data["nights"][0]
                else:
                    delta_gray_name = objs_filts_pfl[2].split("/")[-1][:17]


                for i in range(len(this_data["xs"])):
                    matched = 0
                    for star_to_use_x, star_to_use_y in all_stars_to_use[obj, filt]:
                        if (this_data["xs"][i] - star_to_use_x)**2. + (this_data["ys"][i] - star_to_use_y)**2. < 7**2 and matched == 0:

                            ZP_name = (this_data["nights"][i], filt)

                            all_stan = add_to_all_stan(all_stan, prefix = "all_ZP", item = ZP_name)
                            all_stan = add_to_all_stan(all_stan, prefix = "all_delta_gray", item = delta_gray_name)

                            star_name = (obj, filt, star_to_use_x, star_to_use_y)
                            all_stan = add_to_all_stan(all_stan, prefix = "all_star", item = star_name)

                            all_stan = add_to_all_stan(all_stan, prefix = "all_filt", item = filt)

                            all_stan["all_airmasses"].append(this_data["airmasses"][i])
                            all_stan["all_instr_mags"].append(-2.5*np.log10(this_data["fluxes"][i]/this_data["exptimes"][i]))
                            all_stan["all_instr_dmags"].append(2.5/np.log(10.) * this_data["dfluxes"][i]/this_data["fluxes"][i])
                            
                            matched = 1
                            
    return all_stan



min_obs_per_star = int(sys.argv[1])
#min_phot_per_target = int(sys.argv[2])
#min_phot = int(sys.argv[2])

match_str = sys.argv[2] #"?" #"[UBVRI]"
only_phot = int(sys.argv[3])

new_pfl = "all_stan_minobsstar=%i_%s%s.pickle" % (min_obs_per_star, match_str, "_onlyphot"*only_phot) # minphottarg=%i.pickle, min_phot_per_target)



#pfl_glob = glob.glob("MFR_phot/13/339/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/167/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/304/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/331/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/267/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/265/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/180/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/151/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/181/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/14/237/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/14/356/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/157/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/327/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/280/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/252/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/115/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/001/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/240/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/261/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/290/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/15/109/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/287/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/362/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/345/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/364/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/292/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/316/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/009/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/172/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/205/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/14/236/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/011/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/16/101/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/239/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/275/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/15/076/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/342/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/197/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/330/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/196/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/337/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/270/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/269/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/317/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/165/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/309/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/114/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/147/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/134/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/130/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/104/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/116/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/142/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/232/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/304/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/295/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/17/113/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/296/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/15/077/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/289/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/307/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/340/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/337/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/252/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/245/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/016/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/240/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/330/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/287/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/134/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/253/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/129/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/312/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/224/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/235/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/004/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/358/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/084/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/152/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/102/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/14/235/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/220/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/194/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/120/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/285/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/315/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/274/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/267/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/14/300/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/235/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/342/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/094/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/332/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/282/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/365/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/238/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/286/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/156/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/243/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/14/242/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/15/054/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/15/110/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/241/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/245/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/321/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/322/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/176/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/15/082/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/352/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/360/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/282/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/162/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/14/261/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/089/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/237/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/260/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/265/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/171/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/300/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/139/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/335/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/266/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/230/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/258/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/109/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/135/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/300/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/347/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/350/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/14/243/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/122/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/279/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/092/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/255/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/131/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/14/185/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/149/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/14/355/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/262/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/245/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/199/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/10/284/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/014/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/13/121/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/12/182/*_12" + match_str + "_000_*.pickle") + glob.glob("MFR_phot/11/247/*_12" + match_str + "_000_*.pickle")



pfl_glob = glob.glob("MFR_phot/*/*/*_12" + match_str + "_000_03-*.pickle")

[all_P_nights] = readcol("../filtered_extractions/Pnights_incomplete.txt", 'a')

if only_phot:
    pfl_glob = [item for item in pfl_glob if all_P_nights.count(item.split("/")[-1][:6]) > 0]

objs_with_phot = get_all_objs_with_phot(all_P_nights, pfl_glob)
objs_filts_pfls = get_objs_pfls(pfl_glob)


all_stars_to_use = {}

for obj in tqdm.tqdm(objs_with_phot):
    for filt in set([item[1] for item in objs_filts_pfls if item[0] == obj]):
        print(obj, filt)
        all_x_y = get_stars(obj, filt, objs_with_phot = objs_with_phot, objs_filts_pfls = objs_filts_pfls)
            
        if len(all_x_y) > 0:
            all_stars_to_use[(obj, filt)] = all_x_y


            
all_stan = make_all_stan(all_stars_to_use, objs_filts_pfls)


modal_ZP_ind = 1000000
modal_ZP_count = -1

for ind in set(all_stan["all_ZP_inds"]):
    if all_stan["all_ZP_inds"].count(ind) > modal_ZP_count:
        modal_ZP_count = all_stan["all_ZP_inds"].count(ind)
        modal_ZP_ind = ind
        
print("modal_ZP_count", modal_ZP_count, "modal_ZP_ind", modal_ZP_ind)
    
print("modal_ZP_ind", modal_ZP_ind, all_stan["all_ZP_inds"].count(modal_ZP_ind))
modal_ZP_name = all_stan["all_ZP_names"][modal_ZP_ind]
print("modal_ZP_name", modal_ZP_name)

all_stan["modal_ZP_name"] = modal_ZP_name[0]

all_stan["ref_ZP_inds"] = []
for i in range(len(all_stan["all_ZP_names"])):
    if all_stan["all_ZP_names"][i][0] == all_stan["modal_ZP_name"]:
        all_stan["ref_ZP_inds"].append(i)

print("ref_ZP_inds", all_stan["ref_ZP_inds"])

all_stan["n_obs"] = len(all_stan["all_ZP_inds"])
all_stan["n_ZP"] = len(all_stan["all_ZP_names"])
all_stan["n_delta_gray"] = len(all_stan["all_delta_gray_names"])
all_stan["n_stars"] = len(all_stan["all_star_names"])

night_names = list(set([item[:6] for item in all_stan["all_delta_gray_names"]]))
night_names.sort()

print("night_names", night_names[:5])

all_stan["all_delta_gray_night_inds"] = [night_names.index(item[:6]) for item in all_stan["all_delta_gray_names"]]
all_stan["n_night"] = len(night_names)

for key in all_stan:
    try:
        print("all_stan", key, len(all_stan[key]), all_stan[key][:5])
    except:
        print("all_stan", key, all_stan[key])
        
pickle.dump(all_stan, open(new_pfl, 'wb'))

