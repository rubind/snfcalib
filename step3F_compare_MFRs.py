import subprocess
from FileRead import readcol
import numpy as np
import matplotlib.pyplot as plt
import pickle

def NMAD(vals):
    return 1.4826*np.median(np.abs(vals - np.median(vals)))

def worse_than(vals):
    return np.sum(np.abs(vals) > 0.1)/float(len(vals))

def compare_two(fls1, MFRs1, fls2, MFRs2, nt):
    inds1 = []
    inds2 = []

    for i in range(len(fls1)):
        if fls1[i][:6] == nt:
            inds1.append(i)

    for i in range(len(fls2)):
        if fls2[i][:6] == nt:
            inds2.append(i)


    

    matches = []
    fls_in_order = []
    for i in inds1:
        for j in inds2:
            if fls1[i] == fls2[j]:
                matches.append(MFRs1[i] - MFRs2[j])
                fls_in_order.append(fls1[i])

    if len(matches) > 1:
        matches = np.array(matches)
        matches -= np.median(matches)

        inds = np.where(np.abs(matches) > 0.1)[0]
        if len(inds) > 0:
            print("bad 0.1 ", [fls_in_order[ind] for ind in inds])
        inds = np.where(np.abs(matches) > 0.25)[0]
        if len(inds) > 0:
            print("very bad 0.25 ", [fls_in_order[ind] for ind in inds])
        inds = np.where(np.abs(matches) > 1)[0]
        if len(inds) > 0:
            print("extremely bad 1.0 ", [fls_in_order[ind] for ind in inds])
        return matches
    else:
        return []


def compare_three(fls1, MFRs1, fls2, MFRs2, fls3, MFRs3, nt):
    inds1 = []
    inds2 = []
    inds3 = []

    for i in range(len(fls1)):
        if fls1[i][:6] == nt:
            inds1.append(i)

    for i in range(len(fls2)):
        if fls2[i][:6] == nt:
            inds2.append(i)

    for i in range(len(fls3)):
        if fls3[i][:6] == nt:
            inds3.append(i)


    matches12 = []
    matches13 = []
    matches23 = []

    fls_in_order = []
    for i in inds1:
        for j in inds2:
            for k in inds3:
                if fls1[i] == fls2[j] and fls3[k] == fls1[i]:
                    matches12.append(MFRs1[i] - MFRs2[j])
                    matches13.append(MFRs1[i] - MFRs3[k])
                    matches23.append(MFRs2[j] - MFRs3[k])
                    fls_in_order.append(fls1[i])

    if len(matches12) > 1:
        matches12 = np.array(matches12)
        matches12 -= np.median(matches12)
        
        matches13 = np.array(matches13)
        matches13 -= np.median(matches13)

        matches23 = np.array(matches23)
        matches23 -= np.median(matches23)

        return matches12, matches13, matches23
    else:
        return [], [], []



def filter_dup(fls, MFRs):
    fls_MFRs = [(fls[i], MFRs[i]) for i in range(len(fls))]
    print("before ", len(fls))
    fls_MFRs = list(set(fls_MFRs))
    fls = [item[0] for item in fls_MFRs]
    MFRs = np.array([item[1] for item in fls_MFRs])
    print("after ", len(fls))
    return fls, MFRs


my_MFRs = subprocess.getoutput("grep gray_zp logs/log_* | grep -v '\['").split('\n')
my_fls = [item.split(None)[1] for item in my_MFRs]
my_MFRs = [-float(item.split(None)[2]) for item in my_MFRs] # Negative to go from zeropoint to exiction

my_fls, my_MFRs = filter_dup(my_fls, my_MFRs)

[pipefls, airmass, NA, NA, pipedmag] = readcol("/home/aldering/Cosmo_Analysis/BLACKSTONE/MFRvals.txt", 'af,ff,f')
pipefls, pipedmag = filter_dup(pipefls, pipedmag)

my_count = 0
pipe_count = 0

for fl in list(np.sort(np.unique(my_fls + pipefls))):
    if pipefls.count(fl) < 1:
        print("mine but not pipe ", fl)
        my_count += 1
    if my_fls.count(fl) < 1:
        print("pipe but not mine ", fl)
        pipe_count += 1

print("my_count", my_count)
print("pipe_count", pipe_count)


(stan_data, aux_info, fit_params) = pickle.load(open("../non_photo_cal_gray/fit_params_4000_NP=1.pickle", 'rb'))

alpha_fls = []
alpha_MFRs = []

for i in range(len(aux_info["blue_red"])):
    try:
        aux_info["blue_red"][i][0].split("/")[-1][10]
        fl = aux_info["blue_red"][i][0].split("/")[-1][:14]
    except:
        aux_info["blue_red"][i][1].split("/")[-1][10]
        fl = aux_info["blue_red"][i][1].split("/")[-1][:14]

    alpha_fls.append(fl)
    alpha_MFRs.append(np.median(fit_params["delta_gray"][:,i]))


alpha_fls, alpha_MFRs = filter_dup(alpha_fls, alpha_MFRs)

my_vs_alpha = []
pipe_vs_alpha = []
my_vs_pipe = []

matches12 = []
matches13 = []
matches23 = []

for nt in np.unique([item[:6] for item in my_fls]):
    my_vs_alpha.extend(  compare_two(my_fls, my_MFRs, alpha_fls, alpha_MFRs, nt)  )
    pipe_vs_alpha.extend(  compare_two(pipefls, pipedmag, alpha_fls, alpha_MFRs, nt)  )
    my_vs_pipe.extend(  compare_two(my_fls, my_MFRs, pipefls, pipedmag, nt)  )

    m12, m13, m23 = compare_three(my_fls, my_MFRs, alpha_fls, alpha_MFRs, pipefls, pipedmag, nt)
    matches12.extend(m12)
    matches13.extend(m13)
    matches23.extend(m23)



#all_hist = np.array(all_hist)

#plt.hist(all_hist, bins = 200)
#plt.yscale('log')
#plt.title(str(np.median(all_hist)) + " " + str(NMAD(all_hist)))
#plt.show()

print("All pairwise matches:")

print("my_vs_alpha entries: %i NMAD: %.4f RMS: %.4f >0.1: %.3f" % (len(my_vs_alpha), NMAD(my_vs_alpha), np.std(my_vs_alpha, ddof=1), worse_than(my_vs_alpha)))
print("pipe_vs_alpha entries: %i NMAD: %.4f RMS: %.4f >0.1: %.3f" % (len(pipe_vs_alpha), NMAD(pipe_vs_alpha), np.std(pipe_vs_alpha, ddof=1), worse_than(pipe_vs_alpha)))
print("my_vs_pipe entries: %i NMAD: %.4f RMS: %.4f >0.1: %.3f" %(len(my_vs_pipe), NMAD(my_vs_pipe), np.std(my_vs_pipe, ddof=1), worse_than(my_vs_pipe)))

print("All triplets:")

print("my_vs_alpha entries: %i NMAD: %.4f RMS: %.4f >0.1: %.3f" % (len(matches12), NMAD(matches12), np.std(matches12, ddof=1), worse_than(matches12)))
print("pipe_vs_alpha entries: %i NMAD: %.4f RMS: %.4f >0.1: %.3f" % (len(matches23), NMAD(matches23), np.std(matches23, ddof=1), worse_than(matches23)))
print("my_vs_pipe entries: %i NMAD: %.4f RMS: %.4f >0.1: %.3f" %(len(matches13), NMAD(matches13), np.std(matches13, ddof=1), worse_than(matches13)))

