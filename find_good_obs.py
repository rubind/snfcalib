from numpy import *
from FileRead import readcol, writecol
import commands

[files, standards, airmasses, good_nights] = readcol("stdStars_0200_P.txt", 'aafi')
files = array(files)
standards = array(standards)


print "Reading Greg's list"
[bad_files] = readcol("bad_list_for_dr.dat", 'a') 
print "Reading Yannick's list"
f = open("stdstars_02-00_good_list_from_Yannick.txt")
yannick_lines = f.read()
f.close()

print yannick_lines[-200:]
print files
print bad_files


good_file_mask = []
for file in files:
    file_okay = 1
    for bad_file in bad_files:
        file_okay -= file.count(bad_file)

    if yannick_lines.count(file.split("/")[-1]) == 0:
        file_okay = 0
    
    good_file_mask.append(file_okay)
    if file_okay < 0 or file_okay > 1:
        print "Error!"
        sys.exit(1)
        
good_file_mask = array(good_file_mask)

print good_file_mask, -sum(good_file_mask) + len(good_file_mask), len(good_file_mask), "good files found"



#inds = where(standards != "HZ43")
inds = where((standards != "HZ43")*good_file_mask)


#inds = where((standards == "GD71") + (standards == "GD153") + (standards == "G191B2B") + (standards == "Feige34") + (standards == "BD+284211") + (standards == "Feige110")
#             )


#################################### Starts Here ############################################

[files, standards, airmasses, good_nights] = [item[inds] for item in [files, standards, airmasses, good_nights]]




#writecol("stdStars_0200_P_includingbad.txt", [files, standards, airmasses, good_nights])

assert not any(good_nights != 1), "Some non-photmetric nights found!"

airmass_dict_2 = {}
airmass_dict_4 = {}

for i in range(len(files)):
    parsed = files[i].replace("/", "_").split("_")
    night = parsed[5] + "_" + parsed[6]
    channel4 = files[i].count("_4_038_")

    try:
        if channel4:
            airmass_dict_4[night].append(airmasses[i])
        else:
            airmass_dict_2[night].append(airmasses[i])
    except:
        if channel4:
            airmass_dict_4[night] = [airmasses[i]]
        else:
            airmass_dict_2[night] = [airmasses[i]]

    if parsed[12] != "038":
        print "ERROR!", files[i]
        sys.exit(1)


for night in set(airmass_dict_2.keys() + airmass_dict_4.keys()):
    try:
        airmass_dict_2[night] = set(airmass_dict_2[night])
        airmass_dict_4[night] = set(airmass_dict_4[night])
    except:
        airmass_dict_2[night] = []
        airmass_dict_4[night] = []

    
    if (len(airmass_dict_2[night]) < 2) or (len(airmass_dict_4[night]) < 2): # If only one file for either channel
        dir = night.replace("_", "/")

        print "_"*20
        bad_dir = "sps/snovae/SRBregister/Prod/02-00/" + dir

        mask = [file.count(bad_dir) == 0 for file in files]
        inds = where(mask)
        [files, standards, airmasses, good_nights] = [item[inds] for item in [files, standards, airmasses, good_nights]]



final_ambig_list = [] # files, with 2/4 replaced with ABCD
final_airmasses = ["None" for i in range(len(files))]
final_nights = ["None" for i in range(len(files))]
final_2s = ["None" for i in range(len(files))]
final_4s = ["None" for i in range(len(files))]
final_standards = ["None" for i in range(len(files))]

for i in range(len(files)):
    ambig = files[i].replace("_4_038_", "_ABCD_038_").replace("_2_038_", "_ABCD_038_")
    if not final_ambig_list.count(ambig):
        final_ambig_list.append(ambig)

    ind = final_ambig_list.index(ambig)

    
    if files[i].count("_4_038_"):
        final_4s[ind] = files[i]
    elif files[i].count("_2_038_"):
        final_2s[ind] = files[i]


    parsed = files[i].replace("/", "_").split("_")
    night = parsed[5] + "_" + parsed[6]
    
    final_nights[ind] = night
    final_airmasses[ind] = airmasses[i]
    final_standards[ind] = standards[i]

[final_airmasses, final_nights, final_2s, final_4s, final_standards] = [item[:len(final_ambig_list)] for item in [final_airmasses, final_nights, final_2s, final_4s, final_standards]]

final_night_inds = [0]
for i in range(1, len(final_nights)):
    if final_nights[i] != final_nights[i-1]:
        final_night_inds.append(final_night_inds[-1] + 1)
    else:
        final_night_inds.append(final_night_inds[-1])
        

writecol("stdStars_0200_P_good.txt", [final_night_inds, final_nights, final_2s, final_4s, final_airmasses, final_standards])


