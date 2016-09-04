from numpy import *
import glob
import matplotlib.pyplot as plt
import sys
from FileRead import readcol
from matplotlib.colors import hsv_to_rgb
from scipy.interpolate import interp1d


def fl_to_nm(fl):
    if isinstance(fl, list):
        return [fl_to_nm(item) for item in fl]
    else:
        return fl.split("/")[-1]
    


files_list = [glob.glob(item + "/*.txt") for item in sys.argv[1:]]

for i in range(len(files_list)):

    if len(files_list[i]) < 2:
        files_list[i] = glob.glob(sys.argv[1+i] + "/standards_txt/*txt")
    files_list[i].sort()

unique_stars = fl_to_nm(files_list[0])

print unique_stars

for i in range(1, len(files_list)):
    print set(fl_to_nm(files_list[i]))
    unique_stars = list(set(unique_stars).intersection(set(fl_to_nm(files_list[i]))))

print unique_stars

for i in range(len(files_list)):
    files_list[i] = [item for item in files_list[i] if unique_stars.count(item.split("/")[-1])]

print files_list

plt.figure(figsize = (10,3*len(unique_stars)))



    
for ind, star_name in enumerate(unique_stars):
    ind0 = where(array(fl_to_nm(files_list[0])) == star_name)[0][0]

    [x0, y0] = readcol(files_list[0][ind0], 'ff')

    for i in range(1, len(files_list)):
        indi = where(array(fl_to_nm(files_list[i])) == star_name)[0][0]

        [xi, yi] = readcol(files_list[i][indi], 'ff')
        
        if not all(x0 == xi):
            yi = interp1d(xi, yi, kind = 'linear', bounds_error = False)(x0)
        

        plt.subplot(len(unique_stars), 1, ind+1)
        plt.plot(x0, -2.5*log10(yi/y0), label = "-2.5*log10(%s/%s)"  % (files_list[i][indi], files_list[0][ind0]))

    plt.legend(loc = 'best', fontsize = 8)

    plt.title(star_name)
    plt.axhline(0)

ylim = [1000, -1000]

for i in range(len(unique_stars)):
    plt.subplot(len(unique_stars), 1, i+1)

    ylim = [min(plt.ylim()[0], ylim[0]),
            max(plt.ylim()[1], ylim[1])]

ylim = clip(ylim, -0.1, 0.1)

for i in range(len(unique_stars)):
    plt.subplot(len(unique_stars), 1, i+1)
    
    plt.ylim(ylim)
    

plt.savefig("iterative_to_new.pdf", bbox_inches = 'tight')

