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
    

def get_mag_diff(x1, y1, x2, y2):
    mags = []

    for j in range(len(filts)):
        waves = linspace(filts[j][0], filts[j][1], 2000.)
        
        i1 = interp1d(x1, y1, kind = 'linear')(waves)
        i2 = interp1d(x2, y2, kind = 'linear')(waves)

        mags.append(
            -2.5*log10(
                (waves*i1).sum() / (waves*i2).sum()
                )
             )
    return mags


filts = [[3300,4102],
         [4102,5100],
         [5200,6289],
         [6289,7607],
         [7607,9200]]

filtnames = "UBVRI"

files_list = [glob.glob(item + "/*.txt") for item in sys.argv[1:]]

for i in range(len(files_list)):

    if len(files_list[i]) < 1:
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
        if all(yi == y0):
            plt.ylim(-0.01, 0.01)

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
plt.close()

mag_diffs = [[] for i in range(5)]

for i in range(len(files_list)):
    for j in range(i+1, len(files_list)):

        for star_name in unique_stars:
            
            indi = where(array(fl_to_nm(files_list[i])) == star_name)[0][0]
            indj = where(array(fl_to_nm(files_list[j])) == star_name)[0][0]



            dati = loadtxt(files_list[i][indi])
            datj = loadtxt(files_list[j][indj])

            mag_diff = get_mag_diff(dati[:,0], dati[:,1], datj[:,0], datj[:,j])
            
            assert fl_to_nm(files_list[i][indi]) == fl_to_nm(files_list[j][indj])
            print fl_to_nm(files_list[i][indi]),
            
            for item in mag_diff:
                print "%.3f " % item,
            print
                
            for k in range(len(mag_diff)):
                mag_diffs[k].append(mag_diff[k])
            

mag_diffs = array(mag_diffs)
abs_range = ceil((abs(mag_diffs).max())/0.01)*0.01


plt.figure(figsize = (12, 16))
for i in range(len(mag_diffs)):
    for make_color in range(2):
        plt.subplot(5,2,i*2+1)
        if not make_color:
            plt.hist(mag_diffs[i], bins = arange(-abs_range, abs_range, 0.002))
            plt.title(filtnames[i])
        else:
            if i < len(mag_diffs) - 1:
                plt.subplot(5,2,i*2+2)
                plt.hist(mag_diffs[i] - mag_diffs[i+1], bins = arange(-abs_range, abs_range, 0.002))
                plt.title(filtnames[i] + " - " + filtnames[i+1])

        plt.axvline(0)
plt.savefig("mag_diffs.pdf", bbox_inches = 'tight')
plt.close()
