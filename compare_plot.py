from numpy import *
import glob
import matplotlib.pyplot as plt
import sys
from FileRead import readcol
from matplotlib.colors import hsv_to_rgb


def get_color(this_med, median_ratios):
    if isnan(this_med):
        return 'k'
    ind = median_ratios.index(this_med)
    assert ind != -1, "weird ratio!"

    ind = float(ind)/(len(median_ratios) - 1.)*5. % 1.

    return hsv_to_rgb(array([[[ind, 1, 1]]]))[0,0]


    


files1 = glob.glob(sys.argv[1] + "/*.txt")
files2 = [item.split("/")[-1] for item in glob.glob(sys.argv[2] + "/*.txt")]

print files1
print files2

plt.figure(figsize = (10,100))

star_ratios = {}
median_ratios = []

for file1 in files1:
    star_file = file1.split("/")[-1]
    star_name = star_file.replace(".txt", "")

    if files2.count(star_file):
        [lamb1, flux1] = readcol(file1, 'ff')
        [lamb2, flux2] = readcol(sys.argv[2] + "/" + star_file, 'ff')
        
        
        assert all(lamb1 == lamb2), "Difference!" + str(list(lamb1 - lamb2))

        star_ratios[star_name] = [lamb1, -2.5*log10(flux1/flux2)]
        median_ratios.append(median( star_ratios[star_name][1] ))
        

median_ratios.sort()
print median_ratios


for ind, star_name in enumerate(star_ratios):
    this_med = median(star_ratios[star_name][1])
    #color_bright = get_color(this_med, median_ratios)
    color_bright = 'k'
    plt.subplot(len(star_ratios), 1, ind+1)
    plt.plot(star_ratios[star_name][0], star_ratios[star_name][1], label = star_name, color = color_bright)
    #plt.text(3500 + ind*6000, this_med, star_name, color = 'k', horizontalalignment = 'center', verticalalignment = 'center', backgroundcolor = color_bright)
    plt.title(star_name)
    plt.axhline(0)


name1 = sys.argv[1].split("/standard")[0].split("/")[-1] # I use standard_txt and standards_txt, so this will have to do.
name2 = sys.argv[2].split("/standard")[0].split("/")[-1]


plt.ylabel("-2.5*log10 " + name1 + " / " + name2)
plt.savefig("iterative_to_new.pdf")

