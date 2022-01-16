import numpy as np
from matplotlib import use
use("PDF")
import matplotlib.pyplot as plt
from FileRead import readcol
import sys
import glob
from scipy.interpolate import interp1d

def get_NMAD(vals):
    vals = np.array(vals)
    return 1.4826*np.median(np.abs(vals - np.median(vals)))


filts = [[3300,4102],
         [4102,5100],
         [5200,6289],
         [6289,7607],
         [7607,9200]]

max_lim = 0.02


all_standards = []

for path in sys.argv[1:]:
    fls = glob.glob(path + "/standards_txt/*")
    all_standards += [fl.split("/")[-1].split(".")[0] for fl in fls]

all_standards = np.sort(np.unique(all_standards))

n_plots = len(all_standards) + len(filts) + len(filts) - 1

plt.figure(figsize = (10, len(all_standards)*4))

[NA, NA, star_for_exp, NA, NA, exp_for_star] = readcol("all_RA_Dec_obj.txt", 'aa,a,ff,f')

all_offsets = [[] for filt in filts]
all_short_offsets = [[] for filt in filts]
all_long_offsets = [[] for filt in filts]


for path, color in zip(sys.argv[1:], ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf"]):

    for i in range(len(all_standards)):
        plt.subplot(n_plots, 1, i+1)

        print(path)
        [x, y, dy] = readcol(path + "/standards_txt/" + all_standards[i] + ".txt", 'fff')


    
        [xorig, yorig, NA] = readcol(sys.argv[1] + "/standards_txt/" + all_standards[i] + ".txt", 'fff')
    
        if len(y) > 1 and len(yorig) > 1:
            orig = interp1d(np.concatenate(([2*xorig[0] - xorig[1]], xorig, [2*xorig[-1] - xorig[-2]])),
                            np.concatenate(([yorig[0]], yorig, [yorig[-1]])), kind = 'linear')(x)
            
            the_label = path
            print("the_label ", the_label)
            plt.fill_between(x, -2.5*np.log10(y/orig) - (2.5/np.log(10.))*dy/y, -2.5*np.log10(y/orig) + (2.5/np.log(10.))*dy/y, alpha = 0.5, linewidth = 0,
                             label = the_label, zorder = np.random.random(), color = color
                             )
       
            if path != sys.argv[1]:
                mag_fn = interp1d(x, -2.5*np.log10(y/orig), kind = 'linear')
                for j in range(len(filts)):
                    xvals = np.arange(filts[j][0], filts[j][1] + 0.1, 1.)
                    all_offsets[j].append(np.mean(mag_fn(xvals)))

                    ind = star_for_exp.index(all_standards[i])
                    if exp_for_star[ind] < 12:
                        all_short_offsets[j].append(np.mean(mag_fn(xvals)))
                    else:
                        all_long_offsets[j].append(np.mean(mag_fn(xvals)))
                
                    


            plt.title(all_standards[i], size = 10)
            plt.axhline(0)
            plt.legend(loc = 'best', fontsize = 5)
            plt.xlabel("Wavelength", size = 10)

            plt.ylabel("-2.5*log$_{10}$ (Run/\n%s)" % sys.argv[1], size = 8)

            plt.xticks(size = 8)
            plt.yticks(size = 8)


for i in range(len(all_standards)):
    plt.subplot(n_plots, 1, i+1)
    plt.ylim(-max_lim, max_lim)


for j in range(len(filts)):
    plt.subplot(n_plots, 1, len(all_standards)+1+j)
    plt.hist(all_offsets[j])
    plt.title("UBVRI"[j] + " Median %.4f Mean %.4f NMAD %.4f\nLong: Median %.4f Mean %.4f NMAD %.4f RMS %.4f\nAbs Max All %.4f" % (np.median(all_offsets[j]), np.mean(all_offsets[j]), get_NMAD(all_offsets[j]),
                                                                                                                              np.median(all_long_offsets[j]), np.mean(all_long_offsets[j]), get_NMAD(all_long_offsets[j]), np.std(all_long_offsets[j], ddof=1),
                                                                                                                              np.max(np.abs(all_offsets[j]))
                                                                                                                              ))


for j in range(len(filts) - 1):
    plt.subplot(n_plots, 1, len(all_standards)+1+j + len(filts))
    color_offsets = np.array(all_offsets[j]) - np.array(all_offsets[j+1])
    plt.hist(color_offsets)
    plt.title("UBVRI"[j] + "-" + "UBVRI"[j+1] + " Median %.4f Mean %.4f NMAD %.4f" % (np.median(color_offsets), np.mean(color_offsets), get_NMAD(color_offsets)))

plt.tight_layout()
plt.savefig("compare_runs.pdf", bbox_inches = 'tight')
plt.close()

