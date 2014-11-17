from numpy import *
import pylab
from matplotlib.colors import hsv_to_rgb
import sys
import cPickle as pickle

def plot_iteration(parsed, headings, color, substandard = None, mag = False):
    if substandard == None:
        substandard = [0]*len_i

    assert len(parsed) == len(headings), "Lengths not the same! %i %i " % (len(parsed), len(headings))


    standards = zeros((len_i, len_j), dtype=float64)

    for i in range(len(headings)):
        if headings[i].split(".")[0] == "est_standards":
            standards[int(headings[i].split(".")[1])-1, int(headings[i].split(".")[2])-1] = float(parsed[i])
    
    for i in range(len_i):
        pylab.subplot(len_i, 1, i+1)
        pylab.title(aux_info["standard_names"][i])
        if mag == False:
            pylab.plot(stan_data["lambs"], standards[i] - substandard[i], color = color)
        else:
            pylab.plot(stan_data["lambs"], -2.5*log10(standards[i]/substandard[i]), color = color)

    return standards

def hist_atm(parsed, headings):
    est_h2os = []
    est_o2s = []
    est_o3s = []
    est_tau_4000s = []
    est_ps = []
    
    assert len(parsed) == len(headings), "Lengths not the same! %i %i " % (len(parsed), len(headings))

    for heading, item in zip(headings, parsed):
        if heading.split(".")[0] == "est_h2o":
            est_h2os.append(float(item))
        if heading.split(".")[0] == "est_o2":
            est_o2s.append(float(item))
        if heading.split(".")[0] == "est_o3":
            est_o3s.append(float(item))
        if heading.split(".")[0] == "est_tau4000":
            est_tau_4000s.append(float(item))
        if heading.split(".")[0] == "est_p":
            est_ps.append(float(item))


    
    pylab.figure(figsize = (6, 15))
    

    pylab.subplot(5,1,1)
    try:
        pylab.hist(est_h2os, bins = arange(min(est_h2os) - 0.1, max(est_h2os) + 0.1, 0.05*(max(est_h2os) - min(est_h2os))))
    except:
        print "Couldn't make h2o hist!", est_h2os
    pylab.title("H2O")

    pylab.subplot(5,1,2)
    try:
        pylab.hist(est_o2s, bins = arange(min(est_o2s) - 0.1, max(est_o2s) + 0.1, 0.05*(max(est_o2s) - min(est_o2s))))
    except:
        print "Couldn't make o2 hist!", est_o2s
    pylab.title("O2")

    pylab.subplot(5,1,3)
    try:
        pylab.hist(est_o3s, bins = arange(min(est_o3s) - 0.1, max(est_o3s) + 0.1, 0.05*(max(est_o3s) - min(est_o3s))))
    except:
        print "Couldn't make o3 hist!", est_o3s
    pylab.title("O3")

    pylab.subplot(5,1,4)
    try:
        pylab.hist(est_tau_4000s, bins = arange(min(est_tau_4000s) - 0.1, max(est_tau_4000s) + 0.1, 0.05*(max(est_tau_4000s) - min(est_tau_4000s))))
    except:
        print "Couldn't make tau hist!", est_tau_4000s
    pylab.title("tau 4000")

    pylab.subplot(5,1,5)
    pylab.hist(est_ps)
    pylab.title("p")

    pylab.savefig("atm.pdf")
    pylab.close()

def plot_calib(parsed, headings):
    assert len(parsed) == len(headings), "Lengths not the same! %i %i " % (len(parsed), len(headings))


    calibs = zeros((len_n, len_j), dtype=float64)
    
    for i in range(len(headings)):
        if headings[i].split(".")[0] == "est_calibs":
            calibs[int(headings[i].split(".")[1])-1, int(headings[i].split(".")[2])-1] = float(parsed[i])
    
    pylab.figure(figsize = (6, 15))
    pylab.subplot(2,1,1)
    for i in range(len_n):
        the_color = hsv_to_rgb(array([[[i/float(len_n)*0.9, 1,1]]]))[0,0]
        print the_color
        pylab.plot(stan_data["lambs"], calibs[i], color = the_color)
    pylab.subplot(2,1,2)
    for i in range(len_n):
        the_color = hsv_to_rgb(array([[[i/float(len_n)*0.9, 1,1]]]))[0,0]
        pylab.plot(stan_data["lambs"], calibs[i] - mean(calibs, axis = 0), color = the_color)

    pylab.savefig("calibs.pdf")
    pylab.close()


def hist_gray(parsed, headings):
    est_grays = []
    
    assert len(parsed) == len(headings), "Lengths not the same! %i %i " % (len(parsed), len(headings))


    for heading, item in zip(headings, parsed):
        if heading.split(".")[0] == "est_grays":
            est_grays.append(float(item))
        if heading.split(".")[0] == "est_nu":
            est_nu = float(item)

    pylab.figure(figsize = (6, 8))
    pylab.hist(est_grays, bins = arange(-100., 100., 0.02))
    pylab.title("nu %.3f " % est_nu)
    pylab.savefig("grays.pdf")
    pylab.close()

    pylab.figure(figsize = (6, 8))
    pylab.hist(est_grays, bins = arange(-1., 1., 0.02))
    pylab.title("nu %.3f " % est_nu)
    pylab.savefig("grays_zoom.pdf")
    pylab.close()


f = open(sys.argv[1])
lines = f.read().split('\n')
f.close()


headings = []
i = 0
while len(headings) < 1000:
    headings = lines[i].split(",")
    if len(headings) > 1000:
        len_i = 0
        len_j = 0
        len_n = 0

        for item in headings:
            if item.split(".")[0] == "est_standards":
                len_i = max(len_i, int(item.split(".")[1]))
                len_j = max(len_j, int(item.split(".")[2]))
            if item.split(".")[0] == "est_calibs":
                len_n = max(len_n, int(item.split(".")[1]))

    i += 1

print len_i, len_j, len_n

(stan_data, settings, aux_info) = pickle.load(open( "save.pickle", "rb" ) )


pylab.figure(figsize = (20, len_i*4))

standards_0 = plot_iteration(lines[i].split(","), headings, color = 'r')
plot_iteration(lines[int(len(lines)/2)].split(","), headings, color = 'orange')
plot_iteration(lines[-2].split(","), headings, color = 'b')

pylab.savefig("standards.pdf")
pylab.close()


pylab.figure(figsize = (20, len_i*4))

plot_iteration(lines[i].split(","), headings, color = 'r', substandard = standards_0)
plot_iteration(lines[int(len(lines)/2)].split(","), headings, color = 'orange', substandard = standards_0)
plot_iteration(lines[-2].split(","), headings, color = 'b', substandard = standards_0)

pylab.savefig("standards_sub0.pdf")
pylab.close()


pylab.figure(figsize = (20, len_i*4))

plot_iteration(lines[i].split(","), headings, color = 'r', substandard = standards_0, mag = True)
plot_iteration(lines[int(len(lines)/2)].split(","), headings, color = 'orange', substandard = standards_0, mag = True)
plot_iteration(lines[-2].split(","), headings, color = 'b', substandard = standards_0, mag = True)

pylab.savefig("standards_mag0.pdf")
pylab.close()


hist_atm(lines[-2].split(","), headings)
hist_gray(lines[-2].split(","), headings)

plot_calib(lines[-2].split(","), headings)
