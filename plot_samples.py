from numpy import *
import sys
import pylab

def get_NMAD(vals):
    return 1.4826*median(abs(vals - median(vals)))

for item in sys.argv[2:]:
    f = open(item)
    lines = f.read().split('\n')
    
    f.close()
    
    
    lps = []
    for line in lines:
        try:
            parsed = line.split(",")
            try:
                lps.append(float(parsed[int(sys.argv[1])]))
            except:
                title = parsed[int(sys.argv[1])]
        except:
            print "Couldn't read ", line

    the_len = int(around(len(lps)/2.))

    pylab.plot(lps[the_len:], label = "%s Median: %.5g NMAD: %.5g" % (item, median(lps[the_len:]), get_NMAD(lps[the_len:])))

pylab.xlabel("Iterations after burn-in")
#pylab.ylabel("Log(likelihood)")
pylab.title(title)
pylab.legend(loc = 'best')
pylab.show()
