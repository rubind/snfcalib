import glob
import subprocess
import tqdm

def get_namespace(fl):
    grepout = subprocess.getoutput("grep Namespace " + fl)
    grepout = grepout.replace("Namespace", "dict")
    try:
        return eval(grepout)
    except:
        print("Couldn't parse ", grepout)
        return {}

for log1000 in tqdm.tqdm(glob.glob("*/log*1000*")):
    namespace1000 = get_namespace(log1000)
    
    for logfl in glob.glob(log1000.split("/")[0] + "/log_[0-9][0-9]*"):
        namespace = get_namespace(logfl)

        for key in namespace1000:
            if key != "ind" and key != "suff":
                #assert namespace1000[key] == namespace[key], log1000 + " " + key
                if namespace1000.get(key, None) != namespace.get(key, None):
                    if key != "iter":
                        print(key, log1000.split("/")[0], namespace1000.get(key, None), namespace.get(key, None))
