import sys
import numpy as np
import pickle
from DavidsNM import save_img
import tqdm


all_stan = pickle.load(open(sys.argv[1], 'rb'))
for key in all_stan:
    print(key)


ref_inds = np.where(all_stan["zp_inds"] == all_stan["the_max"])
ref_objects = list(set(list(all_stan["objects"][ref_inds])))
print("ref files", np.unique(all_stan["images"][ref_inds]))


photo_inds = np.where(all_stan["photos"] == 1)
objects = all_stan["objects"][photo_inds]
nights = all_stan["nights"][photo_inds]
obj_nt = [(objects[i], nights[i]) for i in range(len(objects))]
obj_nt = list(set(obj_nt))

print("obj_nt", len(obj_nt))
print("ref_objects", ref_objects)

object_unique = list(set(objects))
object_unique.sort()

print("object_unique", len(object_unique))

obj_unique_steps = [99 for i in object_unique]

for i in range(len(obj_unique_steps)):
    for j in range(len(ref_objects)):
        if object_unique[i] == ref_objects[j]:
            obj_unique_steps[i] = 0



for iteration in range(3):
    for i in tqdm.trange(len(obj_nt)):
        for j in range(len(obj_nt)):
            if obj_nt[i][1] == obj_nt[j][1]: # Same night
                indi = object_unique.index(obj_nt[i][0])
                indj = object_unique.index(obj_nt[j][0])
                
                obj_unique_steps[indi] = min(obj_unique_steps[indi], obj_unique_steps[indj] + 1)
            

            
print("obj_unique_steps", obj_unique_steps, max(obj_unique_steps))

