import numpy as np, os
d=np.load(os.path.join(os.path.dirname(__file__),'model.npz'))
with open(os.path.join(os.path.dirname(__file__),'model.bin'),'wb') as f:
    for k in ['E','W','bo','g','b','gin']:
        f.write(d[k].astype(np.float32).tobytes())
    f.write(d['perms'].astype(np.int32).tobytes())
print('model.bin', os.path.getsize(os.path.join(os.path.dirname(__file__),'model.bin')),'bytes')
