import numpy as np, sys
sys.path.insert(0,'research\\c2attack')
from c2attack30_fft import Wm
for (m,b) in [(4,40.0),(4,80.0),(9,40.0),(9,80.0)]:
    th,w,Z1=Wm(b,m,N=1024)
    pos=(w>0)
    print("m=%d beta=%g  wmax=%.3g  n_nonpos=%d  w[0]=%.3g w[-1]=%.3g"%(m,b,w.max(),(~pos).sum(),w[0],w[-1]))
    print("   log range:", (np.log(w[pos]).min() if pos.any() else None, np.log(w[pos]).max() if pos.any() else None), " Z1=",Z1)
