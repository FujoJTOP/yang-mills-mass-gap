import numpy as np
import sys
sys.path.insert(0,'research\\c2attack')
from c2attack30_fft import Wm
for (m,b) in [(2,1.0),(4,10.0),(4,80.0)]:
    th,w,Z1=Wm(b,m,N=512)
    print("m=%d beta=%s Z1=%.6g  w[0]=%.6g w[mid]=%.6g w[-1]=%.6g  min=%.3g max=%.3g"%(
        m,b,Z1,w[0],w[len(w)//2],w[-1],w.min(),w.max()))
    print("   any nan:",np.isnan(w).any()," any<=0:",(w<=0).sum())
    print("   logw at [0,mid,-1]:",np.log(w[0]),np.log(w[len(w)//2]),np.log(w[-1]))
