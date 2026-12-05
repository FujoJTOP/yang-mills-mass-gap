import numpy as np, sys, time
sys.path.insert(0,'research\\c2attack')
from c2attack30_final import run
print("m=2 sup F' scan")
for b in [0.1,0.3,1,2,3,5,10,20,50,100]:
    th,F,dF=run(b,2,N=1200)
    k=int(np.argmax(dF))
    print("  beta=%-5g S=%.9f argmax=%.5f"%(b,dF[k],th[k]))
print()
print("m=4 chi' at theta=0.5 and at argmax")
for b in [10.0,20.0,40.0]:
    N=1200; th,F0,dF0=run(b,4,N); h=1e-3*b
    _,Fp,_=run(b+h,4,N); _,Fm,_=run(b-h,4,N)
    chi=-(Fp-Fm)/(2*h); dchi=np.gradient(chi,th)
    k=np.argmax(dF0)
    i05=int(0.5/(np.pi/N)-0.5)
    print("  beta=%-4g  chi'(0.5)=%.3e   chi'(th*)=%.3e  th*=%.4f  F'(0.5) at b and b+.. "%(b,dchi[i05],dchi[k],th[k]))
