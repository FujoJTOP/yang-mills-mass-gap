import numpy as np
beta=1.0
N=6000
th=(np.arange(N)+0.5)*np.pi/N; dth=np.pi/N
def I(psi,t):
    lo=abs(psi-t); hi=min(np.pi,psi+t,2*np.pi-psi-t)
    if hi<=lo: return 0.0
    return -(np.exp(beta*np.cos(hi))-np.exp(beta*np.cos(lo)))/beta
def norm(psi):
    K=np.array([np.sin(t)*I(psi,t) for t in th])
    return np.sum(K)*dth
for psi in [0.1,0.3,0.6,1.0,1.57,2.2,2.8,3.05,3.13]:
    print("psi=%.3f  int K dtheta=%.6f   (needs 1/(2*sin psi)? %.6f)"%(psi,norm(psi),1/(2*np.sin(psi))))
