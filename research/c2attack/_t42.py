import numpy as np, mpmath as mp
mp.mp.dps=30
beta=1.0
def direct(t,N=4000):
    ps=np.linspace(0,np.pi,N); w=np.sin(ps)**2
    mu=np.linspace(-1,1,2000)
    PS,MU=np.meshgrid(ps,mu,indexing='ij')
    ce=np.cos(PS)*np.cos(t)-np.sin(PS)*np.sin(t)*MU
    integ=np.exp(beta*(np.cos(PS)+ce))
    return np.trapezoid(np.trapezoid(integ,MU,axis=1)*w,ps)/2
def g(t):
    y=2*beta*np.cos(t/2); return float(mp.besseli(1,y)/y)
ths=[0.05,0.1,0.3,0.6,1.0,1.57,2.2,2.8,3.1]
print(" th     direct(norm)     closed(norm)")
d0=direct(ths[0]); g0=g(ths[0])
for t in ths:
    print("%.3f   %.9f    %.9f"%(t, direct(t)/d0, g(t)/g0))
