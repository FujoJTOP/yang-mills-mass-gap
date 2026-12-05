import numpy as np
rng=np.random.default_rng(0)
beta=1.0; psi=1.0; Nb=2000000
eps=rng.uniform(0,np.pi,Nb); u=rng.uniform(0,1,Nb)
w=np.exp(beta*np.cos(eps))*np.sin(eps)**2; w/=w.max()
eps=eps[u<w]
mu=rng.uniform(-1,1,len(eps))
ct=np.cos(psi)*np.cos(eps)-np.sin(psi)*np.sin(eps)*mu
th=np.arccos(np.clip(ct,-1,1))
g=np.linspace(0,np.pi,4001)
Z1=np.trapezoid(np.exp(beta*np.cos(g))*np.sin(g)**2,g)
def K(t,ps):
    lo=abs(ps-t); hi=min(np.pi, ps+t, 2*np.pi-ps-t)
    if hi<=lo: return 0.0
    I=-(np.exp(beta*np.cos(hi))-np.exp(beta*np.cos(lo)))/beta
    return np.sin(t)*I/(2*Z1*np.sin(ps))
edges=np.linspace(0,np.pi,21); cen=(edges[:-1]+edges[1:])/2
hh,_=np.histogram(th,bins=edges,density=True)
print("Z1=",Z1)
print(" th      hist      K")
for i in range(20):
    print("%.4f  %.6f  %.6f"%(cen[i],hh[i],K(cen[i],psi)))
print("integral of K:", np.trapezoid([K(t,psi) for t in cen],cen))
print("hist integral:",np.sum(hh)*np.diff(edges)[0])
