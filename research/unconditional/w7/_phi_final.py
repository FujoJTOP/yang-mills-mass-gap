import numpy as np
print("EST PEAK: 0.02 GB")
def phi(S):
    best=0.0
    for j in range(0,5):
        for k in range(0,5-j):
            rem=S-j
            if k==0:
                if abs(rem)<1e-12:
                    best=max(best,j*(np.pi/2)**2)
                continue
            if rem < -1e-12 or rem/k > 1+1e-12: continue
            v=j*(np.pi/2)**2 + k*np.arcsin(np.sqrt(max(rem/k,0.0)))**2
            best=max(best,v)
    return best
print("=== 1D bound psi(S) = (1/S - 1/phi(S))/4  vs target 1/4 - 1/pi^2 ===")
Ss=np.linspace(1e-5,4.0,400001)
psi=np.array([(1/S-1/phi(S))/4 for S in Ss])
i=np.argmax(psi)
T_=0.25-1/np.pi**2
print("  max psi = %.15f at S=%.8f"%(psi[i],Ss[i]))
print("  target  = %.15f"%(T_))
print("  <= target ? %s"%(psi[i]<=T_+1e-13))
print()
print("  values:")
for S in (0.25,0.5,0.9,0.99,1.0,1.00274,1.1,1.5,1.9,2.0,2.5,3.0,3.5,4.0):
    print("   S=%-8.5f phi=%-12.8f psi=%.12f  %s"%(S,phi(S),(1/S-1/phi(S))/4,"<target" if (1/S-1/phi(S))/4<=T_+1e-13 else ">TARGET!"))
print()
print("  === sanity: T <= phi(S) on a grid ===")
g=np.linspace(0,np.pi/2,41)
bad=0; worst=0.0
for i2 in range(41):
    X1,X2,X3=np.meshgrid(g,g,g,indexing='ij')
    T=g[i2]**2+X1**2+X2**2+X3**2
    S=np.sin(g[i2])**2+np.sin(X1)**2+np.sin(X2)**2+np.sin(X3)**2
    Sr=S.ravel(); Tr=T.ravel()
    ph=np.array([phi(float(s)) for s in Sr])
    d=ph-Tr; worst=min(worst,d.min()); bad+=int((d<-1e-9).sum())
print("   #violations %d ; worst %.3e"%(bad,worst))
print()
print("  === and f <= psi(S) directly on the grid ===")
bad2=0; worst2=-1; arg=None
for i2 in range(41):
    X1,X2,X3=np.meshgrid(g,g,g,indexing='ij')
    T=g[i2]**2+X1**2+X2**2+X3**2
    S=np.sin(g[i2])**2+np.sin(X1)**2+np.sin(X2)**2+np.sin(X3)**2
    with np.errstate(divide='ignore',invalid='ignore'):
        F=(T-S)/(4*S*T)
    F=np.where(S>1e-12,F,-1)
    k=np.unravel_index(np.argmax(F),F.shape)
    if F[k]>worst2: worst2=F[k]; arg=(g[i2],X1[k],X2[k],X3[k],S[k],T[k])
print("  max f on 41^4 = %.15f  (target %.15f)  %s"%(worst2,T_,"OK" if worst2<=T_+1e-12 else "EXCEEDS"))
print("  at x=(%.4f,%.4f,%.4f,%.4f) S=%.6f T=%.6f"%arg)
