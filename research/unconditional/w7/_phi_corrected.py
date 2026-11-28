import numpy as np
print("EST PEAK: 0.02 GB")
print("=== CORRECTED phi(S): include the boundary x_mu = pi/2 ===")
print()
print("  maximise T=sum x^2 subject to S=sum sin^2 x = S, x in [0,pi/2]^4.")
print("  the constraint surface has CORNERS at x_mu=pi/2, so the max can sit there.")
print("  candidate family: j components at pi/2, k components at a with k sin^2 a = S-j")
print()
def phi(S):
    best=0.0; arg=None
    for j in range(0,5):
        for k in range(0,5-j):
            rem=S-j
            if k==0:
                if abs(rem)<1e-12 and j*1.0<=S+1e-12:
                    v=j*(np.pi/2)**2
                    if v>best: best=v; arg=(j,k)
                continue
            if rem < -1e-12 or rem/k > 1+1e-12: continue
            v=j*(np.pi/2)**2 + k*np.arcsin(np.sqrt(max(rem/k,0.0)))**2
            if v>best: best=v; arg=(j,k)
    return best,arg
for S in (0.5,1.0,1.00274,1.2,1.5,1.8,2.0,2.5,3.0,4.0):
    v,ar=phi(S)
    print("   S=%-8.5f phi(S)=%-12.8f  argmax(j,k)=%s"%(S,v,ar))
print()
print("  === sanity: does phi majorise T on a grid? ===")
g=np.linspace(0,np.pi/2,61)
bad=0; worst=0
for i in range(61):
    X1,X2,X3=np.meshgrid(g,g,g,indexing='ij')
    T=g[i]**2+X1**2+X2**2+X3**2
    S=np.sin(g[i])**2+np.sin(X1)**2+np.sin(X2)**2+np.sin(X3)**2
    for sv,tv in ((S.ravel()[::97],T.ravel()[::97])):
        pass
    ph=np.array([phi(float(s))[0] for s in S.ravel()[::397]])
    d=ph-T.ravel()[::397]
    if d.min()<worst: worst=d.min()
    bad+= int((d<-1e-9).sum())
print("   #violations of T<=phi(S) on sampled grid: %d ; worst = %.3e"%(bad,worst))
print()
print("  === the 1D bound psi(S) = (1/S - 1/phi(S))/4 ===")
Ss=np.linspace(1e-4,4.0,200001)
psi=np.array([(1/S-1/phi(S)[0])/4 for S in Ss])
i=np.argmax(psi)
print("  max psi = %.15f at S=%.8f"%(psi[i],Ss[i]))
print("  target  = %.15f"%(0.25-1/np.pi**2))
print("  <= target ? %s"%(psi[i]<=(0.25-1/np.pi**2)+1e-13))
