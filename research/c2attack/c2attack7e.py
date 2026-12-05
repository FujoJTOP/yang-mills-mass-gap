# C2ATTACK-7e: refine asymptotics of the one-loop curvature coefficients
import numpy as np, time
t0=time.time(); print("EST PEAK: < 0.2 GB")
def guard():
    if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)

def C4(L):
    n=np.arange(L); k=2*np.pi*n/L; c1=np.cos(k); s1=np.sin(k)
    csum=c1[:,None,None,None]+c1[None,:,None,None]+c1[None,None,:,None]+c1[None,None,None,:]
    Q=8.0-2.0*csum
    tot=0.0
    for i in range(L):
        Qi=Q[i]; mask=Qi>0
        tot+=3.0*np.sum((2.0*c1[i]-4.0*s1[i]**2/Qi[mask])/Qi[mask]); guard()
    return tot

def C3(L):
    n=np.arange(L); k=2*np.pi*n/L
    k3=np.stack(np.meshgrid(k,k,k,indexing='ij'),axis=-1).reshape(-1,3)
    Q=4*np.sum(np.sin(k3/2)**2,axis=1)
    m=np.linalg.norm(k3,axis=1)>1e-12
    term=2.0*(2*np.cos(k3[:,0])/Q[m]-4*np.sin(k3[:,0])**2/Q[m]**2)
    return float(np.sum(term))

print("=== 4D: C4/L^2 fits ===")
Ls=[8,10,12,16,20,24,28,32,40,48,56,64]
ys=[]
for L in Ls:
    c=C4(L)/L**2; ys.append(c); guard()
for deg in [1,2,3]:
    A=np.array([[1.0/L**j for j in range(deg+1)] for L in Ls if L>=16])
    y=np.array([c for L,c in zip(Ls,ys) if L>=16])
    coef=np.linalg.lstsq(A,y,rcond=None)[0]
    print("  fit order %d (L>=16): a=%.10f  (rest %s)"%(deg,coef[0],np.round(coef[1:],6)))

print("\n=== 3D: C3/L^2 ===")
for L in [4,6,8,12,16,24,32,40,48,64]:
    c=C3(L); print("  L=%3d  C3=%16.8f  C3/L^2=%.10f  (C3+0.3L^2)=%.6f"%(L,c,c/L**2,c+0.3*L**2)); guard()
print("elapsed %.1f s"%(time.time()-t0))
