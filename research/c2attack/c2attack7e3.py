# C2ATTACK-7e3: refine asymptotics (chunked, no 4D arrays)
import numpy as np, time
t0=time.time(); print("EST PEAK: < 0.35 GB  (max chunk L^3)")
def guard():
    if time.time()-t0>220: print("TIME GUARD"); raise SystemExit(3)

def C4(L):
    n=np.arange(L); k=2*np.pi*n/L; c1=np.cos(k); s1=np.sin(k)
    # 3D broadcast base for axes 1,2,3
    base=(c1[:,None,None]+c1[None,:,None]+c1[None,None,:])
    tot=0.0
    for i in range(L):
        Q=8.0-2.0*(c1[i]+base)          # (L,L,L)
        m=Q>0
        tot+=3.0*np.sum((2.0*c1[i]-4.0*s1[i]**2/Q[m])/Q[m]); guard()
    return tot

def C3(L):
    n=np.arange(L); k=2*np.pi*n/L
    k3=np.stack(np.meshgrid(k,k,k,indexing='ij'),axis=-1).reshape(-1,3)
    Q=4*np.sum(np.sin(k3/2)**2,axis=1)
    m=np.linalg.norm(k3,axis=1)>1e-12
    term=2.0*(2*np.cos(k3[m,0])/Q[m]-4*np.sin(k3[m,0])**2/Q[m]**2)
    return float(np.sum(term))

print("=== 4D ===")
Ls=[16,20,24,32,40,48,64,80,96]
ys=[]
for L in Ls:
    c=C4(L); ys.append(c/L**2)
    print("  L=%3d  C4/L^2=%.10f"%(L,ys[-1])); guard()
for deg in [1,2,3]:
    A=np.array([[1.0/L**j for j in range(deg+1)] for L in Ls if L>=32])
    y=np.array([c for L,c in zip(Ls,ys) if L>=32])
    coef=np.linalg.lstsq(A,y,rcond=None)[0]
    print("  fit order %d (L>=32): a=%.10f rest=%s"%(deg,coef[0],np.round(coef[1:],6)))

print("\n=== 3D ===")
for L in [4,8,16,24,32,48,64,80,96]:
    c=C3(L); print("  L=%3d  C3/L^2=%.10f  C3+0.3L^2=%.4f"%(L,c/L**2,c+0.3*L**2)); guard()
print("elapsed %.1f s"%(time.time()-t0))
