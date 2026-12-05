# C2ATTACK-7d: 3D (Hamiltonian) version of the transverse one-loop curvature
import numpy as np, itertools, time
t0=time.time(); print("EST PEAK: < 0.2 GB")
def guard():
    if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)

def C3(L, compress=False):
    n=np.arange(L); k=2*np.pi*n/L
    # 3D grid
    k3=np.stack(np.meshgrid(k,k,k,indexing='ij'),axis=-1).reshape(-1,3)
    Q=4*np.sum(np.sin(k3/2)**2,axis=1)
    m=np.linalg.norm(k3,axis=1)>1e-12
    term=2.0*(2*np.cos(k3[:,0])/Q - 4*np.sin(k3[:,0])**2/Q**2)
    return np.sum(term[m])

print("L    C3(L)          C3/L")
for L in [2,3,4,5,6,8,10,12,16,20,24,32]:
    c=C3(L); print("%2d  %14.8f  %12.8f"%(L,c,c/L)); guard()

# also V1_3D scan for L=8
def V13(L,th):
    n=np.arange(L); k=2*np.pi*n/L
    k3=np.stack(np.meshgrid(k,k,k,indexing='ij'),axis=-1).reshape(-1,3)
    Q0=4*np.sum(np.sin(k3/2)**2,axis=1)
    Q=4*np.sum(np.sin((k3+np.array(th))/2)**2,axis=1)
    m=np.linalg.norm(k3,axis=1)>1e-12
    return 2.0*np.sum(np.log(Q[m]/Q0[m]))
print("\nV1_3D scan L=8")
for th in [0.02,0.05,0.1,0.2,0.4,0.6,0.8,1.0]:
    print("  %.2f  %+12.6f  /th^2=%+10.4f"%(th,V13(8,[th,0,0]),V13(8,[th,0,0])/th**2))
print("elapsed %.1f s"%(time.time()-t0))
