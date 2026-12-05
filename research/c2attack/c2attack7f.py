# C2ATTACK-7f: final checks: natural scaling V1(x/L), isotropy, off-diagonal curvature
import numpy as np, itertools, time
t0=time.time(); print("EST PEAK: < 0.4 GB")
def guard():
    if time.time()-t0>220: print("TIME GUARD"); raise SystemExit(3)

def grid(L):
    n=np.arange(L); k=2*np.pi*n/L
    return np.stack(np.meshgrid(k,k,k,k,indexing='ij'),axis=-1).reshape(-1,4)

def V1(L,th):
    kk=grid(L)
    Q0=4*np.sum(np.sin(kk/2)**2,axis=1)
    Q=4*np.sum(np.sin((kk+np.array(th))/2)**2,axis=1)
    m=np.linalg.norm(kk,axis=1)>1e-12
    return 3.0*np.sum(np.log(Q[m]/Q0[m]))

print("=== V1 at natural scale theta=x/L vs -0.2107 x^2 (from C=-0.4214 L^2) ===")
for L in [16,24,32]:
    for x in [0.5,1.0,2.0]:
        v=V1(L,[x/L,0,0,0])
        print("  L=%3d x=%.1f  V1=%+12.7f   -0.2107x^2=%+10.6f   ratio=%.6f"%(L,x,v,-0.2107*x*x,v/(-0.2107*x*x)))
        guard()

print("\n=== isotropy and off-diagonal C_{mu nu}, L=16 ===")
L=16; kk=grid(L); Q=4*np.sum(np.sin(kk/2)**2,axis=1); m=np.linalg.norm(kk,axis=1)>1e-12
k=kk[m]; Q=Q[m]
for mu in range(4):
    c=3.0*np.sum(2*np.cos(k[:,mu])/Q-4*np.sin(k[:,mu])**2/Q**2)
    print("  C_%d = %+.10f"%(mu,c))
for mu in range(4):
    row=[]
    for nu in range(4):
        if mu==nu: row.append(0.0); continue
        c=3.0*np.sum(-4*np.sin(k[:,mu])*np.sin(k[:,nu])/Q**2)
        row.append(c)
    print("  offdiag row %d:"%mu, ["%+.2e"%x for x in row])
print("elapsed %.1f s"%(time.time()-t0))
