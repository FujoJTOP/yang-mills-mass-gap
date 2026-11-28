import numpy as np, time
t0=time.time()
print("EST PEAK: 0.05 GB")
sx=np.array([[0,1],[1,0]],dtype=complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.array([[1,0],[0,-1]])
I2=np.eye(2,dtype=complex)
def U(th):
    n=np.linalg.norm(th)
    if n<1e-14: return I2.copy()
    H=(th[0]*sx+th[1]*sy+th[2]*sz)/n
    return np.cos(n/2)*I2+1j*np.sin(n/2)*H
def V(th):
    g=[U(th[i]) for i in range(4)]
    t=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            t+=0.5*np.trace(g[mu]@g[nu]@g[mu].conj().T@g[nu].conj().T).real
    return t
def Qf(th):
    s=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            c=np.cross(th[mu],th[nu]); s+=c@c
    return s/8.0
def dQ(th):
    g=np.zeros_like(th)
    for mu in range(4):
        for nu in range(4):
            if nu==mu: continue
            g[mu]+= (th[nu]@th[nu])*th[mu] - (th[mu]@th[nu])*th[nu]
    return g/4.0
rng=np.random.default_rng(11)
print("=== V(th) = 6 - Q_formula(th) + O(th^6) ?   Q=(1/8)sum|th_mu x th_nu|^2 ===")
print("%-12s %-18s %-18s %-14s"%("||th||","6-V(th)","Q_formula","ratio"))
for _ in range(6):
    th=rng.normal(size=(4,3)); th*=0.3/np.linalg.norm(th)
    print("%-12.6f %-18.10e %-18.10e %-14.8f"%(np.linalg.norm(th),6-V(th),Qf(th),Qf(th)/(6-V(th))))
print()
# transverse projector
F=np.zeros((3,12))
for a in range(3):
    for i in range(4): F[a,3*i+a]=1.0
F/=np.linalg.norm(F,axis=1,keepdims=True)
P=np.eye(12)-F.T@F
def run(v0,iters=400,step=0.05):
    v=v0/np.linalg.norm(v0); v=P@v; v/=np.linalg.norm(v)
    for _ in range(iters):
        v=v+step*dQ(v.reshape(4,3)).reshape(12)
        v=P@v; v/=np.linalg.norm(v)
    return Qf(v.reshape(4,3)), v
t1=time.time()
best=(-1,None)
for seed in range(30):
    r=np.random.default_rng(seed).normal(size=12)
    val,v=run(r)
    if val>best[0]: best=(val,v)
print("=== extremum of Q on the TRANSVERSE unit sphere ===")
print("  max Q = %.12f     (=3/64 ? %.12f)"%(best[0],3/64))
print("  time %.1fs"%(time.time()-t1))
print()
print("=== the earlier example: th=(a,0,0),(0,a,0),(0,0,a),(a,0,0) normalized ===")
th=np.array([[1.,0,0],[0,1.,0],[0,0,1.],[1.,0,0]]); th/=np.linalg.norm(th)
print("  Q = %.12f   (5/128 = %.12f)"%(Qf(th),5/128))
print()
print("=== flat manifold check: th_i = t_i n  =>  Q = 0 ===")
n=np.array([0.3,0.4,np.sqrt(1-0.09-0.16)]); t=np.array([1.,-2,.5,3.])
th=np.outer(t,n); th/=np.linalg.norm(th)
print("  Q = %.3e"%Qf(th))
print("[DONE %.1fs]"%(time.time()-t0))
