import numpy as np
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
    tot=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            M=g[mu]@g[nu]@g[mu].conj().T@g[nu].conj().T
            tot+=0.5*np.trace(M).real
    return tot
def Q_formula(th):
    # Q = (1/8) sum_{mu<nu} |th_mu x th_nu|^2
    s=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            s+=np.dot(np.cross(th[mu],th[nu]),np.cross(th[mu],th[nu]))
    return s/8.0
print("=== verify  V(th) = 6 - Q_formula(th) + O(th^6)  with Q=(1/8)sum|th_mu x th_nu|^2 ===")
rng=np.random.default_rng(11)
print("%-14s %-18s %-18s %-14s"%("||th||","6-V(th)","Q_formula","ratio Q/(6-V)"))
for _ in range(6):
    th=rng.normal(size=(4,3)); th*=0.3/np.linalg.norm(th)
    print("%-14.6f %-18.10e %-18.10e %-14.8f"%(np.linalg.norm(th),6-V(th),Q_formula(th),Q_formula(th)/(6-V(th))))
print()
print("=== maximize Q on the unit sphere, and on the TRANSVERSE part (orthogonal to 'all parallel') ===")
# transverse projector: remove components of the form (t_i n) for all i with common n
# basis of flat manifold: e_{a} for a=0,1,2 with (th_i)_a = 1 for all i  (3 vectors)
F=np.zeros((3,12))
for a in range(3):
    for i in range(4): F[a,3*i+a]=1.0
F=F/np.linalg.norm(F,axis=1,keepdims=True)
P=np.eye(12)-F.T@F
def Qv(v):
    return Q_formula(v.reshape(4,3))
def gradQ(v):
    # numerical gradient
    g=np.zeros(12); h=1e-6
    for i in range(12):
        e=np.zeros(12); e[i]=h
        g[i]=(Qv(v+e)-Qv(v-e))/(2*h)
    return g
def power_max(v0,iters=3000,step=0.02,transverse=False):
    v=v0/np.linalg.norm(v0)
    if transverse: v=P@v; v/=np.linalg.norm(v)
    for _ in range(iters):
        g=gradQ(v)
        if transverse: g=P@g
        v=v+step*g; v/=np.linalg.norm(v)
        if transverse: v=P@v; v/=np.linalg.norm(v)
    return Qv(v),v
best=(-1,None); worst=(1e9,None)
for seed in range(40):
    r=np.random.default_rng(seed).normal(size=12)
    val,v=power_max(r,iters=1500,step=0.05,transverse=True)
    if val>best[0]: best=(val,v)
    if val<worst[0]: worst=(val,v)
print("  max Q on transverse unit sphere = %.12f   (=%s)"%(best[0], best[0]))
print("  min Q on transverse unit sphere = %.12e"%worst[0])
print()
print("  earlier example Q(transverse th=(a,0,0) permuted) = 0.0390625 = 5/128 = %.10f"%(5/128))
print("  upper bound  Q <= (1/8)*(3/8) = 3/64 = %.10f"%(3/64))
