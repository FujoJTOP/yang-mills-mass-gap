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
def Q(th):
    # leading quartic coefficient: (6 - V(s*th))/s^4 -> Q(th)
    ss=np.array([0.2,0.1,0.05,0.025])
    vals=[(6.0-V(s*th))/s**4 for s in ss]
    return vals
print("=== V(0) = %.12f ==="%V(np.zeros((4,3))))
print("=== leading coefficient (6-V(s*th))/s^4 ; should converge as s->0 ===")
print()
rng=np.random.default_rng(7)
tests={
 "pure gauge (all th_i = t*n, t=(1,2,3,4))": np.outer(np.array([1.,2,3,4]),np.array([0,0,1.])),
 "th1..th4 all equal":        np.tile(np.array([1.,2,3.]),(4,1)),
 "transverse: th=(a,0,0) permuted": np.array([[1.,0,0],[0,1.,0],[0,0,1.],[1.,0,0]]),
 "random":                    rng.normal(size=(4,3)),
}
for name,th in tests.items():
    th=th/np.linalg.norm(th)
    vals=Q(th)
    print("  %-42s : %s"%(name, ["%.8f"%v for v in vals]))
print()
print("=== is Q zero on the 'all th parallel' manifold? ===")
n=np.array([0.3,0.4,np.sqrt(1-0.09-0.16)])
t=np.array([1.0,-2.0,0.5,3.0])
th=np.outer(t,n); th=th/np.linalg.norm(th)
print("  parallel dir: Q =", ["%.3e"%v for v in Q(th)])
print()
print("=== transverse: th_i = t_i n + eps * perp ===")
perp=rng.normal(size=(4,3)); perp=perp-np.outer(perp@n,n)
th2=(np.outer(t,n)+perp); th2=th2/np.linalg.norm(th2)
print("  transverse dir: Q =", ["%.8f"%v for v in Q(th2)])
