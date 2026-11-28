import numpy as np
from scipy.special import ive
print("EST PEAK: 0.01 GB")
rng=np.random.default_rng(31)
print("=== VERIFY: for V with EXACTLY degenerate top and K(beta)=prod t_j(beta),")
print("    m(beta)*beta should tend to (S2-S1)/2 where S=sum(j_i^2+2 j_i) ===")
print()
n=8; d=3   # top multiplicity d=3
X=rng.standard_normal((n,n)); U=np.linalg.qr(X)[0]
w=np.array([5.0]*d + list(rng.uniform(0.5,4.0,n-d)))
w=np.sort(w)[::-1]
V=U@np.diag(w)@U.T; V=0.5*(V+V.T)
# assign a j-multiset to each state (random, 4 links, j in 0..6)
Js=np.array([[int(rng.integers(0,7)) for _ in range(4)] for _ in range(n)])
S=np.array([sum(j*j+2*j for j in row) for row in Js])
print("  V eigenvalues:",np.round(np.sort(np.linalg.eigvalsh(V))[::-1],6))
print("  S values:",S)
print()
def sample(beta):
    t=np.array([ive(j+1,beta)/ive(1,beta) for j in range(7)])
    Kd=np.prod(t[Js],axis=1)   # t[Js] is (n,4) -> product over the 4 links
    K=np.diag(Kd)
    wv,Uv=np.linalg.eigh(V)
    E=Uv@np.diag(np.exp(0.5*beta*wv))@Uv.T
    T=E@K@E
    ww=np.linalg.eigvalsh(T); ww=np.sort(ww)[::-1]
    return np.log(ww[0]/ww[1]), ww
print("%-10s %-20s %-20s %-20s"%("beta","m(beta)","m*beta","prediction (S2-S1)/2"))
# find the top-2 states by V (in the degenerate top block); S2-S1 depends on which
ms=[]
for beta in (10.0,50.0,200.0,1000.0,5000.0,20000.0):
    m,ww=sample(beta); ms.append((beta,m,m*beta))
    print("%-10.0f %-20.12e %-20.10f %-20s"%(beta,m,m*beta,"(see below)"))
print()
print("  m*beta tends to: %.10f"%(ms[-1][2]))
print()
print("=== which S difference is it?  (top V-eigenspace = first 3 coords in U-basis) ===")
wv,Uv=np.linalg.eigh(V)
P=Uv[:,np.argsort(wv)[::-1][:d]]     # top-d eigenspace
# K restricted to P: use the j-values of the states with largest overlap
ov=np.abs(P)**2
print("  top-%d eigenspace overlaps with states:"%d, np.round(ov.sum(axis=1),4))
top_states=np.argsort(ov.sum(axis=1))[::-1][:d]
print("  dominant states:",top_states," S-values:",S[top_states])
print("  candidate (S2-S1)/2 for the two most-overlapping:", (S[top_states[1]]-S[top_states[0]])/2 if d>=2 else None)

