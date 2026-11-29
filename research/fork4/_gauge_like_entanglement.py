import numpy as np
from scipy.linalg import expm
print("EST PEAK: 0.05 GB")
print("="*78)
print("R130 (round 24): entanglement of the top eigenvector of T = M_f K M_f  (gauge-like)")
print("="*78)
print()
def entropy(psi,d,nA):
    M=psi.reshape(d**nA,-1)
    s=np.linalg.svd(M,compute_uv=False); p=s**2; p=p[p>1e-14]
    return float(-np.sum(p*np.log(p)))
def build(n,d,bs,bt,seed):
    rng=np.random.default_rng(seed)
    m=rng.normal(size=(n,d))
    vals=np.zeros((d,)*n)
    for cfg in np.ndindex(*([d]*n)):
        vals[cfg]=np.exp(bs*sum(m[i,cfg[i]] for i in range(n)))
    Mf=np.diag(vals.reshape(-1))
    K=np.eye(d**n)
    for i in range(n-1):
        C=rng.normal(size=(d*d,d*d)); C=(C+C.T)/2
        left=d**i; right=d**(n-i-2)
        K=K@np.kron(np.kron(np.eye(left),expm(bt*C)),np.eye(right))
    T=Mf@K@Mf; T=(T+T.T)/2
    w,V=np.linalg.eigh(T)
    return w[-1],V[:,-1]
print("  gauge-like T = M_f K M_f   (M_f = diagonal local field, K = product of bond ops)")
print("  %-4s %-8s %-14s %-14s"%("n","dim","S(n/2)","S/n"))
rows=[]
for n in (4,5,6,7,8,9):
    d=2
    lam,psi=build(n,d,bs=1.0,bt=0.7,seed=200+n)
    S=entropy(psi,d,n//2)
    rows.append((n,S,S/n))
    print("  %-4d %-8d %-14.6f %-14.6f"%(n,d**n,S,S/n))
print()
print("  --- data-driven diagnostic (R4: label from data) ---")
ns=np.array([r[0] for r in rows],dtype=float); Ss=np.array([r[1] for r in rows])
A=np.vstack([ns,np.ones_like(ns)]).T
coef,_,_,_=np.linalg.lstsq(A,Ss,rcond=None)
print("  fit S = %.6f*n + %.6f ; residual %.2e"%(coef[0],coef[1],np.linalg.norm(A@coef-Ss)))
print("  S/n =",["%.6f"%r[2] for r in rows])
print("  slope=%.6f => %s"%(coef[0],"VOLUME" if coef[0]>0.01 else "AREA"))
print()
print("  === parameter sweep (R1: many samples) ===")
print("  %-8s %-8s %-12s %-12s %-10s"%("bs","bt","slope","S(9)/9","law"))
for bs in (0.3,1.0,3.0):
    for bt in (0.3,1.0):
        rr=[]
        for n in (4,6,8):
            lam,psi=build(n,2,bs,bt,seed=300+n)
            rr.append((n,entropy(psi,2,n//2)))
        ns2=np.array([x[0] for x in rr],dtype=float); S2=np.array([x[1] for x in rr])
        c=np.polyfit(ns2,S2,1)
        print("  %-8.1f %-8.1f %-12.6f %-12.6f %-10s"%(bs,bt,c[0],rr[-1][1]/8,"VOLUME" if c[0]>0.01 else "AREA"))
print()
print("  reference: random local gates slope 0.142801 (VOLUME); MPS S=0.462945 (AREA)")
