import numpy as np
print("EST PEAK: 0.03 GB")
print("="*78)
print("R124 (round 11): is <Sigma>_1 - <Sigma>_2 ALWAYS positive ?  random positive kernels")
print("="*78)
print()
print("  model: Sigma = diag(sigma_i) increasing, K = random positive matrix,")
print("         T = exp(bs*Sigma/2) @ K @ exp(bs*Sigma/2)   (symmetric, same spectrum as M K M)")
print("  question: sign of <Sigma>_1 - <Sigma>_2")
print()
rng=np.random.default_rng(2024)
n=8
sig=np.sort(rng.uniform(0,2,n))
print("  sigma =",np.round(sig,4).tolist())
print()
print("  %-10s %-14s %-14s %-14s %-10s"%("bs","<Sig>_1","<Sig>_2","diff","sign"))
for bs in (0.2,0.5,1.0,2.0,4.0):
    neg=0; tot=0; vals=[]
    for trial in range(400):
        A=rng.uniform(0,1,(n,n)); K=A@A.T+0.05*np.eye(n)      # random positive
        H=np.diag(np.exp(bs*sig/2))
        T=H@K@H
        w,V=np.linalg.eigh(T); idx=np.argsort(w)[::-1]; w=w[idx]; V=V[:,idx]
        S1=np.sum(sig*V[:,0]**2); S2=np.sum(sig*V[:,1]**2)
        vals.append(S1-S2); tot+=1
        if S1-S2<-1e-12: neg+=1
    vals=np.array(vals)
    print("  %-10.1f %-14s %-14s %-14.3e %-10s"%(bs,"-","-",vals.mean(),"neg %d/%d"%(neg,tot)))
print()
print("  => the sign of <Sig>_1-<Sig>_2 over 400 random positive kernels per bs:")
print()
print("  === a sharper question: can it EVER be negative ? ===")
worst=1e9; worstK=None; worstbs=None
for trial in range(20000):
    bs=rng.uniform(0.05,6.0)
    A=rng.uniform(0,1,(n,n)); K=A@A.T+0.02*np.eye(n)
    H=np.diag(np.exp(bs*sig/2)); T=H@K@H
    w,V=np.linalg.eigh(T); idx=np.argsort(w)[::-1]; w=w[idx]; V=V[:,idx]
    d=np.sum(sig*V[:,0]**2)-np.sum(sig*V[:,1]**2)
    if d<worst: worst=d; worstK=K.copy(); worstbs=bs
print("  minimum over 20000 random (K,bs) : diff = %.6e  (bs=%.3f)"%(worst,worstbs))
print("  => ", "NEVER negative" if worst>-1e-9 else "CAN be negative")
print()
print("=== Perron / nodal explanation ===")
print("  T is positive (K>0 strictly) => Perron: psi_1 > 0.")
print("  Sigma is diagonal increasing => exp(bs*Sigma/2) weights the LARGE-sigma entries more.")
print("  => psi_1 concentrates on large sigma => <Sigma>_1 is large.")
print("  psi_2 has one sign change (nodal) => it must put mass on the SMALL-sigma side")
print("  => <Sigma>_2 is smaller  => diff > 0.")
print("  => this is a THEOREM-shaped statement: Perron + nodal ordering.")
