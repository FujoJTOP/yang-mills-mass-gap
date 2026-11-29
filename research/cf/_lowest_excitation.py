import numpy as np, io, sys
sys.path.insert(0,'research/fork5')
from _z2_4d_222 import build
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.1 GB")
print("Z2 4D (2,1,1): structure of the lowest excitation")
def Tmat(L,beta):
    NL,plaq,tp,n2=build(L); N=1<<NL
    idx=np.arange(N); Sig=np.zeros(N)
    for pl in plaq:
        p=((idx>>pl[0])&1)^((idx>>pl[1])&1)^((idx>>pl[2])&1)^((idx>>pl[3])&1)
        Sig+=(1-2*p)
    Mf=np.exp(-beta/2*(len(plaq)-Sig))
    board=[[] for _ in range(NL)]
    for k,(s1,s2,l) in enumerate(tp): board[l].append(k)
    S=np.array([np.where(((idx>>l)&1)==0,1.0,-1.0) for l in range(NL)])   # (NL,N)
    F=np.zeros(N); const=np.exp(-beta*len(tp))
    for u0 in range(1<<n2):
        c=np.array([1.0 if (((u0>>s1)&1)==((u0>>s2)&1)) else -1.0 for (s1,s2,l) in tp])
        d=np.zeros(NL)
        for l in range(NL): d[l]=c[board[l]].sum() if board[l] else 0.0
        F+=const*np.exp(beta*(d@S))
    K=F[idx[:,None]^idx[None,:]]
    T=(Mf[:,None]*K)*Mf[None,:]
    return 0.5*(T+T.T), Sig, NL, plaq
T,Sig,NL,plaq=Tmat((2,1,1),0.4)
ev,U=np.linalg.eigh(T)
print("  NL=%d, %d states, %d plaquettes"%(NL,T.shape[0],len(plaq)))
print("  top4:", ["%.8e"%x for x in ev[-4:]])
print("  -ln(lam2/lam1) = %.8f"%(-np.log(ev[-2]/ev[-1])))
phi1=U[:,-1].copy(); phi2=U[:,-2].copy()
if phi1.sum()<0: phi1=-phi1
if phi2.sum()<0: phi2=-phi2
print()
print("  Sigma values present:", sorted(set(Sig.astype(int))))
print("  %-10s %-6s %-14s %-14s"%("Sigma","count","phi1^2","phi2^2"))
for s in sorted(set(Sig.astype(int))):
    m=(Sig==s)
    print("  %-10d %-6d %-14.8f %-14.8f"%(s,m.sum(),(phi1[m]**2).sum(),(phi2[m]**2).sum()))
