import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R136 (round 30): is m monotone NON-INCREASING in beta_s ?")
print("="*78)
print()
L=2
links=[(x,y,mu) for x in range(L) for y in range(L) for mu in (0,1)]
idx={l:i for i,l in enumerate(links)}
plaqs=[(x,y) for x in range(L) for y in range(L)]
def plaq_val(cfg,p):
    x,y=p
    a=cfg[idx[((x)%L,(y)%L,0)]]; b=cfg[idx[((x+1)%L,(y)%L,1)]]
    c=cfg[idx[((x)%L,(y+1)%L,0)]]; d=cfg[idx[((x)%L,(y)%L,1)]]
    return a*b*c*d
cfgs=np.array([[1 if (m>>i)&1 else -1 for i in range(len(links))] for m in range(2**len(links))],dtype=float)
N=len(cfgs)
Sig=np.array([sum(plaq_val(c,p) for p in plaqs) for c in cfgs])
# K built once per bt
def Kmat(bt):
    S=cfgs@cfgs.T
    return np.exp(bt*S)
def m_of(bs,K,Sig):
    Mf=np.exp(bs*Sig)
    T=(Mf[:,None]*K*Mf[None,:]); T=(T+T.T)/2
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
print("  === monotonicity in beta_s (2x2 Z_2 gauge model, exact) ===")
print("  %-8s %-10s %-10s %-10s %-10s %-10s %-8s"%("bt","bs=0.2","0.5","1.0","2.0","4.0","mono?"))
viol=0; tot=0
for bt in (0.2,0.5,1.0,2.0,3.0):
    K=Kmat(bt)
    seq=[m_of(bs,K,Sig) for bs in (0.2,0.5,1.0,2.0,4.0)]
    mono=all(seq[i]>=seq[i+1]-1e-9 for i in range(len(seq)-1))
    tot+=1
    if not mono: viol+=1
    print("  %-8.2f %-10.6f %-10.6f %-10.6f %-10.6f %-10.6f %-8s"%(bt,*seq,"YES" if mono else "NO"))
print()
print("  => violations: %d / %d"%(viol,tot))
print()
print("  === finer sweep (101 beta_s values, 20 beta_t values) ===")
viol2=0; tot2=0
for bt in np.linspace(0.1,3.0,20):
    K=Kmat(bt)
    seq=[m_of(bs,K,Sig) for bs in np.linspace(0.05,4.0,101)]
    bad=[i for i in range(len(seq)-1) if seq[i+1]>seq[i]+1e-10]
    tot2+=1
    if bad: viol2+=1
print("  => beta_t with an increase somewhere: %d / %d"%(viol2,tot2))
print()
print("  === PHASE STRUCTURE: does m depend on beta_s at all for large beta_s ? ===")
for bt in (0.5,1.5,2.5):
    K=Kmat(bt)
    print("     bt=%.1f : m(2)=%.8f  m(4)=%.8f  m(8)=%.8f  (saturated?)"%(bt,m_of(2,K,Sig),m_of(4,K,Sig),m_of(8,K,Sig)))
print()
print("  => if saturated, m(beta,beta) >= m(inf,beta) holds with equality for large beta_s.")
print("  => the lower-bound route needs monotonicity, which the data must confirm (R1/R4).")
