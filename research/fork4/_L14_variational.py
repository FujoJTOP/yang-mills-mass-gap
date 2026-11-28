import numpy as np
print("EST PEAK: 0.02 GB")
rng=np.random.default_rng(9); n=40
print("=== L14: m = -ln sup_{A,B} |<A T B>_c|/(||A|| ||B||)   (variational / max characterization) ===")
print("   and  m <= -(1/a) ln[ |<A T^a B>_c|/(||A||||B||) ]  for ANY A,B  =>  ONLY UPPER bounds")
print()
print("%-10s %-14s %-18s %-18s %s"%("rho","m=-ln rho","sup ratio (random A,B, 4000 tries)","max attained","sup <= rho ?"))
for rho in (0.9,0.5,0.1,1e-2):
    ev=np.empty(n); ev[0]=1.0; ev[1]=rho; ev[2:]=rng.uniform(0,rho*0.999,n-2)
    Q,_=np.linalg.qr(rng.normal(size=(n,n))); T=Q@np.diag(ev)@Q.T; T=0.5*(T+T.T)
    w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]; Om=V[:,0]
    sup=0.0; arg=None
    for _ in range(4000):
        A=rng.normal(size=(n,n)); A=0.5*(A+A.T)
        B=rng.normal(size=(n,n)); B=0.5*(B+B.T)
        nA=np.linalg.norm(A,2); nB=np.linalg.norm(B,2)
        if nA<1e-12 or nB<1e-12: continue
        cA=Om@A@Om; cB=Om@B@Om
        val=abs(Om@(A@T@B)@Om - cA*cB)/(nA*nB)
        if val>sup: sup=val
    # exact: A=B=|v2><Om|+|Om><v2|
    v2=V[:,1]; P=np.outer(Om,v2)+np.outer(v2,Om); Pn=P/np.linalg.norm(P,2)
    cA=Om@Pn@Om; cB=cA
    exact=abs(Om@(Pn@T@Pn)@Om - cA*cB)
    print("%-10.0e %-14.6f %-18.6f %-18.6f %s"%(rho,-np.log(rho),sup,exact,sup<=rho+1e-9))
print()
print("  => random A,B always give ratio <= rho ; the optimal A=B=|v2><Om|+h.c. attains rho exactly")
print("  => m = -ln(sup ratio) : a MAX characterization => upper bounds on m are EASY, lower bounds need more")
print()
print("=== the direction check ===")
print("  |<A T^a B>_c| <= ||A||||B|| rho^a   =>   -(1/a) ln[ratio]  >=  -ln rho = m")
print("  => any correlator bound gives  m <= (that RHS)   =>  UPPER bound on m.  Consistent with L3.")
