import numpy as np
print("EST PEAK: 0.1 GB")
print("="*78)
print("R189 (round 2): the CRITICAL GRAPH structure -> the exponent of m ?")
print("="*78)
print()
def setup(Lx,Ly):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}; n=len(links); N=2**n
    Sig=np.zeros(N); base=np.arange(N,dtype=np.int32)
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            mask=np.int32((1<<a)|(1<<b)|(1<<c)|(1<<d))
            Sig += (1.0-2.0*(np.bitwise_count(base&mask)&1))
    del base
    cfgs=((np.arange(N)[:,None]>>np.arange(n)[None,:])&1).astype(float)*2-1
    return n,N,Sig,cfgs
n,N,Sig,cfgs=setup(2,2)
C=cfgs@cfgs.T; M=Sig[:,None]+Sig[None,:]+C
np.fill_diagonal(M,-np.inf)
vals=np.sort(M[np.isfinite(M)])[::-1]
print("  level structure of M (top values and multiplicities):")
lev={}
for v in vals:
    lev[round(v,6)]=lev.get(round(v,6),0)+1
for v in sorted(lev,reverse=True)[:8]:
    print("    M = %6.2f   multiplicity %d"%(v,lev[v]))
print()
print("  === the critical graph: edges with M = lambda_1^trop ===")
lam1=vals[0]
crit=np.argwhere(M>=lam1-1e-12)
print("  lambda_1^trop = %.2f ; number of critical directed edges = %d"%(lam1,len(crit)))
# connectivity of the critical graph, and parity structure
par=(cfgs.sum(axis=1)>0).astype(int)
print("  parity (sum of links > 0) of the endpoints of critical edges:")
ps=set()
for (a,b) in crit:
    ps.add((int(par[a]),int(par[b])))
print("    (parity_l, parity_m) pairs present:",sorted(ps))
print()
print("  => if only (0,0) and (1,1) appear, the critical graph is DISCONNECTED")
print("     into an even and an odd component => lambda_2/lambda_1 -> 0 exponentially.")
print()
print("  === measured exponent: is it an integer? ===")
def m_of(bs,bt):
    K=np.exp(bt*C); Mf=np.exp(bs*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    w=np.linalg.eigvalsh(T_); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
bs=[2.0,2.5,3.0,3.5,4.0]
ms=[m_of(b,b) for b in bs]
print("  %-8s %-18s"%("beta","-ln m / beta"))
for b,m in zip(bs,ms):
    print("  %-8.1f %-18.6f"%(b,-np.log(m)/b))
c=np.polyfit(bs,np.log(ms),1)
print("  linear fit ln m = %.4f * beta + %.4f  =>  slope = %.4f"%(-c[0],c[1],c[0]))
