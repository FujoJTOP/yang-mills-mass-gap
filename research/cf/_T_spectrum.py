import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_T_spectrum.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck: d_s=2, L=2 -> NL=8 ; plaq=C(2,2)*4=4 ; tp=8")
d_s=2; L=2; ns=L**d_s; NL=d_s*ns
assert NL==8 and comb(d_s,2)*ns==4
sites=list(itertools.product(range(L),repeat=d_s))
idx={s:i for i,s in enumerate(sites)}
def sidv(xs): return idx[tuple(x%L for x in xs)]
def lid(xs,a): return a*ns+idx[tuple(x%L for x in xs)]
tp=[]
for xs in sites:
    for a in range(d_s):
        y=list(xs); y[a]=(xs[a]+1)%L
        tp.append((sidv(xs),sidv(y),lid(xs,a)))
plaq=[]
for xs in sites:
    for (a,b) in ((0,1),):
        e1=[0,0]; e2=[0,0]; e1[a]=1; e2[b]=1
        plaq.append([lid(xs,a),lid(tuple(np.add(xs,e1)),b),
                     lid(xs,b),lid(tuple(np.add(xs,e2)),a)])
P("  NL=%d plaq=%d tp=%d ns=%d"%(NL,len(plaq),len(tp),ns))
D=np.zeros((1<<ns,NL))
for u0 in range(1<<ns):
    u0d=[(u0>>s)&1 for s in range(ns)]
    for (s1,s2,ll) in tp: D[u0,ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
# exact K eigenvalues
def Keigs(beta):
    COSH=np.cosh(beta*D); SINH=np.sinh(beta*D)
    def F(delta_mask):
        tot=np.ones(1<<ns)
        for l in range(NL): tot=tot*(SINH[:,l] if ((delta_mask>>l)&1) else COSH[:,l])
        return float(tot.sum())
    Fv=np.array([F(m) for m in range(1<<NL)])
    # WHT
    a=Fv.copy(); h=1; N=1<<NL
    while h<N:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a, Fv
P("")
P("%-6s %-16s %-16s %-16s %-16s %-12s"%("beta","max|K_S/Lam0|","min nonzero","Tanh^wmin","T's lambda_1","T/T lam ratio"))
for beta in (0.3,0.7,1.2,2.0):
    Kw,Fv=Keigs(beta)
    N=1<<NL
    # K operator in config basis = F[U xor V]
    Kmat=np.empty((N,N))
    ii=np.arange(N)
    for a in range(N): Kmat[a,:]=Fv[ii^a]
    # M_f
    Mf=np.exp(-beta/2*sum((1-(1-2*(( (ii>>l)&1))).astype(float) for l in [0]))*0)  # placeholder
    qsum=np.zeros(N)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        qsum+=1.0-2.0*t.astype(np.float64)
    Mf=np.exp(-beta/2*(len(plaq)-qsum))
    T=Mf[:,None]*Kmat*Mf[None,:]
    T=0.5*(T+T.T)
    evT=np.linalg.eigvalsh(T)
    evT=np.sort(evT)[::-1]
    Kd=np.abs(Kw)/abs(Kw[0])
    nz=Kd[Kd>1e-14]
    P("%-6.2f %-16.12f %-16.6e %-16.6e %-16.6e %-12.6f"%(
        beta,Kd.max(),nz[1] if len(nz)>1 else 0.0,np.tanh(beta)**2,
        evT[1]/evT[0], (evT[1]/evT[0])/(nz[1] if len(nz)>1 else 1)))
    P("        T: lam0=%.8e  lam1=%.8e  lam2=%.8e  m1=-ln(lam1/lam0)=%.6f"%(
        evT[0],evT[1],evT[2],-np.log(evT[1]/evT[0])))
    del Kmat,T,Mf
OUT.close()
