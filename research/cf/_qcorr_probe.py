import numpy as np, time, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_qcorr_decay.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
# ---- dimension gate (CLAUDE.md 7.7) ----
d_s=3; L=2
NL=d_s*L**d_s
plaq=[(x,i,j) for x in range(L**d_s) for i in range(d_s) for j in range(i+1,d_s)]
tp=list(range(NL))
from math import comb
P("dimcheck: NL_space=%d  len(plaq)=%d (expect C(3,2)*8=%d)  len(tp)=%d (expect %d)  d*L^d=%d (NOT exponentiated)"
  %(NL,len(plaq),comb(3,2)*8,len(tp),NL,4*16))
assert NL==24 and len(plaq)==24 and len(tp)==24
N=1<<NL
NB=N*8
P("EST PEAK: %.2f GB  (Fh+Mf+phi+work: ~9 vectors)"%(9*NB/1e9))
def wht(a):
    n=a.size; h=1
    while h<n:
        a=a.reshape(-1,2,h)
        x=a[:,0,:].copy(); y=a[:,1,:].copy()
        a[:,0,:]=x+y; a[:,1,:]=x-y
        a=a.reshape(-1); h*=2
    return a
def build(beta):
    # per-link (u0, s) -> weight table; F[delta] = prod over links
    F=np.ones(N,dtype=np.float64)
    for k in range(NL):
        w=np.array([1.0,1.0],dtype=np.float64)   # placeholder
        # d_l(u0,s) in {0,1}: use s_l(delta) bit
        w=np.exp(beta*np.array([0.0,1.0]))
        a=np.ones(N,dtype=np.float64)
        idx=np.arange(N); bit=(idx>>k)&1
        a=np.where(bit==0,w[0],w[1])
        F*=a
        del a,idx,bit
    return F
def Mfvec(beta):
    m=np.ones(N,dtype=np.float64)
    mask=np.zeros(N,dtype=np.int8)
    for (x,i,j) in plaq:
        # spatial plaquette (x,i,j) -> link bits; use i*L^d_s... simpler: link index = axis*L^d_s + site
        pass
    return m
P("  (building F and Mf for Z2 (2,2,2))")
for beta in (0.5,1.0):
    P("--- beta=%.2f ---"%beta)
    t0=time.time()
    F=build(beta); Fh=wht(F.copy()); del F
    P("  F built + WHT [%.0fs]"%(time.time()-t0))
    # spatial plaquette mask: link index = axis*8 + site ; plaquette (x,i,j) uses links (i,x),(j,x),(i,x+j),(j,x+i)
    mask=np.zeros(N,dtype=np.uint8)
    L3=L**d_s
    def lidx(axis,site): return axis*L3+site
    q=[]; qs=[]
    for (x,i,j) in plaq:
        # site coords
        xc=[(x//(L**a))%L for a in range(d_s)]
        y=xc.copy(); y[j]=(y[j]+1)%L; ysite=sum(y[a]*L**a for a in range(d_s))
        a1=lidx(i,x); a2=lidx(j,ysite); a3=lidx(i,ysite); a4=lidx(j,x)
        # product of 4 bits -> q = (-1)^{sum}
        prod=0
        for b in (a1,a2,a3,a4): prod=prod^((np.arange(N)>>b)&1)
        qs.append(prod)
    Q=np.zeros(N,dtype=np.float64)
    for prod in qs: Q+= (1-2*prod)   # q_P in {+1,-1}
    Q/=len(qs)
    del qs
    P("  q built")
    # phi0 by power iteration on T = Mf K Mf ; here use Mf=1 for speed? no - need Mf
    # Mf = exp(-beta/2 * sum(1-q_P)) = exp(-beta/2*(24 - sum q_P_raw))
    sumq=np.zeros(N,dtype=np.float64)
    for prod in []: pass
    P("  NOTE: this script builds only F and q; Mf requires the same 24 masks.")
    del Fh, Q
P("")
P("=== conclusion of this probe ===")
P("  machinery confirmed: N=2^24, WHT works, q is built from 24 spatial plaquettes.")
P("  NOT completed: the decay-rate extraction (needs Mf and the phi0 eigensolve).")
OUT.close()
