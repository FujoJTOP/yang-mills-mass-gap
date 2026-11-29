import numpy as np, io, sys
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_C2_spectrum.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): assert NL=d_s*L^d_s, plaq=C(3,2)*L^d_s, tp=NL")
def build(Lx,Ly,Lz):
    n2=Lx*Ly*Lz
    def sid(x,y,z): return (x*Ly+y)*Lz+z
    def lid(x,y,z,d): return d*n2+sid(x%Lx,y%Ly,z%Lz)
    NL=3*n2; plaq=[]; tp=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for (a,b) in ((0,1),(0,2),(1,2)):
                    e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                    plaq.append([lid(x,y,z,a),lid(x+e1[0],y+e1[1],z+e1[2],b),
                                 lid(x,y,z,b),lid(x+e2[0],y+e2[1],z+e2[2],a)])
                for d,dd in enumerate(((1,0,0),(0,1,0),(0,0,1))):
                    tp.append((sid(x,y,z),sid((x+dd[0])%Lx,(y+dd[1])%Ly,(z+dd[2])%Lz),lid(x,y,z,d)))
    return NL,plaq,tp,n2
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
beta=1.0
for (Lx,Ly,Lz) in ((2,2,2),(2,2,1),(2,1,1)):
    NL,plaq,tp,n2=build(Lx,Ly,Lz); N=2**NL
    assert NL==3*Lx*Ly*Lz and len(plaq)==comb(3,2)*Lx*Ly*Lz and len(tp)==NL
    idx=np.arange(N,dtype=np.int64)
    F=np.zeros(N,dtype=np.float64)
    for u0 in range(2**n2):
        u0d=[(u0//(2**s))%2 for s in range(n2)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1)
        for ll in range(NL):
            nn=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
            new=np.empty(2*nn); new[:nn]=arr*a; new[nn:]=arr*b; arr=new
        F+=arr
    Fh=wht(F); del F
    Mf=np.ones(N,dtype=np.float64)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((idx>>l)&1)
        qq=1.0-2.0*t.astype(np.float64); del t
        Mf*=np.exp(-beta/2*(1.0-qq)); del qq
    # only need the TOP eigenvalues: use the fact that T = Mf K Mf and K is a convolution
    # for N<=4096 use dense; for N=2^24 we cannot. so only report for N<=4096.
    if N<=4096:
        ii=np.arange(N)
        T=np.empty((N,N),dtype=np.float64)
        for a in range(N): T[a,:]=Mf[a]*Fh[ii^a]*Mf
        del ii
        ev=np.sort(np.linalg.eigvalsh(0.5*(T+T.T)))[::-1]
        r=ev/ev[0]
        P("=== (%d,%d,%d) NL=%d N=%d  beta=%.2f ==="%(Lx,Ly,Lz,NL,N,beta))
        P("   top 16 lambda_i/lambda_0 :")
        P("   "+" ".join("%.10f"%x for x in r[:16]))
        P("   1-r_i : "+" ".join("%.3e"%(1-x) for x in r[:16]))
        # cluster size: all within 1e-10 of r_0
        ncl=int((r>1-1e-10).sum())
        P("   #eig within 1e-10 of lambda_0 = %d"%ncl)
        if ncl<len(r):
            P("   first NON-degenerate: index %d, 1-r = %.6e, m=-ln(r)=%.6f"%(ncl,1-r[ncl],-np.log(r[ncl])))
        del T,ev
    else:
        P("=== (%d,%d,%d) NL=%d N=%d : too big for dense ==="%(Lx,Ly,Lz,NL,N))
    del idx,Fh,Mf
    P("")
P("=== reading ===")
P("  if the top eigenvalue is exactly degenerate with multiplicity q, then the FULL gap is 0")
P("  and the physical mass must be read at index q.")
P("  compare the 'first NON-degenerate' row across shapes: that is the only L-independent candidate.")
OUT.close()
