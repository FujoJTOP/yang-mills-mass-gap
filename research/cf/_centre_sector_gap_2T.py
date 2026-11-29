import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_centre_sector_gap_2T.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): group=2T<SU(2) (|G|=24) ; d_s=2, L=1 -> NL_space=2 ; plaq=C(2,2)*1=1 ; tp=2  => 2+1D (NOT 4D)")
P("EST PEAK: ~0.1 GB")
el=[]
for k in range(4):
    for s in (2,-2):
        v=[0,0,0,0]; v[k]=s; el.append(tuple(v))
for a in itertools.product((1,-1),repeat=4):
    el.append(tuple(a))
el=sorted(set(el)); G=len(el); idx={e:i for i,e in enumerate(el)}
def mul2(p,r):
    c0=p[0]*r[0]-p[1]*r[1]-p[2]*r[2]-p[3]*r[3]
    c1=p[0]*r[1]+p[1]*r[0]+p[2]*r[3]-p[3]*r[2]
    c2=p[0]*r[2]-p[1]*r[3]+p[2]*r[0]+p[3]*r[1]
    c3=p[0]*r[3]+p[1]*r[2]-p[2]*r[1]+p[3]*r[0]
    return (c0//2,c1//2,c2//2,c3//2)
def inv2(p): return (p[0],-p[1],-p[2],-p[3])
MUL=np.zeros((G,G),dtype=np.int64)
for i,a in enumerate(el):
    for j,b in enumerate(el): MUL[i,j]=idx[mul2(a,b)]
INV=np.array([idx[inv2(a)] for a in el])
SC=np.array([a[0] for a in el])
NEG=idx[(-2,0,0,0)]   # -1 in 2q coords
P("  |2T|=%d ; -1 in 2q coords = %s ; index %d"%(G,(-2,0,0,0),NEG))
M=G*G
# centre symmetry D: U_l -> -U_l for all links
perm=np.zeros(M,dtype=np.int64)
for i in range(M):
    u0=idx[mul2(el[NEG],el[i//G])]; u1=idx[mul2(el[NEG],el[i%G])]
    perm[i]=u0*G+u1
P("  D is an involution: %s ; number of fixed points: %d"%(bool(np.all(perm[perm]==np.arange(M))),(perm==np.arange(M)).sum()))
P("")
P("%-6s %-14s %-14s %-14s %-12s"%("beta","lam_top(D=+1)","lam_top(D=-1)","ratio","m_sector"))
for beta in (0.25,0.5,1.0,2.0,4.0):
    Mf=np.zeros(M)
    for i in range(M):
        U0=el[i//G]; U1=el[i%G]
        c=mul2(mul2(mul2(U0,U1),inv2(U0)),inv2(U1))
        Mf[i]=np.exp(-beta/2*(1-SC[idx[c]]/2.0))
    K=np.zeros((M,M))
    for iw in range(G):
        A=np.zeros((G,G))
        for iu in range(G):
            t=MUL[MUL[iw,iu],INV[iw]]
            for iv in range(G): A[iu,iv]=SC[MUL[t,INV[iv]]]
        eA=np.exp(beta*A)
        K+=np.einsum('ik,jl->ijkl',eA,eA).reshape(M,M)
    T=Mf[:,None]*K*Mf[None,:]; T=0.5*(T+T.T)
    # centre symmetry of T (built directly, not via permutation matrices)
    Tp=T[np.ix_(perm,perm)]
    comm=float(np.max(np.abs(T-Tp)))
    # projectors: (1 +- P)/2 with P the permutation acting on vectors
    Pm=np.zeros((M,M))
    Pm[np.arange(M),perm]=1.0
    Pp=0.5*(np.eye(M)+Pm); Pmn=0.5*(np.eye(M)-Pm)
    Tp_=Pp@T@Pp; Tm_=Pmn@T@Pmn
    ep=np.linalg.eigvalsh(0.5*(Tp_+Tp_.T)); em=np.linalg.eigvalsh(0.5*(Tm_+Tm_.T))
    lp=ep[-1]; lm=em[-1]
    P("%-6.2f %-14.8e %-14.8e %-14.8e %-12.6f   [comm max|T-PTP|=%.2e]"%(
        beta,lp,lm,lm/lp,-np.log(lm/lp),comm))
    del K,T,Tp_,Tm_,Mf
P("")
P("=== reading ===")
P("  D: U_l -> -U_l is an exact symmetry (plaquette has 4 links => (-1)^4=1 ; K's temporal plaquette unchanged).")
P("  T commutes with D, so the D=+-1 subspaces are T-invariant: these are the centre sectors.")
P("  m_sector = -ln( lam_top(D=-1) / lam_top(D=+1) ) is the SU(2)-analogue of m_phys (CF173/CF175).")
OUT.close()
