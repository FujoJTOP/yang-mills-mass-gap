import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_trace_bound_quality_2T.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): group=2T<SU(2) (|G|=24) ; d_s=2, L=1 -> NL_space=2 ; plaq=1 ; tp=2  => 2+1D (NOT 4D)")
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
NEG=idx[(-2,0,0,0)]
M=G*G
perm=np.zeros(M,dtype=np.int64)
for i in range(M):
    u0=idx[mul2(el[NEG],el[i//G])]; u1=idx[mul2(el[NEG],el[i%G])]
    perm[i]=u0*G+u1
Pm=np.zeros((M,M)); Pm[np.arange(M),perm]=1.0
Pp=0.5*(np.eye(M)+Pm); Pmn=0.5*(np.eye(M)-Pm)
P("=== cyclic trace identity check :  tr(T) =? sum_U M_f(U)^2 K[U,U]   (T = M_f K M_f) ===")
P("    and quality of the k=1 trace bound  mu_1 <= tr(T_eps)")
P("")
P("%-6s %-16s %-16s %-16s %-10s"%("beta","tr(T)","diag check reldiff","tr(T_-)","lam_top(T_-)"))
for beta in (0.25,0.5,1.0,2.0,4.0):
    Mf=np.zeros(M)
    for i in range(M):
        U0=el[i//G]; U1=el[i%G]
        c=mul2(mul2(mul2(U0,U1),inv2(U0)),inv2(U1))
        Mf[i]=np.exp(-beta/2*(1-SC[idx[c]]/2.0))
    K=np.zeros((G,G,G,G))
    for iw in range(G):
        A=np.zeros((G,G))
        for iu in range(G):
            t=MUL[MUL[iw,iu],INV[iw]]
            for jv in range(G): A[iu,jv]=SC[MUL[t,INV[jv]]]
        eA=np.exp(beta*A)
        K+=np.einsum('ik,jl->ijkl',eA,eA)
    K=K.reshape(M,M); K=0.5*(K+K.T)
    T=Mf[:,None]*K*Mf[None,:]; T=0.5*(T+T.T)
    trT=float(np.trace(T))
    diag=float(np.sum(Mf**2*np.diag(K)))
    trTp=float(np.trace(Pp@T@Pp)); trTm=float(np.trace(Pmn@T@Pmn))
    ep=np.linalg.eigvalsh(0.5*((Pp@T@Pp)+(Pp@T@Pp).T))[-1]
    em=np.linalg.eigvalsh(0.5*((Pmn@T@Pmn)+(Pmn@T@Pmn).T))[-1]
    P("%-6.2f %-16.8e %-16.2e %-16.8e %-10.6e   tr/lam=%.2f"%(beta,trT,abs(trT-diag)/trT,trTm,em,trTm/em))
    del K,T
P("")
P("=== reading ===")
P("  tr(T_eps)/lam_top(T_eps) for eps=-1 : this is the LOSS of the k=1 trace bound mu_1 <= tr(T_eps).")
P("  in Z2 (CF180) the same ratio was only 1.5-3x, i.e. the k=1 trace bound is sharp there.")
OUT.close()
