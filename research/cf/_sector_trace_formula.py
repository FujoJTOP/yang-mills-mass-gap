import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_sector_trace_formula.out","w",encoding="utf-8")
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
P("=== tr(T_eps) = (1/|H|) sum_h chi_eps(h) tr(T D_h) ; |H|=2, chi_eps(h)=(-1)^{...}")
P("    for eps != 1 :  tr(T_eps) = ( tr(T) - tr(T D_{-1}) ) / 2")
P("    tr(T D_{-1}) = sum_U T[U, -U]  (since T>0 and D is a permutation)")
P("")
P("%-6s %-16s %-16s %-16s %-12s %-16s"%("beta","tr(T)","tr(T D_-)","tr(T D_-)/tr(T)","tr(T_eps) LB","tr(T_eps)/lam0"))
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
    trTD=float(np.sum(T[np.arange(M),perm]))
    l0=float(np.linalg.eigvalsh(T)[-1])
    tre=(trT-trTD)/2.0
    P("%-6.2f %-16.8e %-16.8e %-16.8e %-12.6e %-16.6f"%(beta,trT,trTD,trTD/trT,tre,tre/l0))
    del K,T
P("")
P("=== reading ===")
P("  tr(T_eps) <= lam_0 is exactly what a positive certified bound needs (m >= ln(R(Mf)/tr(T_eps))).")
P("  the sign-flip of K[U,-U] makes tr(T D_-) small but NOT small enough at large beta.")
OUT.close()

