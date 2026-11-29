import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_tr2_explicit_bound.out","w",encoding="utf-8")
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
# X_w(U,V) = sum_i ReTr[ (w U_i w^-1) V_i^-1 ]  for the pair (U,V)
def build_K(beta):
    K=np.zeros((G,G,G,G))
    for iw in range(G):
        A=np.zeros((G,G))
        for iu in range(G):
            t=MUL[MUL[iw,iu],INV[iw]]
            for jv in range(G): A[iu,jv]=SC[MUL[t,INV[jv]]]
        eA=np.exp(beta*A)
        K+=np.einsum('ik,jl->ijkl',eA,eA)
    K=K.reshape(G*G,G*G); return 0.5*(K+K.T)
P("=== K[U,V]^2 <= |G| * K_{2beta}[U,V]   (Cauchy-Schwarz over the w-sum) ===")
P("%-6s %-18s %-18s %-12s %-20s %-14s"%("beta","max K^2","|G| max K2b","holds?","tr(T^2)","bound"))
for beta in (0.25,0.5,1.0,2.0):
    Mf=np.zeros(M)
    for i in range(M):
        U0=el[i//G]; U1=el[i%G]
        c=mul2(mul2(mul2(U0,U1),inv2(U0)),inv2(U1))
        Mf[i]=np.exp(-beta/2*(1-SC[idx[c]]/2.0))
    K=build_K(beta); K2=build_K(2*beta)
    lhs=np.max(K**2); rhs=G*np.max(K2)
    w=Mf[:,None]**2*Mf[None,:]**2
    trT2=float(np.sum(w*K**2))
    bnd=float(G*np.sum(w*K2))
    P("%-6.2f %-18.6e %-18.6e %-12s %-20.6e %-14.6e"%(beta,lhs,rhs,"YES" if lhs<=rhs else "NO",trT2,bnd))
    del K,K2
P("")
P("=== reading ===")
P("  Phi(D)^2 = Phi_{2 beta}(D)  (pointwise square = doubled beta), so the entrywise-square kernel")
P("  is controlled by the doubled-beta kernel. This makes tr(T^2) EXPLICIT at k=2.")
OUT.close()
