import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_perron_monotone.out","w",encoding="utf-8")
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
M=G*G
# action functional S(U) = 1 - ReTr[U0,U1]/2   (one spatial plaquette)
S=np.zeros(M)
for i in range(M):
    U0=el[i//G]; U1=el[i%G]
    c=mul2(mul2(mul2(U0,U1),inv2(U0)),inv2(U1))
    S[i]=1-SC[idx[c]]/2.0
P("  S(U) takes values %s (smaller = flatter)"%sorted(set(np.round(S,6))))
P("")
P("%-6s %-14s %-14s %-10s %-10s %-10s %s"%("beta","lambda0","R(Mf)","R/lam0","R(Mf^a1)","R/lam0","monotone in S?"))
for beta in (0.25,0.5,1.0,2.0,4.0):
    Mf=np.exp(-beta/2*S)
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
    ev,evec=np.linalg.eigh(T); l0=ev[-1]; phi=evec[:,-1]
    phi=phi if phi.sum()>0 else -phi
    def rayleigh(v): return float(v@(T@v))/float(v@v)
    r_mf=rayleigh(Mf)
    r2=rayleigh(np.exp(-beta*0.5*S*0.5))   # flatter trial: alpha=0.5
    # monotonicity of phi in S : group by S value, check ordering
    order=np.argsort(S); sv=S[order]; pv=phi[order]
    # count inversions between distinct S-groups (compare group means)
    means=[]
    for val in sorted(set(np.round(S,9))):
        m=np.abs(np.round(S,9)-val)<1e-8
        means.append((val,float(phi[m].mean()),int(m.sum())))
    ok=all(means[i][1]>=means[i+1][1]-1e-9 for i in range(len(means)-1))
    P("%-6.2f %-14.8e %-14.8e %-10.6f %-14.8e %-10.6f %s"%(beta,l0,r_mf,r_mf/l0,r2,r2/l0,"YES" if ok else "NO"))
    if beta==1.0:
        P("      S-groups (S, mean phi, size): %s"%str(means))
    del K,T
P("")
P("=== reading ===")
P("  R(Mf) is the cheap variational lower bound for lambda_0 (needed ingredient of any gap lower bound).")
P("  monotonicity of phi in S would allow pointwise control of lambda_0.")
OUT.close()
