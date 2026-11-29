import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_orbit_invariants.out","w",encoding="utf-8")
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
def tr2(p): return SC[idx[p]]
# invariants (a,b,c) = (Re tr U0, Re tr U1, Re tr U0 U1)  [Re tr q = (2q)_0 = SC]
inv={}
M=G*G
key=np.zeros((M,3),dtype=np.int64)
for i in range(M):
    U0=el[i//G]; U1=el[i%G]
    p=mul2(U0,U1)
    key[i]=(SC[idx[U0]],SC[idx[U1]],SC[idx[p]])
for i in range(M):
    inv.setdefault(tuple(key[i]),[]).append(i)
P("  #configs = %d ; #distinct (a,b,c) triples = %d"%(M,len(inv)))
P("  distinct a values: %s"%sorted(set(key[:,0].tolist())))
P("  orbit sizes: min=%d max=%d ; distribution %s"%(
    min(len(v) for v in inv.values()),max(len(v) for v in inv.values()),
    sorted(set(len(v) for v in inv.values()))))
# verify T (hence K) is constant on each (a,b,c) class
P("")
P("=== is T constant on each (a,b,c) class ?  (rank(T) should equal #classes if yes) ===")
P("%-6s %-14s %-14s %-10s %-14s"%("beta","rank(T)","#(a,b,c)","equal?","max dev within class"))
for beta in (0.5,1.0,2.0):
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
    sv=np.linalg.svd(T,compute_uv=False); rk=int((sv>1e-9*sv[0]).sum())
    maxdev=0.0
    for kk,ids in inv.items():
        sub=T[np.ix_(ids,ids)]
        maxdev=max(maxdev,float(np.max(np.abs(sub-sub[0,0]))))
    P("%-6.2f %-14d %-14d %-10s %-14.2e"%(beta,rk,len(inv),"YES" if rk==len(inv) else "NO",maxdev))
    del K,T
P("")
P("=== reading ===")
P("  if rank(T) == #distinct (a,b,c) then (tr U_0, tr U_1, tr U_0U_1) is a COMPLETE invariant on 2T^2,")
P("  and that does NOT hold in general for SU(2) (there the orbit space is 3-dimensional, a continuum).")
OUT.close()
