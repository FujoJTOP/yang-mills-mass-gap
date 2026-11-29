import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_rank_orbit.out","w",encoding="utf-8")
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
# conjugacy classes of 2T via global conjugation
cls={}
for i in range(G):
    cl=tuple(sorted(idx[mul2(mul2(el[h],el[i]),el[INV[h]])] for h in range(G)))
    if cl not in cls: cls[cl]=len(cls)
P("  number of conjugacy classes of 2T : %d"%len(cls))
P("  class sizes : %s"%sorted([len(k) for k in cls]))
cls_of=np.zeros(G,dtype=np.int64)
for i in range(G):
    cl=tuple(sorted(idx[mul2(mul2(el[h],el[i]),el[INV[h]])] for h in range(G)))
    cls_of[i]=cls[cl]
# config (U0,U1) -> class pair
pair_of=np.zeros(G*G,dtype=np.int64)
for i in range(G*G):
    pair_of[i]=cls_of[i//G]*len(cls)+cls_of[i%G]
P("  # (class-pair) sectors : %d"%(len(cls)**2))
P("")
P("%-6s %-12s %-12s %-16s %-12s %s"%("beta","rank(K)","expected","max |K[U,V]-K[hU,hV]|","rank(T)","classes^2"))
for beta in (0.5,1.0):
    K=np.zeros((G,G,G,G))
    for iw in range(G):
        A=np.zeros((G,G))
        for iu in range(G):
            t=MUL[MUL[iw,iu],INV[iw]]
            for jv in range(G): A[iu,jv]=SC[MUL[t,INV[jv]]]
        eA=np.exp(beta*A)
        K+=np.einsum('ik,jl->ijkl',eA,eA)
    K=K.reshape(G*G,G*G); K=0.5*(K+K.T)
    sv=np.linalg.svd(K,compute_uv=False)
    rk=int((sv>1e-9*sv[0]).sum())
    # global conjugation invariance: (U0,U1) -> (hU0h^-1, hU1h^-1)
    maxdev=0.0
    for ih in range(0,G,5):
        pu=np.array([idx[mul2(mul2(el[ih],el[i//G]),el[INV[ih]])]*G+idx[mul2(mul2(el[ih],el[i%G]),el[INV[ih]])] for i in range(G*G)])
        maxdev=max(maxdev,float(np.max(np.abs(K-K[np.ix_(pu,pu)]))))
    P("%-6.2f %-12d %-12d %-16.2e %-12d %d"%(beta,rk,len(cls)**2,maxdev,rk,len(cls)**2))
    del K
P("")
P("=== reading ===")
P("  if rank(K) == #classes^2 then K depends only on the conjugacy classes of (U_0,U_1),")
P("  i.e. on the gauge-invariant content of the configuration: the effective dimension collapses.")
OUT.close()

