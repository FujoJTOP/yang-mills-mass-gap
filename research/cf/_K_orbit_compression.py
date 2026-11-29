import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_orbit_compression.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): group=2T<SU(2) (|G|=24) ; d_s=2, L=1 -> NL_space=2 ; plaq=1 ; tp=2  => 2+1D (NOT 4D)")
P("EST PEAK: ~0.3 GB")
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
# orbit of a 2-link config under 1-site gauge (global conjugation)
orbit_id=-np.ones(M,dtype=np.int64); norb=0
for i in range(M):
    if orbit_id[i]>=0: continue
    o=[]
    for ih in range(G):
        u=idx[mul2(mul2(el[ih],el[i//G]),el[INV[ih]])]
        w2=idx[mul2(mul2(el[ih],el[i%G]),el[INV[ih]])]
        o.append(u*G+w2)
    orbit_id[o]=norb; norb+=1
P("  #orbits of (U_0,U_1) under 1-site gauge = %d"%norb)
P("  orbit sizes: %s"%sorted(set(np.bincount(orbit_id).tolist())))
P("")
P("=== is K[U,V] a function of the ORBIT PAIR (o_U,o_V) ? ===")
beta=1.0
K=np.zeros((G,G,G,G))
for iw in range(G):
    A=np.zeros((G,G))
    for iu in range(G):
        t=MUL[MUL[iw,iu],INV[iw]]
        for jv in range(G): A[iu,jv]=SC[MUL[t,INV[jv]]]
    eA=np.exp(beta*A)
    K+=np.einsum('ik,jl->ijkl',eA,eA)
K=K.reshape(M,M); K=0.5*(K+K.T)
Kbar=np.full((norb,norb),np.nan)
maxdev=0.0
for i in range(M):
    for j in range(M):
        oi,oj=orbit_id[i],orbit_id[j]
        if np.isnan(Kbar[oi,oj]): Kbar[oi,oj]=K[i,j]
        else: maxdev=max(maxdev,abs(K[i,j]-Kbar[oi,oj]))
P("  #orbit pairs = %d ; max |K[U,V] - Kbar[o_U,o_V]| = %.3e"%(norb*norb,maxdev))
sv=np.linalg.svd(Kbar,compute_uv=False)
P("  rank(Kbar) = %d   (rank(K) should equal it)"%int((sv>1e-9*sv[0]).sum()))
svK=np.linalg.svd(K,compute_uv=False)
P("  rank(K)    = %d"%int((svK>1e-9*svK[0]).sum()))
P("")
P("=== the compressed problem ===")
w=np.bincount(orbit_id).astype(float)     # orbit sizes = multiplicities
P("  Kbar is a %dx%d matrix ; the physical operator on L^2 with counting measure has kernel"%(norb,norb))
P("  K[U,V] = Kbar[o_U,o_V], so the eigenproblem reduces to the weighted %dx%d problem"%(norb,norb))
P("  (Kbar diag(w)) v = lam v .")
Mbar=Kbar*w[None,:]
ev=np.linalg.eigvals(Mbar)
ev=np.sort(np.real(ev))[::-1]
P("  top eigenvalues of Kbar*diag(w): %.10e %.10e %.10e"%(ev[0],ev[1],ev[2]))
P("  top eigenvalues of K (576x576) : %.10e %.10e %.10e"%(svK[0],svK[1],svK[2]))
OUT.close()

