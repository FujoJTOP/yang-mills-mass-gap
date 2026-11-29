import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_su2_test2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): 2T<SU(2), d_s=1, L=2 -> NL_space=d*L^d=2 ; plaq=C(1,2)*4=0 ; tp=2  => 3+1 not claimed: this is a 1+1 toy for the K>=0 mechanism")
P("EST PEAK: ~0.05 GB")
el=[]
for k in range(4):
    for s in (2,-2):
        v=[0,0,0,0]; v[k]=s; el.append(tuple(v))
for a in itertools.product((1,-1),repeat=4):
    el.append(tuple(a))
el=sorted(set(el)); G=len(el); idx={e:i for i,e in enumerate(el)}
P("  |2T|=%d (binary tetrahedral, the smallest nonabelian subgroup of SU(2))"%G)
def mul2(p,r):
    c0=p[0]*r[0]-p[1]*r[1]-p[2]*r[2]-p[3]*r[3]
    c1=p[0]*r[1]+p[1]*r[0]+p[2]*r[3]-p[3]*r[2]
    c2=p[0]*r[2]-p[1]*r[3]+p[2]*r[0]+p[3]*r[1]
    c3=p[0]*r[3]+p[1]*r[2]-p[2]*r[1]+p[3]*r[0]
    return (c0//2,c1//2,c2//2,c3//2)
def inv2(p): return (p[0],-p[1],-p[2],-p[3])
closed=all(mul2(a,b) in idx for a in el for b in el)
P("  closed: %s ; inverses: %s"%(closed,all(inv2(a) in idx for a in el)))
# precompute products
MUL=np.zeros((G,G),dtype=np.int64)
for i,a in enumerate(el):
    for j,b in enumerate(el): MUL[i,j]=idx[mul2(a,b)]
INV=np.array([idx[inv2(a)] for a in el])
SC=np.array([a[0] for a in el])     # (2q)_0  =  Re tr q
P("  Re tr values present: %s"%sorted(set(SC)))
P("")
P("=== K[U,V] for d_s=1,L=2 : P_0=U_0 u_1 V_1^{-1} u_0^{-1}, P_1=U_1 u_0 V_0^{-1} u_1^{-1} ===")
P("    index a=(U_0,U_1) ; K[a,b] = sum_{u0,u1} exp(beta(ReTr P_0 + ReTr P_1))")
P("    note: for fixed (u0,u1) the weight FACTORS as f(U_0,V_1) * g(U_1,V_0)  -> Gram structure")
P("")
for beta in (0.5,1.0,2.0,4.0):
    K=np.zeros((G*G,G*G))
    for iu0 in range(G):
        for iu1 in range(G):
            # p0 = U_0 * u1 * V_1^{-1} * u0^{-1}   (depends on U_0, V_1)
            w1=MUL[iu1,INV[0:G]*0+i u1*0] if False else MUL[iu1,:]      # u1 * V_1^{-1} for all V_1
            # careful: (u1 * V_1^{-1}) then *u0^{-1}
            u0inv=INV[iu0]
            left=MUL[u0inv, :]                    # placeholder
            # build A[U_0, V_1] = ReTr( U_0 * u1 * V_1^{-1} * u0^{-1} )
            A=np.zeros((G,G)); B=np.zeros((G,G))
            for iV1 in range(G):
                m1=MUL[iu1,INV[iV1]]              # u1 * V_1^{-1}
                m2=MUL[m1,u0inv]                  # * u0^{-1}
                for iU0 in range(G):
                    A[iU0,iV1]=SC[MUL[iU0,m2]]
            for iV0 in range(G):
                m1=MUL[iu0,INV[iV0]]              # u0 * V_0^{-1}
                m2=MUL[m1,INV[iu1]]               # * u1^{-1}
                for iU1 in range(G):
                    B[iU1,iV0]=SC[MUL[iU1,m2]]
            K+=np.exp(beta*A).reshape(G,1,G,1)*np.exp(beta*B).reshape(1,G,1,G)
    K=K.reshape(G*G,G*G)
    K=0.5*(K+K.T)
    ev=np.linalg.eigvalsh(K)
    neg=int((ev<-1e-9*abs(ev[-1])).sum())
    P("  beta=%.2f : M=%d  min eig=%.6e  max eig=%.6e  #neg=%d  max|K-K^T|=%.2e"%(
        beta,K.shape[0],ev[0],ev[-1],neg,np.max(np.abs(K-K.T))))
    del K,ev
P("")
P("=== reading ===")
P("  K >= 0 is the crux of C-1. A negative eigenvalue would be a counterexample to register.")
OUT.close()
