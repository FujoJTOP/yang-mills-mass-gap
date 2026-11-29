import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_su2_test.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): finite-subgroup model 2T < SU(2), d_s=1, L=2 -> NL_space=d*L^d=2 ; plaq=C(1,2)*4=0 (no spatial plaquettes) ; tp=2")
P("EST PEAK: ~0.1 GB")
# binary tetrahedral group 2T as integer quaternions 2q (norm^2 = 4)
el=[]
for k in range(4):
    for s in (2,-2):
        v=[0,0,0,0]; v[k]=s; el.append(tuple(v))
for a in itertools.product((1,-1),repeat=4):
    el.append(tuple(a))
el=sorted(set(el))
P("  |2T| = %d ; all norms^2 = %s"%(len(el),set(sum(c*c for c in e) for e in el)))
idx={e:i for i,e in enumerate(el)}
def mul2(p,r):
    c0=p[0]*r[0]-p[1]*r[1]-p[2]*r[2]-p[3]*r[3]
    c1=p[0]*r[1]+p[1]*r[0]+p[2]*r[3]-p[3]*r[2]
    c2=p[0]*r[2]-p[1]*r[3]+p[2]*r[0]+p[3]*r[1]
    c3=p[0]*r[3]+p[1]*r[2]-p[2]*r[1]+p[3]*r[0]
    assert c0%2==0 and c1%2==0 and c2%2==0 and c3%2==0
    return (c0//2,c1//2,c2//2,c3//2)
def inv2(p): return (p[0],-p[1],-p[2],-p[3])
G=len(el)
# sanity: closure, identity, inverse
E=(2,0,0,0)
assert idx[mul2(E,E)]==idx[E]
closed=all(mul2(a,b) in idx for a in el for b in el)
P("  closed under multiplication: %s"%closed)
P("  inverse in group: %s"%all(inv2(a) in idx for a in el))
P("  tr(U)/2 = q0 = (2q)_0/2 ; e^{beta Re tr U} = e^{beta * (2q)_0}")
P("")
P("=== K[U,V] on d_s=1, L=2 : plaquettes P_0 = U_0 u_1 V_1^{-1} u_0^{-1} , P_1 = U_1 u_0 V_0^{-1} u_1^{-1} ===")
P("    K is a (|G|^2) x (|G|^2) real symmetric matrix ; check eigenvalues >= 0")
P("")
def buildK(beta):
    # index: (U_0,U_1) with U_i in G  ->  pair id = iu0*G+iu1
    M=G*G
    K=np.zeros((M,M))
    # precompute quaternion products to speed up
    for iu0 in range(G):
        U0=el[iu0]
        for iu1 in range(G):
            U1=el[iu1]
            a=iu0*G+iu1
            for iv0 in range(G):
                V0=el[iv0]
                for iv1 in range(G):
                    b=iv0*G+iv1
                    acc=0.0
                    for u0 in el:
                        for u1 in el:
                            p0=mul2(mul2(mul2(U0,u1),inv2(V1:=el[iv1])),inv2(u0))
                            p1=mul2(mul2(mul2(U1,u0),inv2(V0)),inv2(u1))
                            acc+=np.exp(beta*(p0[0]+p1[0]))
                    K[a,b]=acc
    return K
for beta in (0.5,1.0,2.0):
    K=buildK(beta)
    K=0.5*(K+K.T)
    ev=np.linalg.eigvalsh(K)
    P("  beta=%.2f : M=%d ; min eig=%.10e  max eig=%.10e  #neg=%d"%(
        beta,K.shape[0],ev[0],ev[-1],int((ev<-1e-9*abs(ev[-1])).sum())))
    P("             symmetry check max|K-K^T|=%.3e"%np.max(np.abs(K-K.T)))
    del K
OUT.close()
