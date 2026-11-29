import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_T_2T_ds2L1b.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): group=2T<SU(2) (|G|=24) ; d_s=2, L=1 -> NL_space=2 ; plaq=C(2,2)L^2=1 ; tp=2  => 2+1D (NOT 4D)")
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
P("  |2T|=%d closed=%s ; Re tr in %s"%(G,all(mul2(a,b) in idx for a in el for b in el),sorted(set(SC))))
M=G*G
P("  M=|G|^{NL}=%d"%M)
P("")
P("%-6s %-14s %-14s %-14s %-10s %s"%("beta","lambda0","lambda1","lambda1/lambda0","m(full)","#neg(T)"))
for beta in (0.25,0.5,1.0,2.0,4.0):
    Mf=np.zeros(M)
    for i in range(M):
        U0=el[i//G]; U1=el[i%G]
        c=mul2(mul2(mul2(U0,U1),inv2(U0)),inv2(U1))
        Mf[i]=np.exp(-beta/2*(1-SC[idx[c]]/2.0))
    # A[iu,iv] = ReTr( (w U w^-1) V^-1 )
    K=np.zeros((M,M))
    for iw in range(G):
        A=np.zeros((G,G))
        for iu in range(G):
            t=MUL[MUL[iw,iu],INV[iw]]
            for iv in range(G):
                A[iu,iv]=SC[MUL[t,INV[iv]]]
        eA=np.exp(beta*A)
        K+=np.einsum('ik,jl->ijkl',eA,eA).reshape(M,M)
    T=Mf[:,None]*K*Mf[None,:]
    T=0.5*(T+T.T)
    ev=np.linalg.eigvalsh(T)
    neg=int((ev<-1e-9*abs(ev[-1])).sum())
    l0=ev[-1]; l1=ev[-2]
    P("%-6.2f %-14.8e %-14.8e %-14.8e %-10.6f %d"%(beta,l0,l1,l1/l0,-np.log(l1/l0),neg))
    del K,T,ev,Mf
P("")
P("=== reading ===")
P("  T>=0 is C-1 (CF189) ; this checks it with M_f != 1 on a NONABELIAN group.")
P("  m(full) = full spectral gap of T (contains gauge modes ; NOT the physical mass -- cf FORK4-R196).")
OUT.close()
