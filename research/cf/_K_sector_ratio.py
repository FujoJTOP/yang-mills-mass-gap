import numpy as np, io, sys, itertools
from scipy.special import iv as bessel_i
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_sector_ratio.out","w",encoding="utf-8")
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
P("  |2T|=%d ; -1 index %d"%(G,NEG))
P("")
P("=== K's spectrum in Peter-Weyl is { prod_l c_{n_l} } ; a mode's centre charge is")
P("    chi_eps(n) = prod_l (eps_l)^{n_l-1} = (-1)^{sum_l (n_l-1)} (constant eps=-1 cocycle, L=1 => nontrivial)")
P("    so sector eps=-1 requires an ODD number of even n_l => best is one link at n=2 => ratio c_2/c_1")
P("")
P("%-6s %-14s %-14s %-14s %-14s %-10s"%("beta","||K_+||","||K_-||","ratio(K)","c2/c1 pred","rel dev"))
for beta in (0.25,0.5,1.0,2.0,4.0):
    K=np.zeros((G,G,G,G))
    for iw in range(G):
        A=np.zeros((G,G))
        for iu in range(G):
            t=MUL[MUL[iw,iu],INV[iw]]
            for jv in range(G): A[iu,jv]=SC[MUL[t,INV[jv]]]
        eA=np.exp(beta*A)
        K+=np.einsum('ik,jl->ijkl',eA,eA)
    K=K.reshape(G*G,G*G); K=0.5*(K+K.T)
    perm=np.zeros(G*G,dtype=np.int64)
    for i in range(G*G):
        u0=idx[mul2(el[NEG],el[i//G])]; u1=idx[mul2(el[NEG],el[i%G])]
        perm[i]=u0*G+u1
    Pm=np.zeros((G*G,G*G)); Pm[np.arange(G*G),perm]=1.0
    Pp=0.5*(np.eye(G*G)+Pm); Pmn=0.5*(np.eye(G*G)-Pm)
    Kp=Pp@K@Pp; Km=Pmn@K@Pmn
    lp=float(np.linalg.eigvalsh(0.5*(Kp+Kp.T))[-1]); lm=float(np.linalg.eigvalsh(0.5*(Km+Km.T))[-1])
    s=2*beta
    c1=(2*1/s)*bessel_i(1,s); c2=(2*2/s)*bessel_i(2,s)
    pred=c2/c1
    P("%-6.2f %-14.8e %-14.8e %-14.8e %-14.8e %-10.2e"%(beta,lp,lm,lm/lp,pred,abs(lm/lp-pred)/pred))
    del K,Kp,Km
P("")
P("=== reading ===")
P("  if ratio(K) == c_2/c_1 then the sector ratio is a SINGLE-FACTOR, L-independent quantity.")
P("  NOTE c_2/c_1 > 1 for beta >= ~1.4  => no beta-uniform suppression from K alone.")
P("")
P("%-6s %-14s %s"%("beta","c2/c1","verdict"))
for beta in (0.25,0.5,1.0,1.4,2.0,4.0):
    s=2*beta
    c1=(2*1/s)*bessel_i(1,s); c2=(2*2/s)*bessel_i(2,s)
    P("%-6.2f %-14.6f %s"%(beta,c2/c1,"SUPPRESSED" if c2/c1<1 else "NOT suppressed"))
OUT.close()

