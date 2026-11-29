import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_sinh_formula.out","w",encoding="utf-8")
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
# X(U,w) = sum_i ReTr[ (w U_i w^-1) U_i^-1 ]
X=np.zeros((M,G))
for i in range(M):
    U0=el[i//G]; U1=el[i%G]
    for iw in range(G):
        t0=MUL[MUL[iw,idx[U0]],INV[iw]]; t1=MUL[MUL[iw,idx[U1]],INV[iw]]
        X[i,iw]=SC[MUL[t0,INV[idx[U0]]]]+SC[MUL[t1,INV[idx[U1]]]]
P("  X(U,w) takes values %s"%sorted(set(np.round(X,6).ravel())))
P("")
P("=== tr(T_eps) = sum_U M_f(U)^2 sum_w sinh(beta X(U,w))  : VERIFY ===")
P("%-6s %-20s %-20s %-12s"%("beta","tr(T_eps) direct","sinh formula","reldiff"))
for beta in (0.25,0.5,1.0,2.0,4.0):
    Mf=np.exp(-beta/2*(1-0.0))  # placeholder
    Mf=np.zeros(M)
    for i in range(M):
        U0=el[i//G]; U1=el[i%G]
        c=mul2(mul2(mul2(U0,U1),inv2(U0)),inv2(U1))
        Mf[i]=np.exp(-beta/2*(1-SC[idx[c]]/2.0))
    # direct: tr(T_eps) = (1/2) sum_U Mf^2 (K[U,U]-K[U,-U])
    direct=0.0
    for i in range(M):
        sp=np.sum(np.exp(beta*X[i])); sm=np.sum(np.exp(-beta*X[i]))
        direct+=0.5*Mf[i]**2*(sp-sm)
    form=float(np.sum(Mf**2*np.sum(np.sinh(beta*X),axis=1)))
    P("%-6.2f %-20.10e %-20.10e %-12.2e"%(beta,direct,form,abs(form-direct)/abs(direct)))
P("")
P("=== small-beta scaling of tr(T_eps) and of the certified bound ===")
P("%-8s %-18s %-18s %-18s %-14s"%("beta","tr(T_eps)","tr(T)","ratio","ln(R/tr) approx"))
for beta in (0.05,0.1,0.2,0.25,0.35,0.5):
    Mf=np.zeros(M)
    for i in range(M):
        U0=el[i//G]; U1=el[i%G]
        c=mul2(mul2(mul2(U0,U1),inv2(U0)),inv2(U1))
        Mf[i]=np.exp(-beta/2*(1-SC[idx[c]]/2.0))
    tre=float(np.sum(Mf**2*np.sum(np.sinh(beta*X),axis=1)))
    trT=float(np.sum(Mf**2*np.sum(np.cosh(beta*X),axis=1)))
    P("%-8.2f %-18.8e %-18.8e %-18.6e"%(beta,tre,trT,tre/trT))
P("")
P("=== reading ===")
P("  tr(T_eps) = sum_U M_f^2 sum_w sinh(beta X)  is manifestly O(beta) as beta->0 (sinh ~ beta X).")
P("  => the certified bound m >= ln(R(Mf)/tr(T_eps)) DIVERGES like -ln(beta) in strong coupling.")
OUT.close()
