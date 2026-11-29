import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_trace3_verify.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
def reduce_basis(vecs):
    piv={}
    for v in vecs:
        x=v
        for p in sorted(piv,reverse=True):
            if (x>>p)&1: x^=piv[p]
        if x: piv[x.bit_length()-1]=x
    return [piv[k] for k in sorted(piv,reverse=True)]
P("dimcheck (CLAUDE.md 7.7): d_s=2 L=2 -> NL=8 plaq=4 ; L=3 -> NL=18 plaq=9")
P("")
P("=== tr(T_C^3) = sum_{d1,d2} B3_C(d1,d2) M(d1,d2) : verify against dense ===")
P("")
for (d_s,L) in ((2,2),(2,3)):
    ns=L**d_s; NL=d_s*ns; N=1<<NL
    sites=list(itertools.product(range(L),repeat=d_s))
    idx={s:i for i,s in enumerate(sites)}
    def lid(xs,a): return a*ns+idx[tuple(x%L for x in xs)]
    tp=[]
    for xs in sites:
        for a in range(d_s):
            y=list(xs); y[a]=(xs[a]+1)%L
            tp.append((idx[tuple(xs)],idx[tuple(y)],lid(xs,a)))
    plaq=[]
    for xs in sites:
        for (a,b) in itertools.combinations(range(d_s),2):
            e1=[0]*d_s; e2=[0]*d_s; e1[a]=1; e2[b]=1
            plaq.append([lid(xs,a),lid(tuple(np.add(xs,e1)),b),lid(xs,b),lid(tuple(np.add(xs,e2)),a)])
    assert NL==d_s*L**d_s and len(plaq)==comb(d_s,2)*L**d_s and len(tp)==NL
    def ms(pl):
        m=0
        for l in pl: m^=(1<<l)
        return m
    SP=[ms(pl) for pl in plaq]
    sb=reduce_basis(SP); M=len(sb); MS=1<<M
    spanlist=[0]*MS
    for j in range(1,MS):
        lb=j&-j; spanlist[j]=spanlist[j^lb]^sb[lb.bit_length()-1]
    A_=np.zeros((ns,NL),dtype=np.int64)
    for v,xs in enumerate(sites):
        for d in range(d_s):
            A_[v,lid(xs,d)]^=1
            z=list(xs); z[d]=(xs[d]-1)%L
            A_[v,lid(z,d)]^=1
    Mw=A_.copy()%2; piv=[]; r=0
    for c in range(NL):
        p=None
        for i in range(r,ns):
            if Mw[i,c]==1: p=i; break
        if p is None: continue
        Mw[[r,p]]=Mw[[p,r]]
        for i in range(ns):
            if i!=r and Mw[i,c]==1: Mw[i]=(Mw[i]+Mw[r])%2
        piv.append(c); r+=1
    free=[c for c in range(NL) if c not in piv]
    kb=[]
    for fc in free:
        v=np.zeros(NL,dtype=np.int64); v[fc]=1
        for i,pc in enumerate(piv):
            if Mw[i,fc]==1: v[pc]^=1
        kb.append(int(sum(int(v[l])<<l for l in range(NL))))
    ker=set()
    for cv in itertools.product([0,1],repeat=len(kb)):
        v=0
        for i,c in enumerate(cv):
            if c: v^=kb[i]
        ker.add(v)
    seen=set(); cosets=[]
    for s in sorted(ker):
        if s in seen: continue
        c=tuple(sorted([s^x for x in spanlist])); cosets.append(c); seen|=set(c)
    P("--- d_s=%d L=%d : NL=%d plaq=%d MS=%d #cosets=%d ---"%(d_s,L,NL,len(plaq),MS,len(cosets)))
    ii=np.arange(N,dtype=np.int64)
    for beta in (0.5,):
        qs=np.zeros(N)
        for pl in plaq:
            t=np.zeros(N,dtype=np.int64)
            for l in pl: t^=((ii>>l)&1)
            qs+=1.0-2.0*t.astype(np.float64); del t
        Mf=np.exp(-beta/2*(len(plaq)-qs)); del qs
        F=np.zeros(N)
        for u0 in range(1<<ns):
            u0d=[(u0>>s)&1 for s in range(ns)]
            dd=np.zeros(NL)
            for (s1,s2,ll) in tp:
                dd[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
            arr=np.ones(1)
            for ll in range(NL):
                nn=arr.size; a1=np.exp(beta*dd[ll]); b1=np.exp(-beta*dd[ll])
                new=np.empty(2*nn); new[:nn]=arr*a1; new[nn:]=arr*b1; arr=new
            F+=arr
        Fh=wht(F); del F
        mh=wht(Mf.copy())/N
        mvec=np.array([mh[v] for v in spanlist])
        mhh=wht(mvec.copy()); Amat=wht(mhh*mhh)/MS
        ig=np.arange(MS); II,UU=np.meshgrid(ig,ig,indexing='ij')
        Aop=mvec[(II^UU)].T
        # M(d1,d2) = sum_y A(d1^y) m(y) A(d1^d2^y)
        # vectorised: for each d1, w[y]=A(d1^y)*m(y); then M(d1,.) = corr(w, A)
        Mmat=np.zeros((MS,MS))
        for d1 in range(MS):
            w=Amat[d1^ig]*mvec
            # M(d1,d2) = sum_y w[y] A(d1^d2^y) = (w * A)(d1^d2)?  use WHT correlation
            wh=wht(w.copy())
            Ah=wht(Amat.copy())
            Mcorr=wht(wh*Ah)/MS       # (w*A)(t) = sum_y w[y] A[y^t]
            # need sum_y w[y] A(d1^d2^y) = (w*A)(d1^d2)
            Mmat[d1,:]=Mcorr[d1^ig]
        for ci,c in enumerate(cosets):
            if ci==0: continue
            rep=c[0]
            fC=np.array([Fh[rep^v] for v in spanlist])
            Wd=Aop@np.diag(fC)@Aop.T; Wd=0.5*(Wd+Wd.T)
            tr3_dense=float(np.trace(Wd@Wd@Wd))
            # factorised B3
            fh=wht(fC.copy())
            # B3(d1,d2)=sum_U f(U)f(U^d1)f(U^d2)
            B3=np.zeros((MS,MS))
            for d1 in range(MS):
                g=fC*fC[d1^ig]
                gh=wht(g.copy())
                corr=wht(gh*fh)/MS
                B3[d1,:]=corr[d1^ig]
            tr3_fac=float(np.sum(B3*Mmat))
            P("      beta=%.2f coset %d (rep %s): tr3_dense=%.10e tr3_fac=%.10e reldiff=%.2e"%(
                beta,ci,bin(rep),tr3_dense,tr3_fac,abs(tr3_fac-tr3_dense)/abs(tr3_dense)))
            P("         tr3^(1/3)=%.10e ; mu1=%.10e ; mu1/tr3^(1/3)=%.8f"%(
                tr3_dense**(1/3), float(np.linalg.eigvalsh(Wd)[-1]),
                float(np.linalg.eigvalsh(Wd)[-1])/tr3_dense**(1/3)))
        del Mf,mh,Fh
    P("")
OUT.close()
