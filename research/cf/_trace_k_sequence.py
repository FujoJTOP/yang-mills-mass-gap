import numpy as np, io, sys, itertools
from math import comb
from scipy.sparse.linalg import eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_trace_k_sequence.out","w",encoding="utf-8")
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
P("=== exact tr(T_C^k) sequence (dense block) vs eigsh mu_1 ; verifies the k=2 factorisation ===")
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
    P("--- d_s=%d L=%d : NL=%d plaq=%d N=%d MS=%d #cosets=%d ---"%(d_s,L,NL,len(plaq),N,MS,len(cosets)))
    ii=np.arange(N,dtype=np.int64)
    for beta in (0.5,0.7,0.9):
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
        g=Mf*Mf; gh=wht(g.copy())
        R=float(np.dot(Fh,gh*gh))/N/float(np.dot(Mf,Mf))
        mvec=np.array([mh[v] for v in spanlist])
        mhhat=wht(mvec.copy()); Amat=wht(mhhat*mhhat)/MS
        P("    beta=%.2f  R(Mf)=%.6e"%(beta,R))
        for ci,c in enumerate(cosets):
            if ci==0: continue
            rep=c[0]
            # dense block
            Wd=np.zeros((MS,MS))
            for i,S in enumerate(spanlist):
                for j,Sp in enumerate(spanlist):
                    acc=0.0
                    for u in range(MS):
                        U=rep^spanlist[u]
                        acc+= Fh[rep^(S^spanlist[u])]*mvec[u]*mh[S^Sp^U]
                    Wd[i,j]=acc
            # factorised tr(T^2)
            fC=np.array([Fh[rep^v] for v in spanlist])
            fh=wht(fC.copy()); B=wht(fh*fh)/MS
            tr2_fac=float(np.sum(Amat*Amat*B))
            tr2_dense=float(np.sum(Wd*Wd))
            # eigen
            ev=np.linalg.eigvalsh(0.5*(Wd+Wd.T))
            mu1_exact=float(ev[-1])
            # tr(T^k)^{1/k}
            Wk=np.eye(MS); seq=[]
            for k in range(1,9):
                Wk=Wk@Wd
                trk=float(np.trace(Wk))
                seq.append((k,trk, (trk**(1.0/k)) if trk>0 else float('nan')))
            P("      coset %d (rep %s) mu1=%.8e"%(ci,bin(rep),mu1_exact))
            P("         tr(T^2): factorised=%.8e dense=%.8e  rel.diff=%.2e"%(
                tr2_fac,tr2_dense,abs(tr2_fac-tr2_dense)/abs(tr2_dense)))
            P("         tr^{1/k} : %s"%(" ".join("k=%d:%.6e"%(k,v) for k,_,v in seq)))
            P("         mu1/tr^{1/k}: %s"%(" ".join("%.6f"%(mu1_exact/v) for _,_,v in seq)))
            P("         m(bound) = %s"%(" ".join("%.6f"%(np.log(R/v) if v>0 and R>v else float('nan')) for _,_,v in seq)))
        del Mf,mh,g,gh,Fh
    P("")
P("reference exact m_phys (CF175): L=2: 1.0202186359 / 0.3597146299 / 0.1306339292")
P("                               L=3: 1.6614656163 / 0.3215072982 / 0.0439696673")
OUT.close()
