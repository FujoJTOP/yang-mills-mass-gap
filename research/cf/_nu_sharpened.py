import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_nu_sharpened.out","w",encoding="utf-8")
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
P("dimcheck (CLAUDE.md 7.7): d_s=2 L=2 -> NL=8 plaq=4 tp=8 ; L=3 -> NL=18 plaq=9 tp=18")
P("")
P("=== nu = ||Mf P_C|| ;  nu^2 = (1/|span^perp|) max_sigma sum_{label=sigma} Mf^2 ===")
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
    P("--- d_s=%d L=%d : NL=%d plaq=%d N=%d  dim span=%d  |span^perp|=%d  #bins=%d ---"%(
        d_s,L,NL,len(plaq),N,M,2**(NL-M),MS))
    ii=np.arange(N,dtype=np.int64)
    for beta in (0.5,0.7,0.9):
        qs=np.zeros(N)
        for pl in plaq:
            t=np.zeros(N,dtype=np.int64)
            for l in pl: t^=((ii>>l)&1)
            qs+=1.0-2.0*t.astype(np.float64); del t
        Mf=np.exp(-beta/2*(len(plaq)-qs)); del qs
        h=Mf*Mf
        # labels sigma(U) = (U . b_j) mod 2
        lab=np.zeros(N,dtype=np.int64)
        for j,b in enumerate(sb):
            par=np.zeros(N,dtype=np.int64)
            bb=b
            while bb:
                lb=bb&-bb; l=lb.bit_length()-1
                par^=((ii>>l)&1)
                bb^=lb
            lab |= (par<<j)
        Ssum=np.bincount(lab,weights=h,minlength=MS)
        nu2=float(Ssum.max())/float(2**(NL-M))
        P("    beta=%.2f  nu^2=%.10e  nu=%.10f   (mean Mf^2=%.6e, max Mf^2=%.6e)"%(
            beta,nu2,np.sqrt(nu2),float(h.mean()),float(h.max())))
        del Mf,h,lab,Ssum
    del ii
    P("")
OUT.close()
