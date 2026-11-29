import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_cf55_window2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
NB=134217728  # bytes per float64 vector at N=2^24
P("EST PEAK: %.2f GB  (ncv=4: Fh+Mf+4 Lanczos+2 temps = 8 vectors)"%(8*NB/1e9))
def build(L):
    Lx,Ly,Lz=L; n2=Lx*Ly*Lz
    def sid(x,y,z): return (x*Ly+y)*Lz+z
    def lid(x,y,z,d): return d*n2+sid(x%Lx,y%Ly,z%Lz)
    NL=3*n2; plaq=[]; pmeta=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for (a,b) in ((0,1),(0,2),(1,2)):
                    e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                    plaq.append([lid(x,y,z,a),lid(x+e1[0],y+e1[1],z+e1[2],b),
                                 lid(x,y,z,b),lid(x+e2[0],y+e2[1],z+e2[2],a)])
                    pmeta.append((sid(x,y,z),a,b,x,y,z))
    tp=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for d,dd in enumerate(((1,0,0),(0,1,0),(0,0,1))):
                    tp.append((sid(x,y,z),sid((x+dd[0])%Lx,(y+dd[1])%Ly,(z+dd[2])%Lz),lid(x,y,z,d)))
    return NL,plaq,tp,n2,pmeta
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h)
        t=v[:,0,:]-v[:,1,:]
        v[:,0,:]+=v[:,1,:]
        v[:,1,:]=t
        h*=2
    return a
L=(2,2,2); NL,plaq,tp,n2,pmeta=build(L); N=2**NL
sets=[set(plaq[a]) for a in range(len(plaq))]
kcap={a: len(sets[0]&sets[a]) for a in range(len(plaq))}
CH=2**20
for beta in (1.75,2.0):
    ts=time.time(); idx=np.arange(N,dtype=np.int64)
    F=np.zeros(N,dtype=np.float64)
    for u0 in range(2**n2):
        u0d=[(u0//(2**s))%2 for s in range(n2)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1)
        for ll in range(NL):
            n=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
            new=np.empty(2*n); new[:n]=arr*a; new[n:]=arr*b; arr=new
        F+=arr
    Fh=wht(F); del F
    Mf=np.ones(N,dtype=np.float64)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((idx>>l)&1)
        q=1.0-2.0*t.astype(np.float64); del t
        Mf*=np.exp(-beta/2*(1.0-q)); del q
    del idx
    P("  F,Mf built [%.0fs]; starting eigsh(ncv=4)"%(time.time()-ts))
    def mv(v):
        z=wht(Mf*v); z*=Fh; z=wht(z); z*=1.0/N
        return Mf*z
    A=LinearOperator((N,N),matvec=mv,dtype=np.float64)
    vals,vecs=eigsh(A,k=1,which='LA',ncv=4,tol=1e-6,maxiter=200)
    phi=vecs[:,0]; phi/=np.linalg.norm(phi); del vecs
    del Fh, Mf
    probs=phi*phi; del phi
    P("  eigsh done [%.0fs]"%(time.time()-ts))
    idx=np.arange(N,dtype=np.int64)
    nP=len(plaq); means=np.zeros(nP); pair=np.zeros((nP,nP))
    for s in range(0,N,CH):
        e=min(s+CH,N); ic=idx[s:e]
        Q=np.empty((e-s,nP),dtype=np.float64)
        for a,pl in enumerate(plaq):
            t=np.zeros(e-s,dtype=np.int64)
            for l in pl: t^=((ic>>l)&1)
            Q[:,a]=1.0-2.0*t.astype(np.float64)
        w=probs[s:e]; means+=Q.T@w; pair+=(Q*w[:,None]).T@Q
        del Q
    del idx
    cov=pair-np.outer(means,means); del probs, pair
    var=cov[0,0]
    P(" ")
    P("=== beta=%.3f ===  Var=%.10e  <q>=%.15f  |Var-(1-<q>^2)|=%.2e"%(beta,var,means.mean(),abs(var-(1-means.mean()**2))))
    groups={}
    for a in range(1,nP): groups.setdefault(kcap[a],[]).append(cov[0,a]/var)
    for k in sorted(groups,reverse=True):
        v=np.array(groups[k])
        P("  k=%d n=%2d  Cov/Var in [%.8e, %.8e]  spread=%.2e  k/4=%.4f  dev=%+.4f%%"%(
            k,len(v),v.min(),v.max(),(v.max()-v.min())/max(abs(v.min()),1e-300),k/4.0,100*(v.mean()/(k/4.0)-1) if k>0 else 0.0))
    del cov
    P("  elapsed %.0fs"%(time.time()-ts))
OUT.close()

