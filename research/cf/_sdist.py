import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_sdist.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("EST PEAK: 2.0 GB   n_exc = #(excited plaquettes) under |phi_0|^2")
def build(L):
    Lx,Ly,Lz=L; n2=Lx*Ly*Lz
    def sid(x,y,z): return (x*Ly+y)*Lz+z
    def lid(x,y,z,d): return d*n2+sid(x%Lx,y%Ly,z%Lz)
    NL=3*n2; plaq=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for (a,b) in ((0,1),(0,2),(1,2)):
                    e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                    plaq.append([lid(x,y,z,a),lid(x+e1[0],y+e1[1],z+e1[2],b),
                                 lid(x,y,z,b),lid(x+e2[0],y+e2[1],z+e2[2],a)])
    tp=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for d,dd in enumerate(((1,0,0),(0,1,0),(0,0,1))):
                    tp.append((sid(x,y,z),sid((x+dd[0])%Lx,(y+dd[1])%Ly,(z+dd[2])%Lz),lid(x,y,z,d)))
    return NL,plaq,tp,n2
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]
        v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
L=(2,2,2); NL,plaq,tp,n2=build(L); N=2**NL
BETAS=(1.0,1.25,1.5,1.75)
store={}
for beta in BETAS:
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
    Mf=np.ones(N,dtype=np.float64); nex=np.zeros(N,dtype=np.int64)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((idx>>l)&1)
        Mf*=np.exp(-beta*t.astype(np.float64)); nex+=t
    P("  beta=%.2f F,Mf built [%.0fs]"%(beta,time.time()-ts))
    def mv(v):
        z=wht(Mf*v); z*=Fh; z=wht(z); z*=1.0/N
        return Mf*z
    A=LinearOperator((N,N),matvec=mv,dtype=np.float64)
    vals,vecs=eigsh(A,k=1,which='LA',ncv=4,tol=1e-6,maxiter=200)
    phi=vecs[:,0]; phi/=np.linalg.norm(phi); del vecs,Fh,Mf
    pr=phi*phi; del phi
    t0=np.zeros(N,dtype=np.int64)
    for l in plaq[0]: t0^=((idx>>l)&1)
    hist=np.bincount(nex,weights=pr,minlength=25)[:25]
    exc =np.bincount(nex,weights=pr*t0.astype(np.float64),minlength=25)[:25]
    mean_n=float(hist@np.arange(25,dtype=np.float64))
    ptot=float(exc.sum())
    var=4*ptot*(1-ptot)
    P("  beta=%.3f  lam0=%.6e  <n_exc>=%.6e  P(q_P0=-1)=%.6e  Var=%.6e"%(beta,vals[0],mean_n,ptot,var))
    for n in range(0,10):
        if hist[n]>1e-18:
            P("    n=%2d  P=%.6e  P*n=%.6e  P(q0=-1 & n)=%.6e  n*P/n_exc=%.4f"%(
                n,hist[n],hist[n]*n,exc[n],hist[n]*n/mean_n))
    store[beta]=(hist.copy(),ptot)
    del pr,nex,t0
    P("  elapsed %.0fs"%(time.time()-ts))
P(" ")
P("=== implied rates  r_n := -ln(P_b(n)/P_a(n))/(beta_b-beta_a) ===")
P("   %-6s %-12s %-12s %-12s"%("n","1.0->1.25","1.25->1.5","1.5->1.75"))
for n in range(0,8):
    row=[]
    for i in range(len(BETAS)-1):
        a,b=BETAS[i],BETAS[i+1]
        ha,_=store[a]; hb,_=store[b]
        if ha[n]>1e-300 and hb[n]>1e-300 and ha[n]>0 and hb[n]>0:
            row.append("%.4f"%(-np.log(hb[n]/ha[n])/(b-a)))
        else: row.append("--")
    P("   %-6d %-12s %-12s %-12s"%(n,row[0],row[1],row[2]))
P(" ")
P("=== P(q_P0=-1 | n) ===")
for beta in BETAS:
    h,p=store[beta]
    P("   beta=%.2f: "%beta + "  ".join("n=%d:%.4f"%(n,0) for n in []) )
OUT.close()
