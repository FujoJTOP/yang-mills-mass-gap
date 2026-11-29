import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_4d_Chat.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("EST PEAK: 1.8 GB   full 4D C_hat(k), Z2 (2,2,2)")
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
        v=a.reshape(-1,2,h); x=v[:,0,:].copy(); y=v[:,1,:].copy()
        v[:,0,:]=x+y; v[:,1,:]=x-y; h*=2
    return a
L=(2,2,2); NL,plaq,tp,n2,pmeta=build(L); N=2**NL; idx=np.arange(N,dtype=np.int64)
for beta in (0.5,1.0,2.0):
    ts=time.time()
    F=np.zeros(N,dtype=np.float32)
    for u0 in range(2**n2):
        u0d=[(u0//(2**s))%2 for s in range(n2)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1,dtype=np.float32)
        for ll in range(NL):
            n=arr.size; a=np.float32(np.exp(beta*d[ll])); b=np.float32(np.exp(-beta*d[ll]))
            new=np.empty(2*n,dtype=np.float32); new[:n]=arr*a; new[n:]=arr*b; arr=new
        F+=arr
    Sig=np.zeros(N,dtype=np.float32)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((idx>>l)&1)
        Sig+=1.0-2.0*t.astype(np.float32)
    Mf=np.exp(-beta/2*(len(plaq)-Sig)).astype(np.float32); del Sig
    Fh=wht(F.copy()); del F
    def mv(v):
        z=wht((Mf*v).copy()); z*=Fh; z=wht(z); z*=np.float32(1.0/N)
        return Mf*z
    A=LinearOperator((N,N),matvec=mv,dtype=np.float32)
    vals,vecs=eigsh(A,k=1,which='LA',tol=1e-6,maxiter=150)
    lam0=float(vals[0]); phi=vecs[:,0].astype(np.float64); phi/=np.linalg.norm(phi)
    for _ in range(8):
        z=mv(phi.astype(np.float32)).astype(np.float64); phi=z/np.linalg.norm(z)
    del vecs
    phi32=phi.astype(np.float32)
    sel=[a for a in range(len(plaq)) if pmeta[a][1]==0 and pmeta[a][2]==1]
    srcs=[]; sites=[]
    for a in sel:
        s,p0,p1,px,py,pz=pmeta[a]
        t=np.zeros(N,dtype=np.int64)
        for l in plaq[a]: t^=((idx>>l)&1)
        qv=1.0-2.0*t.astype(np.float64)
        qbar=float(qv@(phi*phi))
        v=qv*phi-qbar*phi; v-=(phi@v)*phi
        v/=np.linalg.norm(v)
        srcs.append(v.astype(np.float32)); sites.append((px,py,pz))
    del phi
    v0=srcs[0]
    running=[s.copy() for s in srcs]
    prev=None
    for it in range(600):
        for i in range(len(running)):
            z=mv(running[i])
            z=z-np.float32(phi32@z)*phi32
            running[i]=(srcs[i]+z).astype(np.float32)
        if it%50==49:
            cur=float(v0@running[0])
            P("    it=%d  <v0,u0>=%.10e"%(it+1,cur))
            if prev is not None and abs(cur-prev)<1e-12*max(abs(cur),1e-30): 
                P("    converged"); break
            prev=cur
    P(" ")
    P("=== beta=%.2f ===  lam0=%.6e  [%.0fs]"%(beta,lam0,time.time()-ts))
    P("  %-16s %-20s %-20s"%("site(px,py,pz)","sum_{t>=0}Cov","sum_{t in Z}Cov"))
    St={}
    for i,(px,py,pz) in enumerate(sites):
        s0=float(v0@running[i]); t0=float(v0@srcs[i])
        sZ=2*s0-t0
        St[(px,py,pz)]=sZ
        P("  (%-1d,%-1d,%-1d)        %-20.10e %-20.10e"%(px,py,pz,s0,sZ))
    P("  full 4D C_hat(k) = sum_x e^{ikx} sum_{t in Z} Cov :")
    P("  %-16s %-20s %-14s"%("k/pi","C_hat(k)","ratio"))
    C0=St[(0,0,0)]
    for kx in (0,1):
        for ky in (0,1):
            for kz in (0,1):
                tot=sum(((-1.0)**(kx*px+ky*py+kz*pz))*St[(px,py,pz)] for (px,py,pz) in sites)
                P("  (%-1d,%-1d,%-1d)        %-20.10e %-14.8f"%(kx,ky,kz,tot,tot/C0))
    P("  => reflection positivity requires all ratio >= 0; (Q) requires all ratio <= 1")
    del Fh,Mf,phi32,srcs,running
    P("  elapsed %.0fs"%(time.time()-ts))
OUT.close()
