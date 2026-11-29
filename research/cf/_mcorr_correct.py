import numpy as np, io, sys, time
t0=time.time(); sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 1.5 GB")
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
def run(L,beta,thr=1e-8):
    NL,plaq,tp,n2=build(L); q=2; N=2**NL
    pw=2**np.arange(NL); idx=np.arange(N)
    dig=np.array([(idx//pw[l])%2 for l in range(NL)],dtype=np.int64)
    Sig=np.zeros(N)
    for pl in plaq:
        tot=np.zeros(N,dtype=np.int64)
        for l in pl: tot+=dig[l]
        Sig+=np.cos(np.pi*(tot%2))
    Mf=np.exp(-beta/2*(len(plaq)-Sig))
    K=np.zeros((N,N))
    for u0 in range(2**n2):
        u0d=np.array([(u0//(2**s))%2 for s in range(n2)],dtype=np.int64)
        Ssum=np.zeros((N,N))
        for (s1,s2,l) in tp:
            P=(u0d[s1]+u0d[s2]+dig[l][:,None]-dig[l][None,:])%2
            Ssum+=np.cos(np.pi*P)
        K+=np.exp(-beta*(len(tp)-Ssum))
    T=(Mf[:,None]*K)*Mf[None,:]; T=0.5*(T+T.T)
    ev,U=np.linalg.eigh(T)
    o=np.argsort(ev)[::-1]; ev=ev[o]; U=U[:,o]
    phi=U[:,0]
    pl=plaq[0]
    tot=np.zeros(N,dtype=np.int64)
    for l in pl: tot+=dig[l]
    qv=np.cos(np.pi*(tot%2))
    c=U.T@(qv*phi)
    w=c[1:]**2; lam=ev[1:]
    nz=np.where(w>thr)[0]
    if len(nz)==0: return None
    kbig=nz[0]                     # smallest lam with coupling -> long-distance mass
    kmax=int(np.argmax(w))         # largest w  -> short-distance
    return -np.log(lam[kbig]/ev[0]), -np.log(lam[kmax]/ev[0]), w.sum(), len(nz)
print("long-distance mass  m_corr = -ln(max{lam_k : c_k != 0})   vs   m_dom")
print("  %-10s %-6s %-16s %-16s %-12s %-8s"%("L","beta","m_corr","m_dom","sum w","#nz"))
for L in [(2,1,1),(2,2,1)]:
    for beta in (0.3,0.5,0.7):
        r=run(L,beta)
        if r is None: print("  %-10s %-6.1f  no coupling"%(str(L),beta)); continue
        print("  %-10s %-6.1f %-16.8f %-16.8f %-12.4e %-8d"%(str(L),beta,r[0],r[1],r[2],r[3]))
    print("  elapsed %.0fs"%(time.time()-t0))
