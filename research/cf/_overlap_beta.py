import numpy as np, io, sys, time
t0=time.time(); sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.3 GB")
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
def check(L,q,beta):
    NL,plaq,tp,n2=build(L); N=q**NL
    pw=q**np.arange(NL); idx=np.arange(N)
    dig=np.array([(idx//pw[l])%q for l in range(NL)],dtype=np.int64)
    Sig=np.zeros(N)
    for pl in plaq:
        tot=np.zeros(N,dtype=np.int64)
        for l in pl: tot+=dig[l]
        Sig+=np.cos(2*np.pi*(tot%q)/q)
    Mf=np.exp(-beta/2*(len(plaq)-Sig))
    K=np.zeros((N,N))
    for u0 in range(q**n2):
        u0d=np.array([(u0//(q**s))%q for s in range(n2)],dtype=np.int64)
        Ssum=np.zeros((N,N))
        for (s1,s2,l) in tp:
            P=(u0d[s1]+u0d[s2]+dig[l][:,None]-dig[l][None,:])%q
            Ssum+=np.cos(2*np.pi*P/q)
        K+=np.exp(-beta*(len(tp)-Ssum))
    T=(Mf[:,None]*K)*Mf[None,:]; T=0.5*(T+T.T)
    pl0=plaq[0]
    tot=np.zeros(N,dtype=np.int64)
    for l in pl0: tot+=dig[l]
    qv=np.cos(2*np.pi*(tot%q)/q)
    ev,U=np.linalg.eigh(T)
    o=np.argsort(ev)[::-1]; ev=ev[o]; U=U[:,o]
    c=np.array([U[:,k]@(qv*U[:,0]) for k in range(1,min(6,N))])
    # support of phi_1 on flat configs
    flat=(np.abs(Sig-len(plaq))<1e-9)
    return ev[1]/ev[0], np.max(c**2), (U[flat,0]**2).sum()
print("Does q have overlap with excitations?  Z2, (2,1,1), cos-conv")
print("  %-6s %-16s %-16s %-16s"%("beta","lam1/lam0","max c_k^2 (k>=1)","phi_1 weight on flat"))
for beta in (0.1,0.2,0.3,0.5,0.7,1.0,1.5,2.0):
    l1,mx,fw=check((2,1,1),2,beta)
    print("  %-6.1f %-16.10f %-16.6e %-16.10f"%(beta,l1,mx,fw))
print("  elapsed %.0fs"%(time.time()-t0))
