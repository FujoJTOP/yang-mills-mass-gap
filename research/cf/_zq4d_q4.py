import numpy as np, io, sys, time
t0=time.time()
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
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
def gap(L,q,beta):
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
        if time.time()-t0>230: print("  TIME GUARD"); return None
    T=(Mf[:,None]*K)*Mf[None,:]; T=0.5*(T+T.T)
    ev=np.linalg.eigvalsh(T)
    return -np.log(ev[-2]/ev[-1])
print("Zq 4D (2,1,1):  q=2,3,4")
print("  %-3s %-8s %-5s %-18s"%("q","states","beta","m"))
for q in (2,3,4):
    for beta in (0.3,0.5,0.7,1.0):
        m=gap((2,1,1),q,beta)
        if m is None: sys.exit(3)
        print("  %-3d %-8d %-5.1f %-18.8e"%(q,q**6,beta,m))
    print("  elapsed %.0fs"%(time.time()-t0))
