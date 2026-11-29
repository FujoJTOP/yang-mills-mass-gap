import numpy as np, io, sys, time
t0=time.time(); sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.1 GB")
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
def run(L,beta):
    NL,plaq,tp,n2=build(L); N=2**NL
    pw=2**np.arange(NL); idx=np.arange(N)
    dig=np.array([(idx//pw[l])%2 for l in range(NL)],dtype=np.int64)
    Sig=np.zeros(N)
    for pl in plaq:
        tot=np.zeros(N,dtype=np.int64)
        for l in pl: tot+=dig[l]
        Sig+=1.0-2.0*(tot%2)
    Mf=np.exp(-beta/2*(len(plaq)-Sig))
    K=np.zeros((N,N))
    for u0 in range(2**n2):
        u0d=np.array([(u0//(2**s))%2 for s in range(n2)],dtype=np.int64)
        Ss=np.zeros((N,N))
        for (s1,s2,l) in tp:
            P=(u0d[s1]+u0d[s2]+dig[l][:,None]-dig[l][None,:])%2
            Ss+=1.0-2.0*P
        K+=np.exp(-beta*(len(tp)-Ss))
    T=(Mf[:,None]*K)*Mf[None,:]; T=0.5*(T+T.T)
    ev,U=np.linalg.eigh(T)
    o=np.argsort(ev)[::-1]; ev=ev[o]; U=U[:,o]
    lam0=ev[0]*0+ev[0]
    phi=U[:,0]
    tot=np.zeros(N,dtype=np.int64)
    for l in plaq[0]: tot+=dig[l]
    qv=1.0-2.0*(tot%2)
    qbar=float(qv@(phi*phi))
    v=qv*phi-qbar*phi; v/=np.linalg.norm(v)
    w=v.copy(); Cs=[]
    for n in range(1,16):
        w=T@w/ev[0]; Cs.append(float(v@w))
    sl=[]
    for i in range(1,len(Cs)):
        a,b=abs(Cs[i-1]),abs(Cs[i])
        if a>1e-300 and b>1e-300: sl.append(np.log(a/b))
    return ev[0],qbar,sl,Cs
for L in [(2,2,1)]:
    for beta in (1.0,):
        lam0,qb,sl,Cs=run(L,beta)
        print("  L=%s beta=%.1f  lam0=%.6e  <q>=%.8f"%(str(L),beta,lam0,qb))
        print("    slopes: %s"%(" ".join("%.4f"%x for x in sl)))
print("  elapsed %.0fs"%(time.time()-t0))
