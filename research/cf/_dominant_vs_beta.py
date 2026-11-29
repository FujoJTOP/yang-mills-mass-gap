import numpy as np, io, sys, time
t0=time.time(); sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.7 GB")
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
    out=[]
    for pi_,pl in enumerate(plaq):
        tot=np.zeros(N,dtype=np.int64)
        for l in pl: tot+=dig[l]
        qv=np.cos(np.pi*(tot%2))
        c=U.T@(qv*phi)
        k=int(np.argmax(c[1:]**2))+1
        out.append((pi_,-np.log(ev[k]/ev[0]),c[k]**2,(c[1:]**2).sum()))
    return out
print("dominant coupling per plaquette:  k*, -ln(lam_k*/lam_0), |c|^2, sum_{k>=1}c^2")
for L in [(2,1,1)]:
    for beta in (0.3,0.5,0.7,1.0):
        res=run(L,beta)
        print("  L=%s beta=%.1f   (elapsed %.0fs)"%(str(L),beta,time.time()-t0))
        for r in res:
            print("    P%d  k*=%-3d  m=%-12.6f  |c|^2=%-12.4e  sum=%.4e"%(r[0],int(0),r[1],r[2],r[3]) if False else
                  "    P%d  m=%-12.6f  |c_k*|^2=%-12.4e  sum_{k>=1}=%.4e"%(r[0],r[1],r[2],r[3]))
        print()
