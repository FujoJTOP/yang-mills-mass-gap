import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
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
    ev,U=np.linalg.eigh(T)
    phi=U[:,-1]
    out=[]
    for pi_,pl in enumerate(plaq):
        tot=np.zeros(N,dtype=np.int64)
        for l in pl: tot+=dig[l]
        qv=np.cos(2*np.pi*(tot%q)/q)
        pos=(qv>0)
        w_pos=(phi[pos]**2).sum(); w_neg=(phi[~pos]**2).sum()
        r=(phi*qv*phi).sum()
        out.append((pi_,w_pos,w_neg,r))
    return out
print("Is phi_1 supported only on q_P=+1 for every plaquette?   Z2 (2,1,1)")
for beta in (0.3,0.5,1.0):
    res=check((2,1,1),2,beta)
    print("  beta=%.1f   (plaquette, weight on q=+1, weight on q=-1, <q>)"%beta)
    for r in res:
        print("    P%-2d  %-14.8f %-14.8f %-14.8f"%r)
