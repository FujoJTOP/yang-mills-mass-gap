import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 1.5 GB")
def build(L):  # L = (Lx,Ly,Lz)
    Lx,Ly,Lz=L; n2=Lx*Ly*Lz
    def sid(x,y,z): return (x*Ly+y)*Lz+z
    def lid(x,y,z,d): return d*n2 + sid(x,y,z)
    NL=3*n2
    # spatial plaquettes (mu,nu) with mu<nu
    plaq=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for (a,b) in ((0,1),(0,2),(1,2)):
                    dx=[0,0,0]; dy=[0,0,0]; dx[a]=1; dy[b]=1
                    p=[lid(x,y,z,a), lid(x+dx[0],y+dx[1],z+dx[2],b),
                       lid(x,y,z,b), lid(x+dy[0],y+dy[1],z+dy[2],a)]
                    plaq.append(p)
    tp=[]  # (site1, site2, spatial link)
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for d,(dd,t) in enumerate((((1,0,0),0),((0,1,0),1),((0,0,1),2))):
                    nx=(x+dd[0])%Lx; ny=(y+dd[1])%Ly; nz=(z+dd[2])%Lz
                    tp.append((sid(x,y,z), sid(nx,ny,nz), lid(x,y,z,d)))
    return NL,plaq,tp,n2
def gap(L,beta):
    NL,plaq,tp,n2=build(L); N=1<<NL
    idx=np.arange(N)
    Sig=np.zeros(N)
    for pl in plaq:
        p=((idx>>pl[0])&1)^((idx>>pl[1])&1)^((idx>>pl[2])&1)^((idx>>pl[3])&1)
        Sig+=(1-2*p)
    Mf=np.exp(-beta/2*(len(plaq)-Sig))
    S=np.array([np.where(((idx>>l)&1)==0,1.0,-1.0) for l in range(NL)])
    board=[[] for _ in range(NL)]
    for k,(s1,s2,l) in enumerate(tp): board[l].append(k)
    F=np.zeros(N); const=np.exp(-beta*len(tp))
    for u0 in range(1<<n2):
        c=np.array([ 1.0 if (((u0>>s1)&1)==((u0>>s2)&1)) else -1.0 for (s1,s2,l) in tp])
        d=np.zeros(NL)
        for l in range(NL): d[l]=c[board[l]].sum() if board[l] else 0.0
        F+=const*np.exp(beta*(d@S))
    K=F[idx[:,None]^idx[None,:]]
    T=(Mf[:,None]*K)*Mf[None,:]; T=0.5*(T+T.T)
    ev=np.linalg.eigvalsh(T)
    return -np.log(ev[-2]/ev[-1]), len(plaq)
print("="*78)
print("FORK5-T4c: Z2 in 4D (3 spatial dims) -- the first genuinely 4D discrete data")
print("="*78)
print()
for L in [(2,1,1),(2,2,1)]:
    NL,plaq,tp,n2=build(L)
    print("  spatial %s : NL=%d, %d states, spatial plaquettes=%d, sites=%d"%(str(L),NL,2**NL,len(plaq),n2))
    print("    %-8s %-18s"%("beta","m"))
    for beta in (0.2,0.3,0.4):
        m,_=gap(L,beta)
        print("    %-8.2f %-18.8e"%(beta,m))
    print()
print("  (Z2 4D: self-dual, beta_c ~ 0.44 ; below = confined)")
