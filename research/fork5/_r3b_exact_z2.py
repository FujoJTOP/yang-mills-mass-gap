import numpy as np, io, sys, time
t0=time.time()
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 1.5 GB")
def setup(Lx,Ly):
    n2=Lx*Ly; NL=2*n2
    def h(x,y): return x*Ly+y
    def v(x,y): return n2+x*Ly+y
    def s(x,y): return x*Ly+y
    plaq=[[h(x,y), v((x+1)%Lx,y), h(x,(y+1)%Ly), v(x,y)] for x in range(Lx) for y in range(Ly)]
    # temporal plaquettes: (site1, site2, link)   link index = the spatial link used
    tp=[]
    for x in range(Lx):
        for y in range(Ly):
            tp.append(( s(x,y), s((x+1)%Lx,y), h(x,y) ))
            tp.append(( s(x,y), s(x,(y+1)%Ly), v(x,y) ))
    return NL,plaq,tp,n2
def gap(Lx,Ly,beta):
    NL,plaq,tp,n2=setup(Lx,Ly); N=1<<NL
    idx=np.arange(N)
    Sig=np.zeros(N)
    for pl in plaq:
        p=((idx>>pl[0])&1)^((idx>>pl[1])&1)^((idx>>pl[2])&1)^((idx>>pl[3])&1)
        Sig+=(1-2*p)
    Mf=np.exp(-beta/2*(len(plaq)-Sig))
    # d_l(u0) = sum of c over the (at most 2) temporal plaquettes containing link l
    board=[[] for _ in range(NL)]
    for k,(s1,s2,l) in enumerate(tp):
        board[l].append(k)
    K=np.zeros((N,N))
    bit=[ (idx>>l)&1 for l in range(NL) ]
    for u0 in range(1<<n2):
        c=np.array([ (1 if ((u0>>s1)&1)==((u0>>s2)&1) else -1) for (s1,s2,l) in tp ],dtype=float)
        d=np.zeros(NL)
        for l in range(NL):
            d[l]=sum(c[k] for k in board[l])
        # K_u0[a,b] = exp(-beta*len(tp)) * prod_l exp(beta d_l a_l b_l)
        # = const * prod_l [cosh(beta d_l) + (a_l b_l) sinh(beta d_l)]
        base=np.sum(np.log(np.cosh(beta*d)+1e-300))
        # build via the Walsh expansion: prod_l (C_l + s_l X_l)  with X_l = a_l b_l
        # value = sum_{T} prod_{l in T}(s_l/C_l) * prod_{l in T} X_l * prod C
        prodC=np.exp(base)
        w=np.where(np.abs(d)>1e-12, np.sinh(beta*d)/np.cosh(beta*d), 0.0)  # = tanh
        # sum over T is 2^NL -- only feasible for small NL. Use direct product instead.
        # direct: for all (a,b) compute prod_l exp(beta d_l a_l b_l)
        # vectorize over b for each a
        Ka=np.zeros((N,N))
        for a in range(N):
            X=np.zeros(NL)
            for l in range(NL): X[l]=1.0 if (((a>>l)&1)==0) else -1.0
            # sign of a_l : bit 0 -> +1, bit 1 -> -1
            La=np.array([1.0 if ((a>>l)&1)==0 else -1.0 for l in range(NL)])
            sgn=np.array([1.0 if ((idx>>l)&1)==0 else -1.0 for l in range(NL)])  # (NL,N)
            E=np.exp( beta* np.tensordot(d*La, sgn, axes=([0],[0])) )
            Ka[:,a]=E
        K+=Ka*prodC
    T=(Mf[:,None]*K)*Mf[None,:]
    T=0.5*(T+T.T)
    ev=np.linalg.eigvalsh(T)
    return -np.log(ev[-2]/ev[-1])
print("="*78)
print("FORK5-R3b: EXACT Z2 Wilson transfer matrix, (2,2), larger beta")
print("="*78)
print()
print("  %-8s %-18s"%("beta","m"))
pts=[]
for beta in (0.4,0.8,1.2,1.6,2.0):
    m=gap(2,2,beta); pts.append((beta,m))
    print("  %-8.2f %-18.8e"%(beta,m))
bts=np.array([p[0] for p in pts]); mm=np.array([p[1] for p in pts])
print()
print("  slope of ln m vs beta over [0.4,2.0] = %.6f"%np.polyfit(bts,np.log(mm),1)[0])
print("  overlap truncation predicted -8 ; (I3f) needs -2.6917")
print()
print("  elapsed %.1fs"%(time.time()-t0))
