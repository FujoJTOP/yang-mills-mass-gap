import numpy as np, io, sys, time
t0=time.time(); sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.8 GB  (F and Mf each 2^24 float64 = 134 MB)")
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
def buildF(L,beta):
    NL,plaq,tp,n2=build(L); N=2**NL
    F=np.zeros(N)
    for u0 in range(2**n2):
        u0d=[(u0//(2**s))%2 for s in range(n2)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp:
            d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1)
        for ll in range(NL):
            a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
            arr=np.concatenate([arr*a, arr*b])
        F+=arr
        if time.time()-t0>200:
            print("  TIME GUARD in buildF (u0=%d/%d)"%(u0,2**n2)); raise SystemExit(3)
    return F,NL,plaq,tp,n2
def sign_array(NL,pl):
    """diag of q_P for plaquette pl, over all 2^NL link configs"""
    idx=np.arange(2**NL,dtype=np.int64)
    tot=np.zeros(2**NL,dtype=np.int64)
    for l in pl: tot^=((idx>>l)&1)
    return 1.0-2.0*tot
for L,betas in [((2,1,1),[0.5]),((2,2,1),[0.3])]:
    NL,plaq,tp,n2=build(L)
    print("  --- L=%s  NL=%d  N=%d  u0=%d ---"%(str(L),NL,2**NL,2**n2))
    for beta in betas:
        F,_,_,_,_=buildF(L,beta)
        idx=np.arange(2**NL,dtype=np.int64)
        Sig=np.zeros(2**NL)
        for pl in plaq:
            tot=np.zeros(2**NL,dtype=np.int64)
            for l in pl: tot^=((idx>>l)&1)
            Sig+=1.0-2.0*tot
        Mf=np.exp(-beta/2*(len(plaq)-Sig))
        print("    beta=%.1f  F range [%.6e, %.6e]  sum F=%.6e"%(beta,F.min(),F.max(),F.sum()))
        print("    (elapsed %.0fs)"%(time.time()-t0))
