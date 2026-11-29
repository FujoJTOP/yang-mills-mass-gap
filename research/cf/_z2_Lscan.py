import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_z2_Lscan.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
from math import comb
P("dimcheck (CLAUDE.md 7.7): d_s=3 spatial dims; NL_space=d_s*L^d_s ; plaq=C(3,2)*L^3 ; tp=NL_space")
P("")
def build(Lx,Ly,Lz):
    n2=Lx*Ly*Lz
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
    tp=[(sid(x,y,z),sid((x+1)%Lx,y,z),lid(x,y,z,0)) for x in range(Lx) for y in range(Ly) for z in range(Lz)]
    tp+=[(sid(x,y,z),sid(x,(y+1)%Ly,z),lid(x,y,z,1)) for x in range(Lx) for y in range(Ly) for z in range(Lz)]
    tp+=[(sid(x,y,z),sid(x,y,(z+1)%Lz),lid(x,y,z,2)) for x in range(Lx) for y in range(Ly) for z in range(Lz)]
    return NL,plaq,tp,n2
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
P("%-12s %-5s %-5s %-6s %-14s %-14s %-12s"%("L","NL","plaq","tp","lambda1/lambda0","gap","m(=-ln ratio)"))
for Lx,Ly,Lz in ((1,1,1),(2,1,1),(1,2,1),(2,2,1),(2,2,2)):
    NL,plaq,tp,n2=build(Lx,Ly,Lz); N=2**NL
    assert len(plaq)==comb(3,2)*(Lx*Ly*Lz) and len(tp)==NL
    idx=np.arange(N,dtype=np.int64)
    for beta in (1.0,):
        F=np.zeros(N,dtype=np.float64)
        for u0 in range(2**n2):
            u0d=[(u0//(2**s))%2 for s in range(n2)]
            d=np.zeros(NL)
            for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
            arr=np.ones(1)
            for ll in range(NL):
                n=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
                new=np.empty(2*n); new[:n]=arr*a; new[n:]=arr*b; arr=new
            F+=arr
        Fh=wht(F); del F
        Mf=np.ones(N,dtype=np.float64)
        for pl in plaq:
            t=np.zeros(N,dtype=np.int64)
            for l in pl: t^=((idx>>l)&1)
            qq=1.0-2.0*t.astype(np.float64); del t
            Mf*=np.exp(-beta/2*(1.0-qq)); del qq
        T=(Mf[:,None]*Fh[None,:])*Mf[None,:] if N<=4096 else None
        if T is None:
            P("%-12s %-5d %-5d %-6d   (too big for dense)"%("(%d,%d,%d)"%(Lx,Ly,Lz),NL,len(plaq),len(tp)))
            continue
        # T[U,V] = Mf[U] Fh[U xor V] Mf[V]  (XOR convolution)
        ii=np.arange(N)
        X=ii[:,None]^ii[None,:]
        T=Mf[:,None]*Fh[X]*Mf[None,:]
        del X
        ev=np.sort(np.linalg.eigvals(T).real)[::-1]
        r=ev[1]/ev[0]
        P("%-12s %-5d %-5d %-6d %-14.10f %-14.10e %-12.8f"%("(%d,%d,%d)"%(Lx,Ly,Lz),NL,len(plaq),len(tp),r,ev[0]-ev[1],-np.log(r)))
        del T, ev
    del idx, Fh, Mf
P("")
P("NOTE: the Z2 plaquette q_P = prod of 4 links in {+1,-1}; q_P=+1 iff the 4 bits xor to 0.")
P("      F[delta] = sum over u0 of exp(beta * sum_l s_l(delta)*d_l(u0)) built per link above.")
OUT.close()
