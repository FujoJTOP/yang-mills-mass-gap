import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_greedy_exact2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): MOMENTUM-space, d=4 (BZ=[-pi/2,pi/2]^4); no links/plaquettes")
P("EST PEAK: %.2f GB"%((41**4*8*6)/1e9))
P("")
P("CORRECTED greedy H(S):  k components at pi/2 + one partial arcsin(sqrt(S-k))")
def H(S):
    S=np.asarray(S,dtype=np.float64)
    out=np.full_like(S,-1.0)
    for k in range(4):
        lo,hi=float(k),float(k+1)
        m=(S>=lo-1e-15)&(S<=hi+1e-15)
        out[m]=k*(np.pi/2)**2+np.arcsin(np.sqrt(np.clip(S[m]-k,0.0,1.0)))**2
    return out
P("   sanity: H(0)=%.6f H(1)=%.6f H(2)=%.6f H(3)=%.6f H(4)=%.6f"%(
    H(np.array([0.0]))[0],H(np.array([1.0]))[0],H(np.array([2.0]))[0],H(np.array([3.0]))[0],H(np.array([4.0]))[0]))
P("   expected:      0.0       2.467401    4.934802    7.402203    9.869604")
P("")
n=41
g=np.linspace(0.0,np.pi/2,n)
sg=np.sin(g)**2; gg=g**2
worst=-1e9; worst_at=None; npos=0; ntot=0
for i in range(n):
    for j in range(n):
        S=(sg[i]+sg[j])+sg[:,None]+sg[None,:]
        T=(gg[i]+gg[j])+gg[:,None]+gg[None,:]
        d=T-H(S)
        ntot+=d.size
        npos+=int((d>1e-12).sum())
        k=int(np.argmax(d))
        if d.ravel()[k]>worst:
            worst=d.ravel()[k]; worst_at=(g[i],g[j],g[k//n],g[k%n],float(S.ravel()[k]),float(T.ravel()[k]))
P("   configurations scanned : %d"%ntot)
P("   # with T > H(S)+1e-12  : %d"%npos)
P("   max (T - H(S))         : %+.3e"%worst)
P("   at x=%s  S=%.6f T=%.6f"%(np.round(worst_at[:4],6),worst_at[4],worst_at[5]))
P("")
P("   => T <= H(S) for all scanned configs ?  %s"%("YES" if npos==0 else "NO"))
P("")
P("=== if YES: max_S (1/4)(1/S - 1/H(S)) over S in (0,4] ===")
Ss=np.linspace(1e-6,4.0,400001)
F=0.25*(1.0/Ss-1.0/H(Ss))
i=int(np.argmax(F))
P("   numeric argmax : S=%.6f  f=%.12f"%(Ss[i],F[i]))
P("   at S=1 : f=%.12f   ( 1/4 - 1/pi^2 = %.12f )"%(0.25*(1.0-1.0/H(np.array([1.0]))[0]),0.25-1/np.pi**2))
P("   diff  = %+.3e"%(F[i]-(0.25-1/np.pi**2)))
OUT.close()
