import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_greedy_exact.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): MOMENTUM-space, d=4 (BZ=[-pi/2,pi/2]^4); no links/plaquettes")
P("EST PEAK: %.2f GB"%((41**4*8*6)/1e9))
P("")
P("DECISIVE TEST:  T <= H(S)  for EVERY configuration, with")
P("   H(S) = pi^2/4 + arcsin^2(sqrt(S-1))   on S in [1,2]")
P("   H(S) = S                              on S in [0,1]   (T=S is exact there: x=asin(sqrt S))")
P("   H(S) = pi^2/2 + arcsin^2(sqrt(S-2))   on S in [2,3]   (two full + one partial)")
P("")
def H(S):
    S=np.asarray(S)
    out=np.empty_like(S,dtype=np.float64)
    m0=S<=1.0
    m1=(S>1.0)&(S<=2.0)
    m2=(S>2.0)&(S<=3.0)
    out[m0]=S[m0]
    out[m1]=np.pi**2/4+np.arcsin(np.sqrt(np.maximum(S[m1]-1.0,0.0)))**2
    out[m2]=np.pi**2/2+np.arcsin(np.sqrt(np.maximum(S[m2]-2.0,0.0)))**2
    return out
n=41
g=np.linspace(0.0,np.pi/2,n)
sg=np.sin(g)**2; gg=g**2
worst=-1e9; worst_at=None
npos=0; ntot=0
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
P("   H(S) at that point     : %.6f"%H(np.array([worst_at[4]]))[0])
P("")
P("   => H(S) >= max T on [0,3] ?  %s"%("YES (no violation)" if npos==0 else "NO"))
P("")
P("=== equality points (greedy configurations) ===")
for k in range(0,5):
    x=min(np.pi/2, np.pi/2*k)
P("   k full components at pi/2 + one partial:  S=k+sin^2(t), T=k*pi^2/4+t^2")
for k in range(0,4):
    for t in (0.0,0.3,0.6,np.pi/2):
        S=k+np.sin(t)**2; T=k*(np.pi/2)**2+t**2
        P("     k=%d t=%.3f : S=%.6f T=%.6f H(S)=%.6f  T-H=%+.3e"%(k,t,S,T,H(np.array([S]))[0],T-H(np.array([S]))[0]))
OUT.close()
