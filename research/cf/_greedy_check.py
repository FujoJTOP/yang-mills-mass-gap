import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_greedy_check.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): MOMENTUM-space, d=4 (BZ=[-pi/2,pi/2]^4); no links/plaquettes exponentiated")
P("EST PEAK: %.2f GB"%((41**4*8*4)/1e9))
P("")
P("=== 2. H(S) = max{ T=sum x^2 : sum sin^2 x = S } ?  (incremental, n=41) ===")
n=41
g=np.linspace(0.0,np.pi/2,n)
sg=np.sin(g)**2; gg=g**2
NB=80; Smin,Smax=0.0,3.2
edges=np.linspace(Smin,Smax,NB+1); bestT=np.full(NB,-1.0)
for i in range(n):
    for j in range(n):
        S=(sg[i]+sg[j])+sg[:,None]+sg[None,:]
        T=(gg[i]+gg[j])+gg[:,None]+gg[None,:]
        idx=np.clip(((S-Smin)/(Smax-Smin)*NB).astype(np.int64),0,NB-1).ravel()
        np.maximum.at(bestT,idx,T.ravel())
P("   %-10s %-16s %-16s %-14s"%("S(center)","max T (brute)","H(S)","brute-H"))
for b in range(NB):
    if bestT[b]<0: continue
    S0=0.5*(edges[b]+edges[b+1])
    if 1.0<=S0<=2.0:
        H=np.pi**2/4+np.arcsin(np.sqrt(max(S0-1.0,0.0)))**2
        P("   %-10.4f %-16.8f %-16.8f %+.3e"%(S0,bestT[b],H,bestT[b]-H))
P("")
P("   bin width = %.5f ; brute max within a bin can exceed H at the upper edge."%((Smax-Smin)/NB))
P("")
P("=== 3. global max of f over the same grid ===")
fmax=-1e9; arg=None
for i in range(n):
    for j in range(n):
        S=(sg[i]+sg[j])+sg[:,None]+sg[None,:]
        T=(gg[i]+gg[j])+gg[:,None]+gg[None,:]
        with np.errstate(divide='ignore',invalid='ignore'):
            F=0.25*(1.0/S-1.0/T)
        F=np.nan_to_num(F,nan=0.0).ravel()
        k=int(np.argmax(F))
        if F[k]>fmax:
            fmax=F[k]; arg=(g[i],g[j],g[k//n],g[k%n])
P("   global max f = %.12f  at x = %s"%(fmax,np.round(arg,8)))
P("   1/4 - 1/pi^2  = %.12f"%(0.25-1.0/np.pi**2))
P("   diff = %+.3e"%(fmax-(0.25-1.0/np.pi**2)))
OUT.close()
