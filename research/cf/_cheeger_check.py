import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_cheeger_check.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): abstract finite Markov chains, no lattice -> the 4 lattice quantities are N/A")
P("purpose: verify  gap/2 <= Phi <= sqrt(2 gap)  and the FORK4-R168 tautology")
P("")
def conductance(P,pi):
    n=len(pi); best=np.inf
    for mask in range(1,2**n-1):
        S=[i for i in range(n) if (mask>>i)&1]
        if len(S)>n//2: continue
        pS=pi[S].sum()
        if pS>0.5+1e-12: continue
        Sc=[i for i in range(n) if i not in S]
        Q=sum(pi[i]*P[i,j] for i in S for j in Sc)
        if pS>0: best=min(best,Q/pS)
    return best
def gap_and_phi(P,pi):
    # symmetrize to l2(pi)
    n=len(pi)
    D=np.diag(np.sqrt(pi))
    M=D@P@np.linalg.inv(D) if np.all(pi>0) else None
    ev=np.sort(np.linalg.eigvals(M).real)[::-1]
    gap=1.0-ev[1]
    return gap, conductance(P,pi)
def path_chain(n):
    P=np.zeros((n,n))
    for i in range(n):
        if i>0: P[i,i-1]=0.5
        if i<n-1: P[i,i+1]=0.5
        if i==0: P[0,1]=1.0
        if i==n-1: P[n-1,n-2]=1.0
    # stationary: for path with reflecting ends, uniform is NOT stationary; use the actual one
    # solve pi P = pi
    A=P.T-np.eye(n); A[-1,:]=1.0
    b=np.zeros(n); b[-1]=1.0
    pi=np.linalg.solve(A,b); pi/=pi.sum()
    return P,pi
def cycle_chain(n):
    P=np.zeros((n,n))
    for i in range(n):
        P[i,(i+1)%n]=0.5; P[i,(i-1)%n]=0.5
    return P, np.ones(n)/n
def lazy_two(n):
    # two lumps of size n/2, internal mixing fast, weak coupling
    P=np.zeros((n,n)); pi=np.ones(n)/n
    h=n//2
    for i in range(n):
        for j in range(n):
            same=(i<h)==(j<h)
            P[i,j]=(0.9/(h-1) if same and i!=j else (0.0 if same else 0.1/(n-h)))
        P[i,i]=0.0
        P[i]/=P[i].sum()
    return P,pi
P("%-22s %-6s %-14s %-14s %-14s %-14s %-6s"%("chain","n","gap","Phi","gap/2","sqrt(2gap)","ok?"))
for name,fn,n in (("path",path_chain,8),("cycle",cycle_chain,8),("cycle",cycle_chain,10),("two-lump",lazy_two,8),("two-lump",lazy_two,10)):
    Pc,pic=fn(n)
    g,phi=gap_and_phi(Pc,pic)
    ok = (g/2-1e-12 <= phi <= np.sqrt(2*g)+1e-12)
    P("%-22s %-6d %-14.8f %-14.8f %-14.8f %-14.8f %-6s"%(name,n,g,phi,g/2,np.sqrt(2*g),"OK" if ok else "FAIL"))
P("")
P("=== FORK4-R168 tautology test:  certify c from Phi, check c <= gap ===")
P("   claim: Phi >= sqrt(2c)  =>  c <= Phi^2/2 <= gap  (so c never exceeds gap)")
for name,fn,n in (("path",path_chain,8),("cycle",cycle_chain,10),("two-lump",lazy_two,10)):
    Pc,pic=fn(n)
    g,phi=gap_and_phi(Pc,pic)
    c_cert = phi**2/2.0
    P("   %-10s n=%d  gap=%.8f  Phi=%.8f  c_certified=Phi^2/2=%.8f  c<=gap? %s  ratio c/gap=%.6f"%(
        name,n,g,phi,c_cert,"YES" if c_cert<=g+1e-12 else "NO",c_cert/g))
P("")
P("   => on every chain, the certified c equals Phi^2/2, which is <= gap BY CHEEGER ITSELF.")
P("   => the 'lower bound' never says anything the upper Cheeger bound did not already give.")
OUT.close()
