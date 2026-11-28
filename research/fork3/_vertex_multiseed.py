import numpy as np, time
t0=time.time(); print("EST PEAK: 0.05 GB")
L=2; NB=1; N=L**4
sx=np.array([[0,1],[1,0]],dtype=complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.array([[1,0],[0,-1]],dtype=complex)
T=[0.5*sx,0.5*sy,0.5*sz]
def expi_herm(A):
    w,V=np.linalg.eigh(A); return (V*np.exp(1j*w))@V.conj().T
def site(i): return [(i>>(NB*k))&(L-1) for k in range(4)]
def S_of(eps,R,abelian):
    U={}
    for mu in range(4):
        for i in range(N):
            x=tuple(site(i)); r=R[(mu,x)]
            A=(eps*r[2]*T[2]) if abelian else (eps*(r[0]*T[0]+r[1]*T[1]+r[2]*T[2]))
            U[(mu,x)]=expi_herm(A)
    S=0.0
    for i in range(N):
        x=site(i)
        for mu in range(4):
            for nu in range(mu+1,4):
                xmu=list(x); xmu[mu]=(xmu[mu]+1)%L
                xnu=list(x); xnu[nu]=(xnu[nu]+1)%L
                Up=U[(mu,tuple(x))]@U[(nu,tuple(xmu))]@U[(mu,tuple(xnu))].conj().T@U[(nu,tuple(x))].conj().T
                S+=1.0-0.5*np.real(np.trace(Up))
    return S
ev=np.array([0.01,0.02,0.03,0.04,0.05,0.06])
print("=== a3/a2 across random seeds (L=2) ===")
print("  %-8s %-18s %-18s %-14s"%("seed","a2 (SU2)","a3/a2 (SU2)","a3/a2 (abel)"))
SU=[];AB=[]
for seed in range(10):
    rng=np.random.default_rng(seed)
    R={}
    for mu in range(4):
        for i in range(N):
            R[(mu,tuple(site(i)))]=rng.uniform(-1,1,3)
    c=np.polyfit(ev,np.array([S_of(e,R,False) for e in ev]),4)
    cb=np.polyfit(ev,np.array([S_of(e,R,True) for e in ev]),4)
    su=c[1]/c[2]; ab=cb[1]/cb[2]
    SU.append(su); AB.append(ab)
    print("  %-8d %-18.8e %-18.8e %-14.3e"%(seed,c[2],su,ab))
    if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
print()
print("  SU(2) a3/a2 : mean=%.8f  std=%.3e  min=%.6e  max=%.6e"%(np.mean(SU),np.std(SU),np.min(SU),np.max(SU)))
print("  abel  a3/a2 : mean=%.3e  std=%.3e  |max|=%.3e"%(np.mean(AB),np.std(AB),np.max(np.abs(AB))))
print()
print("  ratio of scales |mean SU| / |max abel| = %.1f"%(abs(np.mean(SU))/np.max(np.abs(AB))))
print("  elapsed %.1fs"%(time.time()-t0))
