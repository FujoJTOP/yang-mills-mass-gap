import numpy as np, time
t0=time.time(); print("EST PEAK: 0.05 GB")
rng=np.random.default_rng(12345)
L=2; NB=1; N=L**4
sx=np.array([[0,1],[1,0]],dtype=complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.array([[1,0],[0,-1]],dtype=complex)
T=[0.5*sx,0.5*sy,0.5*sz]
def expi_herm(A): 
    w,V=np.linalg.eigh(A); return (V*np.exp(1j*w))@V.conj().T
def site(i): return [(i>>(NB*k))&(L-1) for k in range(4)]
# random Hermitian link field  A_mu(x) = sum_a r^a T^a
R={}
for mu in range(4):
    for i in range(N):
        x=tuple(site(i)); R[(mu,x)]=rng.uniform(-1,1,3)
def S_of(eps, abelian=False):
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
print("=== cubic coefficient via 8-point finite difference, RANDOM link field ===")
print("  L=2 (16 sites, 64 links), one random Hermitian configuration")
print()
def poly_fit(abelian):
    ev=np.array([0.01,0.02,0.03,0.04,0.05,0.06])
    Ss=np.array([S_of(e,abelian) for e in ev])
    c=np.polyfit(ev,Ss,4)      # DESCENDING [c4,c3,c2,c1,c0]
    return c[2],c[1],c[0],Ss,ev
a2,a3,a4,Ss,ev=poly_fit(False)
print("  SU(2) (all three colors):")
print("    a2 = %.10e   a3 = %.10e   a4 = %.10e"%(a2,a3,a4))
print("    a3/a2 = %.8f"%(a3/a2))
print("    S(eps): %s"%(", ".join("%.8e"%v for v in Ss)))
print()
b2,b3,b4,Ss2,ev2=poly_fit(True)
print("  abelian embedding (only T^3):")
print("    a2 = %.10e   a3 = %.10e   a4 = %.10e"%(b2,b3,b4))
print("    a3/a2 = %.8f"%(b3/b2))
print()
print("  => SU(2) a3 must be clearly nonzero; abelian a3 must be ~0.")
print("  elapsed %.1fs"%(time.time()-t0))
