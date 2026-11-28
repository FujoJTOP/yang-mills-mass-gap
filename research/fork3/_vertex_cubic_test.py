import numpy as np, time
t0=time.time(); print("EST PEAK: 0.05 GB")
L=4; NB=2; N=L**4
sx=np.array([[0,1],[1,0]],dtype=complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.array([[1,0],[0,-1]],dtype=complex)
T=[0.5*sx,0.5*sy,0.5*sz]
def expi_herm(A):
    w,V=np.linalg.eigh(A); return (V*np.exp(1j*w))@V.conj().T
def site(i): return [(i>>(NB*k))&(L-1) for k in range(4)]
p1=np.array([1,0,0,0])*np.pi/2; p2=np.array([0,1,0,0])*np.pi/2; p3=(-p1-p2)%(2*np.pi)
def action(e1,e2,e3,c1,c2,c3):
    Us={}
    for mu in range(4):
        for i in range(N):
            x=np.array(site(i))
            A=(e1*np.sin(p1@x)*T[c1]+e2*np.sin(p2@x)*T[c2]+e3*np.sin(p3@x)*T[c3])
            Us[(mu,tuple(x))]=expi_herm(A)
    S=0.0
    for i in range(N):
        x=site(i)
        for mu in range(4):
            for nu in range(mu+1,4):
                xmu=list(x); xmu[mu]=(xmu[mu]+1)%L
                xnu=list(x); xnu[nu]=(xnu[nu]+1)%L
                Up=Us[(mu,tuple(x))]@Us[(nu,tuple(xmu))]@Us[(mu,tuple(xnu))].conj().T@Us[(nu,tuple(x))].conj().T
                S+=1.0-0.5*np.real(np.trace(Up))
    return S
print("=== cubic vertex: need (dA) and [A,A] SAME color  => (c1,c2,c3)=(2,1,0) ===")
print("  [T^1,T^0] = -i T^2  =>  [A2,A3] has color 2  =>  A1 must be color 2")
print()
for cols,label in [((2,1,0),"(2,1,0)  <-- correct combination"),
                   ((0,1,2),"(0,1,2)  <-- mismatched (expected ~0)"),
                   ((2,2,2),"(2,2,2)  <-- abelian embedding (expected 0)")]:
    print("  %s"%label)
    print("    %-8s %-18s %-14s"%("eps","diff = S(+)-S(-)","B = diff/(2e^3)"))
    Bs=[]
    for e in [0.01,0.02,0.03,0.04]:
        sp=action(e,e,e,*cols); sm=action(e,e,-e,*cols); d=sp-sm
        Bs.append(d/2/e**3)
        print("    %-8.3f %-18.6e %-14.6f"%(e,d,d/2/e**3))
        if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
    print("    B: %s"%(", ".join("%.6f"%b for b in Bs)))
    print()
print("  elapsed %.1fs"%(time.time()-t0))
