import numpy as np, time
t0=time.time(); print("EST PEAK: 0.05 GB")
L=4; NB=2; N=L**4
sx=np.array([[0,1],[1,0]],dtype=complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.array([[1,0],[0,-1]],dtype=complex)
T=[0.5*sx,0.5*sy,0.5*sz]
def expi_herm(A):
    w,V=np.linalg.eigh(A); return (V*np.exp(1j*w))@V.conj().T
def site(i): return [(i>>(NB*k))&(L-1) for k in range(4)]
pi=np.pi; h=pi/2
M1=(np.array([h,0,0,0]),2,0)   # (momentum, color, polarization direction)
M2=(np.array([0,h,0,0]),1,1)
M3=(np.array([h,h,0,0]),0,2)
def S_of(e1,e2,e3):
    # A_mu(x) = sum_i e_i sin(p_i.x) delta_{mu, pol_i} T^{c_i}
    A={}
    for mu in range(4):
        for i in range(N):
            x=np.array(site(i)); acc=np.zeros((2,2),dtype=complex)
            for (p,c,pol),e in zip([M1,M2,M3],[e1,e2,e3]):
                if pol==mu: acc=acc+e*np.sin(p@x)*T[c]
            A[(mu,tuple(x))]=acc
    U={k:expi_herm(v) for k,v in A.items()}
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
print("=== cubic vertex with DISTINCT polarizations per mode ===")
print("  A_mu(x) = sum_i e_i sin(p_i.x) delta_{mu,pol_i} T^{c_i}")
print("  colors (2,1,0) with [T^1,T^0]=-iT^2  => (dA) and [A,A] both color 2")
print()
print("  %-8s %-18s %-18s %-16s %-12s"%("eps","S(+,+,+)","S(+,+,-)","diff","B=diff/(2e^3)"))
Bs=[]
for e in [0.01,0.02,0.03,0.04,0.05]:
    sp=S_of(e,e,e); sm=S_of(e,e,-e); d=sp-sm
    print("  %-8.3f %-18.8e %-18.8e %-16.6e %-12.6f"%(e,sp,sm,d,d/2/e**3))
    Bs.append(d/2/e**3)
    if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
print()
print("  B: %s"%(", ".join("%.6f"%b for b in Bs)))
if Bs[0]!=0: print("  B(0.02)/B(0.01)=%.4f  B(0.04)/B(0.02)=%.4f  (1 => eps^3 real cubic)"%(Bs[1]/Bs[0],Bs[3]/Bs[1]))
print()
print("=== control: swap to colors (0,1,2) so (dA) and [A,A] mismatch => must vanish ===")
M1b=(M1[0],0,M1[2]); M2b=(M2[0],1,M2[2]); M3b=(M3[0],2,M3[2])
def S_of_b(e1,e2,e3):
    A={}
    for mu in range(4):
        for i in range(N):
            x=np.array(site(i)); acc=np.zeros((2,2),dtype=complex)
            for (p,c,pol),e in zip([M1b,M2b,M3b],[e1,e2,e3]):
                if pol==mu: acc=acc+e*np.sin(p@x)*T[c]
            A[(mu,tuple(x))]=acc
    U={k:expi_herm(v) for k,v in A.items()}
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
for e in [0.02,0.04]:
    d=S_of_b(e,e,e)-S_of_b(e,e,-e)
    print("  eps=%-6.2f  B = %.6e"%(e,d/2/e**3))
print()
print("  elapsed %.1fs"%(time.time()-t0))
