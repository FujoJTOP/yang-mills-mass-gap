import numpy as np, time
t0=time.time()
print("EST PEAK: 1.2 GB")
print("="*78)
print("R221: 3D Z2, 2x3 slice -- is the glueball mass converging ?")
print("="*78)
print()
print("  [T] for a 2 x Ly slice the V-sum is a 1D transfer in y (4 states per column).")
print("      T[a,c] = exp(beta(sum Ux_a + sum Ux_c)) * tr( prod_y M(A_y) ),  A_y = Uy(a,y)Uy(c,y)")
print("      M(+) = [[e^b,e^-b],[e^-b,e^b]] ,  M(-) = [[e^-b,e^b],[e^b,e^-b]]")
print()

def transfer(Lx,Ly,beta):
    S=2*Lx*Ly; ns=1<<S
    U=((np.arange(ns)[:,None]>>np.arange(S)[None,:])&1).astype(np.int8)*2-1
    fx=lambda x,y:(x*Ly+y); fy=lambda x,y:(Lx*Ly+x*Ly+y)
    # spatial plaquettes
    P=np.zeros(ns)
    for x in range(Lx):
        for y in range(Ly):
            P += U[:,fx(x,y)]*U[:,fy((x+1)%Lx,y)]*U[:,fx(x,(y+1)%Ly)]*U[:,fy(x,y)]
    TV=np.exp(beta*P/2.0)
    # build the 1D chain: state index y along the chain; per column, the 2 sites x=0,1
    Mt=np.stack([np.array([[np.exp(beta),np.exp(-beta)],[np.exp(-beta),np.exp(beta)]]),
                 np.array([[np.exp(-beta),np.exp(beta)],[np.exp(beta),np.exp(-beta)]])])
    # R entries as (ns,ns) arrays
    R00=np.ones((ns,ns)); R01=np.zeros((ns,ns)); R10=np.zeros((ns,ns)); R11=np.ones((ns,ns))
    for y in range(Ly):
        # A(x=0,y) and A(x=1,y) ; the column factor is M(A0) * M(A1)
        A0=U[:,fy(0,y)]
        A1=U[:,fy(1,y)]
        # M(A0) as (ns,ns) via outer: M0_ij = exp(beta * A0_a * A0_c * (-1)^{i xor j})
        for x in range(2):
            A=U[:,fy(x,y)]
            sgn=(A[:,None]*A[None,:]).astype(np.float64)
            # M(A)[i,j] = exp(beta * sgn * sigma_i sigma_j) with sigma_0=+1, sigma_1=-1
            s=np.array([1.0,-1.0])
            m00=np.exp(beta*sgn); m01=np.exp(-beta*sgn); m10=m01; m11=m00
            n00=m00*R00+m01*R10
            n01=m00*R01+m01*R11
            n10=m10*R00+m11*R10
            n11=m10*R01+m11*R11
            R00,R01,R10,R11=n00,n01,n10,n11
    tr=R00+R11
    sx=U[:,:2*Ly].sum(axis=1).astype(np.float64)
    T=np.exp(beta*sx[:,None])*tr*np.exp(beta*sx[None,:])
    T=TV[:,None]*T*TV[None,:]
    return (T+T.T)/2

for (Lx,Ly) in [(2,2),(2,3)]:
    if time.time()-t0>200: print("  TIME GUARD"); break
    T=transfer(Lx,Ly,1.0)
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    m=-np.log(w[1]/w[0])
    print("  %-8s ns=%-6d  m = %.8e   (2 sigma = 0.544683,  min(2,Ly) sigma = %.6f)"%(
        "%dx%d"%(Lx,Ly),2*Lx*Ly,m,min(Lx,Ly)*0.2723414689))
print()
print("  elapsed %.1fs"%(time.time()-t0))
