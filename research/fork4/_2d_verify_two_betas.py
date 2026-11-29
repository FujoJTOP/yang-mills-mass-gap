import numpy as np, time
t0=time.time()
print("EST PEAK: 0.1 GB")
print("="*78)
print("R238: verify m(L_x) = L_x * sigma at a SECOND beta (0.5), and at a third (2.0)")
print("="*78)
print()

def T2d(Lx,beta):
    S=Lx
    ns=1<<S
    U=((np.arange(ns)[:,None]>>np.arange(S)[None,:])&1).astype(np.int8)*2-1
    # 2D: one row of plaquettes; chi_x = U_x U_{x+1} V_x V_{x+1}
    T=np.zeros((ns,ns))
    V=U
    for a in range(ns):
        for c in range(ns):
            e=0.0
            for x in range(Lx):
                e+=U[a,x]*U[c,(x+1)%Lx]*V[a,x]*V[a,(x+1)%Lx]
            # sum over V is exact here: only the product V_x V_{x+1} matters
            # do the explicit sum
            tot=0.0
            for m in range(ns):
                W=U[m]
                ee=0.0
                for x in range(Lx):
                    ee+=U[a,x]*U[c,(x+1)%Lx]*W[x]*W[(x+1)%Lx]
                tot+=np.exp(beta*ee)
            T[a,c]=tot
    return (T+T.T)/2

print("  [T] claim to test: m(L_x) = L_x * (-ln tanh(beta)) exactly.")
print()
for b in (0.5,2.0):
    sig=-np.log(np.tanh(b))
    print("  --- beta = %.1f : sigma = %.10f ---"%(b,sig))
    print("  %-6s %-8s %-18s %-18s %-14s"%("Lx","ns","m","Lx*sigma","diff"))
    for Lx in (2,3,4,5):
        if time.time()-t0>190: print("  TIME GUARD"); break
        T=T2d(Lx,b)
        w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
        m=-np.log(w[1]/w[0])
        pred=Lx*sig
        print("  %-6d %-8d %-18.10e %-18.10e %-14.2e"%(Lx,1<<Lx,m,pred,abs(m-pred)))
    print()
print("  elapsed %.1fs"%(time.time()-t0))
