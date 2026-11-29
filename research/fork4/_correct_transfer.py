import numpy as np, time
t0=time.time()
print("EST PEAK: 0.5 GB")
print("="*78)
print("R216: the CORRECT 2D Z2 gauge transfer matrix -- does its gap -> -ln tanh(b) ?")
print("="*78)
print()
print("  [T] plaquette (x) : chi_x = U_x U'_{x+1} V_x V_{x+1}  (cyclic)")
print("  [T] T(U,U') = sum_V exp( beta * sum_x chi_x )")
print("  [T] state = the L_x spatial links U ; so T is 2^Lx x 2^Lx")
print()

def Tmat(Lx,b):
    S=1<<Lx
    U=((np.arange(S)[:,None]>>np.arange(Lx)[None,:])&1).astype(np.int8)*2-1
    T=np.zeros((S,S))
    excl=np.array([1+b, 1-b])  # placeholder
    for a in range(S):
        for c in range(S):
            # chi_x = U[a,x] * U[c,x+1] * V[x] * V[x+1]
            base=U[a]*np.roll(U[c],-1)      # U_x * U'_{x+1}
            tot=0.0
            for v in range(S):
                V=((v>>np.arange(Lx))&1).astype(np.int8)*2-1
                chi=base*V*np.roll(V,-1)
                tot+=np.exp(b*chi.sum())
            T[a,c]=tot
    return (T+T.T)/2

print("  %-6s %-8s %-18s %-18s %-18s"%("Lx","states","gap m","-ln tanh(b)","m*Lx"))
for b in (1.0,):
    print("  --- beta = %.1f ---"%b)
    for Lx in (2,3,4,5,6,7,8):
        if time.time()-t0>190:
            print("  TIME GUARD at Lx=%d"%Lx); break
        T=Tmat(Lx,b)
        w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
        m=-np.log(w[1]/w[0])
        print("  %-6d %-8d %-18.8e %-18.8e %-18.6e"%(Lx,2**Lx,m,-np.log(np.tanh(b)),m*Lx))
print()
print("  exact infinite-volume value: -ln tanh(1) = %.10f"%(-np.log(np.tanh(1.0))))
print("  elapsed %.1fs"%(time.time()-t0))
