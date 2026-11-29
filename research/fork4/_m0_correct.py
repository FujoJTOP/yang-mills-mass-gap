import numpy as np
print("EST PEAK: 0.3 GB")
print("="*78)
print("R175: is M0 correct after all ?  U(1) in 4D has 3 transverse + 1 longitudinal")
print("="*78)
print()
print("  prediction: for each momentum p, spec(M0) = { phat^2 (x3) , phat^2/xi (x1) }")
print("  with xi=1 that is { phat^2 (x4) }, so max eig = max phat^2 -- NOT 2*max phat^2.")
print("  R174 predicted 2 transverse, which was WRONG for U(1) in 4D.")
print()
def lib(L):
    N=L**4
    def xi(x):
        c=[]
        for _ in range(4): c.append(x%L); x//=L
        return c
    def idx_of(c):
        v=0
        for m in range(3,-1,-1): v=v*L+c[m]
        return v
    def shift(x,mu):
        c=xi(x); c[mu]=(c[mu]+1)%L
        return idx_of(c)
    return N,xi,idx_of,shift
def build_M0(L,gf):
    N,xi,idx_of,shift=lib(L); D=4*N
    M=np.zeros((D,D))
    for x in range(N):
        for mu in range(4):
            for nu in range(mu+1,4):
                t=[(mu*N+x,1.0),(nu*N+shift(x,mu),1.0),(mu*N+shift(x,nu),-1.0),(nu*N+x,-1.0)]
                for (p,sp) in t:
                    for (q,sq) in t: M[p,q]+=sp*sq
    for x in range(N):
        c=xi(x); t=[]
        for mu in range(4):
            cm=list(c); cm[mu]=(cm[mu]-1)%L
            t.append((mu*N+x,1.0)); t.append((mu*N+idx_of(cm),-1.0))
        for (p,sp) in t:
            for (q,sq) in t: M[p,q]+=gf*sp*sq
    return M,N
def phat2_list(L):
    out=[]
    for n0 in range(L):
        for n1 in range(L):
            for n2 in range(L):
                for n3 in range(L):
                    ps=[2*np.pi*n/L for n in (n0,n1,n2,n3)]
                    out.append(4*sum(np.sin(p/2)**2 for p in ps))
    return np.array(sorted(out))
for gf in (1.0, 2.0):
    print("  === xi = 1/%.1f  (gf=1/xi=%.1f) ==="%(gf,gf))
    for L in (2,3):
        M,N=build_M0(L,gf)
        w=np.sort(np.linalg.eigvalsh(M))
        ph=phat2_list(L)
        pred=np.sort(np.concatenate([ph*3, ph/gf*1.0]) if gf!=0 else ph*4)
        pred=np.sort(np.concatenate([ph,ph,ph,ph/gf]))
        err=np.max(np.abs(w-pred))
        print("    L=%d : max|eig - pred| = %.3e   (eig max %.4f, pred max %.4f)"%(L,err,w.max(),pred.max()))
print()
print("  => if err ~ 1e-14 for both xi, M0 is CORRECT and R174's diagnosis was wrong.")
