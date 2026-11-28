import numpy as np
print("EST PEAK: 0.02 GB")
rng=np.random.default_rng(5); n=60
def make_T(rho):
    ev=np.empty(n); ev[0]=1.0; ev[1]=rho; ev[2:]=rng.uniform(0,rho*0.999,n-2)
    Q,_=np.linalg.qr(rng.normal(size=(n,n))); T=Q@np.diag(ev)@Q.T; return 0.5*(T+T.T)

print("=== FIXED: use VACUUM EXPECTATION <Om|A T^k B|Om>, not trace ===")
print("  A = |v2><Om| + |Om><v2|  (Hermitian, <Om|A|Om> = 0)")
print("%-10s %-14s %-18s %-18s %s"%("rho","rho^8","|<A T^8 B>_c|","bound","ratio"))
ok=True
for rho in (0.9,0.5,0.1,0.01,1e-3,1e-6):
    T=make_T(rho); w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    Om=V[:,0]; v2=V[:,1]
    O=np.outer(Om,v2)+np.outer(v2,Om)
    A=O/np.linalg.norm(O,2); B=A
    Tk=np.linalg.matrix_power(T,8)
    cA=Om@A@Om; cB=Om@B@Om
    cr=abs(Om@(A@Tk@B)@Om - cA*cB)
    bd=rho**8
    r=cr/bd if bd>0 else np.nan
    print("%-10.0e %-14.6e %-18.6e %-18.6e %.4f"%(rho,bd,cr,bd,r))
    if not (0.5<r<2.0): ok=False
print("  => ratio ~ 1 for EVERY rho :", "SHARP" if ok else "not sharp")
print()
print("=== trivial limit (unchanged, correct) ===")
print("%-10s %-22s %s"%("rho","||T - |Om><Om|||_F","rank(T)"))
for rho in (1e-3,1e-6,1e-9,1e-12):
    T=make_T(rho); w,V=np.linalg.eigh(T); Om=V[:,np.argmax(w)]
    print("%-10.0e %-22.6e %d"%(rho,np.linalg.norm(T-np.outer(Om,Om)),int(np.sum(w>1e-10))))
print()
print("=== L4 refined trichotomy (in rho language) ===")
print("  1-rho = o(a)        -> rho -> 1  -> GAPLESS")
print("  1-rho ~ C a         -> CLAY")
print("  rho -> 0            -> T -> |Om><Om| rank one -> FULL FACTORIZATION -> TRIVIAL")
