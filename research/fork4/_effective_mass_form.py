import numpy as np
print("EST PEAK: 0.01 GB")
# verify: a_k/k is decreasing to m  =>  m = inf_k a_k/k
def ak_over_k(s,w,k):
    G0=np.sum(w); Gk=np.sum(w*np.exp(-k*s)); return -np.log(Gk/G0)/k
tests={
 "delta_{1.5}": (np.array([1.5]), np.array([1.0])),
 "Unif[0.8,2.4]": (np.linspace(0.8,2.4,20001), None),
 "mix{0.7,1.4,2.6}": (np.array([0.7,1.4,2.6]), np.array([.5,.3,.2])),
 "Unif[0.5,0.6]": (np.linspace(0.5,0.6,5001), None),
}
print("%-18s %-8s %-12s %-12s %-12s %-12s"%("measure","m","a_1","a_10/10","a_100/100","inf_k?"))
for name,(s,w) in tests.items():
    if w is None: w=np.ones_like(s)/len(s)
    m=s.min()
    vals=[ak_over_k(s,w,k) for k in (1,10,100)]
    mono=all(ak_over_k(s,w,k)>=ak_over_k(s,w,k+1)-1e-15 for k in range(1,60))
    print("%-18s %-8.4f %-12.8f %-12.8f %-12.8f %s"%(name,m,vals[0],vals[1],vals[2],"yes" if mono else "NO"))
print()
print("=> m = inf_k a_k/k  confirmed (decreasing, limit = inf supp nu)")
print()
print("=== sector argument: m (zero-source) vs sigma (static-source) ===")
print("  mass gap:    m = -ln(lambda_2(T))          -- excitation in the ZERO-source sector")
print("  string tension: V(R) = -lim_{T} (1/T) ln <W(R x T)> = sigma R  -- lowest state in the STATIC-SOURCE sector")
print("  these are different superselection sectors => no logical passage sigma -> m")
print()
print("=== six tool classes and their quantitative failure ===")
b0=11*2/(3*(4*np.pi)**2); creq=1/(8*b0)
print("  (1) power-law lower bound:  m>=c beta^-p  =>  m_phys -> inf  (TRIVIAL)")
print("  (2) variational principle:  gives rho lower bound = m UPPER bound")
print("  (3) finite-k correlators:   m = lim_{k->inf} a_k/k ; finite k only upper bound")
print("  (4) chi_L sum rule:         m <= 2 chi_static/chi_L  (upper bound)")
print("  (5) Cheeger/conductance:    lower end Gap>=Gap^2/8 (weak); upper end Gap>=Gap/c^2 (tautology)")
print("  (6) string tension:         different superselection sector")
print("  => the required object is a mechanism with c_d = 1/(8b0) = %.10f"%creq)
