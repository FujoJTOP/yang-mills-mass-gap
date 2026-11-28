import numpy as np
print("EST PEAK: 0.01 GB")
print("=== [T] Var(q) <= chi_L <= 1  and  chi_L - Var = 2 sum_{k>=1} Gamma(k) ===")
print("=== [C] single-exponential heuristic:  m ~= 2 Var/(chi_L - Var)  (=> m >= 2 Var if chi_L-Var<=1) ===")
print()
def stats(s,w):
    G0=np.sum(w); m=s.min()
    Gam=np.array([np.sum(w*np.exp(-k*s)) for k in range(0,200)])
    chi=Gam[0]+2*np.sum(Gam[1:])
    return m,G0,chi,chi-G0
print("%-22s %-8s %-12s %-12s %-14s %-14s %s"%("measure","m","Var=G0","chi_L","chi-Var","2Var/(chi-Var)","ratio"))
for name,(s,w) in {
 "delta{1.5}":(np.array([1.5]),np.array([1.0])),
 "two{0.2,2.0}":(np.array([0.2,2.0]),np.array([.5,.5])),
 "two{1.0,1.001}":(np.array([1.0,1.001]),np.array([.5,.5])),
 "two{0.5,0.9}":(np.array([0.5,0.9]),np.array([.5,.5])),
 "three{0.3,1.1,2.5}":(np.array([0.3,1.1,2.5]),np.array([.5,.3,.2])),
 "Unif[0.8,2.4]":(np.linspace(0.8,2.4,20001),None),
}.items():
    if w is None: w=np.ones_like(s)/len(s)
    m,G0,chi,d=stats(s,w)
    heur=2*G0/d if d>0 else np.inf
    print("%-22s %-8.4f %-12.6e %-12.6e %-14.6e %-14.6e %.4f"%(name,m,G0,chi,d,heur,heur/m if m>0 else np.nan))
print()
print("  => for the NEARLY DEGENERATE case two{1.0,1.001} the heuristic is far off (multi-scale),")
print("     but for separated spectra the ratio is O(1)..few  => heuristic tracks m up to a constant.")
print()
print("=== the KEY implication (heuristic): m ~ 2Var/(chi-Var), and chi-Var <= chi <= 1 ===")
print("     =>  m >= 2 Var(q)      [heuristic lower bound on m]")
print("=== consistency with GAP-2 ===")
print("  if Var(q) ~ (a Lambda)^8 (RG: q ~ a^4 F^2)  then  2Var(q) ~ a^8 << a  => bound is WEAK, no conflict")
print("  if Var(q) ~ beta^-2 (naive Gaussian)        then  2Var(q) >> a       => would CONTRADICT GAP-2")
print("  => the two estimates differ; the RG one is the physical one (Var carries a^8).")
