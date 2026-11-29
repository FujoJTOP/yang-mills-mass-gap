import numpy as np
print("EST PEAK: 0.02 GB")
print("=== does C(a,p) = (Pi_a - Pi_cont)/(a^2 sum p^4) have a FINITE limit as p->0? ===")
print()
print("  1-loop:  Pi(p) ~ p^2 (ln p^2 + c)   ;   Pi_a(p) ~ phat^2 (ln phat^2 + c)")
print("  phat^2 = p^2 + delta ,  delta = -(a^2/12) sum p^4")
print("  => Pi_a - Pi_cont ~ delta (ln p^2 + 1) + O(delta^2/p^2)")
print("  => C(a,p) ~ -(1/12)(ln p^2 + 1)  ->  -inf  as p -> 0")
print()
print("  === numerical check with the actual lattice/continuum log structures ===")
a=0.1
print("  a = %.2f ; take p along (1,1,1,1)*t"%(a))
def phat2(p): return (4/a**2)*np.sum(np.sin(a*p/2)**2)
def Pifree(p,cut):  # continuum: p^2*(ln(p^2/cut^2)+c0)
    return np.sum(p**2)*(np.log(np.sum(p**2)/cut**2))
print("  %-12s %-16s %-16s %-16s %-14s"%("t","p^2","delta","(Pi_a-Pi_cont)","C = ratio"))
for t in (1e-1,3e-2,1e-2,3e-3,1e-3):
    p=np.array([1.,1.,1.,1.])*t
    p2=np.sum(p**2); ph2=phat2(p); delta=ph2-p2
    S4=np.sum(p**4)
    # 1-loop difference of p^2 ln p^2 terms (same constant c)
    diff = ph2*np.log(ph2) - p2*np.log(p2)
    C = diff/(-(a**2/12)*S4)   # note the sign convention of c_art
    print("  %-12.0e %-16.6e %-16.4e %-16.6e %-14.6f"%(t,p2,delta,diff,C))
print()
print("  === the prediction C ~ -(1/12)ln(p^2) (+const) with the c_art sign convention ===")
print("  our C here is  diff / ( -(a^2/12) S4 ) , with diff = delta*(ln p^2 + 1) + ...")
print("  delta = -(a^2/12)S4  =>  C ~ ( -(a^2/12)S4 (ln p^2+1) ) / ( -(a^2/12)S4 ) = ln(p^2)+1")
print("  => C DIVERGES like ln(p^2)   (not 1/12)")
for t in (1e-2,1e-3,1e-4):
    p2=4*t*t
    print("   t=%-8.0e : ln(p^2)+1 = %.6f"%(t,np.log(p2)+1))
print()
print("  VERDICT: C(a,p) -> -inf as p->0 ;  fork3's 'C(a,0)=1/12' dropped the log.")
