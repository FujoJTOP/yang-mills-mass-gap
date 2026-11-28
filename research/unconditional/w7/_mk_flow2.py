import numpy as np
from scipy.special import ive
from scipy.optimize import brentq
print("EST PEAK: 0.01 GB")
def fh(b):
    if b<1e-12: return 1.0            # 2 I1(b)/b -> 1 as b->0
    return 2.0*ive(1,b)/b
def step(beta,power=8):
    target=fh(beta)**power
    if not np.isfinite(target) or target<=0: return np.inf
    # fh decreasing on (0,inf); bracket
    lo=1e-10
    hi=max(1.0,2*beta)
    for _ in range(200):
        if fh(hi)<=target: break
        hi*=2.0
        if hi>1e12: return np.inf
    return brentq(lambda b: fh(b)-target, lo, hi, xtol=1e-15, rtol=1e-15, maxiter=300)
print("=== MK flow in 4D SU(2): fhat_1(beta') = [fhat_1(beta)]^8,  fhat_1(b)=2 I_1(b)/b ===")
print("  fhat_1(0)=%.10f (fixed point beta=0: fhat_1(0)^8=1=fhat_1(0))"%(fh(0.0)))
print()
print("%-4s %-18s %-18s %-16s"%("n","beta","beta'","beta'/beta"))
for b0 in (0.5,1.0,2.0):
    b=b0
    print("--- start beta=%.3f ---"%b0)
    for n in range(5):
        b2=step(b)
        r=(b2/b) if np.isfinite(b2) and b>0 else float('nan')
        print("%-4d %-18.10e %-18.10e %-16.4f"%(n,b,b2,r))
        b=b2
        if not np.isfinite(b): break
    print()
print("=== the recursion is beta' ~ C * beta^8 (from I1(b) ~ e^b/sqrt(2 pi b) at large b) ===")
print("    => SUPER-EXPONENTIAL flow to beta=infinity: no nontrivial IR fixed point")
print("    => asymptotic freedom qualitatively reproduced by MK")
print()
print("=== check the asymptotic exponent: log(beta')/log(beta) should -> 8 ===")
for b in (10.0,100.0,1e3):
    try:
        b2=step(b); print("    beta=%-10.1f  beta'=%.6e  log-ratio=%.4f"%(b,b2,np.log(b2)/np.log(b)))
    except Exception as e: print("    beta=%.1f : %s"%(b,e))
print()
print("=== character ratio r = fhat_2/fhat_1 = 2 I_2/I_1 (mass proxy), and r' = r^8 under MK ===")
def fh2(b):
    if b<1e-12: return 0.0
    return 2.0*2*ive(2,b)/b
for b in (0.5,1.0,2.0,3.0,5.0):
    r=fh2(b)/fh(b)
    print("  beta=%-5.1f : r=%.10f   r^8=%.6e"%(b,r,r**8))
print()
print("=== CONCLUSION: MK gives beta' ~ beta^8 => trivial IR fixed point (asymptotic freedom).")
print("    BUT MK is an APPROXIMATION (not rigorous). It does NOT prove (C2).")
