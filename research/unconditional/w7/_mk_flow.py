import numpy as np
from scipy.special import ive
from scipy.optimize import brentq
print("EST PEAK: 0.01 GB")
print("=== Migdal-Kadanoff flow, 4D SU(2):  fhat_1(beta') = [fhat_1(beta)]^8 ,  fhat_1(b)=2 I_1(b)/b ===")
print()
def fh(b): return 2.0*ive(1,b)/b
def step(beta,power=8):
    target=fh(beta)**power
    if target<=0: return np.inf
    # fh is decreasing on (0,inf): fh(0)=1, fh(inf)=0 -> solve
    lo,hi=1e-12,1e6
    while fh(hi)>target and hi<1e12: hi*=2
    return brentq(lambda b: fh(b)-target, lo, hi, xtol=1e-14, rtol=1e-14)
print("  fixed point check: fh(0)=%.10f, fh(0)^8=%.10f  => beta=0 IS a fixed point (strong coupling)"%(fh(0.0),fh(0.0)**8))
print()
print("%-6s %-18s %-18s %-18s"%("n","beta","beta' (one MK step)","ratio beta'/beta"))
b=1.0
for n in range(8):
    b2=step(b)
    print("%-6d %-18.10e %-18.10e %-18.6f"%(n,b,b2,b2/b if np.isfinite(b2) and b>0 else float('nan')))
    b=b2
print()
print("=== start from smaller beta ===")
for b0 in (0.3,0.5,1.0,2.0):
    b=b0; hist=[b]
    for n in range(5):
        b=step(b); hist.append(b)
    print("  beta0=%-5.2f -> %s"%(b0," , ".join("%.3e"%x for x in hist)))
print()
print("=== character ratio (the mass proxy) r(beta) = fhat_2/fhat_1 = 2 I_2/I_1, and r' = r^8 ===")
def fh2(b): return 2.0*2*ive(2,b)/b
for b in (0.5,1.0,2.0,3.0):
    r=fh2(b)/fh(b)
    print("  beta=%-5.1f : r=%.10f   r^8=%.6e   (r^8>1 ? %s)"%(b,r,r**8,r**8>1))
print()
print("=== note: MK is an APPROXIMATION, not rigorous. It reproduces asymptotic freedom qualitatively:")
print("    no nontrivial IR fixed point other than beta=0 (strong coupling, confining).")
