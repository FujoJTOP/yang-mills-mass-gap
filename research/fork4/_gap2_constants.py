import numpy as np
print("EST PEAK: 0.01 GB")
N=2
b0 = 11*N/(3*(4*np.pi)**2)
print("SU(2): b0 = %.10f   8b0 = %.10f   1/(8b0) = %.10f"%(b0,8*b0,1/(8*b0)))
print()
print("dichotomy: m_lattice ~ const * a^s * beta^p  =>  m_phys = m_lattice/a ~ a^(s-1) beta^p")
for s in (0.5,1.0,1.5):
    if s<1: v="0 (gapless)"
    elif s>1: v="INFINITY (trivial)"
    else: v="finite nonzero (CLAY)"
    print("  s = %.1f  ->  m_phys  %s"%(s,v))
print()
print("power-law lower bound is FATAL: m_lattice >= c*beta^-p")
c=1.0
for beta in (2,4,6,8,10):
    a=np.exp(-beta/(8*b0))
    print("  beta=%-3d a=%.3e  m=beta^-1=%.3e  m_phys=m/a=%.3e"%(beta,a,beta**-1.0,(beta**-1.0)/a))
print()
print("exponential-rate matching: c_m vs c_req = 1/(8b0) = %.4f"%(1/(8*b0)))
for cm in (1.0,2.0,1/(8*b0),3.5,4.0):
    d=cm-1/(8*b0)
    v = "-> 0 (gapless)" if d<-1e-9 else ("> infinity (TRIVIAL)" if d>1e-9 else "finite (CLAY)")
    print("  c_m=%.4f  c_m-c_req=%+.4f  ->  %s"%(cm,d,v))
