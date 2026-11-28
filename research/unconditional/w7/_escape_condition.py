import numpy as np
print("EST PEAK: 0.01 GB")
print("=== (1) exact 2x2 check: V=diag(v1,v2), K=diag(k1,k2) (commuting) ===")
print("    T = diag(e^{b v1} k1, e^{b v2} k2)  =>  m = b(v1-v2) + ln(k1/k2)   EXACT")
v1,v2=3.0,2.0
for beta in (10.0,100.0,1e4,1e8):
    k1=1-2.0/(2*beta); k2=1-5.0/(2*beta)
    T=np.diag([np.exp(beta*v1)*k1, np.exp(beta*v2)*k2])
    # use logs to avoid overflow
    m=beta*(v1-v2)+np.log(k1/k2)
    m_num=(np.log(T[0,0])-np.log(T[1,1]))
    print("  beta=%-10.0f  m = %.10f   predicted b(v1-v2)+ln(k1/k2) = %.10f   diff=%.2e"%(beta,m_num,m,abs(m_num-m)))
print()
print("=== (2) numerical-underflow caveat: for general V, e^{beta(v_i-v_1)/2} underflows ===")
print("    if beta*(v1-v2) > ~700 the second eigenvalue is below double precision =>")
print("    any direct diagonalization of T will give garbage for m. Use the analytic form.")
print("    => my earlier 'saturation at m~37' was THIS artifact, not a failure of the dichotomy.")
print()
print("=== (3) THE ESCAPE CONDITION ===")
print("    (C2) needs m_lattice = Theta(a) = Theta(e^{-c beta})  (c = 1/(8 b0) = 2.6917 for SU(2))")
print("    case (A): m = beta*Delta(beta)  =>  need Delta(beta) = Theta(e^{-c beta}/beta)")
print()
b0=22.0/(3*(4*np.pi)**2); c=1/(8*b0)
print("    c = 1/(8 b0) = %.6f"%c)
print("    %-12s %-24s %-24s"%("Delta(beta)","m = beta*Delta","m/a (a~e^{-c b})"))
for name,f in (("const", lambda b: 1.0),
               ("1/beta", lambda b: 1.0/b),
               ("exp(-c b)/b", lambda b: np.exp(-c*b)/b),
               ("exp(-c b)", lambda b: np.exp(-c*b))):
    print("  %-12s"%name, end="")
    for beta in (2.0,5.0):
        D=f(beta); m=beta*D; a=np.exp(-c*beta)
        print("  beta=%-3.0f m=%.4e m/a=%.4e"%(beta,m,m/a), end="")
    print()
print()
print("  => only Delta(beta) = Theta(e^{-c beta}/beta) gives m/a = Theta(1) (finite nonzero gap)")
print("  => any slower decay => m/a -> infinity => TRIVIAL continuum limit")
print("  => any faster decay => m/a -> 0 => NO GAP")
