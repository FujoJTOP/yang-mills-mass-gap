import numpy as np
print("EST PEAK: 0.02 GB")
rng=np.random.default_rng(3)
def rq():
    q=rng.normal(size=4); return q/np.linalg.norm(q)
def c(a,b):
    # half trace of a^{-1} b for SU(2) represented by unit quaternions: <a,b>
    return float(np.dot(a,b))
def inv(a): return np.array([a[0],-a[1],-a[2],-a[3]])
best=-9
for _ in range(400000):
    g,h,gpp,hpp=rq(),rq(),rq(),rq()
    val=c(g,gpp)+c(h,hpp)-c(g,hpp)-c(h,gpp)
    if val>best: best=val
print("=== single link: Delta_1 = sup [c(g,g'')+c(h,h'')-c(g,h'')-c(h,g'')]  (c = half-trace) ===")
print("  numerical sup over 4e5 random SU(2) quadruples = %.6f"%best)
print("  theoretical max = 4  (take g=g'', h=h'', c(g,h)=-1)  -> Delta_1 = 4*beta_t")
print()
print("=== product over N links: Delta(K) = N * Delta_1  (log-diameter adds) ===")
print("  => rho(T) <= tanh(Delta/4) = tanh(beta_t * N)   with N = 4 L^4 links")
print()
b0=11*2/(3*(4*np.pi)**2); creq=1/(8*b0)
print("=== is the resulting bound in the FATAL zone?  m >= 1-tanh(beta N) ~ 2 exp(-2 beta N) ===")
print("  exponent of the lower bound: 2N   vs   c_req = %.6f" % creq)
print("  %-6s %-8s %-14s %s"%("L","N=4L^4","2N","2N > c_req ? (fatal)"))
for L in (1,2,4,8):
    N=4*L**4
    print("  %-6d %-8d %-14d %s"%(L,N,2*N,2*N>creq))
print()
print("  => for EVERY L>=1, 2N >= 8 > c_req  =>  m >= e^{-(2N) beta} is SUPER-exponentially small")
print("     in beta => m/a -> 0  =>  the bound says GAPLESS (too weak), i.e. useless.")
print()
print("=== volume independence check of the TARGET form (I3f) ===")
print("  (I3f): m_lattice/sqrt(sigma_lattice) -> C' in (0,inf)  -- defined in the infinite-volume then a->0 order")
print("  => the TARGET is volume-independent; ALL seven route-class bounds carry N (or L) explicitly.")
