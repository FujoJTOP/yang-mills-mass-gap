import numpy as np
print("EST PEAK: 0.05 GB")
def Qf(a):
    s=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            c=np.cross(a[mu],a[nu]); s+=c@c
    return s/8.0
n=np.array([0.,0.,1.]); t=np.array([1.0,2.0,0.5,1.5]); t=t/np.linalg.norm(t)
rng=np.random.default_rng(2)
d=rng.normal(size=(4,3)); d-=np.outer(d@n,n)          # transverse displacements
print("=== Q on the flat manifold (th_mu = t_mu n) is exactly 0 ===")
print("  Q(t) = %.3e"%Qf(np.outer(t,n)))
print()
print("=== Q(t + eps*d) : quadratic or quartic in eps ? ===")
print("%-10s %-18s %-18s %-14s"%("eps","Q","Q/eps^2","Q/eps^4"))
for eps in (0.3,0.1,0.03,0.01,0.003):
    th=np.outer(t,n)+eps*d
    q=Qf(th)
    print("%-10.4f %-18.10e %-18.10e %-14.6e"%(eps,q,q/eps**2,q/eps**4))
print()
print("=== the analytic prediction:  Q ~ (1/8) sum_{mu<nu} |t_mu d_nu - t_nu d_mu|^2  (quadratic) ===")
def Qquad(t,d):
    s=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            v=t[mu]*d[nu]-t[nu]*d[mu]; s+=v@v
    return s/8.0
for eps in (0.1,0.01,0.001):
    th=np.outer(t,n)+eps*d
    print("  eps=%-8.4f  Q=%-16.10e  eps^2*Qquad=%-16.10e  ratio=%.10f"%(eps,Qf(th),eps**2*Qquad(t,d),Qf(th)/(eps**2*Qquad(t,d))))
print()
print("=== scaling implication ===")
print("  harmonic well (Q ~ eps^2) with kinetic (2/beta_t)/eps^2")
print("  => minimize beta_s*c*u + (2/beta_t)/(4u) over u=<eps^2>")
print("  => u* = sqrt( (2/beta_t)/(4 beta_s c) ),  E* = 2 sqrt( beta_s c * 2/(4 beta_t) ) = sqrt(2 beta_s c/beta_t)")
print("  => m_lattice ~ (beta_s/beta_t)^(1/2)   [NOT beta_s^(1/3)]")
