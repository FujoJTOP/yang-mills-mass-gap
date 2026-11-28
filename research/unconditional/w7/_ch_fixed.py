import numpy as np
print("EST PEAK: 0.05 GB")
def A_build(t):
    A=np.zeros((8,8))
    for nu in range(4):
        for k in range(2): A[2*nu+k,2*nu+k]= (1.0-t[nu]**2)/8.0
    for mu in range(4):
        for nu in range(mu+1,4):
            for k in range(2):
                A[2*mu+k,2*nu+k]= -t[mu]*t[nu]/8.0
                A[2*nu+k,2*mu+k]= -t[mu]*t[nu]/8.0
    return A
def ch_direct(t,d):
    s=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            v=t[mu]*d[nu]-t[nu]*d[mu]; s+=v@v
    return s/8.0
rng=np.random.default_rng(1)
print("=== verify A reproduces c_h on random d (uniform t) ===")
t=np.ones(4)/2.0
A=A_build(t)
bad=0.0
for _ in range(200):
    d=rng.normal(size=(4,2))
    bad=max(bad,abs(ch_direct(t,d)-d.reshape(-1)@A@d.reshape(-1)))
print("  max|direct - matrix| = %.3e"%bad)
print()
print("=== spectrum of c_h,  uniform t ===")
ev=np.sort(np.linalg.eigvalsh(A))
print("  eigenvalues:",np.round(ev,12))
print("  => {0 (x2), 1/8=%.10f (x6)}"%0.125)
print()
print("=== gauge zero modes: d_mu = t_mu w ===")
for w in (np.array([1.,0]),np.array([0.,1]),np.array([0.6,0.8])):
    d=np.outer(t,w)
    print("  w=%s : c_h = %.3e"%(np.round(w,2),ch_direct(t,d)))
print()
print("=== energy E(theta)=A for ||A||=1 : no, test V-preserving normalization ===")
print("=== prediction: omega = sqrt(8*beta_s*c_h/beta_t) = sqrt(8*(1/8)*beta_s/beta_t) = sqrt(beta_s/beta_t) ===")
data={4:0.2968092963,6:0.2357626157,8:0.6623630878,12:2.3240779625}
print("%-8s %-16s %-16s %-10s"%("beta_s","omega=sqrt(bs/2)","m_data","ratio"))
for bs in sorted(data):
    om=np.sqrt(bs/2.0)
    print("%-8.1f %-16.8f %-16.8f %-10.4f"%(bs,om,data[bs],data[bs]/om))
print()
print("=== also: does 7/64 come from anywhere?  7/64=%.6f vs 1/8=%.6f ==="%(7/64,1/8))
print("  (the round-357 value 7/64 came from the BUGGY matrix -> corrected to 1/8)")
