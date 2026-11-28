import numpy as np
print("EST PEAK: 0.02 GB")
print("="*78)
print("R58: 7th equivalent form -- (I3f) via Fredholm zeros + Jensen")
print("  D(z)=det(1-zT), zeros at z_k=1/lambda_k ; z_1=1 ; m = ln z_2")
print("  Dhat(z) := sum_{k>=2} 1/(1-z*lam_k) = D(z) - 1/(1-z) ; converges for |z| < 1/lam2 = e^m")
print("  Dtilde(z) := Dhat(z)/z ; zeros of Dtilde in |z|<r  <->  lam_k < 1/r")
print("="*78)
rng=np.random.default_rng(5)
def build(rho,n=40):
    ev=np.empty(n); ev[0]=1.0; ev[1]=rho; ev[2:]=rng.uniform(0,rho*0.999,n-2)
    return np.sort(ev)[::-1]
for rho in (0.9,0.5,0.1):
    ev=build(rho)
    # Dtilde(z) = (1/z) * sum_{k>=2} [ 1/(1-z lam_k) - 1 ]  ... careful
    # D(z) = sum_k 1/(1-z lam_k)  (formal); D(0)=n
    # Dhat = D - 1/(1-z) = sum_{k>=2} 1/(1-z lam_k)
    # Dtilde = Dhat/z ; zeros of Dtilde: poles of Dhat at z=1/lam_k, k>=2  (Dhat has no zeros generically)
    # so "no zeros" is the wrong criterion -- Dhat has POLES, not zeros.
    r=1.0/rho
    print("  rho=%-5.2f  m=%.6f  1/lam2=%.4f  (poles of Dhat at %.4f)"%(rho,-np.log(rho),r,r))
print()
print("  === CORRECTION (this is the point) ===")
print("  Dhat has POLES at z=1/lam_k, not zeros. Jensen bounds ZEROS, not poles.")
print("  => the Jensen route must be applied to 1/Dhat (whose zeros are Dhat's poles),")
print("     i.e. to the INVERSE Fredholm determinant.  Then:")
print("       m >= eps  <=>  1/Dhat has no zeros in |z| < e^eps")
print("  that is a legitimate restatement, but 1/Dhat is the INVERSE of a partition function;")
print("  bounding its mean log is at least as hard as the original problem.")
print()
print("  => the Fredholm/Jensen picture is a REFORMULATION (7th equivalent form),")
print("     NOT a route: it moves the difficulty into a complex-fugacity free energy.")
