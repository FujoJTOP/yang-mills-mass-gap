import numpy as np
print("EST PEAK: 0.02 GB")
print("="*78)
print("R88 (33rd line): variational principle vs the DUAL operator inequality")
print("="*78)
print()
print("  m = inf_{psi perp Omega, ||psi||=1} <psi|H|psi>     (linear variational)")
print("  => RESTRICTING the set gives inf_S >= m  => UPPER bounds on m.  Wrong direction.")
print("  => the variational principle cannot be relaxed to get a lower bound.")
print()
print("  DUAL form:  lambda_2 = ||T|_{Omega^perp}||  (operator norm)")
print("             m = -ln lambda_2")
print("  =>  m >= eps  <=>  ||T|_{Omega^perp}|| <= e^{-eps}  <=>  T|_{Omega^perp} <= e^{-eps} I")
print()
rng=np.random.default_rng(13)
# toy: positive matrix with lam1=1, check the operator inequality
n=12
ev=np.sort(rng.uniform(0,1,n))[::-1]; ev[0]=1.0
Q,_=np.linalg.qr(rng.normal(size=(n,n)))
T=Q@np.diag(ev)@Q.T
Om=Q[:,0]                                  # Perron vector
P=np.eye(n)-np.outer(Om,Om)                # projector onto Omega^perp
Tperp=P@T@P
lam2=np.linalg.norm(Tperp,2)
print("  toy: lam_1=1, lam_2 = %.8f ;  ||T|_{Omega^perp}|| = %.8f  (equal? %s)"%(ev[1],lam2,abs(lam2-ev[1])<1e-10))
print()
print("  operator inequality test:  c I - T|_{Omega^perp} >= 0  <=>  c >= lam_2")
for c in (ev[1]*0.99, ev[1]*1.01):
    M=c*P-Tperp
    evals=np.linalg.eigvalsh(M)
    print("   c=%.6f : min eig of (cI-T_perp) = %+.3e   PSD? %s"%(c,evals.min(),evals.min()>-1e-10))
print()
print("=== why this is NOT in the excluded 11 classes ===")
print("  an operator inequality  T <= c I  is proved STRUCTURALLY, not by testing vectors.")
print("  the standard structural tool:  cI - T = sum_j A_j^* A_j   (sum-of-squares / SOS),")
print("  or complete positivity of the map, or a conditional-expectation decomposition.")
print("  none of {perturbative, pointwise, linear-functional, spectral-evaluation, axiomatic,")
print("           blocking, topological, duality, combinatorial, ergodic, information} is that.")
print()
print("  CAVEAT (honest): for an ARBITRARY PSD matrix an SOS decomposition is trivial.")
print("  the content is a STRUCTURED (e.g. local / gauge-covariant) SOS.")
print("  => next line must ask: can cI - T be written as a sum of LOCAL positive terms ?")
