import numpy as np
print("EST PEAK: 0.03 GB")
print("="*78)
print("R92: applying the F1-F6 filter BEFORE computing. 8 candidates, then a structural check.")
print("="*78)
print()
print("=== candidate batch (each judged BEFORE any computation) ===")
cands=[
 ("(g) Collatz-Wielandt minimax", "lambda_2 = min_psi max_x (T psi)(x)/psi(x)", "F1: min over psi needs ALL psi"),
 ("(h) Wielandt deflation", "T' = T - lambda_2 |phi><phi| ...", "F1 + F6"),
 ("(i) Gauge-fixing + FP determinant", "T_phys = T * delta(gauge)", "F3: norm still volume-exponential"),
 ("(j) Bounding P_2 - P_1 by <P> - P_1", "intensive, thermodynamic", "no such inequality: P_2 >> <P> ~ P_1"),
 ("(k) Product-kernel norm factorization", "||prod k_l|| = prod ||k_l||", "F3: e^{O(N)} (but see structural note)"),
 ("(l) Collatz-Wielandt on the normalized kernel", "T already has lambda_1=1", "F1: still min over psi"),
 ("(m) Transfer-matrix determinant ratio", "lambda_2 from det ratios", "F6: coefficients = spectrum (R60)"),
 ("(n) Localization / mobility edge", "spectral edge from disorder", "F1: needs the spectrum"),
]
for name,content,why in cands:
    print("  %-42s" % name)
    print("      content: %s" % content)
    print("      FAILS  : %s" % why)
print()
print("=== structural check: is lambda_2 INTENSIVE ? (1D toy, size N) ===")
print("  T = transfer matrix of a 1D Ising chain, periodic.  lambda_1 = 1 after normalization.")
def lam2(N,K):
    # transfer matrix of 1D Ising: T = [[e^K,e^-K],[e^-K,e^K]], N sites => eigenvalues 2^N cosh^N, 2^N sinh^N
    l1=(2*np.cosh(K))**N; l2=(2*np.sinh(K))**N
    return l2/l1
for K in (0.5,1.0):
    print("  K=%.1f :"%K, "  ".join("N=%d: lam2=%.6f"%(N,lam2(N,K)) for N in (4,8,16)))
print()
print("  => lam2 = (tanh K)^N  =>  m = -ln lam2 = N * (-ln tanh K)  =>  m is EXTENSIVE, not intensive!")
print("  !!! the 1D toy has an extensive gap in lattice units (it is a 1D system: gap is O(1) per site)")
print("  => the 4D case cannot be tested by this toy; in 4D m is INTENSIVE by construction.")
print()
print("=== so the structural question is: can an INTENSIVE upper bound on lambda_2 be proved")
print("    without F1/F2/F3/F5/F6 ?  the four known intensive-bound mechanisms are:")
print("      (a) Doeblin/Harris coupling  -> volume-exponential (F3)")
print("      (b) cluster expansion        -> beta < beta_0 only (F5)")
print("      (c) exact solvability        -> not available in 4D")
print("      (d) operator inequality+SoS  -> parent Hamiltonian, circular (F6)")
print("  => NO known mechanism passes all six.")
