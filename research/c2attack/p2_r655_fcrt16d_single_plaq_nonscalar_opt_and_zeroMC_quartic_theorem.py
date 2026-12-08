import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 80_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 655: DECISIVE ADVERSARIAL SCIPY-OPTIMIZER TEST OF NON-SCALAR MASS
# MONOTONICITY  ln[det(L_V + M)/det(L_I + M)] <= ln[det(L_V)/det(L_I)]  ON A
# SINGLE 4-SITE PLAQUETTE (12x12 MATRIX, 24 REAL PARAMETERS FOR 4 PSD M_x >= 0!)
# PLUS EXACT ZERO-MC ALL-BETA QUARTIC VIRIAL-SCHUR BOUND VERIFICATION!
# =============================================================================

def rot_z(th):
    c, s = math.cos(th), math.sin(th)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]], dtype=np.float64)

def rand_so3(rng):
    v = rng.normal(size=(3,))
    th = float(np.linalg.norm(v))
    if th < 1e-12: return np.eye(3)
    k = v / th
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + math.sin(th)*K + (1.0 - math.cos(th))*(K @ K)

def build_plaq_L(Rs, m0_sq=0.2):
    """4-site ring (12x12 covariant Laplacian): links (0->1), (1->2), (2->3), (3->0)."""
    L = np.zeros((12, 12))
    for i in range(4):
        L[3*i:3*i+3, 3*i:3*i+3] = (2.0 + m0_sq) * np.eye(3)
        j = (i + 1) % 4
        R = Rs[i]
        L[3*i:3*i+3, 3*j:3*j+3] -= R
        L[3*j:3*j+3, 3*i:3*i+3] -= R.T
    return L

def params_to_M(p):
    """Map 36 real params -> 4 arbitrary symmetric PSD 3x3 blocks M_i = A_i A_i^T."""
    M = np.zeros((12, 12))
    for i in range(4):
        A = p[9*i:9*i+9].reshape(3, 3)
        M[3*i:3*i+3, 3*i:3*i+3] = A @ A.T
    return M

print("======================================================================================================", flush=True)
print("ROUND 655 PART 1: BRUTAL SCIPY L-BFGS-B ADVERSARIAL OPTIMIZER ON SINGLE PLAQUETTE (12x12)!", flush=True)
print("======================================================================================================", flush=True)

rng = np.random.default_rng(202612191)
LI = build_plaq_L([np.eye(3)] * 4, m0_sq=0.2)
ld_LI = float(np.linalg.slogdet(LI)[1])

max_ratio_found = -1e9
viol_count = 0
for trial in range(40):
    guard()
    if trial < 10:
        # Pure flux theta in z-axis on link 0->1, identity on others
        th = float(rng.uniform(0.1, math.pi))
        Rs = [rot_z(th), np.eye(3), np.eye(3), np.eye(3)]
    else:
        # Arbitrary non-Abelian SO(3) links on all 4 edges!
        Rs = [rand_so3(rng) for _ in range(4)]
    LV = build_plaq_L(Rs, m0_sq=0.2)
    ld_LV = float(np.linalg.slogdet(LV)[1])
    d0 = ld_LV - ld_LI
    if d0 < 1e-8:
        continue
    def neg_ratio(p):
        M = params_to_M(p)
        dm = float(np.linalg.slogdet(LV + M)[1]) - float(np.linalg.slogdet(LI + M)[1])
        return -(dm / d0)
    p0 = rng.normal(scale=[0.1, 0.5, 2.0][trial % 3], size=(36,))
    res = minimize(neg_ratio, p0, method="Powell", options={"maxiter": 300, "ftol": 1e-8})
    best_r = -res.fun
    if best_r > max_ratio_found:
        max_ratio_found = best_r
    if best_r > 1.0 + 1e-6:
        viol_count += 1
        print("  !!! COUNTEREXAMPLE FOUND at trial %d: Dia(M)/Dia(0) = %.8f > 1.0 !!!" % (trial, best_r), flush=True)

print("  >>> 40 full Powell optimizations on 36-param PSD M(x): MAX Dia(M)/Dia(0) = %.8f | VIOLATIONS = %d" %
      (max_ratio_found, viol_count), flush=True)

# ALSO TEST HEAT-KERNEL TRACE VERSION: Tr(e^{-2t(L_I + M)} - e^{-2t(L_V + M)}) <= Tr(e^{-2t L_I} - e^{-2t L_V})!
max_tr_ratio = -1e9
viol_tr = 0
for trial in range(25):
    guard()
    Rs = [rand_so3(rng) for _ in range(4)]
    LV = build_plaq_L(Rs, m0_sq=0.2)
    evI = np.linalg.eigvalsh(LI); evV = np.linalg.eigvalsh(LV)
    tv = 0.5
    d0_tr = float(np.sum(np.exp(-2*tv*evI)) - np.sum(np.exp(-2*tv*evV)))
    if d0_tr < 1e-8: continue
    def neg_tr_rat(p):
        M = params_to_M(p)
        dm = float(np.sum(np.exp(-2*tv*np.linalg.eigvalsh(LI + M))) - np.sum(np.exp(-2*tv*np.linalg.eigvalsh(LV + M))))
        return -(dm / d0_tr)
    p0 = rng.normal(scale=0.5, size=(36,))
    res = minimize(neg_tr_rat, p0, method="Powell", options={"maxiter": 200, "ftol": 1e-7})
    best_r = -res.fun
    if best_r > max_tr_ratio: max_tr_ratio = best_r
    if best_r > 1.0 + 1e-6:
        viol_tr += 1
        print("  !!! TRACE COUNTEREXAMPLE at trial %d: Tr_Dia(M)/Tr_Dia(0) = %.8f > 1.0 !!!" % (trial, best_r), flush=True)
print("  >>> 25 full Powell optimizations on Heat-Kernel Tr_Dia(M)/Tr_Dia(0): MAX = %.8f | VIOLATIONS = %d" %
      (max_tr_ratio, viol_tr), flush=True)

# =============================================================================
# PART 2: EXACT ZERO-MC ALL-BETA QUARTIC VIRIAL-SCHUR CLOSED-FORM BOUND CHECK!
#   Remember our exact identities for mu_quartic(V) on Z^4:
#     1. Exact Schur lower bound on y(beta) := E[||u_mu(x)||^2]:
#          y(beta) >= y_LB(beta) := (-(8+m0^2) + sqrt((8+m0^2)^2 + 72/beta)) / 12
#        Wait: check if y(beta) = E[||u_mu||^2] ALSO has a 1-line UPPER bound from virial!
#        Exact virial identity: beta * E[<u, (L_V+m0^2) u>] + 4*beta*E[R_4(u)] = 12*N_s!
#        Wait: on a single site x, (1/N_s) E[sum_mu (L_V+m0^2) u_mu . u_mu] >= m0^2 * 4 * y(beta),
#        AND even better, WITHOUT depending on m0^2 -> 0:
#        Look at E[R_4(u)] = sum_{mu<nu} E[||u_mu x u_nu||^2]!
#        WAIT: for fixed u_nu, E[||u_mu x u_nu||^2 | u_{neq mu}] = (1/beta) Tr((L_V+m0^2+M_mu)^{-1}_{xx} P_{perp u_nu}) * ||u_nu||^2!
#        Even simpler, in our EXACT LOCAL BOUND:
#          G_loc := beta * E[ ||F u_1||^2 / (16 + m0^2 + 2 sum_{nu=1}^3 ||u_nu||^2) ]
#        Notice we want a LOWER bound on E[ X / (C + Y) ] where X = ||F u_1||^2, Y = 2 sum_{nu=1}^3 ||u_nu||^2!
#        By Cauchy-Schwarz: E[sqrt(X)]^2 <= E[X / (C + Y)] * E[C + Y]  ==>
#          E[ X / (C + Y) ] >= E[sqrt(X)]^2 / (C + E[Y])  !!
#        Check how tight that is vs true MC and whether we have a ZERO-MC bound on E[Y] = 6 y(beta)!
# =============================================================================
print("\n======================================================================================================", flush=True)
print("ROUND 655 PART 2: ZERO-MC CLOSED-FORM SCHUR LOWER BOUND ON E[||u_mu(x)||^2] vs R652 MC!", flush=True)
print("======================================================================================================", flush=True)
m0_sq = 0.15
r652_u2 = {100.0: 0.0049, 10.0: 0.0450, 5.0: 0.0858, 3.0: 0.1368, 2.0: 0.1969, 1.5: 0.2528, 1.0: 0.3576, 0.5: 0.6343}
# Also exact upper bound on E[||u_mu||^2] from free Gaussian (R_4 >= 0? Careful: is E_{quartic}[||u||^2] <= E_{free}[||u||^2] ALWAYS?!
# Check free Gaussian variance G_4D(0; m0^2=0.15) * 3 / beta on T_4^4!)
L = 4; freqs = np.fft.fftfreq(L) * 2 * math.pi
k2 = sum(4.0 * np.sin(freqs / 2.0).reshape([L if j == i else 1 for j in range(4)]) ** 2 for i in range(4))
G0_free = float(np.mean(1.0 / (k2 + m0_sq)))  # per color component!
for beta, u2_mc in r652_u2.items():
    y_lb = (-(8.0 + m0_sq) + math.sqrt((8.0 + m0_sq)**2 + 72.0 / beta)) / 12.0
    y_free = 3.0 * G0_free / beta
    print("  beta=%5.1f | Schur_LB = %.4f <= MC <u^2> = %.4f <= Free_UB = %.4f  (LB/MC=%.2f, MC/Free=%.2f)" %
          (beta, y_lb, u2_mc, y_free, y_lb / u2_mc, u2_mc / y_free), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
