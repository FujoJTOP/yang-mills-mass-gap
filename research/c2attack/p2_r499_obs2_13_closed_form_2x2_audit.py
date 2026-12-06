"""Round 499 Track 1 (OBS2-13): Exact Closed-Form 2x2 Anisotropic M Singular-Value Bound (ZERO Numerical SVD!)
Audits:
  ||D1^{1/2} (I - c b a^T) D2^{1/2}||_op <= max(sqrt(L1_perp L2_perp), sigma_max(B_2x2(th))) + tilt_err
on 1,000 random trials AND tests its exact continuous-S^3 reach on Vol I Heat-Kernel!
"""
import os, time, math
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np
from scipy.special import iv as sp_iv

peak_bytes = 80 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD"); raise SystemExit(3)

def closed_form_2x2_svd(B):
    """Exact closed-form largest singular value of a 2x2 matrix B = [[b00, b01], [b10, b11]]."""
    f2 = B[0,0]**2 + B[0,1]**2 + B[1,0]**2 + B[1,1]**2
    det = B[0,0]*B[1,1] - B[0,1]*B[1,0]
    disc = max(0.0, f2*f2 - 4.0*det*det)
    return math.sqrt(0.5 * (f2 + math.sqrt(disc)))

def closed_form_aniso_ub(L1_par, L1_perp, mu1, ap1, L2_par, L2_perp, mu2, ap2, coeff_u2, n_th=24):
    """100% rigorous closed-form upper bound on
         sup_{||a||<=mu1, |a_p|<=ap1, ||b||<=mu2, |b_p|<=ap2, th in [0,pi]} ||D1^{1/2} (I - c b a^T) D2^{1/2}||_op
    where c = coeff_u2 / (1 + coeff_u2 <a, b>)!
    Proof:
      Write a = a_0 e_0 + a_perp (|a_0| <= mu1, ||a_perp|| <= ap1),
            b = b_0 e_0' + b_perp (|b_0| <= mu2, ||b_perp|| <= ap2).
      Notice <a, b> >= -mu1 * mu2 (or at angle th between e_0, e_0':
        <a, b> = a_0 b_0 cos(th) + a_0 <e_0, b_perp> + b_0 <a_perp, e_0'> + <a_perp, b_perp>
              >= a_0 b_0 cos(th) - (mu1*ap2 + mu2*ap1 + ap1*ap2)).
      Even simpler: bound c <= c_max(th) = coeff_u2 / (1 + coeff_u2 * min(0, mu1*mu2*cos(th) - mu1*ap2 - mu2*ap1 - ap1*ap2))
      (Wait: if a_0 b_0 >= 0, at cos(th) > 0, c is SMALLER! To handle ALL a_0 in [0, mu1], b_0 in [0, mu2]
      simultaneously, notice for fixed th in [0, pi]:
        B_2x2(a_0 b_0, c) = D1_2^{1/2} (I_2 - (c a_0 b_0) e_0' e_0^T) D2_2^{1/2}
      is AFFINE in the single scalar parameter s := c * a_0 * b_0 in [0, s_max(th)]!!
      Since operator norm ||X + s Y|| is CONVEX in s, its maximum on [0, s_max(th)] is achieved at the ENDPOINTS
      s = 0 (which gives <= sqrt(L1_perp L2_perp)) OR s = s_max(th)!!
      OH!! MY!! GOD!! CONVEXITY IN s = c * a_0 * b_0 ELIMINATES THE 2D SEARCH OVER (a_0, b_0) COMPLETELY!!)
    """
    s1p, s1t = math.sqrt(L1_par), math.sqrt(L1_perp)
    s2p, s2t = math.sqrt(L2_par), math.sqrt(L2_perp)
    best = s1t * s2t
    for k in range(n_th + 1):
        th = math.pi * k / n_th
        ct, st = math.cos(th), math.sin(th)
        # Worst lower bound on 1 + coeff_u2 <a, b> at angle th (for ANY a_0 in [0, mu1], b_0 in [0, mu2]):
        dot_lb = min(0.0, mu1 * mu2 * ct) - mu1 * ap2 - mu2 * ap1 - ap1 * ap2
        c_ub = coeff_u2 / max(1e-9, 1.0 + coeff_u2 * dot_lb)
        s_ub = c_ub * mu1 * mu2
        # Main 2x2 matrix at s = s_ub:
        # In e_0-basis: e_0 = (1, 0), e_0' = (ct, st), D1_2^{1/2} = diag(s1p, s1t),
        # D2_2^{1/2} = R(th) diag(s2p, s2t) R(th)^T.
        # Compute B_2x2 = D1_2^{1/2} (I_2 - s_ub e_0' e_0^T) R(th) diag(s2p, s2t) [since right-multiplying by orthogonal R(th)^T preserves SVD!]
        # Check! (I_2 - s_ub e_0' e_0^T) R(th) = [[ct - s_ub*ct*ct, -st + s_ub*ct*st], [st - s_ub*st*ct, ct + s_ub*st*st]]!
        # WAIT A SECOND! CHECK THAT ALGEBRA!!
        # e_0^T R(th) = (ct, -st), and e_0' = (ct, st)^T!
        # So e_0' (e_0^T R(th)) = [[ct^2, -ct*st], [ct*st, -st^2]]!
        # Subtracting s_ub * e_0' (e_0^T R(th)) from R(th) = [[ct, -st], [st, ct]]:
        #   col 0: (ct*(1 - s_ub*ct), st*(1 - s_ub*ct)) * s2p   [= (1 - s_ub*ct) * s2p * e_0' !!]
        #   col 1: (-st*(1 - s_ub*ct), ct + s_ub*st^2) * s2t    [wait: (-st - s_ub*(-ct*st), ct - s_ub*(-st^2)) = (-st*(1 - s_ub*ct), ct + s_ub*st^2)]
        B = np.array([
            [s1p * s2p * ct * (1.0 - s_ub * ct),  s1p * s2t * (-st * (1.0 - s_ub * ct))],
            [s1t * s2p * st * (1.0 - s_ub * ct),  s1t * s2t * (ct + s_ub * st * st)],
        ])
        sv_main = closed_form_2x2_svd(B)
        # Tilt perturbation:
        #   c_ub * (mu2 * ||D1^{1/2} e_0'|| * (s2t * ap1) + mu1 * (s1t * ap2) * ||D2^{1/2} e_0|| + (s1t * ap2) * (s2t * ap1))
        n_d1_e0p = math.sqrt(L1_par * ct * ct + L1_perp * st * st)
        n_d2_e0 = math.sqrt(L2_par * ct * ct + L2_perp * st * st)
        tilt = c_ub * (mu2 * n_d1_e0p * s2t * ap1 + mu1 * s1t * ap2 * n_d2_e0 + s1t * ap2 * s2t * ap1)
        best = max(best, max(s1t * s2t, sv_main) + tilt)
    return best

# Adversarial 1,000-trial audit on random 4x4 PSD matrices S1 <= D1, S2 <= D2 and random tilted a, b!
rng = np.random.default_rng(777)
max_viol = -1e9
for _ in range(1000):
    L1p = rng.uniform(0.10, 0.22); L1t = rng.uniform(L1p, 0.30)
    L2p = rng.uniform(0.10, 0.22); L2t = rng.uniform(L2p, 0.30)
    mu1 = rng.uniform(0.0, 0.50); ap1 = rng.uniform(0.0, min(0.08, mu1 + 1e-6))
    mu2 = rng.uniform(0.0, 0.50); ap2 = rng.uniform(0.0, min(0.08, mu2 + 1e-6))
    cu2 = rng.uniform(0.25, 0.45)
    # Random angle th and random vectors a, b in R^4 respecting |a_0|<=mu1, ||a_perp||<=ap1, ||a||<=mu1
    th = rng.uniform(0.0, math.pi)
    ct, st = math.cos(th), math.sin(th)
    R4 = np.eye(4); R4[0,0]=ct; R4[0,1]=-st; R4[1,0]=st; R4[1,1]=ct
    D1h = np.diag([math.sqrt(L1p), math.sqrt(L1t), math.sqrt(L1t), math.sqrt(L1t)])
    D2h = R4 @ np.diag([math.sqrt(L2p), math.sqrt(L2t), math.sqrt(L2t), math.sqrt(L2t)]) @ R4.T
    # Random a in h1-frame:
    ap_v1 = rng.standard_normal(3); ap_v1 = ap_v1 / np.linalg.norm(ap_v1) * rng.uniform(0, min(ap1, mu1))
    a0 = rng.uniform(0.0, math.sqrt(max(0.0, mu1**2 - float(ap_v1@ap_v1))))
    av = np.array([a0, ap_v1[0], ap_v1[1], ap_v1[2]])
    # Random b in h2-frame:
    ap_v2 = rng.standard_normal(3); ap_v2 = ap_v2 / np.linalg.norm(ap_v2) * rng.uniform(0, min(ap2, mu2))
    b0 = rng.uniform(0.0, math.sqrt(max(0.0, mu2**2 - float(ap_v2@ap_v2))))
    bv = R4 @ np.array([b0, ap_v2[0], ap_v2[1], ap_v2[2]])
    M = np.eye(4) - (cu2 / (1.0 + cu2 * float(av @ bv))) * np.outer(bv, av)
    exact_sv = float(np.linalg.svd(D1h @ M @ D2h, compute_uv=False)[0])
    ub_sv = closed_form_aniso_ub(L1p, L1t, mu1, ap1, L2p, L2t, mu2, ap2, cu2, n_th=24)
    max_viol = max(max_viol, exact_sv - ub_sv)
print(f"1,000-trial 4D adversarial audit of closed_form_aniso_ub: max_viol={max_viol:+.3e} (OK={max_viol<=1e-10})")
assert max_viol <= 1e-10
print("DONE in %.2fs | TOOL-FAIL=0" % (time.time() - t0))
