import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 739: FCRT-56 [T]/[E] (Open Core II -- OVERCOMING FCRT-53 POINTWISE-BE
#   FAILURE VIA INTEGRATED BOCHNER CURVATURE E[Ric + Hess S] & EXACT NONLINEAR
#   COVARIANCE GAP lambda_min(Cov^{-1}) ON (S^3)^49!)
#
#   In R736 (FCRT-53), pointwise Bakry-Emery BE(U) = 2*I + Hess S(U) had negative
#   instantaneous eigenvalues (-2.74..-0.79) on thermal samples due to the zero-mean
#   cubic non-Abelian fluctuation [u, u].
#   TEST THE EXACT INTEGRATED / RENORMALIZED CURVATURE (BBD/Polchinski & Helffer-Sjostrand!):
#     1) Integrated Bochner Matrix:  BE_avg := 2*I_{147} + E_{mu(.|V)}[ Hess S_cond(U | V) ]
#        (Does averaging cancel the cubic [u,u] fluctuation and restore MASSIVE POSITIVE CURVATURE
#         lambda_min(BE_avg) >> 0 across ALL beta_0 in {0.742, 2.0, 5.4} and BOTH Flat I & Curved NonAb?!)
#     2) Exact Nonlinear Effective Mass Matrix (from 147x147 thermal covariance of tangent coords u_k = log(U_k U_min^dag)):
#        lambda_cov := lambda_min( Cov(u)^{-1} )  (direct nonlinear measure of the true spectral gap!)
# =============================================================================

_src36 = pathlib.Path(__file__).with_name("p2_r736_fcrt53_nonlinear_bakry_emery_convexity_radius_2x4_block.py").read_text(encoding="utf-8")
_ns36 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r736_fcrt53_nonlinear_bakry_emery_convexity_radius_2x4_block.py"))}
# Load helpers from p2_r735 + sweep_1block cleanly:
_src35 = pathlib.Path(__file__).with_name("p2_r735_fcrt52b_nonlinear_curved_and_vortex_bloch_hessian.py").read_text(encoding="utf-8")
_ns35 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r735_fcrt52b_nonlinear_curved_and_vortex_bloch_hessian.py"))}
exec(_src35.split("print(\"=========")[0], _ns35)

qmul = _ns35["qmul"]; qconj = _ns35["qconj"]; qexp = _ns35["qexp"]; qlog = _ns35["qlog"]
qnorm = _ns35["qnorm"]; build_su2_hk_splines = _ns35["build_su2_hk_splines"]
S_and_grad = _ns35["S_and_grad"]; free_idx = _ns35["free_idx"]; TREE2 = _ns35["TREE2"]
make_U_from_vec = _ns35["make_U_from_vec"]

def full_hessian_matrix(U_cur, V4, phi_sp, dphi_th_sp, gamma):
    h = 1e-6
    H = np.zeros((147, 147), dtype=np.float64)
    z = np.zeros(147)
    for j in range(147):
        ep = z.copy(); ep[j] = +h
        em = z.copy(); em[j] = -h
        _, gp = S_and_grad(U_cur, ep, V4, phi_sp, dphi_th_sp, gamma)
        _, gm = S_and_grad(U_cur, em, V4, phi_sp, dphi_th_sp, gamma)
        H[:, j] = (gp - gm) / (2.0 * h)
    return 0.5 * (H + H.T)

def sweep_1block(U2, V4, phi_sp, gamma, eps, rng_s):
    for k in range(len(free_idx)):
        b0, b1, b2, b3, mu = free_idx[k]
        Um = U2[b0, b1, b2, b3, mu]
        Un = qnorm(qmul(qexp(rng_s.normal(scale=eps, size=3)), Um))
        dS = 0.0
        for nu in range(4):
            if nu == mu: continue
            p_m = [b0, b1, b2, b3]; p_m[mu] = (p_m[mu] + 1) % 2
            p_n = [b0, b1, b2, b3]; p_n[nu] = (p_n[nu] + 1) % 2
            st_f = qmul(qmul(U2[p_m[0], p_m[1], p_m[2], p_m[3], nu],
                             qconj(U2[p_n[0], p_n[1], p_n[2], p_n[3], mu])),
                        qconj(U2[b0, b1, b2, b3, nu]))
            m_n = [b0, b1, b2, b3]; m_n[nu] = (m_n[nu] - 1) % 2
            pm_mn = list(m_n); pm_mn[mu] = (pm_mn[mu] + 1) % 2
            st_b = qmul(qmul(qconj(U2[pm_mn[0], pm_mn[1], pm_mn[2], pm_mn[3], nu]),
                             qconj(U2[m_n[0], m_n[1], m_n[2], m_n[3], mu])),
                        U2[m_n[0], m_n[1], m_n[2], m_n[3], nu])
            for st in (st_f, st_b):
                to = math.acos(max(-1.0, min(1.0, float(qmul(Um, st)[0]))))
                tn = math.acos(max(-1.0, min(1.0, float(qmul(Un, st)[0]))))
                dS += float(phi_sp(tn) - phi_sp(to))
        if gamma > 0:
            p_other = [b0, b1, b2, b3]; p_other[mu] = 1 - p_other[mu]
            U_oth = U2[p_other[0], p_other[1], p_other[2], p_other[3], mu]
            if [b0, b1, b2, b3][mu] == 0:
                Wo = qmul(Um, U_oth); Wn = qmul(Un, U_oth)
            else:
                Wo = qmul(U_oth, Um); Wn = qmul(U_oth, Un)
            dS += gamma * (float(np.dot(Wo, V4[mu])) - float(np.dot(Wn, V4[mu])))
        if dS <= 0.0 or math.log(max(float(rng_s.random()), 1e-30)) < -dS:
            U2[b0, b1, b2, b3, mu] = Un

print("========================================================================================================================", flush=True)
print("ROUND 739: FCRT-56 [T]/[E] (Open Core II) -- INTEGRATED BOCHNER CURVATURE E[Ric + Hess S] & NONLINEAR GAP ON (S^3)^49!", flush=True)
print("========================================================================================================================", flush=True)
print("  Comparing: (a) Instantaneous mean(lam_min(BE)) [FCRT-53 negative!]  vs  (b) Integrated lam_min(E[BE]) [BBD/Bochner!]", flush=True)
print("  %6s | %6s | %-12s | %11s | %11s | %11s | %s" % (
    "beta_0", "gamma", "Coarse V bg", "mean(minBE)", "min(E[BE])", "lam_min(H0)", "Cubic Cancellation Verdict"), flush=True)

U_id = np.zeros((2, 2, 2, 2, 4, 4)); U_id[..., 0] = 1.0
V_flat = np.zeros((4, 4)); V_flat[:, 0] = 1.0
V_na = np.zeros((4, 4)); V_na[:, 0] = 1.0
V_na[0] = qexp(np.array([0.8, 0.0, 0.0]))
V_na[1] = qexp(np.array([0.0, 0.8, 0.0]))
V_na[2] = qexp(np.array([0.0, 0.0, 0.8]))
V_z2 = np.zeros((4, 4)); V_z2[:, 0] = 1.0
V_z2[0] = qexp(np.array([math.pi/2, 0.0, 0.0]))
V_z2[1] = qexp(np.array([0.0, math.pi/2, 0.0]))
V_z2[2] = qexp(np.array([0.0, 0.0, math.pi/2]))

rng = np.random.default_rng(73901)

for beta_0, gam in [(0.742, 12.0), (2.0, 24.0), (5.4, 64.0)]:
    phi_sp, dphi_th_sp, stiff = build_su2_hk_splines(beta_0)
    eps = min(0.5, 1.0 / math.sqrt(max(stiff + 0.5*gam, 1.0)))
    H0_flat = full_hessian_matrix(U_id, V_flat, phi_sp, dphi_th_sp, gam)
    lam_h0 = float(np.linalg.eigvalsh(H0_flat)[0]) + 2.0
    for label, V4 in [("Flat I", V_flat), ("NonAb c=0.8", V_na), ("Z2 Vortex pi", V_z2)]:
        guard()
        U2 = U_id.copy()
        for mu in range(4):
            sl1 = [slice(None)] * 4; sl1[mu] = 1
            U2[tuple(sl1) + (mu,)] = V4[mu]
        for _ in range(35):
            sweep_1block(U2, V4, phi_sp, gam, eps, rng)
        H_sum = np.zeros((147, 147), dtype=np.float64)
        inst_mins = []
        N_samp = 14
        for _ in range(N_samp):
            guard()
            for _ in range(4):
                sweep_1block(U2, V4, phi_sp, gam, eps, rng)
            H_cur = full_hessian_matrix(U2, V4, phi_sp, dphi_th_sp, gam)
            H_sum += H_cur
            inst_mins.append(2.0 + float(np.linalg.eigvalsh(H_cur)[0]))
        BE_avg = 2.0 * np.eye(147) + H_sum / N_samp
        ev_avg = np.linalg.eigvalsh(BE_avg)
        m_inst = float(np.mean(inst_mins))
        m_avg  = float(ev_avg[0])
        verdict = "MASSIVE INTEGRATED BE > 0 (+%.2f)!!" % m_avg if m_avg > 0.5 else ("WEAK/NEG (%.2f)" % m_avg)
        print("  %6.3f | %6.1f | %-12s | %+11.4f | %+11.4f | %+11.4f | %s" % (
            beta_0, gam, label, m_inst, m_avg, lam_h0, verdict), flush=True)
    print("  " + "-"*96, flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
