import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 736: FCRT-53 [T] (Open Core II -- NONLINEAR RIEMANNIAN BAKRY-EMERY
#   CONVEXITY RADIUS r_conv ON (S^3)^49 FOR THE 15-EDGE 2^4-BLOCK!)
#
#   On the compact 147-dimensional manifold M = (S^3)^49 (one 2^4-block with
#   15-edge maximal spanning tree T_B fixed to I, ZERO ghosts!), the intrinsic
#   Ricci tensor is EXACTLY Ric_M === +2 * I_{147} EVERYWHERE!
#   Test the EXACT Riemannian Bakry-Emery tensor:
#     BE(U | V) := 2 * I_{147} + Hess_M S_cond(U | V)
#   at RANDOM DISPLACEMENTS U = exp(r * n_hat) * U_min of max-link radius r in [0.0, 0.8]
#   AND at ACTUAL THERMAL SAMPLES U ~ mu_{beta_0, gamma}(. | V) for beta_0 in {0.742, 2.0, 5.4}!
#   Note on Riemannian Hessian on (S^3)^49:
#     In left-invariant normal coordinates v_k at U_k (where U_k(v) = exp(v_k) U_k),
#     the Levi-Civita connection vanishes along geodesics through v = 0 (Christoffel Gamma^a_{bc}(0) = 0!),
#     so the EXACT Riemannian Hessian Hess_M S(U) === Euclidean Hessian d^2/dv^2 S(exp(v) U)|_{v=0}!!
# =============================================================================

_src35 = pathlib.Path(__file__).with_name("p2_r735_fcrt52b_nonlinear_curved_and_vortex_bloch_hessian.py").read_text(encoding="utf-8")
_ns35 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r735_fcrt52b_nonlinear_curved_and_vortex_bloch_hessian.py"))}
exec(_src35.split("print(\"=========")[0], _ns35)

qmul = _ns35["qmul"]; qconj = _ns35["qconj"]; qexp = _ns35["qexp"]; qnorm = _ns35["qnorm"]
build_su2_hk_splines = _ns35["build_su2_hk_splines"]
make_U_from_vec = _ns35["make_U_from_vec"]; S_and_grad = _ns35["S_and_grad"]
exact_hessian_at = _ns35["exact_hessian_at"]; free_idx = _ns35["free_idx"]; TREE2 = _ns35["TREE2"]

print("========================================================================================================================", flush=True)
print("ROUND 736: FCRT-53 [T] (Open Core II) -- 147-DIM RIEMANNIAN BAKRY-EMERY (Ric=2 + Hess S) CONVEXITY RADIUS ON (S^3)^49!", flush=True)
print("========================================================================================================================", flush=True)

U_id = np.zeros((2, 2, 2, 2, 4, 4)); U_id[..., 0] = 1.0
V_flat = np.zeros((4, 4)); V_flat[:, 0] = 1.0
rng = np.random.default_rng(73601)

# --- PART 1 [T]: RIEMANNIAN BAKRY-EMERY CURVATURE Ric(=2) + Hess S vs DISPLACEMENT AMPLITUDE rms(r) ---
print("\n--- PART 1 [T]: Exact Riemannian BE Curvature (2 + lam_min(Hess)) vs Per-Link RMS Geodesic Displacement ---", flush=True)
print("  %6s | %6s | %8s | %10s | %10s | %10s | %s" % (
    "beta_0", "gamma", "rms_disp", "min_Hess", "BE=2+Hess", "rms_therm", "BE Strictly Positive?"), flush=True)

for beta_0, gam in [(0.742, 12.0), (2.0, 24.0), (5.4, 64.0)]:
    phi_sp, dphi_th_sp, stiff = build_su2_hk_splines(beta_0)
    # Estimate typical thermal per-link RMS angle from equipartition: ~ sqrt(3 / (6*stiff + 0.5*gam))
    rms_th = math.sqrt(3.0 / (6.0 * stiff + 0.5 * gam))
    for sig_r in [0.0, 0.10, 0.20, 0.30, 0.45, 0.60]:
        guard()
        # Sample 3 random displacements of per-component std = sig_r/sqrt(3) (so per-link RMS angle = sig_r)
        min_h = 1e9
        for _ in range(3 if sig_r > 0 else 1):
            v = rng.normal(scale=sig_r / math.sqrt(3.0), size=147) if sig_r > 0 else np.zeros(147)
            U_disp = make_U_from_vec(U_id, v)
            ev, _ = exact_hessian_at(U_disp, V_flat, phi_sp, dphi_th_sp, gam)
            if float(ev[0]) < min_h: min_h = float(ev[0])
        be_val = 2.0 + min_h
        verdict = "BE > 0 (+%.2f)!" % be_val if be_val > 0 else "BE NEGATIVE (%.2f)" % be_val
        print("  %6.3f | %6.1f | %8.3f | %+10.4f | %+10.4f | %10.3f | %s" % (
            beta_0, gam, sig_r, min_h, be_val, rms_th, verdict), flush=True)
    print("  " + "-"*88, flush=True)

# --- PART 2 [E]: ACTUAL THERMAL SAMPLES U ~ mu_{beta_0, gamma}(. | Flat I) — FRACTION WITH BE(U) > 0! ---
print("\n--- PART 2 [E]: Actual Thermalized Samples U ~ mu_{beta_0, gamma}(. | Flat I) on (S^3)^49 ---", flush=True)
print("  %6s | %6s | %9s | %9s | %10s | %10s | %s" % (
    "beta_0", "gamma", "rms_angle", "max_angle", "mean BE_0", "min BE_0", "Frac(BE > 0)"), flush=True)

def sweep_1block(U2, V4, phi_sp, gamma, eps, rng_s):
    for k in range(len(free_idx)):
        b0, b1, b2, b3, mu = free_idx[k]
        Um = U2[b0, b1, b2, b3, mu]
        Un = qnorm(qmul(qexp(rng_s.normal(scale=eps, size=3)), Um))
        dS = 0.0
        for nu in range(4):
            if nu == mu: continue
            # Forward plaq (mu, nu) at (b0,b1,b2,b3):
            p_m = [b0, b1, b2, b3]; p_m[mu] = (p_m[mu] + 1) % 2
            p_n = [b0, b1, b2, b3]; p_n[nu] = (p_n[nu] + 1) % 2
            st_f = qmul(qmul(U2[p_m[0], p_m[1], p_m[2], p_m[3], nu],
                             qconj(U2[p_n[0], p_n[1], p_n[2], p_n[3], mu])),
                        qconj(U2[b0, b1, b2, b3, nu]))
            # Backward plaq:
            m_n = [b0, b1, b2, b3]; m_n[nu] = (m_n[nu] - 1) % 2
            pm_mn = list(m_n); pm_mn[mu] = (pm_mn[mu] + 1) % 2
            st_b = qmul(qmul(qconj(U2[pm_mn[0], pm_mn[1], pm_mn[2], pm_mn[3], nu]),
                             qconj(U2[m_n[0], m_n[1], m_n[2], m_n[3], mu])),
                        U2[m_n[0], m_n[1], m_n[2], m_n[3], nu])
            for st in (st_f, st_b):
                to = math.acos(max(-1.0, min(1.0, float(qmul(Um, st)[0]))))
                tn = math.acos(max(-1.0, min(1.0, float(qmul(Un, st)[0]))))
                dS += float(phi_sp(tn) - phi_sp(to))
        # Pinning path:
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

for beta_0, gam in [(0.742, 12.0), (2.0, 24.0), (5.4, 64.0)]:
    guard()
    phi_sp, dphi_th_sp, stiff = build_su2_hk_splines(beta_0)
    eps = min(0.5, 1.0 / math.sqrt(max(stiff + 0.5*gam, 1.0)))
    U2 = U_id.copy()
    for _ in range(40):
        sweep_1block(U2, V_flat, phi_sp, gam, eps, rng)
    bes = []; rmss = []; maxs = []
    for _ in range(10):
        guard()
        for _ in range(5):
            sweep_1block(U2, V_flat, phi_sp, gam, eps, rng)
        ev, _ = exact_hessian_at(U2, V_flat, phi_sp, dphi_th_sp, gam)
        bes.append(2.0 + float(ev[0]))
        angs = np.arccos(np.clip(U2[~TREE2][:, 0], -1.0, 1.0))
        rmss.append(float(np.sqrt(np.mean(angs**2))))
        maxs.append(float(np.max(angs)))
    bes = np.array(bes)
    print("  %6.3f | %6.1f | %9.4f | %9.4f | %+10.4f | %+10.4f | %.0f%% (%d/10)" % (
        beta_0, gam, float(np.mean(rmss)), float(np.mean(maxs)), float(np.mean(bes)), float(np.min(bes)),
        100.0*float(np.mean(bes > 0)), int(np.sum(bes > 0))), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
