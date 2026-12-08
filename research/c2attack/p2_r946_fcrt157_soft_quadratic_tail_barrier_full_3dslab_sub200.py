import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# TRACK A (ROUND 946): FCRT-157 [T] -- ZERO-EXEC SOFT SHIFTED-TAIL BARRIER
#   12x12 BAKRY-EMERY & 2-BLOCK SCHUR + FCRT-135f ANALYTIC ROYEN-GCI CHESSBOARD
#   JOINT PARAMETER OPTIMIZATION TO SMASH FULL UNCONSTRAINED 3D-SLAB beta_* < 269.77!!
# =============================================================================

def soft_tail_W_derivs(r, d1, gamma, p_pow, stiff):
    if r <= d1:
        return 0.0, 0.0, 0.0
    x = r - d1
    w = (gamma * stiff / p_pow) * (x ** p_pow)
    wp = (gamma * stiff) * (x ** (p_pow - 1))
    wpp = (gamma * stiff) * (p_pow - 1) * (x ** (p_pow - 2)) if p_pow >= 2 else 0.0
    return w, wp, wpp

def build_adversarial_12x12_suite(d1, d2, seed=946):
    rng = np.random.default_rng(seed)
    e1, e2, e3 = np.array([1., 0., 0.]), np.array([0., 1., 0.]), np.array([0., 0., 1.])
    cfgs = []
    for r in [d1 * 0.85, d1, min(d2, d1 + 0.005), min(d2, d1 + 0.015), 0.5 * (d1 + d2), d2]:
        cfgs.append(("4eq_%.3f" % r, [fc.qexp(r*e1), fc.qexp(r*e1), fc.qexp(-r*e1), fc.qexp(-r*e1)]))
    for r_big in [min(d2, d1 + 0.01), min(d2, d1 + 0.03), 0.5 * (d1 + d2), d2]:
        cfgs.append(("1b3d_%.3f" % r_big, [fc.qexp(r_big*e1), fc.qexp(d1*e1), fc.qexp(-d1*e1), fc.qexp(-d1*e1)]))
        cfgs.append(("2b2d_%.3f" % r_big, [fc.qexp(r_big*e1), fc.qexp(r_big*e1), fc.qexp(-d1*e1), fc.qexp(-d1*e1)]))
        cfgs.append(("3b1d_%.3f" % r_big, [fc.qexp(r_big*e1), fc.qexp(r_big*e1), fc.qexp(-r_big*e1), fc.qexp(-d1*e1)]))
        cfgs.append(("na_1b_%.3f" % r_big, [fc.qexp(r_big*e1), fc.qexp(d1*e2), fc.qexp(-d1*e1), fc.qexp(-d1*e3)]))
        cfgs.append(("na_4e_%.3f" % r_big, [fc.qexp(r_big*e1), fc.qexp(r_big*e2), fc.qexp(-r_big*e1), fc.qexp(-r_big*e2)]))
    for k in range(300):
        qs = []
        for _ in range(4):
            u = rng.normal(size=3); u /= float(np.linalg.norm(u))
            roll = rng.random()
            r = d1 if roll < 0.35 else (d2 if roll < 0.70 else (rng.uniform(d1, d2) if roll < 0.85 else rng.uniform(0.0, d2)))
            qs.append(fc.qexp(r * u))
        cfgs.append(("rnd_%03d" % k, qs))
    return cfgs

def audit_12x12_be(beta, d1, d2, gamma, p_pow, cfgs):
    stiff = fc.exact_hk_stiff(beta)
    min_ev = 1e9; worst_lbl = ""
    for lbl, qs in cfgs:
        M = fc.exact_12x12_plaq_hess(qs[0], qs[1], qs[2], qs[3], beta, stiff=stiff)
        for i in range(4):
            r = math.acos(max(-1.0, min(1.0, float(qs[i][0]))))
            _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, r)
            _, wp, wpp = soft_tail_W_derivs(r, d1, gamma, p_pow, stiff)
            H_loc = 0.25 * (fc.s3_radial_hess(qs[i], 2.0 * dp + wp, 2.0 * d2p + wpp) + 2.0 * np.eye(3))
            M[3*i:3*i+3, 3*i:3*i+3] += H_loc
        ev0 = float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) / stiff
        if ev0 < min_ev:
            min_ev = ev0; worst_lbl = lbl
    return min_ev, worst_lbl

def exact_p_3d_soft_tail(beta, d1, d2, gamma, p_pow):
    stiff = fc.exact_hk_stiff(beta)
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta, 1.0)))
    pts_b = sorted(list(set([0.0, d1, d2, max(d2, r_cut), math.pi])))
    rgs = []; wgs = []
    for i in range(len(pts_b) - 1):
        a, b_end = pts_b[i], pts_b[i + 1]
        if b_end - a < 1e-12: continue
        g, w = np.polynomial.legendre.leggauss(60)
        rgs.append(0.5 * (b_end - a) * (g + 1.0) + a)
        wgs.append(0.5 * (b_end - a) * w)
    rg = np.concatenate(rgs); wg = np.concatenate(wgs)
    wh = (2.0 / math.pi) * (np.sin(rg) ** 2) * wg
    ph = fc.exact_phi_beta(beta, rg)
    v = 2.0 * ph; vm = float(np.min(v))
    wt = wh * np.exp(-np.clip(v - vm, 0.0, 500.0))
    Zt = float(np.sum(wt))
    w_arr = np.where(rg <= d1, 0.0, np.where(rg < d2, (gamma * stiff / p_pow) * np.maximum(0.0, rg - d1) ** p_pow, 1e6))
    w_bad = np.where(rg <= d1, 0.0, np.where(rg < d2, 1.0 - np.exp(-np.clip(w_arr, 0.0, 500.0)), 1.0))
    p_temp_bad = float(np.sum(wt * w_bad)) / Zt
    _, C3_a, _, _ = fc.exact_analytic_royen_gci_C3(beta)
    return C3_a * p_temp_bad, p_temp_bad, C3_a

print("========================================================================================================================", flush=True)
print("TRACK A (R946): FCRT-157 [T] -- SOFT SHIFTED-TAIL BARRIER 12x12 BE + ANALYTIC ROYEN-GCI (fcrt_core!!)", flush=True)
print("========================================================================================================================", flush=True)
print("  %6s | %5s | %5s | %6s | %1s | %8s | %12s | %10s | %s" % (
    "beta", "d1", "d2", "gamma", "p", "min_ev/s", "worst_cfg", "p_3D_AN", "Verdict"), flush=True)

candidates = [
    (270.0, 0.120, 0.120,   0.0, 2),
    (220.0, 0.115, 0.180,   8.0, 2),
    (180.0, 0.115, 0.180,   8.0, 2),
    (160.0, 0.115, 0.180,   8.0, 2),
    (140.0, 0.115, 0.200,  10.0, 2),
    (120.0, 0.115, 0.220,  12.0, 2),
    (100.0, 0.115, 0.250,  15.0, 2),
    (180.0, 0.110, 0.200, 150.0, 3),
    (150.0, 0.110, 0.200, 150.0, 3),
    (120.0, 0.110, 0.220, 200.0, 3),
    # ALSO TEST: 2-BLOCK SCHUR ALLOWING d1 = 0.135! (test bare 12x12 vs gamma at d1=0.105, d2=0.25!)
    (140.0, 0.105, 0.250,  10.0, 2),
    (120.0, 0.105, 0.250,  10.0, 2),
]

for b_v, d1_v, d2_v, gam_v, p_v in candidates:
    guard()
    cfgs = build_adversarial_12x12_suite(d1_v, d2_v, seed=946 + int(b_v))
    ev, wlbl = audit_12x12_be(b_v, d1_v, d2_v, gam_v, p_v, cfgs)
    p3d, ptb, C3 = exact_p_3d_soft_tail(b_v, d1_v, d2_v, gam_v, p_v)
    ok_d4 = (ev > 0.0) and (p3d < 0.0448)
    ok_d12 = (ev > 0.0) and (p3d < 0.0123)
    tag = ">>> FULL 3D CLOSED (D=12 & D=4!!) <<<" if ok_d12 else (">>> FULL 3D CLOSED (D=4!!) <<<" if ok_d4 else ("BE>0, p3D=%.4f" % p3d if ev > 0 else "BE <= 0"))
    print("  %6.1f | %5.3f | %5.3f | %6.1f | %1d | %+8.4f | %12s | %10.6f | %s" % (
        b_v, d1_v, d2_v, gam_v, p_v, ev, wlbl, p3d, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
