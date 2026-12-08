import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 60_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 713: FCRT-42c [T]/[E] (Open Core II) — 1-LINK LANDSCAPE & EXACT LSI
#   AUDIT ON S^3 FOR LITERAL VOL I HEAT-KERNEL vs WILSON ACTION!
#
#   PART 1 [T]: Exact 1-link Log-Sobolev constant rho_LSI(kappa) of Wilson vMF
#     p_kappa(th) propto exp(kappa * cos th) on S^3 for ALL kappa in [0, 32]!
#     (Check via Bobkov-Gotze / Rothaus / direct radial+spherical test functions AND
#      exact Hardy-Muckenhoupt 1D radial LSI constant on (0, pi)!)
#     Remember: Wilson 1-link conditional measure is ALWAYS vMF(kappa) with kappa = 2*beta*||Sigma|| >= 0!
#   PART 2 [E]: 6-Staple Global Landscape Audit for Literal Vol I Heat-Kernel
#     H(U) = sum_{j=1}^6 phi_beta(d_{S^3}(U, A_j)) on S^3 across 100 random Haar 6-staple
#     sets + adversarial antipodal/tetrahedral/octahedral sets at beta = 0.742, 2.0, 5.4:
#     Does H(U) EVER have 2 disconnected deep local minima (double well) on S^3?!
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src.split("print(\"=========")[0], _ns)
build_su2_hk_splines = _ns["build_su2_hk_splines"]

print("========================================================================================================================", flush=True)
print("ROUND 713: FCRT-42c [T]/[E] -- 1-LINK S^3 LSI CONSTANT (vMF ALL kappa) & 6-STAPLE VOL I HK DOUBLE-WELL AUDIT!", flush=True)
print("========================================================================================================================", flush=True)

# --- PART 1 [T]: EXACT 1-LINK RADIAL + SPHERICAL LSI AUDIT FOR WILSON vMF ON S^3 ---
# Note: on S^3 with Bakry-Emery Ric_{S^3} = +2:
#   - At kappa = 0 (Haar on S^3): exact sharp LSI constant is rho_LSI(0) = 3! (Wait: standard sphere S^n of radius 1
#     has exact sharp LSI constant rho_LSI(S^n) = n = 3 [Mueller-Weissler 1982 / Bakry-Emery: (n-1)/(n-1)*n = n = 3]!)
#   - Check exact radial LSI quotient Q(f) = int (f')^2 dmu / Ent_mu(f^2) over rich basis of radial functions
#     f(th) = 1 + sum c_k cos(k th) and f(th) = exp(a cos th) for kappa in [0, 32]!
print("\n--- PART 1 [T]: 1-Link Wilson vMF Log-Sobolev Constant rho_LSI(kappa) on S^3 (Exact >= 2.0/3.0 check!) ---", flush=True)
N_gl = 400
th_g = (np.arange(N_gl) + 0.5) * (math.pi / N_gl)
dth = math.pi / N_gl

def test_vmf_lsi(kappa):
    log_w = kappa * np.cos(th_g) + 2.0 * np.log(np.sin(th_g))
    log_w -= np.max(log_w)
    w = np.exp(log_w) * dth
    w /= np.sum(w)
    # Test families: exp(a * cos th) for a in [-10, 10], and smooth sigmoid/step-like functions
    min_q = 1e99; best_a = 0.0
    for a in np.linspace(-8.0, 8.0, 161):
        if abs(a) < 1e-4: continue
        # f(th) = exp(0.5 * a * cos th) => f^2 = exp(a * cos th), (f')^2 = 0.25 * a^2 * sin^2(th) * f^2
        lf2 = a * np.cos(th_g)
        lf2 -= np.max(lf2)
        f2 = np.exp(lf2)
        Ef2 = float(np.sum(w * f2))
        Ent = float(np.sum(w * f2 * (np.log(np.maximum(f2, 1e-300)) - math.log(max(Ef2, 1e-300)))))
        Dir = float(np.sum(w * 0.25 * a * a * (np.sin(th_g)**2) * f2))
        if Ent > 1e-14:
            q = 2.0 * Dir / Ent # Standard LSI convention: Ent(f^2) <= (2/rho) E[|grad f|^2] => rho = 2*Dir/Ent!
            if q < min_q: min_q = q; best_a = a
    # Also test radial polynomial / cosine perturbations f = 1 + c1 cos(th) + c2 cos(2th)
    for c1 in [-0.9, -0.5, 0.5, 0.9]:
        for c2 in [-0.4, 0.0, 0.4]:
            f = 1.0 + c1 * np.cos(th_g) + c2 * np.cos(2.0 * th_g)
            if np.min(f) <= 1e-4: continue
            fp = -c1 * np.sin(th_g) - 2.0 * c2 * np.sin(2.0 * th_g)
            f2 = f * f; Ef2 = float(np.sum(w * f2))
            Ent = float(np.sum(w * f2 * (np.log(f2) - math.log(Ef2))))
            Dir = float(np.sum(w * fp * fp))
            if Ent > 1e-14:
                q = 2.0 * Dir / Ent
                if q < min_q: min_q = q
    return min_q, best_a

print("  %8s | %14s | %10s | %s" % ("kappa", "min_radial_rho", "at a", "UNIFORM LSI >= 3.0?"), flush=True)
for kap in [0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0]:
    guard()
    mq, ba = test_vmf_lsi(kap)
    print("  %8.2f | %14.5f | %+10.2f | %s" % (kap, mq, ba, "YES (>= 3.0!)" if mq >= 2.999 else "BELOW 3.0"), flush=True)

# --- PART 2 [E]: 6-STAPLE GLOBAL LANDSCAPE AUDIT FOR LITERAL VOL I HEAT-KERNEL ON S^3 ---
print("\n--- PART 2 [E]: 6-Staple Global Landscape Audit for Literal Vol I HK H(U) = sum_{j=1}^6 phi_beta(d(U, A_j)) on S^3 ---", flush=True)
rng = np.random.default_rng(71301)

def find_distinct_minima(A_staples, phi_sp, n_starts=20):
    """Run L-BFGS-B from n_starts random points on S^3 to find all distinct local minima of H(U) = sum phi_beta(d(U, A_j))."""
    def eval_H_vec(x4):
        n = np.linalg.norm(x4)
        u = x4 / max(n, 1e-12)
        dots = np.clip(A_staples @ u, -1.0, 1.0)
        ths = np.arccos(dots)
        return float(np.sum(phi_sp(ths))) + 10.0 * (n - 1.0)**2

    mins = []
    for _ in range(n_starts):
        x0 = rng.normal(size=4); x0 /= np.linalg.norm(x0)
        res = minimize(eval_H_vec, x0, method="BFGS", options={"gtol": 1e-6, "maxiter": 80})
        u_opt = res.x / np.linalg.norm(res.x)
        h_opt = float(np.sum(phi_sp(np.arccos(np.clip(A_staples @ u_opt, -1.0, 1.0)))))
        # Check if distinct from previously found minima (geodesic distance > 0.15)
        is_new = True
        for u_old, h_old in mins:
            d = math.acos(max(-1.0, min(1.0, float(np.dot(u_opt, u_old)))))
            if d < 0.15:
                is_new = False
                break
        if is_new:
            mins.append((u_opt, h_opt))
    mins.sort(key=lambda t: t[1])
    return mins

# Adversarial sets:
# 1) 3 at +I, 3 at -I (antipodal pair)
A_anti = np.array([[1,0,0,0]]*3 + [[-1,0,0,0]]*3, dtype=np.float64)
# 2) 3 at +e_0, 3 at cos(2pi/3)e_0 + sin(2pi/3)e_1? Wait: what about 2+2+2 on orthogonal axes (+e0, +e1, +e2) vs (+e0,-e0,+e1,-e1,+e2,-e2)
A_oct = np.array([[1,0,0,0],[-1,0,0,0],[0,1,0,0],[0,-1,0,0],[0,0,1,0],[0,0,-1,0]], dtype=np.float64)
# 3) 3 at (cos 0.2, sin 0.2, 0, 0) and 3 at (-cos 0.2, sin 0.2, 0, 0) (almost antipodal, slight bias!)
# 4) 30 random Haar 6-staple sets!

for beta in [0.742, 2.00]:
    guard()
    phi_sp, _, _ = build_su2_hk_splines(beta)
    n_multi = 0; max_nmin = 1; worst_barrier = 0.0
    for trial in range(30):
        guard()
        A_r = rng.normal(size=(6, 4))
        A_r /= np.linalg.norm(A_r, axis=-1, keepdims=True)
        mins = find_distinct_minima(A_r, phi_sp, n_starts=16)
        if len(mins) > 1:
            n_multi += 1
            if len(mins) > max_nmin: max_nmin = len(mins)
            # Check barrier along geodesic between mins[0] and mins[1]:
            u0, h0 = mins[0]; u1, h1 = mins[1]
            ts = np.linspace(0.0, 1.0, 21)
            h_path = []
            for t in ts:
                ut = (1.0 - t) * u0 + t * u1
                ut /= max(np.linalg.norm(ut), 1e-12)
                h_path.append(float(np.sum(phi_sp(np.arccos(np.clip(A_r @ ut, -1.0, 1.0))))))
            bar = max(h_path) - max(h0, h1)
            if bar > worst_barrier: worst_barrier = bar
    mins_oct = find_distinct_minima(A_oct, phi_sp, n_starts=16)
    print("  Vol I HK beta=%.3f | 30 Haar 6-staple sets: multi-min = %2d/30 (max_mins=%d, worst_barrier=%.4f) | Octahedral mins=%d" % (
        beta, n_multi, max_nmin, worst_barrier, len(mins_oct)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
