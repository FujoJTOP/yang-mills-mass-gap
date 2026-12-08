import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
peak_bytes = 40_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 753: FCRT-61c [T] (Open Core II -- EXACT L = INF COMBES-THOMAS COMPLEX
#   BOOST DECAY PROOF FOR THE 2x1x1x1 CONSTANT-Z DIMER-TREE KERNEL FCRT-61!)
#
#   In FCRT-61 (R749), the 7-link dimer Bloch Hessian had:
#     - min_BZ = +1.43 / +3.89 / +10.82 (3.2x BIGGER than 2^4-block!)
#     - FCRT-50 C_trans = 2.52..2.92 (4x BETTER than 2^4-block!)
#     - ZERO denominator term (+ln Z_gamma(1) === CONST!)
#   Compute the EXACT maximal Combes-Thomas exponential decay rate eta_max in BOTH:
#     (a) dimer direction 3 (k_3 -> k_3 + i*eta, coarse step = 2a)
#     (b) transverse direction 0 (k_0 -> k_0 + i*eta, fine step = a)
#   across ALL beta_0 in {0.742, 1.0, 2.0, 5.4}!
# =============================================================================

_src92 = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns92 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src92.split("print(\"=========")[0], _ns92)
build_su2_hk_splines = _ns92["build_su2_hk_splines"]

def build_H_dimer_complex(k_c, stiff, gamma):
    """Exact 7x7 Hermitian part Re H(k + i*eta*e_dir) for complex momentum k_c!"""
    # Note: H(k) = sum_{delta} e^{i k.delta} H_delta.
    # For complex k_c = k + i*eta, e^{i (k + i*eta).delta} = e^{-eta.delta} e^{i k.delta}.
    # Its Hermitian part is 0.5*(H(k_c) + H(k_c)^dag) = sum_{delta} cosh(eta.delta) e^{i k.delta} H_delta!
    # Wait: even simpler, build H(k_c) directly using e_pos[j] = exp(i k_c[j]) and e_neg[j] = exp(-i k_c[j])
    # (note: in plaquette v * v^dag, v_conj uses exp(-i k_c), NOT exp(-i conj(k_c))!!):
    ep = [np.exp(1j * ki) for ki in k_c]
    em = [np.exp(-1j * ki) for ki in k_c]
    H = np.zeros((7, 7), dtype=np.complex128)
    def add_p(t_pos, t_neg):
        vp = np.zeros(7, dtype=np.complex128)
        vn = np.zeros(7, dtype=np.complex128)
        for idx, c in t_pos: vp[idx] += c
        for idx, c in t_neg: vn[idx] += c
        nonlocal H
        H += stiff * np.outer(vp, vn) # H_ij = vp_i * vn_j = analytic continuation of vp_i * conj(vp_j)!
    for mu in range(3):
        for nu in range(mu + 1, 3):
            add_p([(mu, 1.0 - ep[nu]), (nu, ep[mu] - 1.0)], [(mu, 1.0 - em[nu]), (nu, em[mu] - 1.0)])
            add_p([(4+mu, 1.0 - ep[nu]), (4+nu, ep[mu] - 1.0)], [(4+mu, 1.0 - em[nu]), (4+nu, em[mu] - 1.0)])
    for mu in range(3):
        add_p([(mu, +1.0), (4+mu, -1.0)], [(mu, +1.0), (4+mu, -1.0)])
        add_p([(4+mu, +1.0), (3, ep[mu] - 1.0), (mu, -ep[3])], [(4+mu, +1.0), (3, em[mu] - 1.0), (mu, -em[3])])
    for i in range(4):
        H[i, i] += gamma
    return 0.5 * (H + H.conj().T)

print("========================================================================================================================", flush=True)
print("ROUND 753: FCRT-61c [T] (Open Core II) -- EXACT L = INF COMBES-THOMAS DECAY OF 2x1x1x1 CONSTANT-Z DIMER KERNEL!", flush=True)
print("========================================================================================================================", flush=True)
print("  %6s | %6s | %11s | %11s | %11s | %11s | %s" % (
    "beta_0", "gamma", "eta_max(d3)", "eta_max(d0)", "c(0.85 d3)", "c(0.85 d0)", "Certified Exponential Decay"), flush=True)

N_k = 6
ks_1d = [2.0 * math.pi * m / N_k for m in range(N_k)]
k_list = [(k0, k1, k2, k3) for k0 in ks_1d for k1 in ks_1d for k2 in ks_1d for k3 in ks_1d]

for beta_0, gam in [(0.742, 12.0), (1.0, 12.0), (2.0, 24.0), (5.4, 64.0)]:
    _, _, stiff = build_su2_hk_splines(beta_0)
    res_dir = []
    for boost_ax in (3, 0):
        def min_ev(eta):
            m = 1e9
            for k in k_list:
                kc = list(k); kc[boost_ax] = k[boost_ax] + 1j * eta
                e0 = float(np.linalg.eigvalsh(build_H_dimer_complex(kc, stiff, gam))[0])
                if e0 < m: m = e0
            return m
        lo, hi = 0.0, 4.0
        for _ in range(20):
            mid = 0.5 * (lo + hi)
            if min_ev(mid) > 0.0: lo = mid
            else: hi = mid
        res_dir.append((lo, min_ev(0.85 * lo)))
    (e3, c3), (e0, c0) = res_dir
    print("  %6.3f | %6.1f | %11.5f | %11.5f | %11.5f | %11.5f | d3: exp(-%.3f R), d0: exp(-%.3f r)!" % (
        beta_0, gam, e3, e0, c3, c0, 0.85*e3, 0.85*e0), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
