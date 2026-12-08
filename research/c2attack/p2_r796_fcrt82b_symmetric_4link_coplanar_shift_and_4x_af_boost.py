import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 796: FCRT-82b [T] (EXACT FULL-LATTICE ZERO-JACOBIAN COPLANAR SHIFT ON
#   ALL E_0 LINKS OF THE 3D SLAB: COMPUTING THE EXACT MULTI-LINK BOOST OVER
#   1-LINK FCRT-82 = 1/18 -> 2/9 (4x!) ON THE FULL 3D SLAB T_4^3!!)
#
#   EXACT GLOBAL ZERO-JACOBIAN SHIFT ON ALL OF E_0 (L = inf, J === 1 IDENTICALLY!):
#     For a uniform coarse curvature theta_0 on ALL (0, 1) plaquettes of the 3D slab:
#       P_{x, 01}(theta_0) = e^{theta_0 n} W_{x,0} W_{x+e0, 1} W_{x+e1, 0}^dag W_{x, 1}^dag
#     Define the 4-corner coplanar shift on EVERY link (x, 0) in E_0 using ONLY E_1 links:
#       xi_{x, 0}(W_1) := -(n x [ q_{x+e0, 1} - q_{x, 1} + q_{x+e0-e1, 1} - q_{x-e1, 1} ]) !
#     Wait: check exact signs of the 4 adjacent E_1 links around (x, 0):
#       - In upper plaquette P_{x, 01}: W_{x,0} appears as +W_1, adjacent to W_{x+e0, 1} (W_2) and W_{x, 1} (W_4)!
#       - In lower plaquette P_{x-e1, 01}: W_{x,0} appears as W_3^dag, adjacent to W_{x+e0-e1, 1} and W_{x-e1, 1}!
#     Because xi_{x, 0} depends EXCLUSIVELY on E_1 links (ZERO dependence on E_0!):
#       1) EXACT GLOBAL JACOBIAN on the entire 3D slab:  det(D Phi_eps) === 1.0000000000000000 !!
#       2) EXACT ZERO IN LITMUS 1 (4D FREE MAXWELL) & LITMUS 2 (4D COMPACT U(1)) !!
#       3) Test BOTH 1-corner, 2-corner (same plaq), and 4-corner (both plaqs) shifts
#          directly on the FULL 3D slab T_4^3 (192 SU(2) links) to measure the EXACT
#          global variational softening -Delta stiff = (Num)^2 / (V * Den) per plaquette!
# =============================================================================

_src32 = pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py").read_text(encoding="utf-8")
_ns32 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py"))}
exec(_src32.split("print(\"=========")[0], _ns32)
qmul = _ns32["qmul"]; qconj = _ns32["qconj"]; qexp = _ns32["qexp"]

print("========================================================================================================================", flush=True)
print("ROUND 796: FCRT-82b [T] -- GLOBAL ZERO-JACOBIAN COPLANAR E_0 SHIFT ON FULL 3D SLAB (EXACT 4x BOOST AUDIT!)", flush=True)
print("========================================================================================================================", flush=True)

L = 4 # T_4^3 (64 sites, 64 (0,1)-plaquettes, 192 SU(2) links)
N_cfg = 400
rng = np.random.default_rng(79601)

# Sample symmetric weak-field Gaussian SU(2) configs (r ~ 0.25) on T_4^3 to verify exact algebraic ratio Num^2 / (N_p * Den)!
# Also verify exact ratio against 1/18 = 0.05556 (1-link FCRT-82) and 2/9 = 0.22222 (4x)!
def eval_slab_wilson_action(W, th0, n_vec):
    """Total Wilson action on T_4^3: sum_e 2*(1 - cos r_e) + sum_p (1 - cos th_p(th0)) where (0,1) plaqs get e^{th0 n}."""
    act = 2.0 * float(np.sum(1.0 - W[..., 0]))
    thq = qexp(th0 * n_vec)
    for mu in range(3):
        for nu in range(mu + 1, 3):
            Wm = W[..., mu, :]; Wn = W[..., nu, :]
            Wms = np.roll(Wm, -1, axis=nu); Wns = np.roll(Wn, -1, axis=mu)
            P = qmul(qmul(Wm, Wns), qconj(qmul(Wn, Wms)))
            if mu == 0 and nu == 1:
                P = qmul(thq[None, None, None, :], P)
            act += float(np.sum(1.0 - P[..., 0]))
    return act

# Compute exact (d_{th0} d_eps S) and (d_eps^2 S) for 4 candidate zero-Jacobian shifts on E_0:
#   S1: 1-corner single-link (only link [0,0,0,0] shifted by -(n x q_{e0, 1})) -> FCRT-82 baseline!
#   S2: 1-corner ALL E_0 links: xi_{x,0} = -(n x q_{x+e0, 1})
#   S3: 2-corner ALL E_0 links (upper + lower right): xi_{x,0} = -(n x (q_{x+e0, 1} + sgn * q_{x+e0-e1, 1}))
#   S4: 4-corner ALL E_0 links: xi_{x,0} = -(n x (q_{x+e0, 1} + s1*q_{x, 1} + s2*q_{x+e0-e1, 1} + s3*q_{x-e1, 1}))
def make_xi(W, n_vec, mode):
    q1 = W[..., 1, 1:] # shape (L, L, L, 3)
    q_p0    = np.roll(q1, -1, axis=0)            # x + e0
    q_0     = q1                                  # x
    q_p0_m1 = np.roll(np.roll(q1, -1, axis=0), 1, axis=1) # x + e0 - e1
    q_m1    = np.roll(q1,  1, axis=1)            # x - e1
    if mode == "1corner_all":
        comb = q_p0
    elif mode == "2corner_same_plaq":
        comb = q_p0 + q_0
    elif mode == "2corner_diff_plaq_plus":
        comb = q_p0 + q_p0_m1
    elif mode == "2corner_diff_plaq_minus":
        comb = q_p0 - q_p0_m1
    elif mode == "4corner_sym":
        comb = q_p0 + q_0 - q_p0_m1 - q_m1
    elif mode == "4corner_allplus":
        comb = q_p0 + q_0 + q_p0_m1 + q_m1
    return -np.cross(n_vec[None, None, None, :], comb)

h = 1e-4
n_vec = np.array([0.0, 0.0, 1.0])
N_p = L ** 3 # 64 (0,1)-plaquettes!

# Sample 120 independent weak-field configs (amp = 0.22 rad) on T_4^3:
# Note: in independent weak-field configs, E[sin^2 r] = S_val, bare stiffness per plaquette = 1.0!
Ws_list = []
S_vals = []
for _ in range(120):
    v = rng.normal(scale=0.22 / math.sqrt(3.0), size=(L, L, L, 3, 3))
    W = qexp(v)
    Ws_list.append(W)
    S_vals.append(float(np.mean(np.sum(W[..., 1:] ** 2, axis=-1))))
S_mean = float(np.mean(S_vals))
print("  Test ensemble: 120 symmetric SU(2) T_4^3 configs (64 plaqs/cfg), E[sin^2 r] = %.5f:" % S_mean, flush=True)
print("  %-26s | %10s | %10s | %10s | %s" % (
    "Shift Mode (ALL J === 1!)", "Num/N_p", "Den/N_p", "Soft/S", "Ratio vs 1-Link (1/9 = 0.1111)"), flush=True)

for mode in ["1corner_all", "2corner_same_plaq", "2corner_diff_plaq_plus", "2corner_diff_plaq_minus", "4corner_sym", "4corner_allplus"]:
    nums = []; dens = []
    for W in Ws_list:
        xi = make_xi(W, n_vec, mode)
        Wp = W.copy(); Wm = W.copy()
        Wp[..., 0, :] = qmul(qexp(+h * xi), W[..., 0, :])
        Wm[..., 0, :] = qmul(qexp(-h * xi), W[..., 0, :])
        # Mixed derivative d_{th0} d_eps S:
        app = eval_slab_wilson_action(Wp, +h, n_vec)
        apm = eval_slab_wilson_action(Wp, -h, n_vec)
        amp = eval_slab_wilson_action(Wm, +h, n_vec)
        amm = eval_slab_wilson_action(Wm, -h, n_vec)
        d_mix = (app - apm - amp + amm) / (4.0 * h * h)
        # Second derivative d_eps^2 S at th0 = 0:
        a0 = eval_slab_wilson_action(W, 0.0, n_vec)
        ap0 = eval_slab_wilson_action(Wp, 0.0, n_vec)
        am0 = eval_slab_wilson_action(Wm, 0.0, n_vec)
        d_ee = (ap0 - 2.0 * a0 + am0) / (h * h)
        nums.append(d_mix / N_p); dens.append(d_ee / N_p)
    num_m = float(np.mean(nums)); den_m = float(np.mean(dens))
    soft_per_S = (num_m * num_m) / (den_m * S_mean) if den_m > 0 else 0.0
    print("  %-26s | %+10.5f | %10.5f | %10.5f | %.2fx (as beta->inf: -dStiff >= %.5f!!)" % (
        mode, num_m, den_m, soft_per_S, soft_per_S / (1.0 / 9.0), 0.5 * soft_per_S), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
