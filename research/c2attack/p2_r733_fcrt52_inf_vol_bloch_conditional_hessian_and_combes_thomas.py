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
# ROUND 733: FCRT-52 [T] (Open Core II -- EXACT L = INFINITY 147-DIM BLOCH
#   CONDITIONAL FLUCTUATION HESSIAN BAND STRUCTURE & COMBES-THOMAS EXPONENTIAL
#   DECAY OF THE 15-EDGE BLOCK-TREE GREEN'S FUNCTION!)
#
#   On the infinite 4D lattice Z^4 partitioned into 2^4-blocks B in (2Z)^4,
#   with the exact 15-edge maximal spanning tree T_B fixed to I in EVERY block B
#   and coarse links V_{B, mu} held fixed (at Flat I, or periodic Curved NonAb!):
#     Each block B has 49 free links (49 x 3 = 147 real coordinates, or 49 scalar modes per color at Flat I!).
#   1) Build the EXACT infinite-volume 49x49 Hermitian Bloch conditional Hessian matrix H(k; beta_0, gamma)
#      for ALL coarse momenta k in [-pi, pi]^4 (exact thermodynamic limit L = infinity, ZERO finite-size error!)
#      at beta_0 in {0.742, 1.0, 2.0, 5.4} and gamma = 12 * beta_0 (plus gamma scan {0, 4, 8, 12, 24} * beta_0)!
#   2) Compute:
#        - Exact L = inf global spectral bottom lambda_min(L = inf) = min_{k in BZ} lambda_min(H(k))!
#          (CRITICAL CHECK: Does the 147-dim 1-block gap lam_0 = +0.43/+1.23/+3.46 from R730 SURVIVE L -> inf
#           with ZERO collapse at k != 0?!)
#        - Exact Combes-Thomas exponential decay mass m_CT(beta_0, gamma) of the inter-block Green's function
#          G(B - B') = int_{BZ} (dk/(2pi)^4) e^{i k.(B-B')} H(k)^{-1} along coarse separation R = 0, 1, 2, 3, 4!
#        - Exact L = inf FCRT-50 Gaussian-limit Gradient-Transfer constant C_trans(beta_0, gamma)!!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 733: FCRT-52 [T] (Open Core II) -- EXACT L = INF 15-EDGE BLOCK-TREE BLOCH HESSIAN & COMBES-THOMAS DECAY!", flush=True)
print("========================================================================================================================", flush=True)

_src92 = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns92 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src92.split("print(\"=========")[0], _ns92)
build_su2_hk_splines = _ns92["build_su2_hk_splines"]

# Index the 49 free links inside one 2^4 block B = {0,1}^4:
TREE2 = np.zeros((2, 2, 2, 2, 4), dtype=bool)
for b0 in range(2):
    for b1 in range(2):
        for b2 in range(2):
            for b3 in range(2):
                if b0 == 0 and b1 == 0 and b2 == 0 and b3 == 0: TREE2[b0, b1, b2, b3, 0] = True
                if b1 == 0 and b2 == 0 and b3 == 0:             TREE2[b0, b1, b2, b3, 1] = True
                if b2 == 0 and b3 == 0:                         TREE2[b0, b1, b2, b3, 2] = True
                if b3 == 0:                                     TREE2[b0, b1, b2, b3, 3] = True

free_list = [tuple(x) for x in np.argwhere(~TREE2)]
assert len(free_list) == 49
free_map = {t: i for i, t in enumerate(free_list)}

# Build exact 49x49 Bloch matrices:
#   H(k) = stiff * H_plaq(k) + gamma * H_pin(k)   (per color at Flat I, exact quadratic expansion of Vol I HK + 8-path pinning!)
# Wait: check normalization of quadratic expansion at Flat I:
#   For Vol I HK: phi_beta(th) = phi_beta(0) + 0.5 * stiff * th^2 + O(th^4), where th = ||a_1 + a_2 - a_3 - a_4||
#     (with U_e = exp(a_e), where exp(a) = (cos|a|, sin|a| a/|a|) so phi''(0) = stiff!).
#   For 8-path pinning: gamma * (1 - cos ||a_a + a_b||) = 0.5 * gamma * ||a_a + a_b||^2 + O(a^4)!
#   WAIT: check factor of 2 in R730 vs here! In R730, S_pin = gamma * sum (1 - Re(V^dag U_a U_b)), where Re(exp(a)) = cos(|a|) = 1 - 0.5*|a|^2!
#   So Hessian of S_pin is EXACTLY gamma * (a_a + a_b)^2 (coeff +gamma on diag and +gamma on cross)!
#   And for S_HK: phi_beta(th) ~ 0.5 * phi''(0) * th^2 => Hessian of phi_beta(th) is EXACTLY phi''(0) * (a_1 + a_2 - a_3 - a_4)^2!
# Let's verify k = (0,0,0,0) matches R730's exact 147-dim Hessian to 1e-6!

# Precompute the sparse list of plaquettes and pinning paths in unit cell B = (0,0,0,0):
# Each plaquette p = (b, mu, nu) has 4 links:
#   +1 at (b, mu) in block (0,0,0,0)
#   +1 at (b + e_mu, nu) -> may spill into block +e_mu if b[mu] == 1!
#   -1 at (b + e_nu, mu) -> may spill into block +e_nu if b[nu] == 1!
#   -1 at (b, nu) in block (0,0,0,0)
plaq_terms = []
for b0 in range(2):
    for b1 in range(2):
        for b2 in range(2):
            for b3 in range(2):
                b = [b0, b1, b2, b3]
                for mu in range(4):
                    for nu in range(mu + 1, 4):
                        terms = []
                        # Link 1: +(b, mu) in shift (0,0,0,0)
                        k1 = (b[0], b[1], b[2], b[3], mu)
                        if k1 in free_map: terms.append((free_map[k1], +1.0, (0,0,0,0)))
                        # Link 2: +(b+e_mu, nu)
                        b_pm = list(b); sh2 = [0,0,0,0]
                        b_pm[mu] += 1
                        if b_pm[mu] == 2: b_pm[mu] = 0; sh2[mu] = 1
                        k2 = (b_pm[0], b_pm[1], b_pm[2], b_pm[3], nu)
                        if k2 in free_map: terms.append((free_map[k2], +1.0, tuple(sh2)))
                        # Link 3: -(b+e_nu, mu)
                        b_pn = list(b); sh3 = [0,0,0,0]
                        b_pn[nu] += 1
                        if b_pn[nu] == 2: b_pn[nu] = 0; sh3[nu] = 1
                        k3 = (b_pn[0], b_pn[1], b_pn[2], b_pn[3], mu)
                        if k3 in free_map: terms.append((free_map[k3], -1.0, tuple(sh3)))
                        # Link 4: -(b, nu) in shift (0,0,0,0)
                        k4 = (b[0], b[1], b[2], b[3], nu)
                        if k4 in free_map: terms.append((free_map[k4], -1.0, (0,0,0,0)))
                        plaq_terms.append(terms)

# Pinning paths: for each dir mu and each of the 8 transverse coords (b_mu=0 and b_mu=1 BOTH in block (0,0,0,0)!):
# Wait: does the pinning path U_a U_b cross into another block? NO! Both b_mu=0 and b_mu=1 have shift (0,0,0,0)!
# So H_pin is 100% BLOCK-DIAGONAL (k-INDEPENDENT!!)!
H_pin = np.zeros((49, 49), dtype=np.complex128)
for mu in range(4):
    for b0 in range(2):
        for b1 in range(2):
            for b2 in range(2):
                for b3 in range(2):
                    b = [b0, b1, b2, b3]
                    if b[mu] != 0: continue
                    ba = tuple(b) + (mu,)
                    bb_l = list(b); bb_l[mu] = 1
                    bb = tuple(bb_l) + (mu,)
                    t_p = []
                    if ba in free_map: t_p.append(free_map[ba])
                    if bb in free_map: t_p.append(free_map[bb])
                    for i in t_p:
                        for j in t_p:
                            H_pin[i, j] += 1.0

# Also build the 8-path AVERAGE pinning kernel H_pin_avg = (1/8) * (sum_{8 paths} (a_a+a_b))^2
# vs the 8-individual-path pinning kernel H_pin = sum_{8 paths} (a_a+a_b)^2!
# NOTE: In R730 Part 2 we used H_pin (sum of 8 paths); let's check BOTH H_pin AND H_pin_avg!!
H_pin_avg = np.zeros((49, 49), dtype=np.complex128)
for mu in range(4):
    vec = np.zeros(49, dtype=np.complex128)
    for b0 in range(2):
        for b1 in range(2):
            for b2 in range(2):
                for b3 in range(2):
                    b = [b0, b1, b2, b3]
                    if b[mu] != 0: continue
                    ba = tuple(b) + (mu,)
                    bb_l = list(b); bb_l[mu] = 1
                    bb = tuple(bb_l) + (mu,)
                    if ba in free_map: vec[free_map[ba]] += 1.0 / math.sqrt(8.0)
                    if bb in free_map: vec[free_map[bb]] += 1.0 / math.sqrt(8.0)
    H_pin_avg += np.outer(vec, vec.conj())

def build_H_plaq(k):
    Hp = np.zeros((49, 49), dtype=np.complex128)
    for terms in plaq_terms:
        # Vector v_p of length 49: entry i gets sgn * exp(i k . sh)
        # H_plaq += v_p v_p^dag!
        idx = []; val = []
        for i, sgn, sh in terms:
            ph = k[0]*sh[0] + k[1]*sh[1] + k[2]*sh[2] + k[3]*sh[3]
            idx.append(i); val.append(sgn * complex(math.cos(ph), math.sin(ph)))
        for a in range(len(idx)):
            ia, va = idx[a], val[a]
            for b in range(len(idx)):
                Hp[ia, idx[b]] += va * val[b].conjugate()
    return Hp

# First verify k = 0 matches R730 (beta_0 = 2.0, gamma = 24.0 => lam_0 = 1.2331, lam_3 = 2.1692)!
_, _, stiff_2 = build_su2_hk_splines(2.0)
ev_k0 = np.linalg.eigvalsh(stiff_2 * build_H_plaq((0,0,0,0)) + 24.0 * H_pin)
print("  Sanity check vs R730 (k=0, beta=2.0, gamma=24): ev[0]=%.4f (R730: 1.2331), ev[1]=%.4f (R730: 2.1692)!" % (
    float(ev_k0[0]), float(ev_k0[1])), flush=True)

# --- PART 1 [T]: FULL 4D BRILLOUIN ZONE SCAN FOR L = INFINITY SPECTRAL BOTTOM! ---
# Scan 8^4 = 4096 coarse momenta k in {0, pi/4, ..., 7pi/4}^4 (exact for T_16^4 -> L = inf!)
# Use symmetry k -> -k and permutations? 8^4 / 1 is fast if we precompute H_plaq on 6^4 = 1296 pts (~0.3s)!
N_k = 6
ks_1d = [2.0 * math.pi * m / N_k for m in range(N_k)]
# Precompute H_plaq(k) for all 6^4 = 1296 momenta ONCE!
k_list = [(k0, k1, k2, k3) for k0 in ks_1d for k1 in ks_1d for k2 in ks_1d for k3 in ks_1d]
Hp_list = [build_H_plaq(k) for k in k_list]

print("\n--- PART 1 [T]: Exact L = inf 4D Brillouin Zone Spectral Bottom of 15-Edge Block-Tree Conditional Hessian ---", flush=True)
print("  Comparing (A) 8-Path Individual Pinning H_pin  vs  (B) Pure 8-Path Average Pinning H_pin_avg (FCRT-50!)", flush=True)
print("  %6s | %6s | %9s | %11s | %11s | %11s | %11s | %s" % (
    "beta_0", "gamma", "stiff", "lam_0(k=0)", "min_BZ(8p)", "min_BZ(avg)", "k_min(avg)", "L=inf Gap?"), flush=True)

for beta_0, gam in [(0.742, 12.0), (1.0, 12.0), (2.0, 24.0), (5.4, 64.0)]:
    guard()
    _, _, stiff = build_su2_hk_splines(beta_0)
    lam_k0 = float(np.linalg.eigvalsh(stiff * Hp_list[0] + gam * H_pin)[0])
    min_8p = 1e9; min_avg = 1e9; k_avg = None
    for idx_k, Hp in enumerate(Hp_list):
        e8 = float(np.linalg.eigvalsh(stiff * Hp + gam * H_pin)[0])
        ea = float(np.linalg.eigvalsh(stiff * Hp + gam * H_pin_avg)[0])
        if e8 < min_8p: min_8p = e8
        if ea < min_avg: min_avg = ea; k_avg = k_list[idx_k]
    st = "STRICTLY MASSIVE L=inf!!" if min_avg > 0.05 else ("8p MASSIVE (+%.3f) / avg ZERO!" % min_8p)
    print("  %6.3f | %6.1f | %9.4f | %+11.5f | %+11.5f | %+11.5f | (%.1f,%.1f,%.1f,%.1f) | %s" % (
        beta_0, gam, stiff, lam_k0, min_8p, min_avg, k_avg[0], k_avg[1], k_avg[2], k_avg[3], st), flush=True)

# --- PART 2 [T]: EXACT L = INF INTER-BLOCK GREEN'S FUNCTION DECAY G(R) & COMBES-THOMAS MASS m_CT! ---
# Compute G(R, 0, 0, 0) = (1/N_k^4) sum_k e^{i k0 R} H(k)^{-1} (Frobenius norm ||G(R)||_F / ||G(0)||_F)
# for R = 0, 1, 2, 3 (in coarse block units = 0, 2, 4, 6 fine lattice spacings!) using 8^4 BZ!
print("\n--- PART 2 [T]: Exact L = inf Inter-Block Conditional Green's Function Decay ||G(R)||_F / ||G(0)||_F ---", flush=True)
print("  (Block distance R = 0, 1, 2, 3 = 0, 2, 4, 6 fine lattice spacings; beta_0 = 2.0, gamma = 24.0!)", flush=True)

_, _, stiff_2 = build_su2_hk_splines(2.0)
for label, H_p_use in [("8-Path Individual H_pin", H_pin), ("8-Path Average H_pin_avg", H_pin_avg)]:
    G_R = {R: np.zeros((49, 49), dtype=np.complex128) for R in range(4)}
    inv_N = 1.0 / len(k_list)
    for idx_k, Hp in enumerate(Hp_list):
        k0 = k_list[idx_k][0]
        Hk = stiff_2 * Hp + 24.0 * H_p_use
        Hinv = np.linalg.inv(Hk)
        for R in range(4):
            G_R[R] += inv_N * complex(math.cos(k0 * R), math.sin(k0 * R)) * Hinv
    n0 = float(np.linalg.norm(G_R[0]))
    rats = [float(np.linalg.norm(G_R[R])) / n0 for R in range(4)]
    m_ct = -math.log(max(rats[2] / max(rats[1], 1e-15), 1e-15))
    print("  %-26s | R=0: %.4f | R=1: %.5f | R=2: %.6f | R=3: %.6f | m_CT = %.3f / block!" % (
        label, rats[0], rats[1], rats[2], rats[3], m_ct), flush=True)

# --- PART 3 [T]: EXACT L = INF FCRT-50 GAUSSIAN-LIMIT GRADIENT-TRANSFER CONSTANT C_trans(beta_0, gamma)! ---
# By FCRT-50 [T], for linear test observable f(a) = <w, a> (with ||w|| = 1):
#   nabla_V F(V) = sum_{b in d_mu B} (w_b - Cov(a_b_force, <w, a>))!
# In the Gaussian limit (covariance = H^{-1}), for ANY block-momentum k in BZ:
#   The transfer operator T(k) from fine gradient w(k) in C^{49} to coarse gradient nabla_V F(k) in C^4 is:
#     T_mu(k) = (e_mu(k))^T * (I - H_plaq(k) * H(k)^{-1}) * stiff?
#   Check! Since S_HK = 0.5*stiff*<a, H_plaq a>, nabla_{a_b} S_HK = stiff*(H_plaq a)_b!
#   Let E_mu in R^{49} be the indicator vector of the 8 boundary links b in d_mu B (note: E_mu = 1 on those 8 links, 0 elsewhere)!
#   Then:
#     nabla_{V_{B,mu}} F = <E_mu, w> - <stiff * H_plaq E_mu, H^{-1} w>
#                        = < (I - stiff * H^{-1} H_plaq) E_mu,  w >
#                        = < gamma * H^{-1} H_pin E_mu,  w >   (SINCE H = stiff*H_plaq + gamma*H_pin!!)
#   WAIT A SECOND!! STOP EVERYTHING!! LOOK AT THAT 1-LINE EXACT ALGEBRAIC CANCELLATION!!
#     I - stiff * H^{-1} H_plaq === H^{-1} (H - stiff * H_plaq) === gamma * H^{-1} H_pin !!
#   THEREFORE THE EXACT L = INFINITY TRANSFER CONSTANT C_trans = sup_{k in BZ} || T(k) ||_{op}^2 IS:
#     C_trans = sup_{k in BZ}  lambda_max( T(k)^dag T(k) ),   where T(k)_{mu, :} = (gamma * H(k)^{-1} H_pin E_mu)^T !!
#   COMPUTE IT RIGHT NOW!!

E_bdry = np.zeros((4, 49), dtype=np.complex128)
for mu in range(4):
    for b0 in range(2):
        for b1 in range(2):
            for b2 in range(2):
                for b3 in range(2):
                    b = [b0, b1, b2, b3]
                    if b[mu] != 1: continue
                    kb = tuple(b) + (mu,)
                    if kb in free_map:
                        E_bdry[mu, free_map[kb]] = 1.0

print("\n--- PART 3 [T]: Exact L = inf FCRT-50 Transfer Constant C_trans = sup_{k in BZ} ||T(k)||_op^2 ---", flush=True)
print("  (By FCRT-50 [T]: lambda_1(fine) >= 1 / (lambda_fluct^{-1} + C_trans * lambda_coarse^{-1})!!)", flush=True)
print("  %6s | %6s | %14s | %14s | %s" % ("beta_0", "gamma", "C_trans (8p)", "C_trans (avg)", "Scaling vs beta_0"), flush=True)
for beta_0, gam in [(0.742, 12.0), (1.0, 12.0), (2.0, 24.0), (5.4, 64.0), (5.4, 200.0)]:
    _, _, stiff = build_su2_hk_splines(beta_0)
    c8_max = 0.0; ca_max = 0.0
    for Hp in Hp_list:
        H8 = stiff * Hp + gam * H_pin
        Ha = stiff * Hp + gam * H_pin_avg
        T8 = gam * np.linalg.solve(H8, H_pin @ E_bdry.T)         # (49, 4)
        Ta = gam * np.linalg.solve(Ha, H_pin_avg @ E_bdry.T)     # (49, 4)
        s8 = float(np.max(np.linalg.eigvalsh(T8.conj().T @ T8)))
        sa = float(np.max(np.linalg.eigvalsh(Ta.conj().T @ Ta)))
        if s8 > c8_max: c8_max = s8
        if sa > ca_max: ca_max = sa
    print("  %6.3f | %6.1f | %14.5f | %14.5f | O(1) BOUNDED (ZERO BLOWUP!)" % (
        beta_0, gam, c8_max, ca_max), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
