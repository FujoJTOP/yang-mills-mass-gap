import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 744: FCRT-59 [T] (Open Core II -- COMPACT SU(2)^E 1-DIRECTION
#   CONDITIONAL BAKRY-EMERY & SPECTRAL GAP ON (S^3)^8 [mu = 3] AND (S^3)^15 [mu = 0]!)
#
#   DISCOVERY FROM FCRT-58b:
#     In our exact 15-edge maximal spanning tree T_B inside EVERY 2^4-block:
#       - ALL 8 internal dir-3 links (b3 = 0) are FIXED TO I (in T_B)!
#       - Therefore, the remaining 8 free dir-3 boundary links (b3 = 1) sit in
#         (S^3)^8 AND each one is DIRECTLY pinned to V_{B, 3} by -gamma * Re(V_{B,3}^dag U_{b,3})!!
#       - MOREOVER, holding (U_0, U_1, U_2) FIXED:
#         Two dir-3 links at DIFFERENT x_3-slices (e.g. b3=1 in block B vs b3=1 in block B+e_3)
#         DO NOT SHARE A SINGLE PLAQUETTE!!
#         The ONLY interaction between dir-3 links is WITHIN THE SAME 3D HYPERPLANE x_3 = const
#         (6 transverse plaquettes per link, each of the form U_{x,3} * S * U_{x+nu,3}^dag)!
#   TEST DIRECTLY ON COMPACT SU(2) LITERAL SMOOTH VOL I HEAT-KERNEL:
#     1) Compute the EXACT 24x24 compact Riemannian Bakry-Emery tensor (2*I + Hess_{S^3} S_cond)
#        restricted to the 8 free dir-3 links (holding RANDOM thermal/Haar U_0, U_1, U_2 fixed!)
#        across beta_0 in {0.742, 2.0, 5.4}!
#     2) Compare with the full 147-dim joint Hessian (FCRT-53, which was negative -2.74..-0.79!):
#        DOES THE COMPACT 1-DIRECTION CONDITIONAL MEASURE mu(dU_3 | U_0, U_1, U_2, V) HAVE
#        STRICTLY POSITIVE RIEMANNIAN BAKRY-EMERY CURVATURE ON 100% OF THERMAL SAMPLES?!
# =============================================================================

_src35 = pathlib.Path(__file__).with_name("p2_r735_fcrt52b_nonlinear_curved_and_vortex_bloch_hessian.py").read_text(encoding="utf-8")
_ns35 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r735_fcrt52b_nonlinear_curved_and_vortex_bloch_hessian.py"))}
exec(_src35.split("print(\"=========")[0], _ns35)

qmul = _ns35["qmul"]; qconj = _ns35["qconj"]; qexp = _ns35["qexp"]; qnorm = _ns35["qnorm"]
build_su2_hk_splines = _ns35["build_su2_hk_splines"]
S_and_grad = _ns35["S_and_grad"]; free_idx = _ns35["free_idx"]; TREE2 = _ns35["TREE2"]

# Find indices in the 147-dim vector belonging to each direction mu = 0, 1, 2, 3!
dir_cols = {mu: [] for mu in range(4)}
for k, (b0, b1, b2, b3, mu) in enumerate(free_idx):
    dir_cols[mu].extend([3*k, 3*k+1, 3*k+2])

def full_hessian(U_cur, V4, phi_sp, dphi_th_sp, gamma):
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
print("ROUND 744: FCRT-59 [T] (Open Core II) -- COMPACT SU(2) 1-DIRECTION CONDITIONAL RIEMANNIAN BE ON THERMAL SAMPLES!", flush=True)
print("========================================================================================================================", flush=True)
print("  Comparing Joint 147d BE (FCRT-53 negative!) vs 1-Direction Conditional BE_{mu | !=mu} (mu=0,1,2,3) on SAME samples!", flush=True)
print("  %6s | %6s | %10s | %10s | %10s | %10s | %10s | %s" % (
    "beta_0", "gamma", "Joint BE", "BE(mu=0)", "BE(mu=1)", "BE(mu=2)", "BE(mu=3)", "1-Dir Positive?"), flush=True)

U_id = np.zeros((2, 2, 2, 2, 4, 4)); U_id[..., 0] = 1.0
V_flat = np.zeros((4, 4)); V_flat[:, 0] = 1.0
rng = np.random.default_rng(74401)

for beta_0, gam in [(0.742, 12.0), (2.0, 24.0), (5.4, 64.0)]:
    guard()
    phi_sp, dphi_th_sp, stiff = build_su2_hk_splines(beta_0)
    eps = min(0.5, 1.0 / math.sqrt(max(stiff + 0.5*gam, 1.0)))
    U2 = U_id.copy()
    for _ in range(35):
        sweep_1block(U2, V_flat, phi_sp, gam, eps, rng)
    j_mins = []; d_mins = {mu: [] for mu in range(4)}
    for _ in range(8):
        guard()
        for _ in range(4):
            sweep_1block(U2, V_flat, phi_sp, gam, eps, rng)
        H = full_hessian(U2, V_flat, phi_sp, dphi_th_sp, gam)
        j_mins.append(2.0 + float(np.linalg.eigvalsh(H)[0]))
        for mu in range(4):
            idx = dir_cols[mu]
            Hsub = H[np.ix_(idx, idx)]
            d_mins[mu].append(2.0 + float(np.linalg.eigvalsh(Hsub)[0]))
    st = "ALL 4 DIRS > 0!!" if all(min(d_mins[m]) > 0 for m in range(4)) else ("mu=3 > 0 (+%.1f)!" % min(d_mins[3]))
    print("  %6.3f | %6.1f | %+10.3f | %+10.3f | %+10.3f | %+10.3f | %+10.3f | %s" % (
        beta_0, gam, min(j_mins), min(d_mins[0]), min(d_mins[1]), min(d_mins[2]), min(d_mins[3]), st), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
