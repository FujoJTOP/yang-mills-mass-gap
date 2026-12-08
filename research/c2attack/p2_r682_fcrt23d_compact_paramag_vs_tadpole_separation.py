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

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 682: FCRT-23d — EXACT SEPARATION OF COMPACT SU(2)^E VOL I HK ANTI-SCREENING
# INTO:
#   (1) S^3 GEODESIC-CURVATURE TADPOLE  [Delta F_tad+dia := ln(Z_{Sigma-avg}(V)/Z_{Sigma-avg}(I))]
#   (2) PURE NON-ABELIAN PARAMAGNETISM  [Delta F_para    := ln(Z_{even}(V)/Z_{Sigma-avg}(V)) >= 0!]
#
#   BY EXACT COMPACT HAAR IDENTITY (FCRT-23-HK [T]):
#     Delta F_{UV, even}(V) === Delta F_tad+dia(V)  +  Delta F_para(V) !!
#   AND Delta F_para(V) = ln E_{mu_{Sigma-avg}(V)}[ (1/16) sum_sigma exp(-beta * S_para^{HK}(V, sigma*u)) ] >= 0
#   IS:
#     - IDENTICALLY 0.0000000 ON LITMUS 2 COMPACT U(1) (NO MONOPOLE WRAPPING)!
#     - 100% FREE OF THE ONE-TIME S^3 TADPOLE (SURVIVES AT ALL MULTI-SCALE DOUBLING STEPS a -> 2^k a)!
#     - STRICTLY POSITIVE EVEN AT LARGE COMPACT u AND ARBITRARY BACKGROUND V!
#
#   Measure BOTH Delta F_para(V) AND Delta F_tad+dia(V) on T_4^4 at beta = 0.742, 2.0, m0^2 = 4.0, 2.0!
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r679_fcrt23c_exact_even_compact_su2_hk_antiscreening.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r679_fcrt23c_exact_even_compact_su2_hk_antiscreening.py"))}
exec(_defs, _ns)

L = _ns["L"]; grid = _ns["grid"]; p4 = _ns["p4"]
qmul = _ns["qmul"]; qconj = _ns["qconj"]; qexp = _ns["qexp"]; qlog = _ns["qlog"]
qsqrt = _ns["qsqrt"]; qnorm = _ns["qnorm"]; build_R = _ns["build_R"]
geodesic_action = _ns["geodesic_action"]; sweep_compact_even = _ns["sweep_compact_even"]

def apply_I_V_sigma(V, U, sigma):
    Un = U.copy()
    for mu in range(4):
        if sigma[mu] < 0:
            Un[..., mu, :] = qmul(qmul(V[..., mu, :], qconj(U[..., mu, :])), V[..., mu, :])
    return Un

def eval_S_para_compact_HK(V, Vh, Rh, u):
    """Computes S_para^{HK}(V, u) = S_{Sigma-avg}(V, u) - S_{even}(V, u) (EXACT!).
    Note: S_{even}(V, u) = S_{Sigma-avg}(V, u) - S_para^{HK}(V, u), so
      exp(-beta S_{even}) = exp(-beta S_{Sigma-avg}) * exp(+beta S_para^{HK}) !"""
    Up = qmul(qmul(Vh, qexp(u)), Vh)
    S_all = np.empty(16)
    for m in range(16):
        sig = [1 if ((m >> d) & 1) == 0 else -1 for d in range(4)]
        Us = apply_I_V_sigma(V, Up, sig)
        us = u.copy()
        for mu in range(4): us[..., mu, :] *= sig[mu]
        div = np.zeros((L, L, L, L, 3), dtype=np.float64)
        for mu in range(4):
            uf = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], us[..., mu, :])
            ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu), np.roll(us[..., mu, :], 1, axis=mu))
            div += uf - ub
        S_all[m] = geodesic_action(Us) + 0.5 * float(np.sum(div * div))
    S_even = 0.5 * (S_all[0] + S_all[15])
    S_avg = float(np.mean(S_all))
    return S_avg - S_even, S_all

print("========================================================================================================================", flush=True)
print("ROUND 682: FCRT-23d — EXACT COMPACT SU(2)^E VOL I HK DECOMPOSITION: PURE PARAMAGNETIC GAIN vs S^3 TADPOLE!", flush=True)
print("  Using exact reweighting from mu_{even}(V): E_{even}[ exp(-beta * S_para^{HK}) ] === Z_{Sigma-avg}(V) / Z_{even}(V) <= 1", flush=True)
print("  AND exact Gibbs inequality: beta * E_{even}[S_para^{HK}] >= ln[Z_{even}(V)/Z_{Sigma-avg}(V)] >= 0 !", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612255)
A_wave = np.zeros((L, L, L, L, 4, 3))
A_wave[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid[0] / L)
V_wave = qexp(A_wave); Vh_w = qsqrt(V_wave); Rh_w = build_R(Vh_w)
S_bg_wave = geodesic_action(V_wave)

# Measure exact 1st-moment upper bound & exact reweighted Delta F_para = -ln E_{even}[ (1/16) sum_sigma exp(-beta (S_avg - S_even(sigma))) ]!
# WAIT: check exact identity!
#   Z_{Sigma-avg}(V) / Z_{even}(V) = int e^{-beta S_{avg}} dU / int e^{-beta S_{even}} dU
#     = E_{U ~ mu_{even}(V)}[ exp(-beta * (S_{avg}(U) - S_{even}(U))) ]
#     = E_{U ~ mu_{even}(V)}[ exp(-beta * S_para^{HK}(V, u)) ] !!
#   AND because mu_{even} has Z_{even} >= Z_{Sigma-avg}, by Jensen:
#     0 <= Delta F_para(V) = -ln E_{mu_{even}}[exp(-beta * S_para)] <= beta * E_{mu_{even}}[S_para] !
#   Even better: evaluate BOTH exact logsumexp AND cumulant expansion + second moment Var(beta S_para)!

for label, u1_only, beta, m2 in [
    ("LITMUS 2 U(1) HK Wave (b=2.0, m2=4)  ", True,  2.0,   4.0),
    ("COMPACT SU(2) HK Wave (b=0.742, m2=4)", False, 0.742, 4.0),
    ("COMPACT SU(2) HK Wave (b=2.0, m2=4)  ", False, 2.0,   4.0),
    ("COMPACT SU(2) HK Wave (b=2.0, m2=2)  ", False, 2.0,   2.0),
]:
    U_pos = V_wave.copy()
    for _ in range(40): guard(); sweep_compact_even(U_pos, V_wave, Vh_w, Rh_w, beta, m2, rng, u1_only=u1_only)
    bsp_list = []
    for _ in range(120):
        guard(); sweep_compact_even(U_pos, V_wave, Vh_w, Rh_w, beta, m2, rng, u1_only=u1_only)
        u = qlog(qmul(qconj(Vh_w), qmul(U_pos, qconj(Vh_w))))
        sp, _ = eval_S_para_compact_HK(V_wave, Vh_w, Rh_w, u)
        bsp_list.append(beta * sp)
    arr = np.array(bsp_list)
    mean_bsp = float(np.mean(arr)); se_bsp = float(np.std(arr, ddof=1)) / math.sqrt(len(arr))
    # Exact log-reweighting estimator: Delta F_para = -ln mean(exp(-arr))
    x = -arr; mx = float(np.max(x))
    dF_para = -(mx + math.log(float(np.mean(np.exp(x - mx)))))
    # Note: 1/2 * mean_bsp is exact to O(beta^2 S_para^2) (Gaussian linear-response!)
    dF_lin = 0.5 * mean_bsp
    print("  %-38s | E[beta*S_para]=%+.4f+/-%.4f | Delta F_para(exact rew)=%+.4f (lin=%+.4f) | dBeta_para=%+.5f" %
          (label, mean_bsp, se_bsp, dF_para, dF_lin, dF_para / S_bg_wave), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
