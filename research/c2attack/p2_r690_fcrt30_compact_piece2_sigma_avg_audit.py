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
# ROUND 690: FCRT-30 — EXACT COMPACT PIECE-2 AUDIT:
#   ln[ Z_{Sigma-avg}^{HK}(V) / Z_{Sigma-avg}^{HK}(I) ]  ON COMPACT SU(2)^E!
#
#   Recall exact compact decomposition (FCRT-23-HK [T]):
#     ln[Z_{even}^{HK}(V) / Z_{even}^{HK}(I)]
#       === ln[Z_{even}^{HK}(V) / Z_{Sigma-avg}^{HK}(V)]   (Piece 1: pure Sigma-odd paramag >= FCRT-29d!)
#         + ln[Z_{Sigma-avg}^{HK}(V) / Z_{Sigma-avg}^{HK}(I)]  (Piece 2: Dia + S^3 curvature tadpole!)
#   Measure Piece 2 directly via exact fixed-u thermodynamic integration in lam in [0, 1]
#   on T_4^4 (m0^2 = 4.0, ZERO ghosts!) across:
#     - LITMUS 2 Compact U(1) Wave (b=2.0)  -> MUST BE 0.00000!
#     - Compact SU(2) AbelianWave (b=0.742, 2.0)
#     - Compact SU(2) Strong Random NonAbelian (b=0.742, 2.0)
#     - Compact SU(2) Maximal HaarPi (b=2.0)!
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r686_fcrt29_compact_haar_shift_variational_theorem.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r686_fcrt29_compact_haar_shift_variational_theorem.py"))}
exec(_defs, _ns)

L = _ns["L"]; grid = _ns["grid"]
qmul = _ns["qmul"]; qconj = _ns["qconj"]; qexp = _ns["qexp"]; qlog = _ns["qlog"]
qsqrt = _ns["qsqrt"]; qnorm = _ns["qnorm"]; build_R = _ns["build_R"]
geodesic_action = _ns["geodesic_action"]; apply_I_V_sigma = _ns["apply_I_V_sigma"]
sweep_compact_sigma_avg = _ns["sweep_compact_sigma_avg"]

def eval_S_sigma_avg_minus_bg(u, A_bg, lam):
    """Exact S_{Sigma-avg}(V(lam), u) - S_geo(V(lam)) at fixed u (for zero-Jacobian fixed-u TI!)."""
    V = qexp(lam * A_bg); Vh = qsqrt(V); Rh = build_R(Vh)
    Up = qmul(qmul(Vh, qexp(u)), Vh)
    Un = qmul(qmul(Vh, qexp(-u)), Vh)
    # 4-sign average over each plaquette (mu, nu) directly (4x faster than 16 global copies, 100% IDENTICAL!)
    s_geo_avg = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            for Um_src in (Up, Un):
                for Un_src in (Up, Un):
                    Um = Um_src[..., mu, :]; Unu = Un_src[..., nu, :]
                    P = qmul(qmul(Um, np.roll(Unu, -1, axis=mu)),
                             qmul(qconj(np.roll(Um, -1, axis=nu)), qconj(Unu)))
                    th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
                    s_geo_avg += 0.125 * float(np.sum(th * th))
    # Sigma-avg S_gf = (1/2) sum_mu ||D_mu^V u_mu||^2
    s_gf_avg = 0.0
    for mu in range(4):
        uf = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], u[..., mu, :])
        ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu), np.roll(u[..., mu, :], 1, axis=mu))
        s_gf_avg += 0.5 * float(np.sum((uf - ub) ** 2))
    return s_geo_avg - geodesic_action(V) + s_gf_avg

def d_S_sigma_avg_dlam(u, A_bg, lam, eps_l=1e-4):
    return (eval_S_sigma_avg_minus_bg(u, A_bg, lam + eps_l) - eval_S_sigma_avg_minus_bg(u, A_bg, lam - eps_l)) / (2.0 * eps_l)

print("========================================================================================================================", flush=True)
print("ROUND 690: FCRT-30 — EXACT COMPACT PIECE-2 AUDIT: ln[Z_{Sigma-avg}^{HK}(V) / Z_{Sigma-avg}^{HK}(I)] (m0^2 = 4.0)!", flush=True)
print("  (Tests whether S^3 geodesic-curvature softening keeps Piece 2 >= 0 even on NonAb & Maximal HaarPi backgrounds!)", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612290)
A_wave = np.zeros((L, L, L, L, 4, 3))
A_wave[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid[0] / L)
S_bg_w = geodesic_action(qexp(A_wave))

A_na = rng.normal(scale=0.5, size=(L, L, L, L, 4, 3))
S_bg_na = geodesic_action(qexp(A_na))

V_pi = qnorm(rng.normal(size=(L, L, L, L, 4, 4)))
A_pi = qlog(V_pi)
S_bg_pi = geodesic_action(qexp(A_pi))

gl_x, gl_w = np.polynomial.legendre.leggauss(4)
lams = 0.5 * (gl_x + 1.0); lwts = 0.5 * gl_w

for label, A_bg, S_bg, u1_only, beta, m2 in [
    ("LITMUS 2 U(1) Wave (b=2.0, m2=4)   ", A_wave, S_bg_w,  True,  2.0,   4.0),
    ("COMPACT SU(2) Wave (b=0.742, m2=4) ", A_wave, S_bg_w,  False, 0.742, 4.0),
    ("COMPACT SU(2) Wave (b=2.0, m2=4)   ", A_wave, S_bg_w,  False, 2.0,   4.0),
    ("COMPACT SU(2) NonAb (b=0.742, m2=4)", A_na,   S_bg_na, False, 0.742, 4.0),
    ("COMPACT SU(2) NonAb (b=2.0, m2=4)  ", A_na,   S_bg_na, False, 2.0,   4.0),
    ("COMPACT SU(2) HaarPi (b=2.0, m2=4) ", A_pi,   S_bg_pi, False, 2.0,   4.0),
]:
    dF2 = 0.0; var_dF2 = 0.0
    for lam, wt in zip(lams, lwts):
        V = qexp(lam * A_bg); Vh = qsqrt(V); Rh = build_R(Vh)
        U_pos = V.copy()
        for _ in range(25): guard(); sweep_compact_sigma_avg(U_pos, V, Vh, Rh, beta, m2, rng, u1_only=u1_only)
        vals = []
        for _ in range(55):
            guard(); sweep_compact_sigma_avg(U_pos, V, Vh, Rh, beta, m2, rng, u1_only=u1_only)
            u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
            vals.append(-beta * d_S_sigma_avg_dlam(u, A_bg, lam))
        m = float(np.mean(vals)); se = float(np.std(vals, ddof=1)) / math.sqrt(len(vals))
        dF2 += wt * m; var_dF2 += (wt * se) ** 2
    se_dF2 = math.sqrt(var_dF2)
    print("  %-36s | S_bg=%7.1f | Piece2 = %+9.3f+/-%.3f (%+6.1fsig) | dBeta_P2 = %+.5f" %
          (label, S_bg, dF2, se_dF2, dF2 / max(se_dF2, 1e-12), dF2 / S_bg), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
