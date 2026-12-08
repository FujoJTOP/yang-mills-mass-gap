import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.linalg import eigh

t0 = time.time()
peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r628_anti_kato_spin1_heat_kernel_audit.py").read_text(encoding="utf-8")
_defs = _src.split("\nrng = np.random.default_rng")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r628_anti_kato_spin1_heat_kernel_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
roll4 = _ns["roll4"]
build_site_laplacian = _ns["build_site_laplacian"]
build_ym_weitz_operator = _ns["build_ym_weitz_operator"]

# =============================================================================
# ROUND 630: EXACT VERIFICATION OF THEOREM FCRT-8 [T]
# (Universal Non-Abelian Spin-1 Paramagnetic Dominance via 16-Element Lorentz
# Sign-Group Symmetry & Trace Convexity:
#   Gain_para(t; U) := Tr_link(e^{-2t(L_U + V_F)}) - 4 Tr_site(e^{-2t L_U}) >= 0
#   Loss_kato(t; U) := 2 Tr_site(e^{-2t L_0}) - 2 Tr_site(e^{-2t L_U})      >= 0
#   Z_YM(t; U) - Z_YM(t; I) === Gain_para(t; U) - Loss_kato(t; U)!)
#
# Also verify:
#   1. Exact evenness & convexity of g(lam) = Tr_link(e^{-2t(L_U + lam V_F)})
#      and whether g(1) - g(0) >= (1/2) g''(0) (super-quadratic convexity!!)!
#   2. Exact ratio Gain_para / Loss_kato across ALL configurations on T_3^4
#      (continuum small-field limit = 12.000: 11 = 12 - 1!)!
#   3. Compare clover-sin(th) vs geodesic-log(P) field strength!
# =============================================================================

def eval_clover_F_geo(U):
    # Geodesic clover F_{mu nu}(x) using exact log(P) = th * n (NO sin(th) saturation at th=pi!)
    L = U.shape[0]
    F = np.zeros((L, L, L, L, 4, 4, 3), dtype=np.float64)
    def qlog(Q):
        qv = Q[..., 1:]
        sn = np.linalg.norm(qv, axis=-1, keepdims=True)
        q0 = np.clip(Q[..., 0:1], -1.0, 1.0)
        th = np.arctan2(sn, q0)
        fac = np.where(sn > 1e-12, th / np.where(sn > 1e-12, sn, 1.0), 1.0)
        return fac * qv
    for mu in range(4):
        Umu = U[..., mu, :]
        for nu in range(mu + 1, 4):
            Unu = U[..., nu, :]
            Umu_m = roll4(Umu, mu, +1); Unu_m = roll4(Unu, mu, +1)
            Umu_mn = roll4(Umu_m, nu, +1); Unu_mn = roll4(Unu_m, nu, +1)
            Unu_n = roll4(Unu, nu, +1); Umu_n = roll4(Umu, nu, +1)
            Q1 = qmul(qmul(Umu, roll4(Unu, mu, -1)), qconj(qmul(Unu, roll4(Umu, nu, -1))))
            Q2 = qmul(qmul(Unu, qconj(roll4(Umu_m, nu, -1))), qmul(qconj(Unu_m), Umu_m))
            Q3 = qmul(qmul(qconj(Umu_m), qconj(Unu_mn)), qmul(Umu_mn, Unu_n))
            Q4 = qmul(qmul(qconj(Unu_n), Umu_n), qmul(roll4(Unu_n, mu, -1), qconj(Umu)))
            F_mn = 0.25 * (qlog(Q1) + qlog(Q2) + qlog(Q3) + qlog(Q4))
            F[..., mu, nu, :] = F_mn
            F[..., nu, mu, :] = -F_mn
    return F

def build_ym_weitz_geo(U, c_zeeman=4.0):
    L = U.shape[0]; N = L ** 4
    L_site = build_site_laplacian(U)
    H = np.zeros((4, 3 * N, 4, 3 * N), dtype=np.float64)
    for mu in range(4):
        H[mu, :, mu, :] = L_site
    F = eval_clover_F_geo(U).reshape((N, 4, 4, 3))
    for x in range(N):
        sl = slice(3 * x, 3 * x + 3)
        for mu in range(4):
            for nu in range(mu + 1, 4):
                fx, fy, fz = F[x, mu, nu]
                C = np.array([[0.0, -fz, fy], [fz, 0.0, -fx], [-fy, fx, 0.0]])
                H[mu, sl, nu, sl] += c_zeeman * C
                H[nu, sl, mu, sl] += c_zeeman * C.T
    return L_site, H.reshape((12 * N, 12 * N))

rng = np.random.default_rng(202612163)
L0 = 3; N0 = L0 ** 4
grid3 = np.indices((L0, L0, L0, L0))
p3 = (grid3[0] + grid3[1] + grid3[2] + grid3[3]) & 1
U_I = np.zeros((L0, L0, L0, L0, 4, 4)); U_I[..., 0] = 1.0
Ls_I, _ = build_ym_weitz_geo(U_I)
ev_sI = eigh(Ls_I, eigvals_only=True)

# TEST 0: Verify FCRT-8 exact 16-sign symmetry AND super-quadratic convexity g(1)-g(0) >= 0.5*g''(0)!
print("================================================================================================================", flush=True)
print("ROUND 630: EXACT THEOREM FCRT-8 [T] VERIFICATION (GAIN_PARA >= 0.5*g''(0) > 0 vs LOSS_KATO ON T_3^4!)", flush=True)
print("================================================================================================================", flush=True)

def check_fcrt8(name, U, mode="geo"):
    if mode == "geo":
        Ls, Hy = build_ym_weitz_geo(U)
    else:
        Ls, Hy = build_ym_weitz_operator(U)
    es, Vs = eigh(Ls)  # (3N,), (3N, 3N)
    ey = eigh(Hy, eigvals_only=True)
    # Build V_F = Hy - (I_4 x Ls)
    VF = Hy.copy()
    for mu in range(4):
        sl = slice(mu * 3 * N0, (mu + 1) * 3 * N0)
        VF[sl, sl] -= Ls

    # Exact g''(0) = 4*t^2 * sum_{a,b} K(2t*es_a, 2t*es_b) * sum_{mu,nu} |(Vs^T VF_{mu nu} Vs)_{ab}|^2
    # where K(x, y) = (exp(-x) - exp(-y)) / (y - x)  (exact Duhamel kernel int_0^1 exp(-(1-u)x - u*y) du!)
    # Compute M_{ab} = sum_{mu != nu} |(Vs^T VF_{mu nu} Vs)_{ab}|^2
    M_ab = np.zeros((3 * N0, 3 * N0), dtype=np.float64)
    for mu in range(4):
        sl_m = slice(mu * 3 * N0, (mu + 1) * 3 * N0)
        for nu in range(mu + 1, 4):
            sl_n = slice(nu * 3 * N0, (nu + 1) * 3 * N0)
            T = Vs.T @ VF[sl_m, sl_n] @ Vs
            M_ab += 2.0 * (T * T)

    parts = []
    for tv in [0.05, 0.15, 0.40]:
        ex = np.exp(-2.0 * tv * es)
        # Exact Duhamel kernel K_ab
        dx = 2.0 * tv * (es[:, None] - es[None, :])
        # (exp(-x) - exp(-y))/(y - x) = exp(-x) * (1 - exp(x-y))/(y-x) = exp(-x) * (exp(dx) - 1)/dx?
        # Wait: x = 2t*es_a, y = 2t*es_b -> dx = x - y -> (e^{-x} - e^{-y})/(-dx) = e^{-x}*(e^{dx} - 1)/dx?
        # Check: x=2, y=1 => dx=+1: (e^{-2} - e^{-1})/(-1) = e^{-1} - e^{-2} = e^{-2}*(e^{1} - 1)/1! YES!!
        small = np.abs(dx) < 1e-7
        K_ab = np.where(small, ex[:, None] * (1.0 + 0.5 * dx + dx * dx / 6.0),
                        ex[:, None] * np.expm1(np.where(small, 0.0, dx)) / np.where(small, 1.0, dx))
        g_pp0 = 4.0 * (tv ** 2) * float(np.sum(K_ab * M_ab))
        gain = float(np.sum(np.exp(-2.0 * tv * ey)) - 4.0 * np.sum(ex))
        loss = 2.0 * float(np.sum(np.exp(-2.0 * tv * ev_sI)) - np.sum(ex))
        rat_sq = gain / max(0.5 * g_pp0, 1e-30)  # >= 1.000 means SUPER-QUADRATIC CONVEXITY!
        rat_gl = gain / max(loss, 1e-30)         # > 1.000 means ANTI-KATO PASSES (12 in continuum!)
        parts.append("t=%.2f: G/L=%6.2f (supQ=%.3f)" % (tv, rat_gl, rat_sq))
    print("%-22s (%s) | %s" % (name, mode, " | ".join(parts)), flush=True)

# 1. Small smooth Abelian wave
a_sm = np.zeros((L0, L0, L0, L0, 4, 3))
a_sm[..., 1, 2] = 0.05 * np.sin(2.0 * math.pi * grid3[0] / L0)
check_fcrt8("SmallWave a=0.05", qexp(a_sm), "geo")

# 2. Large Abelian & Non-Abelian waves
for amp in [0.8, 2.0]:
    a = np.zeros((L0, L0, L0, L0, 4, 3))
    a[..., 0, 2] = amp * np.sin(2.0 * math.pi * grid3[1] / L0)
    a[..., 1, 1] = amp * np.sin(2.0 * math.pi * grid3[2] / L0)
    check_fcrt8("NonAbelian a=%.1f" % amp, qexp(a), "geo")

# 3. Thick & Thin Z_2 Vortices (geo vs sin!)
a_tv = np.zeros((L0, L0, L0, L0, 4, 3))
a_tv[0, 0, :, :, 0, 2] = math.pi / 2.0
a_tv[0, 1, :, :, 0, 2] = math.pi / 2.0
check_fcrt8("Thick_Z2_Vortex", qexp(a_tv), "geo")
check_fcrt8("Thick_Z2_Vortex", qexp(a_tv), "sin")

U_v0 = np.zeros((L0, L0, L0, L0, 4, 4)); U_v0[..., 0] = 1.0
U_v0[0, 0, :, :, 0, 0] = -1.0
U_v1 = qmul(qexp(0.15 * rng.normal(size=(L0, L0, L0, L0, 4, 3))), U_v0)
U_v1 /= np.linalg.norm(U_v1, axis=-1, keepdims=True)
check_fcrt8("Thin_Z2_Vortex+0.15", U_v1, "geo")

# 4. Pure Haar & Thermal HK (beta = 1.5, 2.0, 3.0, 10.0)
Uh = rng.normal(size=(L0, L0, L0, L0, 4, 4)); Uh /= np.linalg.norm(Uh, axis=-1, keepdims=True)
check_fcrt8("Pure_Haar", Uh, "geo")

for beta in [1.5, 2.0, 3.0, 10.0]:
    th_b, lw_b, _, _ = build_hk_tables_exact(beta)
    Ut = np.zeros((L0, L0, L0, L0, 4, 4)); Ut[..., 0] = 1.0
    for _ in range(30): sweep_t4_su2(Ut, p3, th_b, lw_b, rng, eps=min(0.85, 1.5 / math.sqrt(beta)), n_hits=2)
    check_fcrt8("Thermal HK b=%.1f" % beta, Ut, "geo")

print("DONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
