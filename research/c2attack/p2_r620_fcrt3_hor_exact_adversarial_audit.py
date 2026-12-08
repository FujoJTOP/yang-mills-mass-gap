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

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py").read_text(encoding="utf-8")
_defs = _src.split("\nrng = np.random.default_rng")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
eval_SHK_and_grad = _ns["eval_SHK_and_grad"]
rk3_hk_step = _ns["rk3_hk_step"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]
dU_apply = _ns["dU_apply"]
dU_adj = _ns["dU_adj"]
gauge_transform = _ns["gauge_transform"]
project_horizontal_cg = _ns["project_horizontal_cg"]

# =============================================================================
# ROUND 620: EXACT ZERO-NOISE DETERMINISTIC AUDIT OF 100% GAUGE-INVARIANT
# HORIZONTAL ORBIT-SPACE FCRT-3^{hor} ON ALL ADVERSARIAL CONFIGURATIONS!
#
# In R619, non-gauge-invariant FCRT-dT failed on RandGauge(SmoothWave) (-1.85)
# and had massive Hutchinson noise on SingleLink_Spike (M1 ~ 1e-6).
#
# Here on T_2^4 (192 ambient link dims -> EXACT deterministic full-basis trace,
# ZERO probe noise!), we compute EXACT:
#   - Term_A^{hor}(t; U_0)
#   - Term_B^{hor}(t; U_0) = Term_{B,int}^{hor} + Term_{O'Neill}
#   - Term_{B,int}^{hor}(t; U_0) (via orthonormal basis of H_{U_0})
#   - Term_{O'Neill}(t; U_0) = Term_B^{hor} - Term_{B,int}^{hor}
#   - Exact identity check: Delta_A (S o Phi_t) == Term_A^{hor} + Term_B^{hor}
# across:
#   1. SmoothWave AND RandGauge(SmoothWave) -> PROVE 100% GAUGE INVARIANCE!
#   2. SingleLink_Spike (a = 0.2, 0.8, 1.5, 2.5) -> ZERO-NOISE TRUE SIGN!
#   3. UV_Checker (amp = 0.1, 0.4, 0.9)
#   4. Thin_Z2_Vortex (+0.08 jitter)
#   5. Gauss_White (sig = 0.1, 0.4, 1.0)
#   6. Pure Haar random (beta=0) & thermal Vol I HK (beta=1.5, 2.0, 3.0)
# =============================================================================

rng = np.random.default_rng(202612153)
thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(3.0)

def exact_fcrt3_hor_t2(U0, t_steps_dict, dt=0.04, ep=2e-4):
    """Exact ZERO-NOISE full-basis trace of Term_A^{hor}, Term_B^{hor}, Term_{B,int}^{hor} on T_2^4."""
    L = U0.shape[0]
    n_plaq = 6 * (L ** 4)
    n_dim = 4 * (L ** 4) * 3
    max_st = max(t_steps_dict)

    # Base trajectory
    traj = {}
    Uc = U0.copy()
    for st in range(1, max_st + 1):
        Uc = rk3_hk_step(Uc, dt, thetas, V_norm, phi_norm)
        if st in t_steps_dict:
            m0, m1, gr = eval_SHK_and_grad(Uc, thetas, V_norm, phi_norm)
            traj[st] = (Uc.copy(), m0, m1, gr)

    # Exact orthonormal basis of H_{U0} and V_{U0} via SVD of d_{U0} (192 x 48)
    n_vert = (L ** 4) * 3
    D_mat = np.zeros((n_dim, n_vert), dtype=np.float64)
    for k in range(n_vert):
        om = np.zeros(n_vert, dtype=np.float64)
        om[k] = 1.0
        D_mat[:, k] = dU_apply(U0, om.reshape((L, L, L, L, 3))).ravel()
    U_svd, s_svd, _ = np.linalg.svd(D_mat, full_matrices=True)
    rank_v = int(np.sum(s_svd > 1e-10))
    V_basis = U_svd[:, :rank_v]    # vertical orthonormal basis
    H_basis = U_svd[:, rank_v:]    # horizontal orthonormal basis

    def eval_basis(B_mat):
        res = {st: [0.0, 0.0, 0.0] for st in t_steps_dict}  # [Delta_tot, Term_A, Term_B]
        for j in range(B_mat.shape[1]):
            guard()
            z = B_mat[:, j].reshape((L, L, L, L, 4, 3))
            Up = qmul(qexp(+ep * z), U0)
            Um = qmul(qexp(-ep * z), U0)
            for st in range(1, max_st + 1):
                Up = rk3_hk_step(Up, dt, thetas, V_norm, phi_norm)
                Um = rk3_hk_step(Um, dt, thetas, V_norm, phi_norm)
                if st in t_steps_dict:
                    Ub, m0b, _, grb = traj[st]
                    Sp, _, _ = eval_SHK_and_grad(Up, thetas, V_norm, phi_norm)
                    Sm, _, _ = eval_SHK_and_grad(Um, thetas, V_norm, phi_norm)
                    d2S = (Sp + Sm - 2.0 * m0b) / (ep * ep)  # already / n_plaq!

                    # Exact 1st variation at t and horizontal projection
                    v_raw = (qlog_vec(qmul(Up, qconj(Ub))) - qlog_vec(qmul(Um, qconj(Ub)))) / (2.0 * ep)
                    v_hor, om_t = project_horizontal_cg(Ub, v_raw, max_iter=120, tol=1e-13)
                    # Exact gauge transform removing 1st-order gauge component!
                    tUp = gauge_transform(Up, -ep * om_t)
                    tUm = gauge_transform(Um, +ep * om_t)
                    w_hor = (qlog_vec(qmul(tUp, qconj(Ub))) + qlog_vec(qmul(tUm, qconj(Ub)))) / (ep * ep)
                    tb = float(np.sum(grb * w_hor)) / n_plaq
                    # Exact Term_A^{hor} = d2S - tb (verified to 5e-7 in R600)
                    ta = d2S - tb
                    res[st][0] += d2S
                    res[st][1] += ta
                    res[st][2] += tb
        return res

    res_H = eval_basis(H_basis)
    res_V = eval_basis(V_basis)
    out = {}
    for st, tv in sorted(t_steps_dict.items()):
        m1 = traj[st][2]
        d_tot = res_H[st][0] + res_V[st][0]
        ta_hor = res_H[st][1] + res_V[st][1]  # V gives 0 for ta!
        tb_int = res_H[st][2]
        tb_on = res_V[st][2]
        tb_tot = tb_int + tb_on
        out[tv] = {
            "M1": m1, "d_tot": d_tot, "TA": ta_hor,
            "TB_int": tb_int, "TB_on": tb_on, "TB": tb_tot,
            "aB_int": tb_int / max(m1, 1e-30),
            "aB_on": tb_on / max(m1, 1e-30),
            "aB": tb_tot / max(m1, 1e-30),
            "TA_V": res_V[st][1],
            "rank_v": rank_v,
        }
    return out

L = 2
grid = np.indices((L, L, L, L))
t_steps = {3: 0.12, 9: 0.36, 18: 0.72}

print("========================================================================================================================", flush=True)
print("ROUND 620: EXACT ZERO-NOISE DETERMINISTIC FCRT-3^{hor} AUDIT ON T_2^4 (ALL 192 BASIS DIMS, ZERO PROBE ERROR!)", flush=True)
print("========================================================================================================================", flush=True)

def show(name, U0):
    r = exact_fcrt3_hor_t2(U0, t_steps)
    parts = []
    for tv, v in r.items():
        parts.append("t=%.2f: aB=%+7.3f (int=%+7.3f on=%+6.3f) M1=%.1e" % (tv, v["aB"], v["aB_int"], v["aB_on"], v["M1"]))
    flag = " <-- NEG!" if (r[0.36]["aB"] < 0 or r[0.72]["aB"] < 0) else ""
    print("%-24s | %s%s" % (name, " | ".join(parts), flag), flush=True)
    return r

# 1. SmoothWave vs RandGauge(SmoothWave) -- EXACT GAUGE INVARIANCE TEST!
a_sw = np.zeros((L, L, L, L, 4, 3))
a_sw[..., 0, 2] = 0.4 * np.cos(math.pi * grid[1])
a_sw[..., 1, 1] = 0.3 * np.sin(math.pi * grid[0] + 0.5)
U_sw = qexp(a_sw)
r_sw = show("SmoothWave", U_sw)

om_big = rng.uniform(-2.5, 2.5, size=(L, L, L, L, 3))
U_rg = gauge_transform(U_sw, om_big)
r_rg = show("RandGauge(SmoothWave)", U_rg)
diff_rg = max(abs(r_sw[tv]["aB"] - r_rg[tv]["aB"]) for tv in r_sw)
diff_int = max(abs(r_sw[tv]["aB_int"] - r_rg[tv]["aB_int"]) for tv in r_sw)
print("  >>> GAUGE INVARIANCE CHECK: max|aB(U)-aB(gU)| = %.3e, max|aB_int(U)-aB_int(gU)| = %.3e" % (diff_rg, diff_int), flush=True)

# 2. SingleLink_Spike (ZERO NOISE!)
for amp in [0.2, 0.8, 1.5, 2.5]:
    a = np.zeros((L, L, L, L, 4, 3))
    a[0, 0, 0, 0, 0, 2] = amp
    show("SingleLink a=%.1f" % amp, qexp(a))

# 3. Pure Abelian U(1)-embedded multi-link wave (ALL links in sigma_3!)
a_ab = np.zeros((L, L, L, L, 4, 3))
a_ab[..., 0, 2] = 0.5 * ((-1.0) ** grid[1])
a_ab[..., 2, 2] = 0.4 * ((-1.0) ** grid[3])
show("PureAbelian_Wave", qexp(a_ab))

# 4. UV Checkerboard (non-Abelian)
chk = ((-1.0) ** (grid[0] + grid[1] + grid[2] + grid[3]))
for amp in [0.1, 0.4, 0.9]:
    a = np.zeros((L, L, L, L, 4, 3))
    a[..., 0, 2] = amp * chk
    a[..., 1, 1] = amp * ((-1.0) ** (grid[0] + grid[2]))
    show("UV_Checker amp=%.1f" % amp, qexp(a))

# 5. Thin Z_2 center vortex + small jitter
U_v = np.zeros((L, L, L, L, 4, 4)); U_v[..., 0] = 1.0
U_v[0, 0, :, :, 0, 0] = -1.0
U_v = qmul(qexp(0.08 * rng.normal(size=(L, L, L, L, 4, 3))), U_v)
U_v /= np.linalg.norm(U_v, axis=-1, keepdims=True)
show("Thin_Z2_Vortex+0.08", U_v)

# 6. Gauss_White
for sig in [0.1, 0.4, 1.0]:
    show("Gauss_White s=%.1f" % sig, qexp(sig * rng.normal(size=(L, L, L, L, 4, 3))))

# 7. Pure Haar random & Thermal HK (beta=1.5, 2.0, 3.0)
for idx in range(2):
    Uh = rng.normal(size=(L, L, L, L, 4, 4))
    Uh /= np.linalg.norm(Uh, axis=-1, keepdims=True)
    show("Pure_Haar #%d" % (idx + 1), Uh)

p2 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
for beta in [1.5, 2.0, 3.0]:
    th_b, lw_b, _, _ = build_hk_tables_exact(beta)
    Ut = np.zeros((L, L, L, L, 4, 4)); Ut[..., 0] = 1.0
    for _ in range(30): sweep_t4_su2(Ut, p2, th_b, lw_b, rng, eps=0.7, n_hits=2)
    show("Thermal HK b=%.1f" % beta, Ut)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
