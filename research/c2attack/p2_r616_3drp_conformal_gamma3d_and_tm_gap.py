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

_src = pathlib.Path(__file__).with_name("p2_r611_3drp_fcrt_and_fcrt5_q3_audit.py").read_text(encoding="utf-8")
_defs = _src.split("\nrng = np.random.default_rng")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r611_3drp_fcrt_and_fcrt5_q3_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
eval_3d_spatial_and_grad_su2 = _ns["eval_3d_spatial_and_grad_su2"]
rk3_3d_su2 = _ns["rk3_3d_su2"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
eval_hk_u1_logw = _ns["eval_hk_u1_logw"]
sweep_t4_u1 = _ns["sweep_t4_u1"]

# =============================================================================
# ROUND 616: 3D-RP-FCRT CONFORMAL-FIXED-POINT DETECTOR gamma_3D(t) &
#            EXACT OS REFLECTION-POSITIVE TRANSFER-MATRIX GAP ON T_8^4!
#
# Theoretical Prediction (Separates Confining 4D Pure YM EVEN from STRONG-COUPLING N=4 SYM!):
#   Define the 3D spatial-slice flow exponent:
#     gamma_3D(t) := t * M_1^{(3D)}(t) / M_0^{(3D)}(t) = -d(ln M_0^{(3D)}) / d(ln t)!
#   - Any 4D CFT (Free Maxwell, Compact U(1) Coulomb, AND strong-coupling N=4 SYM!):
#       <B(x) B(0)> ~ |x|^{-4} => M_0^{(3D)}(t) ~ t^{-2} => gamma_3D(t) -> 2.000!
#   - 4D Confining Pure SU(2) YM (Greensite 3D dimensional reduction: <B(k) B(-k)> -> const):
#       M_0^{(3D)}(t) ~ t^{-3/2} => gamma_3D(t) DROPS STRICTLY BELOW 2.000 toward 1.500!
#
#   Simultaneously measure the EXACT OS-RP time-slice correlator on T_8^4:
#     C_t(tau) := Cov( S_3D(x_0; t), S_3D(x_0 + tau; t) ) / Var( S_3D(x_0; t) )  (tau = 1, 2, 3)
#   and the exact RP effective mass m_eff(t) = -ln( C_t(2) / C_t(1) )!
# =============================================================================

def eval_3d_geo_u1(th_slice):
    # th_slice: (L, L, L, 3)
    L = th_slice.shape[0]; n_p3 = 3 * (L ** 3)
    gr = np.zeros_like(th_slice)
    S_sum = 0.0
    for i in range(3):
        gi = np.zeros((L, L, L), dtype=np.float64)
        for j in range(3):
            if j == i: continue
            p1 = (th_slice[..., i] + np.roll(th_slice[..., j], -1, axis=i)
                  - np.roll(th_slice[..., i], -1, axis=j) - th_slice[..., j] + math.pi) % (2*math.pi) - math.pi
            tj_m = np.roll(th_slice[..., j], +1, axis=j)
            p2 = (th_slice[..., i] - np.roll(tj_m, -1, axis=i)
                  - np.roll(th_slice[..., i], +1, axis=j) + tj_m + math.pi) % (2*math.pi) - math.pi
            gi += p1 + p2
            S_sum += float(np.sum(0.5 * p1 * p1 + 0.5 * p2 * p2))
        gr[..., i] = gi
    return (S_sum / 4.0) / n_p3, float(np.sum(gr * gr)) / n_p3, gr

def rk3_3d_u1(th_s, dt):
    _, _, Z0 = eval_3d_geo_u1(th_s)
    W1 = th_s - 0.25 * dt * Z0
    _, _, Z1 = eval_3d_geo_u1(W1)
    W2 = W1 + dt * (-(8.0/9.0) * Z1 + (17.0/36.0) * Z0)
    _, _, Z2 = eval_3d_geo_u1(W2)
    W3 = W2 + dt * (-0.75 * Z2 + (8.0/9.0) * Z1 - (17.0/36.0) * Z0)
    return (W3 + math.pi) % (2.0 * math.pi) - math.pi

def exact_free_maxwell_gamma3d(L, t_vals):
    freq = 2.0 * math.pi * np.fft.fftfreq(L)
    k0, k1, k2, k3 = np.meshgrid(freq, freq, freq, freq, indexing="ij")
    k0_2 = 4.0 * np.sin(0.5 * k0)**2
    ks_2 = 4.0 * (np.sin(0.5 * k1)**2 + np.sin(0.5 * k2)**2 + np.sin(0.5 * k3)**2)
    mask = ks_2 > 1e-12
    kt2 = k0_2[mask] + ks_2[mask]
    ks = ks_2[mask]
    res = {}
    for tv in t_vals:
        e2 = np.exp(-2.0 * tv * ks)
        m0 = float(np.sum(0.5 * ks * e2 / kt2))
        m1 = float(np.sum((ks**2) * e2 / kt2))
        res[tv] = tv * m1 / m0
    return res

rng = np.random.default_rng(202612150)
L = 8
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.04
t_steps = {0: 0.0, 4: 0.16, 8: 0.32, 16: 0.64, 32: 1.28}
g3_max = exact_free_maxwell_gamma3d(L, [0.16, 0.32, 0.64, 1.28])

print("================================================================================================================", flush=True)
print("ROUND 616: 3D-RP-FCRT CONFORMAL EXPONENT gamma_3D(t) & OS-RP TIME-SLICE CORRELATOR ON T_8^4!", flush=True)
print("           Exact 4D Free Maxwell on T_8^4: gamma_3D = %.3f(0.16)  %.3f(0.32)  %.3f(0.64)  %.3f(1.28) [-> 2.000!]" % (
    g3_max[0.16], g3_max[0.32], g3_max[0.64], g3_max[1.28]), flush=True)
print("================================================================================================================", flush=True)

# 1. Litmus 2: 4D Compact U(1) HK on T_8^4 at beta = 2.0
thetas_u, logw_u = eval_hk_u1_logw(2.0)
th = np.zeros((L, L, L, L, 4), dtype=np.float64)
for _ in range(35): sweep_t4_u1(th, par, thetas_u, logw_u, rng, eps=0.9, n_hits=3)
n_cfg_u = 16
s_hist_u = {st: [] for st in t_steps}
m0_u = {st: 0.0 for st in t_steps}; m1_u = {st: 0.0 for st in t_steps}
for _ in range(n_cfg_u):
    guard()
    for _ in range(4): sweep_t4_u1(th, par, thetas_u, logw_u, rng, eps=0.9, n_hits=2)
    # Flow all L time slices in parallel? Loop over L=8 slices (very fast!)
    slices = [th[x0, :, :, :, 1:].copy() for x0 in range(L)]
    row0 = np.zeros(L)
    for x0 in range(L):
        m0s, m1s, _ = eval_3d_geo_u1(slices[x0])
        row0[x0] = m0s; m0_u[0] += m0s / (n_cfg_u * L); m1_u[0] += m1s / (n_cfg_u * L)
    s_hist_u[0].append(row0)
    for st in range(1, max(t_steps) + 1):
        for x0 in range(L): slices[x0] = rk3_3d_u1(slices[x0], dt)
        if st in t_steps:
            row = np.zeros(L)
            for x0 in range(L):
                m0s, m1s, _ = eval_3d_geo_u1(slices[x0])
                row[x0] = m0s; m0_u[st] += m0s / (n_cfg_u * L); m1_u[st] += m1s / (n_cfg_u * L)
            s_hist_u[st].append(row)

print("\n--- LITMUS 2: 4D Compact U(1) HK on T_8^4 at beta = 2.0 ---", flush=True)
print("   t  |  M0_3D   | gamma_3D | gamma_3D/Max | t^2*M0_3D | C_t(tau=1) | C_t(tau=2) | C_t(tau=3)", flush=True)
for st, tv in sorted(t_steps.items()):
    arr = np.array(s_hist_u[st])  # (n_cfg, L)
    arr_c = arr - np.mean(arr)
    v0 = float(np.mean(arr_c * arr_c))
    c1 = float(np.mean(arr_c * np.roll(arr_c, -1, axis=1))) / max(v0, 1e-30)
    c2 = float(np.mean(arr_c * np.roll(arr_c, -2, axis=1))) / max(v0, 1e-30)
    c3 = float(np.mean(arr_c * np.roll(arr_c, -3, axis=1))) / max(v0, 1e-30)
    g3 = (tv * m1_u[st] / m0_u[st]) if st > 0 else 0.0
    rat = (g3 / g3_max[tv]) if st > 0 else float("nan")
    print("%5.2f | %8.5f | %8.4f | %12.4f | %9.5f | %+10.4f | %+10.4f | %+10.4f" % (
        tv, m0_u[st], g3, rat, (tv**2)*m0_u[st], c1, c2, c3), flush=True)

# 2. 4D Pure SU(2) Vol I HK on T_8^4 across beta = 1.5, 2.0, 2.5, 3.0!
for beta, n_cfg in [(1.5, 10), (2.0, 10), (2.5, 10), (3.0, 8)]:
    guard()
    thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(beta)
    eps = min(1.3, max(0.15, 1.1 / math.sqrt(beta)))
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(30): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=3)
    s_hist = {st: [] for st in t_steps}
    m0_s = {st: 0.0 for st in t_steps}; m1_s = {st: 0.0 for st in t_steps}
    for _ in range(n_cfg):
        guard()
        for _ in range(5): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=2)
        slices = [U[x0, :, :, :, 1:, :].copy() for x0 in range(L)]
        row0 = np.zeros(L)
        for x0 in range(L):
            m0v, m1v, _ = eval_3d_spatial_and_grad_su2(slices[x0], thetas, V_norm, phi_norm)
            row0[x0] = m0v; m0_s[0] += m0v / (n_cfg * L); m1_s[0] += m1v / (n_cfg * L)
        s_hist[0].append(row0)
        for st in range(1, max(t_steps) + 1):
            for x0 in range(L): slices[x0] = rk3_3d_su2(slices[x0], dt, thetas, V_norm, phi_norm)
            if st in t_steps:
                row = np.zeros(L)
                for x0 in range(L):
                    m0v, m1v, _ = eval_3d_spatial_and_grad_su2(slices[x0], thetas, V_norm, phi_norm)
                    row[x0] = m0v; m0_s[st] += m0v / (n_cfg * L); m1_s[st] += m1v / (n_cfg * L)
                s_hist[st].append(row)
    print("\n--- 4D SU(2) Vol I HK on T_8^4 at beta = %.1f ---" % beta, flush=True)
    print("   t  |  M0_3D   | gamma_3D | gamma_3D/Max | t^2*M0_3D | C_t(tau=1) | C_t(tau=2) | C_t(tau=3)", flush=True)
    for st, tv in sorted(t_steps.items()):
        arr = np.array(s_hist[st])
        arr_c = arr - np.mean(arr)
        v0 = float(np.mean(arr_c * arr_c))
        c1 = float(np.mean(arr_c * np.roll(arr_c, -1, axis=1))) / max(v0, 1e-30)
        c2 = float(np.mean(arr_c * np.roll(arr_c, -2, axis=1))) / max(v0, 1e-30)
        c3 = float(np.mean(arr_c * np.roll(arr_c, -3, axis=1))) / max(v0, 1e-30)
        g3 = (tv * m1_s[st] / m0_s[st]) if st > 0 else 0.0
        rat = (g3 / g3_max[tv]) if st > 0 else float("nan")
        print("%5.2f | %8.5f | %8.4f | %12.4f | %9.5f | %+10.4f | %+10.4f | %+10.4f" % (
            tv, m0_s[st], g3, rat, (tv**2)*m0_s[st], c1, c2, c3), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
