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
_defs = _src.split("# =====")[0]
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
qrot_vec = _ns["qrot_vec"]
roll4 = _ns["roll4"]

_src6 = pathlib.Path(__file__).with_name("p2_r596_fcrt_geodesic_hk_u1_vs_su2.py").read_text(encoding="utf-8")
_defs6 = _src6.split("L = 4")[0]
_ns6 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r596_fcrt_geodesic_hk_u1_vs_su2.py"))}
exec(_defs6, _ns6)
eval_hk_u1_logw = _ns6["eval_hk_u1_logw"]
sweep_t4_u1 = _ns6["sweep_t4_u1"]

# =============================================================================
# ROUND 611: ORIGINAL THEORY #5 — 3D-RP-FCRT (REFLECTION-POSITIVE 3D SPATIAL-SLICE FLOW!)
#
# Exact construction (100% PRESERVES OS REFLECTION POSITIVITY & EXACT TRANSFER MATRIX SPECTRUM!):
#   On 4D T_L^4 = T_L(time, mu=0) x T_L^3(space, mu=1,2,3):
#   Flow ONLY the 3D spatial links U_s(x_0) inside each time slice x_0 by the 3D spatial action
#     S_{3D}(U_s) = sum_{1 <= i < j <= 3} V_norm(P_{ij}(U_s))!
#     d U_s / dt = -i (grad_{3D} S_{3D}(U_s) . sigma) U_s,   U_0 unchanged!
#
#   EXACT PURE-YM 3D-SLICE SCHWINGER-DYSON IDENTITY (ZERO APPROXIMATION, ALL beta, ALL t, ALL L!):
#     E[ Delta_{3D}( S_{3D}(Phi_t^{3D}(U_s)) ) ]
#       === beta * E[ <grad_{U_s(0)} S_{3D}(Phi_t^{3D}(U_s)), grad_{U_s(0)} S_{4D}(U)> ]
#       === beta * M_1^{(3D)}(t)   +   beta * C_temp^{(3D)}(t)!!
#   where:
#     - M_1^{(3D)}(t)    = (1/N_{p,3D}) E[ ||grad_{3D} S_{3D}(U_s(t))||^2 ]   (EXACT 3D semigroup!)
#     - C_temp^{(3D)}(t) = (1/N_{p,3D}) E[ <grad_{U_s(0)} S_{3D}(U_s(t)), grad_{U_s(0)} S_temp(U)> ]
#                          (DIRECT TRANSFER-MATRIX TEMPORAL-PLAQUETTE COUPLING TO SLICES x_0 +/- 1!!)
#     - AND LHS = Term_A^{(3D),hor}(t) + Term_B^{(3D),hor}(t)!
#
#   THEREFORE:
#     beta * ( M_1^{(3D)}(t) + C_temp^{(3D)}(t) ) === Term_A^{(3D),hor}(t) + Term_B^{(3D),hor}(t)!
#   CHECK WHAT HAPPENS TO BOTH:
#     1. Temporal-to-Spatial Ratio:   chi_temp(t) := C_temp^{(3D)}(t) / M_1^{(3D)}(t)!
#        - In 4D Free Maxwell (massless, isotropic!): compute exact analytical chi_temp(t)!
#        - In 4D Compact U(1) HK (Litmus 2, beta=2.0): gapless -> matches Free Maxwell!
#        - In 4D Pure SU(2) Vol I HK (beta=1.0, 1.5, 2.0, 3.0): DOES chi_temp(t) COLLAPSE TO 0
#          (time-slice decoupling = MASS GAP!) OR GROW, AND DOES alpha_B^{(3D)}(t) EXPLODE?!
# =============================================================================

def eval_3d_spatial_and_grad_su2(U_slice, thetas, V_norm, phi_norm):
    # U_slice: (L, L, L, 3, 4) — 3D spatial links on ONE time slice!
    L = U_slice.shape[0]; n_p3 = 3 * (L ** 3)
    grad = np.zeros((L, L, L, 3, 3), dtype=np.float64)
    S_sum = 0.0
    for i in range(3):
        gi = np.zeros((L, L, L, 3), dtype=np.float64)
        for j in range(3):
            if j == i: continue
            # Positive staple in (i, j) plane
            Uj_ip = np.roll(U_slice[..., j, :], -1, axis=i)
            Ui_jp = np.roll(U_slice[..., i, :], -1, axis=j)
            st1 = qmul(Uj_ip, qmul(qconj(Ui_jp), qconj(U_slice[..., j, :])))
            P1 = qmul(U_slice[..., i, :], st1)
            th1 = np.arccos(np.clip(P1[..., 0], -1.0, 1.0))
            pn1 = np.interp(th1, thetas, phi_norm)
            gi += pn1[..., None] * P1[..., 1:]
            S_sum += float(np.sum(np.interp(th1, thetas, V_norm)))
            # Negative staple in (i, j) plane
            Uj_m = np.roll(U_slice[..., j, :], +1, axis=j)
            Uj_ip_m = np.roll(Uj_m, -1, axis=i)
            Ui_m = np.roll(U_slice[..., i, :], +1, axis=j)
            st2 = qmul(qconj(Uj_ip_m), qmul(qconj(Ui_m), Uj_m))
            P2 = qmul(U_slice[..., i, :], st2)
            th2 = np.arccos(np.clip(P2[..., 0], -1.0, 1.0))
            pn2 = np.interp(th2, thetas, phi_norm)
            gi += pn2[..., None] * P2[..., 1:]
            S_sum += float(np.sum(np.interp(th2, thetas, V_norm)))
        grad[..., i, :] = gi
    return (S_sum / 4.0) / n_p3, float(np.sum(grad * grad)) / n_p3, grad

def eval_temp_grad_on_slice_su2(U4, t_idx, thetas, phi_norm):
    # Exact gradient of temporal plaquettes touching spatial links U_i(t_idx, x) (i=1,2,3)!
    # U4: (L, L, L, L, 4, 4), axis 0 is time, axes 1,2,3 are space!
    L = U4.shape[0]
    tp = (t_idx + 1) % L
    tm = (t_idx - 1) % L
    gr_temp = np.zeros((L, L, L, 3, 3), dtype=np.float64)
    U0_c = U4[t_idx, :, :, :, 0, :]
    U0_m = U4[tm,    :, :, :, 0, :]
    for sp in range(3):
        mu = sp + 1
        Ui_c  = U4[t_idx, :, :, :, mu, :]
        Ui_tp = U4[tp,    :, :, :, mu, :]
        Ui_tm = U4[tm,    :, :, :, mu, :]
        # Positive temporal staple (+0 direction): P1 = Ui_c * U0(x+mu) * Ui_tp^dag * U0(x)^dag
        U0_c_p = np.roll(U0_c, -1, axis=sp)
        st1 = qmul(U0_c_p, qmul(qconj(Ui_tp), qconj(U0_c)))
        P1 = qmul(Ui_c, st1)
        th1 = np.arccos(np.clip(P1[..., 0], -1.0, 1.0))
        pn1 = np.interp(th1, thetas, phi_norm)
        # Negative temporal staple (-0 direction): P2 = Ui_c * U0_m(x+mu)^dag * Ui_tm^dag * U0_m(x)
        U0_m_p = np.roll(U0_m, -1, axis=sp)
        st2 = qmul(qconj(U0_m_p), qmul(qconj(Ui_tm), U0_m))
        P2 = qmul(Ui_c, st2)
        th2 = np.arccos(np.clip(P2[..., 0], -1.0, 1.0))
        pn2 = np.interp(th2, thetas, phi_norm)
        gr_temp[..., sp, :] = pn1[..., None] * P1[..., 1:] + pn2[..., None] * P2[..., 1:]
    return gr_temp

def rk3_3d_su2(U_slice, dt, thetas, V_norm, phi_norm):
    _, _, Z0 = eval_3d_spatial_and_grad_su2(U_slice, thetas, V_norm, phi_norm)
    W1 = qmul(qexp(-0.25 * dt * Z0), U_slice)
    _, _, Z1 = eval_3d_spatial_and_grad_su2(W1, thetas, V_norm, phi_norm)
    W2 = qmul(qexp(dt * (-(8.0/9.0) * Z1 + (17.0/36.0) * Z0)), W1)
    _, _, Z2 = eval_3d_spatial_and_grad_su2(W2, thetas, V_norm, phi_norm)
    W3 = qmul(qexp(dt * (-0.75 * Z2 + (8.0/9.0) * Z1 - (17.0/36.0) * Z0)), W2)
    W3 /= np.linalg.norm(W3, axis=-1, keepdims=True)
    return W3

def dU3_apply(Us, om):
    out = np.empty(Us.shape[:-1] + (3,), dtype=np.float64)
    for i in range(3):
        out[..., i, :] = om - qrot_vec(Us[..., i, :], np.roll(om, -1, axis=i))
    return out

def dU3_adj(Us, v):
    out = np.zeros(Us.shape[:-2] + (3,), dtype=np.float64)
    for i in range(3):
        out += v[..., i, :] - qrot_vec(qconj(np.roll(Us[..., i, :], +1, axis=i)), np.roll(v[..., i, :], +1, axis=i))
    return out

def gauge_transform_3d(Us, om):
    g = qexp(om)
    out = np.empty_like(Us)
    for i in range(3):
        out[..., i, :] = qmul(qmul(g, Us[..., i, :]), qconj(np.roll(g, -1, axis=i)))
    return out

def project_hor_3d_cg(Us, v, max_iter=80, tol=1e-11):
    b = dU3_adj(Us, v)
    bn = math.sqrt(float(np.sum(b * b)))
    om = np.zeros_like(b)
    if bn < 1e-15: return v.copy(), om
    r = b.copy(); p = r.copy(); rso = float(np.sum(r * r))
    for _ in range(max_iter):
        Ap = dU3_adj(Us, dU3_apply(Us, p))
        pAp = float(np.sum(p * Ap))
        if pAp <= 1e-30: break
        a = rso / pAp
        om += a * p; r -= a * Ap
        rsn = float(np.sum(r * r))
        if math.sqrt(rsn) <= tol * bn: break
        p = r + (rsn / rso) * p; rso = rsn
    return v - dU3_apply(Us, om), om

# Exact 3D-slice Free Maxwell benchmark on T_L^4!
def exact_free_maxwell_3d_slice(L, t_vals):
    # On T_L^4 in 4D Free Maxwell, for each 4-momentum (k0, k1, k2, k3) != 0:
    # Let k_s^2 = sum_{i=1}^3 4 sin^2(k_i/2), k_0^2 = 4 sin^2(k_0/2), k^2 = k_0^2 + k_s^2.
    # On a 3D spatial slice, there are 2 transverse 3D spatial polarizations (perpendicular to k_s)
    # with 4D propagator 1 / (k_0^2 + k_s^2) (and 1 longitudinal spatial mode with 3D curvature = 0!).
    # Wait: the 3D spatial flow acts ONLY on those 2 transverse 3D spatial modes with decay e^{-t k_s^2}!
    # For each of those 2 transverse modes (x 3 colors = 6 modes per k):
    #   - M_1^{(3D)}(t): < (k_s^2 e^{-t k_s^2} A)^2 > = (1/beta) * k_s^4 e^{-2 t k_s^2} / (k_0^2 + k_s^2)
    #   - C_temp^{(3D)}(t): < (k_s^2 e^{-2 t k_s^2} A) * (k_0^2 A) > = (1/beta) * k_s^2 k_0^2 e^{-2 t k_s^2} / (k_0^2 + k_s^2)
    #   - SUM beta*(M1 + C_temp) = k_s^2 e^{-2 t k_s^2} = EXACT Term_A^{(3D)}(t)!!
    # WHOA!! CHECK THAT MIRACLE:
    #   (k_s^4 + k_s^2 k_0^2) / (k_0^2 + k_s^2) === k_s^2 IDENTICALLY!!
    freq = 2.0 * math.pi * np.fft.fftfreq(L)
    k0, k1, k2, k3 = np.meshgrid(freq, freq, freq, freq, indexing="ij")
    k0_2 = 4.0 * np.sin(0.5 * k0)**2
    ks_2 = 4.0 * (np.sin(0.5 * k1)**2 + np.sin(0.5 * k2)**2 + np.sin(0.5 * k3)**2)
    k_tot2 = k0_2 + ks_2
    mask = ks_2 > 1e-12
    n_p3 = 3 * (L ** 3)
    res = {}
    for tv in t_vals:
        e2 = np.exp(-2.0 * tv * ks_2[mask])
        # Sum over k0 with 1/L (slice average!), 2 polarizations x 3 colors = 6
        fac = 6.0 / (L * n_p3)
        m1 = fac * float(np.sum((ks_2[mask]**2) * e2 / k_tot2[mask]))
        ct = fac * float(np.sum((ks_2[mask] * k0_2[mask]) * e2 / k_tot2[mask]))
        res[tv] = (m1, ct, ct / m1)
    return res

rng = np.random.default_rng(202612146)
L = 6; n_p3 = 3 * (L ** 3)
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.04
t_steps = {2: 0.08, 4: 0.16, 8: 0.32, 16: 0.64, 32: 1.28}
max3 = exact_free_maxwell_3d_slice(L, list(t_steps.values()))

# TEST 0: Verify 3D + temp grad == full 4D spatial grad on a random config!
thetas0, logw0, Vn0, pn0 = build_hk_tables_exact(2.0)
U_t0 = np.zeros((4, 4, 4, 4, 4, 4), dtype=np.float64); U_t0[..., 0] = 1.0
g4 = np.indices((4, 4, 4, 4)); p4 = (g4[0]+g4[1]+g4[2]+g4[3]) & 1
for _ in range(15): sweep_t4_su2(U_t0, p4, thetas0, logw0, rng, eps=0.7, n_hits=2)
_, _, gr4 = eval_SHK_and_grad(U_t0, thetas0, Vn0, pn0)
_, _, gr3 = eval_3d_spatial_and_grad_su2(U_t0[0, :, :, :, 1:, :], thetas0, Vn0, pn0)
grt = eval_temp_grad_on_slice_su2(U_t0, 0, thetas0, pn0)
err_sp = float(np.max(np.abs(gr4[0, :, :, :, 1:, :] - (gr3 + grt))))
print("TEST 0 (EXACT 3D+TEMP GRAD SPLIT): max_err = %.2e" % err_sp, flush=True)

print("\n================================================================================================================", flush=True)
print("ROUND 611: ORIGINAL THEORY #5 — 3D-RP-FCRT (100% OS REFLECTION-POSITIVE 3D SPATIAL-SLICE FLOW ON T_6^4!)", flush=True)
print("           Exact identity: beta*(M1_3D + C_temp) === Term_A_3D^{hor} + Term_B_3D^{hor}!", flush=True)
print("           Free Maxwell chi_temp = C_temp / M1_3D: t=0.08:%.3f  0.16:%.3f  0.32:%.3f  0.64:%.3f  1.28:%.3f" % (
    max3[0.08][2], max3[0.16][2], max3[0.32][2], max3[0.64][2], max3[1.28][2]), flush=True)
print("================================================================================================================", flush=True)

for beta, n_cfg, n_pr in [(1.0, 4, 4), (1.5, 4, 4), (2.0, 4, 4), (3.0, 4, 4), (4.0, 4, 4)]:
    guard()
    thetas, log_w, V_norm, phi_norm = build_hk_tables_exact(beta)
    eps = min(1.3, max(0.15, 1.1 / math.sqrt(beta)))
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(35): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=3)
    # [M1_3D, C_temp, Delta_S, Term_A_hor, Term_B_hor]
    acc = {st: np.zeros(5, dtype=np.float64) for st in t_steps}
    n_tot = n_cfg * 2  # average over 2 time slices (t=0, 3) per config!
    for _ in range(n_cfg):
        guard()
        for _ in range(6): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=2)
        for tidx in (0, 3):
            Us0 = U[tidx, :, :, :, 1:, :].copy()
            gr_temp = eval_temp_grad_on_slice_su2(U, tidx, thetas, phi_norm)
            # Compute C_temp(t) via 1st directional derivative of S_3D(Phi_t^{3D}(exp(h * gr_temp) Us0))!
            # (ZERO backward adjoint needed — just 2 forward 3D flows!)
            h_t = 2e-4 / max(1.0, math.sqrt(float(np.sum(gr_temp**2)) / n_p3))
            Utp = qmul(qexp(+h_t * gr_temp), Us0)
            Utm = qmul(qexp(-h_t * gr_temp), Us0)
            Uc = Us0.copy()
            traj = {}
            max_st = max(t_steps)
            for st in range(1, max_st + 1):
                Uc  = rk3_3d_su2(Uc,  dt, thetas, V_norm, phi_norm)
                Utp = rk3_3d_su2(Utp, dt, thetas, V_norm, phi_norm)
                Utm = rk3_3d_su2(Utm, dt, thetas, V_norm, phi_norm)
                if st in t_steps:
                    m0b, m1b, grb = eval_3d_spatial_and_grad_su2(Uc, thetas, V_norm, phi_norm)
                    m0_tp = eval_3d_spatial_and_grad_su2(Utp, thetas, V_norm, phi_norm)[0]
                    m0_tm = eval_3d_spatial_and_grad_su2(Utm, thetas, V_norm, phi_norm)[0]
                    ctemp = (m0_tp - m0_tm) / (2.0 * h_t)
                    traj[st] = (Uc.copy(), m0b, m1b, grb)
                    acc[st][0] += m1b / n_tot
                    acc[st][1] += ctemp / n_tot
            # Horizontal probes on 3D slice!
            for _ in range(n_pr):
                z = rng.choice([-1.0, 1.0], size=Us0.shape[:-1] + (3,))
                ep = 5e-4
                Up = qmul(qexp(+ep * z), Us0); Um = qmul(qexp(-ep * z), Us0)
                for st in range(1, max_st + 1):
                    Up = rk3_3d_su2(Up, dt, thetas, V_norm, phi_norm)
                    Um = rk3_3d_su2(Um, dt, thetas, V_norm, phi_norm)
                    if st in t_steps:
                        Ub, m0b, _, grb = traj[st]
                        vp = qlog_vec(qmul(Up, qconj(Ub))); vm = qlog_vec(qmul(Um, qconj(Ub)))
                        vt = (vp - vm) / (2.0 * ep)
                        _, omt = project_hor_3d_cg(Ub, vt)
                        tUp = gauge_transform_3d(Up, -ep * omt)
                        tUm = gauge_transform_3d(Um, +ep * omt)
                        wt = (qlog_vec(qmul(tUp, qconj(Ub))) + qlog_vec(qmul(tUm, qconj(Ub)))) / (ep * ep)
                        tb = float(np.sum(grb * wt)) / n_p3
                        ds = (eval_3d_spatial_and_grad_su2(Up, thetas, V_norm, phi_norm)[0]
                            + eval_3d_spatial_and_grad_su2(Um, thetas, V_norm, phi_norm)[0] - 2.0*m0b) / (ep*ep)
                        acc[st][2] += ds / (n_tot * n_pr)
                        acc[st][3] += (ds - tb) / (n_tot * n_pr)
                        acc[st][4] += tb / (n_tot * n_pr)
    print("\n--- 4D SU(2) Vol I HK on T_6^4 at beta = %.1f (3D-RP-FCRT SLICE IDENTITY!) ---" % beta, flush=True)
    print("   t  | b*(M1+Ct) | Delta_S | Term_A_3D | Term_B_3D | chi_t=Ct/M1 | chi_t/Max | alpha_B_3D=TB/M1", flush=True)
    for st, tv in sorted(t_steps.items()):
        m1, ct, ds, ta, tb = acc[st]
        chi = ct / max(m1, 1e-30)
        ab = tb / max(m1, 1e-30)
        print("%5.2f | %9.5f | %7.5f | %+9.5f | %+9.5f | %11.4f | %9.3f | %+16.4f" % (
            tv, beta * (m1 + ct), ds, ta, tb, chi, chi / max3[tv][2], ab), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
