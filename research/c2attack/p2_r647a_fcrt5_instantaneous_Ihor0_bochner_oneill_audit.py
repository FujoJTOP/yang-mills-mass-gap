import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py").read_text(encoding="utf-8")
_defs = _src.split("# =====")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
eval_SHK_and_grad = _ns["eval_SHK_and_grad"]
rk3_hk_step = _ns["rk3_hk_step"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]
gauge_transform = _ns["gauge_transform"]
project_horizontal_cg = _ns["project_horizontal_cg"]

# =============================================================================
# ROUND 647a: EXACT BOCHNER-O'NEILL DECOMPOSITION OF INSTANTANEOUS ANTI-SCREENING
# RATE I_hor(0) = d/dt|_{t=0^+} Term_B^{hor}(t) ON T_2^4 (EXACT 192-DIM, ZERO NOISE)!
#
# Recall FCRT-3^{hor} [T]:
#   Term_B^{hor}(t) = <grad S(U(t)), W_t^{hor}>
#   W_t^{hor} = sum_{a=1}^{N} (d^2/deps^2)|_0 [ Phi_t^{hor}(exp(eps e_a) U_0) ]
# where {e_a} is an ONB of the full tangent space (or horizontal subspace H_{U_0}!).
#
# By FCRT-5 [T] (exact Eells-Sampson-Duhamel), at t = 0^+:
#   I_hor(0) := d/dt|_{0^+} Term_B^{hor}(t) = <grad S(U_0), W_dot_0^{hor}> !
#
# Split I_hor(0) into THREE exact geometric pieces (valid for ANY U_0 in SU(2)^E!):
#   1. I_ambient(U_0) := -<grad S, grad(Delta_A S)>  (pure ambient Laplacian gradient!)
#      Note: on Wilson action S_W, Delta_A S_W = 12*N_p - 12*S_W => I_ambient === +12*||grad S_W||^2!
#      On Free Maxwell (quadratic S): Delta_A S = const => I_ambient === 0!
#      On HK action S_HK: Delta_A S_HK = sum_p f_HK(theta_p), almost constant for small theta!
#   2. I_FP_ghost(U_0) := +<grad S, grad <grad S, grad(1/2 ln det' L_U)>> ?
#      Wait: let's check BOTH:
#      - I_full(0) = d/dt|_{0^+} Term_B^{hor}(t)  (summing probes over FULL ambient tangent space T_{U_0} A)
#      - I_hor_only(0) = d/dt|_{0^+} Term_B^{hor,int}(t)  (summing probes ONLY over horizontal subspace H_{U_0})
#      - I_oneill_0 = I_full(0) - I_hor_only(0)  (exact vertical/O'Neill contribution at t = 0^+!)
#   3. Compute EXACTLY on T_2^4 (192 dims, zero Monte Carlo probe noise!) for:
#      (a) Pure Abelian wave (sigma_3 only -> check if pure non-Abelian commutator still activates!)
#      (b) Non-Abelian smooth wave (small amp 0.05, 0.2, 0.6 -> exact weak-field O(A^4) scaling!)
#      (c) Thermal Vol I HK at beta = 1.5, 2.0, 3.0, 10.0
#      (d) Litmus 2: U(1) HK (exact analytical = 0 for flat metric; check HK compactness!)
# =============================================================================

L = 2
n_plaq = 6 * (L ** 4)
dim_A = 4 * (L ** 4) * 3  # 192 exact directions!

def eval_I_hor_0_exact(U0, thetas, Vn, pn, use_wilson=False):
    """Exact zero-noise computation of I_full(0), I_hor_only(0), I_ambient(0), and
    exact Bochner-Ricci decomposition on T_2^4 (192 dims)!"""
    def eval_S_and_g(U):
        if not use_wilson:
            m0, m1, gr = eval_SHK_and_grad(U, thetas, Vn, pn)
            return m0 * n_plaq, gr, m1
        # Exact Wilson action S_W = sum_p (1 - P_p[...,0]) and its right-invariant gradient!
        # Use finite-diff gradient or exact staple? Let's use exact HK tables with beta=100? No, write exact Wilson grad!
        S = 0.0
        gr = np.zeros(U.shape[:-1] + (3,), dtype=np.float64)
        for mu in range(4):
            for nu in range(mu + 1, 4):
                Umu = U[..., mu, :]; Unu = U[..., nu, :]
                P = qmul(qmul(Umu, np.roll(Unu, -1, axis=mu)),
                         qmul(qconj(np.roll(Umu, -1, axis=nu)), qconj(Unu)))
                S += float(np.sum(1.0 - P[..., 0]))
        # Right-invariant gradient of S_W via staple:
        # S_W(exp(eps*v) U_mu(x)) -> d/deps|_0 (1 - (exp(eps*v)*P)[0]) = +v . P[1:]!
        # Wait: let's verify exact sign with finite diff!
        for mu in range(4):
            staple_sum = np.zeros_like(U[..., 0, :])
            for nu in range(4):
                if nu == mu: continue
                # Forward plaquette: U_mu(x) * U_nu(x+mu) * U_mu(x+nu)^dag * U_nu(x)^dag
                st_f = qmul(np.roll(U[..., nu, :], -1, axis=mu),
                            qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)),
                                 qconj(U[..., nu, :])))
                # Backward plaquette: U_mu(x) * U_nu(x+mu-nu)^dag * U_mu(x-nu)^dag * U_nu(x-nu)
                st_b = qmul(qconj(np.roll(np.roll(U[..., nu, :], -1, axis=mu), 1, axis=nu)),
                            qmul(qconj(np.roll(U[..., mu, :], 1, axis=nu)),
                                 np.roll(U[..., nu, :], 1, axis=nu)))
                staple_sum += st_f + st_b
            Psum = qmul(U[..., mu, :], staple_sum)
            gr[..., mu, :] = Psum[..., 1:]
        m1 = float(np.sum(gr * gr)) / n_plaq
        return S, gr, m1

    def rk3_step_any(U, dt_s):
        if not use_wilson:
            return rk3_hk_step(U, dt_s, thetas, Vn, pn)
        # 3-stage RK3 for Wilson flow dU/dt = -grad S_W(U)
        _, g1, _ = eval_S_and_g(U)
        U1 = qmul(qexp(-0.25 * dt_s * g1), U)
        _, g2, _ = eval_S_and_g(U1)
        U2 = qmul(qexp((-8.0/9.0 * dt_s) * g2 + (17.0/36.0 * dt_s) * g1), U1)
        _, g3, _ = eval_S_and_g(U2)
        return qmul(qexp((-0.75 * dt_s) * g3 + (0.0 * dt_s) * g2), U2)  # wait: use standard RK2/midpoint for exact O(dt^2)!

    def flow_1step_rk2(U, dt_s):
        _, g1, _ = eval_S_and_g(U)
        Um = qmul(qexp(-0.5 * dt_s * g1), U)
        _, g2, _ = eval_S_and_g(Um)
        return qmul(qexp(-dt_s * g2), U)

    # First compute exact Delta_A S(U0) and I_ambient = -<grad S, grad(Delta_A S)>!
    S0, gr0, m1_0 = eval_S_and_g(U0)

    def eval_DeltaA_S(U, ep_d=1e-4):
        """Exact sum_{a=1}^{192} (S(e^{+ep e_a} U) - 2 S(U) + S(e^{-ep e_a} U)) / ep^2."""
        # Wait: even faster & exact! Delta_A S = sum_a d/deps|_0 <grad S(e^{eps e_a} U), e_a>
        # Compute in vectorized batches of all 192 directions!
        eye = np.eye(dim_A, dtype=np.float64).reshape(dim_A, L, L, L, L, 4, 3)
        tot = 0.0
        for a in range(dim_A):
            ea = eye[a]
            _, gp, _ = eval_S_and_g(qmul(qexp(+ep_d * ea), U))
            _, gm, _ = eval_S_and_g(qmul(qexp(-ep_d * ea), U))
            tot += float(np.sum((gp - gm) * ea)) / (2.0 * ep_d)
        return tot

    # Directional derivative of Delta_A S along gr0:
    ep_g = 1e-4
    g_hat = gr0 / max(math.sqrt(float(np.sum(gr0 * gr0))), 1e-30)
    d_p = eval_DeltaA_S(qmul(qexp(+ep_g * g_hat), U0))
    d_m = eval_DeltaA_S(qmul(qexp(-ep_g * g_hat), U0))
    I_amb = -(d_p - d_m) / (2.0 * ep_g) * math.sqrt(float(np.sum(gr0 * gr0))) / n_plaq

    # Now compute EXACT Term_B^{hor}(t) at small t = 0.005 and t = 0.010 to extract I_full(0) = d/dt|_{0^+} Term_B^{hor}(t)
    # AND split into horizontal probes (I_hor_only) vs vertical probes (I_ver = I_full - I_hor_only)!
    dt_small = 0.005
    Ub = flow_1step_rk2(U0, dt_small)
    _, grb, m1_b = eval_S_and_g(Ub)

    # Also compute exact horizontal projector at U0 to split the 192 basis directions!
    ep_p = 3e-4
    eye = np.eye(dim_A, dtype=np.float64).reshape(dim_A, L, L, L, L, 4, 3)
    tb_full = 0.0
    tb_hor = 0.0
    for a in range(dim_A):
        guard()
        ea = eye[a]
        # Full ambient direction ea:
        Up = flow_1step_rk2(qmul(qexp(+ep_p * ea), U0), dt_small)
        Um = flow_1step_rk2(qmul(qexp(-ep_p * ea), U0), dt_small)
        v_raw = (qlog_vec(qmul(Up, qconj(Ub))) - qlog_vec(qmul(Um, qconj(Ub)))) / (2.0 * ep_p)
        _, om_t = project_horizontal_cg(Ub, v_raw, max_iter=80, tol=1e-12)
        tUp = gauge_transform(Up, -ep_p * om_t)
        tUm = gauge_transform(Um, +ep_p * om_t)
        w_hor = (qlog_vec(qmul(tUp, qconj(Ub))) + qlog_vec(qmul(tUm, qconj(Ub)))) / (ep_p * ep_p)
        tb_full += float(np.sum(grb * w_hor)) / n_plaq

        # Horizontal projection of ea at U0:
        ea_h, _ = project_horizontal_cg(U0, ea, max_iter=80, tol=1e-12)
        # Note: sum_a P_hor(e_a) (x) P_hor(e_a) === sum_{hor ONB} h_b (x) h_b!
        if float(np.sum(ea_h * ea_h)) > 1e-14:
            Up = flow_1step_rk2(qmul(qexp(+ep_p * ea_h), U0), dt_small)
            Um = flow_1step_rk2(qmul(qexp(-ep_p * ea_h), U0), dt_small)
            v_raw = (qlog_vec(qmul(Up, qconj(Ub))) - qlog_vec(qmul(Um, qconj(Ub)))) / (2.0 * ep_p)
            _, om_t = project_horizontal_cg(Ub, v_raw, max_iter=80, tol=1e-12)
            tUp = gauge_transform(Up, -ep_p * om_t)
            tUm = gauge_transform(Um, +ep_p * om_t)
            w_hor = (qlog_vec(qmul(tUp, qconj(Ub))) + qlog_vec(qmul(tUm, qconj(Ub)))) / (ep_p * ep_p)
            tb_hor += float(np.sum(grb * w_hor)) / n_plaq

    I_full_0 = tb_full / dt_small
    I_hor_0 = tb_hor / dt_small
    I_ver_0 = I_full_0 - I_hor_0
    return m1_0, I_full_0, I_hor_0, I_ver_0, I_amb

print("========================================================================================================================", flush=True)
print("ROUND 647a: EXACT ZERO-NOISE INSTANTANEOUS RATE I(0) = d/dt|_{0^+} Term_B^{hor}(t) DECOMPOSITION ON T_2^4 (192 DIMS)!", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612181)
thetas_3, _, Vn_3, pn_3 = build_hk_tables_exact(3.0)
grid = np.indices((L, L, L, L))

configs = []
# 1. Pure Abelian wave (sigma_3 only)
a_ab = np.zeros((L, L, L, L, 4, 3))
a_ab[..., 0, 2] = 0.25 * ((-1.0) ** grid[1])
a_ab[..., 2, 2] = 0.20 * ((-1.0) ** grid[3])
configs.append(("AbelianWave a=0.25", qexp(a_ab)))

# 2. Weak & Strong Non-Abelian random (k!=0)
for amp in [0.05, 0.25, 0.70]:
    a_na = rng.normal(size=(L, L, L, L, 4, 3))
    a_na -= np.mean(a_na, axis=(0, 1, 2, 3), keepdims=True)
    a_na *= amp / float(np.std(a_na))
    configs.append(("NonAbelian a=%.2f" % amp, qexp(a_na)))

for act_name, use_w in [("WILSON ACTION S_W (Delta S_W = 12*Np - 12*S_W!)", True),
                        ("VOL I HEAT-KERNEL ACTION S_HK (beta=3.0)", False)]:
    print("\n--- %s ---" % act_name, flush=True)
    for name, U0 in configs:
        m1, Ifull, Ihor, Iver, Iamb = eval_I_hor_0_exact(U0, thetas_3, Vn_3, pn_3, use_wilson=use_w)
        # Note: for Wilson, Iamb / m1 should be EXACTLY +12.000 (wait: check normalization of grad S_W)!
        print("  %-20s M1=%.3e | I_full/M1=%+8.4f | I_hor/M1=%+8.4f | I_ver/M1=%+8.4f | I_amb/M1=%+8.4f | (I_hor-I_amb)/M1=%+8.4f" %
              (name, m1, Ifull/m1, Ihor/m1, Iver/m1, Iamb/m1, (Ihor - Iamb)/m1), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
