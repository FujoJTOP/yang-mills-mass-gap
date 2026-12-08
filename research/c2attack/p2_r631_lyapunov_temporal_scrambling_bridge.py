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

_src = pathlib.Path(__file__).with_name("p2_r624_fcrt5b_u1_litmus_and_3drp_dirichlet_bridge.py").read_text(encoding="utf-8")
_defs = _src.split("\n# =====")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r624_fcrt5b_u1_litmus_and_3drp_dirichlet_bridge.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
rk3_3d_slice_step = _ns["rk3_3d_slice_step"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qrot_vec = _ns["qrot_vec"]
roll4 = _ns["roll4"]

# =============================================================================
# ROUND 631: OPEN CORE II BREAKTHROUGH TEST — 3D-RP-FCRT LYAPUNOV TEMPORAL
# SCRAMBLING BRIDGE (HOW 3D LYAPUNOV CHAOS AMPLIFIES A 1-STEP TEMPORAL KICK
# INTO GLOBAL MARKOV MIXING -> MASS GAP m(beta) > 0)!
#
# Recall 3D-RP-FCRT [T]:
#   Under the exact unitary pushforward V_tau = Phi_t^{(3D)}(U_tau) inside each
#   3D time slice tau = 0..L-1, the transfer matrix T_beta^{(t)} is EXACTLY
#   unitarily equivalent to T_beta (identical spectrum & mass gap m(beta)!).
#
# Measure across 4D SU(2) Vol I HK (beta = 1.0, 1.5, 2.0, 3.0) vs
# Litmus 2 (4D Compact U(1) HK beta = 2.0) on T_6^4:
#   1. Local plaquette-field temporal scrambling ratio:
#        R_loc(t) := E[ ||e_t(Sigma_1) - e_t(Sigma_0)||^2 ] / (2 * E[ ||e_t(Sigma) - <e_t>||^2 ])
#      where e_t(Sigma_tau, x, i<j) = V_HK(P_{ij}(Phi_t^{(3D)}(U_{Sigma_tau})))!
#      NOTE: R_loc(t) = 1 - C_loc(1; t) is an EXACT Rayleigh quotient of (I - P_beta)
#      summed over ALL local spatial momenta k!
#   2. IR (k = k_min = 2*pi/L) spatial-Fourier-mode temporal scrambling ratio:
#        R_IR(t) := 1 - C_{k_min}(1; t)  (THE SLOWEST MODE ON THE TORUS!!
#        In Free Maxwell / U(1) Coulomb, R_IR(t) DROPS toward 1 - exp(-k_min) ~ 0.65
#        for single-photon or drops with t; in gapped SU(2), R_IR(t) STAYS HIGH!)
#   3. Gauge-invariant Temporal Plaquette Kick Amplification:
#      At t=0, the temporal links U_0(x) parallel-transport slice tau to tau+1!
#      Measure the gauge-invariant flowed temporal-plaquette action:
#        S_temp(t) := (1/N_{p,temp}) E[ sum_{x, i=1..3} V_HK( U_i^{(t)}(tau) U_0(x+i) U_i^{(t)}(tau+1)^dag U_0(x)^dag ) ]
#      AND its ratio to the spatial action S_3D(t):
#        Kappa_mix(t) := S_temp(t) / S_3D(t)!!
#      WATCH THIS RATIO Kappa_mix(t):
#        - In Free Maxwell / U(1): S_temp(t) stays O(1/beta) while S_3D(t) -> 0?
#          WAIT: U_0 was NOT flowed, so U_0 has UV noise! Fix U_0 = I on ONE bond (tau -> tau+1)
#          via exact temporal gauge (parallel transport U_i(tau+1) -> U_0(x) U_i(tau+1) U_0(x+i)^dag)!
#          Then at t=0, S_temp(0) = S_3D(0) (exact isotropy, ratio = 1.000!).
#          Now flow BOTH slices tau and tau+1 independently by Phi_t^{(3D)}!
#          In Free Maxwell (contractive ||J_t|| <= 1):
#            Delta V_t = e^{t Delta_3D} (U_{tau+1} - U_tau) -> S_temp^{conn}(t) / S_3D(t) stays BOUNDED (O(1))!
#          In 4D Pure SU(2) (chaotic Lyapunov amplification of Delta U by J_t^{(3D)}!!):
#            DOES S_temp^{flowed}(t) / S_3D(t) EXPLODE as J_t^{(3D)} scrambles the two slices apart?!
# =============================================================================

rng = np.random.default_rng(202612164)
L = 6
grid = np.indices((L, L, L, L))
p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.04
t_list = [0, 4, 10, 20, 32]  # t = 0.00, 0.16, 0.40, 0.80, 1.28

def eval_plaq_field_3d_su2(U, thetas, Vn):
    # Returns e_p of shape (L_tau, L, L, L, 3) for the 3 spatial planes (1,2), (1,3), (2,3)
    dth = thetas[1] - thetas[0]; n_t = len(thetas) - 1
    out = np.empty((L, L, L, L, 3), dtype=np.float64)
    k = 0
    for mu in [1, 2, 3]:
        Umu = U[..., mu, :]
        for nu in range(mu + 1, 4):
            Unu = U[..., nu, :]
            P = qmul(qmul(Umu, roll4(Unu, mu, -1)), qconj(qmul(Unu, roll4(Umu, nu, -1))))
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            idx_f = th / dth; idx = np.clip(idx_f.astype(np.int64), 0, n_t - 1)
            out[..., k] = Vn[idx] + (idx_f - idx) * (Vn[idx + 1] - Vn[idx])
            k += 1
    return out

def eval_flowed_temp_vs_spatial_su2(U_flow, U0_orig, thetas, Vn):
    # Gauge-invariant temporal plaquette formed by flowed spatial links U_i^{(t)}(tau), U_i^{(t)}(tau+1)
    # and ORIGINAL unflowed temporal links U_0(x)!
    # Wait: by gauge equivariance of Phi_t^{(3D)}, under g(tau, x), U_i^{(t)}(tau) transforms EXACTLY
    # like U_i(tau), so P_{0i}^{(t)} = U_0(x) U_i^{(t)}(x+0) U_0(x+i)^dag U_i^{(t)}(x)^dag is 100% GAUGE INVARIANT!!
    # AND at t=0, <S_temp(0)> == <S_3D(0)> IDENTICALLY by 4D hypercubic symmetry!
    dth = thetas[1] - thetas[0]; n_t = len(thetas) - 1
    U0 = U0_orig[..., 0, :]
    S_temp = 0.0
    for i in [1, 2, 3]:
        Ui = U_flow[..., i, :]
        Ui_pt = roll4(Ui, 0, -1)
        U0_pi = roll4(U0, i, -1)
        P = qmul(qmul(U0, Ui_pt), qconj(qmul(Ui, U0_pi)))
        th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
        idx_f = th / dth; idx = np.clip(idx_f.astype(np.int64), 0, n_t - 1)
        S_temp += float(np.mean(Vn[idx] + (idx_f - idx) * (Vn[idx + 1] - Vn[idx])))
    return S_temp / 3.0

def eval_plaq_field_3d_u1(A):
    out = np.empty((L, L, L, L, 3), dtype=np.float64)
    k = 0
    for mu in [1, 2, 3]:
        for nu in range(mu + 1, 4):
            th = A[..., mu] + roll4(A[..., nu], mu, -1) - roll4(A[..., mu], nu, -1) - A[..., nu]
            th = (th + math.pi) % (2.0 * math.pi) - math.pi
            out[..., k] = 0.5 * th * th
            k += 1
    return out

def eval_flowed_temp_vs_spatial_u1(A_flow, A0_orig):
    A0 = A0_orig[..., 0]
    S_temp = 0.0
    for i in [1, 2, 3]:
        Ai = A_flow[..., i]
        th = A0 + roll4(Ai, 0, -1) - roll4(A0, i, -1) - Ai
        th = (th + math.pi) % (2.0 * math.pi) - math.pi
        S_temp += 0.5 * float(np.mean(th * th))
    return S_temp / 3.0

def summarize_scrambling(label, e_samples, stemp_samples):
    print("\n--- %s ---" % label, flush=True)
    for st in t_list:
        E = np.array(e_samples[st])  # (n_meas, L_tau, L, L, L, 3)
        mu = float(np.mean(E))
        dE = E - mu
        # 1. Local site-by-site scrambling ratio R_loc = 1 - C_loc(1)
        var_loc = float(np.mean(dE * dE))
        c1_loc = float(np.mean(dE * np.roll(dE, -1, axis=1))) / max(var_loc, 1e-30)
        R_loc = 1.0 - c1_loc
        # 2. IR k_min = (2*pi/L, 0, 0) spatial Fourier mode of slice energy density e_bar(tau, x1, x2, x3) = sum_k e_p
        e_den = np.sum(dE, axis=-1)  # (n_meas, L_tau, L, L, L)
        fk = np.fft.fftn(e_den, axes=(2, 3, 4))
        # Take the 3 lowest nonzero spatial momenta |k| = 2*pi/L: (1,0,0), (0,1,0), (0,0,1)
        ir_modes = np.stack([fk[:, :, 1, 0, 0], fk[:, :, 0, 1, 0], fk[:, :, 0, 0, 1]], axis=-1)
        var_ir = float(np.mean(np.abs(ir_modes) ** 2))
        c1_ir = float(np.mean(np.real(ir_modes * np.conj(np.roll(ir_modes, -1, axis=1))))) / max(var_ir, 1e-30)
        R_ir = 1.0 - c1_ir
        # 3. Also k = 0 slice-mean mode (0^{++} glueball channel!)
        k0_mode = fk[:, :, 0, 0, 0]
        var_k0 = float(np.mean(np.abs(k0_mode) ** 2))
        c1_k0 = float(np.mean(np.real(k0_mode * np.conj(np.roll(k0_mode, -1, axis=1))))) / max(var_k0, 1e-30)
        R_k0 = 1.0 - c1_k0
        # 4. Gauge-invariant flowed temporal plaquette ratio S_temp(t) / S_3D(t)
        st_val = float(np.mean(stemp_samples[st]))
        print("  t=%.2f | <S3D>=%.4f | S_temp=%.4f (St/S3D=%6.2f) | R_loc=%.4f | R_IR(kmin)=%.4f | R_k0=%.4f" % (
            st * dt, mu, st_val, st_val / max(mu, 1e-30), R_loc, R_ir, R_k0), flush=True)

# Import U(1) helpers from p2_r624
_src24 = pathlib.Path(__file__).with_name("p2_r624_fcrt5b_u1_litmus_and_3drp_dirichlet_bridge.py").read_text(encoding="utf-8")
_u1_part = "def sweep_t4_u1_hk" + _src24.split("\ndef sweep_t4_u1_hk")[1].split("\ndef run_u1_3drp_dirichlet")[0]
_ns24 = {"np": np, "math": math, "roll4": roll4, "L": L}
exec(_u1_part, _ns24)
sweep_t4_u1_hk = _ns24["sweep_t4_u1_hk"]
u1_3d_rk3 = _ns24["u1_3d_rk3"]

# Run Litmus 2: U(1) HK beta = 2.0
A = np.zeros((L, L, L, L, 4), dtype=np.float64)
for _ in range(50): sweep_t4_u1_hk(A, p4, 2.0, rng, eps=0.65, n_hits=2)
e_u1 = {st: [] for st in t_list}; st_u1 = {st: [] for st in t_list}
for _ in range(30):
    guard()
    for _ in range(4): sweep_t4_u1_hk(A, p4, 2.0, rng, eps=0.65, n_hits=2)
    Ac = A.copy()
    e_u1[0].append(eval_plaq_field_3d_u1(Ac)); st_u1[0].append(eval_flowed_temp_vs_spatial_u1(Ac, A))
    for st in range(1, max(t_list) + 1):
        Ac = u1_3d_rk3(Ac, dt)
        if st in e_u1:
            e_u1[st].append(eval_plaq_field_3d_u1(Ac))
            st_u1[st].append(eval_flowed_temp_vs_spatial_u1(Ac, A))
summarize_scrambling("LITMUS 2: 4D Compact U(1) HK beta=2.0 (T_6^4)", e_u1, st_u1)

# Run 4D SU(2) Vol I HK beta = 1.0, 1.5, 2.0, 3.0
for beta in [1.0, 1.5, 2.0, 3.0]:
    th_b, lw_b, Vn_b, pn_b = build_hk_tables_exact(beta)
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    eps_mc = min(0.85, 1.6 / math.sqrt(beta))
    for _ in range(40): sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
    e_s = {st: [] for st in t_list}; st_s = {st: [] for st in t_list}
    for _ in range(28):
        guard()
        for _ in range(4): sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
        Uc = U.copy()
        e_s[0].append(eval_plaq_field_3d_su2(Uc, th_b, Vn_b))
        st_s[0].append(eval_flowed_temp_vs_spatial_su2(Uc, U, th_b, Vn_b))
        for st in range(1, max(t_list) + 1):
            Uc = rk3_3d_slice_step(Uc, dt, th_b, Vn_b, pn_b)
            if st in e_s:
                e_s[st].append(eval_plaq_field_3d_su2(Uc, th_b, Vn_b))
                st_s[st].append(eval_flowed_temp_vs_spatial_su2(Uc, U, th_b, Vn_b))
    summarize_scrambling("4D SU(2) Vol I HK beta=%.1f (T_6^4)" % beta, e_s, st_s)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
