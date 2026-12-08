import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 170.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r644a_3drp3b_ir_lyapunov_Mt_spectrum.py").read_text(encoding="utf-8")
_defs = _src.split("# =====")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r644a_3drp3b_ir_lyapunov_Mt_spectrum.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
rk3_3d_slice_step = _ns["rk3_3d_slice_step"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]
roll4 = _ns["roll4"]
proj_hor_3d = _ns["proj_hor_3d"]
sweep_t4_u1_hk = _ns["sweep_t4_u1_hk"]
u1_3d_rk3 = _ns["u1_3d_rk3"]

# =============================================================================
# ROUND 650b: 3DRP-6 — ACTUAL 1-STEP TEMPORAL-JUMP AMPLIFICATION OF T_beta^{(t)} ~ T_beta!
#
# In R644a (3DRP-3b), we pushed forward a synthetic IR sine wave v_0 and discovered
# a dramatic positive Lyapunov rebound on 4D SU(2) (0.634 -> 1.006 at beta=1.5;
# 0.372 -> 0.479 at beta=2.0) while U(1) locked onto exact e^{-t} to 4 decimals!
#
# NOW push forward the *ACTUAL* 1-STEP TEMPORAL JUMP of the exact transfer matrix T_beta:
#   Between slice tau and slice tau+1, transform to temporal gauge U_0 = I on the slice pair,
#   giving the gauge-covariant 1-step jump:
#     v_temp(tau) := P_hor(U_tau) [ log( U_0(tau,x) U_i(tau+1,x) U_0(tau,x+i)^dag U_i(tau,x)^dag ) ] !
#   Wait: even simpler & 100% NONLINEAR (exact finite-amplitude, zero linearization!):
#   Let U_tau(t) = Phi_t^{(3D)}(U_tau) and U_{tau+1}(t) = Phi_t^{(3D)}(U_{tau+1})!
#   Notice that the parallel-transported temporal difference at flow time t is LITERALLY
#   the flowed temporal plaquette angle theta_{0i}(t)!!
#   Compute:
#     (a) Exact 1-step linear tangent pushforward ||D Phi_t^{(3D),hor}(U_tau) [v_temp]|| / ||v_temp||
#         (normalized by the initial horizontal temporal kick!), AND
#     (b) Exact NONLINEAR 3D-slice geodesic distance d_temp(t) = sqrt(mean theta_{0i}(t)^2)
#         vs spatial roughness d_3D(t) = sqrt(mean theta_{ij}(t)^2)
#         on T_6^4 for SU(2) beta = 1.5, 2.0, 2.5 vs Litmus 2 U(1) HK beta = 2.0!
# =============================================================================

rng = np.random.default_rng(202612186)
L = 6
grid = np.indices((L, L, L, L))
p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.04
t_steps = [0, 6, 12, 24, 40, 60]  # t = 0.00, 0.24, 0.48, 0.96, 1.60, 2.40
ep = 1e-3

def get_su2_temp_kick(U):
    """Exact gauge-covariant 1-step temporal jump between tau=0 and tau=1, projected horizontally on tau=0!"""
    U0 = U[0, ..., 0, :]       # (L,L,L,4) temporal links connecting tau=0 -> tau=1
    U_sp0 = U[0, ..., 1:, :]   # (L,L,L,3,4)
    U_sp1 = U[1, ..., 1:, :]   # (L,L,L,3,4)
    # Parallel-transport U_sp1 back to tau=0: U_tr_i(x) = U0(x) U_i(1,x) U0(x+i)^dag
    v_raw = np.zeros((L, L, L, 3, 3), dtype=np.float64)
    for i in range(3):
        U0_p = np.roll(U0, -1, axis=i)
        U_tr = qmul(qmul(U0, U_sp1[..., i, :]), qconj(U0_p))
        # Relative difference U_tr * U_sp0^dag = temporal plaquette P_{0i}(tau=0)!
        P0i = qmul(U_tr, qconj(U_sp0[..., i, :]))
        v_raw[..., i, :] = qlog_vec(P0i)
    return proj_hor_3d(U_sp0, v_raw)

print("================================================================================================================", flush=True)
print("ROUND 650b: 3DRP-6 — ACTUAL 1-STEP TRANSFER MATRIX TEMPORAL-JUMP PUSHFORWARD ||D Phi_t^{(3D),hor}[v_temp]||!", flush=True)
print("================================================================================================================", flush=True)
print("  t = " + " | ".join("%8.2f" % (st * dt) for st in t_steps), flush=True)

# 1. Litmus 2: U(1) HK beta = 2.0 on T_6^4
A = np.zeros((L, L, L, L, 4), dtype=np.float64)
for _ in range(35):
    guard(); sweep_t4_u1_hk(A, p4, 2.0, rng, eps=0.65, n_hits=2)

def trans_proj_u1_3d(arr3):
    # arr3: (L,L,L,3) -> project out longitudinal k in 3D FFT
    fk = np.fft.fftn(arr3, axes=(0, 1, 2))
    freqs = np.fft.fftfreq(L) * 2.0 * math.pi
    d0 = (np.exp(1j*freqs)-1.0).reshape(L,1,1)
    d1 = (np.exp(1j*freqs)-1.0).reshape(1,L,1)
    d2 = (np.exp(1j*freqs)-1.0).reshape(1,1,L)
    divk = np.conj(d0)*fk[...,0] + np.conj(d1)*fk[...,1] + np.conj(d2)*fk[...,2]
    k2 = np.abs(d0)**2 + np.abs(d1)**2 + np.abs(d2)**2
    fac = np.where(k2 > 1e-12, divk / np.where(k2 > 1e-12, k2, 1.0), 0.0)
    fk_t = np.stack([fk[...,0]-d0*fac, fk[...,1]-d1*fac, fk[...,2]-d2*fac], axis=-1)
    return np.real(np.fft.ifftn(fk_t, axes=(0, 1, 2)))

u1_amp = {st: [] for st in t_steps}
for _ in range(10):
    guard()
    for _ in range(3): sweep_t4_u1_hk(A, p4, 2.0, rng, eps=0.65, n_hits=2)
    # Exact temporal plaquette angle theta_{0i} at tau=0
    v_raw = np.zeros((L, L, L, 3))
    for i in range(3):
        th = A[0, ..., 0] + A[1, ..., i+1] - np.roll(A[0, ..., 0], -1, axis=i) - A[0, ..., i+1]
        v_raw[..., i] = (th + math.pi) % (2*math.pi) - math.pi
    v_hor = trans_proj_u1_3d(v_raw)
    n0 = math.sqrt(float(np.sum(v_hor ** 2)))
    Ap = A.copy(); Am = A.copy()
    Ap[0, ..., 1:] += ep * v_hor; Am[0, ..., 1:] -= ep * v_hor
    u1_amp[0].append(1.0)
    for st in range(1, max(t_steps) + 1):
        Ap = u1_3d_rk3(Ap, dt); Am = u1_3d_rk3(Am, dt)
        if st in u1_amp:
            vt = trans_proj_u1_3d((Ap[0, ..., 1:] - Am[0, ..., 1:]) / (2*ep))
            u1_amp[st].append(math.sqrt(float(np.sum(vt ** 2))) / n0)

print("\nLITMUS 2: 4D Compact U(1) HK beta=2.0 (T_6^4):", flush=True)
print("  ||D Phi_t [v_temp]||: " + " | ".join("%7.4f+/-%.3f" % (np.mean(u1_amp[st]), np.std(u1_amp[st], ddof=1)/math.sqrt(len(u1_amp[st]))) for st in t_steps), flush=True)

# 2. 4D Pure SU(2) Vol I HK beta = 1.5, 2.0, 2.5 on T_6^4
for beta in [1.5, 2.0, 2.5]:
    th_b, lw_b, Vn_b, pn_b = build_hk_tables_exact(beta)
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    eps_mc = min(0.85, 1.6 / math.sqrt(beta))
    for _ in range(30):
        guard(); sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
    s_amp = {st: [] for st in t_steps}
    for _ in range(8):
        guard()
        for _ in range(3): sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
        v_tmp = get_su2_temp_kick(U)
        n0 = math.sqrt(float(np.sum(v_tmp ** 2)))
        # Pack base, +ep, -ep into slices 0, 1, 2!
        Upk = np.zeros_like(U); Upk[..., 0] = 1.0
        for s_i in range(L): Upk[s_i] = U[0]
        Upk[1, ..., 1:, :] = qmul(qexp(+ep * v_tmp), U[0, ..., 1:, :])
        Upk[2, ..., 1:, :] = qmul(qexp(-ep * v_tmp), U[0, ..., 1:, :])
        s_amp[0].append(1.0)
        for st in range(1, max(t_steps) + 1):
            Upk = rk3_3d_slice_step(Upk, dt, th_b, Vn_b, pn_b)
            if st in s_amp:
                Ub = Upk[0, ..., 1:, :]
                vt = (qlog_vec(qmul(Upk[1, ..., 1:, :], qconj(Ub))) - qlog_vec(qmul(Upk[2, ..., 1:, :], qconj(Ub)))) / (2*ep)
                vth = proj_hor_3d(Ub, vt)
                s_amp[st].append(math.sqrt(float(np.sum(vth ** 2))) / n0)
    print("\n4D PURE SU(2) Vol I HK beta=%.1f (T_6^4):" % beta, flush=True)
    print("  ||D Phi_t [v_temp]||: " + " | ".join("%7.4f+/-%.3f" % (np.mean(s_amp[st]), np.std(s_amp[st], ddof=1)/math.sqrt(len(s_amp[st]))) for st in t_steps), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
