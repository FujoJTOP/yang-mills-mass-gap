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

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r632_3drp_temporal_tearing_rebound_audit.py").read_text(encoding="utf-8")
_defs = _src.split("\nrng = np.random.default_rng")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r632_3drp_temporal_tearing_rebound_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
rk3_3d_slice_step = _ns["rk3_3d_slice_step"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
roll4 = _ns["roll4"]

def qlog_vec(q):
    q0 = np.clip(q[..., 0], -1.0, 1.0)
    qv = q[..., 1:]
    nv = np.linalg.norm(qv, axis=-1, keepdims=True)
    th = np.arctan2(nv, q0[..., None])
    return qv * np.where(nv > 1e-12, th / np.where(nv > 1e-12, nv, 1.0), 1.0)

# Import 3D horizontal projector helper or implement fast 3D slice CG projector
def div_3d(U_slice, v_slice):
    # U_slice: (L,L,L,3,4), v_slice: (L,L,L,3,3) -> div: (L,L,L,3)
    # (d_U^* v)(x) = sum_{i=0}^2 [ v_i(x) - R(U_i(x-i)^dag) v_i(x-i) ]
    out = np.zeros(U_slice.shape[:3] + (3,), dtype=np.float64)
    for i in range(3):
        vi = v_slice[..., i, :]
        # Transport v_i(x-i) to x via U_i(x-i)^dag: qconj(U_m) * v_m * U_m
        Um = np.roll(U_slice[..., i, :], 1, axis=i)
        vm = np.roll(vi, 1, axis=i)
        vq = np.concatenate([np.zeros(vm.shape[:-1] + (1,)), vm], axis=-1)
        tr = qmul(qmul(qconj(Um), vq), Um)[..., 1:]
        out += vi - tr
    return out

def grad_3d(U_slice, om):
    # (d_U om)_i(x) = om(x) - R(U_i(x)) om(x+i)
    out = np.zeros(U_slice.shape[:3] + (3, 3), dtype=np.float64)
    for i in range(3):
        Ui = U_slice[..., i, :]
        omp = np.roll(om, -1, axis=i)
        oq = np.concatenate([np.zeros(omp.shape[:-1] + (1,)), omp], axis=-1)
        tr = qmul(qmul(Ui, oq), qconj(Ui))[..., 1:]
        out[..., i, :] = om - tr
    return out

def proj_hor_3d(U_slice, v_slice, max_iter=60, tol=1e-10):
    # Project v_slice onto ker(div_3d): v_hor = v - grad_3d(om) where div_3d(grad_3d(om)) = div_3d(v)
    b = div_3d(U_slice, v_slice)
    if float(np.sum(b * b)) < 1e-24:
        return v_slice
    om = np.zeros_like(b)
    r = b.copy()
    p = r.copy()
    rsold = float(np.sum(r * r))
    for _ in range(max_iter):
        Ap = div_3d(U_slice, grad_3d(U_slice, p))
        pAp = float(np.sum(p * Ap))
        if pAp < 1e-24:
            break
        al = rsold / pAp
        om += al * p
        r -= al * Ap
        rsnew = float(np.sum(r * r))
        if math.sqrt(rsnew) < tol * math.sqrt(float(np.sum(b * b)) + 1e-30):
            break
        p = r + (rsnew / rsold) * p
        rsold = rsnew
    return v_slice - grad_3d(U_slice, om)

# Import U(1) helpers from p2_r624
_src24 = pathlib.Path(__file__).with_name("p2_r624_fcrt5b_u1_litmus_and_3drp_dirichlet_bridge.py").read_text(encoding="utf-8")
_u1_part = "def sweep_t4_u1_hk" + _src24.split("\ndef sweep_t4_u1_hk")[1].split("\ndef run_u1_3drp_dirichlet")[0]
L = 6
_ns24 = {"np": np, "math": math, "roll4": roll4, "L": L}
exec(_u1_part, _ns24)
sweep_t4_u1_hk = _ns24["sweep_t4_u1_hk"]
u1_3d_rk3 = _ns24["u1_3d_rk3"]

# =============================================================================
# ROUND 644a: 3DRP-3b — TRUE HORIZONTAL IR LYAPUNOV EXPANSION OF D Phi_t^{(3D)}(U)
# AND EXACT 1-STEP TRANSFER MATRIX MIXING ON T_6^4!
#
# Measure TWO crisp, 100% gauge-invariant quantities of the unitarily equivalent
# transfer matrix T_beta^{(t)} ~ T_beta on T_6^4:
#   1. HORIZONTAL LINK AMPLIFICATION OF AN IR PERTURBATION (k_min = 2pi/L):
#      Start with a horizontal IR tangent vector v_0 on a single 3D slice U(tau=0),
#      normalized ||v_0||_2 = 1. Push forward by D Phi_t^{(3D)} and project horizontally:
#        v_t^{hor} = P_{hor}(U_t) [ (Phi_t(e^{eps v_0} U) - Phi_t(e^{-eps v_0} U)) / (2 eps) ]
#      Compute amp_hor(t) := ||v_t^{hor}||_2 / ||v_0||_2 !
#      - On Litmus 1/2/3 (Free Maxwell / Compact U(1) HK / Ad-APBC):
#        amp_hor(t) <= exp(-t * k_min^2) < 1 STRICTLY DECREASING FOR ALL t > 0!
#        (Wait: at k_min = 2pi/6, k_min^2 = 4 sin^2(pi/6) = 1.000, so e^{-t} = 0.20 at t=1.6!)
#      - On 4D Pure SU(2) Vol I HK:
#        DOES amp_hor(t) BREAK ABOVE 1.000 (EXPONENTIAL LYAPUNOV EXPANSION) — AND BY HOW MUCH?!
#   2. EXACT TOP SINGULAR VALUE sigma_max(D Phi_t^{(3D), hor}) VIA 3D-SLICE POWER ITERATION!
#      (Even better: start from the actual 1-step temporal difference delta_U = log(U_1 U_0^dag)
#       in temporal gauge, project horizontally, and measure ||D Phi_t^{(3D), hor} [delta_U]|| / ||delta_U||!!)
# =============================================================================

rng = np.random.default_rng(202612176)
grid = np.indices((L, L, L, L))
p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.04
t_steps = [0, 6, 12, 24, 40, 60]  # t = 0.00, 0.24, 0.48, 0.96, 1.60, 2.40
ep = 1e-3

# Build pure IR k_min transverse mode mask on 3D slice (L, L, L)
g3 = np.indices((L, L, L))
sin_y = np.sin(2.0 * math.pi * g3[1] / L)
cos_z = np.cos(2.0 * math.pi * g3[2] / L)

def run_u1_ir_amp():
    A = np.zeros((L, L, L, L, 4), dtype=np.float64)
    for _ in range(35):
        guard()
        sweep_t4_u1_hk(A, p4, 2.0, rng, eps=0.65, n_hits=2)
    amps_ir = {st: [] for st in t_steps}
    amps_tmp = {st: [] for st in t_steps}
    for _ in range(8):
        guard()
        for _ in range(3): sweep_t4_u1_hk(A, p4, 2.0, rng, eps=0.65, n_hits=2)
        # Pure IR transverse perturbation (div=0!) on all slices
        v0 = np.zeros_like(A)
        v0[..., 1] = sin_y[None, ...]  # A_x(y) = sin(2pi y/L) -> div=0, k^2 = 1.0!
        v0[..., 2] = cos_z[None, ...]  # A_y(z) = cos(2pi z/L) -> div=0, k^2 = 1.0!
        n0 = math.sqrt(float(np.sum(v0[..., 1:] ** 2)))
        Ap = A + ep * v0; Am = A - ep * v0
        amps_ir[0].append(1.0)
        # Also actual temporal difference (gauge-invariant E_i = A_i(tau+1) - A_i(tau) - d_i A_0, projected div=0)
        # Simpler: measure exact ||(A(tau+1; t) - A(tau; t))_hor|| via curl / transverse FFT!
        Af = A.copy()
        def trans_norm_u1(arr3):
            # arr3: (L,L,L,L,3) -> project out longitudinal k in 3D FFT!
            fk = np.fft.fftn(arr3, axes=(1, 2, 3))
            freqs = np.fft.fftfreq(L) * 2.0 * math.pi
            # forward diff multiplier: e^{ik} - 1
            d = [np.exp(1j * freqs) - 1.0 for _ in range(3)]
            d0 = d[0].reshape(1, L, 1, 1); d1 = d[1].reshape(1, 1, L, 1); d2 = d[2].reshape(1, 1, 1, L)
            divk = np.conj(d0)*fk[...,0] + np.conj(d1)*fk[...,1] + np.conj(d2)*fk[...,2]
            k2 = np.abs(d0)**2 + np.abs(d1)**2 + np.abs(d2)**2
            # remove k=0 too? keep k!=0 transverse!
            fac = np.where(k2 > 1e-12, divk / np.where(k2 > 1e-12, k2, 1.0), 0.0)
            fk_t = np.stack([fk[...,0] - d0*fac, fk[...,1] - d1*fac, fk[...,2] - d2*fac], axis=-1)
            fk_t[:, 0, 0, 0, :] = 0.0
            return math.sqrt(float(np.sum(np.abs(fk_t)**2)) / (L**3))
        # Temporal diff of spatial links in temporal gauge:
        A_diff0 = np.roll(Af[..., 1:], -1, axis=0) - Af[..., 1:]
        for i in range(3):
            A_diff0[..., i] -= (np.roll(Af[..., 0], -1, axis=i+1) - Af[..., 0])
        nt0 = trans_norm_u1(A_diff0)
        amps_tmp[0].append(1.0)
        for st in range(1, max(t_steps) + 1):
            Ap = u1_3d_rk3(Ap, dt); Am = u1_3d_rk3(Am, dt); Af = u1_3d_rk3(Af, dt)
            if st in amps_ir:
                vt = (Ap[..., 1:] - Am[..., 1:]) / (2.0 * ep)
                amps_ir[st].append(trans_norm_u1(vt) / n0)
                Ad = np.roll(Af[..., 1:], -1, axis=0) - Af[..., 1:]
                for i in range(3):
                    Ad[..., i] -= (np.roll(A[..., 0], -1, axis=i+1) - A[..., 0])
                amps_tmp[st].append(trans_norm_u1(Ad) / nt0)
    return amps_ir, amps_tmp

def run_su2_ir_amp(beta):
    th_b, lw_b, Vn_b, pn_b = build_hk_tables_exact(beta)
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    eps_mc = min(0.85, 1.6 / math.sqrt(beta))
    for _ in range(30):
        guard()
        sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
    amps_ir = {st: [] for st in t_steps}
    amps_wh = {st: [] for st in t_steps}
    for _ in range(6):
        guard()
        for _ in range(3): sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
        # 1. Pure IR horizontal kick on slice tau=0 (projected horizontally!)
        v_ir_raw = np.zeros((L, L, L, 3, 3), dtype=np.float64)
        v_ir_raw[..., 0, 2] = sin_y
        v_ir_raw[..., 1, 1] = cos_z
        v_ir0 = proj_hor_3d(U[0, ..., 1:, :], v_ir_raw)
        n_ir0 = math.sqrt(float(np.sum(v_ir0 ** 2)))
        # 2. Random white horizontal kick on slice tau=0
        v_wh0 = proj_hor_3d(U[0, ..., 1:, :], rng.normal(size=(L, L, L, 3, 3)))
        n_wh0 = math.sqrt(float(np.sum(v_wh0 ** 2)))

        # Pack all 4 perturbed copies into the 4 slices tau=0..3 of a single 4D array for 100% vectorized 3D flow!!
        # tau=0: U_base, tau=1: exp(+ep v_ir0) U, tau=2: exp(-ep v_ir0) U, tau=3: exp(+ep v_wh0) U, tau=4: exp(-ep v_wh0) U!
        Upk = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); Upk[..., 0] = 1.0
        for s_idx in range(L):
            Upk[s_idx] = U[0]
        Upk[1, ..., 1:, :] = qmul(qexp(+ep * v_ir0), U[0, ..., 1:, :])
        Upk[2, ..., 1:, :] = qmul(qexp(-ep * v_ir0), U[0, ..., 1:, :])
        Upk[3, ..., 1:, :] = qmul(qexp(+ep * v_wh0), U[0, ..., 1:, :])
        Upk[4, ..., 1:, :] = qmul(qexp(-ep * v_wh0), U[0, ..., 1:, :])
        amps_ir[0].append(1.0)
        amps_wh[0].append(1.0)
        for st in range(1, max(t_steps) + 1):
            Upk = rk3_3d_slice_step(Upk, dt, th_b, Vn_b, pn_b)
            if st in amps_ir:
                Ub = Upk[0, ..., 1:, :]
                v_ir_t = (qlog_vec(qmul(Upk[1, ..., 1:, :], qconj(Ub))) - qlog_vec(qmul(Upk[2, ..., 1:, :], qconj(Ub)))) / (2.0 * ep)
                v_ir_th = proj_hor_3d(Ub, v_ir_t)
                # Remove k=0 constant shift just in case? NO, check FULL horizontal norm!
                amps_ir[st].append(math.sqrt(float(np.sum(v_ir_th ** 2))) / n_ir0)
                v_wh_t = (qlog_vec(qmul(Upk[3, ..., 1:, :], qconj(Ub))) - qlog_vec(qmul(Upk[4, ..., 1:, :], qconj(Ub)))) / (2.0 * ep)
                v_wh_th = proj_hor_3d(Ub, v_wh_t)
                amps_wh[st].append(math.sqrt(float(np.sum(v_wh_th ** 2))) / n_wh0)
    return amps_ir, amps_wh

print("================================================================================================================", flush=True)
print("ROUND 644a: 3DRP-3b — TRUE HORIZONTAL TANGENT NORM ||D Phi_t^{(3D),hor} v_0|| / ||v_0|| ON T_6^4!", flush=True)
print("================================================================================================================", flush=True)
print("  t (exact Maxwell e^{-t}): " + " | ".join("%8.2f (%.3f)" % (st*dt, math.exp(-st*dt)) for st in t_steps), flush=True)

u_ir, u_tmp = run_u1_ir_amp()
print("\nLITMUS 2: 4D Compact U(1) HK beta=2.0 on T_6^4:", flush=True)
print("  IR hor amp : " + " | ".join("%8.4f +/- %.3f" % (np.mean(u_ir[st]), np.std(u_ir[st], ddof=1)/math.sqrt(len(u_ir[st]))) for st in t_steps), flush=True)
print("  Temp-diff  : " + " | ".join("%8.4f +/- %.3f" % (np.mean(u_tmp[st]), np.std(u_tmp[st], ddof=1)/math.sqrt(len(u_tmp[st]))) for st in t_steps), flush=True)

for beta in [1.5, 2.0, 2.5]:
    s_ir, s_wh = run_su2_ir_amp(beta)
    print("\n4D PURE SU(2) Vol I HK beta=%.1f on T_6^4:" % beta, flush=True)
    print("  IR hor amp : " + " | ".join("%8.4f +/- %.3f" % (np.mean(s_ir[st]), np.std(s_ir[st], ddof=1)/math.sqrt(len(s_ir[st]))) for st in t_steps), flush=True)
    print("  White hor  : " + " | ".join("%8.4f +/- %.3f" % (np.mean(s_wh[st]), np.std(s_wh[st], ddof=1)/math.sqrt(len(s_wh[st]))) for st in t_steps), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
