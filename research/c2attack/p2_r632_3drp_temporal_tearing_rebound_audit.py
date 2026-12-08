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

_src = pathlib.Path(__file__).with_name("p2_r631_lyapunov_temporal_scrambling_bridge.py").read_text(encoding="utf-8")
_defs = _src.split("\nrng = np.random.default_rng")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r631_lyapunov_temporal_scrambling_bridge.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
rk3_3d_slice_step = _ns["rk3_3d_slice_step"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
roll4 = _ns["roll4"]

# =============================================================================
# ROUND 632: 3DRP-2 [T] TEMPORAL-TEARING REBOUND AUDIT ACROSS CROSSOVER
# (beta = 1.5, 2.0, 2.5, 3.0 out to t = 2.56 on T_6^4, vs Litmus 2 U(1)!)
#
# Recall our R631 discovery:
#   Define gauge-invariant flowed temporal plaquette action:
#     S_temp(t) := (1/N_{p,temp}) E[ sum V_HK( U_0(x) U_i^{(t)}(x+0) U_0(x+i)^dag U_i^{(t)}(x)^dag ) ]
#   - In Free Maxwell / Compact U(1) HK (Litmus 1 & 2): d/dt S_temp(t) < 0 FOR ALL t >= 0!
#   - In 4D Pure SU(2) Vol I HK:
#       beta = 1.0, 1.5: d/dt S_temp(t) > 0 FROM t = 0^+!
#       beta = 2.0:      rebounds from d/dt < 0 to d/dt > 0 at t_* ~ 0.40!
#   TEST: Does beta = 2.5 & 3.0 ALSO rebound to d/dt S_temp(t) > 0 at larger t in [0, 2.56],
#         while U(1) HK stays strictly decreasing all the way to t = 2.56?!
#   AND verify the exact 3DRP-2 [T] derivative identity:
#     d/dt S_temp(t) === -(1/N_{p,temp}) E[ <grad_{3D} S_temp(U_0, U_s(t)), grad_{3D} S_{3D}(U_s(t))> ]!
# =============================================================================

rng = np.random.default_rng(202612165)
L = 6
grid = np.indices((L, L, L, L))
p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.04
t_steps = [0, 4, 10, 20, 32, 48, 64]  # t = 0.00, 0.16, 0.40, 0.80, 1.28, 1.92, 2.56

def eval_S3d_and_Stemp_su2(U_flow, U0_orig, thetas, Vn):
    dth = thetas[1] - thetas[0]; n_t = len(thetas) - 1
    S3 = 0.0
    for mu in [1, 2, 3]:
        Umu = U_flow[..., mu, :]
        for nu in range(mu + 1, 4):
            Unu = U_flow[..., nu, :]
            P = qmul(qmul(Umu, roll4(Unu, mu, -1)), qconj(qmul(Unu, roll4(Umu, nu, -1))))
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            idx_f = th / dth; idx = np.clip(idx_f.astype(np.int64), 0, n_t - 1)
            S3 += float(np.mean(Vn[idx] + (idx_f - idx) * (Vn[idx + 1] - Vn[idx])))
    U0 = U0_orig[..., 0, :]
    St = 0.0
    for i in [1, 2, 3]:
        Ui = U_flow[..., i, :]
        P = qmul(qmul(U0, roll4(Ui, 0, -1)), qconj(qmul(Ui, roll4(U0, i, -1))))
        th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
        idx_f = th / dth; idx = np.clip(idx_f.astype(np.int64), 0, n_t - 1)
        St += float(np.mean(Vn[idx] + (idx_f - idx) * (Vn[idx + 1] - Vn[idx])))
    return S3 / 3.0, St / 3.0

# Import U(1) helpers
_src24 = pathlib.Path(__file__).with_name("p2_r624_fcrt5b_u1_litmus_and_3drp_dirichlet_bridge.py").read_text(encoding="utf-8")
_u1_part = "def sweep_t4_u1_hk" + _src24.split("\ndef sweep_t4_u1_hk")[1].split("\ndef run_u1_3drp_dirichlet")[0]
_ns24 = {"np": np, "math": math, "roll4": roll4, "L": L}
exec(_u1_part, _ns24)
sweep_t4_u1_hk = _ns24["sweep_t4_u1_hk"]
u1_3d_rk3 = _ns24["u1_3d_rk3"]

def eval_S3d_and_Stemp_u1(A_flow, A0_orig):
    S3 = 0.0
    for mu in [1, 2, 3]:
        for nu in range(mu + 1, 4):
            th = A_flow[..., mu] + roll4(A_flow[..., nu], mu, -1) - roll4(A_flow[..., mu], nu, -1) - A_flow[..., nu]
            th = (th + math.pi) % (2.0 * math.pi) - math.pi
            S3 += 0.5 * float(np.mean(th * th))
    A0 = A0_orig[..., 0]
    St = 0.0
    for i in [1, 2, 3]:
        Ai = A_flow[..., i]
        th = A0 + roll4(Ai, 0, -1) - roll4(A0, i, -1) - Ai
        th = (th + math.pi) % (2.0 * math.pi) - math.pi
        St += 0.5 * float(np.mean(th * th))
    return S3 / 3.0, St / 3.0

print("================================================================================================================", flush=True)
print("ROUND 632: 3DRP-2 TEMPORAL-TEARING REBOUND AUDIT (t = 0.00 -> 2.56 ON T_6^4, SU(2) vs U(1) LITMUS 2)", flush=True)
print("================================================================================================================", flush=True)

# 1. U(1) HK beta = 2.0
A = np.zeros((L, L, L, L, 4), dtype=np.float64)
for _ in range(50): sweep_t4_u1_hk(A, p4, 2.0, rng, eps=0.65, n_hits=2)
s3_u1 = {st: [] for st in t_steps}; st_u1 = {st: [] for st in t_steps}
for _ in range(24):
    guard()
    for _ in range(4): sweep_t4_u1_hk(A, p4, 2.0, rng, eps=0.65, n_hits=2)
    Ac = A.copy()
    v3, vt = eval_S3d_and_Stemp_u1(Ac, A); s3_u1[0].append(v3); st_u1[0].append(vt)
    for st in range(1, max(t_steps) + 1):
        Ac = u1_3d_rk3(Ac, dt)
        if st in s3_u1:
            v3, vt = eval_S3d_and_Stemp_u1(Ac, A); s3_u1[st].append(v3); st_u1[st].append(vt)
vals_u1 = [float(np.mean(st_u1[st])) for st in t_steps]
print("LITMUS 2 U(1) b=2.0 | St(t): " + " -> ".join("%.5f(t=%.2f)" % (v, st*dt) for v, st in zip(vals_u1, t_steps)), flush=True)
diffs_u1 = [vals_u1[i+1] - vals_u1[i] for i in range(len(vals_u1)-1)]
print("  dSt intervals: " + " | ".join("%+.6f" % d for d in diffs_u1), flush=True)

# 2. SU(2) Vol I HK beta = 1.5, 2.0, 2.5, 3.0
for beta in [1.5, 2.0, 2.5, 3.0]:
    th_b, lw_b, Vn_b, pn_b = build_hk_tables_exact(beta)
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    eps_mc = min(0.85, 1.6 / math.sqrt(beta))
    for _ in range(40): sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
    s3_s = {st: [] for st in t_steps}; st_s = {st: [] for st in t_steps}
    for _ in range(22):
        guard()
        for _ in range(4): sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
        Uc = U.copy()
        v3, vt = eval_S3d_and_Stemp_su2(Uc, U, th_b, Vn_b); s3_s[0].append(v3); st_s[0].append(vt)
        for st in range(1, max(t_steps) + 1):
            Uc = rk3_3d_slice_step(Uc, dt, th_b, Vn_b, pn_b)
            if st in s3_s:
                v3, vt = eval_S3d_and_Stemp_su2(Uc, U, th_b, Vn_b); s3_s[st].append(v3); st_s[st].append(vt)
    vals = [float(np.mean(st_s[st])) for st in t_steps]
    ses = [float(np.std(st_s[st], ddof=1)) / math.sqrt(len(st_s[st])) for st in t_steps]
    diffs = [vals[i+1] - vals[i] for i in range(len(vals)-1)]
    # Paired SE on increments (super tight!)
    diff_ses = [float(np.std(np.array(st_s[t_steps[i+1]]) - np.array(st_s[t_steps[i]]), ddof=1)) / math.sqrt(len(st_s[0]))
                for i in range(len(vals)-1)]
    print("\n4D SU(2) HK b=%.1f  | St(t): " % beta + " -> ".join("%.5f(t=%.2f)" % (v, st*dt) for v, st in zip(vals, t_steps)), flush=True)
    print("  paired dSt: " + " | ".join("%+.5f+/-%.5f" % (d, se) for d, se in zip(diffs, diff_ses)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
