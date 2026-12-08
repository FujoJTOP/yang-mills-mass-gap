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

# =============================================================================
# ROUND 640: 3DRP-2 MULTI-LENGTH (R=1, R=2) TEMPORAL-TEARING REBOUND ON T_8^4
# (SU(2) beta = 2.0, 2.5, 3.0 vs LITMUS 2: 4D Compact U(1) HK beta = 2.0)!
#
# Define 100% gauge-invariant, reflection-positive R x 1 flowed temporal Wilson loop:
#   W_{R x 1}^{(t)} = (1/2) Tr[ L_i^{(R)}(0, x) U_0(x + R*i) L_i^{(R)}(1, x)^dag U_0(x)^dag ]
# where L_i^{(R)}(tau, x) = prod_{m=0}^{R-1} U_i^{(t)}(tau, x + m*i) is the
# length-R flowed spatial Wilson line, and S_temp^{(R)}(t) := 1 - <W_{R x 1}^{(t)}>!
#
# TEST:
#   1. On Litmus 2 (4D Compact U(1) HK beta=2.0 on T_8^4):
#      Does S_temp^{(R)}(t) stay STRICTLY DECREASING for BOTH R=1 AND R=2 all the way to t=2.56?
#   2. On 4D SU(2) Vol I HK on T_8^4 (beta = 2.0, 2.5, 3.0):
#      Does S_temp^{(R=2)}(t) rebound UPWARD strongly even at beta = 2.5 AND beta = 3.0?!
#   3. Compare rebound scale t_*^{(R)}(beta) with our R616 gamma_3D(t) conformal departure!
# =============================================================================

rng = np.random.default_rng(202612171)
L = 8
grid = np.indices((L, L, L, L))
p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
dt = 0.04
t_steps = [0, 4, 10, 20, 32, 48, 64]  # t = 0.00, 0.16, 0.40, 0.80, 1.28, 1.92, 2.56

def eval_Stemp_R1_R2_su2(U_flow, U0_orig):
    U0 = U0_orig[..., 0, :]
    s1 = 0.0; s2 = 0.0
    for i in [1, 2, 3]:
        Ui = U_flow[..., i, :]
        # R = 1: P = U0(x) Ui(x+0) U0(x+i)^dag Ui(x)^dag -> 1 - P[...,0]
        P1 = qmul(qmul(U0, roll4(Ui, 0, -1)), qconj(qmul(Ui, roll4(U0, i, -1))))
        s1 += float(np.mean(1.0 - P1[..., 0]))
        # R = 2: L2(x) = Ui(x) Ui(x+i)
        L2 = qmul(Ui, roll4(Ui, i, -1))
        P2 = qmul(qmul(U0, roll4(L2, 0, -1)), qconj(qmul(L2, roll4(U0, i, -2))))
        s2 += float(np.mean(1.0 - P2[..., 0]))
    return s1 / 3.0, s2 / 3.0

# Import U(1) helpers from p2_r624
_src24 = pathlib.Path(__file__).with_name("p2_r624_fcrt5b_u1_litmus_and_3drp_dirichlet_bridge.py").read_text(encoding="utf-8")
_u1_part = "def sweep_t4_u1_hk" + _src24.split("\ndef sweep_t4_u1_hk")[1].split("\ndef run_u1_3drp_dirichlet")[0]
_ns24 = {"np": np, "math": math, "roll4": roll4, "L": L}
exec(_u1_part, _ns24)
sweep_t4_u1_hk = _ns24["sweep_t4_u1_hk"]
u1_3d_rk3 = _ns24["u1_3d_rk3"]

def eval_Stemp_R1_R2_u1(A_flow, A0_orig):
    A0 = A0_orig[..., 0]
    s1 = 0.0; s2 = 0.0
    for i in [1, 2, 3]:
        Ai = A_flow[..., i]
        th1 = A0 + roll4(Ai, 0, -1) - roll4(A0, i, -1) - Ai
        s1 += float(np.mean(1.0 - np.cos(th1)))
        L2 = Ai + roll4(Ai, i, -1)
        th2 = A0 + roll4(L2, 0, -1) - roll4(A0, i, -2) - L2
        s2 += float(np.mean(1.0 - np.cos(th2)))
    return s1 / 3.0, s2 / 3.0

print("================================================================================================================", flush=True)
print("ROUND 640: 3DRP-2 MULTI-LENGTH (R=1, R=2) TEMPORAL-TEARING REBOUND ON T_8^4 (SU(2) b=2.0,2.5,3.0 vs U(1) b=2.0)", flush=True)
print("================================================================================================================", flush=True)

def print_series(label, d1, d2):
    for r_lbl, d in [("R=1", d1), ("R=2", d2)]:
        vals = [float(np.mean(d[st])) for st in t_steps]
        diffs = [vals[i+1] - vals[i] for i in range(len(vals)-1)]
        ses = [float(np.std(np.array(d[t_steps[i+1]]) - np.array(d[t_steps[i]]), ddof=1)) / math.sqrt(len(d[0]))
               for i in range(len(vals)-1)]
        print("%-20s [%s] St: " % (label, r_lbl) + " -> ".join("%.5f" % v for v in vals), flush=True)
        print("  paired dSt (%s): " % r_lbl + " | ".join("%+.5f+/-%.5f" % (df, se) for df, se in zip(diffs, ses)), flush=True)

# 1. Litmus 2: U(1) HK beta = 2.0 on T_8^4
A = np.zeros((L, L, L, L, 4), dtype=np.float64)
for _ in range(35):
    guard()
    sweep_t4_u1_hk(A, p4, 2.0, rng, eps=0.65, n_hits=2)
u1_1 = {st: [] for st in t_steps}; u1_2 = {st: [] for st in t_steps}
for _ in range(12):
    guard()
    for _ in range(3): sweep_t4_u1_hk(A, p4, 2.0, rng, eps=0.65, n_hits=2)
    Ac = A.copy()
    v1, v2 = eval_Stemp_R1_R2_u1(Ac, A); u1_1[0].append(v1); u1_2[0].append(v2)
    for st in range(1, max(t_steps) + 1):
        Ac = u1_3d_rk3(Ac, dt)
        if st in u1_1:
            v1, v2 = eval_Stemp_R1_R2_u1(Ac, A); u1_1[st].append(v1); u1_2[st].append(v2)
print_series("LITMUS 2 U(1) b=2.0", u1_1, u1_2)

# 2. 4D SU(2) Vol I HK beta = 2.0, 2.5, 3.0 on T_8^4!
for beta in [2.0, 2.5, 3.0]:
    th_b, lw_b, Vn_b, pn_b = build_hk_tables_exact(beta)
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    eps_mc = min(0.85, 1.6 / math.sqrt(beta))
    for _ in range(30):
        guard()
        sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
    s_1 = {st: [] for st in t_steps}; s_2 = {st: [] for st in t_steps}
    for _ in range(10):
        guard()
        for _ in range(3): sweep_t4_su2(U, p4, th_b, lw_b, rng, eps=eps_mc, n_hits=2)
        Uc = U.copy()
        v1, v2 = eval_Stemp_R1_R2_su2(Uc, U); s_1[0].append(v1); s_2[0].append(v2)
        for st in range(1, max(t_steps) + 1):
            Uc = rk3_3d_slice_step(Uc, dt, th_b, Vn_b, pn_b)
            if st in s_1:
                v1, v2 = eval_Stemp_R1_R2_su2(Uc, U); s_1[st].append(v1); s_2[st].append(v2)
    print("", flush=True)
    print_series("4D SU(2) HK b=%.1f" % beta, s_1, s_2)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
