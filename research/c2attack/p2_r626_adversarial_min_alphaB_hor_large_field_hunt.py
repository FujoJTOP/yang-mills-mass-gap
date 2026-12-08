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
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]
gauge_transform = _ns["gauge_transform"]
project_horizontal_cg = _ns["project_horizontal_cg"]

# =============================================================================
# ROUND 626: ADVERSARIAL MINIMUM HUNT FOR 100% GAUGE-INVARIANT FCRT-3^{hor}
# OVER LARGE-FIELD CONFIGURATIONS ON T_4^4!
#
# Key strategic question for proving Conjecture I (Open Core I):
#   In Balaban's RG, large fields are the enemy. In FCRT, large fields
#   (Thin_Z2_Vortex: +129.7, Pure_Haar: +50, Thermal b=1.5: +14.9) look like
#   a MASSIVE ALLY!
#   TEST WHETHER *ANY* LARGE-FIELD 4D SU(2) CONFIGURATION U_0 (M0(0) >= 0.15)
#   CAN MAKE 100% GAUGE-INVARIANT alpha_B^{hor}(t; U_0) NEGATIVE AT t=0.48, 0.96!
#
# Adversarial classes on T_4^4:
#   1. Pure Abelian U(1)-embedded large-field Savvidy / constant-flux waves
#      (amp = 0.5, 1.0, 1.5, 2.2) -- tests if -2*R_{S^3} can beat 3-gluon sunset!
#   2. Constant-flux quantized Abelian toron (2D magnetic flux B_12 = 2*pi/L^2 * q)!
#   3. Thick & thin Z_2 center-vortex sheets (1-sheet & intersecting 2-sheets)!
#   4. Self-dual BPST instanton (rho = 0.8, 1.3, 1.8)!
#   5. Pure 2D / 3D dimensionally reduced large-field configs!
#   6. High-k UV checkerboard & low-k IR large-amplitude non-Abelian waves!
#   7. Random large-field configs with varying roughness spectra!
# =============================================================================

rng = np.random.default_rng(202612160)
L = 4; n_plaq = 6 * (L ** 4)
grid = np.indices((L, L, L, L))
thetas, logw, Vn, pn = build_hk_tables_exact(3.0)
dt = 0.04
t_steps = {6: 0.24, 12: 0.48, 20: 0.80}

def eval_fcrt3_hor_t4(U0, n_pr=10):
    m0_init, m1_init, _ = eval_SHK_and_grad(U0, thetas, Vn, pn)
    traj = {}
    Uc = U0.copy()
    max_st = max(t_steps)
    for st in range(1, max_st + 1):
        Uc = rk3_hk_step(Uc, dt, thetas, Vn, pn)
        if st in t_steps:
            m0, m1, gr = eval_SHK_and_grad(Uc, thetas, Vn, pn)
            traj[st] = (Uc.copy(), m0, m1, gr)
    ep = 4e-4
    tb_list = {st: [] for st in t_steps}
    ta_list = {st: [] for st in t_steps}
    for _ in range(n_pr):
        guard()
        z = rng.choice([-1.0, 1.0], size=U0.shape[:-1] + (3,))
        # Full ambient Rademacher probes -> unbiased estimator of TOTAL Term_B^{hor} = Term_{B,int} + Term_{O'Neill}!
        Up = qmul(qexp(+ep * z), U0)
        Um = qmul(qexp(-ep * z), U0)
        for st in range(1, max_st + 1):
            Up = rk3_hk_step(Up, dt, thetas, Vn, pn)
            Um = rk3_hk_step(Um, dt, thetas, Vn, pn)
            if st in t_steps:
                Ub, m0b, _, grb = traj[st]
                Sp, _, _ = eval_SHK_and_grad(Up, thetas, Vn, pn)
                Sm, _, _ = eval_SHK_and_grad(Um, thetas, Vn, pn)
                d2S = (Sp + Sm - 2.0 * m0b) / (ep * ep)
                v_raw = (qlog_vec(qmul(Up, qconj(Ub))) - qlog_vec(qmul(Um, qconj(Ub)))) / (2.0 * ep)
                _, om_t = project_horizontal_cg(Ub, v_raw, max_iter=80, tol=1e-11)
                tUp = gauge_transform(Up, -ep * om_t)
                tUm = gauge_transform(Um, +ep * om_t)
                w_hor = (qlog_vec(qmul(tUp, qconj(Ub))) + qlog_vec(qmul(tUm, qconj(Ub)))) / (ep * ep)
                tb = float(np.sum(grb * w_hor)) / n_plaq
                tb_list[st].append(tb)
                ta_list[st].append(d2S - tb)
    out = {}
    for st, tv in sorted(t_steps.items()):
        m1 = traj[st][2]
        arr = np.array(tb_list[st])
        arr_a = np.array(ta_list[st])
        out[tv] = (m1, float(np.mean(arr)) / max(m1, 1e-30),
                   float(np.std(arr, ddof=1)) / (math.sqrt(n_pr) * max(m1, 1e-30)),
                   float(np.mean(arr_a)) / max(m1, 1e-30))
    return m0_init, out

def report(name, U0, n_pr=8):
    m0_0, r = eval_fcrt3_hor_t4(U0, n_pr=n_pr)
    s = " | ".join("t=%.2f: aB=%+7.2f+/-%.2f (TA/M1=%+6.2f)" % (tv, v[1], v[2], v[3]) for tv, v in r.items())
    flag = " <-- NEG!!" if (r[0.48][1] + 2*r[0.48][2] < 0 or r[0.80][1] + 2*r[0.80][2] < 0) else ""
    print("%-24s M0=%.2f | %s%s" % (name, m0_0, s, flag), flush=True)

print("============================================================================================================================", flush=True)
print("ROUND 626: ADVERSARIAL LARGE-FIELD MINIMUM HUNT FOR 100% GAUGE-INVARIANT FCRT-3^{hor} ON T_4^4", flush=True)
print("============================================================================================================================", flush=True)

# 1. Pure Abelian U(1)-embedded large-field waves (already tested a=0.5,1.0,1.5,2.2 above -> keep a=1.5,2.2!)
for amp in [1.5, 2.2]:
    a = np.zeros((L, L, L, L, 4, 3))
    a[..., 0, 2] = amp * np.sin(2.0 * math.pi * grid[1] / L)
    a[..., 2, 2] = amp * np.sin(2.0 * math.pi * grid[3] / L)
    report("AbelianWave a=%.1f" % amp, qexp(a))

# 2. Quantized constant Abelian magnetic flux in (1,2) plane: F_12 = 2*pi*q / L^2 (exact periodic gauge!)
for q_flux in [1, 2, 4]:
    a = np.zeros((L, L, L, L, 4, 3))
    B0 = 2.0 * math.pi * q_flux / (L * L)
    a[..., 2, 2] = 0.5 * B0 * grid[1]
    a[:, L - 1, :, :, 1, 2] = -0.5 * B0 * L * grid[2][:, L - 1, :, :]
    report("ConstFluxU1 q=%d" % q_flux, qexp(a))

# 3. Thick & intersecting Z_2 center vortices
#    Thick vortex: spread pi rotation across 2 links (pi/2 each)
U_tv = np.zeros((L, L, L, L, 4, 4)); U_tv[..., 0] = 1.0
a_tv = np.zeros((L, L, L, L, 4, 3))
a_tv[0, 0, :, :, 0, 2] = math.pi / 2.0
a_tv[0, 1, :, :, 0, 2] = math.pi / 2.0
U_tv = qmul(qexp(0.05 * rng.normal(size=(L, L, L, L, 4, 3))), qexp(a_tv))
U_tv /= np.linalg.norm(U_tv, axis=-1, keepdims=True)
report("Thick_Z2_Vortex", U_tv)

# Intersecting 2-sheet Z_2 vortex (in (0,1) and (2,3) dual planes -> topological charge Q != 0!)
U_iv = np.zeros((L, L, L, L, 4, 4)); U_iv[..., 0] = 1.0
U_iv[0, 0, :, :, 0, 0] = -1.0
U_iv[:, :, 0, 0, 2, 0] = -1.0
U_iv = qmul(qexp(0.08 * rng.normal(size=(L, L, L, L, 4, 3))), U_iv)
U_iv /= np.linalg.norm(U_iv, axis=-1, keepdims=True)
report("Intersect_Z2_Vortex", U_iv)

# 4. BPST Instanton at rho = 0.8, 1.4
x = np.stack([(grid[mu] + 1) % L - 1.5 for mu in range(4)], axis=-1)
r2 = np.sum(x * x, axis=-1)
for rho in [0.8, 1.4]:
    fac = 1.6 / (r2 + rho * rho)
    a = np.zeros((L, L, L, L, 4, 3))
    a[..., 0, 0] = -fac * x[..., 1]; a[..., 0, 1] = -fac * x[..., 2]; a[..., 0, 2] = -fac * x[..., 3]
    a[..., 1, 0] = +fac * x[..., 0]; a[..., 1, 1] = +fac * x[..., 3]; a[..., 1, 2] = -fac * x[..., 2]
    a[..., 2, 0] = -fac * x[..., 3]; a[..., 2, 1] = +fac * x[..., 0]; a[..., 2, 2] = +fac * x[..., 1]
    a[..., 3, 0] = +fac * x[..., 2]; a[..., 3, 1] = -fac * x[..., 1]; a[..., 3, 2] = +fac * x[..., 0]
    report("BPST rho=%.1f" % rho, qexp(a))

# 5. Pure 2D large-field (constant in x2, x3) and 3D large-field (constant in x0)
a2d = np.zeros((L, L, L, L, 4, 3))
r2d = 1.0 * rng.normal(size=(L, L, 1, 1, 2, 3))
a2d[..., 0:2, :] = np.broadcast_to(r2d, (L, L, L, L, 2, 3))
report("DimRed_2D_Large", qexp(a2d))

a3d = np.zeros((L, L, L, L, 4, 3))
r3d = 0.8 * rng.normal(size=(1, L, L, L, 3, 3))
a3d[..., 1:4, :] = np.broadcast_to(r3d, (L, L, L, L, 3, 3))
report("DimRed_3D_Large", qexp(a3d))

# 6. Large-amplitude Non-Abelian intersecting waves (zero k=0)
for amp in [0.8, 1.5, 2.2]:
    a = np.zeros((L, L, L, L, 4, 3))
    a[..., 0, 2] = amp * np.sin(2.0 * math.pi * grid[1] / L)
    a[..., 1, 1] = amp * np.sin(2.0 * math.pi * grid[2] / L)
    a[..., 2, 0] = amp * np.sin(2.0 * math.pi * grid[3] / L)
    report("NonAbelianWave a=%.1f" % amp, qexp(a))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
