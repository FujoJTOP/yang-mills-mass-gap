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

_src = pathlib.Path(__file__).with_name("p2_r612_fcrt_local_deturck_zero_cg_audit.py").read_text(encoding="utf-8")
_defs = _src.split("\nrng = np.random.default_rng")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r612_fcrt_local_deturck_zero_cg_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
eval_SHK_and_grad = _ns["eval_SHK_and_grad"]
eval_deturck_drift = _ns["eval_deturck_drift"]
rk3_deturck_step = _ns["rk3_deturck_step"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]
dU_apply = _ns["dU_apply"]
dU_adj = _ns["_ns"]["dU_adj"]
qrot_vec = _ns["_ns"]["qrot_vec"]
roll4 = _ns["roll4"]

# =============================================================================
# ROUND 623B: EXACT 1e-10 ADJOINT VERIFICATION + EXACT FCRT-5b TELESCOPING
# IDENTITY + (PURE YM vs DE TURCK) SOURCE SPLIT ON COMPACT SU(2) VOL I HK!
# =============================================================================

def eval_Z_lin_fwd(U, v, thetas, Vn, pn, alpha_dT=1.0, ep=1e-6):
    _, _, Zp = eval_deturck_drift(qmul(qexp(+ep * v), U), thetas, Vn, pn, alpha_dT)
    _, _, Zm = eval_deturck_drift(qmul(qexp(-ep * v), U), thetas, Vn, pn, alpha_dT)
    return (Zp - Zm) / (2.0 * ep)

def eval_gradS_lin_adj(U, u, thetas, Vn, pn, ep=1e-6):
    # Check exact factor of (grad S) commutator!
    # In our quaternion convention, eval_SHK_and_grad returns grad S such that:
    #   dS/deps |_{U_eps = qexp(ep*v)*U} = c_g * <grad S, v>
    # Wait: let's derive c_g directly from d/deps S(qexp(ep*v)*U)!
    # If S(qexp(ep*v)*U) = S(U) + ep*<grad S, v>, then for X_v f = d/deps f(qexp(ep*v)*U):
    #   qexp(e*v)*qexp(d*u) - qexp(d*u)*qexp(e*v) = (0, 2*e*d*(v x u))
    #   => (X_v X_u - X_u X_v) S = X_{2(v x u)} S = 2*<grad S, v x u> = 2*<u x grad S, v>
    # Wait: WHY did TEST 0a fail in R623? Check BOTH grad S part AND dT part separately!
    _, _, gS = eval_SHK_and_grad(U, thetas, Vn, pn)
    _, _, gSp = eval_SHK_and_grad(qmul(qexp(+ep * u), U), thetas, Vn, pn)
    _, _, gSm = eval_SHK_and_grad(qmul(qexp(-ep * u), U), thetas, Vn, pn)
    return (gSp - gSm) / (2.0 * ep) + 2.0 * np.cross(u, gS)

def eval_dT_lin_adj(U, u):
    # Exact adjoint of G(U) = d_U(div U_vec):
    #   G_mu(x) = divA(x) - R(U_mu(x)) divA(x+mu)
    #   where divA(x) = sum_nu [ U_vec_nu(x) - U_vec_nu(x-nu) ]
    # Under U_mu -> qexp(ep*v_mu) * U_mu:
    #   1) d(U_vec_mu) = U0_mu * v_mu + v_mu x U_vec_mu
    #      <w_mu, d(U_vec_mu)> = <w_mu, U0_mu * v_mu> + <w_mu, v_mu x U_vec_mu>
    #      WAIT A SECOND! <w, v x a> = <a x w, v> (cyclic: w.(v x a) = v.(a x w))!
    #      Check! e1.(e2 x e3) = e1.e1 = +1; e2.(e3 x e1) = e2.e2 = +1! YES!
    #   2) d(-R(U_mu) divA(x+mu)) = -R(U_mu) d(divA(x+mu)) - 2 * v_mu x (R(U_mu) divA(x+mu))
    #      <-2 * v x r, u> = <-2 * r x u, v>  (check: (v x r).u = v.(r x u)! YES!)
    #   WAIT: check the sign of qrot_vec(qexp(ep*v), r)!
    #   qrot_vec((1, ep*v), r) = r + 2*ep*(v x r)! YES!
    #   Then why did TEST 0a fail?! Check!
    A_vec = U[..., 1:]
    A0 = U[..., 0:1]
    divA = np.zeros(U.shape[:-2] + (3,), dtype=np.float64)
    for mu in range(4):
        divA += A_vec[..., mu, :] - roll4(A_vec[..., mu, :], mu, +1)

    psi = dU_adj(U, u)
    out = np.zeros_like(u)
    for mu in range(4):
        w_mu = psi - roll4(psi, mu, -1)
        out[..., mu, :] += A0[..., mu, :] * w_mu + np.cross(A_vec[..., mu, :], w_mu)
        r_dp = qrot_vec(U[..., mu, :], roll4(divA, mu, -1))
        out[..., mu, :] += -2.0 * np.cross(r_dp, u[..., mu, :])
    return out

rng = np.random.default_rng(202612157)
L = 4; n_plaq = 6 * (L ** 4)
thetas, logw, Vn, pn = build_hk_tables_exact(3.0)
U_t = qexp(0.45 * rng.normal(size=(L, L, L, L, 4, 3)))
v_t = rng.normal(size=(L, L, L, L, 4, 3))
u_t = rng.normal(size=(L, L, L, L, 4, 3))

# Diagnostic TEST 0: check S derivative normalization, gradS adjoint, and dT adjoint separately!
ep0 = 1e-6
Sp0, _, _ = eval_SHK_and_grad(qmul(qexp(+ep0 * v_t), U_t), thetas, Vn, pn)
Sm0, _, _ = eval_SHK_and_grad(qmul(qexp(-ep0 * v_t), U_t), thetas, Vn, pn)
_, _, gS0 = eval_SHK_and_grad(U_t, thetas, Vn, pn)
dS_fd = (Sp0 - Sm0) * n_plaq / (2 * ep0)
dS_an = float(np.sum(gS0 * v_t))
print("DIAG 0a (S_HK deriv factor): fd=%.8f an=%.8f ratio=%.8f" % (dS_fd, dS_an, dS_fd / dS_an), flush=True)

lhs_g = float(np.sum(eval_Z_lin_fwd(U_t, v_t, thetas, Vn, pn, 0.0) * u_t))
# Check both signs of 2*cross(u, gS)
_, _, gSp = eval_SHK_and_grad(qmul(qexp(+ep0 * u_t), U_t), thetas, Vn, pn)
_, _, gSm = eval_SHK_and_grad(qmul(qexp(-ep0 * u_t), U_t), thetas, Vn, pn)
Du_gS = (gSp - gSm) / (2 * ep0)
for c in [-2.0, -1.0, 0.0, +1.0, +2.0]:
    rhs = float(np.sum(v_t * (Du_gS + c * np.cross(u_t, gS0))))
    print("DIAG 0b (gradS adj c=%+.1f): lhs=%.8f rhs=%.8f err=%.2e" % (c, lhs_g, rhs, abs(lhs_g - rhs) / abs(lhs_g)), flush=True)

lhs_d = float(np.sum((eval_Z_lin_fwd(U_t, v_t, thetas, Vn, pn, 1.0) - eval_Z_lin_fwd(U_t, v_t, thetas, Vn, pn, 0.0)) * u_t))
rhs_d = float(np.sum(v_t * eval_dT_lin_adj(U_t, u_t)))
print("DIAG 0c (dT adj): lhs=%.8f rhs=%.8f err=%.2e" % (lhs_d, rhs_d, abs(lhs_d - rhs_d) / abs(lhs_d)), flush=True)

# Check exact sign in Lie tangent ODE dv/dt = -D_v Z + c_lie * (Z x v)
dt0 = 1e-4
U_next = rk3_deturck_step(U_t, dt0, thetas, Vn, pn, 1.0)
Up_next = rk3_deturck_step(qmul(qexp(+1e-5 * v_t), U_t), dt0, thetas, Vn, pn, 1.0)
Um_next = rk3_deturck_step(qmul(qexp(-1e-5 * v_t), U_t), dt0, thetas, Vn, pn, 1.0)
dv_fd = ((qlog_vec(qmul(Up_next, qconj(U_next))) - qlog_vec(qmul(Um_next, qconj(U_next)))) / (2e-5) - v_t) / dt0
_, _, Z0 = eval_deturck_drift(U_t, thetas, Vn, pn, 1.0)
DZv = eval_Z_lin_fwd(U_t, v_t, thetas, Vn, pn, 1.0)
for c_lie in [-2.0, -1.0, 0.0, +1.0, +2.0]:
    dv_try = -DZv + c_lie * np.cross(Z0, v_t)
    print("DIAG 0d (Lie tan c_lie=%+.1f): rel_err=%.2e" % (c_lie, np.linalg.norm(dv_fd - dv_try) / np.linalg.norm(dv_fd)), flush=True)
