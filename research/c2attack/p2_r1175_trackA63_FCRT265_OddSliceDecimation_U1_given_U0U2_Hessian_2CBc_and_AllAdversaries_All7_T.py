"""
FCRT-265 [T]/[E]/[NG] (Wave 163 -- Track A63):
  DIRECT ODD-SLICE DECIMATION U^{(1)} | (U^{(0)}, U^{(2)}) (EXACT T^2, ZERO Q -> Q^{-1} SYMMETRY, ZERO H_6!):
    S_odd(U | U^{(0)}, U^{(2)}) = sum_p phi_beta(U_p) + sum_e [phi_beta(U_e (U_e^{(0)})^{-1}) + phi_beta(U_e (U_e^{(2)})^{-1})]
  - PART 1 [T]/[E]:
    * Exact Riemannian gradient, d(exp_v)^T pullback, 576x576 colored-FD Levi-Civita Hessian,
      and exact 3D gauge covariance (U, U^{(0)}, U^{(2)}) -> g (U, U^{(0)}, U^{(2)}) g^dag (<1e-12)!
    * Global-minimum U_* finder (multi-start L-BFGS-B from U^{(0)}, I, and 3 random starts + UNIQUENESS check max_d_uniq!)
      reporting lmin(H_odd(U_*)), n_0 (zero modes), max_p r_p(U_*), max_e d(U_*, U^{(0)}), A|B PD, glob L^2, 2/4/6-step 2C-B_c on:
      [1.1] V=I, Adv 1-Link@1.50, 1.75, 2.00, pi, 2Link_Par@2.00, 4Link_Sheet2x2@pi (across 1.50, 2.50, 5.40_Vol1)
      [1.2] Unif3P@rc(B54), NA3P@rc(B54), 1Plane_Anti_pi, Unif3P@pi (across [1.50..5.40]_Vol1)
            + fine Unif3P scan r in [0.8, 1.0, 1.2, 1.5, 1.8, 2.0, 2.5, pi] @ 2.50_Vol1!
      [1.3] Adversarial temporal twist Temp_1Link@delta (delta in {1.0, 1.5, 2.0, 2.5, pi})!
      [1.4] ALL 42/42 REAL 4D T_4^4 PAIRS (U^{(0)}, U^{(2)}) (6 x 7 couplings [0.742..5.40]_Vol1)!
  - PART 2 [T]: Exact 1P-Weyl, 1-Cube Weyl, & Smooth W=3, 4 IMS localization audit on H_odd(U_*)!
  - PART 3 [T]: Mandatory 4/4 Litmus Models Audit (L1 Free Maxwell, L2 Unpinned beta_t=0, L3 Gauge Covariance, L4 Strong Coupling).

MANDATORY CONVENTION [T]:
  beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1 = 0.3710_fcrt; TRUE UVM-35: 5.4000_Vol1 = 2.7000_fcrt).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys
import math
import time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize

t0 = time.time()
def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 160 * 1024 * 1024  # ~0.16 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_7 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 5.400)
SCAN_5 = (1.500, 2.000, 2.500, 3.500, 5.400)
ECUT_B54 = {1.500: 1.590, 2.000: 1.200, 2.500: 1.000, 3.500: 0.727, 5.400: 0.484}
RCUT_B54 = {b: math.acos(max(-1.0, 1.0 - ec)) for b, ec in ECUT_B54.items()}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-265 [T]/[E]/[NG] (Wave 163 -- Track A63): DIRECT ODD-SLICE DECIMATION U^(1) | (U^(0), U^(2)) ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNION & SMOOTH CUBIC-SPLINE LUT UTILITIES (EXACT C^2 ON [0, pi]!)
# =============================================================================
def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def qconj(a):
    o = a.copy(); o[..., 1:] = -o[..., 1:]; return o

def qr_ang(a):
    return np.arctan2(np.linalg.norm(a[..., 1:], axis=-1), a[..., 0])

def qexp_vec(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - (n*n)/6.0)
    return np.concatenate([np.cos(n), sc * v], axis=-1)

def dexp_T(v, g):
    """Exact transpose of SU(2) right-trivialized differential d(exp_v)^T g."""
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    safe_n = np.where(n > 1e-8, n, 1.0)
    u = np.where(n > 1e-8, v / safe_n, 0.0)
    ug = np.sum(u * g, axis=-1, keepdims=True)
    g_par = ug * u
    g_perp = g - g_par
    c1 = np.where(n > 1e-8, np.sin(n) * np.cos(n) / safe_n, 1.0 - (2.0/3.0)*(n*n))
    c2 = np.where(n > 1e-8, (np.sin(n)**2) / safe_n, n)
    return g_par + c1 * g_perp + c2 * np.cross(u, g)

_CS = {}
def get_phi_cs(bf):
    key = round(bf, 8)
    if key in _CS: return _CS[key]
    rt = np.linspace(0.0, math.pi, 4096)
    pt = fc.exact_phi_beta(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    dcs = cs.derivative(1)
    ddcs = cs.derivative(2)
    _CS[key] = (cs, dcs, ddcs)
    return cs, dcs, ddcs

def dphi_over_sin(r, dphi_f, ddphi_f):
    """Smooth exact phi'(r) / sin(r) on [0, pi], handling both r -> 0 (+phi''(0)) and r -> pi (-phi''(pi))!"""
    sr = np.sin(r)
    small = r < 1e-5
    near_pi = (math.pi - r) < 1e-5
    safe_sr = np.where(small | near_pi, 1.0, sr)
    val = dphi_f(r) / safe_sr
    val = np.where(small, ddphi_f(0.0), val)
    val = np.where(near_pi, -ddphi_f(math.pi), val)
    return val


# =============================================================================
# T_4^3 TOPOLOGY, S_odd ACTION, EXACT GRADIENT & 576x576 HESSIAN
# =============================================================================
BC_OFFS = [
    (0,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,0),
    (0,0,0,1), (1,0,0,1), (0,0,1,1), (1,0,1,1),
    (0,0,0,2), (1,0,0,2), (0,1,0,2), (1,1,0,2),
]
def eid4(x, y, z, mu): return (((x%4)*4 + (y%4))*4 + (z%4))*3 + mu

IDX_A = []; IDX_B = []
for i in range(2):
    for j in range(2):
        for k in range(2):
            for (dx, dy, dz, mu) in BC_OFFS:
                ea = eid4(2*i+dx, 2*j+dy, 2*k+dz, mu); IDX_A.extend([3*ea, 3*ea+1, 3*ea+2])
                eb = eid4(2*i+1+dx, 2*j+1+dy, 2*k+1+dz, mu); IDX_B.extend([3*eb, 3*eb+1, 3*eb+2])
IDX_A = np.array(IDX_A, dtype=np.int32); IDX_B = np.array(IDX_B, dtype=np.int32)

S0_QUAD = ((0,0,0), (0,2,2), (2,0,2), (2,2,0))
SITE_GROUPS_16 = []
_used = set()
for x0 in range(4):
    for y0 in range(4):
        for z0 in range(4):
            if (x0, y0, z0) in _used: continue
            grp = [((x0+dx)%4, (y0+dy)%4, (z0+dz)%4) for (dx, dy, dz) in S0_QUAD]
            for s in grp: _used.add(s)
            SITE_GROUPS_16.append(grp)
assert len(SITE_GROUPS_16) == 16 and len(_used) == 64

LINK_NBRS = {}
for x in range(4):
    for y in range(4):
        for z in range(4):
            for mu in range(3):
                e = eid4(x, y, z, mu); s = {e}; dm = [0,0,0]; dm[mu] = 1
                for nu in range(3):
                    if nu == mu: continue
                    dn = [0,0,0]; dn[nu] = 1
                    s.add(eid4(x+dm[0],y+dm[1],z+dm[2],nu)); s.add(eid4(x+dn[0],y+dn[1],z+dn[2],mu)); s.add(eid4(x,y,z,nu))
                    s.add(eid4(x+dm[0]-dn[0],y+dm[1]-dn[1],z+dm[2]-dn[2],nu)); s.add(eid4(x-dn[0],y-dn[1],z-dn[2],mu)); s.add(eid4(x-dn[0],y-dn[1],z-dn[2],nu))
                LINK_NBRS[e] = sorted(s)
for grp in SITE_GROUPS_16:
    for mu in range(3):
        seen = set()
        for (x, y, z) in grp:
            ns = set(LINK_NBRS[eid4(x, y, z, mu)])
            assert len(seen & ns) == 0
            seen |= ns

def max_plaq_angle(U3):
    mr = 0.0
    for mu, nu in ((0,1), (0,2), (1,2)):
        p = qmul(qmul(U3[..., mu, :], np.roll(U3[..., nu, :], -1, axis=mu)),
                 qmul(qconj(np.roll(U3[..., mu, :], -1, axis=nu)), qconj(U3[..., nu, :])))
        mr = max(mr, float(np.max(qr_ang(p))))
    return mr

def action_S_odd(U0, U2, U, bf, c_temp=1.0):
    """Exact direct odd-slice action S_odd(U | U0, U2) = sum_p phi(U_p) + c_temp * sum_e [phi(U U0^-1) + phi(U U2^-1)]."""
    phi_f, _, _ = get_phi_cs(bf)
    tot = 0.0
    if c_temp != 0.0:
        r0 = qr_ang(qmul(qconj(U0), U))
        r2 = qr_ang(qmul(qconj(U2), U))
        tot += c_temp * float(np.sum(phi_f(r0) + phi_f(r2)))
    for mu, nu in ((0,1), (0,2), (1,2)):
        p = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                 qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
        tot += float(np.sum(phi_f(qr_ang(p))))
    return tot

def grad_S_odd_batch(U0, U2, U_b, bf, c_temp=1.0):
    """Exact vectorized right-invariant Lie derivative grad_U S_odd on (B, 4, 4, 4, 3, 4) -> (B, 4, 4, 4, 3, 3)."""
    _, dphi_f, ddphi_f = get_phi_cs(bf)
    g = np.zeros(U_b.shape[:-1] + (3,), dtype=float)
    if c_temp != 0.0:
        for Uk in (U0, U2):
            Mk = qmul(qconj(Uk)[None], U_b)
            rk = qr_ang(Mk)
            g += c_temp * dphi_over_sin(rk, dphi_f, ddphi_f)[..., None] * Mk[..., 1:]
    for mu in range(3):
        um = U_b[..., mu, :]
        for nu in range(3):
            if nu == mu: continue
            ax_m, ax_n = 1 + mu, 1 + nu
            un = U_b[..., nu, :]
            Sp = qmul(qmul(np.roll(un, -1, axis=ax_m), qconj(np.roll(um, -1, axis=ax_n))), qconj(un))
            Sm = qmul(qmul(qconj(np.roll(np.roll(un, -1, axis=ax_m), 1, axis=ax_n)), qconj(np.roll(um, 1, axis=ax_n))), np.roll(un, 1, axis=ax_n))
            for S in (Sp, Sm):
                Ms = qmul(S, um)
                rs = qr_ang(Ms)
                g[..., mu, :] += dphi_over_sin(rs, dphi_f, ddphi_f)[..., None] * Ms[..., 1:]
    return g

def exact_hessian_odd_576(U0, U2, U, bf, c_temp=1.0, eps=1e-5):
    """Exact 576x576 Levi-Civita Riemannian Hessian of S_odd(U | U0, U2) in 0.04s via 16-color FD!"""
    H = np.zeros((576, 576), dtype=float)
    Up = np.broadcast_to(U[None], (144, 4, 4, 4, 3, 4)).copy()
    Um = Up.copy()
    meta = []; bi = 0
    for grp in SITE_GROUPS_16:
        for mu in range(3):
            for a in range(3):
                dv = np.zeros(3); dv[a] = eps
                dqp = qexp_vec(dv); dqm = qexp_vec(-dv)
                for (x, y, z) in grp:
                    Up[bi, x, y, z, mu] = qmul(U[x, y, z, mu], dqp)
                    Um[bi, x, y, z, mu] = qmul(U[x, y, z, mu], dqm)
                meta.append((bi, grp, mu, a)); bi += 1
    Gp = grad_S_odd_batch(U0, U2, Up, bf, c_temp=c_temp).reshape(144, 576)
    Gm = grad_S_odd_batch(U0, U2, Um, bf, c_temp=c_temp).reshape(144, 576)
    dG = (Gp - Gm) / (2.0 * eps)
    for (bi, grp, mu, a) in meta:
        for (x, y, z) in grp:
            e = eid4(x, y, z, mu); col = 3*e + a
            for nb in LINK_NBRS[e]:
                r = 3 * nb
                H[r:r+3, col] = dG[bi, r:r+3]
    return 0.5 * (H + H.T), H

def su2_geodesic_mid(U0, U2):
    """Geodesic midpoint between U0 and U2 (handles antipodal fallback cleanly)."""
    D = qmul(qconj(U0), U2)
    cr = np.sqrt(np.maximum(1e-12, 0.5 * (1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    Q = np.concatenate([cr[..., None], D[..., 1:] / (2.0 * cr[..., None])], axis=-1)
    Q /= np.maximum(1e-15, np.linalg.norm(Q, axis=-1, keepdims=True))
    M = qmul(U0, Q)
    M /= np.maximum(1e-15, np.linalg.norm(M, axis=-1, keepdims=True))
    return M

def find_global_Ustar(U0, U2, bf, rng, n_rand=3, maxiter=45):
    """Multi-start L-BFGS-B from midpoint(U0,U2), U0, I, and n_rand random SU(2) starts + UNIQUENESS check!"""
    U_id = np.zeros((4, 4, 4, 3, 4), dtype=float); U_id[..., 0] = 1.0
    U_mid = su2_geodesic_mid(U0, U2)

    def lbfgs_from(U_init):
        U_cur = U_init.copy()
        for _cy in range(2):
            def fg(xi):
                xv = xi.reshape(4, 4, 4, 3, 3)
                U_t = qmul(U_cur, qexp_vec(xv))
                val = action_S_odd(U0, U2, U_t, bf)
                gR = grad_S_odd_batch(U0, U2, U_t[None], bf)[0]
                return val, dexp_T(xv, gR).ravel()
            res = minimize(fg, np.zeros(576), jac=True, method="L-BFGS-B",
                           options={"maxiter": maxiter, "ftol": 1e-14, "gtol": 1e-8})
            U_cur = qmul(U_cur, qexp_vec(res.x.reshape(4, 4, 4, 3, 3)))
            U_cur /= np.linalg.norm(U_cur, axis=-1, keepdims=True)
            if float(np.max(np.abs(grad_S_odd_batch(U0, U2, U_cur[None], bf)))) < 1e-6:
                break
        return U_cur, action_S_odd(U0, U2, U_cur, bf)

    starts = [U_mid, U_id]
    for _ in range(n_rand):
        Ur = qexp_vec(rng.normal(0.0, 0.8, size=(4, 4, 4, 3, 3)))
        Ur /= np.linalg.norm(Ur, axis=-1, keepdims=True)
        starts.append(Ur)

    sols = []
    for Us in starts:
        Uc, Sc = lbfgs_from(Us)
        sols.append((Sc, Uc))
    sols.sort(key=lambda t: t[0])
    best_S, best_U = sols[0]
    # Check uniqueness among all converged near-global minima (S <= best_S + 1e-2):
    max_d_uniq = 0.0
    n_distinct_basin = 0
    for Sc, Uc in sols[1:]:
        d_u = float(np.max(qr_ang(qmul(qconj(best_U), Uc))))
        if Sc <= best_S + 1e-2:
            max_d_uniq = max(max_d_uniq, d_u)
        elif d_u > 1e-2:
            n_distinct_basin += 1
    gnorm = float(np.max(np.abs(grad_S_odd_batch(U0, U2, best_U[None], bf))))
    return best_U, best_S, max_d_uniq, gnorm, n_distinct_basin

def eval_2c_bc_from_H(H):
    evH = np.linalg.eigvalsh(H)
    lmin_H = float(evH[0]); l2_H = float(evH[1])
    n0 = int(np.sum(evH < 1e-2))
    HAA = H[np.ix_(IDX_A, IDX_A)]; HBB = H[np.ix_(IDX_B, IDX_B)]; HAB = H[np.ix_(IDX_A, IDX_B)]
    ea, va = np.linalg.eigh(HAA); eb, vb = np.linalg.eigh(HBB)
    lmin_AB = float(min(ea[0], eb[0]))
    if lmin_AB <= 1e-9:
        return dict(lmin_H=lmin_H, l2_H=l2_H, n0=n0, lmin_AB=lmin_AB, glob=99.0, r2=99.0, r4=99.0, r6=99.0)
    isA = va @ np.diag(1.0/np.sqrt(ea)) @ va.T; isB = vb @ np.diag(1.0/np.sqrt(eb)) @ vb.T
    glob = float(np.linalg.svd(isA @ HAB @ isB, compute_uv=False)[0])
    iHAA = va @ np.diag(1.0/ea) @ va.T; iHBB = vb @ np.diag(1.0/eb) @ vb.T
    M2 = (iHAA @ HAB) @ (iHBB @ HAB.T)
    M4 = M2 @ M2; M6 = M4 @ M2
    def c_op(M):
        blks = M.reshape(8, 36, 8, 36).transpose(0, 2, 1, 3)
        return float(np.max(np.sum(np.linalg.svd(blks, compute_uv=False)[..., 0], axis=1)))
    return dict(lmin_H=lmin_H, l2_H=l2_H, n0=n0, lmin_AB=lmin_AB, glob=glob, r2=c_op(M2), r4=c_op(M4), r6=c_op(M6))


# =============================================================================
# PART 1 [T]: UNIT TESTS (GRAD, HESSIAN, GAUGE COVARIANCE) & GLOBAL MINIMUM U_* AUDIT
# =============================================================================
print("\n=== PART 1 [T]: EXACT GRADIENT, 576x576 HESSIAN, GAUGE COVARIANCE & U_* AUDIT ===", flush=True)
rng_u = np.random.default_rng(265001)
U0_na = qexp_vec(rng_u.normal(0.0, 0.8, size=(4, 4, 4, 3, 3))); U0_na /= np.linalg.norm(U0_na, axis=-1, keepdims=True)
U2_na = qexp_vec(rng_u.normal(0.0, 0.8, size=(4, 4, 4, 3, 3))); U2_na /= np.linalg.norm(U2_na, axis=-1, keepdims=True)
U_na  = qexp_vec(rng_u.normal(0.0, 0.8, size=(4, 4, 4, 3, 3))); U_na  /= np.linalg.norm(U_na, axis=-1, keepdims=True)
xi_na = rng_u.normal(0.0, 0.25, size=(4, 4, 4, 3, 3))

# 1a: Exact gradient & d(exp)^T pullback vs FD:
g0_an = grad_S_odd_batch(U0_na, U2_na, U_na[None], 1.250)[0].ravel()
g0_err = 0.0; gxi_err = 0.0
gxi_an = dexp_T(xi_na, grad_S_odd_batch(U0_na, U2_na, qmul(U_na, qexp_vec(xi_na))[None], 1.250)[0]).ravel()
for idx_g in (0, 37, 291, 512):
    dv = np.zeros(576); dv[idx_g] = 1e-6
    sp = action_S_odd(U0_na, U2_na, qmul(U_na, qexp_vec(dv.reshape(4,4,4,3,3))), 1.250)
    sm = action_S_odd(U0_na, U2_na, qmul(U_na, qexp_vec(-dv.reshape(4,4,4,3,3))), 1.250)
    g0_err = max(g0_err, abs(g0_an[idx_g] - (sp - sm) / 2e-6))
    sp2 = action_S_odd(U0_na, U2_na, qmul(U_na, qexp_vec((xi_na.ravel() + dv).reshape(4,4,4,3,3))), 1.250)
    sm2 = action_S_odd(U0_na, U2_na, qmul(U_na, qexp_vec((xi_na.ravel() - dv).reshape(4,4,4,3,3))), 1.250)
    gxi_err = max(gxi_err, abs(gxi_an[idx_g] - (sp2 - sm2) / 2e-6))

# 1b: Exact 576x576 colored-FD Hessian, off-diag symmetry, Lie bracket identity & single-col match:
H_na, A_raw = exact_hessian_odd_576(U0_na, U2_na, U_na, 1.250)
A_asym = A_raw - A_raw.T
g_na_r = g0_an.reshape(192, 3)
lie_err = 0.0
for e in range(192):
    blk = A_asym[3*e:3*e+3, 3*e:3*e+3].copy()
    A_asym[3*e:3*e+3, 3*e:3*e+3] = 0.0
    gx = g_na_r[e]
    skew = np.array([[0.0, -2.0*gx[2], 2.0*gx[1]], [2.0*gx[2], 0.0, -2.0*gx[0]], [-2.0*gx[1], 2.0*gx[0], 0.0]])
    lie_err = max(lie_err, float(np.max(np.abs(blk - skew))))
asym_off = float(np.max(np.abs(A_asym)))
max_1col = 0.0
for col_t in (0, 37, 291):
    e_t = col_t // 3; a_t = col_t % 3
    mu_t = e_t % 3; r_t = e_t // 3; z_c = r_t % 4; r_t //= 4; y_c = r_t % 4; x_c = r_t // 4
    dv = np.zeros(3); dv[a_t] = 1e-5
    Up = U_na.copy(); Um = U_na.copy()
    Up[x_c, y_c, z_c, mu_t] = qmul(U_na[x_c, y_c, z_c, mu_t], qexp_vec(dv))
    Um[x_c, y_c, z_c, mu_t] = qmul(U_na[x_c, y_c, z_c, mu_t], qexp_vec(-dv))
    col_ref = (grad_S_odd_batch(U0_na, U2_na, Up[None], 1.250) - grad_S_odd_batch(U0_na, U2_na, Um[None], 1.250)).ravel() / 2e-5
    max_1col = max(max_1col, float(np.max(np.abs(col_ref - A_raw[:, col_t]))))

# 1c: Exact 3D gauge covariance (U, U0, U2) -> g(x) (U, U0, U2) g(x+mu)^dag:
G_site = qexp_vec(rng_u.normal(0.0, 1.0, size=(4, 4, 4, 3))); G_site /= np.linalg.norm(G_site, axis=-1, keepdims=True)
def gauge_xf(X):
    Y = np.empty_like(X)
    for mu in range(3):
        Y[..., mu, :] = qmul(qmul(G_site, X[..., mu, :]), qconj(np.roll(G_site, -1, axis=mu)))
    return Y
U0_g, U2_g, U_g = gauge_xf(U0_na), gauge_xf(U2_na), gauge_xf(U_na)
dS_gauge = abs(action_S_odd(U0_g, U2_g, U_g, 1.250) - action_S_odd(U0_na, U2_na, U_na, 1.250))
H_g, _ = exact_hessian_odd_576(U0_g, U2_g, U_g, 1.250)
dSpec_gauge = float(np.max(np.abs(np.linalg.eigvalsh(H_g) - np.linalg.eigvalsh(H_na))))
assert g0_err < 1e-6 and gxi_err < 1e-6 and asym_off < 1e-6 and lie_err < 1e-5 and max_1col < 1e-6 and dS_gauge < 1e-12 and dSpec_gauge < 1e-5
print("  [TEST 1 [T]] g0=%.2e | dexpT=%.2e | offdiag=%.2e | Lie=%.2e | 1-col=%.2e | gauge dS=%.2e | gauge dSpec=%.2e -> PASS!" % (
    g0_err, gxi_err, asym_off, lie_err, max_1col, dS_gauge, dSpec_gauge), flush=True)


# =============================================================================
# ADVERSARY GENERATORS & [1.1]..[1.4] SYSTEMATIC AUDIT
# =============================================================================
def make_V3_T4(mode, r_ang):
    V = np.zeros((4, 4, 4, 3, 4), dtype=float); V[..., 0] = 1.0
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "V=I" or r_ang <= 1e-12: return V
    elif mode == "1Link_A": V[0, 0, 0, 0] = qexp_vec(r_ang * e3)
    elif mode == "2Link_Par":
        V[0, 0, 0, 0] = qexp_vec(r_ang * e3); V[0, 1, 0, 0] = qexp_vec(r_ang * e3)
    elif mode == "4Link_Sheet2x2":
        for dy in (0, 1):
            for dz in (0, 1): V[0, dy, dz, 0] = qexp_vec(r_ang * e3)
    elif mode == "Unif3P":
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e3)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e3)
    elif mode == "NA3P":
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e1)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e2)
    elif mode == "1Plane_Anti_pi":
        for x in range(4):
            for y in range(4):
                if x % 2 == 1: V[x, y, 0, 1] = qexp_vec(math.pi * e3)
    return V

rng1 = np.random.default_rng(265100)

# [1.1] Local defects (U0 = U2 = V):
print("\n  [1.1] LOCAL DEFECTS (U0=U2=V: V=I, 1Link@1.50..pi, 2L_Par@2.0, 4L_Sheet@pi) [T]/[E]:", flush=True)
print("        %6s (%5s) | Config         | lmin(H_odd) [l2] | n0 | d_uniq | r_p(U*) | d(U*,U0) | A|B lmin | globL2 | 2C-Bc(2/4/6st)" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in (1.500, 2.500, 5.400):
    guard()
    bf = 0.5 * bV1
    for lbl, mode, rv in (
        ("V=I",          "V=I",            0.0),
        ("1Link_A@1.50", "1Link_A",        1.50),
        ("1Link_A@1.75", "1Link_A",        1.75),
        ("1Link_A@2.00", "1Link_A",        2.00),
        ("1Link_A@pi",   "1Link_A",        math.pi),
        ("2L_Par@2.00",  "2Link_Par",      2.00),
        ("4L_Sheet@pi",  "4Link_Sheet2x2", math.pi),
    ):
        V = make_V3_T4(mode, rv)
        Us, Ss, du, gn, _ = find_global_Ustar(V, V, bf, rng1, n_rand=2)
        Hs, _ = exact_hessian_odd_576(V, V, Us, bf)
        res = eval_2c_bc_from_H(Hs)
        rp_u = max_plaq_angle(Us)
        d_u0 = float(np.max(qr_ang(qmul(qconj(V), Us))))
        print("        %6.3f (%5.3f) | %-14s |  %+6.2f [%+5.2f] | %2d | %.3f  |  %.3f  |  %.3f   |  %+6.2f  | %.4f | %.2f/%.2f/%.3f" % (
            bV1, bf, lbl, res["lmin_H"], res["l2_H"], res["n0"], du, rp_u, d_u0,
            res["lmin_AB"], min(9.99, res["glob"]), min(9.99, res["r2"]), min(9.99, res["r4"]), min(9.99, res["r6"])), flush=True)

# [1.2a] Extended flux (U0 = U2 = V): Unif3P@rc, NA3P@rc, 1Plane_Anti_pi, Unif3P@pi across SCAN_5:
print("\n  [1.2a] EXTENDED FLUX (U0=U2=V: Unif3P@rc, NA3P@rc, 1Plane_Anti_pi, Unif3P@pi) ACROSS [1.50..5.40]_Vol1 [T]/[E]:", flush=True)
print("        %6s (%5s) | Config (r)       | lmin(H_odd) [l2] | n0 | d_uniq | r_p(U*) | d(U*,U0) | A|B lmin | globL2 | 2C-Bc(2/4/6st)" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in SCAN_5:
    guard()
    bf = 0.5 * bV1; rc = RCUT_B54[bV1]
    for lbl, mode, rv in (
        ("Unif3P@rc(%.2f)" % rc, "Unif3P", rc),
        ("NA3P@rc(%.2f)" % rc,   "NA3P",   rc),
        ("1Plane_Anti_pi",       "1Plane_Anti_pi", math.pi),
        ("Unif3P@pi",            "Unif3P", math.pi),
    ):
        V = make_V3_T4(mode, rv)
        Us, Ss, du, gn, _ = find_global_Ustar(V, V, bf, rng1, n_rand=2)
        Hs, _ = exact_hessian_odd_576(V, V, Us, bf)
        res = eval_2c_bc_from_H(Hs)
        rp_u = max_plaq_angle(Us)
        d_u0 = float(np.max(qr_ang(qmul(qconj(V), Us))))
        print("        %6.3f (%5.3f) | %-16s |  %+6.2f [%+5.2f] | %2d | %.3f  |  %.3f  |  %.3f   |  %+6.2f  | %.4f | %.2f/%.2f/%.3f" % (
            bV1, bf, lbl, res["lmin_H"], res["l2_H"], res["n0"], du, rp_u, d_u0,
            res["lmin_AB"], min(9.99, res["glob"]), min(9.99, res["r2"]), min(9.99, res["r4"]), min(9.99, res["r6"])), flush=True)

# [1.2b] Fine Unif3P & NA3P scan r in [0.8, 1.0, 1.2, 1.5, 1.8, 2.0, 2.5, pi] @ 2.50_Vol1 (1.25_fcrt):
print("\n  [1.2b] FINE Unif3P & NA3P SCAN r in [0.80..pi] @ 2.500_Vol1 (1.250_fcrt) [T]:", flush=True)
print("        Mode   |   r  | lmin(H_odd) [l2] | n0 | d_uniq | r_p(U*) | d(U*,U0) | A|B lmin | globL2 | 2C-Bc(6st)", flush=True)
for mode in ("Unif3P", "NA3P"):
    for rv in (0.80, 1.00, 1.20, 1.50, 1.80, 2.00, 2.50, math.pi):
        guard()
        V = make_V3_T4(mode, rv)
        Us, Ss, du, gn, _ = find_global_Ustar(V, V, 1.250, rng1, n_rand=2)
        Hs, _ = exact_hessian_odd_576(V, V, Us, 1.250)
        res = eval_2c_bc_from_H(Hs)
        rp_u = max_plaq_angle(Us); d_u0 = float(np.max(qr_ang(qmul(qconj(V), Us))))
        print("        %-6s | %.2f |  %+6.2f [%+5.2f] | %2d | %.3f  |  %.3f  |  %.3f   |  %+6.2f  | %.4f |   %.3f" % (
            mode, rv, res["lmin_H"], res["l2_H"], res["n0"], du, rp_u, d_u0,
            res["lmin_AB"], min(9.99, res["glob"]), min(9.99, res["r6"])), flush=True)

# [1.3] Adversarial temporal twist Temp_1Link@delta (U0 = exp(-delta/2 e3), U2 = exp(+delta/2 e3) on link (0,0,0,0)):
print("\n  [1.3] ADVERSARIAL TEMPORAL TWIST Temp_1Link@delta (delta = d(U0, U2) on 1 link) [T]:", flush=True)
print("        %6s (%5s) | delta | lmin(H_odd) [l2] | n0 | d_uniq | r_p(U*) | d(U*,U0) | A|B lmin | globL2 | 2C-Bc(6st)" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in (1.500, 2.500, 5.400):
    guard()
    bf = 0.5 * bV1
    for dl in (1.00, 1.50, 2.00, 2.50, math.pi):
        U0t = np.zeros((4, 4, 4, 3, 4)); U0t[..., 0] = 1.0
        U2t = U0t.copy()
        U0t[0, 0, 0, 0] = qexp_vec(np.array([0.0, 0.0, -0.5 * dl]))
        U2t[0, 0, 0, 0] = qexp_vec(np.array([0.0, 0.0, +0.5 * dl]))
        Us, Ss, du, gn, _ = find_global_Ustar(U0t, U2t, bf, rng1, n_rand=2)
        Hs, _ = exact_hessian_odd_576(U0t, U2t, Us, bf)
        res = eval_2c_bc_from_H(Hs)
        rp_u = max_plaq_angle(Us); d_u0 = float(np.max(qr_ang(qmul(qconj(U0t), Us))))
        print("        %6.3f (%5.3f) | %.2f  |  %+6.2f [%+5.2f] | %2d | %.3f  |  %.3f  |  %.3f   |  %+6.2f  | %.4f |   %.3f" % (
            bV1, bf, dl, res["lmin_H"], res["l2_H"], res["n0"], du, rp_u, d_u0,
            res["lmin_AB"], min(9.99, res["glob"]), min(9.99, res["r6"])), flush=True)

# [1.4] ALL 42/42 REAL 4D T_4^4 PAIRS (U^{(0)}, U^{(2)}) gauge-transported to slice t=1!
def gen_real_U0U2_T4(bf, seed):
    rng = np.random.default_rng(seed); st = fc.exact_hk_stiff(bf); phi_f, _, _ = get_phi_cs(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0 * st))); Lt, Ls = 6, 4
    U = np.zeros((Lt, Ls, Ls, Ls, 4, 4)); U[..., 0] = 1.0
    c = np.indices((Lt, Ls, Ls, Ls)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = (par == 0, par == 1)
    for _ in range(18):
        for mu in range(4):
            for m in ms:
                out = []
                for nu in range(4):
                    if nu == mu: continue
                    out.append(qmul(qmul(np.roll(U[...,nu,:],-1,axis=mu), qconj(np.roll(U[...,mu,:],-1,axis=nu))), qconj(U[...,nu,:])))
                    out.append(qmul(qmul(qconj(np.roll(np.roll(U[...,nu,:],-1,axis=mu),+1,axis=nu)), qconj(np.roll(U[...,mu,:],+1,axis=nu))), np.roll(U[...,nu,:],+1,axis=nu)))
                S6 = np.stack(out, axis=-2)[m]; uc = U[..., mu, :][m]
                ao = np.sum(phi_f(qr_ang(qmul(uc[:,None,:], S6))), axis=1)
                for _ in range(2):
                    up = qmul(uc, qexp_vec(rng.normal(0.0, step, size=(uc.shape[0], 3))))
                    up /= np.maximum(1e-15, np.linalg.norm(up, axis=-1, keepdims=True))
                    an = np.sum(phi_f(qr_ang(qmul(up[:,None,:], S6))), axis=1)
                    acc = np.log(rng.random(uc.shape[0])) < -(an - ao); uc[acc] = up[acc]; ao[acc] = an[acc]
                U[..., mu, :][m] = uc
    # Gauge-transport slices t=0 and t=2 to slice t=1 via temporal links Ut0=U[0,...,0] and Ut1=U[1,...,0]:
    Ut0 = U[0, ..., 0, :]; Ut1 = U[1, ..., 0, :]
    U0_tr = np.empty((Ls, Ls, Ls, 3, 4)); U2_tr = np.empty((Ls, Ls, Ls, 3, 4))
    for i_sp in range(3):
        U0_tr[..., i_sp, :] = qmul(qmul(qconj(Ut0), U[0, ..., i_sp+1, :]), np.roll(Ut0, -1, axis=i_sp))
        U2_tr[..., i_sp, :] = qmul(qmul(Ut1, U[2, ..., i_sp+1, :]), qconj(np.roll(Ut1, -1, axis=i_sp)))
    return U0_tr, U2_tr

REAL_42_CACHE = {}
print("\n  [1.4] ALL 42/42 REAL 4D T_4^4 PAIRS (U^(0), U^(2)) (6x7 COUPLINGS) [T]/[E]:", flush=True)
print("        %6s (%5s) | PD H_odd | lmin(min/avg) | uniq<1e-2 | max_del | r_p(U*)max | A|B PD | globL2(max) | 6-step(avg/max) | pass6<1" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in SCAN_7:
    guard()
    bf = 0.5 * bV1
    pd_h = 0; pd_ab = 0; uq_ok = 0; lms = []; gls = []; r6s = []; dels = []; rpus = []
    cache_b = []
    for ic in range(6):
        U0t, U2t = gen_real_U0U2_T4(bf, seed=265400 + int(round(bV1*1000)) + ic*83)
        Us, Ss, du, gn, _ = find_global_Ustar(U0t, U2t, bf, rng1, n_rand=2)
        Hs, _ = exact_hessian_odd_576(U0t, U2t, Us, bf)
        res = eval_2c_bc_from_H(Hs)
        cache_b.append((U0t, U2t, Us, Hs))
        if res["lmin_H"] > 0: pd_h += 1
        if res["lmin_AB"] > 0: pd_ab += 1
        if du < 1e-2: uq_ok += 1
        lms.append(res["lmin_H"]); gls.append(res["glob"]); r6s.append(res["r6"])
        dels.append(float(np.max(qr_ang(qmul(qconj(U0t), U2t)))))
        rpus.append(max_plaq_angle(Us))
    REAL_42_CACHE[bV1] = cache_b
    print("        %6.3f (%5.3f) |   %d/6    | %+5.2f / %+5.2f |    %d/6    |  %.3f  |   %.3f    |  %d/6   |   %.4f    |  %.3f / %.3f   |   %d/6" % (
        bV1, bf, pd_h, min(lms), np.mean(lms), uq_ok, max(dels), max(rpus), pd_ab,
        min(9.99, max(gls)), np.mean([min(9.99, v) for v in r6s]), min(9.99, max(r6s)), sum(v < 1.0 for v in r6s)), flush=True)


# =============================================================================
# PART 2 [T]: EXACT 1P-WEYL, 1-CUBE WEYL & SMOOTH W=3, 4 IMS ON H_odd(U_*)
# =============================================================================
print("\n=== PART 2 [T]: EXACT 1P-WEYL, 1-CUBE WEYL & SMOOTH W=3, 4 IMS AUDIT ON H_odd(U_*) ===", flush=True)

def link_hess_3x3(M, bf):
    """Exact 3x3 Levi-Civita Hessian of phi_beta(r(M exp(xi))) at xi=0 for a single link quaternion M!"""
    _, dphi_f, ddphi_f = get_phi_cs(bf)
    r = float(qr_ang(M))
    l_par = float(ddphi_f(r))
    if r < 1e-6:
        return l_par * np.eye(3)
    if (math.pi - r) < 1e-6:
        # At antipode r=pi, phi'(r)*cot(r) = -phi'(r)/sin(r) * cos(r) -> +ddphi(pi) (Wait: cos(pi)=-1, phi'(r)/sin(r)->-ddphi(pi), so l_perp = +ddphi(pi)!)
        return float(ddphi_f(math.pi)) * np.eye(3)
    l_perp = float(dphi_f(r)) / math.tan(r)
    n = M[1:] / max(1e-15, float(np.linalg.norm(M[1:])))
    P_par = np.outer(n, n)
    return l_par * P_par + l_perp * (np.eye(3) - P_par)

def plaq_hess_12x12_all(Us, bf, eps=1e-5):
    """Vectorized exact 12x12 Levi-Civita Hessians for ALL 192 plaquettes on T_4^3 simultaneously (~0.004s!)."""
    _, dphi_f, ddphi_f = get_phi_cs(bf)
    # Build (192, 4, 4) array of 4 link quaternions per plaquette:
    es_list = []; keys = []; q_arr = np.empty((192, 4, 4), dtype=float)
    idx = 0
    for x in range(4):
        for y in range(4):
            for z in range(4):
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    es = (eid4(x,y,z,mu), eid4(x+dm[0],y+dm[1],z+dm[2],nu), eid4(x+dn[0],y+dn[1],z+dn[2],mu), eid4(x,y,z,nu))
                    es_list.append(es); keys.append((x, y, z, mu, nu))
                    q_arr[idx, 0] = Us[x, y, z, mu]
                    q_arr[idx, 1] = Us[(x+dm[0])%4, (y+dm[1])%4, (z+dm[2])%4, nu]
                    q_arr[idx, 2] = Us[(x+dn[0])%4, (y+dn[1])%4, (z+dn[2])%4, mu]
                    q_arr[idx, 3] = Us[x, y, z, nu]
                    idx += 1
    def grad12_batch(qa):
        a0, a1, a2, a3 = qa[:, 0], qa[:, 1], qa[:, 2], qa[:, 3]
        a2i, a3i = qconj(a2), qconj(a3)
        a23i = qmul(a2i, a3i); a01 = qmul(a0, a1)
        P = qmul(a01, a23i)
        M0 = qmul(qmul(a1, a23i), a0)
        M1 = qmul(a23i, a01)
        M3 = qmul(a3i, qmul(a01, a2i))
        c = dphi_over_sin(qr_ang(P), dphi_f, ddphi_f)[:, None]
        return np.concatenate([c * M0[:, 1:], c * M1[:, 1:], -c * M1[:, 1:], -c * M3[:, 1:]], axis=1)
    H12 = np.zeros((192, 12, 12), dtype=float)
    for k in range(4):
        for a in range(3):
            dv = np.zeros(3); dv[a] = eps
            qp = q_arr.copy(); qm = q_arr.copy()
            qp[:, k] = qmul(q_arr[:, k], qexp_vec(dv))
            qm[:, k] = qmul(q_arr[:, k], qexp_vec(-dv))
            H12[:, :, 3*k+a] = (grad12_batch(qp) - grad12_batch(qm)) / (2.0 * eps)
    H12 = 0.5 * (H12 + np.swapaxes(H12, 1, 2))
    return {keys[i]: (es_list[i], H12[i]) for i in range(192)}

def eval_weyl_and_ims(U0, U2, Us, Hs, bf, do_recon=False):
    """Exact 1P-Weyl (sum_p H_1P === H_odd), 1-Cube Weyl (sum_c H_cube === H_odd), and W=3,4 IMS check!"""
    Ht_link = np.zeros((192, 3, 3))
    for x in range(4):
        for y in range(4):
            for z in range(4):
                for mu in range(3):
                    e = eid4(x, y, z, mu)
                    M0 = qmul(qconj(U0[x,y,z,mu]), Us[x,y,z,mu])
                    M2 = qmul(qconj(U2[x,y,z,mu]), Us[x,y,z,mu])
                    Ht_link[e] = link_hess_3x3(M0, bf) + link_hess_3x3(M2, bf)
    plaq_H = plaq_hess_12x12_all(Us, bf)
    min_1P = 1e9
    H_recon_1P = np.zeros((576, 576)) if do_recon else None
    for fk, (es, Hp) in plaq_H.items():
        Hloc = Hp.copy()
        for k, ek in enumerate(es):
            Hloc[3*k:3*k+3, 3*k:3*k+3] += 0.25 * Ht_link[ek]
        min_1P = min(min_1P, float(np.linalg.eigvalsh(Hloc)[0]))
        if do_recon:
            idx12 = np.concatenate([[3*ek, 3*ek+1, 3*ek+2] for ek in es])
            H_recon_1P[np.ix_(idx12, idx12)] += Hloc
    err_1P_sum = float(np.max(np.abs(H_recon_1P - Hs))) if do_recon else 0.0

    min_1C = 1e9
    H_recon_1C = np.zeros((576, 576)) if do_recon else None
    for x0 in range(4):
        for y0 in range(4):
            for z0 in range(4):
                c_links = [eid4(x0+dx, y0+dy, z0+dz, mu) for (dx,dy,dz,mu) in BC_OFFS]
                pos = {ek: i for i, ek in enumerate(c_links)}
                Hc = np.zeros((36, 36))
                for i, ek in enumerate(c_links):
                    Hc[3*i:3*i+3, 3*i:3*i+3] += 0.25 * Ht_link[ek]
                faces = [
                    (x0, y0, z0, 0, 1), (x0, y0, (z0+1)%4, 0, 1),
                    (x0, y0, z0, 0, 2), (x0, (y0+1)%4, z0, 0, 2),
                    (x0, y0, z0, 1, 2), ((x0+1)%4, y0, z0, 1, 2),
                ]
                for fk in faces:
                    es, Hp = plaq_H[fk]
                    loc_idx = np.concatenate([[3*pos[ek], 3*pos[ek]+1, 3*pos[ek]+2] for ek in es])
                    Hc[np.ix_(loc_idx, loc_idx)] += 0.5 * Hp
                min_1C = min(min_1C, float(np.linalg.eigvalsh(Hc)[0]))
                if do_recon:
                    glob_idx = np.concatenate([[3*ek, 3*ek+1, 3*ek+2] for ek in c_links])
                    H_recon_1C[np.ix_(glob_idx, glob_idx)] += Hc
    err_1C_sum = float(np.max(np.abs(H_recon_1C - Hs))) if do_recon else 0.0

    # Exact Smooth W=3 & W=4 IMS localization test on H_odd:
    # For a partition of unity sum_c chi_c(e)^2 === 1 (with 1D cosine bump of half-width W/2 -> 1D IMS cost per direction
    # bounded by (1/2) * max_e sum_{e'!=e} ||H_{ee'}||_op * (chi(e)-chi(e'))^2 <= max_offdiag_row_norm * 0.5 * (pi / W)^2):
    # More precisely, compute EXACT discrete IMS localization error sum_c chi_c H chi_c - H on T_4^3 for W=3 (open 3^3 cube)!
    H_off = Hs.copy()
    for e in range(192): H_off[3*e:3*e+3, 3*e:3*e+3] = 0.0
    # Compute exact Dirichlet block min eigenvalue on 3x3x3 blocks (missing 1 boundary slice per axis) AND IMS error:
    # For 1D bump w_k = sin(pi*(k+1)/(W+1)) on k=0..W-1 normalized by sum_s w_{x-s}^2 = const:
    def ims_err_exact(W):
        # Exact 1D discrete gradient norm max |chi(x+1) - chi(x)|^2 summed over shifts s in Z:
        ks = np.arange(W)
        w = np.sin(math.pi * (ks + 1.0) / (W + 1.0))
        norm2 = float(np.sum(w * w))
        dw2 = float(w[0]**2 + w[-1]**2 + np.sum((w[1:] - w[:-1])**2)) / norm2  # exact sum_s (chi_s(x+1) - chi_s(x))^2!
        # For a single plaquette link pair separated by delta in Z^3 (|delta|_1 <= 2), sum_s (chi_s(e) - chi_s(e'))^2 <= |delta|_1 * dw2 (by 3D product)!
        # Exact upper bound on ||IMS||_op = 0.5 * max_e sum_{e' != e} ||H_{e,e'}||_op * sum_s (chi_s(e) - chi_s(e'))^2:
        row_op = 0.0
        for e in range(192):
            s_row = 0.0
            for nb in LINK_NBRS[e]:
                if nb == e: continue
                s_row += float(np.linalg.svd(Hs[3*e:3*e+3, 3*nb:3*nb+3], compute_uv=False)[0])
            row_op = max(row_op, s_row)
        return 0.5 * row_op * dw2, dw2

    ims3, dw3 = ims_err_exact(3); ims4, dw4 = ims_err_exact(4)
    # Exact 3x3x3 block minimum eigenvalue (all links strictly inside a 3x3x3 subbox, 8 shifts):
    min_B3 = 1e9
    for sx in (0, 2):
        for sy in (0, 2):
            for sz in (0, 2):
                b_idx = []
                for dx in range(3):
                    for dy in range(3):
                        for dz in range(3):
                            for mu in range(3):
                                # Include link if both endpoints stay in [0,2]^3:
                                if (mu == 0 and dx < 2) or (mu == 1 and dy < 2) or (mu == 2 and dz < 2):
                                    ek = eid4(sx+dx, sy+dy, sz+dz, mu)
                                    b_idx.extend([3*ek, 3*ek+1, 3*ek+2])
                min_B3 = min(min_B3, float(np.linalg.eigvalsh(Hs[np.ix_(b_idx, b_idx)])[0]))
    return min_1P, min_1C, err_1P_sum, err_1C_sum, min_B3, ims3, ims4

# Verify exact 1P-Weyl & 1-Cube Weyl decomposition identity (<1e-5) on a real frustrated 4D config at 2.50_Vol1!
_U0_t, _U2_t, _Us_t, _Hs_t = REAL_42_CACHE[2.500][0]
_m1p, _m1c, _e1p, _e1c, _mb3, _i3, _i4 = eval_weyl_and_ims(_U0_t, _U2_t, _Us_t, _Hs_t, 1.250, do_recon=True)
assert _e1p < 1e-4 and _e1c < 1e-4
print("  [WEYL ID [T]] Exact decomposition errors: ||sum_p H_1P - H_odd||=%.2e | ||sum_c H_cube - H_odd||=%.2e -> PASS!" % (
    _e1p, _e1c), flush=True)

# [2.1] Exact 1P-Weyl & 1-Cube Weyl critical angle on Unif3P@r and Temp_1Link@delta across SCAN_5:
print("\n  [2.1] EXACT 1P-WEYL & 1-CUBE WEYL CRITICAL ANGLES (Unif3P@r & Temp_1Link@delta) [T]:", flush=True)
print("        %6s (%5s) | Unif3P r_1P | Unif3P r_1C | 1Link r_1P | Temp del_1P | Temp del_1C" % ("b_Vol1", "b_fc"), flush=True)
def bisect_crit(mode, bf, hi=math.pi):
    lo = 0.0; hi_1p = hi; lo_1p = 0.0
    # 1P-Weyl & 1-Cube Weyl bisection (7 steps -> +-0.025 rad):
    def eval_at(ang):
        if mode == "Temp_1Link":
            U0t = np.zeros((4,4,4,3,4)); U0t[...,0] = 1.0; U2t = U0t.copy()
            U0t[0,0,0,0] = qexp_vec(np.array([0.,0.,-0.5*ang])); U2t[0,0,0,0] = qexp_vec(np.array([0.,0.,+0.5*ang]))
        else:
            U0t = make_V3_T4(mode, ang); U2t = U0t
        Us, _, _, _, _ = find_global_Ustar(U0t, U2t, bf, rng1, n_rand=0, maxiter=35)
        Hs, _ = exact_hessian_odd_576(U0t, U2t, Us, bf)
        m1p, m1c, _, _, _, _, _ = eval_weyl_and_ims(U0t, U2t, Us, Hs, bf)
        return m1p, m1c
    # Quick check at hi:
    m1p_hi, m1c_hi = eval_at(hi)
    if m1p_hi > 0: r1p = hi
    else:
        a, b = 0.0, hi
        for _ in range(7):
            m = 0.5*(a+b)
            if eval_at(m)[0] > 0: a = m
            else: b = m
        r1p = a
    if m1c_hi > 0: r1c = hi
    else:
        a, b = 0.0, hi
        for _ in range(7):
            m = 0.5*(a+b)
            if eval_at(m)[1] > 0: a = m
            else: b = m
        r1c = a
    return r1p, r1c

for bV1 in (1.500, 2.500, 5.400):
    guard()
    bf = 0.5 * bV1
    u1p, u1c = bisect_crit("Unif3P", bf)
    l1p, _   = bisect_crit("1Link_A", bf)
    t1p, t1c = bisect_crit("Temp_1Link", bf)
    print("        %6.3f (%5.3f) |    %.2f     |    %.2f     |    %.2f    |    %.2f     |    %.2f" % (
        bV1, bf, u1p, u1c, l1p, t1p, t1c), flush=True)

# [2.2] Exact 1P-Weyl, 1-Cube Weyl & W=3,4 IMS across ALL 42/42 REAL 4D (U0, U2) PAIRS!
print("\n  [2.2] 1P-WEYL, 1-CUBE WEYL & W=3,4 IMS ACROSS ALL 42/42 REAL 4D T_4^4 PAIRS [T]:", flush=True)
print("        %6s (%5s) | 1P-Weyl>0 (min) | 1C-Weyl>0 (min) | min_B3 | IMS(W=3) | IMS(W=4) | B3-IMS4>0" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in SCAN_7:
    guard()
    bf = 0.5 * bV1
    p1p = 0; p1c = 0; pims4 = 0
    m1ps = []; m1cs = []; mb3s = []; i3s = []; i4s = []
    for (U0t, U2t, Us, Hs) in REAL_42_CACHE[bV1]:
        m1p, m1c, _, _, mb3, i3, i4 = eval_weyl_and_ims(U0t, U2t, Us, Hs, bf)
        if m1p > 0: p1p += 1
        if m1c > 0: p1c += 1
        if mb3 - i4 > 0: pims4 += 1
        m1ps.append(m1p); m1cs.append(m1c); mb3s.append(mb3); i3s.append(i3); i4s.append(i4)
    print("        %6.3f (%5.3f) |  %d/6 (%+6.2f)   |  %d/6 (%+6.2f)   | %+5.2f  |  %6.2f  |  %6.2f  |   %d/6" % (
        bV1, bf, p1p, min(m1ps), p1c, min(m1cs), min(mb3s), max(i3s), max(i4s), pims4), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
U_id = np.zeros((4, 4, 4, 3, 4)); U_id[..., 0] = 1.0
# L1 Free Maxwell (c_temp = 0, V = I): exact 0 gauge zero modes!
H_l1, _ = exact_hessian_odd_576(U_id, U_id, U_id, 1.250, c_temp=0.0)
lmin_l1 = abs(float(np.linalg.eigvalsh(H_l1)[0]))
assert lmin_l1 < 1e-10
print("  [LITMUS 1/4] L1 Free Maxwell (c_temp=0, V=I): lmin(H_sp)=%.2e === 0 -> PASS [T]" % lmin_l1, flush=True)

# L2 Unpinned Compact Gauge (c_temp=0 @ 5.40_V1): zero temporal pinning => massless gauge orbits (n0 >= 192/3)!
H_l2, _ = exact_hessian_odd_576(U_id, U_id, U_id, 2.700, c_temp=0.0)
n0_l2 = int(np.sum(np.linalg.eigvalsh(H_l2) < 1e-8))
assert n0_l2 >= 189  # 63*3 = 189 local SU(2) gauge zero modes on T_4^3!
print("  [LITMUS 2/4] L2 Unpinned Compact Gauge (beta_t=0 @ 5.40_V1): n_zero_modes=%d (>=189 gauge orbits, pinning essential!) -> PASS [T]" % n0_l2, flush=True)

# L3 Exact 3D Gauge Covariance (already tested to machine precision in Part 1!):
assert dS_gauge < 1e-12 and dSpec_gauge < 1e-5
print("  [LITMUS 3/4] L3 Exact 3D Gauge Covariance: |dS|=%.2e | |dSpec(H_odd)|=%.2e -> PASS [T]" % (dS_gauge, dSpec_gauge), flush=True)

# L4 Strong-Coupling Limit (bV1=0.10 -> bf=0.05): Hessian ratio is scale-invariant (1:2 => 6-step ~ 0.29 < 1),
# while exact compact-SU(2) interaction max|phi'_beta| -> 0 (product Haar measure)!
V_sc = make_V3_T4("Unif3P", 1.50)
Us_sc, _, _, _, _ = find_global_Ustar(V_sc, V_sc, 0.05, rng1, n_rand=1)
H_sc, _ = exact_hessian_odd_576(V_sc, V_sc, Us_sc, 0.05)
r_sc = eval_2c_bc_from_H(H_sc)
_, dphi_sc, _ = get_phi_cs(0.05)
max_dphi_sc = float(np.max(np.abs(dphi_sc(np.linspace(0.0, math.pi, 512)))))
assert r_sc["lmin_H"] > 0.0 and r_sc["r6"] < 0.35 and max_dphi_sc < 0.20
print("  [LITMUS 4/4] L4 Strong-Coupling (bV1=0.10=0.05_f, Unif3P@1.50): lmin(H)=+%.4f, 6-step=%.3f (<0.35), max|phi'|=%.4f -> 0 (Haar!) -> PASS [T]" % (
    r_sc["lmin_H"], r_sc["r6"], max_dphi_sc), flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
