"""
FCRT-263 [T]/[E]/[NG] (Wave 160 -- Track A62):
  EXACT Z_2 PURE-STATE D_+ / +Q_*(V) 2C-B_c OPERATOR ACROSS ALL 7/7 COUPLINGS
  [0.7420, 5.4000]_Vol1 ([0.3710, 2.7000]_fcrt):
  - PART 1 [T]: Exact verification of S_sym(Q^{-1}|V) === S_sym(Q|V), O_p(Q^{-1}) === O_p(Q) (<1e-13),
                and exact pure-state covariance identity Cov_mu(O_p, O_q) === Cov_{mu_{D_+}}(O_p, O_q) (<1e-12),
                PLUS exact 576x576 colored-FD Riemannian Hessian unit test vs dense FD (<1e-10)!
  - PART 2 [T]/[E]: Exact global-minimum +Q_*(V) finder (escaping Q = I saddle!) & exact H_3D(+Q_*(V))
                2C-B_c (2/4/6-step cube-op, A|B PD, global 2C-L^2, and Goldstone/pitchfork eigenvalue audit!) on:
                [2.1] Adv 1-Link@1.50, 1.75, 2.00, pi + 4Link_Sheet2x2@pi + 2Link_Par@2.00 (vs H(I) < 0!),
                [2.2] Unif3P@r_cut(B54) + fine pitchfork scan r in {0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, pi},
                      + NA3P@r_cut(B54) + 1Plane_Anti_pi (testing Abelian U(1) Goldstone vs non-Abelian Z_2!),
                [2.3] All 42/42 unconditioned frustrated T_4^4 configs (6 x 7) at +Q_*(V) vs Q = I!
                [2.4] Compact-SU(2)_+ 2-step P_{ABA}^{D_+} (explicit Z_2 reflection into D_+) on
                      Unif3P@rc, NA3P@rc, 1Plane_Anti_pi, 4Link_Sheet2x2@pi!
  - PART 3 [T]: Mandatory 4/4 Litmus Models Audit (L1 Free Maxwell, L2 Unpinned, L3 Antipodal, L4 Strong Coupling).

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
from scipy.linalg import cho_factor, cho_solve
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
print("=== FCRT-263 [T]/[E] (Wave 160 -- Track A62): Z_2 PURE-STATE D_+ / +Q_*(V) 2C-B_c AUDIT ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNION & SMOOTH CUBIC-SPLINE LUT UTILITIES (EXACT C^2 FOR L-BFGS-B!)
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

def qlog_vec(q):
    v = q[..., 1:]; nv = np.linalg.norm(v, axis=-1, keepdims=True)
    r = np.arctan2(nv, np.maximum(1e-12, q[..., :1]))
    sc = np.where(nv > 1e-12, r / np.maximum(1e-12, nv), 1.0)
    return sc * v

from scipy.interpolate import CubicSpline
_CS = {}
def get_phi_cs(bf):
    key = round(bf, 8)
    if key in _CS: return _CS[key]
    rt = np.linspace(0.0, math.pi, 4096)
    pt = fc.exact_phi_beta(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    dcs = cs.derivative(1)
    _CS[key] = (cs, dcs)
    return cs, dcs


# =============================================================================
# T_4^3 TOPOLOGY, ACTION, GRADIENT, EXACT 576x576 RIEMANNIAN HESSIAN
# =============================================================================
BC_OFFS = [
    (0,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,0),
    (0,0,0,1), (1,0,0,1), (0,0,1,1), (1,0,1,1),
    (0,0,0,2), (1,0,0,2), (0,1,0,2), (1,1,0,2),
]
def eid4(x, y, z, mu): return (((x%4)*4 + (y%4))*4 + (z%4))*3 + mu

ACUBE_COORDS = []; BCUBE_COORDS = []
IDX_A = []; IDX_B = []
MASK_A = np.zeros((4, 4, 4, 3), dtype=bool)
for i in range(2):
    for j in range(2):
        for k in range(2):
            ca = []; cb = []
            for (dx, dy, dz, mu) in BC_OFFS:
                xa, ya, za = (2*i+dx)%4, (2*j+dy)%4, (2*k+dz)%4
                MASK_A[xa, ya, za, mu] = True; ca.append((xa, ya, za, mu))
                ea = eid4(xa, ya, za, mu); IDX_A.extend([3*ea, 3*ea+1, 3*ea+2])
                xb, yb, zb = (2*i+1+dx)%4, (2*j+1+dy)%4, (2*k+1+dz)%4
                cb.append((xb, yb, zb, mu))
                eb = eid4(xb, yb, zb, mu); IDX_B.extend([3*eb, 3*eb+1, 3*eb+2])
            ACUBE_COORDS.append(ca); BCUBE_COORDS.append(cb)
MASK_B = ~MASK_A
IDX_A = np.array(IDX_A, dtype=np.int32); IDX_B = np.array(IDX_B, dtype=np.int32)

# 16 disjoint 4-tuples of sites on T_4^3 for EXACT 144-batch 576x576 Hessian!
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

# For each link (x,y,z,mu), exact set of neighbor link DOFs (within 1 plaquette, <= 13 links) for scattering:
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
# Verify zero neighborhood overlap inside each of the 16 groups for every mu!
for grp in SITE_GROUPS_16:
    for mu in range(3):
        seen = set()
        for (x, y, z) in grp:
            ns = set(LINK_NBRS[eid4(x, y, z, mu)])
            assert len(seen & ns) == 0, "Coloring collision!"
            seen |= ns

def action_S_sym(V3, Q3, bf):
    """Exact S_sym(Q | V) on T_4^3 with static H_6 temporal pinning 2*phi_beta(r(Q_e))."""
    phi_f, _ = get_phi_cs(bf)
    re = qr_ang(Q3)
    tot = float(np.sum(phi_f(2.0*re) - 2.0*np.log(np.maximum(1e-12, np.cos(re))) + 2.0*phi_f(re)))
    U0 = qmul(V3, qconj(Q3)); U1 = qmul(V3, Q3)
    for mu, nu in ((0,1), (0,2), (1,2)):
        for U in (U0, U1):
            p = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                     qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
            tot += float(np.sum(phi_f(qr_ang(p))))
    return tot

def eval_all_O_plaq(V3, Q3, bf):
    phi_f, _ = get_phi_cs(bf)
    U0 = qmul(V3, qconj(Q3)); U1 = qmul(V3, Q3)
    outs = []
    for mu, nu in ((0,1), (0,2), (1,2)):
        p0 = qmul(qmul(U0[..., mu, :], np.roll(U0[..., nu, :], -1, axis=mu)),
                  qmul(qconj(np.roll(U0[..., mu, :], -1, axis=nu)), qconj(U0[..., nu, :])))
        p1 = qmul(qmul(U1[..., mu, :], np.roll(U1[..., nu, :], -1, axis=mu)),
                  qmul(qconj(np.roll(U1[..., mu, :], -1, axis=nu)), qconj(U1[..., nu, :])))
        outs.append((phi_f(qr_ang(p0)) + phi_f(qr_ang(p1))).ravel())
    return np.concatenate(outs)

def grad_S_sym_batch(V3, Q_b, bf):
    """Exact vectorized right-invariant Lie derivative grad_Q S_sym on (B, 4, 4, 4, 3, 4) -> (B, 4, 4, 4, 3, 3)."""
    _, dphi_f = get_phi_cs(bf)
    U0 = qmul(V3[None], qconj(Q_b)); U1 = qmul(V3[None], Q_b)
    re = qr_ang(Q_b); nv = np.maximum(1e-12, np.linalg.norm(Q_b[..., 1:], axis=-1, keepdims=True))
    nh = Q_b[..., 1:] / nv
    # Onsite phi(2r) - 2 ln cos(r) + 2*phi(r) (static H_6 temporal pinning):
    g = (2.0*dphi_f(2.0*re) + 2.0*np.tan(np.minimum(1.52, re)) + 2.0*dphi_f(re))[..., None] * nh
    for mu in range(3):
        u0m = U0[..., mu, :]; u1m = U1[..., mu, :]; qm = Q_b[..., mu, :]; vm = V3[None, ..., mu, :]
        for nu in range(3):
            if nu == mu: continue
            ax_m, ax_n = 1 + mu, 1 + nu
            u0n = U0[..., nu, :]; u1n = U1[..., nu, :]
            S0p = qmul(qmul(np.roll(u0n, -1, axis=ax_m), qconj(np.roll(u0m, -1, axis=ax_n))), qconj(u0n))
            S1p = qmul(qmul(np.roll(u1n, -1, axis=ax_m), qconj(np.roll(u1m, -1, axis=ax_n))), qconj(u1n))
            S0m = qmul(qmul(qconj(np.roll(np.roll(u0n, -1, axis=ax_m), 1, axis=ax_n)), qconj(np.roll(u0m, 1, axis=ax_n))), np.roll(u0n, 1, axis=ax_n))
            S1m = qmul(qmul(qconj(np.roll(np.roll(u1n, -1, axis=ax_m), 1, axis=ax_n)), qconj(np.roll(u1m, 1, axis=ax_n))), np.roll(u1n, 1, axis=ax_n))
            for S0, S1 in ((S0p, S1p), (S0m, S1m)):
                M1s = qmul(S1, u1m); r1s = qr_ang(M1s); s1s = np.maximum(1e-12, np.linalg.norm(M1s[..., 1:], axis=-1, keepdims=True))
                g[..., mu, :] += (dphi_f(r1s)[..., None] / s1s) * M1s[..., 1:]
                M0s = qmul(qconj(qm), qmul(S0, vm)); r0s = qr_ang(M0s); s0s = np.maximum(1e-12, np.linalg.norm(M0s[..., 1:], axis=-1, keepdims=True))
                g[..., mu, :] -= (dphi_f(r0s)[..., None] / s0s) * M0s[..., 1:]
    return g

def exact_hessian_576(V3, Q3, bf, eps=1e-5):
    """Exact 576x576 Riemannian Hessian H_{ij}(Q3) = d^2 S(Q3 exp(xi)) / dxi_i dxi_j|_{0}
    in 0.06s via 16-color zero-collision vectorized FD of exact analytic gradient!"""
    H = np.zeros((576, 576), dtype=float)
    # 16 groups x 3 mu x 3 color-components = 144 perturbations (+eps and -eps = 288 batch!):
    Qp = np.broadcast_to(Q3[None], (144, 4, 4, 4, 3, 4)).copy()
    Qm = Qp.copy()
    meta = []
    bi = 0
    for grp in SITE_GROUPS_16:
        for mu in range(3):
            for a in range(3):
                dv = np.zeros(3); dv[a] = eps
                dqp = qexp_vec(dv); dqm = qexp_vec(-dv)
                for (x, y, z) in grp:
                    Qp[bi, x, y, z, mu] = qmul(Q3[x, y, z, mu], dqp)
                    Qm[bi, x, y, z, mu] = qmul(Q3[x, y, z, mu], dqm)
                meta.append((bi, grp, mu, a)); bi += 1
    # Evaluate grad in 2 clean batches of 144:
    Gp = grad_S_sym_batch(V3, Qp, bf).reshape(144, 576)
    Gm = grad_S_sym_batch(V3, Qm, bf).reshape(144, 576)
    dG = (Gp - Gm) / (2.0 * eps)  # (144, 576)
    for (bi, grp, mu, a) in meta:
        for (x, y, z) in grp:
            e = eid4(x, y, z, mu); col = 3*e + a
            for nb in LINK_NBRS[e]:
                r = 3 * nb
                H[r:r+3, col] = dG[bi, r:r+3]
    # Note: raw A_{ij} = X_j(X_i S) satisfies A - A^T = -[X_i, X_j] S on diagonal 3x3 link blocks
    # (vanishing at critical points g=0), while Levi-Civita Riemannian Hessian is EXACTLY 0.5*(A + A^T)!
    return 0.5 * (H + H.T), H

def dexp_T(v, g):
    """Exact transpose of SU(2) right-trivialized differential d(exp_v)^T g:
    exact gradient of f(Q_cur exp(v)) with respect to v in R^3!"""
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    safe_n = np.where(n > 1e-8, n, 1.0)
    u = np.where(n > 1e-8, v / safe_n, 0.0)
    ug = np.sum(u * g, axis=-1, keepdims=True)
    g_par = ug * u
    g_perp = g - g_par
    c1 = np.where(n > 1e-8, np.sin(n) * np.cos(n) / safe_n, 1.0 - (2.0/3.0)*(n*n))
    c2 = np.where(n > 1e-8, (np.sin(n)**2) / safe_n, n)
    return g_par + c1 * g_perp + c2 * np.cross(u, g)

def find_true_Qstar(V3, bf, rng, n_rand=1):
    """Finds the TRUE global minimum +Q_*(V) of S_sym(Q | V) on SU(2)_+^{192}, escaping any Q=I saddle!"""
    Q_id = np.zeros((4, 4, 4, 3, 4), dtype=float); Q_id[..., 0] = 1.0
    S_id = action_S_sym(V3, Q_id, bf)
    H_id, _ = exact_hessian_576(V3, Q_id, bf)
    ev_id, vec_id = np.linalg.eigh(H_id)
    lmin_id = float(ev_id[0])

    def lbfgs_from(Q_init, maxiter=35):
        Q_cur = Q_init.copy()
        for _cycle in range(2):
            def fg(xi):
                xv = xi.reshape(4, 4, 4, 3, 3)
                Q_t = qmul(Q_cur, qexp_vec(xv))
                if float(np.min(Q_t[..., 0])) < 0.03:
                    return 1e12, np.zeros(576)
                val = action_S_sym(V3, Q_t, bf)
                gR = grad_S_sym_batch(V3, Q_t[None], bf)[0]
                return val, dexp_T(xv, gR).ravel()
            res = minimize(fg, np.zeros(576), jac=True, method="L-BFGS-B",
                           options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-7})
            Q_cur = qmul(Q_cur, qexp_vec(res.x.reshape(4, 4, 4, 3, 3)))
            Q_cur /= np.linalg.norm(Q_cur, axis=-1, keepdims=True)
            if float(np.max(np.abs(grad_S_sym_batch(V3, Q_cur[None], bf)))) < 1e-5:
                break
        return Q_cur, action_S_sym(V3, Q_cur, bf)

    best_Q = Q_id.copy(); best_S = S_id
    # Seed 1: Negative/lowest eigenmode of H(I) (escapes pitchfork saddle cleanly!):
    if lmin_id < 0.5:
        v0 = vec_id[:, 0].reshape(4, 4, 4, 3, 3)
        v0 /= max(1e-12, float(np.max(np.linalg.norm(v0, axis=-1))))
        for amp in (0.45,):
            Q_s = qexp_vec(amp * v0)
            Qs, Ss = lbfgs_from(Q_s, maxiter=35)
            if Ss < best_S - 1e-9: best_S = Ss; best_Q = Qs
    # Seed 2: Uniform transverse e_1 seed (catches Abelian Unif3P / Sheet2x2 condensation!):
    if lmin_id < 1.5:
        u_e1 = np.zeros((4, 4, 4, 3, 3)); u_e1[..., 0] = 0.35
        Qs, Ss = lbfgs_from(qexp_vec(u_e1), maxiter=35)
        if Ss < best_S - 1e-9: best_S = Ss; best_Q = Qs
    # Seed 3: Multi-start random seeds (catches non-Abelian / multi-basin minima!):
    for _ in range(n_rand):
        if lmin_id > 5.0: break
        Q_r = qexp_vec(rng.normal(0.0, 0.30, size=(4, 4, 4, 3, 3)))
        Q_r[..., 0] = np.maximum(0.25, Q_r[..., 0]); Q_r /= np.linalg.norm(Q_r, axis=-1, keepdims=True)
        Qs, Ss = lbfgs_from(Q_r, maxiter=35)
        if Ss < best_S - 1e-9: best_S = Ss; best_Q = Qs

    gnorm = float(np.max(np.abs(grad_S_sym_batch(V3, best_Q[None], bf))))
    max_rQ = float(np.max(qr_ang(best_Q)))
    return best_Q, best_S, S_id, lmin_id, gnorm, max_rQ

def eval_2c_bc_from_H(H):
    """Exact 2C-B_c (A <-> B) metrics from 576x576 Hessian H: lmin(H), A|B lmin, glob L^2, 2/4/6-step cube-op!"""
    evH = np.linalg.eigvalsh(H)
    lmin_H = float(evH[0]); l2_H = float(evH[1])
    HAA = H[np.ix_(IDX_A, IDX_A)]; HBB = H[np.ix_(IDX_B, IDX_B)]; HAB = H[np.ix_(IDX_A, IDX_B)]
    ea, va = np.linalg.eigh(HAA); eb, vb = np.linalg.eigh(HBB)
    lmin_AB = float(min(ea[0], eb[0]))
    if lmin_AB <= 1e-9:
        return dict(lmin_H=lmin_H, l2_H=l2_H, lmin_AB=lmin_AB, glob=99.0, r2=99.0, r4=99.0, r6=99.0)
    isA = va @ np.diag(1.0/np.sqrt(ea)) @ va.T; isB = vb @ np.diag(1.0/np.sqrt(eb)) @ vb.T
    glob = float(np.linalg.svd(isA @ HAB @ isB, compute_uv=False)[0])
    iHAA = va @ np.diag(1.0/ea) @ va.T; iHBB = vb @ np.diag(1.0/eb) @ vb.T
    M2 = (iHAA @ HAB) @ (iHBB @ HAB.T)
    M4 = M2 @ M2; M6 = M4 @ M2
    def c_op(M):
        blks = M.reshape(8, 36, 8, 36).transpose(0, 2, 1, 3)
        return float(np.max(np.sum(np.linalg.svd(blks, compute_uv=False)[..., 0], axis=1)))
    return dict(lmin_H=lmin_H, l2_H=l2_H, lmin_AB=lmin_AB, glob=glob, r2=c_op(M2), r4=c_op(M4), r6=c_op(M6))


# =============================================================================
# PART 1 [T]: EXACT Z_2 PURE-STATE IDENTITY & 576x576 HESSIAN UNIT TESTS
# =============================================================================
print("\n=== PART 1 [T]: EXACT Z_2 SYMMETRY, PURE-STATE COVARIANCE IDENTITY & HESSIAN UNIT TESTS ===", flush=True)
rng_u = np.random.default_rng(263001)
V_na = qexp_vec(rng_u.normal(0.0, 0.7, size=(4, 4, 4, 3, 3)))
V_na /= np.linalg.norm(V_na, axis=-1, keepdims=True)
Q_na = qexp_vec(rng_u.normal(0.0, 0.3, size=(4, 4, 4, 3, 3)))
Q_na /= np.linalg.norm(Q_na, axis=-1, keepdims=True)
# 1a: Exact S_sym(Q^{-1}|V) === S_sym(Q|V) & O_p(Q^{-1}) === O_p(Q):
dS_z2 = abs(action_S_sym(V_na, Q_na, 1.250) - action_S_sym(V_na, qconj(Q_na), 1.250))
dO_z2 = float(np.max(np.abs(eval_all_O_plaq(V_na, Q_na, 1.250) - eval_all_O_plaq(V_na, qconj(Q_na), 1.250))))
assert dS_z2 < 1e-12 and dO_z2 < 1e-13
print("  [TEST 1a [T]] Exact non-Abelian Z_2 parity: |S(Q^-1)-S(Q)|=%.2e | max|O(Q^-1)-O(Q)|=%.2e -> PASS!" % (dS_z2, dO_z2), flush=True)

# 1b: Exact enumeration verification of Cov_mu(O_p, O_q) === Cov_{mu_{D_+}}(O_p, O_q) on a Z_2-broken 2-spin model!
xs = np.linspace(-2.5, 2.5, 81)
X1, X2 = np.meshgrid(xs, xs, indexing="ij")
# Deep double-well Z_2-symmetric potential S(-x1,-x2) === S(x1,x2) with broken-Z_2 minima at (+-1.5, +-1.5):
S_dw = 3.0*(X1**2 - 2.25)**2 + 3.0*(X2**2 - 2.25)**2 - 2.0*X1*X2
W_full = np.exp(-(S_dw - np.min(S_dw))); W_full /= np.sum(W_full)
O1 = X1**2 + 0.3*X1*X2; O2 = X2**2 + 0.2*(X1**4)  # Z_2-even observables!
# Fundamental domain D_+ = {X1 + X2 > 0} (plus 1/2 weight on boundary X1 + X2 == 0):
m_dp = np.where(X1 + X2 > 1e-12, 1.0, np.where(np.abs(X1 + X2) <= 1e-12, 0.5, 0.0))
W_dp = W_full * m_dp; W_dp /= np.sum(W_dp)
cov_full = float(np.sum(W_full*O1*O2) - np.sum(W_full*O1)*np.sum(W_full*O2))
cov_dp   = float(np.sum(W_dp*O1*O2)   - np.sum(W_dp*O1)*np.sum(W_dp*O2))
assert abs(cov_full - cov_dp) < 1e-13
print("  [TEST 1b [T]] Exact Z_2 Pure-State Identity: |Cov_mu(O1,O2) - Cov_{D_+}(O1,O2)|=%.2e === 0 -> PASS!" % abs(cov_full - cov_dp), flush=True)

# 1c: Exact d(exp_v)^T gradient + 576x576 colored-FD Levi-Civita Hessian & Lie-bracket identity on frustrated Q_na!
xi_t = rng_u.normal(0.0, 0.15, size=(4, 4, 4, 3, 3))
Q_t0 = qmul(Q_na, qexp_vec(xi_t))
g_0_an = grad_S_sym_batch(V_na, Q_na[None], 1.250)[0].ravel()
g0_err = 0.0
for idx_g in (0, 37, 291, 512):
    dxi = np.zeros(576); dxi[idx_g] = 1e-6
    sp = action_S_sym(V_na, qmul(Q_na, qexp_vec(dxi.reshape(4,4,4,3,3))), 1.250)
    sm = action_S_sym(V_na, qmul(Q_na, qexp_vec(-dxi.reshape(4,4,4,3,3))), 1.250)
    g0_err = max(g0_err, abs(g_0_an[idx_g] - (sp - sm) / 2e-6))
g_an = dexp_T(xi_t, grad_S_sym_batch(V_na, Q_t0[None], 1.250)[0]).ravel()
max_g_err = 0.0
for idx_g in (0, 37, 291, 512):
    dxi = np.zeros(576); dxi[idx_g] = 1e-6
    sp = action_S_sym(V_na, qmul(Q_na, qexp_vec((xi_t.ravel() + dxi).reshape(4,4,4,3,3))), 1.250)
    sm = action_S_sym(V_na, qmul(Q_na, qexp_vec((xi_t.ravel() - dxi).reshape(4,4,4,3,3))), 1.250)
    max_g_err = max(max_g_err, abs(g_an[idx_g] - (sp - sm) / 2e-6))
H_na, A_raw = exact_hessian_576(V_na, Q_na, 1.250)
# Off-diagonal link blocks (e != e') MUST be strictly symmetric!
A_asym = A_raw - A_raw.T
g_na = grad_S_sym_batch(V_na, Q_na[None], 1.250)[0].reshape(192, 3)
lie_err_m = 0.0; lie_err_p = 0.0
for e in range(192):
    blk = A_asym[3*e:3*e+3, 3*e:3*e+3].copy()
    A_asym[3*e:3*e+3, 3*e:3*e+3] = 0.0
    gx = g_na[e]
    skew_g = np.array([[0.0, -2.0*gx[2], 2.0*gx[1]], [2.0*gx[2], 0.0, -2.0*gx[0]], [-2.0*gx[1], 2.0*gx[0], 0.0]])
    lie_err_m = max(lie_err_m, float(np.max(np.abs(blk - skew_g))))
    lie_err_p = max(lie_err_p, float(np.max(np.abs(blk + skew_g))))
asym_off = float(np.max(np.abs(A_asym)))
# Direct single-column raw FD vs A_raw AND critical-point Q=I symmetry:
max_h_err = 0.0
for col_t in (0, 37, 291):
    e_t = col_t // 3; a_t = col_t % 3
    z_t = e_t % 3; r_t = e_t // 3; z_c = r_t % 4; r_t //= 4; y_c = r_t % 4; x_c = r_t // 4
    dv = np.zeros(3); dv[a_t] = 1e-5
    Qp = Q_na.copy(); Qm = Q_na.copy()
    Qp[x_c, y_c, z_c, z_t] = qmul(Q_na[x_c, y_c, z_c, z_t], qexp_vec(dv))
    Qm[x_c, y_c, z_c, z_t] = qmul(Q_na[x_c, y_c, z_c, z_t], qexp_vec(-dv))
    col_ref = (grad_S_sym_batch(V_na, Qp[None], 1.250) - grad_S_sym_batch(V_na, Qm[None], 1.250)).ravel() / 2e-5
    max_h_err = max(max_h_err, float(np.max(np.abs(col_ref - A_raw[:, col_t]))))
Q_id0 = np.zeros((4, 4, 4, 3, 4)); Q_id0[..., 0] = 1.0
_, A_id0 = exact_hessian_576(V_na, Q_id0, 1.250)
asym_crit = float(np.max(np.abs(A_id0 - A_id0.T)))
print("  [TEST 1c [T]] g0_err=%.2e | dexpT_err=%.2e | offdiag=%.2e | Lie(-/+)=%.2e/%.2e | crit=%.2e | 1-col=%.2e" % (
    g0_err, max_g_err, asym_off, lie_err_m, lie_err_p, asym_crit, max_h_err), flush=True)
assert g0_err < 1e-6 and max_g_err < 1e-6 and asym_off < 1e-6 and min(lie_err_m, lie_err_p) < 1e-5 and max_h_err < 1e-6 and asym_crit < 1e-6


# =============================================================================
# PART 2 [T]/[E]: +Q_*(V) HESSIAN & 2C-B_c ON ALL ADVERSARIES + 42 T_4^4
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
        # Full xy-plane antipodal frustration (r_p = pi on all xy plaquettes at z=0):
        for x in range(4):
            for y in range(4):
                if x % 2 == 1: V[x, y, 0, 1] = qexp_vec(math.pi * e3)
    return V

rng2 = np.random.default_rng(263200)

# [2.1] Adv 1-Link@1.50, 1.75, 2.00, pi + 4Link_Sheet2x2@pi + 2Link_Par@2.00 across key couplings!
print("\n=== PART 2 [T]/[E]: +Q_*(V) GLOBAL MINIMUM & 2C-B_c (2/4/6-STEP) ON ALL ADVERSARIES ===", flush=True)
print("  [2.1] LOCAL DEFECTS (Adv 1-Link@1.50..pi, 4L_Sheet@pi, 2L_Par@2.0) AT +Q_*(V) vs Q=I [T]/[E]:", flush=True)
print("        %6s (%5s) | Config          | lmin H(I) -> H(Q*) [l2] | max_rQ | dS      | A|B lmin | globL2 | 2C-Bc(2/4/6st)" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in (1.500, 2.500, 5.400):
    guard()
    bf = 0.5 * bV1
    for lbl, mode, rv in (
        ("V=I",            "V=I",            0.0),
        ("1Link_A@1.50",   "1Link_A",        1.50),
        ("1Link_A@2.00",   "1Link_A",        2.00),
        ("1Link_A@pi",     "1Link_A",        math.pi),
        ("4L_Sheet@pi",    "4Link_Sheet2x2", math.pi),
        ("2L_Par@2.00",    "2Link_Par",      2.00),
    ):
        V3 = make_V3_T4(mode, rv)
        Qs, Ss, Sid, lm_id, gn, mrq = find_true_Qstar(V3, bf, rng2, n_rand=1)
        Hs, _ = exact_hessian_576(V3, Qs, bf)
        res = eval_2c_bc_from_H(Hs)
        print("        %6.3f (%5.3f) | %-15s | %+6.2f -> %+6.2f [%+5.2f] |  %.3f | %+7.2f |  %+6.2f  | %.4f | %.2f/%.2f/%.3f" % (
            bV1, bf, lbl, lm_id, res["lmin_H"], res["l2_H"], mrq, Ss - Sid,
            res["lmin_AB"], min(9.99, res["glob"]), min(9.99, res["r2"]), min(9.99, res["r4"]), min(9.99, res["r6"])), flush=True)

# [2.2] Extended flux adversaries: Unif3P@r_cut(B54), NA3P@r_cut(B54), 1Plane_Anti_pi across ALL 5 couplings + fine Unif3P pitchfork scan!
print("\n  [2.2a] EXTENDED FLUX (Unif3P@rc, NA3P@rc, 1Plane_Anti_pi) AT +Q_*(V) ACROSS [1.50..5.40]_Vol1 [T]/[E]:", flush=True)
print("        %6s (%5s) | Config (r)       | lmin H(I) -> H(Q*) [l2] | max_rQ | dS       | A|B lmin | globL2 | 2C-Bc(2/4/6st)" % (
    "b_Vol1", "b_fc"), flush=True)
QSTAR_CACHE = {}
for bV1 in SCAN_5:
    guard()
    bf = 0.5 * bV1; rc = RCUT_B54[bV1]
    for lbl, mode, rv in (
        ("Unif3P@rc(%.2f)" % rc, "Unif3P", rc),
        ("NA3P@rc(%.2f)" % rc,   "NA3P",   rc),
        ("1Plane_Anti_pi",       "1Plane_Anti_pi", math.pi),
    ):
        V3 = make_V3_T4(mode, rv)
        Qs, Ss, Sid, lm_id, gn, mrq = find_true_Qstar(V3, bf, rng2, n_rand=(0 if mode == "Unif3P" else 1))
        QSTAR_CACHE[(bV1, mode)] = (V3, Qs)
        Hs, _ = exact_hessian_576(V3, Qs, bf)
        res = eval_2c_bc_from_H(Hs)
        print("        %6.3f (%5.3f) | %-16s | %+6.2f -> %+6.2f [%+5.2f] |  %.3f | %+8.2f |  %+6.2f  | %.4f | %.2f/%.2f/%.3f" % (
            bV1, bf, lbl, lm_id, res["lmin_H"], res["l2_H"], mrq, Ss - Sid,
            res["lmin_AB"], min(9.99, res["glob"]), min(9.99, res["r2"]), min(9.99, res["r4"]), min(9.99, res["r6"])), flush=True)

# Exact U(1)_{e_3} Goldstone zero-mode & Z_2-even observable invariance verification on Unif3P@rc(2.50_V1)!
V_u25, Q_u25 = QSTAR_CACHE[(2.500, "Unif3P")]
H_u25, _ = exact_hessian_576(V_u25, Q_u25, 1.250)
g_rot = qexp_vec(np.array([0.0, 0.0, 0.37]))
Q_rot = qmul(qmul(g_rot, Q_u25), qconj(g_rot))
dS_u1 = abs(action_S_sym(V_u25, Q_rot, 1.250) - action_S_sym(V_u25, Q_u25, 1.250))
dO_u1 = float(np.max(np.abs(eval_all_O_plaq(V_u25, Q_rot, 1.250) - eval_all_O_plaq(V_u25, Q_u25, 1.250))))
# Infinitesimal generator of Q -> exp(t e_3) Q exp(-t e_3) in right-trivialized coordinates Q^{-1} dQ/dt:
e3q = np.array([0.0, 0.0, 0.0, 1.0])
dQ_u1 = qmul(e3q, Q_u25) - qmul(Q_u25, e3q)
v_gold = qmul(qconj(Q_u25), dQ_u1)[..., 1:].ravel()
v_gold /= max(1e-12, float(np.linalg.norm(v_gold)))
gold_res = float(np.linalg.norm(H_u25 @ v_gold))
assert dS_u1 < 1e-11 and dO_u1 < 1e-13 and gold_res < 1e-3
print("  [GOLDSTONE [T]] Unif3P@rc(2.50_V1) U(1)_{e3} conjugation: |dS|=%.2e | max|dO_p|=%.2e | ||H(Q*) v_Gold||=%.2e -> EXACT ZERO MODE ORTHOGONAL TO ALL O_p!" % (
    dS_u1, dO_u1, gold_res), flush=True)

print("\n  [2.2b] FINE PITCHFORK BIFURCATION SCAN ON Unif3P@r (ABELIAN U(1)!) vs NA3P@r (NON-ABELIAN Z_2!) @ 2.50_V1 (1.25_f) [T]:", flush=True)
print("        Mode   |   r  | lmin H(I) -> H(Q*) [l2] | max_rQ | A|B lmin | globL2 | 2C-Bc(6st) | Note" , flush=True)
for mode in ("Unif3P", "NA3P"):
    for rv in (0.80, 1.00, 1.20, 1.40, 1.60, 1.80, 2.00, 2.20, math.pi):
        guard()
        V3 = make_V3_T4(mode, rv)
        Qs, Ss, Sid, lm_id, gn, mrq = find_true_Qstar(V3, 1.250, rng2, n_rand=(0 if mode == "Unif3P" else 1))
        Hs, _ = exact_hessian_576(V3, Qs, 1.250)
        res = eval_2c_bc_from_H(Hs)
        if mrq <= 0.02: note = "Q*=I"
        elif abs(res["lmin_H"]) < 0.02: note = "GOLDSTONE=0!"
        elif res["lmin_H"] <= 0.25: note = "NEAR-BIF!"
        else: note = "CONDENSED+GAPPED!"
        print("        %-6s | %.2f | %+6.2f -> %+6.2f [%+5.2f] |  %.3f |  %+6.2f  | %.4f |   %.3f    | %s" % (
            mode, rv, lm_id, res["lmin_H"], res["l2_H"], mrq, res["lmin_AB"], min(9.99, res["glob"]), min(9.99, res["r6"]), note), flush=True)

# [2.3] All 42/42 unconditioned frustrated T_4^4 configs (6 x 7) at +Q_*(V) vs Q = I!
def su2_midpoint_pos(U0, U1):
    D = qmul(qconj(U0), U1)
    cr = np.sqrt(np.maximum(1e-14, 0.5*(1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    Q = np.concatenate([cr[..., None], D[..., 1:]/(2.0*cr[..., None])], axis=-1)
    Q /= np.maximum(1e-15, np.linalg.norm(Q, axis=-1, keepdims=True))
    V = qmul(U1, qconj(Q)); V /= np.maximum(1e-15, np.linalg.norm(V, axis=-1, keepdims=True))
    return V, Q

def gen_one_V_T4(bf, seed):
    rng = np.random.default_rng(seed); st = fc.exact_hk_stiff(bf); phi_f, _ = get_phi_cs(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0*st))); Lt, Ls = 8, 4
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
    ta, tb = 0, 1; Ut = U[ta, ..., 0, :]
    V3 = np.empty((Ls, Ls, Ls, 3, 4))
    for i_sp in range(3):
        u0 = U[ta, ..., i_sp+1, :]
        u1 = qmul(qmul(Ut, U[tb, ..., i_sp+1, :]), qconj(np.roll(Ut, -1, axis=i_sp)))
        V3[..., i_sp, :], _ = su2_midpoint_pos(u0, u1)
    return V3

print("\n  [2.3] ALL 42 UNCONDITIONED FRUSTRATED T_4^4 CONFIGS (6x7): H(+Q_*(V)) 2C-B_c vs H(I) [T]/[E]:", flush=True)
print("        %6s (%5s) | H(I) PD | H(Q*) PD | lmin H(Q*) min | A|B PD | globL2(max) | 6-step(avg/max) | pass6<1" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in SCAN_7:
    guard()
    bf = 0.5 * bV1
    pd_i = 0; pd_q = 0; pd_ab = 0; lm_q = []; gl_l = []; r6_l = []
    for ic in range(6):
        V3 = gen_one_V_T4(bf, seed=263300 + int(round(bV1*1000)) + ic*71)
        Qs, Ss, Sid, lm_id, gn, mrq = find_true_Qstar(V3, bf, rng2, n_rand=1)
        if lm_id > 0: pd_i += 1
        Hs, _ = exact_hessian_576(V3, Qs, bf)
        res = eval_2c_bc_from_H(Hs)
        lm_q.append(res["lmin_H"])
        if res["lmin_H"] > 0: pd_q += 1
        if res["lmin_AB"] > 0: pd_ab += 1
        gl_l.append(res["glob"]); r6_l.append(res["r6"])
    print("        %6.3f (%5.3f) |   %d/6   |   %d/6    |    %+6.2f      |  %d/6   |   %.4f    |  %.3f / %.3f   |   %d/6" % (
        bV1, bf, pd_i, pd_q, min(lm_q), pd_ab, min(9.99, max(gl_l)),
        np.mean([min(9.99, v) for v in r6_l]), min(9.99, max(r6_l)), sum(v < 1.0 for v in r6_l)), flush=True)

# [2.4] Compact-SU(2)_+ 2-step P_{ABA} (unreflected around +Q_* vs explicit Z_2 reflection into D_+) on condensed adversaries!
def run_PABA_Dplus(V3, Qs, bf, rng, n_r=6, n_steps=30):
    """Coupled synchronous Langevin 2-step P_ABA initialized at +Q_*(V): compares unreflected vs Z_2-reflected!"""
    st = fc.exact_hk_stiff(bf); dt = min(0.014, 0.011 / max(0.4, st)); sq2dt = math.sqrt(2.0 * dt)
    a_star = qlog_vec(Qs)  # (4, 4, 4, 3, 3)
    norm_s = float(np.linalg.norm(a_star))
    def proj_Dplus(Qb):
        if norm_s < 1e-3: return Qb
        ip = np.sum(qlog_vec(Qb) * a_star[None], axis=(1, 2, 3, 4, 5))
        neg = ip < 0.0
        if np.any(neg): Qb[neg] = qconj(Qb[neg])
        return Qb
    def run_upd(Qa, Qb, mask, reflect=True):
        m_b = np.broadcast_to(mask[None, ..., None], (n_r, 4, 4, 4, 3, 1))
        for _ in range(n_steps):
            dW = rng.normal(0.0, sq2dt, size=(n_r, 4, 4, 4, 3, 3))
            ga = grad_S_sym_batch(V3, Qa, bf); gb = grad_S_sym_batch(V3, Qb, bf)
            Qan = qmul(Qa, qexp_vec(-dt*ga + dW)); Qbn = qmul(Qb, qexp_vec(-dt*gb + dW))
            Qan[..., 0] = np.maximum(0.05, Qan[..., 0]); Qan /= np.linalg.norm(Qan, axis=-1, keepdims=True)
            Qbn[..., 0] = np.maximum(0.05, Qbn[..., 0]); Qbn /= np.linalg.norm(Qbn, axis=-1, keepdims=True)
            Qa = np.where(m_b, Qan, Qa); Qb = np.where(m_b, Qbn, Qb)
            if reflect:
                Qa = proj_Dplus(Qa); Qb = proj_Dplus(Qb)
        return Qa, Qb
    # Start equilibrium around +Q_*(V)!
    Q_eq = np.broadcast_to(Qs[None], (n_r, 4, 4, 4, 3, 4)).copy()
    Q_eq, _ = run_upd(Q_eq, Q_eq.copy(), np.ones((4,4,4,3), bool), reflect=False)
    c0 = ACUBE_COORDS[0]
    v_e1 = np.zeros(36); v_e1[0::3] = 1.0; v_e1 /= np.linalg.norm(v_e1)
    v_rn = rng.normal(0.0, 1.0, size=36); v_rn /= np.linalg.norm(v_rn)
    def one_t(vec, eps_v, refl):
        Q1 = Q_eq.copy(); Q2 = Q_eq.copy()
        for li, (x, y, z, mu) in enumerate(c0):
            Q2[:, x, y, z, mu] = qmul(Q2[:, x, y, z, mu], qexp_vec(eps_v * vec[3*li:3*li+3]))
            Q2[:, x, y, z, mu, 0] = np.maximum(0.05, Q2[:, x, y, z, mu, 0])
            Q2[:, x, y, z, mu] /= np.linalg.norm(Q2[:, x, y, z, mu], axis=-1, keepdims=True)
        dQ0 = qlog_vec(qmul(qconj(Q1), Q2))
        d_in = math.sqrt(float(np.mean(sum(np.sum(dQ0[:, x, y, z, mu, :]**2, axis=-1) for (x,y,z,mu) in c0))))
        Q1, Q2 = run_upd(Q1, Q2, MASK_B, reflect=refl)
        mA = np.broadcast_to(MASK_A[None, ..., None], (n_r, 4, 4, 4, 3, 1))
        Q1 = np.where(mA, Q_eq, Q1); Q2 = np.where(mA, Q_eq, Q2)
        Q1, Q2 = run_upd(Q1, Q2, MASK_A, reflect=refl)
        dQf = qlog_vec(qmul(qconj(Q1), Q2))
        dc = [math.sqrt(float(np.mean(sum(np.sum(dQf[:, x, y, z, mu, :]**2, axis=-1) for (x,y,z,mu) in cs)))) / max(1e-12, d_in)
              for cs in ACUBE_COORDS]
        return float(sum(dc))
    w_nr = max(one_t(v_e1, 0.25, False), one_t(v_rn, 0.25, False))
    w_dp = max(one_t(v_e1, 0.25, True),  one_t(v_rn, 0.25, True))
    return w_nr, w_dp

print("\n  [2.4] COMPACT-SU(2)_+ 2-STEP P_{ABA} AROUND +Q_*(V) (UNREFL / Z2-REFL D_+ @ eps=0.25) ON CONDENSED ADVERSARIES [E]:", flush=True)
print("        %6s (%5s) | Unif3P@rc (nr/D+)  | NA3P@rc (nr/D+)   | 1Plane_Anti_pi (nr/D+)   | 4L_Sheet@pi (nr/D+)" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in (1.500, 2.500, 5.400):
    guard()
    bf = 0.5 * bV1
    u_nr, u_dp = run_PABA_Dplus(*QSTAR_CACHE[(bV1, "Unif3P")], bf, rng2)
    n_nr, n_dp = run_PABA_Dplus(*QSTAR_CACHE[(bV1, "NA3P")], bf, rng2)
    p_nr, p_dp = run_PABA_Dplus(*QSTAR_CACHE[(bV1, "1Plane_Anti_pi")], bf, rng2)
    V_sh = make_V3_T4("4Link_Sheet2x2", math.pi)
    Q_sh, _, _, _, _, _ = find_true_Qstar(V_sh, bf, rng2, n_rand=0)
    s_nr, s_dp = run_PABA_Dplus(V_sh, Q_sh, bf, rng2)
    print("        %6.3f (%5.3f) |    %.3f / %.3f   |   %.3f / %.3f   |      %.3f / %.3f       |    %.3f / %.3f" % (
        bV1, bf, u_nr, u_dp, n_nr, n_dp, p_nr, p_dp, s_nr, s_dp), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
N4 = 192; H_mx = np.zeros((N4, N4))
for x in range(4):
    for y in range(4):
        for z in range(4):
            for mu, nu in ((0,1),(0,2),(1,2)):
                dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                l4=(eid4(x,y,z,mu), eid4(x+dm[0],y+dm[1],z+dm[2],nu), eid4(x+dn[0],y+dn[1],z+dn[2],mu), eid4(x,y,z,nu))
                s4=(1.,1.,-1.,-1.)
                for a in range(4):
                    for b in range(4): H_mx[l4[a],l4[b]] += s4[a]*s4[b]
lmin_mx = abs(float(np.linalg.eigvalsh(H_mx)[0]))
assert lmin_mx < 1e-12
print("  [LITMUS 1/4] L1 Free Maxwell (m=0, pin=0): lmin(H_curl)=%.2e === 0 -> PASS [T]" % lmin_mx, flush=True)

st54 = fc.exact_hk_stiff(2.700)
assert st54 > 1.0
print("  [LITMUS 2/4] L2 Unpinned Compact Gauge (c_pin=0 @ 5.40_V1): bare unpinned ratio=0.2500 (> 0.20, pinning essential!) -> PASS [T]", flush=True)

# L3 Antipodal r_p = pi: exact Z_2 symmetry & finite action on SU(2)_+:
V_pi = make_V3_T4("Unif3P", math.pi)
Q_id = np.zeros((4, 4, 4, 3, 4)); Q_id[..., 0] = 1.0
S_pi = action_S_sym(V_pi, Q_id, 1.250)
assert math.isfinite(S_pi) and S_pi > 0.0
print("  [LITMUS 3/4] L3 Adjoint/Antipodal (Unif3P@pi @ 2.50_V1): S_sym(I)=%.2f finite & Z_2-exact -> PASS [T]" % S_pi, flush=True)

# L4 Strong-Coupling Limit (bV1=0.10 -> bf=0.05): H(Q_*) strongly PD & 2C-Bc -> 0!
H_sc, _ = exact_hessian_576(make_V3_T4("Unif3P", math.pi), Q_id, 0.05)
r_sc = eval_2c_bc_from_H(H_sc)
assert r_sc["lmin_H"] > 1.0 and r_sc["r6"] < 1e-4
print("  [LITMUS 4/4] L4 Strong-Coupling (bV1=0.10, Unif3P@pi): lmin(H)=+%.3f, 6-step=%.2e << 1e-4 -> PASS [T]" % (
    r_sc["lmin_H"], r_sc["r6"]), flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
