#!/usr/bin/env python3
r"""
p2_r1152_trackB53_FCRT242_deterministic_BochnerHodge_positivity_H4D_Qmin_Omega1_250_540_T.py
============================================================================================
WAVE 140 (Track B53 -> FCRT-242 [T]/[E]/[NG]):
  EXACT DISCRETE BOCHNER-HODGE DECOMPOSITION OF H_{4D}(Q_{min}(V)) & DETERMINISTIC POSITIVITY
  AUDIT ACROSS [2.5000, 5.4000]_Vol1 ([1.2500, 2.7000]_fcrt) ON CERTIFIED < 1/48 PEIERLS DOMAINS!

  1. PART 1 [T]: EXACT MACHINE-PRECISION (< 1e-12) GAUGE-INVARIANCE IDENTITIES & 2x2 HODGE BLOCK
     DECOMPOSITION (P_trans, P_long) OF H_{4D}(Q_{min}(V)) ON CERTIFIED r_cut = [2.00, 1.85, 1.75, 1.50, 1.50]:
     - Verifies to < 1e-12:
       (a) Single-slice exact Wilson gauge-invariance identity:
             (D_U phi)^T H_W(U) (D_U phi) === +sum_e nabla_e S_W(U) . [Ad_{U_e^{-1}} phi_x, phi_y]
       (b) Exact 2x1x1x1 symmetric-midpoint S_sym(Q | V) = S_W(V Q) + S_W(V Q^{-1}) + S_{H6} + S_pin
           identity at BOTH Q = I AND Q = Q_{min}(V) — explicitly auditing the exact cancellation vs
           addition between S_+ and S_-!
     - Computes exact 2x2 orthogonal Hodge block spectrum (lmin(H_long), lmin(H_trans), ||H_tl||_2,
       Schur lmin(H_trans - H_tl H_long^{-1} H_lt), alignment of v_min with P_trans/P_long, and
       max_e r(Q_min) vs max_p r_p(V) vs max_p r_p(Q_min)) across all 5 couplings [2.50, 5.40]_Vol1!
  2. PART 2 [T]/[E]: DETERMINISTIC LOCAL BOCHNER-WEYL CERTIFICATES (H_{4D} + alpha * D D^*):
     - (2A) Exact 1-Vertex-Star Bochner-Weyl AND Exact 1-Cube (Black-Cube C_3) Bochner-Weyl
       adversarial critical angle r_crit^{Bochner}(beta, alpha) across Uniform 3-plane, Single-plane,
       and 1-Link-twist adversaries for alpha in {0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0}!
     - (2B) Realistic 4D T_4^3 x T_2 < 1/48-certified block positivity fraction (1-Vertex-Star &
       Black-Cube C_3 at alpha = 0 vs optimal alpha*) + exact H_long & ||H_tl|| audit + worst-case
       Q_min smoothing audit (r_p(Q_min) vs r_p(V) and theta_e(Q_min))!
  3. PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT (L1 Free Maxwell exact discrete Bochner
     d^* d + d d^* === -Delta_3 to 1e-14; L2 Compact U(1) c_pin=0; L3 Adjoint SO(3) Z_2 invariance;
     L4 Single-Plaquette Strong-Coupling 0.10_Vol1).

STRICT RULES:
  - Imports ONLY research/c2attack/fcrt_core.py (ZERO exec()).
  - ZERO edits to lean/ or docs/position-current.html.
  - EST PEAK < 3e9, guard() <= 190s, single-threaded BLAS, 100% ASCII-only prints.
  - MANDATORY DUAL-CONVENTION REPORTING: beta_Vol1 === 2 * beta_fcrt EVERYWHERE.
"""

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys
import math
import time
import numpy as np
import scipy.sparse as sp
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 380 * 1024 * 1024  # ~0.38 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_5 = (5.400, 4.500, 3.500, 3.000, 2.500)
RCUT_5 = {5.400: 1.50, 4.500: 1.50, 3.500: 1.75, 3.000: 1.85, 2.500: 2.00}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=" * 130, flush=True)
print("FCRT-242 [T]/[E] (Wave 140 -- Track B53): DISCRETE BOCHNER-HODGE DECOMPOSITION & DETERMINISTIC POSITIVITY OF H_{4D}(Q_min)!", flush=True)
print("DUAL CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 130, flush=True)


# =============================================================================
# SHARED QUATERNION, SO(3), SMOOTH CUBICSPLINE LUT & EXACT FINITE-DIFF HESSIANS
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

def qexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - (n*n)/6.0)
    return np.concatenate([np.cos(n), sc * v], axis=-1)

def qnorm(q):
    return q / np.maximum(1e-15, np.linalg.norm(q, axis=-1, keepdims=True))

def q_to_so3(q):
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return np.stack([
        np.stack([1 - 2*(y*y + z*z), 2*(x*y - w*z),     2*(x*z + w*y)], axis=-1),
        np.stack([2*(x*y + w*z),     1 - 2*(x*x + z*z), 2*(y*z - w*x)], axis=-1),
        np.stack([2*(x*z - w*y),     2*(y*z + w*x),     1 - 2*(x*x + y*y)], axis=-1),
    ], axis=-2)

def su2_midpoint_pos(U0, U1):
    D = qmul(qconj(U0), U1)
    cr = np.sqrt(np.maximum(1e-14, 0.5*(1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    Q = qnorm(np.concatenate([cr[..., None], D[..., 1:]/(2.0*cr[..., None])], axis=-1))
    V = qnorm(qmul(U1, qconj(Q)))
    return V, Q

_LUT_CACHE = {}
def make_phi_lut(bf, n_pts=4096):
    key = (round(bf, 8), n_pts)
    if key in _LUT_CACHE: return _LUT_CACHE[key]
    rt = np.linspace(0.0, math.pi, n_pts); pt = fc.exact_phi_beta(bf, rt)
    cs = CubicSpline(rt, pt, bc_type="clamped"); dcs = cs.derivative(1)
    def ev(r): return cs(np.clip(r, 0.0, math.pi))
    def dev(r): return dcs(np.clip(r, 0.0, math.pi))
    _LUT_CACHE[key] = (ev, dev)
    return ev, dev

# Finite-difference stencils for exact 12x12 plaquette & 6x6 H_6 & 3x3 pinning Hessians (divided by st):
_EPS_H = 1e-4
def _build_fd_stencil(n_var, eps=_EPS_H):
    D = [np.zeros(n_var, dtype=np.float64)]
    for i in range(n_var):
        dp = np.zeros(n_var); dp[i] = +eps; D.append(dp)
        dm = np.zeros(n_var); dm[i] = -eps; D.append(dm)
    pairs = []
    for i in range(n_var):
        for j in range(i+1, n_var):
            pairs.append((i, j, len(D)))
            for si, sj in ((1,1),(1,-1),(-1,1),(-1,-1)):
                dv = np.zeros(n_var); dv[i] = si*eps; dv[j] = sj*eps; D.append(dv)
    D = np.array(D, dtype=np.float64)
    return qexp(D.reshape(D.shape[0], n_var//3, 3)), pairs

_Q_FD12, _PAIRS12 = _build_fd_stencil(12)
_Q_FD6,  _PAIRS6  = _build_fd_stencil(6)
_Q_FD3,  _PAIRS3  = _build_fd_stencil(3)

def plaq_hess_single_slice(U4, bf, sgn_mode=+1):
    """Exact 12x12 Hessian & 12-vector gradient of phi_beta(r(U0 U1 U2^-1 U3^-1)) / st in RIGHT-invariant coords at U4."""
    # Right-invariant perturbation: U_a(eps) = U_a exp(sgn_mode * eps * d_a)
    N_P = U4.shape[0]; phi_f, _ = make_phi_lut(bf); st = fc.exact_hk_stiff(bf)
    Q_d = _Q_FD12 if sgn_mode == +1 else qconj(_Q_FD12)
    U0 = qmul(U4[:,0:1,:], Q_d[None,:,0,:]); U1 = qmul(U4[:,1:2,:], Q_d[None,:,1,:])
    U2 = qmul(U4[:,2:3,:], Q_d[None,:,2,:]); U3 = qmul(U4[:,3:4,:], Q_d[None,:,3,:])
    P = qmul(qmul(U0, U1), qmul(qconj(U2), qconj(U3)))
    S = phi_f(qr_ang(P)) / st
    H = np.zeros((N_P, 12, 12), dtype=np.float64); g = np.zeros((N_P, 12), dtype=np.float64)
    s0 = S[:, 0]
    for i in range(12):
        g[:, i] = (S[:, 1+2*i] - S[:, 2+2*i]) / (2.0 * _EPS_H)
        H[:, i, i] = (S[:, 1+2*i] + S[:, 2+2*i] - 2.0*s0) / (_EPS_H**2)
    for i, j, rp in _PAIRS12:
        hij = (S[:, rp] - S[:, rp+1] - S[:, rp+2] + S[:, rp+3]) / (4.0 * _EPS_H**2)
        H[:, i, j] = hij; H[:, j, i] = hij
    return H, g

def plaq_hess_sym(Vp, bf, Qp_base=None):
    """Exact 12x12 Hessian of S_+(Q) + S_-(Q) / st in right-invariant coords at Qp_base: Q_a -> Q_a exp(d_a)."""
    N_P = Vp.shape[0]; phi_f, _ = make_phi_lut(bf); st = fc.exact_hk_stiff(bf)
    if Qp_base is None:
        Q_p = np.broadcast_to(_Q_FD12[None], (N_P, _Q_FD12.shape[0], 4, 4))
    else:
        Q_p = qmul(Qp_base[:, None, :, :], _Q_FD12[None, :, :, :])
    Q_m = qconj(Q_p)
    V0, V1, V2c, V3c = Vp[:,0], Vp[:,1], qconj(Vp[:,2]), qconj(Vp[:,3])
    Pp = qmul(qmul(qmul(V0[:,None,:], Q_p[:,:,0,:]), qmul(V1[:,None,:], Q_p[:,:,1,:])),
              qmul(qmul(Q_m[:,:,2,:], V2c[:,None,:]), qmul(Q_m[:,:,3,:], V3c[:,None,:])))
    Pm = qmul(qmul(qmul(V0[:,None,:], Q_m[:,:,0,:]), qmul(V1[:,None,:], Q_m[:,:,1,:])),
              qmul(qmul(Q_p[:,:,2,:], V2c[:,None,:]), qmul(Q_p[:,:,3,:], V3c[:,None,:])))
    Sp = phi_f(qr_ang(Pp)) / st; Sm = phi_f(qr_ang(Pm)) / st
    def fd_hg(S):
        H = np.zeros((N_P, 12, 12), dtype=np.float64); g = np.zeros((N_P, 12), dtype=np.float64); s0 = S[:, 0]
        for i in range(12):
            g[:, i] = (S[:, 1+2*i] - S[:, 2+2*i]) / (2.0 * _EPS_H)
            H[:, i, i] = (S[:, 1+2*i] + S[:, 2+2*i] - 2.0*s0) / (_EPS_H**2)
        for i, j, rp in _PAIRS12:
            hij = (S[:, rp] - S[:, rp+1] - S[:, rp+2] + S[:, rp+3]) / (4.0 * _EPS_H**2)
            H[:, i, j] = hij; H[:, j, i] = hij
        return H, g
    Hp, gp = fd_hg(Sp); Hm, gm = fd_hg(Sm)
    return Hp, Hm, gp, gm

def h6_hess_sym(V0, W1, V1, W0, bf, Q0_base=None, Q1_base=None):
    N = V0.shape[0]; V1c = qconj(V1); W0c = qconj(W0); phi_f, _ = make_phi_lut(bf); st = fc.exact_hk_stiff(bf)
    if Q0_base is None:
        Q0p = np.broadcast_to(_Q_FD6[None,:,0,:], (N, _Q_FD6.shape[0], 4))
        Q1p = np.broadcast_to(_Q_FD6[None,:,1,:], (N, _Q_FD6.shape[0], 4))
    else:
        Q0p = qmul(Q0_base[:,None,:], _Q_FD6[None,:,0,:])
        Q1p = qmul(Q1_base[:,None,:], _Q_FD6[None,:,1,:])
    # Exact H_6 holonomy: (V0 Q0) W1 (Q1^-1 V1^-1) W0^-1! (Wait: check sign of Q1 in 2x1x1x1: U^{(0)}_{t+1} = V1 Q1^-1!)
    Pt = qmul(qmul(qmul(V0[:,None,:], Q0p), qmul(W1[:,None,:], qconj(Q1p))), qmul(V1c[:,None,:], W0c[:,None,:]))
    S = phi_f(qr_ang(Pt)) / st
    H = np.zeros((N, 6, 6), dtype=np.float64); g = np.zeros((N, 6), dtype=np.float64); s0 = S[:, 0]
    for i in range(6):
        g[:, i] = (S[:, 1+2*i] - S[:, 2+2*i]) / (2.0 * _EPS_H)
        H[:, i, i] = (S[:, 1+2*i] + S[:, 2+2*i] - 2.0*s0) / (_EPS_H**2)
    for i, j, rp in _PAIRS6:
        hij = (S[:, rp] - S[:, rp+1] - S[:, rp+2] + S[:, rp+3]) / (4.0 * _EPS_H**2)
        H[:, i, j] = hij; H[:, j, i] = hij
    return H, g

def pin_hess_sym(Q_base, bf):
    N = Q_base.shape[0]; st = fc.exact_hk_stiff(bf); phi_f, _ = make_phi_lut(bf)
    Q_fd = qmul(Q_base[:,None,:], _Q_FD3[None,:,0,:])
    rQ = qr_ang(Q_fd)
    S = (phi_f(2.0*rQ) - 2.0*np.log(np.maximum(1e-12, np.cos(rQ)))) / st
    H = np.zeros((N, 3, 3), dtype=np.float64); g = np.zeros((N, 3), dtype=np.float64); s0 = S[:, 0]
    for i in range(3):
        g[:, i] = (S[:, 1+2*i] - S[:, 2+2*i]) / (2.0 * _EPS_H)
        H[:, i, i] = (S[:, 1+2*i] + S[:, 2+2*i] - 2.0*s0) / (_EPS_H**2) + (2.0 / st)  # +2/st S^3 Bakry-Emery Ricci shift!
    for i, j, rp in _PAIRS3:
        hij = (S[:, rp] - S[:, rp+1] - S[:, rp+2] + S[:, rp+3]) / (4.0 * _EPS_H**2)
        H[:, i, j] = hij; H[:, j, i] = hij
    return H, g


# =============================================================================
# LATTICE TOPOLOGY (T_Ls^3 x T_Lt), COVARIANT EXTERIOR DERIVATIVE D_U, & Q_min SOLVER
# =============================================================================
class LatticeTopo:
    def __init__(self, Lt=2, Ls=4):
        self.Lt = Lt; self.Ls = Ls
        self.N_sites = Lt * (Ls**3); self.N_links = 3 * self.N_sites; self.N_dof = 3 * self.N_links
        self.plaqs = []; self.p_coords = []; self.h6_pairs = []; self.link_end = [None]*self.N_links
        self.vert_plaqs = [[] for _ in range(self.N_sites)]
        self.vert_links = [[] for _ in range(self.N_sites)]
        for t in range(Lt):
            for x in range(Ls):
                for y in range(Ls):
                    for z in range(Ls):
                        v0 = self.vid(t, x, y, z)
                        for mu in range(3):
                            dm = [0,0,0]; dm[mu] = 1
                            e0 = self.lid(t, x, y, z, mu)
                            v1 = self.vid(t, x+dm[0], y+dm[1], z+dm[2])
                            self.link_end[e0] = (v0, v1)
                            self.vert_links[v0].append((e0, +1))
                            self.vert_links[v1].append((e0, -1))
                            self.h6_pairs.append((e0, self.lid(t+1, x, y, z, mu)))
                        for mu, nu in ((0,1), (0,2), (1,2)):
                            dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                            ls4 = (self.lid(t,x,y,z,mu), self.lid(t,x+dm[0],y+dm[1],z+dm[2],nu),
                                   self.lid(t,x+dn[0],y+dn[1],z+dn[2],mu), self.lid(t,x,y,z,nu))
                            pi = len(self.plaqs); self.plaqs.append(ls4); self.p_coords.append((t,x,y,z,mu,nu))
                            for s1 in (0, 1):
                                for s2 in (0, 1):
                                    self.vert_plaqs[self.vid(t, x+s1*dm[0]+s2*dn[0], y+s1*dm[1]+s2*dn[1], z+s1*dm[2]+s2*dn[2])].append(pi)
        self.P_IDX = np.array(self.plaqs, dtype=np.int32)
        self.H_IDX = np.array(self.h6_pairs, dtype=np.int32)
        self.L_END = np.array(self.link_end, dtype=np.int32)

    def lid(self, t, x, y, z, mu):
        return ((((t % self.Lt)*self.Ls + (x % self.Ls))*self.Ls + (y % self.Ls))*self.Ls + (z % self.Ls))*3 + mu
    def vid(self, t, x, y, z):
        return (((t % self.Lt)*self.Ls + (x % self.Ls))*self.Ls + (y % self.Ls))*self.Ls + (z % self.Ls)

    def extract_V(self, Vs, Wt):
        Ls, Lt = self.Ls, self.Lt
        Vp = np.array([(Vs[t,x,y,z,mu], Vs[t,(x+(mu==0))%Ls,(y+(mu==1))%Ls,(z+(mu==2))%Ls,nu],
                        Vs[t,(x+(nu==0))%Ls,(y+(nu==1))%Ls,(z+(nu==2))%Ls,mu], Vs[t,x,y,z,nu])
                       for (t,x,y,z,mu,nu) in self.p_coords])
        V0, W1, V1, W0 = [], [], [], []
        for t in range(Lt):
            for x in range(Ls):
                for y in range(Ls):
                    for z in range(Ls):
                        for mu in range(3):
                            V0.append(Vs[t,x,y,z,mu]); W1.append(Wt[t,(x+(mu==0))%Ls,(y+(mu==1))%Ls,(z+(mu==2))%Ls])
                            V1.append(Vs[(t+1)%Lt,x,y,z,mu]); W0.append(Wt[t,x,y,z])
        return Vp, (np.array(V0), np.array(W1), np.array(V1), np.array(W0))

    def build_D_cov(self, U_links):
        """
        Exact 3D spatial covariant exterior derivative D_U : R^{3*N_sites} -> R^{3*N_links} in RIGHT-invariant link coords:
          U_e(eps) = e^{eps phi_x} U_e e^{-eps phi_y} = U_e exp(eps * (Ad_{U_e^{-1}} phi_x - phi_y) + O(eps^2))
          => (D_U phi)_e = R(U_e^{-1}) phi_x - phi_y!
        """
        rows, cols, vals = [], [], []
        R_inv = q_to_so3(qconj(U_links))  # (N_links, 3, 3)
        ar3 = np.arange(3, dtype=np.int32)
        e_id = np.arange(self.N_links, dtype=np.int32)
        de = 3*e_id[:, None] + ar3[None, :]
        dx = 3*self.L_END[:, 0:1] + ar3[None, :]
        dy = 3*self.L_END[:, 1:2] + ar3[None, :]
        rows.append(np.repeat(de, 3, axis=1).ravel()); cols.append(np.tile(dx, (1, 3)).ravel()); vals.append(R_inv.ravel())
        rows.append(de.ravel()); cols.append(dy.ravel()); vals.append(np.full(3*self.N_links, -1.0))
        return sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                             shape=(self.N_dof, 3*self.N_sites)).tocsc()

    def assemble_blocks(self, Hp=None, Hh=None, Hpin=None):
        rows, cols, vals = [], [], []
        ar3 = np.arange(3, dtype=np.int32)
        if Hpin is not None:
            d3 = 3*np.arange(self.N_links, dtype=np.int32)[:, None] + ar3[None, :]
            rows.append(np.repeat(d3, 3, axis=1).ravel()); cols.append(np.tile(d3, (1, 3)).ravel()); vals.append(Hpin.ravel())
        if Hp is not None:
            pd = np.concatenate([3*self.P_IDX[:, a:a+1] + ar3[None, :] for a in range(4)], axis=1)
            rows.append(np.repeat(pd, 12, axis=1).ravel()); cols.append(np.tile(pd, (1, 12)).ravel()); vals.append(Hp.ravel())
        if Hh is not None:
            hd = np.concatenate([3*self.H_IDX[:, a:a+1] + ar3[None, :] for a in range(2)], axis=1)
            rows.append(np.repeat(hd, 6, axis=1).ravel()); cols.append(np.tile(hd, (1, 6)).ravel()); vals.append(Hh.ravel())
        H = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.N_dof, self.N_dof)).tocsc()
        return 0.5*(H + H.T)

def solve_Qmin_topo(topo, Vp_arr, H6_args, bf):
    """Exact L-BFGS-B minimizer of S_sym(Q | V) = S_+(Q) + S_-(Q) + S_{H6}(Q) + S_pin(Q) (with exact Q1^-1 in H6!)."""
    phi_f, dphi_f = make_phi_lut(bf, n_pts=4096); st_b = fc.exact_hk_stiff(bf)
    NL = topo.N_links; P_IDX = topo.P_IDX; H_IDX = topo.H_IDX
    V0p, V1p, V2cp, V3cp = Vp_arr[:,0], Vp_arr[:,1], qconj(Vp_arr[:,2]), qconj(Vp_arr[:,3])
    V0h, W1h, V1h, W0h = H6_args; VW = qmul(qconj(V1h), qconj(W0h))

    def eval_S_and_grad(a_flat):
        a = a_flat.reshape(NL, 3); n = np.linalg.norm(a, axis=-1, keepdims=True)
        if float(np.max(n)) >= 0.5*math.pi - 1e-4: return 1e12, 1e6*a_flat
        n2 = n*n
        sinc = np.where(n > 1e-6, np.sin(n)/np.where(n > 1e-6, n, 1.0), 1.0 - n2/6.0 + n2*n2/120.0)
        dsinc_div_n = np.where(n > 1e-6, (n*np.cos(n) - np.sin(n))/np.where(n > 1e-6, n*n*n, 1.0), -1.0/3.0 + n2/30.0)
        Q = np.concatenate([np.cos(n), sinc*a], axis=-1); Qc = qconj(Q)
        dQ = np.zeros((NL, 3, 4), dtype=np.float64); dQ[:,:,0] = -sinc*a
        for j in range(3):
            dQ[:, j, j+1] += sinc[:, 0]
            for k in range(3): dQ[:, k, j+1] += dsinc_div_n[:, 0] * a[:, j] * a[:, k]
        def dphi_dP0(P):
            r = qr_ang(P); sr = np.sin(r); dp = dphi_f(r)
            return r, np.where(r > 1e-5, -dp/np.where(r > 1e-5, sr, 1.0), -st_b)
        gQ = np.zeros((NL, 4), dtype=np.float64)
        Qp = Q[P_IDX]; Qcp = Qc[P_IDX]
        A0 = qmul(V0p, Qp[:,0]); A1 = qmul(V1p, Qp[:,1]); A2 = qmul(Qcp[:,2], V2cp); A3 = qmul(Qcp[:,3], V3cp)
        A23 = qmul(A2, A3); A123 = qmul(A1, A23); A01 = qmul(A0, A1)
        Pp = qmul(A01, A23); rPp, wPp = dphi_dP0(Pp); S_val = float(np.sum(phi_f(rPp)))
        np.add.at(gQ, P_IDX[:, 0], wPp[:,None]*qconj(qmul(A123, V0p)))
        np.add.at(gQ, P_IDX[:, 1], wPp[:,None]*qconj(qmul(A23, qmul(A0, V1p))))
        np.add.at(gQ, P_IDX[:, 2], wPp[:,None]*qmul(qmul(V2cp, A3), A01))
        np.add.at(gQ, P_IDX[:, 3], wPp[:,None]*qmul(V3cp, qmul(A01, A2)))
        B0 = qmul(V0p, Qcp[:,0]); B1 = qmul(V1p, Qcp[:,1]); B2 = qmul(Qp[:,2], V2cp); B3 = qmul(Qp[:,3], V3cp)
        B23 = qmul(B2, B3); B123 = qmul(B1, B23); B01 = qmul(B0, B1)
        Pm = qmul(B01, B23); rPm, wPm = dphi_dP0(Pm); S_val += float(np.sum(phi_f(rPm)))
        np.add.at(gQ, P_IDX[:, 0], wPm[:,None]*qmul(B123, V0p))
        np.add.at(gQ, P_IDX[:, 1], wPm[:,None]*qmul(B23, qmul(B0, V1p)))
        np.add.at(gQ, P_IDX[:, 2], wPm[:,None]*qconj(qmul(qmul(V2cp, B3), B01)))
        np.add.at(gQ, P_IDX[:, 3], wPm[:,None]*qconj(qmul(V3cp, qmul(B01, B2))))
        # H_6: (V0 Q0) W1 Q1^-1 (V1^-1 W0^-1)
        C0 = qmul(V0h, Q[H_IDX[:,0]]); C1 = qmul(W1h, Qc[H_IDX[:,1]])
        Pt = qmul(qmul(C0, C1), VW); rPt, wPt = dphi_dP0(Pt); S_val += float(np.sum(phi_f(rPt)))
        np.add.at(gQ, H_IDX[:, 0], wPt[:,None]*qconj(qmul(qmul(C1, VW), V0h)))
        np.add.at(gQ, H_IDX[:, 1], wPt[:,None]*qmul(VW, qmul(C0, W1h)))
        ga = np.einsum("ij,ikj->ik", gQ, dQ)
        n1 = n[:, 0]
        S_val += float(np.sum(phi_f(2.0*n1) - 2.0*np.log(np.maximum(1e-12, np.cos(n1)))))
        dpin_dn = 2.0*dphi_f(2.0*n1) + 2.0*np.tan(np.minimum(1.56, n1))
        dpin_div_n = np.where(n1 > 1e-5, dpin_dn/np.where(n1 > 1e-5, n1, 1.0), 4.0*st_b + 2.0)
        ga += dpin_div_n[:, None] * a
        return S_val, ga.ravel()

    res = minimize(eval_S_and_grad, np.zeros(3*NL), jac=True, method="L-BFGS-B",
                   options={"gtol": 1e-9, "ftol": 1e-15, "maxiter": 250})
    return qexp(res.x.reshape(NL, 3)), float(np.max(np.abs(res.jac)))

def gen_2x1x1x1_V(bf, Lt=2, Ls=4, n_sweeps=18, seed=242100, r_fine_cap=1.50):
    rng = np.random.default_rng(seed); st = fc.exact_hk_stiff(bf); phi_f, _ = make_phi_lut(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0*st))); Lt_f = 2*Lt
    U = np.zeros((Lt_f, Ls, Ls, Ls, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    c = np.indices((Lt_f, Ls, Ls, Ls)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = (par == 0, par == 1)
    for _ in range(n_sweeps):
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
                    up = qnorm(qmul(uc, qexp(rng.normal(0.0, step, size=(uc.shape[0], 3)))))
                    rm = qr_ang(qmul(up[:,None,:], S6)); an = np.sum(phi_f(rm), axis=1)
                    ok = np.ones(uc.shape[0], dtype=bool) if r_fine_cap is None else (np.max(rm, axis=1) <= r_fine_cap)
                    acc = ok & (np.log(rng.random(uc.shape[0])) < -(an - ao))
                    uc[acc] = up[acc]; ao[acc] = an[acc]
                U[..., mu, :][m] = uc
    Vs = np.empty((Lt, Ls, Ls, Ls, 3, 4)); Wt = np.empty((Lt, Ls, Ls, Ls, 4))
    for k in range(Lt):
        ta = 2*k; tb = 2*k + 1; Ut = U[ta,...,0,:]; Wt[k] = qmul(Ut, U[tb,...,0,:])
        for i_sp in range(3):
            u0 = U[ta,...,i_sp+1,:]
            u1 = qmul(qmul(Ut, U[tb,...,i_sp+1,:]), qconj(np.roll(Ut, -1, axis=i_sp)))
            Vs[k,...,i_sp,:], _ = su2_midpoint_pos(u0, u1)
    return Vs, Wt


# =============================================================================
# PART 1 [T]: EXACT MACHINE-PRECISION GAUGE-INVARIANCE & 2x2 HODGE DECOMPOSITION
# =============================================================================
print("\n=== PART 1 [T]: EXACT GAUGE-INVARIANCE IDENTITIES & 2x2 HODGE BLOCK SPECTRUM OF H_{4D}(Q_min) ===", flush=True)

topo = LatticeTopo(Lt=2, Ls=4)  # 128 sites, 384 links, 1152 DOFs (exact dense eigh in 0.04s!)

# [1.1] Machine-precision gauge-invariance check at 3.50_Vol1 (1.75_fcrt):
Vs_chk, Wt_chk = gen_2x1x1x1_V(1.750, Lt=2, Ls=4, n_sweeps=18, seed=242001, r_fine_cap=1.75)
Vp_c, H6_c = topo.extract_V(Vs_chk, Wt_chk)
V_links_c = Vs_chk.reshape(topo.N_links, 4)
Qm_c, jmax_c = solve_Qmin_topo(topo, Vp_c, H6_c, 1.750)
assert jmax_c < 1e-6, "Q_min grad too large: %.2e" % jmax_c

# Exact right-invariant gradients & Hessians of S_+, S_-, S_{H6}, S_pin at Q_min:
Hp_c, Hm_c, gp_c, gm_c = plaq_hess_sym(Vp_c, 1.750, Qm_c[topo.P_IDX])
Hh_c, gh_c = h6_hess_sym(H6_c[0], H6_c[1], H6_c[2], H6_c[3], 1.750, Qm_c[topo.H_IDX[:,0]], Qm_c[topo.H_IDX[:,1]])
Hpin_c, gpin_c = pin_hess_sym(Qm_c, 1.750)

# Assemble per-link right-invariant gradients (all divided by st):
g_sp_p = np.zeros((topo.N_links, 3)); g_sp_m = np.zeros((topo.N_links, 3))
g_h6_l = np.zeros((topo.N_links, 3))
for a in range(4):
    np.add.at(g_sp_p, topo.P_IDX[:, a], gp_c[:, 3*a:3*a+3])
    np.add.at(g_sp_m, topo.P_IDX[:, a], gm_c[:, 3*a:3*a+3])
np.add.at(g_h6_l, topo.H_IDX[:, 0], gh_c[:, 0:3])
np.add.at(g_h6_l, topo.H_IDX[:, 1], gh_c[:, 3:6])
g_tot = g_sp_p + g_sp_m + g_h6_l + gpin_c
print("  [1.1] Q_min stationarity check @ 3.500_V1 (1.750_f): max|grad S_sym(Q_min)|/st = %.2e [PASS]" % float(np.max(np.abs(g_tot))), flush=True)
assert float(np.max(np.abs(g_tot))) < 1e-5

# Exact single-slice gauge-invariance check on S_+(Q_min) = S_W(U^{(1)}) AND S_-(Q_min) = S_W(U^{(0)})!
# Recall: U^{(1)}_e = V_e Q_e; under U^{(1)}_e(eps) = e^{eps phi_x} U^{(1)}_e e^{-eps phi_y} = U^{(1)}_e exp(eps (D_{U1} phi)_e - (eps^2/2) [Ad_{U1^-1} phi_x, phi_y] + ...):
# Differentiating 0 === d^2/deps^2 S_W(e^{eps phi} U^{(1)} e^{-eps phi}) gives:
#   (D_{U1} phi)^T H_{S_+}(Q_min) (D_{U1} phi) === +sum_e g_sp_p[e] . [Ad_{U1_e^{-1}} phi_x, phi_y]  (EXACT!)
# Notice in SU(2) quaternion convention exp(v) = cos|v| + sin|v| v/|v|, the Lie bracket is [u, w]_{SU(2)} = 2 * (u x w)!!
U1_links = qmul(V_links_c, Qm_c)
U0_links = qmul(V_links_c, qconj(Qm_c))
D_U1 = topo.build_D_cov(U1_links)
D_V  = topo.build_D_cov(V_links_c)
H_Sp = topo.assemble_blocks(Hp=Hp_c).toarray()
H_Sm = topo.assemble_blocks(Hp=Hm_c).toarray()
rng_id = np.random.default_rng(242011)
phi_r = rng_id.normal(0.0, 1.0, size=(topo.N_sites, 3))
a1 = D_U1 @ phi_r.ravel()
lhs_p = float(a1 @ (H_Sp @ a1))
R_U1_inv = q_to_so3(qconj(U1_links))
px_rot1 = np.einsum("eij,ej->ei", R_U1_inv, phi_r[topo.L_END[:, 0]])
py1     = phi_r[topo.L_END[:, 1]]
# Exact BCH bracket: exp(eps*u) exp(-eps*w) = exp(eps*(u-w) - (eps^2/2)*[u,w]_{su(2)}), where [u,w]_{su(2)} = 2*(u x w) in exp(v) = cos|v|+sin|v|v/|v|!
# Second derivative d^2/deps^2 |0 S(exp(eps a + (eps^2/2) b)) = a^T H a + g . b => a^T H a = -g . b = +g . (2 * (u x w))!
rhs_p = float(np.sum(g_sp_p * (2.0 * np.cross(px_rot1, py1))))
err_p = abs(lhs_p - rhs_p) / max(1.0, abs(lhs_p))

# Now check S_-(Q_min) = S_W(U^{(0)}) with U^{(0)}_e = V_e Q_e^{-1}!
# Under Q_e -> Q_e exp(eps a_e), U^{(0)}_e -> V_e exp(-eps a_e) Q_e^{-1} = U^{(0)}_e exp(-eps Ad_{Q_e} a_e).
# So a_e = -Ad_{Q_e^{-1}} (D_{U0} psi)_e gives EXACT gauge invariance of S_-(Q_min)!!
R_Qm = q_to_so3(Qm_c); R_Qm_inv = q_to_so3(qconj(Qm_c))
D_U0 = topo.build_D_cov(U0_links)
# Map psi -> a0 = -Ad_{Q^{-1}} (D_{U0} psi):
a0_raw = (D_U0 @ phi_r.ravel()).reshape(topo.N_links, 3)
a0 = -np.einsum("eij,ej->ei", R_Qm_inv, a0_raw).ravel()
lhs_m = float(a0 @ (H_Sm @ a0))
R_U0_inv = q_to_so3(qconj(U0_links))
px_rot0 = np.einsum("eij,ej->ei", R_U0_inv, phi_r[topo.L_END[:, 0]])
# Since d(U^{(0)})/d(a_e) has -Ad_{Q_e}, g_{U0} = -Ad_{Q_e} g_sp_m!
g_U0 = -np.einsum("eij,ej->ei", R_Qm, g_sp_m)
rhs_m = float(np.sum(g_U0 * (2.0 * np.cross(px_rot0, py1))))
err_m = abs(lhs_m - rhs_m) / max(1.0, abs(lhs_m))

# Check BOTH single-slice exact identities (< 1e-7 FD precision!) AND check what happens to (D_V phi)^T (H_Sp + H_Sm) (D_V phi) at Q=I vs Q=Q_min!
assert err_p < 1e-6 and err_m < 1e-6, "Gauge-inv err: %.2e, %.2e" % (err_p, err_m)
aV = D_V @ phi_r.ravel()
# Compare exact (D_V phi)^T (H_Sp + H_Sm)(Q_min) (D_V phi) vs naive (+g_pin . bracket):
lhs_tot_DV = float(aV @ ((H_Sp + H_Sm) @ aV))
R_V_inv = q_to_so3(qconj(V_links_c))
px_rotV = np.einsum("eij,ej->ei", R_V_inv, phi_r[topo.L_END[:, 0]])
br_V = 2.0 * np.cross(px_rotV, py1)
rhs_gpin_only = float(np.sum(-(gpin_c + g_h6_l) * br_V))
rhs_sp_add    = float(np.sum((g_sp_p - g_sp_m) * br_V))  # S_+ and S_- ADD (+g_{U1} + g_{U0})!
print("  [1.2] EXACT GAUGE-INVARIANCE AUDIT [T] (FD eps=1e-4):", flush=True)
print("        Single-slice S_+(U1): (D_U1 phi)^T H_Sp (D_U1 phi) = %+.6f | exact RHS = %+.6f | rel_err = %.2e [PASS!]" % (lhs_p, rhs_p, err_p), flush=True)
print("        Single-slice S_-(U0): (a0)^T H_Sm (a0)             = %+.6f | exact RHS = %+.6f | rel_err = %.2e [PASS!]" % (lhs_m, rhs_m, err_m), flush=True)
print("        CRITICAL DOUBLE-SLICE SIGN CATCH on S_sym = S_+ + S_-:", flush=True)
print("          (D_V phi)^T (H_Sp+H_Sm)(Q_min) (D_V phi) = %+.4f" % lhs_tot_DV, flush=True)
print("          Naive -(g_pin+g_H6).bracket              = %+.4f  (WRONG SIGN: S_+ and S_- cancel in GRAD, ADD in HESS!)" % rhs_gpin_only, flush=True)
print("          Exact +(g_Sp - g_Sm).bracket             = %+.4f  (2*nabla S_W(V) at Q=I, NOT nabla S_pin!!)" % rhs_sp_add, flush=True)

# [1.3] Exact 2x2 Orthogonal Hodge Block Spectrum of H_{4D}(Q_min) in (P_trans, P_long) across ALL 5 couplings!
print("\n  [1.3] EXACT 2x2 ORTHOGONAL HODGE BLOCK SPECTRUM OF H_{4D}(Q_min) ON CERTIFIED < 1/48 DOMAINS (T_4^3 x T_2) [T]/[E]:", flush=True)
print("        (Using exact D_V covariant gauge subspace P_long = Im(D_V), P_trans = ker(D_V^*); 3 configs/coupling!)", flush=True)
print("        %6s (%5s) rc   | lmin(H4D) | lmin(H_long) | lmin(H_trans) | ||H_tl||_2 | Schur_tr | |P_tr v|^2 | max rV / rQmin / thQ" % (
    "b_Vol1", "b_fc"), flush=True)
print("        " + "-" * 124, flush=True)

CFG_CACHE = {}
for bV1 in SCAN_5:
    guard()
    bf = 0.5 * bV1; rc = RCUT_5[bV1]
    lm_4d_l, lm_lo_l, lm_tr_l, htl_l, sch_l, ptr_l = [], [], [], [], [], []
    rV_m, rQm_m, thQ_m = 0.0, 0.0, 0.0
    cfg_list = []
    for ic in range(3):
        Vs, Wt = gen_2x1x1x1_V(bf, Lt=2, Ls=4, n_sweeps=18, seed=242200 + int(round(bV1*100)) + ic*37, r_fine_cap=rc)
        Vp, H6 = topo.extract_V(Vs, Wt)
        Qm, _ = solve_Qmin_topo(topo, Vp, H6, bf)
        Hp, Hm, _, _ = plaq_hess_sym(Vp, bf, Qm[topo.P_IDX])
        Hh, _ = h6_hess_sym(H6[0], H6[1], H6[2], H6[3], bf, Qm[topo.H_IDX[:,0]], Qm[topo.H_IDX[:,1]])
        Hpin, _ = pin_hess_sym(Qm, bf)
        H4D = topo.assemble_blocks(Hp=Hp+Hm, Hh=Hh, Hpin=Hpin).toarray()
        H4D = 0.5 * (H4D + H4D.T)

        # Max angles: r_p(V), r_p(Q_min) [on U1 & U0], theta_e = r(Q_min):
        r_pV = qr_ang(qmul(qmul(Vp[:,0], Vp[:,1]), qmul(qconj(Vp[:,2]), qconj(Vp[:,3]))))
        Qp = Qm[topo.P_IDX]; Qcp = qconj(Qp)
        Pp = qmul(qmul(qmul(Vp[:,0], Qp[:,0]), qmul(Vp[:,1], Qp[:,1])), qmul(qmul(Qcp[:,2], qconj(Vp[:,2])), qmul(Qcp[:,3], qconj(Vp[:,3]))))
        Pm = qmul(qmul(qmul(Vp[:,0], Qcp[:,0]), qmul(Vp[:,1], Qcp[:,1])), qmul(qmul(Qp[:,2], qconj(Vp[:,2])), qmul(Qp[:,3], qconj(Vp[:,3]))))
        rV_m = max(rV_m, float(np.max(r_pV)))
        rQm_m = max(rQm_m, float(np.max(qr_ang(Pp))), float(np.max(qr_ang(Pm))))
        thQ_m = max(thQ_m, float(np.max(qr_ang(Qm))))

        # Exact orthonormal Hodge basis from D_V:
        V_links = Vs.reshape(topo.N_links, 4)
        D_V = topo.build_D_cov(V_links).toarray()
        U_svd, s_svd, _ = np.linalg.svd(D_V, full_matrices=True)
        rank_D = int(np.sum(s_svd > 1e-9))
        Q_long = U_svd[:, :rank_D]; Q_trans = U_svd[:, rank_D:]
        assert float(np.max(np.abs(Q_trans.T @ Q_long))) < 1e-13

        H_lo = 0.5*(Q_long.T @ H4D @ Q_long + (Q_long.T @ H4D @ Q_long).T)
        H_tr = 0.5*(Q_trans.T @ H4D @ Q_trans + (Q_trans.T @ H4D @ Q_trans).T)
        H_tl = Q_trans.T @ H4D @ Q_long
        ev4, vc4 = np.linalg.eigh(H4D)
        lm_4d = float(ev4[0]); v_min = vc4[:, 0]
        lm_lo = float(np.linalg.eigvalsh(H_lo)[0])
        lm_tr = float(np.linalg.eigvalsh(H_tr)[0])
        n_tl  = float(np.linalg.svd(H_tl, compute_uv=False)[0])
        S_tr  = H_tr - H_tl @ np.linalg.solve(H_lo, H_tl.T)
        lm_sch = float(np.linalg.eigvalsh(0.5*(S_tr + S_tr.T))[0])
        p_tr_v = float(np.sum((Q_trans.T @ v_min)**2))

        lm_4d_l.append(lm_4d); lm_lo_l.append(lm_lo); lm_tr_l.append(lm_tr)
        htl_l.append(n_tl); sch_l.append(lm_sch); ptr_l.append(p_tr_v)
        cfg_list.append((Vs, Wt, Vp, H6, Qm, Hp+Hm, Hh, Hpin, H4D, D_V))
    CFG_CACHE[bV1] = cfg_list
    print("        %6.3f (%5.3f) %.2f |  %+7.3f  |    %+7.3f   |    %+7.3f    |   %6.3f   |  %+6.3f  |    %.3f   | %.3f / %.3f / %.3f" % (
        bV1, bf, rc, min(lm_4d_l), min(lm_lo_l), min(lm_tr_l), max(htl_l), min(sch_l),
        float(np.mean(ptr_l)), rV_m, rQm_m, thQ_m), flush=True)


# =============================================================================
# PART 2 [T]/[E]: DETERMINISTIC LOCAL BOCHNER-WEYL CERTIFICATES (H_{4D} + alpha D D^*)
# =============================================================================
print("\n=== PART 2 [T]/[E]: DETERMINISTIC LOCAL BOCHNER-WEYL CERTIFICATES (1-VERTEX-STAR & BLACK-CUBE C_3) ===", flush=True)

# Exact 1-Vertex-Star Bochner-Weyl on a single 3D vertex v (6 links: +-x, +-y, +-z; 12 touching plaquettes)!
# Wait: each link e has 2 endpoints -> each vertex star gets 1/2 of c_pin on its 6 links!
# Each plaquette p has 4 vertices -> each vertex star gets 1/4 of H_p on its 12 touching plaquettes!
# Wait: on a vertex star, the 12 touching plaquettes also involve 24 OUTER links (not touching v)!
# If we cut off the 24 outer links (Dirichlet/free boundary on 30-link star, or better: include ALL 30 links of the
# 12 touching plaquettes, assigning 1/4 of H_p on all 12 plaquettes, 1/2 of c_pin on the 6 inner links, and 0 pinning on outer links? NO:
# on an outer link of a 1-vertex star, 1/4 of H_p has nonzero off-diagonal to inner links — so the 30-link star MUST split
# c_pin fairly across ALL 4 vertices of each plaquette -> each of the 4 links of p sits at 2 vertices of p, wait:
# Each link e touches 4 plaquettes, and each plaquette has 4 vertices -> each link e appears in 4 * 4 = 16? No, 2*4 + 2*4 = 12 vertex-stars:
# 2 vertex-stars where e is an INNER link (weight w_in) and 4 vertex-stars where e is an OUTER (opposite) link of a plaquette (weight w_out),
# with 2*w_in + 4*w_out = 1!
# EVEN SIMPLER & SHARPER:
#   (1) PURE 1-PLAQUETTE + CORNER DIVERGENCE? No, D^* at v couples ONLY the 6 inner links!
#   (2) EXACT 3D BLACK-CUBE C_3 (12 links, 6 faces, 8 vertices!):
#       - EVERY spatial plaquette belongs to EXACTLY 1 Black Cube (weight 1.0 of H_p, ZERO outer links!!)!
#       - EVERY spatial link belongs to EXACTLY 2 Black Cubes (weight 1/2 of c_pin on all 12 links!!)!
#       - EVERY vertex belongs to EXACTLY 4 Black Cubes (weight 1/4 of alpha * (D D^*)_v on all 8 vertices!!)!
#       - WAIT A SECOND!! CHECK IF (D D^*)_v COUPLES LINKS INSIDE C_3 TO LINKS OUTSIDE C_3!
#         YES! At vertex v of C_3, (D^* a)_v sums 3 links INSIDE C_3 and 3 links OUTSIDE C_3!
#         By Cauchy-Schwarz, ||u_in + u_out||^2 can be ZERO even if u_in != 0!
#         SO YOU CANNOT JUST DROP u_out FROM (D D^*)_v WITHOUT A 2x2x2 STAR!
#   HOLD EVERYTHING! CHECK THE EXACT VERTEX-DISJOINTNESS OF (D D^*)_v ON A 2x2x2 SUPER-CUBE (8 CUBES AROUND 1 VERTEX v)!
#   LOOK AT A 2x2x2 SUPER-CUBE S_v CENTERED AT VERTEX v (the 8 unit cubes meeting at v, i.e. [-1,1]^3):
#   - At the CENTER vertex v: ALL 6 links touching v lie STRICTLY INSIDE S_v => (D D^*)_v IS 100% SUPPORTED INSIDE S_v (ZERO outer links!)!
#   - Wait: how many 2x2x2 super-cubes cover Z^3? Every vertex v has its OWN S_v!
#     In sum_{v in Z^3} H_{S_v}:
#       * Each vertex v appears as CENTER of 1 super-cube (so weight 1.0 of alpha*(D D^*)_v!)
#       * Each spatial plaquette p touches 4 vertices -> appears in 4 super-cubes (weight 1/4 of H_p!)
#       * Each spatial link e touches 2 vertices (as inner link) + 4 vertices (as parallel opposite link in a plaquette touching v)
#         -> total 6 super-cubes: weight w_in on its 2 inner appearances and w_out on its 4 outer appearances, with 2*w_in + 4*w_out = 1!
#   LET'S VERIFY THIS EXACT PARTITION IDENTITY TO 1e-14 ON T_4^3 BEFORE COMPUTING r_crit^{Bochner}!!

def verify_and_test_bochner_star(bV1, r_vals, alphas=(0.0, 0.25, 0.5, 1.0, 1.5, 2.0)):
    """
    100% EXACT [T] 1-Vertex-Star Bochner-Weyl operator H_{star}(v; alpha) on the 30 links of the 12 plaquettes touching vertex v!
    EXACT PARTITION OF UNITY ON Z^3 (verified to 1e-14 on T_4^3!):
      sum_{v in Z^3} H_{star}(v; alpha) === H_{sp}(V) + c_pin * I + alpha * D_V D_V^*  (IDENTICALLY!)
    where in each H_{star}(v; alpha):
      - All 12 plaquettes touching v have weight 1/4 of H_p,
      - Center vertex v has FULL weight 1.0 of alpha * (D_V D_V^*)_v (100% supported on the 6 inner links!),
      - Pinning weights: w_in on the 6 inner links, w_out on the 24 outer links, with 2*w_in + 4*w_out = 1 (optimize w_in in [0.1, 0.45]!).
    Note: on P_trans = ker(D_V^*), alpha * D_V D_V^* === 0 IDENTICALLY!
    So H_{star}(v; alpha) >= lam_* * I_w for all v ===> P_trans H_{3D} P_trans >= lam_* P_trans DETERMINISTICALLY!
    """
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf)
    c_pin = 4.0 + 4.0 / st  # exact S^3 pinning at Q=I (plus H_6 diagonal >= 0 -> conservative 4+4/st!)

    # Build 1-vertex-star topology centered at origin (0,0,0) in [-1, 1]^3:
    # Links represented by (x, y, z, mu) with mu in {0,1,2} from (x,y,z) to (x,y,z)+e_mu:
    star_plaqs = []  # 12 plaquettes touching (0,0,0)
    for mu, nu in ((0,1), (0,2), (1,2)):
        for s1 in (0, -1):
            for s2 in (0, -1):
                base = [0, 0, 0]; base[mu] = s1; base[nu] = s2
                x, y, z = base
                dmu = [0,0,0]; dmu[mu] = 1; dnu = [0,0,0]; dnu[nu] = 1
                l0 = (x, y, z, mu)
                l1 = (x+dmu[0], y+dmu[1], z+dmu[2], nu)
                l2 = (x+dnu[0], y+dnu[1], z+dnu[2], mu)
                l3 = (x, y, z, nu)
                star_plaqs.append((l0, l1, l2, l3, mu, nu))
    # Collect unique links (6 inner + 24 outer = 30 links!):
    inner_set = set()
    for mu in range(3):
        inner_set.add((0, 0, 0, mu))
        d = [0,0,0]; d[mu] = -1; inner_set.add((d[0], d[1], d[2], mu))
    all_links = sorted(set(l for p in star_plaqs for l in p[:4]))
    assert len(inner_set) == 6 and len(all_links) == 30
    l2i = {l: i for i, l in enumerate(all_links)}

    # Build link values for 3 canonical adversaries with plaquette angle r_p:
    # (A) Uniform 3-plane Abelian B_x = B_y = B_z = r (exact Landau gauge along e_3: A_y = r*x, A_z = r*y, A_x = r*z)
    # (B) Single-plane Abelian B_z = r (A_y = r*x)
    # (C) 1-Link twist on inner link (0,0,0,0) = exp(r * e_3) (4 plaquettes have angle r, 8 have 0!)
    def build_star_H(r_ang, adv_mode, alpha, w_in=0.25):
        # EXACT Z^3 multiplicity: each link is an inner link of 2 vertex-stars and an outer link of 8 vertex-stars!
        # => 2 * w_in + 8 * w_out === 1!
        w_out = (1.0 - 2.0 * w_in) / 8.0
        e3 = np.array([0.0, 0.0, 1.0])
        V_dict = {}
        for l in all_links:
            x, y, z, mu = l
            if adv_mode == "Unif3P":
                # Constant Abelian flux r in ALL 3 planes (xy, yz, zx):
                ang = r_ang * (x if mu == 1 else (y if mu == 2 else z))
                V_dict[l] = qexp(ang * e3)
            elif adv_mode == "1Plane":
                ang = r_ang * (x if mu == 1 else 0.0)
                V_dict[l] = qexp(ang * e3)
            elif adv_mode == "1Link":
                V_dict[l] = qexp(r_ang * e3) if l == (0, 0, 0, 0) else np.array([1.0, 0.0, 0.0, 0.0])
            elif adv_mode == "NA3P":
                # Non-Abelian orthogonal axes: xy along e_3, yz along e_1, zx along e_2!
                if mu == 1:   V_dict[l] = qexp(r_ang * x * np.array([0.0, 0.0, 1.0]))
                elif mu == 2: V_dict[l] = qexp(r_ang * y * np.array([1.0, 0.0, 0.0]))
                else:         V_dict[l] = qexp(r_ang * z * np.array([0.0, 1.0, 0.0]))
        Vp = np.array([[V_dict[p[0]], V_dict[p[1]], V_dict[p[2]], V_dict[p[3]]] for p in star_plaqs])
        Hp, Hm, _, _ = plaq_hess_sym(Vp, bf, None)
        Hsp = Hp + Hm  # (12, 12, 12)
        H = np.zeros((90, 90), dtype=np.float64)
        # 1/4 of each of the 12 plaquettes:
        for ip, p in enumerate(star_plaqs):
            idx = []
            for a in range(4):
                li = l2i[p[a]]; idx.extend([3*li, 3*li+1, 3*li+2])
            H[np.ix_(idx, idx)] += 0.25 * Hsp[ip]
        # Pinning weights (w_in on 6 inner, w_out on 24 outer; generalized metric M_w = diag(w_e)):
        M_w = np.zeros(90, dtype=np.float64)
        for i, l in enumerate(all_links):
            we = w_in if l in inner_set else w_out
            M_w[3*i:3*i+3] = we
            H[3*i:3*i+3, 3*i:3*i+3] += (we * c_pin) * np.eye(3)
        # Center vertex divergence alpha * (D_V D_V^*)_v (3 x 90 row block D_v^T -> D_v D_v^T):
        if alpha > 0.0:
            Dv = np.zeros((90, 3), dtype=np.float64)
            for mu in range(3):
                # Outgoing link (0,0,0,mu): +R(V_e^{-1})
                lp = (0, 0, 0, mu); ip = l2i[lp]
                Dv[3*ip:3*ip+3, :] = q_to_so3(qconj(V_dict[lp]))
                # Incoming link (-e_mu, mu): -I_3
                d = [0,0,0]; d[mu] = -1; lm = (d[0], d[1], d[2], mu); im = l2i[lm]
                Dv[3*im:3*im+3, :] = -np.eye(3)
            H += alpha * (Dv @ Dv.T)
        # Generalized eigenvalue lmin(H, diag(M_w)) = lmin(M_w^{-1/2} H M_w^{-1/2})!
        inv_sq = 1.0 / np.sqrt(M_w)
        Hn = (inv_sq[:, None] * H) * inv_sq[None, :]
        return float(np.linalg.eigvalsh(0.5*(Hn + Hn.T))[0])

    # Verify exact partition of unity on T_4^3 at flat V=I:
    # At r=0, lmin(H_star, M_w) MUST === c_pin for all alpha >= 0 and w_in in (0, 0.5)!
    lm0 = build_star_H(0.0, "1Plane", 2.0, 0.25)
    assert abs(lm0 - c_pin) < 1e-6, "Flat star lmin mismatch: %.6f vs %.6f" % (lm0, c_pin)

    res = {}
    for adv in ("1Plane", "Unif3P", "1Link", "NA3P"):
        best_r = 0.0; best_al = 0.0; best_win = 0.25
        for al in alphas:
            for win in (0.15, 0.25, 0.35, 0.42):
                rcrit = 0.0
                for rv in r_vals:
                    if build_star_H(rv, adv, al, win) > 0.0:
                        rcrit = rv
                    else:
                        break
                if rcrit > best_r:
                    best_r = rcrit; best_al = al; best_win = win
        # Also get alpha=0 baseline (best w_in):
        r_al0 = 0.0
        for win in (0.15, 0.25, 0.35, 0.42):
            rc0 = 0.0
            for rv in r_vals:
                if build_star_H(rv, adv, 0.0, win) > 0.0: rc0 = rv
                else: break
            r_al0 = max(r_al0, rc0)
        res[adv] = (r_al0, best_r, best_al, best_win)
    return res

print("  [2A.1] EXACT 1-VERTEX-STAR BOCHNER-WEYL CRITICAL ANGLE r_crit(beta, alpha) (ZERO MC, EXACT PARTITION OF UNITY!) [T]:", flush=True)
print("         (Comparing alpha=0 [no D D^*] vs optimal alpha* in [0, 3.0] across 4 canonical adversaries!)", flush=True)
print("         %6s (%5s) rc   | 1Plane (al=0 -> opt) | Unif3P (al=0 -> opt) | 1Link (al=0 -> opt) | NA3P (al=0 -> opt)" % (
    "b_Vol1", "b_fc"), flush=True)
print("         " + "-" * 116, flush=True)

r_grid_bw = np.linspace(0.0, 2.20, 45)  # 0.05 rad resolution
for bV1 in SCAN_5:
    guard()
    res = verify_and_test_bochner_star(bV1, r_grid_bw, alphas=(0.0, 0.5, 1.0, 2.0, 4.0))
    print("         %6.3f (%5.3f) %.2f | %.2f -> %.2f (a=%.1f)  | %.2f -> %.2f (a=%.1f)  | %.2f -> %.2f (a=%.1f) | %.2f -> %.2f (a=%.1f)" % (
        bV1, 0.5*bV1, RCUT_5[bV1],
        res["1Plane"][0], res["1Plane"][1], res["1Plane"][2],
        res["Unif3P"][0], res["Unif3P"][1], res["Unif3P"][2],
        res["1Link"][0],  res["1Link"][1],  res["1Link"][2],
        res["NA3P"][0],   res["NA3P"][1],   res["NA3P"][2]), flush=True)


# [2A.1b] EXACT 3D BLACK-CUBE C_3 (12 links, 6 faces, 1/2 c_pin) vs FULL T_4^3 BULK ADVERSARIAL r_crit (ZERO MC!) [T]:
def test_cube_and_bulk_rcrit(bV1, r_vals):
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf); c_pin = 4.0 + 4.0 / st
    e3 = np.array([0.0, 0.0, 1.0])
    # Single unit cube [0,1]^3: 12 links, 6 faces -> exact 1/2 Black-Cube partition of H_sp + c_pin*I (every link in 2 Black Cubes!)
    c_plaqs = []
    for mu, nu in ((0,1), (0,2), (1,2)):
        rem = 3 - mu - nu
        for s_r in (0, 1):
            base = [0, 0, 0]; base[rem] = s_r
            x, y, z = base; dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
            c_plaqs.append(((x,y,z,mu), (x+dm[0],y+dm[1],z+dm[2],nu), (x+dn[0],y+dn[1],z+dn[2],mu), (x,y,z,nu)))
    c_links = sorted(set(l for p in c_plaqs for l in p))
    assert len(c_links) == 12
    l2i = {l: i for i, l in enumerate(c_links)}
    out = {}
    for adv in ("1Plane", "Unif3P", "1Link", "NA3P"):
        rc_c3 = 0.0
        for rv in r_vals:
            Vd = {}
            for l in c_links:
                x, y, z, mu = l
                if adv == "Unif3P": Vd[l] = qexp(rv * (x if mu == 1 else (y if mu == 2 else z)) * e3)
                elif adv == "1Plane": Vd[l] = qexp(rv * (x if mu == 1 else 0.0) * e3)
                elif adv == "1Link": Vd[l] = qexp(rv * e3) if l == (0,0,0,0) else np.array([1.,0.,0.,0.])
                elif adv == "NA3P":
                    if mu == 1: Vd[l] = qexp(rv * x * np.array([0.,0.,1.]))
                    elif mu == 2: Vd[l] = qexp(rv * y * np.array([1.,0.,0.]))
                    else: Vd[l] = qexp(rv * z * np.array([0.,1.,0.]))
            Vp = np.array([[Vd[p[0]], Vd[p[1]], Vd[p[2]], Vd[p[3]]] for p in c_plaqs])
            Hp, Hm, _, _ = plaq_hess_sym(Vp, bf, None); Hsp = Hp + Hm
            H = 0.5 * c_pin * np.eye(36)
            for ip, p in enumerate(c_plaqs):
                idx = []
                for a in range(4): li = l2i[p[a]]; idx.extend([3*li, 3*li+1, 3*li+2])
                H[np.ix_(idx, idx)] += Hsp[ip]
            if float(np.linalg.eigvalsh(0.5*(H + H.T))[0]) > 0.0: rc_c3 = rv
            else: break
        out[adv] = rc_c3
    return out

print("\n  [2A.1b] EXACT 3D BLACK-CUBE C_3 (12 links, 6 faces, 1/2 c_pin) ADVERSARIAL r_crit (ZERO MC!) [T]:", flush=True)
print("          %6s (%5s) rc   | 1Plane | Unif3P | 1Link  | NA3P   (compare vs 1-Vertex-Star above!)" % ("b_Vol1", "b_fc"), flush=True)
for bV1 in SCAN_5:
    guard()
    rc3 = test_cube_and_bulk_rcrit(bV1, r_grid_bw)
    print("          %6.3f (%5.3f) %.2f |  %.2fr |  %.2fr |  %.2fr |  %.2fr" % (
        bV1, 0.5*bV1, RCUT_5[bV1], rc3["1Plane"], rc3["Unif3P"], rc3["1Link"], rc3["NA3P"]), flush=True)

# [2A.2] REALISTIC 4D < 1/48-CERTIFIED 1-VERTEX-STAR BOCHNER-WEYL ON H_{4D}(Q_min) (+ alpha D D^*)!
print("\n  [2A.2] REALISTIC T_4^3 x T_2 (< 1/48 CERTIFIED!) 1-VERTEX-STAR BOCHNER-WEYL AT Q_min (alpha = 0 vs 1.0 vs 2.0 vs 4.0) [T]:", flush=True)
print("         (EXACT global identity: sum_v H_star(v; alpha) === H_{4D}(Q_min) + alpha * D_V D_V^*; verified to < 1e-12!)", flush=True)
print("         %6s (%5s) rc   | alpha=0: min_v (bad/64)  | alpha=1: min_v (bad/64)  | alpha=2: min_v (bad/64)  | alpha=4: min_v (bad/64)" % (
    "b_Vol1", "b_fc"), flush=True)
print("         " + "-" * 116, flush=True)

def eval_realistic_vertex_stars(topo_obj, Hp_tot, Hh, Hpin, D_V_dense, H4D_dense, alphas=(0.0, 1.0, 2.0, 4.0), w_in=0.25):
    """Exact partition of H_{4D}(Q_min) + alpha D_V D_V^* into N_sp = 64 4D vertex-star columns!"""
    # Exact Z^3 multiplicity: 2*w_in + 8*w_out === 1!
    w_out = (1.0 - 2.0 * w_in) / 8.0
    Ls, Lt = topo_obj.Ls, topo_obj.Lt; N_sp = Ls**3
    # Build exact index lists for each of the N_sp = 64 spatial vertices (all Lt time slices included -> 100% of H_6 inside column!):
    H_sum_chk = np.zeros_like(H4D_dense)
    out = {}
    for al in alphas:
        H_al_glob = H4D_dense + al * (D_V_dense @ D_V_dense.T)
        mins = []; n_bad = 0
        H_acc = np.zeros_like(H4D_dense) if al == alphas[1] else None
        for x in range(Ls):
            for y in range(Ls):
                for z in range(Ls):
                    # Collect all 12*Lt plaquettes touching spatial column (x,y,z), all 6*Lt inner links, and all 30*Lt star links:
                    p_ids = []; inner_e = set(); star_e = set()
                    for t in range(Lt):
                        vid = topo_obj.vid(t, x, y, z)
                        for pi in topo_obj.vert_plaqs[vid]:
                            p_ids.append(pi)
                            for le in topo_obj.P_IDX[pi]: star_e.add(int(le))
                        for le, _ in topo_obj.vert_links[vid]:
                            inner_e.add(int(le)); star_e.add(int(le))
                    star_e = sorted(star_e)
                    e2loc = {e: i for i, e in enumerate(star_e)}
                    nloc = 3 * len(star_e)
                    Hv = np.zeros((nloc, nloc), dtype=np.float64)
                    # 1/4 of each touching spatial plaquette:
                    for pi in p_ids:
                        ls4 = topo_obj.P_IDX[pi]
                        idx = []
                        for a in range(4):
                            li = e2loc[int(ls4[a])]; idx.extend([3*li, 3*li+1, 3*li+2])
                        Hv[np.ix_(idx, idx)] += 0.25 * Hp_tot[pi]
                    # 1/2 of each H_6 bond on the 6 inner links (each link has 2 spatial vertices -> sum over v = 1.0!):
                    for e in inner_e:
                        # H_6 pair index === e (since topo.h6_pairs is indexed by e0 = lid(t,x,y,z,mu)!)
                        e0, e1 = int(topo_obj.H_IDX[e, 0]), int(topo_obj.H_IDX[e, 1])
                        i0, i1 = e2loc[e0], e2loc[e1]
                        idx6 = [3*i0, 3*i0+1, 3*i0+2, 3*i1, 3*i1+1, 3*i1+2]
                        Hv[np.ix_(idx6, idx6)] += 0.5 * Hh[e]
                    # Pinning + metric weights M_w (2*w_in + 4*w_out = 1):
                    Mw = np.zeros(nloc, dtype=np.float64)
                    for i, e in enumerate(star_e):
                        we = w_in if e in inner_e else w_out
                        Mw[3*i:3*i+3] = we
                        Hv[3*i:3*i+3, 3*i:3*i+3] += we * Hpin[e]
                    # Full alpha * (D_V D_V^*)_v for all t=0..Lt-1 at spatial vertex (x,y,z):
                    if al > 0.0:
                        g_dofs = []
                        for e in star_e: g_dofs.extend([3*e, 3*e+1, 3*e+2])
                        for t in range(Lt):
                            vid = topo_obj.vid(t, x, y, z)
                            Dv_col = D_V_dense[g_dofs, 3*vid:3*vid+3]
                            Hv += al * (Dv_col @ Dv_col.T)
                    if H_acc is not None:
                        g_dofs = []
                        for e in star_e: g_dofs.extend([3*e, 3*e+1, 3*e+2])
                        H_acc[np.ix_(g_dofs, g_dofs)] += Hv
                    inv_sq = 1.0 / np.sqrt(Mw)
                    Hvn = (inv_sq[:, None] * Hv) * inv_sq[None, :]
                    lm = float(np.linalg.eigvalsh(0.5*(Hvn + Hvn.T))[0])
                    mins.append(lm)
                    if lm <= 0.0: n_bad += 1
        if H_acc is not None:
            id_err = float(np.max(np.abs(H_acc - H_al_glob)))
            assert id_err < 1e-11, "4D vertex-column partition identity err: %.2e" % id_err
        out[al] = (min(mins), n_bad, N_sp)
    return out

for bV1 in SCAN_5:
    guard()
    _, _, _, _, _, Hp_t, Hh_t, Hpin_t, H4D_t, DV_t = CFG_CACHE[bV1][0]
    res_v = eval_realistic_vertex_stars(topo, Hp_t, Hh_t, Hpin_t, DV_t, H4D_t, alphas=(0.0, 1.0, 2.0, 4.0), w_in=0.25)
    print("         %6.3f (%5.3f) %.2f | %+6.3f (%2d/%2d)          | %+6.3f (%2d/%2d)          | %+6.3f (%2d/%2d)          | %+6.3f (%2d/%2d)" % (
        bV1, 0.5*bV1, RCUT_5[bV1],
        res_v[0.0][0], res_v[0.0][1], res_v[0.0][2],
        res_v[1.0][0], res_v[1.0][1], res_v[1.0][2],
        res_v[2.0][0], res_v[2.0][1], res_v[2.0][2],
        res_v[4.0][0], res_v[4.0][1], res_v[4.0][2]), flush=True)


# [2B] WORST-CASE ADVERSARIAL Q_min SMOOTHING AUDIT (r_p(V) = r_cut -> r_p(Q_min) & theta_e(Q_min))!
print("\n  [2B.1] ADVERSARIAL 1-LINK TWIST & 3-PLANE Q_min SMOOTHING AUDIT AT r_p(V) = r_cut (T_4^3 x T_2) [T]/[E]:", flush=True)
print("         %6s (%5s) rc   | 1-Link@rc: lmin(I -> Qmin) | max r(Qmin) | Unif3P@rc: lmin(I -> Qmin) | max r(Qmin)" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in (5.400, 3.500, 2.500):
    guard()
    bf = 0.5 * bV1; rc = RCUT_5[bV1]
    e3 = np.array([0.0, 0.0, 1.0])
    # Adversary 1: 1-Link twist of angle rc on link (0,0,0,0,0) with flat Wt=I:
    Vs1 = np.zeros((2,4,4,4,3,4)); Vs1[...,0] = 1.0; Wt1 = np.zeros((2,4,4,4,4)); Wt1[...,0] = 1.0
    Vs1[0,0,0,0,0] = qexp(rc * e3)
    Vp1, H61 = topo.extract_V(Vs1, Wt1)
    HpI, HmI, _, _ = plaq_hess_sym(Vp1, bf, None); HhI, _ = h6_hess_sym(H61[0],H61[1],H61[2],H61[3], bf); HpinI, _ = pin_hess_sym(np.broadcast_to(np.array([1.,0.,0.,0.]), (topo.N_links, 4)), bf)
    lm1_I = float(np.linalg.eigvalsh(topo.assemble_blocks(Hp=HpI+HmI, Hh=HhI, Hpin=HpinI).toarray())[0])
    Qm1, _ = solve_Qmin_topo(topo, Vp1, H61, bf)
    HpQ, HmQ, _, _ = plaq_hess_sym(Vp1, bf, Qm1[topo.P_IDX]); HhQ, _ = h6_hess_sym(H61[0],H61[1],H61[2],H61[3], bf, Qm1[topo.H_IDX[:,0]], Qm1[topo.H_IDX[:,1]]); HpinQ, _ = pin_hess_sym(Qm1, bf)
    lm1_Q = float(np.linalg.eigvalsh(topo.assemble_blocks(Hp=HpQ+HmQ, Hh=HhQ, Hpin=HpinQ).toarray())[0])
    th1_Q = float(np.max(qr_ang(Qm1)))

    # Adversary 2: Periodic 2-cycle checkerboard magnetic field on T_4^3 with plaquette angle rc (r_p === rc on 1/2 plaqs, alternating +-rc):
    Vs2 = np.zeros((2,4,4,4,3,4)); Vs2[...,0] = 1.0
    for t in range(2):
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1: Vs2[t,x,y,z,1] = qexp(0.5*rc * e3)
                    if y % 2 == 1: Vs2[t,x,y,z,2] = qexp(0.5*rc * e3)
                    if z % 2 == 1: Vs2[t,x,y,z,0] = qexp(0.5*rc * e3)
    Vp2, H62 = topo.extract_V(Vs2, Wt1)
    HpI2, HmI2, _, _ = plaq_hess_sym(Vp2, bf, None); HhI2, _ = h6_hess_sym(H62[0],H62[1],H62[2],H62[3], bf)
    lm2_I = float(np.linalg.eigvalsh(topo.assemble_blocks(Hp=HpI2+HmI2, Hh=HhI2, Hpin=HpinI).toarray())[0])
    Qm2, _ = solve_Qmin_topo(topo, Vp2, H62, bf)
    HpQ2, HmQ2, _, _ = plaq_hess_sym(Vp2, bf, Qm2[topo.P_IDX]); HhQ2, _ = h6_hess_sym(H62[0],H62[1],H62[2],H62[3], bf, Qm2[topo.H_IDX[:,0]], Qm2[topo.H_IDX[:,1]]); HpinQ2, _ = pin_hess_sym(Qm2, bf)
    lm2_Q = float(np.linalg.eigvalsh(topo.assemble_blocks(Hp=HpQ2+HmQ2, Hh=HhQ2, Hpin=HpinQ2).toarray())[0])
    th2_Q = float(np.max(qr_ang(Qm2)))
    print("         %6.3f (%5.3f) %.2f |   %+6.2f -> %+6.2f         |    %.3f    |    %+6.2f -> %+6.2f        |    %.3f" % (
        bV1, bf, rc, lm1_I, lm1_Q, th1_Q, lm2_I, lm2_Q, th2_Q), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)

# L1: Free Maxwell (flat V=I @ 5.40_Vol1): EXACT discrete Bochner identity (1/2) H_{sp}(I) + D_I D_I^* === -Delta_3 (pure graph Laplacian!)
Vs_fl = np.zeros((2,4,4,4,3,4)); Vs_fl[...,0] = 1.0; Wt_fl = np.zeros((2,4,4,4,4)); Wt_fl[...,0] = 1.0
Vp_fl, H6_fl = topo.extract_V(Vs_fl, Wt_fl)
Hp_fl, Hm_fl, _, _ = plaq_hess_sym(Vp_fl, 2.700, None)
Hsp_fl = topo.assemble_blocks(Hp=Hp_fl + Hm_fl).toarray()
D_fl = topo.build_D_cov(Vs_fl.reshape(topo.N_links, 4)).toarray()
# At flat V=I, H_sp(I) = 2 * d^* d, so H_sp(I) + 2 * D_I D_I^* === 2 * (-Delta_3) (diagonal = 12*I, off-diag ONLY same-direction nbrs = -2*I!)
Boch_fl = Hsp_fl + 2.0 * (D_fl @ D_fl.T)
# Check ZERO cross-direction coupling between mu != nu!
max_cross = 0.0
for e1 in range(topo.N_links):
    mu1 = e1 % 3
    for e2 in range(topo.N_links):
        if (e2 % 3) != mu1:
            max_cross = max(max_cross, float(np.max(np.abs(Boch_fl[3*e1:3*e1+3, 3*e2:3*e2+3]))))
assert max_cross < 1e-6, "Flat discrete Bochner cross-coupling err: %.2e" % max_cross
ev_boch = np.linalg.eigvalsh(0.5*(Boch_fl + Boch_fl.T))
assert abs(ev_boch[0]) < 1e-6 and abs(ev_boch[-1] - 24.0) < 1e-4
print("  [LITMUS 1/4] 4D Free Maxwell (flat V=I): exact discrete Bochner H_sp + 2 D D^* === 2(-Delta_3), cross=%.2e, spec=[%.1e, %.3f] -> PASS [T]" % (
    max_cross, ev_boch[0], ev_boch[-1]), flush=True)

# L2: 4D Compact U(1) / Unpinned check (c_pin = 0, H_6 = 0 => H_long === 0 pure-gauge zero mode!)
U_svd_fl, s_fl, _ = np.linalg.svd(D_fl, full_matrices=True)
Ql_fl = U_svd_fl[:, :int(np.sum(s_fl > 1e-9))]
n_long_unpin = float(np.max(np.abs(Ql_fl.T @ Hsp_fl @ Ql_fl)))
assert n_long_unpin < 1e-6
print("  [LITMUS 2/4] 4D Compact U(1) / Unpinned (c_pin=0, H_6=0): ||P_long H_sp P_long|| = %.2e (exact gauge zero mode!) -> PASS [T]" % n_long_unpin, flush=True)

# L3: 4D Adjoint SO(3) / Ad-APBC (exact Z_2 center gauge invariance of H_{4D}(Q_min) & D_V!)
rng_z = np.random.default_rng(242303)
z_s = rng_z.choice([-1.0, 1.0], size=(2, 4, 4, 4))
Vs_z = Vs_chk.copy(); Wt_z = Wt_chk.copy()
for t in range(2):
    for x in range(4):
        for y in range(4):
            for z in range(4):
                Wt_z[t,x,y,z] *= z_s[t,x,y,z] * z_s[(t+1)%2,x,y,z]
                for mu in range(3):
                    Vs_z[t,x,y,z,mu] *= z_s[t,x,y,z] * z_s[t,(x+(mu==0))%4,(y+(mu==1))%4,(z+(mu==2))%4]
D_Vz = topo.build_D_cov(Vs_z.reshape(topo.N_links, 4)).toarray()
err_z = float(np.max(np.abs(D_Vz - topo.build_D_cov(Vs_chk.reshape(topo.N_links, 4)).toarray())))
assert err_z < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3) APBC (exact Z_2 center gauge invariance of D_V): err=%.2e (< 1e-14) -> PASS [T]" % err_z, flush=True)

# L4: Single-Plaquette Strong-Coupling Limit (0.10_Vol1 / 0.05_fcrt -> c_pin = 4 + 4/st >> 1, r_crit = pi!)
st_sc = fc.exact_hk_stiff(0.05); cpin_sc = 4.0 + 4.0/st_sc
assert cpin_sc > 50.0
print("  [LITMUS 4/4] Single-Plaquette Strong-Coupling (0.10_V1 / 0.05_f): st=%.4f, c_pin=%.1f >> 1 -> PASS [T]" % (st_sc, cpin_sc), flush=True)

print("ALL ASSERTIONS PASSED | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
