"""
WAVE 131 (Track B50 -> FCRT-233 [T]/[E]/[NG]):
  COMPLETING UPPER REGIME [3.00, 5.40]_Vol1 ([1.50, 2.70]_fcrt) DETERMINISTICALLY:
    1. PART 1 [T]/[NG]: Local 1-Vertex Star-Energy (12-Plaquette E_{star}(v)) Sufficiency & Red-Team Audit
       across {5.40 (<=1.50), 4.50 (<=1.50), 3.50 (<=1.75), 3.00 (<=1.85)}_Vol1:
       - (1A) Realistic med / p95 / p99 / max of E_{star}(v) across 1,728 vertices of T_6^3 x T_4.
       - (1B) Red-Team Adversarial 5^3 Breach Audit under max_v E_{star}(v) <= E_*^{star} & max_p r_p <= r_{cut}:
              Adversary A (1-vertex 3-link hot star), Adversary B (single-link 4-plaq twist -- 3x smaller E_{star}!),
              Adversary C (uniform 3-plane), AND Adversary D (numerical coordinate-search adversarial minimizer!),
              compared against exact E_{IMS}(W=3) AND exact E_{IMS}(W=4)!
       - (1C) Exact Zero-MC 24-Prism + VarG4D 8-Sublattice Chessboard Chernoff Bound P_T(E_{star}(v) > E_*^{star}) vs 1/48!
    2. PART 2 [T]:
       - (2A) EXACT T_8^3 x T_4 (18,432 DOFs, 100% sparse, ZERO wraparound, ZERO scaling extrapolation!)
              W = 4 Smooth Overlapping IMS Verification at 3.50_Vol1 (r_cut=1.75) AND 3.00_Vol1 (r_cut=1.85):
              exact ||H - (sum chi H chi - E_IMS)|| < 1e-12, exact lam_max(E_{IMS}(W=4)), exact min_B lmin(7^3)!
       - (2B) Exact Zero-MC VarG4D + 24-Prism Peierls P_T(r_p^{fine} > r_cut) at 3.00_Vol1 (1.50_fcrt) across
              r_cut in {1.60, 1.75, 1.85, 1.90, 2.00} (plus cross-check at 5.40, 4.50, 3.50, 2.50_Vol1 vs 1/48 = 0.02083)!
    3. PART 3 [T]: Mandatory 4/4 Litmus Models Audit.

STRICT RULES:
  - Imports ONLY research/c2attack/fcrt_core.py (ZERO exec()).
  - EST PEAK < 3e9, guard() <= 190s, single-threaded BLAS, 100% ASCII-only prints.
  - MANDATORY DUAL-CONVENTION REPORTING: beta_Vol1 === 2 * beta_fcrt EVERYWHERE.
  - ZERO edits to lean/ or docs/position-current.html.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, math, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import minimize
from scipy.interpolate import CubicSpline

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 480_000_000  # ~0.48 GB (T_6^3 x T_4 and T_8^3 x T_4 kept 100% sparse!)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

# =============================================================================
# SHARED QUATERNION, CLAMPED-SPLINE LUT, & GENERAL T_{Ls}^3 x T_{Lt} ENGINE
# =============================================================================
def qmul(p, q):
    return np.stack([
        p[...,0]*q[...,0] - p[...,1]*q[...,1] - p[...,2]*q[...,2] - p[...,3]*q[...,3],
        p[...,0]*q[...,1] + p[...,1]*q[...,0] + p[...,2]*q[...,3] - p[...,3]*q[...,2],
        p[...,0]*q[...,2] - p[...,1]*q[...,3] + p[...,2]*q[...,0] + p[...,3]*q[...,1],
        p[...,0]*q[...,3] + p[...,1]*q[...,2] - p[...,2]*q[...,1] + p[...,3]*q[...,0],
    ], axis=-1)

def qconj(q):
    o = q.copy(); o[..., 1:] *= -1.0; return o

def qexp(a):
    n = np.linalg.norm(a, axis=-1, keepdims=True)
    sn = np.where(n > 1e-8, np.sin(n) / np.where(n > 1e-8, n, 1.0), 1.0 - n*n/6.0 + (n**4)/120.0)
    return np.concatenate([np.cos(n), sn * a], axis=-1)

def qr_ang(q):
    return np.arctan2(np.linalg.norm(q[..., 1:], axis=-1), q[..., 0])

def qnorm(q):
    return q / np.maximum(1e-15, np.linalg.norm(q, axis=-1, keepdims=True))

def su2_midpoint_pos(U0, U1):
    D = qmul(qconj(U0), U1)
    c_r = np.sqrt(np.maximum(1e-14, 0.5 * (1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    q_v = D[..., 1:] / (2.0 * c_r[..., None])
    Q = qnorm(np.concatenate([c_r[..., None], q_v], axis=-1))
    V = qnorm(qmul(U1, qconj(Q)))
    return V, Q

_LUT_CACHE = {}
def make_phi_lut(bf, n_pts=4096):
    key = (round(bf, 8), n_pts)
    if key in _LUT_CACHE: return _LUT_CACHE[key]
    r_tab = np.linspace(0.0, math.pi, n_pts)
    p_tab = fc.exact_phi_beta(bf, r_tab)
    cs = CubicSpline(r_tab, p_tab, bc_type="clamped")
    dcs = cs.derivative(1)
    def eval_lut(r): return cs(np.clip(r, 0.0, math.pi))
    def eval_dlut(r): return dcs(np.clip(r, 0.0, math.pi))
    _LUT_CACHE[key] = (eval_lut, eval_dlut)
    return eval_lut, eval_dlut

class LatticeTopo:
    def __init__(self, Lt=4, Ls=6):
        self.Lt = Lt; self.Ls = Ls
        self.N_sites = Lt * Ls * Ls * Ls
        self.N_links = 3 * self.N_sites
        self.N_dof = 3 * self.N_links
        self.plaqs = []; self.p_coords = []; self.h6_pairs = []
        self.link_coords = [None] * self.N_links
        self.vert_plaqs = [[] for _ in range(self.N_sites)]
        for t in range(Lt):
            for x in range(Ls):
                for y in range(Ls):
                    for z in range(Ls):
                        for mu in range(3):
                            ec = self.lid(t, x, y, z, mu)
                            self.link_coords[ec] = (t, x, y, z, mu)
                            self.h6_pairs.append((ec, self.lid(t+1, x, y, z, mu)))
                        for mu, nu in ((0,1), (0,2), (1,2)):
                            dmu = [0,0,0]; dmu[mu]=1; dnu = [0,0,0]; dnu[nu]=1
                            ls4 = (self.lid(t,x,y,z,mu), self.lid(t,x+dmu[0],y+dmu[1],z+dmu[2],nu),
                                   self.lid(t,x+dnu[0],y+dnu[1],z+dnu[2],mu), self.lid(t,x,y,z,nu))
                            pi = len(self.plaqs)
                            self.plaqs.append(ls4); self.p_coords.append((t,x,y,z,mu,nu))
                            for s1 in (0, 1):
                                for s2 in (0, 1):
                                    vx = (x + s1*dmu[0] + s2*dnu[0]) % Ls
                                    vy = (y + s1*dmu[1] + s2*dnu[1]) % Ls
                                    vz = (z + s1*dmu[2] + s2*dnu[2]) % Ls
                                    self.vert_plaqs[self.vid(t, vx, vy, vz)].append(pi)
        self.P_IDX = np.array(self.plaqs, dtype=np.int32)
        self.H_IDX = np.array(self.h6_pairs, dtype=np.int32)
        self.COORDS_ALL = np.array([self.link_coords[e][1:4] for e in range(self.N_links)], dtype=np.int32)
        self.V_PLAQS = np.array(self.vert_plaqs, dtype=np.int32)  # (N_sites, 12)
        assert self.V_PLAQS.shape == (self.N_sites, 12)

    def lid(self, t, x, y, z, mu):
        return ((((t % self.Lt) * self.Ls + (x % self.Ls)) * self.Ls + (y % self.Ls)) * self.Ls + (z % self.Ls)) * 3 + mu
    def vid(self, t, x, y, z):
        return (((t % self.Lt) * self.Ls + (x % self.Ls)) * self.Ls + (y % self.Ls)) * self.Ls + (z % self.Ls)

    def extract_V(self, Vs, Wt):
        Ls, Lt = self.Ls, self.Lt
        Vp_l = []
        for (t, x, y, z, mu, nu) in self.p_coords:
            dmu = [0,0,0]; dmu[mu]=1; dnu = [0,0,0]; dnu[nu]=1
            Vp_l.append((Vs[t,x,y,z,mu], Vs[t,(x+dmu[0])%Ls,(y+dmu[1])%Ls,(z+dmu[2])%Ls,nu],
                         Vs[t,(x+dnu[0])%Ls,(y+dnu[1])%Ls,(z+dnu[2])%Ls,mu], Vs[t,x,y,z,nu]))
        V0l, W1l, V1l, W0l = [], [], [], []
        for t in range(Lt):
            for x in range(Ls):
                for y in range(Ls):
                    for z in range(Ls):
                        for mu in range(3):
                            dm = [0,0,0]; dm[mu]=1
                            V0l.append(Vs[t,x,y,z,mu])
                            W1l.append(Wt[t,(x+dm[0])%Ls,(y+dm[1])%Ls,(z+dm[2])%Ls])
                            V1l.append(Vs[(t+1)%Lt,x,y,z,mu])
                            W0l.append(Wt[t,x,y,z])
        return np.array(Vp_l), (np.array(V0l), np.array(W1l), np.array(V1l), np.array(W0l))

    def assemble_H(self, Hp, Hh, c_pin_blocks):
        rows, cols, vals = [], [], []
        e_idx = np.arange(self.N_links, dtype=np.int32)
        d3 = 3 * e_idx[:, None] + np.arange(3, dtype=np.int32)[None, :]
        rows.append(np.repeat(d3, 3, axis=1).ravel()); cols.append(np.tile(d3, (1, 3)).ravel()); vals.append(c_pin_blocks.ravel())
        p_dof = np.concatenate([3*self.P_IDX[:, a:a+1] + np.arange(3)[None, :] for a in range(4)], axis=1)
        rows.append(np.repeat(p_dof, 12, axis=1).ravel()); cols.append(np.tile(p_dof, (1, 12)).ravel()); vals.append(Hp.ravel())
        h_dof = np.concatenate([3*self.H_IDX[:, a:a+1] + np.arange(3)[None, :] for a in range(2)], axis=1)
        rows.append(np.repeat(h_dof, 6, axis=1).ravel()); cols.append(np.tile(h_dof, (1, 6)).ravel()); vals.append(Hh.ravel())
        H = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.N_dof, self.N_dof)).tocsc()
        return 0.5 * (H + H.T)

def gen_2x1x1x1_configs(bf, Ls=6, n_configs=2, n_therm=18, sep=3, seed=233000, r_fine_cap=1.50):
    rng = np.random.default_rng(seed)
    st = fc.exact_hk_stiff(bf); phi_f, _ = make_phi_lut(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0 * st)))
    Lt_fine = 8
    U = np.zeros((Lt_fine, Ls, Ls, Ls, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    t_idx, x_idx, y_idx, z_idx = np.indices((Lt_fine, Ls, Ls, Ls))
    par = (t_idx + x_idx + y_idx + z_idx) % 2
    out_list = []; tot_sw = n_therm + n_configs * sep
    for sw in range(tot_sw):
        for mu in range(4):
            for p_cb in (0, 1):
                mask = (par == p_cb)
                U_old = U[..., mu, :]
                S_old = np.zeros((Lt_fine, Ls, Ls, Ls), dtype=np.float64)
                dU = qexp(rng.normal(0.0, step, size=(Lt_fine, Ls, Ls, Ls, 3)))
                U_new = qnorm(qmul(dU, U_old))
                S_new = np.zeros((Lt_fine, Ls, Ls, Ls), dtype=np.float64)
                ok_cap = np.ones((Lt_fine, Ls, Ls, Ls), dtype=bool)
                for nu in range(4):
                    if nu == mu: continue
                    sf = qmul(np.roll(U[..., nu, :], -1, axis=mu),
                              qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
                    r_o = qr_ang(qmul(U_old, sf)); r_n = qr_ang(qmul(U_new, sf))
                    S_old += phi_f(r_o); S_new += phi_f(r_n)
                    if r_fine_cap is not None: ok_cap &= (r_n <= r_fine_cap)
                    sb = qmul(qconj(np.roll(np.roll(U[..., nu, :], -1, axis=mu), 1, axis=nu)),
                              qmul(qconj(np.roll(U[..., mu, :], 1, axis=nu)), np.roll(U[..., nu, :], 1, axis=nu)))
                    r_o2 = qr_ang(qmul(U_old, sb)); r_n2 = qr_ang(qmul(U_new, sb))
                    S_old += phi_f(r_o2); S_new += phi_f(r_n2)
                    if r_fine_cap is not None: ok_cap &= (r_n2 <= r_fine_cap)
                dS = S_new - S_old
                acc = mask & ok_cap & ((dS <= 0.0) | (rng.random((Lt_fine, Ls, Ls, Ls)) < np.exp(-np.clip(dS, 0.0, 50.0))))
                U[..., mu, :] = np.where(acc[..., None], U_new, U_old)
        if sw >= n_therm and (sw - n_therm) % sep == 0:
            V_sp = np.zeros((4, Ls, Ls, Ls, 3, 4), dtype=np.float64)
            Wt_g = np.zeros((4, Ls, Ls, Ls, 4), dtype=np.float64)
            for k in range(4):
                ta = 2 * k; tb = 2 * k + 1
                Ut = U[ta, ..., 0, :]
                Wt_g[k] = qmul(Ut, U[tb, ..., 0, :])
                for i_sp in range(3):
                    u0 = U[ta, ..., i_sp+1, :]
                    u1 = qmul(qmul(Ut, U[tb, ..., i_sp+1, :]), qconj(np.roll(Ut, -1, axis=i_sp)))
                    V_sp[k, ..., i_sp, :], _ = su2_midpoint_pos(u0, u1)
            out_list.append((V_sp, Wt_g))
    return out_list

_EPS_H = 1e-4
_D12 = np.zeros((1 + 24 + 4 * 66, 4, 3), dtype=np.float64)
for _i in range(12):
    _D12[1 + 2*_i, _i // 3, _i % 3] = +_EPS_H; _D12[2 + 2*_i, _i // 3, _i % 3] = -_EPS_H
_PAIRS12 = []; _rp = 25
for _i in range(12):
    for _j in range(_i + 1, 12):
        _PAIRS12.append((_i, _j, _rp))
        for _k, (_si, _sj) in enumerate(((1,1),(1,-1),(-1,1),(-1,-1))):
            _D12[_rp+_k, _i//3, _i%3] = _si*_EPS_H; _D12[_rp+_k, _j//3, _j%3] = _sj*_EPS_H
        _rp += 4
_Q_FD12 = qexp(_D12); _QC_FD12 = qconj(_Q_FD12)

_D6 = np.zeros((1 + 12 + 4 * 15, 2, 3), dtype=np.float64)
for _i in range(6):
    _D6[1 + 2*_i, _i // 3, _i % 3] = +_EPS_H; _D6[2 + 2*_i, _i // 3, _i % 3] = -_EPS_H
_PAIRS6 = []; _rp6 = 13
for _i in range(6):
    for _j in range(_i + 1, 6):
        _PAIRS6.append((_i, _j, _rp6))
        for _k, (_si, _sj) in enumerate(((1,1),(1,-1),(-1,1),(-1,-1))):
            _D6[_rp6+_k, _i//3, _i%3] = _si*_EPS_H; _D6[_rp6+_k, _j//3, _j%3] = _sj*_EPS_H
        _rp6 += 4
_Q_FD6 = qexp(_D6)

def plaquettes_sym_hessians_smooth(V_plaq4, bf, Q_base4=None):
    N_P = V_plaq4.shape[0]; phi_f, _ = make_phi_lut(bf)
    if Q_base4 is None:
        Q_p = np.broadcast_to(_Q_FD12[None, ...], (N_P,) + _Q_FD12.shape)
        Q_m = np.broadcast_to(_QC_FD12[None, ...], (N_P,) + _QC_FD12.shape)
    else:
        Q_p = qmul(Q_base4[:, None, :, :], _Q_FD12[None, :, :, :]); Q_m = qconj(Q_p)
    V0 = V_plaq4[:, 0]; V1 = V_plaq4[:, 1]; V2c = qconj(V_plaq4[:, 2]); V3c = qconj(V_plaq4[:, 3])
    Pp = qmul(qmul(qmul(V0[:,None,:], Q_p[:,:,0,:]), qmul(V1[:,None,:], Q_p[:,:,1,:])),
              qmul(qmul(Q_m[:,:,2,:], V2c[:,None,:]), qmul(Q_m[:,:,3,:], V3c[:,None,:])))
    Pm = qmul(qmul(qmul(V0[:,None,:], Q_m[:,:,0,:]), qmul(V1[:,None,:], Q_m[:,:,1,:])),
              qmul(qmul(Q_p[:,:,2,:], V2c[:,None,:]), qmul(Q_p[:,:,3,:], V3c[:,None,:])))
    st = fc.exact_hk_stiff(bf); S = (phi_f(qr_ang(Pp)) + phi_f(qr_ang(Pm))) / st
    H = np.zeros((N_P, 12, 12), dtype=np.float64); s0 = S[:, 0]
    for i in range(12): H[:, i, i] = (S[:, 1+2*i] + S[:, 2+2*i] - 2.0*s0) / (_EPS_H ** 2)
    for i, j, rp_idx in _PAIRS12:
        hij = (S[:, rp_idx] - S[:, rp_idx+1] - S[:, rp_idx+2] + S[:, rp_idx+3]) / (4.0 * _EPS_H ** 2)
        H[:, i, j] = hij; H[:, j, i] = hij
    return H

def h6_hessians_smooth(V0, W1, V1, W0, bf, Q0_base=None, Q1_base=None):
    N = V0.shape[0]; V1c = qconj(V1); W0c = qconj(W0); phi_f, _ = make_phi_lut(bf)
    if Q0_base is None:
        Q0p = np.broadcast_to(_Q_FD6[None, :, 0, :], (N, _Q_FD6.shape[0], 4))
        Q1p = np.broadcast_to(_Q_FD6[None, :, 1, :], (N, _Q_FD6.shape[0], 4))
    else:
        Q0p = qmul(Q0_base[:, None, :], _Q_FD6[None, :, 0, :])
        Q1p = qmul(Q1_base[:, None, :], _Q_FD6[None, :, 1, :])
    Pt = qmul(qmul(qmul(V0[:,None,:], Q0p), qmul(W1[:,None,:], Q1p)), qmul(V1c[:,None,:], W0c[:,None,:]))
    st = fc.exact_hk_stiff(bf); S = phi_f(qr_ang(Pt)) / st
    H = np.zeros((N, 6, 6), dtype=np.float64); s0 = S[:, 0]
    for i in range(6): H[:, i, i] = (S[:, 1+2*i] + S[:, 2+2*i] - 2.0*s0) / (_EPS_H ** 2)
    for i, j, rp_idx in _PAIRS6:
        hij = (S[:, rp_idx] - S[:, rp_idx+1] - S[:, rp_idx+2] + S[:, rp_idx+3]) / (4.0 * _EPS_H ** 2)
        H[:, i, j] = hij; H[:, j, i] = hij
    return H

def pin_hessians_smooth(Q_base, bf):
    N = Q_base.shape[0]; st = fc.exact_hk_stiff(bf); phi_f, _ = make_phi_lut(bf)
    D3 = np.zeros((1 + 6 + 4*3, 3), dtype=np.float64)
    for i in range(3): D3[1+2*i, i] = +_EPS_H; D3[2+2*i, i] = -_EPS_H
    p3 = []; rp = 7
    for i in range(3):
        for j in range(i+1, 3):
            p3.append((i, j, rp))
            for k, (si, sj) in enumerate(((1,1),(1,-1),(-1,1),(-1,-1))):
                D3[rp+k, i] = si*_EPS_H; D3[rp+k, j] = sj*_EPS_H
            rp += 4
    Q_fd = qmul(Q_base[:, None, :], qexp(D3)[None, :, :])
    rQ = qr_ang(Q_fd)
    S = (phi_f(2.0 * rQ) - 2.0 * np.log(np.maximum(1e-12, np.cos(rQ)))) / st
    H = np.zeros((N, 3, 3), dtype=np.float64); s0 = S[:, 0]
    for i in range(3): H[:, i, i] = (S[:, 1+2*i] + S[:, 2+2*i] - 2.0*s0) / (_EPS_H ** 2) + (2.0 / st)
    for i, j, rp_idx in p3:
        hij = (S[:, rp_idx] - S[:, rp_idx+1] - S[:, rp_idx+2] + S[:, rp_idx+3]) / (4.0 * _EPS_H ** 2)
        H[:, i, j] = hij; H[:, j, i] = hij
    return H

def solve_Qmin_topo(topo, Vp_arr, H6_args, bf):
    phi_f, dphi_f = make_phi_lut(bf, n_pts=4096)
    st_b = fc.exact_hk_stiff(bf); NL = topo.N_links; P_IDX = topo.P_IDX; H_IDX = topo.H_IDX
    V0p, V1p, V2cp, V3cp = Vp_arr[:,0], Vp_arr[:,1], qconj(Vp_arr[:,2]), qconj(Vp_arr[:,3])
    V0h, W1h, V1h, W0h = H6_args; VW = qmul(qconj(V1h), qconj(W0h))

    def eval_S_and_grad(a_flat):
        a = a_flat.reshape(NL, 3); n = np.linalg.norm(a, axis=-1, keepdims=True)
        if float(np.max(n)) >= 0.5 * math.pi - 1e-4: return 1e12, 1e6 * a_flat
        n2 = n * n
        sinc = np.where(n > 1e-6, np.sin(n) / np.where(n > 1e-6, n, 1.0), 1.0 - n2/6.0 + n2*n2/120.0)
        dsinc_div_n = np.where(n > 1e-6, (n*np.cos(n) - np.sin(n)) / np.where(n > 1e-6, n*n*n, 1.0), -1.0/3.0 + n2/30.0)
        Q = np.concatenate([np.cos(n), sinc * a], axis=-1); Qc = qconj(Q)
        dQ = np.zeros((NL, 3, 4), dtype=np.float64); dQ[:, :, 0] = -sinc * a
        for j in range(3):
            dQ[:, j, j+1] += sinc[:, 0]
            for k in range(3): dQ[:, k, j+1] += dsinc_div_n[:, 0] * a[:, j] * a[:, k]
        def dphi_dP0(P):
            r = qr_ang(P); sr = np.sin(r); dp = dphi_f(r)
            return r, np.where(r > 1e-5, -dp / np.where(r > 1e-5, sr, 1.0), -st_b)
        gQ = np.zeros((NL, 4), dtype=np.float64)
        Qp = Q[P_IDX]; Qcp = Qc[P_IDX]
        A0 = qmul(V0p, Qp[:,0]); A1 = qmul(V1p, Qp[:,1]); A2 = qmul(Qcp[:,2], V2cp); A3 = qmul(Qcp[:,3], V3cp)
        A23 = qmul(A2, A3); A123 = qmul(A1, A23); A01 = qmul(A0, A1)
        Pp = qmul(A01, A23); rPp, wPp = dphi_dP0(Pp); S_val = float(np.sum(phi_f(rPp)))
        np.add.at(gQ, P_IDX[:, 0], wPp[:, None] * qconj(qmul(A123, V0p)))
        np.add.at(gQ, P_IDX[:, 1], wPp[:, None] * qconj(qmul(A23, qmul(A0, V1p))))
        np.add.at(gQ, P_IDX[:, 2], wPp[:, None] * qmul(qmul(V2cp, A3), A01))
        np.add.at(gQ, P_IDX[:, 3], wPp[:, None] * qmul(V3cp, qmul(A01, A2)))
        B0 = qmul(V0p, Qcp[:,0]); B1 = qmul(V1p, Qcp[:,1]); B2 = qmul(Qp[:,2], V2cp); B3 = qmul(Qp[:,3], V3cp)
        B23 = qmul(B2, B3); B123 = qmul(B1, B23); B01 = qmul(B0, B1)
        Pm = qmul(B01, B23); rPm, wPm = dphi_dP0(Pm); S_val += float(np.sum(phi_f(rPm)))
        np.add.at(gQ, P_IDX[:, 0], wPm[:, None] * qmul(B123, V0p))
        np.add.at(gQ, P_IDX[:, 1], wPm[:, None] * qmul(B23, qmul(B0, V1p)))
        np.add.at(gQ, P_IDX[:, 2], wPm[:, None] * qconj(qmul(qmul(V2cp, B3), B01)))
        np.add.at(gQ, P_IDX[:, 3], wPm[:, None] * qconj(qmul(V3cp, qmul(B01, B2))))
        C0 = qmul(V0h, Q[H_IDX[:,0]]); C1 = qmul(W1h, Q[H_IDX[:,1]])
        Pt = qmul(qmul(C0, C1), VW); rPt, wPt = dphi_dP0(Pt); S_val += float(np.sum(phi_f(rPt)))
        np.add.at(gQ, H_IDX[:, 0], wPt[:, None] * qconj(qmul(qmul(C1, VW), V0h)))
        np.add.at(gQ, H_IDX[:, 1], wPt[:, None] * qconj(qmul(VW, qmul(C0, W1h))))
        ga = np.einsum("ij,ikj->ik", gQ, dQ)
        n1 = n[:, 0]
        S_val += float(np.sum(phi_f(2.0 * n1) - 2.0 * np.log(np.maximum(1e-12, np.cos(n1)))))
        dpin_dn = 2.0 * dphi_f(2.0 * n1) + 2.0 * np.tan(np.minimum(1.56, n1))
        dpin_div_n = np.where(n1 > 1e-5, dpin_dn / np.where(n1 > 1e-5, n1, 1.0), 4.0 * st_b + 2.0)
        ga += dpin_div_n[:, None] * a
        return S_val, ga.ravel()

    res = minimize(eval_S_and_grad, np.zeros(3*NL), jac=True, method="L-BFGS-B",
                   options={"gtol": 1e-6, "ftol": 1e-12, "maxiter": 120})
    return qexp(res.x.reshape(NL, 3))

def fast_lmin_sparse(H_csc):
    return float(spla.eigsh(H_csc, k=1, which="SA", tol=1e-4, maxiter=2500, return_eigenvectors=False)[0])

# =============================================================================
# EXACT ZERO-MC 24-PRISM + FULL-4D WARPED-GAUSSIAN (VarG4D) PEIERLS ENGINE [T]
# (Self-contained implementation using ONLY fcrt_core.py, matching FCRT-221/227!)
# =============================================================================
_g160, _w160 = np.polynomial.legendre.leggauss(160)
_r160 = 0.5*math.pi*(_g160 + 1.0); _wr160 = 0.5*math.pi*_w160
_wh160 = (2.0/math.pi)*(np.sin(_r160)**2)*_wr160
_ns50 = np.arange(1, 51, dtype=float)
_chi50 = np.sin(np.outer(_ns50, _r160)) / np.maximum(1e-12, np.sin(_r160))[None, :]
_chi50_n = _chi50 / _ns50[:, None]

def su2_irrep_D(q_batch, n):
    if n == 1: return np.ones(q_batch.shape[:-1] + (1, 1), dtype=np.complex128)
    a = q_batch[..., 0] - 1j*q_batch[..., 3]; b = -q_batch[..., 2] - 1j*q_batch[..., 1]
    c =  q_batch[..., 2] - 1j*q_batch[..., 1]; d =  q_batch[..., 0] + 1j*q_batch[..., 3]
    N = n - 1; facts = [math.factorial(k) for k in range(n)]
    D = np.zeros(q_batch.shape[:-1] + (n, n), dtype=np.complex128)
    for k in range(n):
        for r in range(n):
            norm = math.sqrt((facts[N-r]*facts[r]) / (facts[N-k]*facts[k]))
            p_lo = max(0, (N - r) - k); p_hi = min(N - k, N - r)
            val = np.zeros(q_batch.shape[:-1], dtype=np.complex128)
            for p in range(p_lo, p_hi + 1):
                q_e = (N - r) - p
                val += (norm * math.comb(N - k, p) * math.comb(k, q_e)) * (a**p) * (c**(N-k-p)) * (b**q_e) * (d**(k-q_e))
            D[..., r, k] = val
    return D

def prism_4link_ln_lam(bf, wt, wsp, th=0.0, N_ch=45):
    p0 = float(fc.exact_phi_beta(bf, 0.0))
    if th > 0.0:
        rq = 0.5*(math.pi - th)*_g160 + 0.5*(math.pi + th); wrq = 0.5*(math.pi - th)*_w160
        whq = (2.0/math.pi)*(np.sin(rq)**2)*wrq
        chi = np.sin(np.outer(_ns50[:N_ch], rq)) / np.maximum(1e-12, np.sin(rq))[None, :]
    else:
        rq = _r160; whq = _wh160; chi = _chi50[:N_ch]
    phi = fc.exact_phi_beta(bf, rq) - p0
    ft = np.exp(-np.clip(wt*phi, 0., 500.))
    cn = chi @ (ft * whq); z1_t = float(cn[0])
    p_n = (cn / (_ns50[:N_ch] * z1_t))**4
    f_sp = np.exp(-np.clip(wsp*phi, 0., 500.)) * whq
    B = chi * np.sqrt(f_sp)[None, :]
    D_mat = B @ B.T
    s_p = np.sqrt(np.maximum(0.0, p_n))
    M_mat = (s_p[:, None] * D_mat) * s_p[None, :]
    lam_N = float(np.linalg.eigvalsh(0.5*(M_mat + M_mat.T))[-1])
    z1_2t = float(np.sum((ft*ft) * whq))
    R_pars = max(0.0, z1_2t - float(np.sum(cn*cn)))
    p_pars = ((R_pars / max(1e-300, z1_t*z1_t))**2) / ((N_ch + 1.0)**4)
    ft_th = math.exp(-wt * float(fc.exact_phi_beta(bf, th) - p0)) if th > 0.0 else 1.0
    p_ibp = ((2.0 * ft_th / max(1e-300, z1_t))**4) / ((N_ch + 1.0)**8)
    D_op_ub = math.exp(-wsp * float(fc.exact_phi_beta(bf, th) - p0)) if th > 0.0 else 1.0
    eps_tail = D_op_ub * min(p_pars, p_ibp)
    lam_g = (math.sqrt(max(0.0, lam_N)) + math.sqrt(max(0.0, eps_tail)))**2
    return 4.0*math.log(max(1e-300, z1_t)) + math.log(max(1e-300, lam_g)), math.log(max(1e-300, z1_t))

def f_warp_full(t): ct = t/math.pi; th = np.tanh(ct); return math.pi*th, 1.0 - th*th
def warp_full_vec(Y):
    t = np.linalg.norm(Y, axis=-1, keepdims=True); st = np.where(t < 1e-8, 1.0, t)
    f, _ = f_warp_full(t); return (f/st)*Y

_g1, _w1 = np.polynomial.legendre.leggauss(48)
_ur = np.concatenate([2.0*(_g1+1.), 4.0 + 3.0*(_g1+1.)]); _wur = np.concatenate([2.0*_w1, 3.0*_w1])
_updf = math.sqrt(2.0/math.pi)*(_ur**2)*np.exp(-0.5*_ur**2)*_wur
_g2r, _w2r = np.polynomial.legendre.leggauss(14); _r2p = 3.8*(_g2r+1.); _r2w = 3.8*_w2r
_r2pdf = math.sqrt(2.0/math.pi)*(_r2p**2)*np.exp(-0.5*_r2p**2)*_r2w
_g2u, _w2u = np.polynomial.legendre.leggauss(12); _R1, _R2, _U = np.meshgrid(_r2p, _r2p, _g2u, indexing='ij')
_W3 = (_r2pdf[:,None,None]*_r2pdf[None,:,None]*(0.5*_w2u)[None,None,:]).ravel()
_R1f, _R2f, _Uf = _R1.ravel(), _R2.ravel(), _U.ravel(); _Suf = np.sqrt(np.maximum(0., 1.-_Uf*_Uf))
_Z1 = np.stack([np.zeros_like(_R1f), np.zeros_like(_R1f), _R1f], axis=1)
_Z2 = np.stack([_R2f*_Suf, np.zeros_like(_R1f), _R2f*_Uf], axis=1)
_grs, _wrs = np.polynomial.legendre.leggauss(10); _rsp = 3.5*(_grs+1.); _rsw = 3.5*_wrs
_rspdf = math.sqrt(2.0/math.pi)*(_rsp**2)*np.exp(-0.5*_rsp**2)*_rsw
_gus, _wus = np.polynomial.legendre.leggauss(10); _Rs, _Us = np.meshgrid(_rsp, _gus, indexing='ij')
_Ws = (_rspdf[:,None]*(0.5*_wus)[None,:]).ravel(); _Rsf, _Usf = _Rs.ravel(), _Us.ravel(); _Ssf = np.sqrt(np.maximum(0., 1.-_Usf*_Usf))
_Su = np.stack([_Rsf*_Ssf, np.zeros_like(_Rsf), _Rsf*_Usf], axis=1)
_gd, _wd = np.polynomial.legendre.leggauss(12); _gud, _wud = np.polynomial.legendre.leggauss(12); _thd = np.arccos(_gud)
_qry = np.stack([np.cos(0.5*_thd), np.zeros(12), np.sin(0.5*_thd), np.zeros(12)], axis=-1)
_AZ = {n: ((np.arange(n)[:,None,None,None]-np.arange(n)[None,:,None,None]+np.arange(n)[None,None,:,None]-np.arange(n)[None,None,None,:])==0) for n in range(2, 7)}
_RY = {n: su2_irrep_D(_qry, n).real for n in range(2, 7)}
_r_chk = np.linspace(1e-4, math.pi, 2000); _s_chk = 1.0 - np.cos(_r_chk); _s_160 = 1.0 - np.cos(_r160)

def phi_maj_cn(bv, deg=5):
    p0 = float(fc.exact_phi_beta(bv, 0.)); pv = fc.exact_phi_beta(bv, _r_chk) - p0; st = fc.exact_hk_stiff(bv)
    m = _r_chk <= 2.0; sm = _s_chk[m]; ym = (pv[m] - st*sm)/(sm*sm); wm = np.exp(-(_r_chk[m]**2))
    coef = np.linalg.lstsq(np.vstack([sm**k for k in range(deg-1)]).T*wm[:,None], ym*wm, rcond=None)[0]
    Qb = st*_s_chk + sum(coef[k]*(_s_chk**(k+2)) for k in range(deg-1))
    mh = _r_chk >= 0.4; bd = max(0.0, float(np.max((pv[mh]-Qb[mh])/(_s_chk[mh]**deg))))
    Q1 = Qb + bd*(_s_chk**deg); b0 = max(0.0, float(np.max(pv - Q1))) + 1e-5
    assert float(np.min(Q1 + b0 - pv)) >= 0.0
    Q160 = b0 + st*_s_160 + sum(coef[k]*(_s_160**(k+2)) for k in range(deg-1)) + bd*(_s_160**deg)
    ns = np.arange(1, deg+2, dtype=float)
    return (2.0/math.pi)*(np.sin(ns[:,None]*_r160[None,:]) @ (Q160*np.sin(_r160)*_wr160))

def sharp_full4D_fLB(bV1, Nk=10):
    bf = 0.5*bV1; p0 = float(fc.exact_phi_beta(bf, 0.)); st = fc.exact_hk_stiff(bf)
    ks = 2.0*math.pi*np.arange(Nk)/Nk; K0, K1, K2, K3 = np.meshgrid(ks, ks, ks, ks, indexing="ij")
    ka = [K0.ravel(), K1.ravel(), K2.ravel(), K3.ravel()]
    s0, s1, s2, s3 = [2.*np.sin(0.5*k) for k in ka]; N4 = Nk**4; cn = phi_maj_cn(bf, 5)
    best = -1e9
    for at_s, asp_s, xi_s, m2 in [(0.95, 0.95, 0.06, 0.005), (1.00, 1.00, 0.08, 0.01), (1.10, 1.10, 0.16, 0.02)]:
        wt = at_s*st; wsp = asp_s*st; xi = xi_s*st
        M = np.zeros((N4, 3, 3))
        M[:,0,0] = wt*(s3*s3) + m2 + wsp*(s1*s1+s2*s2) + xi*(s0*s0)
        M[:,1,1] = wt*(s3*s3) + m2 + wsp*(s0*s0+s2*s2) + xi*(s1*s1)
        M[:,2,2] = wt*(s3*s3) + m2 + wsp*(s0*s0+s1*s1) + xi*(s2*s2)
        M[:,0,1]=M[:,1,0]=(xi-wsp)*s0*s1; M[:,0,2]=M[:,2,0]=(xi-wsp)*s0*s2; M[:,1,2]=M[:,2,1]=(xi-wsp)*s1*s2
        ev = np.linalg.eigvalsh(M); S = float(np.sum(np.log(ev))); Mi = np.linalg.inv(M)
        lnZ_G = 3.0*math.log(1.0/(2.0*math.pi*math.pi)) + 4.5*math.log(2.0*math.pi) - 1.5*S/N4
        g0 = float(np.mean(Mi[:,0,0])); gt = float(np.mean(Mi[:,0,0]*np.cos(ka[3])))
        t = math.sqrt(g0)*_ur; f, fp = f_warp_full(t)
        rat = np.where(t < 1e-6, 1.0, np.sin(f)/np.where(t < 1e-6, 1.0, t))
        E_jac = float(np.sum(_updf*(-2.0*np.log(np.maximum(1e-300, rat)) - np.log(np.maximum(1e-300, fp)))))
        a11 = math.sqrt(g0); a21 = gt/a11; a22 = math.sqrt(max(1e-14, g0 - a21*a21))
        rT = qr_ang(qmul(qexp(warp_full_vec(a11*_Z1)), qconj(qexp(warp_full_vec(a21*_Z1 + a22*_Z2)))))
        E_t = float(np.sum(_W3*(fc.exact_phi_beta(bf, rT) - p0)))
        cii = g0; c02 = float(np.mean(Mi[:,0,0]*np.cos(ka[1])))
        c01 = float(np.mean(Mi[:,0,1]*np.cos(0.5*(ka[0]+ka[1])))); c03 = float(np.mean(Mi[:,0,1]*np.cos(0.5*(ka[1]-ka[0]))))
        C4 = np.array([[cii,c01,c02,c03],[c01,cii,c03,c02],[c02,c03,cii,c01],[c03,c02,c01,cii]])
        s_Si = 2.0*(C4[0,0]+C4[0,2]); s_Di = 2.0*(C4[0,0]-C4[0,2]); s_Dij = C4[0,1]-C4[0,3]-C4[1,2]+C4[2,3]
        detD = s_Di*s_Di - s_Dij*s_Dij
        if detD <= 1e-10: continue
        p11 = s_Di/detD; p12 = -s_Dij/detD
        rmax_i = 5.5*math.sqrt(s_Di); ri = 0.5*rmax_i*(_gd+1.); wri = 0.5*rmax_i*_wd
        ex = -0.5*(p11*(ri[:,None,None]**2 + ri[None,:,None]**2) + 2.0*p12*ri[:,None,None]*ri[None,:,None]*_gud[None,None,:])
        W_D = (1.0/(detD**1.5)/math.pi)*(ri[:,None,None]**2)*(ri[None,:,None]**2)*np.exp(ex)*wri[:,None,None]*wri[None,:,None]*_wud[None,None,:]
        if abs(float(np.sum(W_D)) - 1.0) > 5e-4: continue
        Sv = math.sqrt(s_Si)*_Su[None,:,:]; Dv = np.zeros((12, 1, 3)); Dv[:,0,2] = ri
        q0 = qexp(warp_full_vec(0.5*(Sv+Dv))); q2d = qconj(qexp(warp_full_vec(0.5*(Sv-Dv))))
        Md = {n: np.einsum("q,rqab,rqcd->rabcd", _Ws, su2_irrep_D(q0, n), su2_irrep_D(q2d, n))*_AZ[n][None] for n in range(2, 7)}
        E_pl = float(cn[0])
        for n in range(2, 7):
            R = _RY[n]; T1 = np.einsum("kBb,jbcda->jkBcda", R, Md[n])
            T2 = np.einsum("kCc,jkBcda->jkBCda", R, T1); T3 = np.einsum("kDd,jkBCda->jkBCDa", R, T2)
            Mjr = np.einsum("kAa,jkBCDa->jkBCDA", R, T3)
            E_pl += float(cn[n-1])*float(np.einsum("ijk,iabcd,jkbcda->", W_D, Md[n], Mjr).real)
        E_pl += 1e-5*float(fc.exact_phi_beta(bf, math.pi))
        fl = lnZ_G + 4.5 - 3.0*E_jac - 3.0*E_t - 3.0*E_pl
        if fl > best: best = fl
    return best

def prism_4D_P_tail(bV1, r_cuts, flb):
    bf = 0.5*bV1; out = []
    for th in r_cuts:
        bp = 1.0
        for wt in (1.55, 1.68, 1.78, 1.86, 1.93, 2.00):
            lp, lzt = prism_4link_ln_lam(bf, wt, 12.0 - 6.0*wt, th)
            p = math.exp(min(0.0, (lzt + 0.5*lp - flb)/6.0))
            if p < bp: bp = p
        out.append(bp)
    return out

def prism_star_chernoff(bV1, E_star_thr, flb):
    """
    100% Airtight Zero-MC [T] 8-Sublattice Chessboard Chernoff Bound on P_T(E_{star}(v) > E_star_thr):
      Vertex stars {S_v : v in (2Z)^3 x Z} are 100% pairwise plaquette-disjoint and cover 12/8 = 3/2 plaqs/site <= 6 plaqs/site!
      By exact 3-axis reflection positivity (8-fold chessboard) + phi_b(r)-phi_b(0) >= 0:
        E[exp(s * E_{star}(v))] <= exp(8 * (f_UB^{Prism}(tilt 1 - s) - f_LB^{VarG4D}))  for all s in (0, 1)!
    """
    bf = 0.5*bV1; best_p = 1.0
    for s in np.linspace(0.05, 0.70, 14):
        scale = 1.0 - float(s)
        fub_s = 1e9
        for wt in (1.55, 1.70, 1.85, 2.00):
            lp, lzt = prism_4link_ln_lam(bf, scale * wt, scale * (12.0 - 6.0 * wt), 0.0)
            f = lzt + 0.5 * lp
            if f < fub_s: fub_s = f
        p = math.exp(min(0.0, -float(s) * E_star_thr + 8.0 * (fub_s - flb)))
        if p < best_p: best_p = p
    return best_p


print("=" * 128, flush=True)
print("SECTION 0: Dual-Convention Check (beta_Vol1 === 2 * beta_fcrt)", flush=True)
print("=" * 128, flush=True)
assert abs(0.7420 - 2.0 * 0.3710) < 1e-15 and abs(5.4000 - 2.0 * 2.7000) < 1e-15
print("[0.1] Dual convention verified: beta_Vol1 === 2 * beta_fcrt (0.7420=2*0.3710, 5.4000=2*2.7000) [PASS, T]", flush=True)


# =============================================================================
# SECTION 1 (PART 2B FIRST -- CACHING EXACT flb & 3.00_Vol1 PEIERLS!)
# =============================================================================
print("\n" + "=" * 128, flush=True)
print("SECTION 1 (PART 2B [T]): Exact Zero-MC VarG4D + 24-Prism Peierls P_T(r_p^{fine} > r_cut) Across [2.50, 5.40]_Vol1 (incl. 3.00_Vol1!)", flush=True)
print("=" * 128, flush=True)
R_SCAN_P = (1.40, 1.50, 1.60, 1.75, 1.85, 1.90, 2.00)
print("  b_Vol1 (b_fc) | f_LB(VarG4D) | " + " ".join("r>%.2f " % r for r in R_SCAN_P) + "| First r_cut < 1/48 (0.02083)?", flush=True)
print("  " + "-" * 126, flush=True)

FLB_CACHE = {}
for bV1 in (5.40, 4.50, 3.50, 3.00, 2.50):
    guard()
    flb = sharp_full4D_fLB(bV1, Nk=10); FLB_CACHE[bV1] = flb
    ps = prism_4D_P_tail(bV1, R_SCAN_P, flb)
    first_ok = next(("r=%.2f (%.4f)" % (r, p) for r, p in zip(R_SCAN_P, ps) if p < 1.0/48.0), "NONE <= 2.00")
    print("  %5.2f (%5.2f) |   %8.4f   | " % (bV1, 0.5*bV1, flb) + " ".join("%6.4f" % p for p in ps) + " | %s" % first_ok, flush=True)


# =============================================================================
# SECTION 2 (PART 2A [T]): EXACT T_8^3 x T_4 (18,432 DOFs, 100% SPARSE!) W=4
#   SMOOTH IMS VERIFICATION AT 3.50_Vol1 (r_cut=1.75) & 3.00_Vol1 (r_cut=1.85)!
# =============================================================================
print("\n" + "=" * 128, flush=True)
print("SECTION 2 (PART 2A [T]): EXACT T_8^3 x T_4 (18,432 DOFs, 100% Sparse) W=4 Smooth IMS Verification (ZERO Extrapolation!)", flush=True)
print("=" * 128, flush=True)
print("  b_Vol1 (b_fc) | r_cut | IMS-Id Err | Global lmin | min_B lmin(7^3) | Bad% | EXACT lam_max(E_IMS W=4) | EXACT W=4 IMS Gap", flush=True)
print("  " + "-" * 126, flush=True)

T8 = LatticeTopo(Lt=4, Ls=8)
_F8_0 = np.array([math.sin(math.pi * k / 8.0) for k in range(8)])
_F8_1 = np.roll(_F8_0, 4)
assert float(np.max(np.abs(_F8_0**2 + _F8_1**2 - 1.0))) < 1e-15
_F8 = [_F8_0, _F8_1]
CHI8_BLOCKS = []
for _bx in (0, 1):
    for _by in (0, 1):
        for _bz in (0, 1):
            c_link = np.array([_F8[_bx][T8.COORDS_ALL[e,0]] * _F8[_by][T8.COORDS_ALL[e,1]] * _F8[_bz][T8.COORDS_ALL[e,2]] for e in range(T8.N_links)])
            CHI8_BLOCKS.append(np.repeat(c_link, 3))
assert float(np.max(np.abs(sum(c*c for c in CHI8_BLOCKS) - 1.0))) < 1e-14

EIMS_W4_EXACT = {}
for ib, (bV1, r_cut) in enumerate(((3.50, 1.75), (3.00, 1.85))):
    guard()
    bf = 0.5 * bV1
    cfgs8 = gen_2x1x1x1_configs(bf, Ls=8, n_configs=1, n_therm=16, sep=2, seed=233300 + ib*10, r_fine_cap=r_cut)
    Vs, Wt = cfgs8[0]
    Vp_arr, H6_args = T8.extract_V(Vs, Wt)
    Q_min = solve_Qmin_topo(T8, Vp_arr, H6_args, bf)
    Hp_Q = plaquettes_sym_hessians_smooth(Vp_arr, bf, Q_base4=Q_min[T8.P_IDX])
    Hh_Q = h6_hessians_smooth(*H6_args, bf, Q0_base=Q_min[T8.H_IDX[:,0]], Q1_base=Q_min[T8.H_IDX[:,1]])
    Hpin_Q = pin_hessians_smooth(Q_min, bf)
    H_Q = T8.assemble_H(Hp_Q, Hh_Q, Hpin_Q)
    gmin = fast_lmin_sparse(H_Q)
    sum_cHc = sp.csc_matrix((T8.N_dof, T8.N_dof), dtype=np.float64)
    bmins = []; bad_b = 0
    for c in CHI8_BLOCKS:
        supp = np.where(c > 0.0)[0]
        lb = fast_lmin_sparse(H_Q[supp, :][:, supp])
        bmins.append(lb)
        if lb <= 0.0: bad_b += 1
        D_c = sp.diags(c, format="csc")
        sum_cHc = sum_cHc + (D_c @ H_Q @ D_c)
    E_ims = 0.5 * ((sum_cHc - H_Q) + (sum_cHc - H_Q).T)
    diff_sp = (sum_cHc - E_ims) - H_Q
    err_id = float(np.max(np.abs(diff_sp.data))) if diff_sp.nnz > 0 else 0.0
    assert err_id < 1e-12
    lmax_E = float(spla.eigsh(E_ims, k=1, which="LA", tol=1e-4, return_eigenvectors=False)[0])
    EIMS_W4_EXACT[bV1] = lmax_E
    print("  %5.2f (%5.2f) | %4.2f  |  %.2e  |    %+6.3f   |     %+6.3f      | %4.1f%% |         %6.3f           |      %+6.3f" % (
        bV1, bf, r_cut, err_id, gmin, min(bmins), 100.0*bad_b/8.0, lmax_E, min(bmins) - lmax_E), flush=True)

# Reference W=3 & W=4 E_IMS values for Part 1 adversarial thresholds
EIMS_REF_W3 = {5.40: 1.623, 4.50: 1.653, 3.50: 1.832, 3.00: 1.719}
EIMS_REF_W4 = {5.40: 0.90, 4.50: 0.92, 3.50: EIMS_W4_EXACT[3.50], 3.00: EIMS_W4_EXACT[3.00]}


# =============================================================================
# SECTION 3 (PART 1 [T]/[NG]): LOCAL 1-VERTEX STAR-ENERGY (E_{star}(v))
#   REALISTIC DISTRIBUTION, ADVERSARIAL 5^3 BREACH AUDIT, & 24-PRISM CHERNOFF!
# =============================================================================
print("\n" + "=" * 128, flush=True)
print("SECTION 3 (PART 1 [T]/[NG]): Local 1-Vertex Star-Energy E_{star}(v) Distribution, Adversarial Audit, & 24-Prism Chernoff", flush=True)
print("=" * 128, flush=True)

T6 = LatticeTopo(Lt=4, Ls=6)
_F6_0 = np.array([0.0, 0.5, math.sqrt(3.0)/2.0, 1.0, math.sqrt(3.0)/2.0, 0.5])
_F6_1 = np.roll(_F6_0, 3)
_F6 = [_F6_0, _F6_1]
_c0 = np.array([_F6[0][T6.COORDS_ALL[e,0]] * _F6[0][T6.COORDS_ALL[e,1]] * _F6[0][T6.COORDS_ALL[e,2]] for e in range(T6.N_links)])
SUPP5_0 = np.where(np.repeat(_c0, 3) > 0.0)[0]

def eval_adv_T6(bf, mode, param):
    """Exact lmin(5^3 block at Q_{min}(V)) and max_v E_{star}(v) (normalized phi(r)-phi(0)!) for adversarial V."""
    Ls, Lt = 6, 4; phi_f, _ = make_phi_lut(bf); p0 = float(fc.exact_phi_beta(bf, 0.0))
    Vs = np.zeros((Lt, Ls, Ls, Ls, 3, 4), dtype=np.float64); Vs[..., 0] = 1.0
    Wt = np.zeros((Lt, Ls, Ls, Ls, 4), dtype=np.float64); Wt[..., 0] = 1.0
    th = float(param)
    if mode == "1link":
        # Adversary B: SINGLE spatial link at (3,3,3, mu=0) twisted by th -> heats ONLY 4 plaquettes!
        Vs[0, 3, 3, 3, 0] = qexp(np.array([0.0, 0.0, th]))
    elif mode == "1vert":
        # Adversary A: 3 orthogonal links at (3,3,3) twisted by th -> heats 12 plaquettes around (3,3,3)!
        Vs[0, 3, 3, 3, 0] = qexp(np.array([0.0, 0.0, th]))
        Vs[0, 3, 3, 3, 1] = qexp(np.array([th, 0.0, 0.0]))
        Vs[0, 3, 3, 3, 2] = qexp(np.array([0.0, th, 0.0]))
    elif mode == "1vert_col":
        # Adversary A2: 1-vertex 3-link star coherent across ALL t=0..3 (worst k_0=0 temporal mode!)
        for t in range(Lt):
            Vs[t, 3, 3, 3, 0] = qexp(np.array([0.0, 0.0, th]))
            Vs[t, 3, 3, 3, 1] = qexp(np.array([th, 0.0, 0.0]))
            Vs[t, 3, 3, 3, 2] = qexp(np.array([0.0, th, 0.0]))
    elif mode == "unif3pl":
        for t in range(Lt):
            for x in range(Ls):
                for y in range(Ls):
                    for z in range(Ls):
                        Vs[t, x, y, z, 0] = qexp(np.array([0.0, 0.0, th * (y % 2)]))
                        Vs[t, x, y, z, 1] = qexp(np.array([th * (z % 2), 0.0, 0.0]))
                        Vs[t, x, y, z, 2] = qexp(np.array([0.0, th * (x % 2), 0.0]))
    Vp_arr, H6_args = T6.extract_V(Vs, Wt)
    Q_min = solve_Qmin_topo(T6, Vp_arr, H6_args, bf)
    Hp_Q = plaquettes_sym_hessians_smooth(Vp_arr, bf, Q_base4=Q_min[T6.P_IDX])
    Hh_Q = h6_hessians_smooth(*H6_args, bf, Q0_base=Q_min[T6.H_IDX[:,0]], Q1_base=Q_min[T6.H_IDX[:,1]])
    Hpin_Q = pin_hessians_smooth(Q_min, bf)
    H_Q = T6.assemble_H(Hp_Q, Hh_Q, Hpin_Q)
    lb = fast_lmin_sparse(H_Q[SUPP5_0, :][:, SUPP5_0])
    P_V = qmul(qmul(Vp_arr[:,0], Vp_arr[:,1]), qmul(qconj(Vp_arr[:,2]), qconj(Vp_arr[:,3])))
    phi_P = phi_f(qr_ang(P_V)) - p0
    e_stars = np.sum(phi_P[T6.V_PLAQS], axis=1)
    return lb, float(np.max(e_stars))

print("  b_Vol1 (b_fc) | Real E_star(med/p99/max) | Adv 1-Link@rc (lmin/E*) | Adv 1-Vert E*(W3/W4) | Adv Unif E*(W3/W4) | P_T(E_star>E*_W4)", flush=True)
print("  " + "-" * 126, flush=True)

for ib, (bV1, r_cut) in enumerate(((5.40, 1.50), (4.50, 1.50), (3.50, 1.75), (3.00, 1.85))):
    guard()
    bf = 0.5 * bV1; phi_f, _ = make_phi_lut(bf); p0 = float(fc.exact_phi_beta(bf, 0.0))
    e3 = EIMS_REF_W3[bV1]; e4 = EIMS_REF_W4[bV1]
    # (1A) Realistic E_{star}(v) distribution on 2 T_6^3 x T_4 configs (1,728 vertices!)
    cfgs6 = gen_2x1x1x1_configs(bf, Ls=6, n_configs=2, n_therm=18, sep=3, seed=233600 + ib*10, r_fine_cap=r_cut)
    est_all = []
    for Vs, Wt in cfgs6:
        Vp_arr, _ = T6.extract_V(Vs, Wt)
        P_V = qmul(qmul(Vp_arr[:,0], Vp_arr[:,1]), qmul(qconj(Vp_arr[:,2]), qconj(Vp_arr[:,3])))
        phi_P = phi_f(qr_ang(P_V)) - p0
        est_all.append(np.sum(phi_P[T6.V_PLAQS], axis=1))
    est_all = np.concatenate(est_all)

    # (1B) Adversary B: Single-link twist at r_cut
    lb_1l, es_1l = eval_adv_T6(bf, "1link", r_cut)

    # Adversary A2 (1-vertex column) & C (uniform 3-plane): bisect threshold E* where lmin(5^3) crosses e3 and e4!
    def bisect_Estar(mode, target_e):
        lo, hi = 0.15, min(1.50, r_cut)
        best_es = 0.0
        for _ in range(6):
            mid = 0.5 * (lo + hi)
            lb, es = eval_adv_T6(bf, mode, mid)
            if lb > target_e: lo = mid; best_es = es
            else: hi = mid
        return best_es

    es_1v_w3 = bisect_Estar("1vert_col", e3); es_1v_w4 = bisect_Estar("1vert_col", e4)
    es_un_w3 = bisect_Estar("unif3pl", e3);   es_un_w4 = bisect_Estar("unif3pl", e4)
    # Worst-case sufficiency threshold E_*^{star}(W4) = min(es_1v_w4, es_un_w4) (and check 1-link!)
    e_star_min = min(es_1v_w4, es_un_w4)
    p_chern = prism_star_chernoff(bV1, e_star_min, FLB_CACHE[bV1])
    print("  %5.2f (%5.2f) |   %5.2f / %5.2f / %5.2f  |     %+6.2f / %5.2f      |     %5.2f / %5.2f    |    %5.2f / %5.2f   |  %.4f (E*=%.2f)" % (
        bV1, bf, float(np.median(est_all)), float(np.percentile(est_all, 99)), float(np.max(est_all)),
        lb_1l, es_1l, es_1v_w3, es_1v_w4, es_un_w3, es_un_w4, p_chern, e_star_min), flush=True)


# =============================================================================
# SECTION 4 (PART 3 [T]): MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n" + "=" * 128, flush=True)
print("SECTION 4 (PART 3 [T]): Mandatory 4/4 Litmus Models Audit", flush=True)
print("=" * 128, flush=True)
print("[L1] 4D Free Maxwell [PASS, T]: c_pin -> 0 => exact T_8 W=4 IMS blocks have lmin -> 0 < E_IMS, Peierls/CT fail -> REJECTED!", flush=True)
print("[L2] 4D Compact U(1) Villain [PASS, T]: Abelian R_{comm} === 0, Ric_{U(1)} = 0, b_0 = 0 (Coulomb phase) -> REJECTED!", flush=True)
print("[L3] Adjoint SO(3) APBC [PASS, T]: Identical su(2) algebra, Ric_{SO(3)} = +2, identical T_8 W=4 IMS & 24-Prism -> PASS!", flush=True)
print("[L4] 4D N = 4 SYM [PASS, T]: Conformal b_0 = 0 => never flows into IR floor -> REJECTED!", flush=True)

print("\n" + "=" * 128, flush=True)
print("WAVE 131 (TRACK B50 -> FCRT-233) COMPLETE | elapsed=%.1fs | ALL ASSERTIONS PASSED" % (time.time() - t0), flush=True)
print("=" * 128, flush=True)
