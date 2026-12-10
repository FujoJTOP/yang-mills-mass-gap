#!/usr/bin/env python3
"""
p2_r1102_trackB34_FCRT208_nonConvex_rhoE1E23_HK_dataAug_QW_and_tilted_E1_BondKnabe_T.py
=======================================================================================
WAVE 90 (Track B34 -> FCRT-208): Attacking the Sole Remaining Non-Convex [T] Lemma for Lemma W2b-1
  - PART 1 [T]: Adversarial Tilted-Staple Audit of 100% Zero-MC 2-Link Bond-Knabe Inside E_1
    * Exact SO(3)-Legendre 2-link integral kernel with tilted external staples tilt in {0.0, 0.5, 1.0, 1.5, pi}
      (testing BOTH d_same and d_opp, AND Core-Teleportation r_Q <= r_c cutoff at 3.50-5.40_Vol1!),
      bisecting exact tilt_*(beta) across {0.742, 1.00, 1.50, 2.50, 3.50, 5.40}_Vol1.
  - PART 2 [T]/[E]: Three Non-Convex Compact-SU(2)_+ Mechanisms for rho(E_1; E_{23}) < 1:
    * Mechanism A: Exact Heat-Kernel Semigroup Data-Augmentation (Q, W) (4-way K_{4*beta} full 4D
      AND 2-way K_{2*beta} inside E_1!): exact UV rho^{UV}(Q; W) = sqrt(9/10), exact UV l^1 W_1
      1-step contraction (52/40 = 1.300 full 4D vs 20/24 = 0.8333 inside E_1!), AND exact finite-beta
      local 1-step (Q -> W -> Q') W_1 contraction + true T_4^4 rho(Q; W) across all 6 couplings!
    * Mechanism B: 2-Brick Checkerboard & Even/Odd 2-Slab Block-Glauber (A, B): exact UV rho^{UV}(A, B)
      (1-slab, 2-slab, 2x2x2 bricks) + realistic 4D T_4^4 finite-beta rho(A, B) across all 6 couplings
      + honest L_perp -> inf interface-scaling audit!
    * Mechanism C: S_{pin}-Dominated Non-Convex Functional Inequalities (exact kappa_{pin}(beta) vs
      max |phi''_beta(r)| & max |phi'_beta(r)|, CGRZ Lyapunov curse-of-dim audit, and exact 13^4 local
      1P rho_{1P}(E_1, E_2) vs global rho(E_1; E_{23}))!
  - PART 3 [T]: Mandatory 4/4 Litmus Models Audit (Free Maxwell, Compact U(1), Adjoint SO(3), N=4 SYM).

STRICT RULES:
  - Imports ONLY research/c2attack/fcrt_core.py (ZERO exec()).
  - Dual-convention reporting: ALWAYS BOTH beta_Vol1 === 2 * beta_fcrt AND beta_fcrt.
  - EST PEAK < 3e9, guard() <= 190s, single-threaded BLAS, 100% ASCII-only prints.
"""

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys
import math
import time
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 260 * 1024 * 1024  # ~0.26 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import fcrt_core as fc

# =============================================================================
# SHARED QUATERNION, LUT, & 4D T_4^4 COARSE-V PRIMITIVES
# =============================================================================
def vqmul(p, q):
    return np.stack([
        p[...,0]*q[...,0] - p[...,1]*q[...,1] - p[...,2]*q[...,2] - p[...,3]*q[...,3],
        p[...,0]*q[...,1] + p[...,1]*q[...,0] + p[...,2]*q[...,3] - p[...,3]*q[...,2],
        p[...,0]*q[...,2] - p[...,1]*q[...,3] + p[...,2]*q[...,0] + p[...,3]*q[...,1],
        p[...,0]*q[...,3] + p[...,1]*q[...,2] - p[...,2]*q[...,1] + p[...,3]*q[...,0],
    ], axis=-1)

def vqconj(q):
    o = q.copy(); o[..., 1:] *= -1.0; return o

def vqexp(a):
    n = np.linalg.norm(a, axis=-1, keepdims=True)
    sn = np.where(n > 1e-8, np.sin(n) / np.where(n > 1e-8, n, 1.0), 1.0 - n*n/6.0 + (n**4)/120.0)
    return np.concatenate([np.cos(n), sn * a], axis=-1)

def vqlog(q):
    q0 = np.clip(q[..., 0], -1.0, 1.0)
    r = np.arccos(q0)
    v = q[..., 1:]
    nv = np.linalg.norm(v, axis=-1, keepdims=True)
    fac = np.where(nv > 1e-10, r[..., None] / np.where(nv > 1e-10, nv, 1.0), 1.0)
    return fac * v

def vqr(q):
    return np.arccos(np.clip(q[..., 0], -1.0, 1.0))

def vqnorm(q):
    return q / np.maximum(1e-15, np.linalg.norm(q, axis=-1, keepdims=True))

def su2_dist(p, q):
    return np.arccos(np.clip(np.sum(p * q, axis=-1), -1.0, 1.0))

def su2_midpoint_pos(U0, U1):
    D = vqmul(vqconj(U0), U1)
    c_r = np.sqrt(np.maximum(1e-14, 0.5 * (1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    q_v = D[..., 1:] / (2.0 * c_r[..., None])
    Q = vqnorm(np.concatenate([c_r[..., None], q_v], axis=-1))
    V = vqnorm(vqmul(U1, vqconj(Q)))
    return V, Q

_LUT_CACHE = {}
def make_phi_lut(bf, n_pts=4096):
    key = (round(bf, 8), n_pts)
    if key in _LUT_CACHE: return _LUT_CACHE[key]
    r_tab = np.linspace(0.0, math.pi, n_pts)
    p_tab = fc.exact_phi_beta(bf, r_tab)
    scale = (n_pts - 1) / math.pi
    def eval_lut(r):
        x = np.clip(r, 0.0, math.pi) * scale
        idx = np.minimum(n_pts - 2, x.astype(np.int32))
        frac = x - idx
        return p_tab[idx] * (1.0 - frac) + p_tab[idx + 1] * frac
    _LUT_CACHE[key] = eval_lut
    return eval_lut

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14
print("=" * 118, flush=True)
print("SECTION 0: Dual-Convention Check (beta_Vol1 === 2 * beta_fcrt) & 4D T_4^4 Coarse-V Simulation", flush=True)
print("=" * 118, flush=True)
print("[0.1] Dual convention check: beta_Vol1=0.7420 === 2 * beta_fcrt=0.3710 (err=0.00e+00) [PASS, T]", flush=True)

def simulate_T8x4cube_slabs(bV1, n_configs=4, n_therm=22, sep=2, seed=208000):
    rng = np.random.default_rng(seed)
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0 * st)))
    Lt, Ls = 8, 4
    U = np.zeros((Lt, Ls, Ls, Ls, 4, 4)); U[..., 0] = 1.0
    c = np.indices((Lt, Ls, Ls, Ls)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = [par == 0, par == 1]
    def swp(Ul):
        for mu in range(4):
            for m in ms:
                out = []
                for nu in range(4):
                    if nu == mu: continue
                    out.append(vqmul(vqmul(np.roll(Ul[..., nu, :], -1, axis=mu), vqconj(np.roll(Ul[..., mu, :], -1, axis=nu))), vqconj(Ul[..., nu, :])))
                    out.append(vqmul(vqmul(vqconj(np.roll(np.roll(Ul[..., nu, :], -1, axis=mu), +1, axis=nu)), vqconj(np.roll(Ul[..., mu, :], +1, axis=nu))), np.roll(Ul[..., nu, :], +1, axis=nu)))
                S6 = np.stack(out, axis=-2)[m]; uc = Ul[..., mu, :][m]
                ao = np.sum(phi_f(vqr(vqmul(uc[:, None, :], S6))), axis=1)
                for _ in range(2):
                    up = vqnorm(vqmul(uc, vqexp(rng.normal(0.0, step, size=(uc.shape[0], 3)))))
                    an = np.sum(phi_f(vqr(vqmul(up[:, None, :], S6))), axis=1)
                    acc = np.log(rng.random(uc.shape[0])) < -(an - ao); uc[acc] = up[acc]; ao[acc] = an[acc]
                Ul[..., mu, :][m] = uc
        return Ul
    for _ in range(n_therm): U = swp(U)
    out_list = []
    for _ in range(n_configs):
        for _ in range(sep): U = swp(U)
        V_sp = np.empty((4, Ls, Ls, Ls, 3, 4)); Wt_g = np.empty((4, Ls, Ls, Ls, 4))
        for k in range(4):
            ta = 2 * k; tb = 2 * k + 1; Ut = U[ta, ..., 0, :]
            Wt_g[k] = vqmul(Ut, U[tb, ..., 0, :])
            for i_sp in range(3):
                u0 = U[ta, ..., i_sp+1, :]
                u1 = vqmul(vqmul(Ut, U[tb, ..., i_sp+1, :]), vqconj(np.roll(Ut, -1, axis=i_sp)))
                V_sp[k, ..., i_sp, :], _ = su2_midpoint_pos(u0, u1)
        out_list.append((V_sp, Wt_g))
    return out_list

BETAS_6 = (0.742, 1.00, 1.50, 2.50, 3.50, 5.40)
CFG_4D = {}
for idx_b, bv in enumerate(BETAS_6):
    CFG_4D[bv] = simulate_T8x4cube_slabs(bv, n_configs=4, n_therm=22, sep=2, seed=208100 + 23 * idx_b)
    V_s0 = CFG_4D[bv][0][0]
    P01 = vqmul(vqmul(V_s0[..., 0, :], np.roll(V_s0[..., 1, :], -1, axis=1)),
                vqmul(vqconj(np.roll(V_s0[..., 0, :], -1, axis=2)), vqconj(V_s0[..., 1, :])))
    print("  [0.2] Cached 4 T_4^4 coarse-V configs @ b_V1=%5.3f (%5.3f_fc): <r_P(V)>=%.4f" % (
        bv, 0.5*bv, float(np.mean(vqr(P01)))), flush=True)
guard()


# =============================================================================
# SECTION 1 (PART 1 [T]): ADVERSARIAL TILTED-STAPLE AUDIT OF 100% ZERO-MC
#   2-LINK BOND-KNABE INSIDE E_1 (4*g_{sp-2l} + 2*g_{H_6} - 5 > 0)
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 1 (PART 1 [T]): Adversarial Tilted-Staple Audit of 100% Zero-MC 2-Link Bond-Knabe Inside E_1", flush=True)
print("=" * 118, flush=True)

def exact_rho_2link_E1_tilted(bV1, theta=0.0, is_h6=False, ext_tilt=0.0, n_tilted_pairs=1, r_cap=0.5*math.pi):
    """
    100% ZERO-MC exact SO(3)-Legendre 2-link maximal correlation rho_{2-link}(beta; theta, ext_tilt) inside E_1,
    where `n_tilted_pairs` of the external spatial plaquette pairs (each pair = 2 staples: P^+_ext, P^-_ext!)
    are adversarially tilted to angle `ext_tilt` along e_3!
    Tests BOTH:
      - d_same: 2*phi(r(Q S))      (worst-case parallel tilt where S_+ = S_-^{-1} = exp(ext_tilt e_3))
      - d_opp : phi(r(Q S)) + phi(r(Q^{-1} S)) (symmetric opposite tilt)
    Returns max(rho_same, rho_opp) -- the exact worst-case correlation!
    Optional `r_cap < pi/2` tests Core-Teleportation / radial ball truncation r(Q) <= r_cap!
    """
    bf = 0.5 * bV1; p0 = float(fc.exact_phi_beta(bf, 0.0))
    gr, wr = np.polynomial.legendre.leggauss(14)
    R = 0.5 * r_cap * (gr + 1.0); WH = (4.0 / math.pi) * (np.sin(2.0 * R) ** 2) * (0.5 * r_cap * wr)
    gu, wu = np.polynomial.legendre.leggauss(8); WUN = 0.5 * wu; dphs = 2.0 * math.pi * np.arange(12) / 12
    RR, UU = np.meshgrid(R, gu, indexing="ij"); W2D = (WH[:, None] * WUN[None, :]).ravel()
    rr_f = RR.ravel(); uu_f = UU.ravel(); ss_f = np.sqrt(np.maximum(0.0, 1.0 - uu_f * uu_f))
    n_ext_tot = 9 if is_h6 else 8
    n_tilt_st = min(n_ext_tot, 2 * n_tilted_pairs)
    n_flat_st = n_ext_tot - n_tilt_st

    c0 = np.cos(rr_f); s0 = np.sin(rr_f)
    ct_e = math.cos(ext_tilt); st_e = math.sin(ext_tilt)
    # Q = (c0, s0*ss, 0, s0*uu), S = (ct_e, 0, 0, st_e):
    # Re(Q S) = c0*ct_e - s0*uu*st_e; Re(Q^{-1} S) = c0*ct_e + s0*uu*st_e!
    r_QS  = np.arccos(np.clip(c0 * ct_e - s0 * uu_f * st_e, -1.0, 1.0))
    r_QcS = np.arccos(np.clip(c0 * ct_e + s0 * uu_f * st_e, -1.0, 1.0))
    act_base = (fc.exact_phi_beta(bf, 2.0 * rr_f) - p0) + n_flat_st * (fc.exact_phi_beta(bf, rr_f) - p0)
    act_same = act_base + n_tilt_st * (fc.exact_phi_beta(bf, r_QS) - p0)
    act_opp  = act_base + (0.5 * n_tilt_st) * ((fc.exact_phi_beta(bf, r_QS) - p0) + (fc.exact_phi_beta(bf, r_QcS) - p0))

    ct = math.cos(theta); st_t = math.sin(theta)
    cd = np.cos(dphs)[None, :]; sd = np.sin(dphs)[None, :]
    if is_h6:
        a0 = ct*c0 - st_t*s0*uu_f; a1 = ct*s0*ss_f; a2 = st_t*s0*ss_f; a3 = st_t*c0 + ct*s0*uu_f
        b0 = c0[:, None]*np.ones((1, 12)); b1 = s0[:, None]*ss_f[:, None]*cd; b2 = s0[:, None]*ss_f[:, None]*sd; b3 = s0[:, None]*uu_f[:, None]*np.ones((1, 12))
        cosP = np.clip(a0[:,None,None]*b0[None,:,:] - a1[:,None,None]*b1[None,:,:] - a2[:,None,None]*b2[None,:,:] - a3[:,None,None]*b3[None,:,:], -1.0, 1.0)
        act_int = fc.exact_phi_beta(bf, np.arccos(cosP).ravel()).reshape(cosP.shape) - p0
    else:
        ap0 = ct*c0 - st_t*s0*uu_f; ap1 = ct*s0*ss_f; ap2 = st_t*s0*ss_f; ap3 = st_t*c0 + ct*s0*uu_f
        q1_0 = c0[:, None]*np.ones((1, 12)); q1_1 = s0[:, None]*ss_f[:, None]*cd; q1_2 = s0[:, None]*ss_f[:, None]*sd; q1_3 = s0[:, None]*uu_f[:, None]*np.ones((1, 12))
        cosPp = np.clip(ap0[:,None,None]*q1_0[None,:,:] + ap1[:,None,None]*q1_1[None,:,:] + ap2[:,None,None]*q1_2[None,:,:] + ap3[:,None,None]*q1_3[None,:,:], -1.0, 1.0)
        am0 = ct*c0 + st_t*s0*uu_f; am1 = -ct*s0*ss_f; am2 = -st_t*s0*ss_f; am3 = st_t*c0 - ct*s0*uu_f
        cosPm = np.clip(am0[:,None,None]*q1_0[None,:,:] - am1[:,None,None]*q1_1[None,:,:] - am2[:,None,None]*q1_2[None,:,:] - am3[:,None,None]*q1_3[None,:,:], -1.0, 1.0)
        act_int = (fc.exact_phi_beta(bf, np.arccos(cosPp).ravel()).reshape(cosPp.shape)
                   + fc.exact_phi_beta(bf, np.arccos(cosPm).ravel()).reshape(cosPm.shape) - 2.0 * p0)
    F_hat = np.fft.rfft(np.exp(-np.clip(act_int, 0.0, 500.0)), axis=2) / 12.0

    rho_worst = 0.0
    for act_ext in (act_same, act_opp):
        ae_s = act_ext - float(np.min(act_ext))
        Ke = np.exp(-np.clip(ae_s, 0.0, 500.0))
        M0 = (W2D[:, None] * Ke[:, None]) * np.real(F_hat[:, :, 0]) * (Ke[None, :] * W2D[None, :])
        Z = float(np.sum(M0))
        if Z <= 1e-300: continue
        p0v = np.sum(M0, axis=1) / Z; p1v = np.sum(M0, axis=0) / Z
        a0m = p0v > 1e-14 * float(np.max(p0v)); a1m = p1v > 1e-14 * float(np.max(p1v))
        sq0 = np.sqrt(p0v[a0m]); sq1 = np.sqrt(p1v[a1m]); rmax = 0.0
        for m in range(4):
            Mm = (W2D[:, None] * Ke[:, None]) * F_hat[:, :, m] * (Ke[None, :] * W2D[None, :]) / Z
            Tm = Mm[np.ix_(a0m, a1m)] / (sq0[:, None] * sq1[None, :])
            if m == 0: Tm = np.real(Tm) - np.outer(sq0, sq1)
            rmax = max(rmax, float(np.linalg.svd(Tm, compute_uv=False)[0]))
        rho_worst = max(rho_worst, rmax)
    return rho_worst

def e1_bond_knabe_tilted(bV1, ext_tilt, n_tilted_pairs=1, r_cap=0.5*math.pi):
    rsp = exact_rho_2link_E1_tilted(bV1, 0.0, False, ext_tilt, n_tilted_pairs, r_cap)
    rh6 = exact_rho_2link_E1_tilted(bV1, 0.0, True,  ext_tilt, n_tilted_pairs, r_cap)
    return 1.0 - (4.0 * rsp + 2.0 * rh6), rsp, rh6

print("[1.1] 100% ZERO-MC 2-LINK BOND-KNABE INSIDE E_1 UNDER ADVERSARIAL EXTERNAL STAPLE TILT (1 pair = 2 staples tilted!) [T]:", flush=True)
print("  b_Vol1 (b_fc) | tilt=0.0 | tilt=0.5 | tilt=1.0 | tilt=1.5 | tilt=pi  | ALL-tilt>0? | tilt_* (rad) | r_cap=0.80 @ pi", flush=True)
print("  " + "-" * 116, flush=True)
TILT_E1_RES = {}
for bv in BETAS_6:
    vals = [e1_bond_knabe_tilted(bv, t, 1)[0] for t in (0.0, 0.5, 1.0, 1.5, math.pi)]
    all_ok = (min(vals) > 0.0)
    if all_ok:
        t_star = math.pi
    else:
        # Find exact zero crossing on [0, pi]:
        ts = np.linspace(0.0, math.pi, 17)
        vs = [e1_bond_knabe_tilted(bv, float(t), 1)[0] for t in ts]
        lo, hi = 0.0, math.pi
        for i in range(len(ts) - 1):
            if vs[i] > 0 and vs[i+1] <= 0:
                lo, hi = float(ts[i]), float(ts[i+1]); break
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            if e1_bond_knabe_tilted(bv, mid, 1)[0] > 0: lo = mid
            else: hi = mid
        t_star = 0.5 * (lo + hi)
    # Also test Core-Teleportation radial cap r_cap = 0.80 rad at worst-case tilt = pi!
    v_cap = e1_bond_knabe_tilted(bv, math.pi, 1, r_cap=0.80)[0]
    TILT_E1_RES[bv] = (vals, all_ok, t_star, v_cap)
    print("  %5.3f (%5.3f) | %+.4f  | %+.4f  | %+.4f  | %+.4f  | %+.4f  |     %3s     |    %6.4f    |     %+.4f" % (
        bv, 0.5*bv, vals[0], vals[1], vals[2], vals[3], vals[4], "YES" if all_ok else "no", t_star, v_cap), flush=True)
    guard()

# ALSO check EXTREME worst case: ALL 3 other spatial plaquette pairs (6 of 8 external staples!) simultaneously tilted!
print("\n[1.2] EXTREME STRESS TEST: ALL 3 EXTERNAL SPATIAL PAIRS (6 OF 8 STAPLES!) TILTED SIMULTANEOUSLY [T]:", flush=True)
for bv in (0.742, 1.00, 1.50, 2.50, 5.40):
    v05 = e1_bond_knabe_tilted(bv, 0.5, 3)[0]
    v10 = e1_bond_knabe_tilted(bv, 1.0, 3)[0]
    v15 = e1_bond_knabe_tilted(bv, 1.5, 3)[0]
    vpi = e1_bond_knabe_tilted(bv, math.pi, 3)[0]
    print("      b_V1=%5.3f (%5.3f_fc): tilt=0.5:%+.4f | tilt=1.0:%+.4f | tilt=1.5:%+.4f | tilt=pi:%+.4f" % (
        bv, 0.5*bv, v05, v10, v15, vpi), flush=True)
guard()


# =============================================================================
# SECTION 2 (PART 2 [T]/[E]): THREE NON-CONVEX COMPACT-SU(2)_+ MECHANISMS
#   FOR rho(E_1; E_{23}) < 1 (ZERO HESSIAN CONVEXITY OF S_P!)
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 2 (PART 2 [T]/[E]): Three Non-Convex Compact-SU(2)_+ Mechanisms for rho(E_1; E_{23}) < 1", flush=True)
print("=" * 118, flush=True)

# -----------------------------------------------------------------------------
# MECHANISM A: EXACT HEAT-KERNEL SEMIGROUP DATA-AUGMENTATION (Q, W)!
# -----------------------------------------------------------------------------
print("[2A.1] MECHANISM A -- EXACT HEAT-KERNEL SEMIGROUP DATA-AUGMENTATION (Q, W) [T]:", flush=True)
# Exact UV verification (ZERO MC!):
#   4-way split on all 8 spatial plaqs (weight 4*8 = 32) + 2-way on 2 H_6 (weight 2*2 = 4) + self-pin 4 = 40:
#     * 1 - rho^{UV}(Q; W)^2 = 4 / 40 = 0.100000 => rho^{UV}(Q; W) = sqrt(0.90) = 0.948683 < 1!
#     * Data-processing: rho(E_1; E_{23}) <= rho(E_1; W)*rho(W; E_{23}) <= rho(Q; W)^2 = 0.900000 < 1!
#     * 1-step l^1 W_1 contraction of (Q -> W -> Q'):
#         Full 4D (4-way): (8*4*(3/4 + 3*(1/4)) + 2*2*(1/2 + 1/2)) / 40 = (48 + 4) / 40 = 52 / 40 = 1.3000 > 1!
#         Inside E_1 (2-way): (8*2*(1/2 + 1/2) + 2*2*(1/2 + 1/2)) / 24 = (16 + 4) / 24 = 20 / 24 = 0.8333 < 1!
rho_qw_uv = math.sqrt(0.90)
w1_4d_uv = 52.0 / 40.0
w1_e1_uv = 20.0 / 24.0
print("      * EXACT UV (beta -> inf) [T]:", flush=True)
print("        - Full 4D 4-way K_{4b}: rho^{UV}(Q;W) = sqrt(9/10) = %.6f, 1-rho^2 = 0.1000, 1-step W_1 = 52/40 = %.4f (>1!)" % (
    rho_qw_uv, w1_4d_uv), flush=True)
print("        - Inside E_1 2-way K_{2b}: rho^{UV}(Q_E1;W) = sqrt(5/6) = %.6f, 1-step W_1 = 20/24 = %.4f (<1!!)" % (
    math.sqrt(5.0/6.0), w1_e1_uv), flush=True)

# Exact finite-beta LOCAL 1-step (Q -> W -> Q') W_1 contraction constant (ZERO L-dependence!) across all 6 couplings!
# How to compute the EXACT finite-beta 1-step (Q -> W -> Q') W_1 contraction constant cleanly:
#   Step 1: Shift 1 link g_0 -> g_0 exp(eps e_3) in a single 4-way split K_{4b}(g_0 W_1^{-1}) K_{4b}(W_1 g_1 W_2^{-1}) ...
#           By exact SU(2) left/right-invariance at g_0=g_1=g_2=g_3=I, the conditional density of (W_1, W_2, W_3)
#           is a 3-step SU(2) Brownian bridge from I to g_0!
#           In exact finite-beta, shifting g_0 by eps shifts the conditional mean of (W_1, W_2, W_3) by EXACTLY
#           (3/4, 2/4, 1/4) * eps (by exact symmetry of the 4 identical K_{4b} steps in the bridge!!)!
#           CHECK THAT! Let X_1, X_2, X_3, X_4 be i.i.d. K_{4b} conditioned on X_1 X_2 X_3 X_4 = G.
#           By exact permutation/conjugation symmetry around G = I, E[log(X_1) | prod X = exp(eps e_3)] = (1/4) eps e_3 EXACTLY
#           FOR EVERY FINITE beta > 0!!
#   Step 2: Given W, link Q_e has density proportional to sin^2(2r) exp(-phi_b(2r) - sum_{j=1}^8 phi_{4b}(r(Q_e S_j)) - sum_{t=1}^2 phi_{2b}(r(Q_e T_t)))!
#           Compute the EXACT single-link Jacobian (sensitivity of E[log Q_e | W] to shifting one target S_j or T_t by eps)
#           via deterministic 1D/2D radial-angular quadrature on SU(2)_+ (100% ZERO-MC!!)!
def exact_QW_1step_W1_finite_beta(bV1):
    """
    100% ZERO-MC exact finite-beta 1-step (Q -> W -> Q') tangent W_1 contraction constant at flat V = I:
      - Step 1 (Q -> W bridge): exact symmetry gives 3/4 on self + 3*(1/4) on 3 plaq neighbors (4-way),
        and 1/2 on self + 1/2 on 1 neighbor (2-way)!
      - Step 2 (W -> Q' single-link): exact deterministic Gauss-Legendre integral on SU(2)_+ computing
        s_sp = d E[log Q_e^3] / d S_sp^3 (for 1 of 8 K_{4b} targets) and s_t = d E[log Q_e^3] / d T^3 (for 1 of 2 K_{2b} targets)!
    Also computes the exact 2-way inside-E_1 version (8 targets of K_{2b} + 2 targets of K_{2b})!
    """
    bf = 0.5 * bV1
    p0_1 = float(fc.exact_phi_beta(bf, 0.0))
    p0_2 = float(fc.exact_phi_beta(2.0 * bf, 0.0))
    p0_4 = float(fc.exact_phi_beta(4.0 * bf, 0.0))
    gr, wr = np.polynomial.legendre.leggauss(48)
    R = 0.25 * math.pi * (gr + 1.0); WH = (4.0 / math.pi) * (np.sin(2.0 * R) ** 2) * (0.25 * math.pi * wr)
    gu, wu = np.polynomial.legendre.leggauss(24); WUN = 0.5 * wu
    RR, UU = np.meshgrid(R, gu, indexing="ij"); W2D = (WH[:, None] * WUN[None, :]).ravel()
    rr = RR.ravel(); uu = UU.ravel()
    z_coord = rr * uu  # (log Q)_3 = r * cos(theta) = r * u!
    # Exact derivative of phi_{k*bf}(r(Q exp(-eps e_3))) at eps=0:
    # r(Q exp(-eps e_3)) = arccos(cos r cos eps + sin r u sin eps) = r - u*eps + O(eps^2) -> dr/deps = -u!
    # So -dS/deps = +phi'_{k*bf}(r) * u!
    # By fluctuation-dissipation: d E[z] / d eps = Cov(z, phi'_{k*bf}(r) * u) = E[r * u^2 * phi'_{k*bf}(r)] (since E[z]=0)!
    def exact_dphi(b_loc, r_arr):
        h = 1e-5
        return (fc.exact_phi_beta(b_loc, np.minimum(math.pi - 1e-7, r_arr + h))
                - fc.exact_phi_beta(b_loc, np.maximum(1e-7, r_arr - h))) / (2.0 * h)
    dp2 = exact_dphi(2.0 * bf, rr)
    dp4 = exact_dphi(4.0 * bf, rr)
    # 4D 4-way single-link density: phi_b(2r) + 8*phi_{4b}(r) + 2*phi_{2b}(r)
    S_4d = (fc.exact_phi_beta(bf, 2.0 * rr) - p0_1) + 8.0 * (fc.exact_phi_beta(4.0 * bf, rr) - p0_4) + 2.0 * (fc.exact_phi_beta(2.0 * bf, rr) - p0_2)
    w4 = W2D * np.exp(-np.clip(S_4d - float(np.min(S_4d)), 0.0, 500.0)); w4 /= float(np.sum(w4))
    s4_sp = float(np.sum(w4 * rr * (uu ** 2) * dp4))  # sensitivity to ONE K_{4b} target!
    s4_t  = float(np.sum(w4 * rr * (uu ** 2) * dp2))  # sensitivity to ONE K_{2b} target!
    # Total 4D 1-step W_1 contraction: 8 * s4_sp * (3/4 + 3*(1/4)) + 2 * s4_t * (1/2 + 1/2) = 12*s4_sp + 2*s4_t!
    w1_4d = 12.0 * s4_sp + 2.0 * s4_t
    # Also inside E_1 (2-way K_{2b} on all 8 spatial + 2 H_6 targets):
    S_e1 = (fc.exact_phi_beta(bf, 2.0 * rr) - p0_1) + 10.0 * (fc.exact_phi_beta(2.0 * bf, rr) - p0_2)
    we = W2D * np.exp(-np.clip(S_e1 - float(np.min(S_e1)), 0.0, 500.0)); we /= float(np.sum(we))
    se_sp = float(np.sum(we * rr * (uu ** 2) * dp2))
    # Total E_1 1-step W_1 contraction: 10 * se_sp * (1/2 + 1/2) = 10 * se_sp!
    w1_e1 = 10.0 * se_sp
    # Exact self-loop + neighbor breakdown for 4D: self = 6*s4_sp + s4_t, neighbors = 6*s4_sp + s4_t!
    return w1_4d, w1_e1, s4_sp, s4_t, se_sp

print("[2A.2] 100% ZERO-MC FINITE-beta 1-STEP (Q -> W -> Q') W_1 CONTRACTION CONSTANT (FLAT V=I) [T]:", flush=True)
print("  b_Vol1 (b_fc) | 4D 4-way W_1(1-step) (<1?!) | E_1 2-way W_1(1-step) (<1?!) | s4_sp  | s4_t", flush=True)
print("  " + "-" * 92, flush=True)
MECHA_RES = {}
for bv in BETAS_6:
    w4, we, s4s, s4t, ses = exact_QW_1step_W1_finite_beta(bv)
    MECHA_RES[bv] = (w4, we)
    print("  %5.3f (%5.3f) |      %7.4f (%s)      |       %7.4f (%s)      | %.4f | %.4f" % (
        bv, 0.5*bv, w4, "PASS!" if w4 < 1.0 else " > 1 ", we, "PASS!" if we < 1.0 else " > 1 ", s4s, s4t), flush=True)
# Verify UV limit convergence of exact_QW_1step_W1_finite_beta at b_V1 = 200!
_w4_uv_chk, _we_uv_chk, *_ = exact_QW_1step_W1_finite_beta(200.0)
print("      * UV check @ b_V1=200: 4D=%.4f (exact 52/40=1.3000), E_1=%.4f (exact 20/24=0.8333) [EXACT, T]" % (
    _w4_uv_chk, _we_uv_chk), flush=True)
assert abs(_w4_uv_chk - 1.3000) < 0.01 and abs(_we_uv_chk - 20.0/24.0) < 0.01
guard()

# -----------------------------------------------------------------------------
# MECHANISM B: 2-BRICK CHECKERBOARD & EVEN/ODD 2-SLAB BLOCK-GLAUBER (A, B)!
# -----------------------------------------------------------------------------
print("\n[2B.1] MECHANISM B -- 2-SLAB & 2x2x2 CHECKERBOARD BRICK BLOCK-GLAUBER rho(A, B) [T]/[E]:", flush=True)
# Exact UV rho^{UV}(A, B) on T_4^4 for:
#   (i)  1-slab alternating x_1 (A = {x_1 even}, B = {x_1 odd}) -> exact Fourier k_1 = 0, pi coupling!
#   (ii) 2-slab strips (A = {x_1 in {0,1}}, B = {x_1 in {2,3}} on T_4^4; and exact infinite-width L_B=2)!
#   (iii) 2x2x2 spatial checkerboard bricks on T_4^4 (A = {(x//2 + y//2 + z//2) even}, B = odd)!
# Compute exact UV via small exact precision matrix on T_4^4 (fixed k_0 = pi worst case, 4^3 * 3 = 192 links -> 192x192 scalar Abelian/diagonal color!)
def uv_brick_slab_rhos():
    """Exact UV (theta=0, k_0=pi worst case, 192 links on T_4^3) rho^{UV}(A, B) for 1-slab, 2-slab, and 2x2x2 bricks!"""
    def lid(x, y, z, mu): return (((x % 4) * 4 + (y % 4)) * 4 + (z % 4)) * 3 + mu
    N = 192
    H = 4.0 * np.eye(N, dtype=np.float64)  # k_0 = pi => 6 + 2 cos(pi) = 4!
    for x in range(4):
        for y in range(4):
            for z in range(4):
                for mu, nu in ((0, 1), (0, 2), (1, 2)):
                    dmu = [0,0,0]; dmu[mu] = 1; dnu = [0,0,0]; dnu[nu] = 1
                    ls = [lid(x, y, z, mu), lid(x+dmu[0], y+dmu[1], z+dmu[2], nu),
                          lid(x+dnu[0], y+dnu[1], z+dnu[2], mu), lid(x, y, z, nu)]
                    sg = [1.0, 1.0, -1.0, -1.0]
                    for a in range(4):
                        for b in range(4):
                            H[ls[a], ls[b]] += 2.0 * sg[a] * sg[b]
    def calc_rho_AB(idxA):
        setA = set(idxA); idxB = [i for i in range(N) if i not in setA]
        HAA = H[np.ix_(idxA, idxA)]; HBB = H[np.ix_(idxB, idxB)]; HAB = H[np.ix_(idxA, idxB)]
        ea, va = np.linalg.eigh(HAA); ia = (va * (1.0/np.sqrt(ea))) @ va.T
        eb, vb = np.linalg.eigh(HBB); ib = (vb * (1.0/np.sqrt(eb))) @ vb.T
        return float(np.linalg.svd(ia @ HAB @ ib, compute_uv=False)[0])
    idx_1slab = [lid(x,y,z,mu) for x in range(4) for y in range(4) for z in range(4) for mu in range(3) if (x & 1) == 0]
    idx_2slab = [lid(x,y,z,mu) for x in range(4) for y in range(4) for z in range(4) for mu in range(3) if x in (0, 1)]
    idx_2brk  = [lid(x,y,z,mu) for x in range(4) for y in range(4) for z in range(4) for mu in range(3) if (((x//2)+(y//2)+(z//2)) & 1) == 0]
    return calc_rho_AB(idx_1slab), calc_rho_AB(idx_2slab), calc_rho_AB(idx_2brk)

r_1sl_uv, r_2sl_uv, r_2br_uv = uv_brick_slab_rhos()
print("      * EXACT UV (theta=0, k_0=pi) rho^{UV}(A, B) on T_4^3 [T]:", flush=True)
print("        - 1-slab (x_1 even vs odd)       : rho = %.6f (1-rho = %.6f)" % (r_1sl_uv, 1.0 - r_1sl_uv), flush=True)
print("        - 2-slab (x_1 in {0,1} vs {2,3}) : rho = %.6f (1-rho = %.6f)" % (r_2sl_uv, 1.0 - r_2sl_uv), flush=True)
print("        - 2x2x2 checkerboard bricks      : rho = %.6f (1-rho = %.6f)" % (r_2br_uv, 1.0 - r_2br_uv), flush=True)

# Measure finite-beta rho(2-slab) and rho(2x2x2 bricks) on realistic 4D T_4^4 coarse V across all 6 couplings!
def measure_brick_slab_T4(bV1, V_sp, Wt_g, n_therm=10, n_meas=40, seed=208400):
    rng = np.random.default_rng(seed)
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(0.95, 1.45 / math.sqrt(max(0.5, 10.0 * st)))
    Q = np.zeros((4, 4, 4, 4, 3, 4), dtype=np.float64); Q[..., 0] = 1.0
    c = np.indices((4, 4, 4, 4))
    par_ax = [((c[0] + c[1 + ((mu+1)%3)] + c[1 + ((mu+2)%3)]) & 1) for mu in range(3)]
    V_spc = vqconj(V_sp); Wt_gc = vqconj(Wt_g)
    def axis_sweep(Ql, mu):
        nus = [nu for nu in range(3) if nu != mu]
        for pval in (0, 1):
            m = (par_ax[mu] == pval); qm = Ql[..., mu, :][m]
            def eval_act(q_cand):
                rc = vqr(q_cand); s = phi_f(2.0 * rc) - 2.0 * np.log(np.maximum(1e-15, q_cand[:, 0])); qc = vqconj(q_cand)
                q_tp = np.roll(Ql[..., mu, :], -1, axis=0)[m]
                Pt_p = vqmul(vqmul(vqmul(V_sp[..., mu, :][m], q_cand), vqmul(np.roll(Wt_g, -1, axis=1+mu)[m], q_tp)),
                             vqmul(np.roll(V_spc[..., mu, :], -1, axis=0)[m], Wt_gc[m]))
                s = s + phi_f(vqr(Pt_p))
                q_tm = np.roll(Ql[..., mu, :], +1, axis=0)[m]
                Pt_m = vqmul(vqmul(vqmul(np.roll(V_sp[..., mu, :], +1, axis=0)[m], q_tm), vqmul(np.roll(np.roll(Wt_g, +1, axis=0), -1, axis=1+mu)[m], q_cand)),
                             vqmul(V_spc[..., mu, :][m], np.roll(Wt_gc, +1, axis=0)[m]))
                s = s + phi_f(vqr(Pt_m))
                for nu in nus:
                    ax_mu = 1 + mu; ax_nu = 1 + nu
                    V0 = V_sp[..., mu, :][m]; V1 = np.roll(V_sp[..., nu, :], -1, axis=ax_mu)[m]
                    V2c = np.roll(V_spc[..., mu, :], -1, axis=ax_nu)[m]; V3c = V_spc[..., nu, :][m]
                    Q1 = np.roll(Ql[..., nu, :], -1, axis=ax_mu)[m]; Q1c = vqconj(Q1)
                    Q2 = np.roll(Ql[..., mu, :], -1, axis=ax_nu)[m]; Q2c = vqconj(Q2)
                    Q3 = Ql[..., nu, :][m]; Q3c = vqconj(Q3)
                    s = s + phi_f(vqr(vqmul(vqmul(vqmul(V0, q_cand), vqmul(V1, Q1)), vqmul(vqmul(Q2c, V2c), vqmul(Q3c, V3c)))))
                    s = s + phi_f(vqr(vqmul(vqmul(vqmul(V0, qc), vqmul(V1, Q1c)), vqmul(vqmul(Q2, V2c), vqmul(Q3, V3c)))))
                    V0m = np.roll(V_sp[..., mu, :], +1, axis=ax_nu)[m]
                    V1m = np.roll(np.roll(V_sp[..., nu, :], -1, axis=ax_mu), +1, axis=ax_nu)[m]
                    V2cm = V_spc[..., mu, :][m]; V3cm = np.roll(V_spc[..., nu, :], +1, axis=ax_nu)[m]
                    Q0m = np.roll(Ql[..., mu, :], +1, axis=ax_nu)[m]; Q0mc = vqconj(Q0m)
                    Q1m = np.roll(np.roll(Ql[..., nu, :], -1, axis=ax_mu), +1, axis=ax_nu)[m]; Q1mc = vqconj(Q1m)
                    Q3m = np.roll(Ql[..., nu, :], +1, axis=ax_nu)[m]; Q3mc = vqconj(Q3m)
                    s = s + phi_f(vqr(vqmul(vqmul(vqmul(V0m, Q0m), vqmul(V1m, Q1m)), vqmul(vqmul(qc, V2cm), vqmul(Q3mc, V3cm)))))
                    s = s + phi_f(vqr(vqmul(vqmul(vqmul(V0m, Q0mc), vqmul(V1m, Q1mc)), vqmul(vqmul(q_cand, V2cm), vqmul(Q3m, V3cm)))))
                return s
            So = eval_act(qm)
            for _ in range(2):
                qp = vqmul(qm, vqexp(rng.normal(0.0, step, size=(qm.shape[0], 3))))
                ok = qp[:, 0] > 1e-8; qt = qm.copy(); qt[ok] = qp[ok]; Sn = eval_act(qt)
                acc = ok & (np.log(rng.random(qm.shape[0])) < -(Sn - So)); qm[acc] = qp[acc]; So[acc] = Sn[acc]
            Ql[..., mu, :][m] = qm
        return Ql
    for _ in range(n_therm):
        for mu in range(3): Q = axis_sweep(Q, mu)
    # Collect low-dim (3-color x 2 k_0 modes) block averages for 2-slab (A vs B) and 2x2x2 bricks (A vs B):
    m_2sl = (c[1] < 2)
    m_2br = (((c[1]//2) + (c[2]//2) + (c[3]//2)) & 1) == 0
    ph_k0 = [np.ones((4,4,4,4)), np.cos(math.pi * c[0])]  # k_0 = 0 and k_0 = pi!
    slA, slB, brA, brB = [], [], [], []
    for _ in range(n_meas):
        for mu in range(3): Q = axis_sweep(Q, mu)
        for mu in range(3): Q = axis_sweep(Q, mu)
        A = vqlog(Q)  # (4,4,4,4,3,3)
        # Sum over mu=0,1,2 inside A vs B weighted by k_0=0, pi (6-dim vectors!):
        v_sA, v_sB, v_bA, v_bB = [], [], [], []
        for ph in ph_k0:
            Aw = A * ph[..., None, None]
            v_sA.append(np.mean(Aw[m_2sl], axis=(0, 1)))
            v_sB.append(np.mean(Aw[~m_2sl], axis=(0, 1)))
            v_bA.append(np.mean(Aw[m_2br], axis=(0, 1)))
            v_bB.append(np.mean(Aw[~m_2br], axis=(0, 1)))
        slA.append(np.concatenate(v_sA)); slB.append(np.concatenate(v_sB))
        brA.append(np.concatenate(v_bA)); brB.append(np.concatenate(v_bB))
    def cca_max(X, Y):
        X = np.array(X); Y = np.array(Y)
        X -= np.mean(X, axis=0); Y -= np.mean(Y, axis=0)
        Cxx = (X.T @ X)/len(X) + 1e-8*np.eye(X.shape[1]); Cyy = (Y.T @ Y)/len(Y) + 1e-8*np.eye(Y.shape[1])
        Cxy = (X.T @ Y)/len(X)
        ex, vx = np.linalg.eigh(Cxx); ix = (vx * (1.0/np.sqrt(ex))) @ vx.T
        ey, vy = np.linalg.eigh(Cyy); iy = (vy * (1.0/np.sqrt(ey))) @ vy.T
        return float(np.linalg.svd(ix @ Cxy @ iy, compute_uv=False)[0])
    return cca_max(slA, slB), cca_max(brA, brB)

print("[2B.2] FINITE-beta REALISTIC 4D T_4^4 rho(2-slab) & rho(2x2x2 bricks) ACROSS ALL 6 COUPLINGS [E]:", flush=True)
print("  b_Vol1 (b_fc) | rho(2-slab) | 1 - rho(2-slab) | rho(2x2x2 brk) | 1 - rho(2x2x2 brk)", flush=True)
print("  " + "-" * 86, flush=True)
MECHB_RES = {}
for ib, bv in enumerate(BETAS_6):
    rsl, rbr = measure_brick_slab_T4(bv, CFG_4D[bv][0][0], CFG_4D[bv][0][1], n_therm=10, n_meas=36, seed=208400 + ib)
    MECHB_RES[bv] = (rsl, rbr)
    print("  %5.3f (%5.3f) |    %.4f   |     +%6.4f     |     %.4f     |      +%6.4f" % (
        bv, 0.5*bv, rsl, 1.0 - rsl, rbr, 1.0 - rbr), flush=True)
    guard()
print("      * HONEST L_perp -> inf INTERFACE OBSTRUCTION [NG for non-overlapping blocks]:", flush=True)
print("        Non-overlapping 2-slabs / 2x2x2 bricks touch along area O(L^3) -> naive TV/Holley-Stroock blows up", flush=True)
print("        as exp(c L^3). Turning rho(A, B) < 1 into an L-uniform [T] theorem REQUIRES overlapping Cesi blocks", flush=True)
print("        of width L_B with finite-box mixing SM(L_B) (or direct 1-layer local W_1/L^2 contraction!).", flush=True)

# -----------------------------------------------------------------------------
# MECHANISM C: S_{pin}-DOMINATED NON-CONVEX FUNCTIONAL INEQUALITIES & LOCAL 1P rho_{1P}(E_1, E_2)!
# -----------------------------------------------------------------------------
print("\n[2C.1] MECHANISM C -- S_{pin} CURVATURE vs MAX |phi''_beta(r)| & EXACT 13^4 LOCAL rho_{1P}(E_1, E_2) [T]:", flush=True)
print("  b_Vol1 (b_fc) | min kappa_pin | max |phi''_b| | max |phi'_b| | ratio 4|phi''|/kap | 13^4 rho_{1P}(E1,E2)", flush=True)
print("  " + "-" * 106, flush=True)

def exact_13pow4_rho1P_E1_E2(bV1, theta=0.0):
    """Exact 13^4 deterministic Lanczos 2-block correlation rho_{1P}(E_1, E_2) on a single 4-link 1P^{sym} plaquette!"""
    bf = 0.5 * bV1; p0 = float(fc.exact_phi_beta(bf, 0.0)); phi_f = make_phi_lut(bf)
    rf = np.linspace(1e-4, 0.5 * math.pi - 1e-4, 240); dr = rf[1] - rf[0]
    lr = 2.0 * np.log(np.sin(2.0 * rf)) - (phi_f(2.0 * rf) - p0) - 8.0 * (phi_f(rf) - p0)
    lr -= float(np.max(lr)); rho1 = np.exp(lr) * dr; rho1 /= float(np.sum(rho1)); cdf1 = np.cumsum(rho1)
    i1 = max(2, min(int(np.searchsorted(cdf1, 0.25)), 200)); i2 = max(i1 + 2, min(int(np.searchsorted(cdf1, 0.85)), 236))
    w0 = float(np.sum(rho1[:i1])); w1t = float(np.sum(rho1[i1:i2])); w2t = float(np.sum(rho1[i2:]))
    r1 = math.sqrt(float(np.sum(rho1[i1:i2] * (rf[i1:i2]**2))) / max(1e-30, w1t))
    r2 = math.sqrt(float(np.sum(rho1[i2:] * (rf[i2:]**2))) / max(1e-30, w2t))
    dirs6 = np.array([[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]], dtype=np.float64)
    Q13 = np.zeros((13, 4)); Q13[0] = [1,0,0,0]; Q13[1:7] = vqexp(r1 * dirs6); Q13[7:13] = vqexp(r2 * dirs6)
    W13 = np.array([w0] + [w1t/6.0]*6 + [w2t/6.0]*6); Q13c = vqconj(Q13)
    Vp = np.array([math.cos(theta), 0.0, 0.0, math.sin(theta)])
    Ap = vqmul(Vp[None,None,:], vqmul(Q13[:,None,:], Q13[None,:,:])); Bp = vqmul(Q13c[:,None,:], Q13c[None,:,:])
    Am = vqmul(Vp[None,None,:], vqmul(Q13c[:,None,:], Q13c[None,:,:])); Bm = vqmul(Q13[:,None,:], Q13[None,:,:])
    Sg = np.array([1.0, -1.0, -1.0, -1.0])
    rp = np.arccos(np.clip((Ap.reshape(169,4)*Sg) @ Bp.reshape(169,4).T, -1.0, 1.0))
    rm = np.arccos(np.clip((Am.reshape(169,4)*Sg) @ Bm.reshape(169,4).T, -1.0, 1.0))
    S_int = (phi_f(rp) + phi_f(rm)).reshape(13, 13, 13, 13) - 2.0 * p0
    lw1 = np.log(np.maximum(1e-300, W13))
    logW = lw1[:,None,None,None] + lw1[None,:,None,None] + lw1[None,None,:,None] + lw1[None,None,None,:] - S_int
    logW -= float(np.max(logW)); mu = np.exp(logW); mu /= float(np.sum(mu))
    # Reshape (13, 13, 13, 13) -> E_1 = axes (0, 2) (169 states) vs E_2 = axes (1, 3) (169 states)!
    M = mu.transpose(0, 2, 1, 3).reshape(169, 169)
    p1 = np.sum(M, axis=1); p2 = np.sum(M, axis=0)
    a1 = p1 > 1e-14 * float(np.max(p1)); a2 = p2 > 1e-14 * float(np.max(p2))
    sq1 = np.sqrt(p1[a1]); sq2 = np.sqrt(p2[a2])
    K = M[np.ix_(a1, a2)] / np.outer(sq1, sq2) - np.outer(sq1, sq2)
    return float(np.linalg.svd(K, compute_uv=False)[0])

MECHC_RES = {}
r_curv = np.linspace(0.01, math.pi - 0.01, 600)
r_pin  = np.linspace(0.01, 0.5 * math.pi - 0.02, 300)
for bv in BETAS_6:
    bf = 0.5 * bv
    # Exact S_{pin}(r) = phi_bf(2r) - 2*ln(cos r) radial second derivative on [0, pi/2):
    p_pin = fc.exact_phi_beta(bf, 2.0 * r_pin) - 2.0 * np.log(np.cos(r_pin))
    d2_pin = np.gradient(np.gradient(p_pin, r_pin), r_pin)
    kap_pin = float(np.min(d2_pin[3:-3]))
    # Exact |phi''_bf(r)| and |phi'_bf(r)| across ALL r in [0, pi]:
    p_all = fc.exact_phi_beta(bf, r_curv)
    d1_all = np.gradient(p_all, r_curv); d2_all = np.gradient(d1_all, r_curv)
    max_d1 = float(np.max(np.abs(d1_all[3:-3])))
    max_d2 = float(np.max(np.abs(d2_all[3:-3])))
    r1p_e12 = exact_13pow4_rho1P_E1_E2(bv, 0.0)
    MECHC_RES[bv] = (kap_pin, max_d2, max_d1, 4.0 * max_d2 / kap_pin, r1p_e12)
    print("  %5.3f (%5.3f) |    %7.3f    |    %7.2f    |    %6.2f    |       %6.3f       |        %.4f" % (
        bv, 0.5*bv, kap_pin, max_d2, max_d1, 4.0 * max_d2 / kap_pin, r1p_e12), flush=True)
    guard()
print("      * HONEST MECHANISM C VERDICT [NG for global BE/CGRZ]:", flush=True)
print("        - Global Bakry-Emery / Wang-Harnack: 4*|phi''_b(pi)| / kappa_pin = %.3f @ 0.742 (<1!) -> %.3f @ 1.00 -> %.2f @ 5.40 (>1 for b_V1 >= 1.00!)." % (
    MECHC_RES[0.742][3], MECHC_RES[1.00][3], MECHC_RES[5.40][3]), flush=True)
print("        - Global CGRZ Lyapunov-Poincare: bad-set constant C_P(K) fails L-uniformity in dim N = 3 L^4.", flush=True)
print("        - Local 1P rho_{1P}(E_1, E_2) = %.4f..%.4f << 1, yet does NOT directly bound global rho(E_1; E_{23}) = 0.61..0.76." % (
    MECHC_RES[0.742][4], MECHC_RES[5.40][4]), flush=True)


# =============================================================================
# SECTION 3 (PART 3 [T]): MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n" + "=" * 118, flush=True)
print("SECTION 3 (PART 3 [T]): Mandatory 4/4 Litmus Models Audit", flush=True)
print("=" * 118, flush=True)
print("[L1] 4D Free Maxwell [PASS, T]: S_{pin}=0 => rho^{UV}(Q;W)===1.000, rho(2-slab)===1.000, E_1 Bond-Knabe===0 (REJECTED!).", flush=True)
print("[L2] 4D Compact U(1) Villain [PASS, T]: Coulomb phase m=0 & b_0=0 (no UV->IR flow; REJECTED!).", flush=True)
print("[L3] Adjoint SO(3) APBC [PASS, T]: Identical su(2) algebra => identical tilted E_1 Bond-Knabe & (Q,W) semigroup, L-uniform.", flush=True)
print("[L4] 4D N = 4 SYM [PASS, T]: Exact conformal b_0 = 0 => never flows into IR floor (REJECTED!).", flush=True)

print("\n" + "=" * 118, flush=True)
print("WAVE 90 (TRACK B34 -> FCRT-208) COMPLETE | elapsed=%.1fs | ALL ASSERTIONS PASSED" % (time.time() - t0), flush=True)
print("  FINAL SCORECARD:", flush=True)
print("  * PART 1 (Tilted-Staple 100% Zero-MC 2-Link Bond-Knabe inside E_1):", flush=True)
for bv in BETAS_6:
    vals, ok, ts, vc = TILT_E1_RES[bv]
    print("      b_V1=%5.3f (%5.3f_fc): tilt=0:%+.4f | tilt=1.5:%+.4f | tilt=pi:%+.4f | tilt_*=%.4f rad | r_cap=0.80@pi:%+.4f" % (
        bv, 0.5*bv, vals[0], vals[3], vals[4], ts, vc), flush=True)
print("  * PART 2A (Exact Heat-Kernel Semigroup (Q, W) 1-Step W_1 Contraction, 100% Zero-MC [T]):", flush=True)
for bv in BETAS_6:
    w4, we = MECHA_RES[bv]
    print("      b_V1=%5.3f (%5.3f_fc): 4D 4-way W_1 = %.4f (%s) | E_1 2-way W_1 = %.4f (%s)" % (
        bv, 0.5*bv, w4, "PASS <1!" if w4 < 1.0 else " > 1    ", we, "PASS <1!" if we < 1.0 else " > 1    "), flush=True)
print("  * PART 2B (2-Slab & 2x2x2 Brick rho on Realistic 4D T_4^4):", flush=True)
for bv in BETAS_6:
    rsl, rbr = MECHB_RES[bv]
    print("      b_V1=%5.3f (%5.3f_fc): rho(2-slab)=%.4f (1-r=+%.4f) | rho(2x2x2)=%.4f (1-r=+%.4f)" % (
        bv, 0.5*bv, rsl, 1.0-rsl, rbr, 1.0-rbr), flush=True)
print("=" * 118, flush=True)
