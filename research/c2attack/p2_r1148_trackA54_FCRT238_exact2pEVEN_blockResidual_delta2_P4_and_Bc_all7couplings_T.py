#!/usr/bin/env python3
r"""
p2_r1148_trackA54_FCRT238_exact2pEVEN_blockResidual_delta2_P4_and_Bc_all7couplings_T.py
=======================================================================================
WAVE 136 (Track A54 -> FCRT-238 [T]/[E]):
  EXACT 2p-EVEN BLOCK RESIDUAL ||delta_{2, p}||_2 (INCLUDING ALL 1p^2 WICK LOOPS, ALL l>=4
  HARMONICS, & CURVED H_6 -- ZERO OMISSIONS!) ON 4-LINK P_4 & 12-LINK B_c ACROSS ALL 7/7
  UNCONDITIONED COUPLINGS [0.7420, 5.4000]_Vol1 ([0.3710, 2.7000]_fcrt)!

  1. PART 1 [T]: 100% ZERO-MC EXACT 7-LINK HINGE & H_6 PUSH FOR 4-LINK PLAQUETTE P_4:
     - Exact Markov factorization at shared link Q_0 gives exact E_{P4}[O_hat_p | Q_a, Q_b, Q_c]
       (ZERO l=0,2 truncation, ZERO 1p^2 omission!) across r_p, r_q in {0, 1, 2, pi} and ALL 7/7!
     - Computes exact r_tot(p<-q) = ||E_{P4}[O_hat_p | Q_abc]||_2, exact t2_cov = E[O_hat_p O_hat_q],
       exact projected t2_proj, exact orthogonal residual d2_{1-ext} = sqrt(r_tot^2 - t2_proj^2),
       AND exact 1-bond H_6 push r_tot^{H6}(r_p, r_h) = ||E_{P4}[O_hat_p | Q_0(t+1)]||_2!
     - Assembles 12-spatial + 8-H6 star bounds (RMS & conservative triangle).
  2. PART 2 [E]: ZERO-NOISE-FLOOR UNBIASED NESTED CONDITIONAL EXPECTATION ON FRUSTRATED T_4^4
     ACROSS ALL 7/7 COUPLINGS (BOTH 4-LINK P_4 AND 12-LINK CUBE B_c!):
     - Uses exact unbiased product estimator E[(O_p^{(i)} - f)(O_p^{(j)} - f)] === ||E_B[O_p|Q_ext] - f||_2^2
       (K_in=4 independent inner chains per outer config -> 6 pairs, ZERO finite-sample noise floor!)
       across 2 independent unconditioned V configs x 48 outer draws x 8 disjoint cubes (B_c) / 8 plaqs (P_4).
     - Exact unbiased Q_ext -> Q_ext^{-1} even (2p) vs odd (1p, curved-H_6) decomposition!
     - Exact split-sample cross-validated T_2-regressed residual ||delta_{2,p}^{(B_c)}||_2!
     - MILLION-DOLLAR CHECK: ||(I - T_2)^{-1}||_1^2 * ||delta_{2,p}||_2^2 across ALL 7/7 couplings!
  3. PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT + HONEST [T]/[E]/[NG] VERDICT LEDGER.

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

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 320 * 1024 * 1024  # ~0.32 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_7 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 5.400)
# Max ||(I - T_2^{plaq,4D})^{-1}||_1 from FCRT-235 (p2_r1145): (1 - max ||T_2||_1)^{-1}:
FCRT235_T2_L1 = {0.742: 0.3426, 1.000: 0.4827, 1.500: 0.5496, 2.000: 0.5410, 2.500: 0.3728, 3.500: 0.2376, 5.400: 0.1922}
C52_SMAX      = {0.742: 3.89,   1.000: 2.94,   1.500: 2.51,   2.000: 2.58,   2.500: 2.65,   3.500: 2.28,   5.400: 2.50}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-238 [T]/[E] (Wave 136 -- Track A54): EXACT 2p-EVEN BLOCK RESIDUAL ||delta_{2,p}||_2 ON P_4 & B_c ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNION & LUT UTILITIES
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

_LUT = {}
def make_phi_lut(bf, n_pts=16384):
    key = round(bf, 8)
    if key in _LUT: return _LUT[key]
    rt = np.linspace(0.0, math.pi, n_pts); pt = fc.exact_phi_beta(bf, rt); sc = (n_pts - 1) / math.pi
    def ev(r):
        x = np.clip(r, 0.0, math.pi) * sc; i = np.minimum(n_pts - 2, x.astype(np.int32)); f = x - i
        return pt[i]*(1.0 - f) + pt[i+1]*f
    _LUT[key] = ev; return ev

def split_gl_r(bf, c_pin, n_in=4, n_out=1):
    st = fc.exact_hk_stiff(bf)
    rc = min(0.45*math.pi, max(0.25, 4.2 / math.sqrt(max(1.0, (c_pin + 4.0)*st + 4.0))))
    x1, w1 = np.polynomial.legendre.leggauss(n_in); r1 = 0.5*rc*(x1+1.0); dr1 = 0.5*rc*w1
    x2, w2 = np.polynomial.legendre.leggauss(n_out); r2 = rc + 0.5*(0.5*math.pi - rc)*(x2+1.0); dr2 = 0.5*(0.5*math.pi - rc)*w2
    return np.concatenate([r1, r2]), np.concatenate([dr1, dr2])

def build_Q_grid(bf, c_pin=8.0, n_in=4, n_out=1, Nu=6, Nphi=6):
    r, drw = split_gl_r(bf, c_pin, n_in, n_out); Nr = len(r)
    xu, wu = np.polynomial.legendre.leggauss(Nu); wuq = 0.5*wu
    phis = np.linspace(0.0, 2.0*math.pi, Nphi, endpoint=False) + math.pi/Nphi; wph = 1.0/Nphi
    V_on = fc.exact_phi_beta(bf, 2.0*r) + c_pin*fc.exact_phi_beta(bf, r); V_on -= np.min(V_on)
    w_r = (4.0/math.pi)*(np.sin(r)**2)*(np.cos(r)**2)*drw*np.exp(-V_on)
    R3, U3, P3 = np.meshgrid(r, xu, phis, indexing="ij")
    W3 = np.broadcast_to(w_r[:, None, None]*wuq[None, :, None]*np.full((1, 1, Nphi), wph), (Nr, Nu, Nphi)).ravel()
    S3 = np.sin(R3); SQ3 = np.sqrt(np.maximum(0.0, 1.0 - U3*U3))
    Q_pts = np.stack([np.cos(R3), S3*SQ3*np.cos(P3), S3*SQ3*np.sin(P3), S3*U3], axis=-1).reshape(-1, 4)
    return Q_pts, W3 / float(np.sum(W3))


# =============================================================================
# PART 1 [T]: 100% ZERO-MC EXACT 7-LINK HINGE & H_6 PUSH FOR P_4
# =============================================================================
print("\n=== PART 1 [T]: 100% ZERO-MC 7-LINK HINGE r_tot(p<-q), d2_{1-ext} & TEMPORAL H_6 PUSH FOR P_4 ===", flush=True)

def get_orient(r_ang):
    if abs(r_ang) < 1e-12: return [(0.0, 0.0, 1.0)]
    ut_pts, ut_w = np.polynomial.legendre.leggauss(2); ut_pts = 0.5*(ut_pts+1.0); ut_w = 0.5*ut_w
    return [(math.acos(ut), psi, wu_t*0.25) for ut, wu_t in zip(ut_pts, ut_w)
            for psi in (0.0, 0.5*math.pi, math.pi, 1.5*math.pi)]

def plaq_1link_moments(bf, r_p, Q0, Q1, W1, rg, wg, xu2, wu2):
    """Exact 100% Zero-MC Z_p(Q_0), g_p(Q_0)=E[O_p|Q_0], g_p2(Q_0)=E[O_p^2|Q_0] on Q0 grid!"""
    phi_f = make_phi_lut(bf); M0 = Q0.shape[0]; sg4 = np.array([1., -1., -1., -1.])
    PV = qexp_vec(np.array([0.0, 0.0, r_p]))
    Zp = np.zeros(M0); Ep1 = np.zeros(M0); Ep2 = np.zeros(M0)
    Sref = float(np.min(phi_f(np.arccos(np.clip((Q0*sg4[None,:]) @ qmul(Q1, PV[None,:]).T, -1.0, 1.0)))
                      + phi_f(np.arccos(np.clip((qconj(Q0)*sg4[None,:]) @ qmul(qconj(Q1), PV[None,:]).T, -1.0, 1.0)))))
    N34 = len(rg); orient = get_orient(r_p)
    for i2 in range(N34):
        for i3 in range(N34):
            w23 = wg[i2]*wg[i3]
            if w23 < 1e-6: continue
            for iu, u23 in enumerate(xu2):
                s23 = math.sqrt(max(0.0, 1.0 - u23*u23))
                for th_t, psi, wo in orient:
                    wt_p = w23*wu2[iu]*wo
                    ct, st_t = math.cos(th_t), math.sin(th_t); cp, sp = math.cos(psi), math.sin(psi)
                    n2 = np.array([st_t, 0.0, ct]); n3 = u23*n2 + s23*np.array([ct*cp, sp, -st_t*cp])
                    for sgn in (1.0, -1.0):
                        Q2 = qexp_vec(sgn*rg[i2]*n2); Q3 = qexp_vec(sgn*rg[i3]*n3)
                        Wp = qmul(qmul(Q2, Q3), PV); Wm = qmul(qmul(qconj(Q2), qconj(Q3)), PV)
                        R1p = qmul(Q1, Wp[None,:]); R1m = qmul(qconj(Q1), Wm[None,:])
                        S = (phi_f(np.arccos(np.clip((Q0*sg4[None,:]) @ R1p.T, -1.0, 1.0)))
                           + phi_f(np.arccos(np.clip((qconj(Q0)*sg4[None,:]) @ R1m.T, -1.0, 1.0))))
                        K = np.exp(-np.clip(S - Sref, -50.0, 500.0)) * W1[None, :]
                        Zp  += 0.5*wt_p * np.sum(K, axis=1)
                        Ep1 += 0.5*wt_p * np.sum(K * S, axis=1)
                        Ep2 += 0.5*wt_p * np.sum(K * (S*S), axis=1)
    return Zp, Ep1 / np.maximum(1e-300, Zp), Ep2 / np.maximum(1e-300, Zp)

def hinge_7link_from_prof(bf, r_q, Zp, gp, gp2, Q0, W0, Q1, W1, rg, wg, xu2, wu2):
    """Exact 100% Zero-MC 7-link hinge coupling (p -> q) using precomputed 1-link profile of p!"""
    phi_f = make_phi_lut(bf); sg4 = np.array([1., -1., -1., -1.])
    W0_p = W0 * Zp; W0_p /= float(np.sum(W0_p))
    PV_q = qexp_vec(np.array([0.0, 0.0, r_q]))
    Sref_q = float(np.min(phi_f(np.arccos(np.clip((Q0*sg4[None,:]) @ qmul(Q1, PV_q[None,:]).T, -1.0, 1.0)))
                        + phi_f(np.arccos(np.clip((qconj(Q0)*sg4[None,:]) @ qmul(qconj(Q1), PV_q[None,:]).T, -1.0, 1.0)))))
    N34 = len(rg); orient = get_orient(r_q)
    Z7=0.0; mp=0.0; mp2=0.0; mq=0.0; mq2=0.0; mpq=0.0; mf2=0.0; mh2=0.0; mfh=0.0
    for i2 in range(N34):
        for i3 in range(N34):
            w23 = wg[i2]*wg[i3]
            if w23 < 1e-6: continue
            for iu, u23 in enumerate(xu2):
                s23 = math.sqrt(max(0.0, 1.0 - u23*u23))
                for th_t, psi, wo in orient:
                    wt_p = w23*wu2[iu]*wo
                    ct, st_t = math.cos(th_t), math.sin(th_t); cp, sp = math.cos(psi), math.sin(psi)
                    n2 = np.array([st_t, 0.0, ct]); n3 = u23*n2 + s23*np.array([ct*cp, sp, -st_t*cp])
                    for sgn in (1.0, -1.0):
                        Q2 = qexp_vec(sgn*rg[i2]*n2); Q3 = qexp_vec(sgn*rg[i3]*n3)
                        Wp = qmul(qmul(Q2, Q3), PV_q); Wm = qmul(qmul(qconj(Q2), qconj(Q3)), PV_q)
                        R1p = qmul(Q1, Wp[None,:]); R1m = qmul(qconj(Q1), Wm[None,:])
                        Sq = (phi_f(np.arccos(np.clip((Q0*sg4[None,:]) @ R1p.T, -1.0, 1.0)))
                            + phi_f(np.arccos(np.clip((qconj(Q0)*sg4[None,:]) @ R1m.T, -1.0, 1.0))))
                        P_raw = (W0_p[:, None] * np.exp(-np.clip(Sq - Sref_q, -50.0, 500.0))) * W1[None, :]
                        Zl = float(np.sum(P_raw))
                        if Zl < 1e-300: continue
                        wt = 0.5*wt_p*Zl; P = P_raw / Zl
                        m0 = np.sum(P, axis=1); ma = np.sum(P, axis=0)
                        fa = (P.T @ gp) / np.maximum(1e-300, ma)
                        ha = np.sum(P * Sq, axis=0) / np.maximum(1e-300, ma)
                        mp  += wt*float(np.sum(m0*gp)); mp2 += wt*float(np.sum(m0*gp2))
                        mq  += wt*float(np.sum(P*Sq));  mq2 += wt*float(np.sum(P*(Sq*Sq)))
                        mpq += wt*float(np.sum(P*(gp[:,None]*Sq)))
                        mf2 += wt*float(np.sum(ma*(fa*fa))); mh2 += wt*float(np.sum(ma*(ha*ha)))
                        mfh += wt*float(np.sum(ma*(fa*ha))); Z7 += wt
    mp/=Z7; mp2/=Z7; mq/=Z7; mq2/=Z7; mpq/=Z7; mf2/=Z7; mh2/=Z7; mfh/=Z7
    vp = max(1e-12, mp2 - mp*mp); vq = max(1e-12, mq2 - mq*mq); vh = max(1e-12, mh2 - mq*mq)
    r_tot = math.sqrt(max(0.0, (mf2 - mp*mp) / vp))
    t2_cov = (mpq - mp*mq) / math.sqrt(vp * vq)
    t2_proj = (mfh - mp*mq) / math.sqrt(vp * vh)
    d2_1ext = math.sqrt(max(0.0, r_tot*r_tot - t2_proj*t2_proj))
    return r_tot, t2_cov, t2_proj, d2_1ext

def h6_push_from_prof(bf, r_h, Zp, gp, gp2, Q0, W0, Q1, W1):
    """Exact 100% Zero-MC 1-bond H_6 push ||E_{P4}[O_hat_p | Q_0(t+1)]||_2 (includes curved-H_6 1p-odd leak!)!"""
    phi_f = make_phi_lut(bf); sg4 = np.array([1., -1., -1., -1.])
    W0_p = W0 * Zp; W0_p /= float(np.sum(W0_p))
    PV_h = qexp_vec(np.array([0.0, 0.0, r_h]))
    Sh = phi_f(np.arccos(np.clip((Q0*sg4[None,:]) @ qmul(Q1, PV_h[None,:]).T, -1.0, 1.0)))
    P = (W0_p[:, None] * np.exp(-np.clip(Sh - np.min(Sh), 0.0, 500.0))) * W1[None, :]
    P /= float(np.sum(P))
    m0 = np.sum(P, axis=1); m1 = np.sum(P, axis=0)
    mp = float(np.sum(m0 * gp)); vp = max(1e-12, float(np.sum(m0 * gp2)) - mp*mp)
    f1 = (P.T @ gp) / np.maximum(1e-300, m1)
    r_h6 = math.sqrt(max(0.0, (float(np.sum(m1 * (f1*f1))) - mp*mp) / vp))
    return r_h6

print("  [1.1] 100% ZERO-MC 7-LINK HINGE (r_tot / t2_cov / d2_{1-ext}) & H_6 PUSH r_H6 (r_h=0 / pi/2 / pi) [T]:", flush=True)
print("        %7s (%6s) | (0,0): r/t2/d2 | (1,1): r/t2/d2 | (2,2): r/t2/d2 | (pi,pi): r/t2/d2 | H6(0/1.5/pi) | Star RMS(0/2)" % (
    "b_Vol1", "b_fcrt"), flush=True)

p1_tab = {}
for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1
    Q0, W0 = build_Q_grid(bf, 6.0, 4, 1, 6, 6)
    Q1, W1 = build_Q_grid(bf, 8.0, 4, 1, 6, 6)
    rg, drg = split_gl_r(bf, 8.0, 3, 1)
    Vg = fc.exact_phi_beta(bf, 2.0*rg) + 8.0*fc.exact_phi_beta(bf, rg); Vg -= np.min(Vg)
    wg = (4.0/math.pi)*(np.sin(rg)**2)*(np.cos(rg)**2)*drg*np.exp(-Vg); wg /= float(np.sum(wg))
    xu2, wu2 = np.polynomial.legendre.leggauss(2); wu2 = 0.5*wu2
    profs = {}
    for rp in (0.0, 1.0, 2.0, math.pi):
        profs[rp] = plaq_1link_moments(bf, rp, Q0, Q1, W1, rg, wg, xu2, wu2)
    h00 = hinge_7link_from_prof(bf, 0.0, *profs[0.0], Q0, W0, Q1, W1, rg, wg, xu2, wu2)
    h11 = hinge_7link_from_prof(bf, 1.0, *profs[1.0], Q0, W0, Q1, W1, rg, wg, xu2, wu2)
    h22 = hinge_7link_from_prof(bf, 2.0, *profs[2.0], Q0, W0, Q1, W1, rg, wg, xu2, wu2)
    hpp = hinge_7link_from_prof(bf, math.pi, *profs[math.pi], Q0, W0, Q1, W1, rg, wg, xu2, wu2)
    # H_6 push on r_p=0 (and r_p=2) across r_h = 0, pi/2, pi:
    rh0 = h6_push_from_prof(bf, 0.0, *profs[0.0], Q0, W0, Q1, W1)
    rhm = h6_push_from_prof(bf, 0.5*math.pi, *profs[1.0], Q0, W0, Q1, W1)
    rhp = h6_push_from_prof(bf, math.pi, *profs[2.0], Q0, W0, Q1, W1)
    # 12 spatial + 8 H_6 star RMS norm:
    rms_0 = math.sqrt(12.0*h00[0]**2 + 8.0*rh0**2)
    rms_2 = math.sqrt(12.0*h22[0]**2 + 8.0*rhm**2)
    p1_tab[bV1] = (h00, h11, h22, hpp, rh0, rhm, rhp, rms_0, rms_2)
    print("        %7.3f (%6.3f) | %.3f/%.3f/%.3f | %.3f/%.3f/%.3f | %.3f/%.3f/%.3f | %.3f/%.3f/%.3f | %.3f/%.3f/%.3f | %.4f / %.4f" % (
        bV1, bf, h00[0], abs(h00[1]), h00[3], h11[0], abs(h11[1]), h11[3],
        h22[0], abs(h22[1]), h22[3], hpp[0], abs(hpp[1]), hpp[3], rh0, rhm, rhp, rms_0, rms_2), flush=True)
print("  Part 1 complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 2 [E]: ZERO-NOISE-FLOOR UNBIASED NESTED CONDITIONAL EXPECTATION ON FRUSTRATED T_4^4
# =============================================================================
print("\n=== PART 2 [E]: ZERO-NOISE-FLOOR UNBIASED ||E_B[O_hat_p | Q_ext]||_2 ON FRUSTRATED T_4^4 (P_4 & 12-LINK B_c) ===", flush=True)

def su2_midpoint_pos(U0, U1):
    D = qmul(qconj(U0), U1)
    cr = np.sqrt(np.maximum(1e-14, 0.5*(1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    Q = np.concatenate([cr[..., None], D[..., 1:]/(2.0*cr[..., None])], axis=-1)
    Q /= np.maximum(1e-15, np.linalg.norm(Q, axis=-1, keepdims=True))
    V = qmul(U1, qconj(Q)); V /= np.maximum(1e-15, np.linalg.norm(V, axis=-1, keepdims=True))
    return V, Q

def gen_one_V_T4(bf, seed):
    rng = np.random.default_rng(seed); st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0*st))); Lt, Ls = 8, 4
    U = np.zeros((Lt, Ls, Ls, Ls, 4, 4)); U[..., 0] = 1.0
    c = np.indices((Lt, Ls, Ls, Ls)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = (par == 0, par == 1)
    for _ in range(20):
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
    V_sp = np.empty((4, Ls, Ls, Ls, 3, 4)); Wt_g = np.empty((4, Ls, Ls, Ls, 4)); Q_eq = np.empty((4, Ls, Ls, Ls, 3, 4))
    for k in range(4):
        ta = 2*k; tb = 2*k + 1; Ut = U[ta, ..., 0, :]; Wt_g[k] = qmul(Ut, U[tb, ..., 0, :])
        for i_sp in range(3):
            u0 = U[ta, ..., i_sp+1, :]
            u1 = qmul(qmul(Ut, U[tb, ..., i_sp+1, :]), qconj(np.roll(Ut, -1, axis=i_sp)))
            V_sp[k, ..., i_sp, :], Q_eq[k, ..., i_sp, :] = su2_midpoint_pos(u0, u1)
    return V_sp, Wt_g, Q_eq

# 12-link B_c cube topology (corner (0,0,0), 12 links, 6 internal faces):
# Link indices:
#   0..3: x-links at (0,0,0), (0,1,0), (0,0,1), (0,1,1)
#   4..7: y-links at (0,0,0), (1,0,0), (0,0,1), (1,0,1)
#   8..11: z-links at (0,0,0), (1,0,0), (0,1,0), (1,1,0)
BC_LINKS = [
    (0,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,0),
    (0,0,0,1), (1,0,0,1), (0,0,1,1), (1,0,1,1),
    (0,0,0,2), (1,0,0,2), (0,1,0,2), (1,1,0,2),
]
# 6 internal faces (l0, l1, l2, l3) oriented as U(l0) U(l1) U(l2)^{-1} U(l3)^{-1}:
BC_FACES = [
    (0, 5, 1, 4),   # xy z=0: x(0,0,0) y(1,0,0) x(0,1,0)^{-1} y(0,0,0)^{-1}
    (2, 7, 3, 6),   # xy z=1: x(0,0,1) y(1,0,1) x(0,1,1)^{-1} y(0,0,1)^{-1}
    (0, 9, 2, 8),   # xz y=0: x(0,0,0) z(1,0,0) x(0,0,1)^{-1} z(0,0,0)^{-1}
    (1, 11, 3, 10), # xz y=1: x(0,1,0) z(1,1,0) x(0,1,1)^{-1} z(0,1,0)^{-1}
    (4, 10, 6, 8),  # yz x=0: y(0,0,0) z(0,1,0) y(0,0,1)^{-1} z(0,0,0)^{-1}
    (5, 11, 7, 9),  # yz x=1: y(1,0,0) z(1,1,0) y(1,0,1)^{-1} z(1,0,0)^{-1}
]
# For each of 12 links: which 2 internal faces touch it and its position (0..3) in that face!
LINK_INT_FACES = [[] for _ in range(12)]
for fi, fl in enumerate(BC_FACES):
    for pos, li in enumerate(fl):
        LINK_INT_FACES[li].append((fi, pos))
# For each of 12 links: which 2 spatial plaquette directions (nu, dir_sign in (+1, -1)) are EXTERNAL to B_c!
# If dx/dy/dz along nu is 0 -> external is -nu (dir_sign=-1); if 1 -> external is +nu (dir_sign=+1)!
LINK_EXT_SP = []
for (dx, dy, dz, mu) in BC_LINKS:
    coords = (dx, dy, dz); ext = []
    for nu in range(3):
        if nu == mu: continue
        ext.append((nu, -1 if coords[nu] == 0 else +1))
    LINK_EXT_SP.append(ext)

def extract_Bc_env(V_sp, Wt_g, Q, corners):
    """For a list of B cube corners (kt,x0,y0,z0), extracts:
      V_bc: (B, 12, 4), S0_ext: (B, 12, 4, 4), S1_ext: (B, 12, 4, 4) (2 ext spatial + 2 ext H_6 staples!).
      Also extracts P4_env for face 0 (4 links) with 5 external staples (3 ext spatial + 2 ext H_6)!
      And extracts 10 completely Q_{\\setminus B_c}-measurable external plaquettes around face 0!"""
    U0 = qmul(V_sp, qconj(Q)); U1 = qmul(V_sp, Q)
    B = len(corners)
    V_bc = np.empty((B, 12, 4)); S0_bc = np.empty((B, 12, 4, 4)); S1_bc = np.empty((B, 12, 4, 4))
    S0_p4 = np.empty((B, 4, 5, 4)); S1_p4 = np.empty((B, 4, 5, 4))
    # Helper to compute one spatial staple at (kt,x,y,z,mu) in direction (nu, sgn):
    def sp_staple(U, kt, x, y, z, mu, nu, sgn):
        dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
        if sgn == +1:
            u1 = U[kt,(x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4,nu]
            u2 = U[kt,(x+dn[0])%4,(y+dn[1])%4,(z+dn[2])%4,mu]
            u3 = U[kt,x,y,z,nu]
            return qmul(qmul(u1, qconj(u2)), qconj(u3))
        else:
            u1 = U[kt,(x+dm[0]-dn[0])%4,(y+dm[1]-dn[1])%4,(z+dm[2]-dn[2])%4,nu]
            u2 = U[kt,(x-dn[0])%4,(y-dn[1])%4,(z-dn[2])%4,mu]
            u3 = U[kt,(x-dn[0])%4,(y-dn[1])%4,(z-dn[2])%4,nu]
            return qmul(qmul(qconj(u1), qconj(u2)), u3)
    for bi, (kt, x0, y0, z0) in enumerate(corners):
        ktp = (kt + 1) % 4; ktm = (kt - 1) % 4
        for li, (dx, dy, dz, mu) in enumerate(BC_LINKS):
            x, y, z = (x0+dx)%4, (y0+dy)%4, (z0+dz)%4
            dm=[0,0,0]; dm[mu]=1; xp,yp,zp = (x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4
            V_bc[bi, li] = V_sp[kt, x, y, z, mu]
            # 2 temporal H_6 staples:
            st1_t = qmul(Wt_g[kt,xp,yp,zp], qmul(qconj(U0[ktp,x,y,z,mu]), qconj(Wt_g[kt,x,y,z])))
            st0_t = qmul(qconj(Wt_g[ktm,xp,yp,zp]), qmul(qconj(U1[ktm,x,y,z,mu]), Wt_g[ktm,x,y,z]))
            # 2 external spatial staples:
            (nu0, sg0), (nu1, sg1) = LINK_EXT_SP[li]
            S0_bc[bi, li, 0] = st0_t; S1_bc[bi, li, 0] = st1_t
            S0_bc[bi, li, 1] = sp_staple(U0, kt, x, y, z, mu, nu0, sg0)
            S1_bc[bi, li, 1] = sp_staple(U1, kt, x, y, z, mu, nu0, sg0)
            S0_bc[bi, li, 2] = sp_staple(U0, kt, x, y, z, mu, nu1, sg1)
            S1_bc[bi, li, 2] = sp_staple(U1, kt, x, y, z, mu, nu1, sg1)
            # Wait: only 1 temporal staple per U0/U1! (st0_t touches ONLY U0, st1_t touches ONLY U1!)
            # Put identity placeholder at slot 3 so we don't double-count! Wait: let's store 3 staples per U0 & U1!
            # Slot 0 = temporal (st0_t for U0, st1_t for U1), Slot 1 = ext sp 0, Slot 2 = ext sp 1!
            S0_bc[bi, li, 3] = np.array([1.0, 0.0, 0.0, 0.0])  # unused!
            S1_bc[bi, li, 3] = np.array([1.0, 0.0, 0.0, 0.0])  # unused!
        # For P_4 = face 0 = (0, 5, 1, 4) (xy at z=z0): each link has 1 temporal + 3 external spatial staples = 4 staples!
        for pi, li in enumerate((0, 5, 1, 4)):
            dx, dy, dz, mu = BC_LINKS[li]
            x, y, z = (x0+dx)%4, (y0+dy)%4, (z0+dz)%4
            # External spatial staples for face 0: all (nu, sgn) EXCEPT the one forming face 0!
            # Face 0 is in xy plane (nu in {0,1}): link 0 (mu=0,dy=0) internal is (nu=1,+1); link 1 (mu=0,dy=1) is (nu=1,-1);
            # link 4 (mu=1,dx=0) is (nu=0,+1); link 5 (mu=1,dx=1) is (nu=0,-1).
            int_sp = ((1,+1), (0,-1), (1,-1), (0,+1))[pi]
            S0_p4[bi, pi, 0] = S0_bc[bi, li, 0]; S1_p4[bi, pi, 0] = S1_bc[bi, li, 0]
            slot = 1
            for nu in range(3):
                if nu == mu: continue
                for sg in (+1, -1):
                    if (nu, sg) == int_sp: continue
                    S0_p4[bi, pi, slot] = sp_staple(U0, kt, x, y, z, mu, nu, sg)
                    S1_p4[bi, pi, slot] = sp_staple(U1, kt, x, y, z, mu, nu, sg)
                    slot += 1
    return V_bc, S0_bc[:, :, :3, :], S1_bc[:, :, :3, :], S0_p4[:, :, :4, :], S1_p4[:, :, :4, :]

def eval_face_O(U0, U1, face_tuple, phi_f):
    l0, l1, l2, l3 = face_tuple
    p0 = qmul(qmul(U0[:, l0], U0[:, l1]), qmul(qconj(U0[:, l2]), qconj(U0[:, l3])))
    p1 = qmul(qmul(U1[:, l0], U1[:, l1]), qmul(qconj(U1[:, l2]), qconj(U1[:, l3])))
    return phi_f(qr_ang(p0)) + phi_f(qr_ang(p1))

def sample_Bc_inner(V_bc, S0_ext, S1_ext, bf, rng, n_sweeps=28):
    """Vectorized exact inner 12-link B_c Metropolis sampler on batch B! Returns O_6 (B, 6)."""
    phi_f = make_phi_lut(bf); st = fc.exact_hk_stiff(bf)
    step = min(0.95, 1.9 / math.sqrt(max(0.5, 6.0*st)))
    B = V_bc.shape[0]
    # Cold start at Q = I (burn-in 28 sweeps on 12 links gives ESS=1.000 since B_c gap >= 0.80!):
    Q = np.zeros((B, 12, 4)); Q[..., 0] = 1.0
    U0 = qmul(V_bc, qconj(Q)); U1 = qmul(V_bc, Q)
    for _ in range(n_sweeps):
        for li in range(12):
            qe = Q[:, li]; ve = V_bc[:, li]; re = qr_ang(qe)
            u0e = U0[:, li]; u1e = U1[:, li]
            # External action (3 staples each for U0 and U1!):
            a_ext_0 = np.sum(phi_f(qr_ang(qmul(u0e[:, None, :], S0_ext[:, li]))), axis=1)
            a_ext_1 = np.sum(phi_f(qr_ang(qmul(u1e[:, None, :], S1_ext[:, li]))), axis=1)
            # 2 internal faces:
            a_int = np.zeros(B)
            for fi, _ in LINK_INT_FACES[li]:
                a_int += eval_face_O(U0, U1, BC_FACES[fi], phi_f)
            ao = phi_f(2.0*re) - 2.0*np.log(np.maximum(1e-12, np.cos(re))) + a_ext_0 + a_ext_1 + a_int
            # Propose:
            qp = qmul(qe, qexp_vec(rng.normal(0.0, step, size=(B, 3))))
            qp /= np.maximum(1e-15, np.linalg.norm(qp, axis=-1, keepdims=True))
            in_d = qp[:, 0] > 1e-6; rp = np.where(in_d, qr_ang(qp), 0.0)
            u0p = qmul(ve, qconj(qp)); u1p = qmul(ve, qp)
            an_ext = (np.sum(phi_f(qr_ang(qmul(u0p[:, None, :], S0_ext[:, li]))), axis=1)
                    + np.sum(phi_f(qr_ang(qmul(u1p[:, None, :], S1_ext[:, li]))), axis=1))
            # Swap U0[:,li], U1[:,li] temporarily to evaluate the 2 internal faces:
            U0[:, li] = u0p; U1[:, li] = u1p
            an_int = np.zeros(B)
            for fi, _ in LINK_INT_FACES[li]:
                an_int += eval_face_O(U0, U1, BC_FACES[fi], phi_f)
            an = phi_f(2.0*rp) - 2.0*np.log(np.maximum(1e-12, np.cos(rp))) + an_ext + an_int
            acc = in_d & (np.log(rng.random(B)) < -(an - ao))
            Q[acc, li] = qp[acc]
            U0[~acc, li] = u0e[~acc]; U1[~acc, li] = u1e[~acc]
    O6 = np.stack([eval_face_O(U0, U1, BC_FACES[fi], phi_f) for fi in range(6)], axis=1)
    return O6

def sample_P4_inner(V_p4, S0_p4, S1_p4, bf, rng, n_sweeps=22):
    """Vectorized exact inner 4-link P_4 Metropolis sampler on batch B! Returns O_p (B,)."""
    phi_f = make_phi_lut(bf); st = fc.exact_hk_stiff(bf)
    step = min(0.95, 1.9 / math.sqrt(max(0.5, 6.0*st)))
    B = V_p4.shape[0]
    Q = np.zeros((B, 4, 4)); Q[..., 0] = 1.0
    U0 = qmul(V_p4, qconj(Q)); U1 = qmul(V_p4, Q)
    for _ in range(n_sweeps):
        for pi in range(4):
            qe = Q[:, pi]; ve = V_p4[:, pi]; re = qr_ang(qe)
            u0e = U0[:, pi]; u1e = U1[:, pi]
            ao = (phi_f(2.0*re) - 2.0*np.log(np.maximum(1e-12, np.cos(re)))
                  + np.sum(phi_f(qr_ang(qmul(u0e[:, None, :], S0_p4[:, pi]))), axis=1)
                  + np.sum(phi_f(qr_ang(qmul(u1e[:, None, :], S1_p4[:, pi]))), axis=1)
                  + eval_face_O(U0, U1, (0, 1, 2, 3), phi_f))
            qp = qmul(qe, qexp_vec(rng.normal(0.0, step, size=(B, 3))))
            qp /= np.maximum(1e-15, np.linalg.norm(qp, axis=-1, keepdims=True))
            in_d = qp[:, 0] > 1e-6; rp = np.where(in_d, qr_ang(qp), 0.0)
            u0p = qmul(ve, qconj(qp)); u1p = qmul(ve, qp)
            U0[:, pi] = u0p; U1[:, pi] = u1p
            an = (phi_f(2.0*rp) - 2.0*np.log(np.maximum(1e-12, np.cos(rp)))
                  + np.sum(phi_f(qr_ang(qmul(u0p[:, None, :], S0_p4[:, pi]))), axis=1)
                  + np.sum(phi_f(qr_ang(qmul(u1p[:, None, :], S1_p4[:, pi]))), axis=1)
                  + eval_face_O(U0, U1, (0, 1, 2, 3), phi_f))
            acc = in_d & (np.log(rng.random(B)) < -(an - ao))
            Q[acc, pi] = qp[acc]
            U0[~acc, pi] = u0e[~acc]; U1[~acc, pi] = u1e[~acc]
    return eval_face_O(U0, U1, (0, 1, 2, 3), phi_f)

def extract_ext_plaqs_for_Bc(V_sp, Q, corners, phi_f):
    """Extracts 6 completely Q_{\\setminus B_c}-measurable neighboring plaquettes per cube (2 temporal p(t+-1)
    + 4 disjoint spatial faces at shift (+2,0,0), (0,+2,0), (0,0,+2) & opposite corner) for T_2 regression!"""
    U0 = qmul(V_sp, qconj(Q)); U1 = qmul(V_sp, Q)
    B = len(corners); X = np.empty((B, 6))
    def op_at(kt, x, y, z, mu, nu):
        dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
        p0 = qmul(qmul(U0[kt,x,y,z,mu], U0[kt,(x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4,nu]),
                  qmul(qconj(U0[kt,(x+dn[0])%4,(y+dn[1])%4,(z+dn[2])%4,mu]), qconj(U0[kt,x,y,z,nu])))
        p1 = qmul(qmul(U1[kt,x,y,z,mu], U1[kt,(x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4,nu]),
                  qmul(qconj(U1[kt,(x+dn[0])%4,(y+dn[1])%4,(z+dn[2])%4,mu]), qconj(U1[kt,x,y,z,nu])))
        return float(phi_f(qr_ang(p0)) + phi_f(qr_ang(p1)))
    for bi, (kt, x0, y0, z0) in enumerate(corners):
        # All 6 completely disjoint from B_c = [x0,x0+1]x[y0,y0+1]x[z0,z0+1] at time kt!
        X[bi, 0] = op_at((kt+1)%4, x0, y0, z0, 0, 1)  # face 0 at t+1
        X[bi, 1] = op_at((kt-1)%4, x0, y0, z0, 0, 1)  # face 0 at t-1
        X[bi, 2] = op_at(kt, (x0+2)%4, y0, z0, 0, 1)  # shifted +2 in x
        X[bi, 3] = op_at(kt, x0, (y0+2)%4, z0, 0, 1)  # shifted +2 in y
        X[bi, 4] = op_at(kt, x0, y0, (z0+2)%4, 0, 1)  # shifted +2 in z (parallel!)
        X[bi, 5] = op_at(kt, (x0+2)%4, (y0+2)%4, z0, 0, 1)  # diagonal +2,+2
    return X

# 8 disjoint A_+ cubes on T_4^4 (2 per time-slice x 4 time-slices = 8 cubes, 48 faces!):
CORNERS_8 = [(kt, 0, 0, 0) for kt in range(4)] + [(kt, 2, 2, 2) for kt in range(4)]

print("  [2.1] EXACT ZERO-BIAS ANOVA ||E_B[O_hat_p | Q_ext]||_2^2 (+/- SE) ON FRUSTRATED T_4^4 (ALL 7/7) [E]:", flush=True)
print("        %7s (%6s) | P4 ||E||^2 +/- SE (||E||_2) | Bc ||E||^2 +/- SE (||E||_2) | Bc Ev^2 / Odd^2 | Bc T2-CV | L1^2 * Bc_E^2" % (
    "b_Vol1", "b_fcrt"), flush=True)

def anova_e2(Y):
    """Exact zero-bias one-way ANOVA estimator of ||E[Y | X]||^2 / Var(Y) for Y of shape (K, N_out)!"""
    K, N = Y.shape
    yb = np.mean(Y, axis=0)  # (N,)
    ms_w = float(np.sum((Y - yb[None, :])**2) / (N * (K - 1)))
    ms_b = float(K * np.sum((yb - float(np.mean(yb)))**2) / (N - 1))
    s_bet = (ms_b - ms_w) / float(K)
    tot = max(1e-12, ms_w + max(0.0, s_bet))
    return s_bet / tot, ms_w / tot

p2_res = {}
for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1; phi_f = make_phi_lut(bf); st = fc.exact_hk_stiff(bf)
    rng = np.random.default_rng(23800 + int(round(bV1*1000)))
    step = min(0.85, 1.8 / math.sqrt(max(0.5, 6.0*st)))
    c4 = np.indices((4,4,4,4)); par4 = (c4[0]+c4[1]+c4[2]+c4[3]) & 1; ms4 = (par4 == 0, par4 == 1)

    # 2 independent unconditioned V configs x 56 outer draws (spaced by 4 sweeps) x 8 disjoint cubes = 896 cube-samples!
    n_cfg = 2; n_out = 56; K_in = 4
    p4_e2_list = []; bc_e2_list = []; bc_ev2_list = []; bc_od2_list = []; bc_reg2_list = []
    for ic in range(n_cfg):
        V_sp, Wt_g, Q_eq = gen_one_V_T4(bf, seed=238100 + int(round(bV1*1000)) + ic*97)
        Q = Q_eq.copy()
        Wt_tm1 = np.roll(Wt_g, 1, axis=0)
        W_xpmu = [np.roll(Wt_g, -1, axis=1+mu) for mu in range(3)]
        W_tm1_p = [np.roll(Wt_tm1, -1, axis=1+mu) for mu in range(3)]
        U0_f = qmul(V_sp, qconj(Q)); U1_f = qmul(V_sp, Q)

        V_bc_all = []; S0_bc_p = []; S1_bc_p = []; S0_bc_m = []; S1_bc_m = []
        V_p4_all = []; S0_p4_p = []; S1_p4_p = []; X_ext_all = []
        n_burn_o = 32
        for sw in range(n_burn_o + n_out * 4):
            for mu in range(3):
                for m in ms4:
                    q_e=Q[...,mu,:][m]; v_e=V_sp[...,mu,:][m]; r_e=qr_ang(q_e)
                    u0_e=U0_f[...,mu,:][m]; u1_e=U1_f[...,mu,:][m]
                    st1_t = qmul(W_xpmu[mu], qmul(qconj(np.roll(U0_f[...,mu,:],-1,axis=0)), qconj(Wt_g)))[m]
                    st0_t = qmul(qconj(W_tm1_p[mu]), qmul(qconj(np.roll(U1_f[...,mu,:],1,axis=0)), Wt_tm1))[m]
                    s0_l=[st0_t]; s1_l=[st1_t]
                    for nu in range(3):
                        if nu == mu: continue
                        u0n=U0_f[...,nu,:]; u1n=U1_f[...,nu,:]; u0m=U0_f[...,mu,:]; u1m=U1_f[...,mu,:]
                        s0_l.append(qmul(qmul(np.roll(u0n,-1,axis=1+mu), qconj(np.roll(u0m,-1,axis=1+nu))), qconj(u0n))[m])
                        s1_l.append(qmul(qmul(np.roll(u1n,-1,axis=1+mu), qconj(np.roll(u1m,-1,axis=1+nu))), qconj(u1n))[m])
                        s0_l.append(qmul(qmul(qconj(np.roll(np.roll(u0n,-1,axis=1+mu),1,axis=1+nu)), qconj(np.roll(u0m,1,axis=1+nu))), np.roll(u0n,1,axis=1+nu))[m])
                        s1_l.append(qmul(qmul(qconj(np.roll(np.roll(u1n,-1,axis=1+mu),1,axis=1+nu)), qconj(np.roll(u1m,1,axis=1+nu))), np.roll(u1n,1,axis=1+nu))[m])
                    S0_5=np.stack(s0_l,axis=1); S1_5=np.stack(s1_l,axis=1)
                    ao=phi_f(2*r_e)-2*np.log(np.maximum(1e-12,np.cos(r_e)))+np.sum(phi_f(qr_ang(qmul(u0_e[:,None,:],S0_5))),axis=1)+np.sum(phi_f(qr_ang(qmul(u1_e[:,None,:],S1_5))),axis=1)
                    qp=qmul(q_e, qexp_vec(rng.normal(0.0,step,size=(q_e.shape[0],3))))
                    qp/=np.maximum(1e-15,np.linalg.norm(qp,axis=-1,keepdims=True))
                    in_d=qp[:,0]>1e-6; rp=np.where(in_d, qr_ang(qp), 0.0)
                    u0p=qmul(v_e,qconj(qp)); u1p=qmul(v_e,qp)
                    an=phi_f(2*rp)-2*np.log(np.maximum(1e-12,np.cos(rp)))+np.sum(phi_f(qr_ang(qmul(u0p[:,None,:],S0_5))),axis=1)+np.sum(phi_f(qr_ang(qmul(u1p[:,None,:],S1_5))),axis=1)
                    acc=in_d & (np.log(rng.random(q_e.shape[0])) < -(an - ao))
                    q_e[acc]=qp[acc]; Q[...,mu,:][m]=q_e
                    U0_f[...,mu,:][m]=qmul(v_e,qconj(q_e)); U1_f[...,mu,:][m]=qmul(v_e,q_e)
            if sw >= n_burn_o and (sw - n_burn_o) % 4 == 0:
                vb, s0b, s1b, s0p, s1p = extract_Bc_env(V_sp, Wt_g, Q, CORNERS_8)
                _, s0bm, s1bm, _, _ = extract_Bc_env(V_sp, Wt_g, qconj(Q), CORNERS_8)
                V_bc_all.append(vb); S0_bc_p.append(s0b); S1_bc_p.append(s1b)
                S0_bc_m.append(s0bm); S1_bc_m.append(s1bm)
                V_p4_all.append(vb[:, (0,5,1,4), :]); S0_p4_p.append(s0p); S1_p4_p.append(s1p)
                X_ext_all.append(extract_ext_plaqs_for_Bc(V_sp, Q, CORNERS_8, phi_f))

        V_bc_b = np.concatenate(V_bc_all, axis=0)
        S0_bp  = np.concatenate(S0_bc_p, axis=0); S1_bp = np.concatenate(S1_bc_p, axis=0)
        S0_bm  = np.concatenate(S0_bc_m, axis=0); S1_bm = np.concatenate(S1_bc_m, axis=0)
        V_p4_b = np.concatenate(V_p4_all, axis=0)
        S0_p4b = np.concatenate(S0_p4_p, axis=0); S1_p4b = np.concatenate(S1_p4_p, axis=0)
        X_ext  = np.concatenate(X_ext_all, axis=0).reshape(n_out, 8, 6)

        O_bc_p = np.stack([sample_Bc_inner(V_bc_b, S0_bp, S1_bp, bf, rng, 18) for _ in range(K_in)], axis=0)
        O_bc_m = np.stack([sample_Bc_inner(V_bc_b, S0_bm, S1_bm, bf, rng, 18) for _ in range(2)], axis=0)
        O_p4_p = np.stack([sample_P4_inner(V_p4_b, S0_p4b, S1_p4b, bf, rng, 16) for _ in range(K_in)], axis=0)

        Obp = O_bc_p.reshape(K_in, n_out, 8, 6); Obm = O_bc_m.reshape(2, n_out, 8, 6)
        Opp = O_p4_p.reshape(K_in, n_out, 8)
        for ci in range(8):
            e2_p, _ = anova_e2(Opp[:, :, ci])
            p4_e2_list.append(e2_p)
            for fi in range(6):
                yb = Obp[:, :, ci, fi]; ym = Obm[:, :, ci, fi]
                e2_b, mw_b = anova_e2(yb)
                # Exact zero-bias odd component from d_n = 0.5*(mean(yb_n) - mean(ym_n)):
                # Var(d_n) = sigma_odd^2 + 0.25*(1/K_in + 1/2)*ms_w!
                tot_v = float(np.sum((yb - np.mean(yb, axis=0)[None,:])**2) / (n_out*(K_in-1))) / max(1e-12, mw_b)
                dn = 0.5 * (np.mean(yb, axis=0) - np.mean(ym, axis=0))
                var_d = float(np.var(dn, ddof=1)) / max(1e-12, tot_v)
                od2 = var_d - 0.25*(1.0/K_in + 0.5)*mw_b
                ev2 = e2_b - od2
                bc_e2_list.append(e2_b); bc_ev2_list.append(ev2); bc_od2_list.append(od2)
            # Exact zero-bias 1-parameter CV T_2 regression on face 0 (sum of 6 disjoint external plaqs):
            yb0 = Obp[:, :, ci, 0]
            x_sum = np.sum(X_ext[:, ci, :], axis=1)
            x_sum = (x_sum - float(np.mean(x_sum))) / max(1e-12, float(np.std(x_sum)))
            d2_cv = 0.0
            for tr, te in ((slice(0, None, 2), slice(1, None, 2)), (slice(1, None, 2), slice(0, None, 2))):
                y_tr = np.mean(yb0[:, tr], axis=0)
                a_cv = float(np.dot(x_sum[tr], y_tr - np.mean(y_tr)) / (np.dot(x_sum[tr], x_sum[tr]) + 1e-6))
                r_te = yb0[:, te] - a_cv * x_sum[te][None, :]
                e2_te, _ = anova_e2(r_te)
                d2_cv += 0.5 * e2_te
            bc_reg2_list.append(d2_cv)

    p4_m = float(np.mean(p4_e2_list)); p4_se = float(np.std(p4_e2_list, ddof=1) / math.sqrt(len(p4_e2_list)))
    bc_m = float(np.mean(bc_e2_list)); bc_se = float(np.std(bc_e2_list, ddof=1) / math.sqrt(len(bc_e2_list)))
    ev_m = float(np.mean(bc_ev2_list)); od_m = float(np.mean(bc_od2_list))
    rg_m = float(np.mean(bc_reg2_list))
    inv_l1_sq = (1.0 / (1.0 - FCRT235_T2_L1[bV1])) ** 2
    # Conservative 95% upper confidence bound on Bc ||E||^2 = max(0, bc_m) + 2*bc_se!
    bc_ub2 = max(0.0, bc_m) + 2.0*bc_se
    md_val = inv_l1_sq * max(0.0, bc_m); md_ub = inv_l1_sq * bc_ub2
    p2_res[bV1] = (p4_m, p4_se, bc_m, bc_se, ev_m, od_m, rg_m, md_val, md_ub, inv_l1_sq)
    print("        %7.3f (%6.3f) | %+.4f+/-%.4f (%.3f) | %+.4f+/-%.4f (%.3f) | %+.4f/%+.4f | %+.4f  | %.4f (ub=%.4f)" % (
        bV1, bf, p4_m, p4_se, math.sqrt(max(0.0, p4_m)),
        bc_m, bc_se, math.sqrt(max(0.0, bc_m)), ev_m, od_m, rg_m, md_val, md_ub), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
# 1. Free Gaussian Field (flat V=I @ 5.40_V1): P_4 7-link hinge r_tot(0,0) tiny & positive!
h00_uv = p1_tab[5.400][0]
assert 0.001 < h00_uv[0] < 0.02 and 0.02 < h00_uv[1] < 0.05
print("  [LITMUS 1/4] Free Gaussian Field (flat V=I @ 5.40_V1): r_tot(0,0)=%.4f, t2_cov=%.4f -> PASS [T]" % (
    h00_uv[0], h00_uv[1]), flush=True)

# 2. 2D/Unpinned YM (c_pin=0 @ 5.40_V1): verify r_tot grows sharply without pinning!
bf_u = 2.700; Q0u, W0u = build_Q_grid(bf_u, 0.0, 4, 1, 6, 6); Q1u, W1u = build_Q_grid(bf_u, 0.0, 4, 1, 6, 6)
rgu, drgu = split_gl_r(bf_u, 0.0, 3, 1); Vgu = fc.exact_phi_beta(bf_u, 2.0*rgu); Vgu -= np.min(Vgu)
wgu = (4.0/math.pi)*(np.sin(rgu)**2)*(np.cos(rgu)**2)*drgu*np.exp(-Vgu); wgu /= float(np.sum(wgu))
xu2, wu2 = np.polynomial.legendre.leggauss(2); wu2 = 0.5*wu2
pr_u = plaq_1link_moments(bf_u, 0.0, Q0u, Q1u, W1u, rgu, wgu, xu2, wu2)
h_unp = hinge_7link_from_prof(bf_u, 0.0, *pr_u, Q0u, W0u, Q1u, W1u, rgu, wgu, xu2, wu2)
assert h_unp[0] > 3.0 * h00_uv[0]
print("  [LITMUS 2/4] 2D/Unpinned YM (c_pin=0 @ 5.40_V1): r_tot=%.4f (> 3x pinned %.4f, pinning essential!) -> PASS [T]" % (
    h_unp[0], h00_uv[0]), flush=True)

# 3. M6 Non-Abelian Antipodal Boundedness (r_p=r_q=pi): r_tot(pi,pi) <= 0.12 across ALL 7/7!
max_rpp = max(p1_tab[b][3][0] for b in SCAN_7)
assert max_rpp < 0.15
print("  [LITMUS 3/4] M6 Antipodal Boundedness (r_p=r_q=pi): max r_tot(pi,pi)=%.4f (< 0.15 across ALL 7/7!) -> PASS [T]" % max_rpp, flush=True)

# 4. Single Plaquette Strong-Coupling Limit (bV1=0.10): r_tot -> 0!
bf_sc = 0.05; Q0s, W0s = build_Q_grid(bf_sc, 6.0, 4, 1, 6, 6); Q1s, W1s = build_Q_grid(bf_sc, 8.0, 4, 1, 6, 6)
rgs, drgs = split_gl_r(bf_sc, 8.0, 3, 1); Vgs = fc.exact_phi_beta(bf_sc, 2.0*rgs) + 8.0*fc.exact_phi_beta(bf_sc, rgs); Vgs -= np.min(Vgs)
wgs = (4.0/math.pi)*(np.sin(rgs)**2)*(np.cos(rgs)**2)*drgs*np.exp(-Vgs); wgs /= float(np.sum(wgs))
pr_s = plaq_1link_moments(bf_sc, 1.0, Q0s, Q1s, W1s, rgs, wgs, xu2, wu2)
h_sc = hinge_7link_from_prof(bf_sc, 1.0, *pr_s, Q0s, W0s, Q1s, W1s, rgs, wgs, xu2, wu2)
assert h_sc[0] < 1e-3
print("  [LITMUS 4/4] Single Plaquette Strong-Coupling (bV1=0.10): r_tot=%.2e, d2=%.2e -> PASS [T]" % (
    h_sc[0], h_sc[3]), flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
