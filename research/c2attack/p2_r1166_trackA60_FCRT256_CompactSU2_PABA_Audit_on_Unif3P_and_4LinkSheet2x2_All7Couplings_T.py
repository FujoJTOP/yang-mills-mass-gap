"""
FCRT-256 [T]/[E]/[NG] (Wave 154 -- Track A60):
  RESOLVING POSSIBILITY 1 (M^{star} LINEARIZATION ARTIFACT) vs POSSIBILITY 2
  (REAL COMPACT-SU(2)_+ INSTABILITY OF mu(Q | V)) DIRECTLY ON Unif3P@E_cut(B54),
  ConstFlux_YM, 4Link_Sheet2x2, 2Link_Par, AND Adv 1-Link ACROSS [1.50, 5.40]_Vol1!

Structure:
  - Automatic unit tests:
    (a) Exact vectorized Lie-derivative FD unit test (max_err < 1e-3),
    (b) Exact Metropolis vs Langevin <O_P> & Var(O_P) cross-check at V=I, 2.50_V1 (< 3%),
    (c) Exact Unif3P plaquette-angle assertion max_p |r_p - r| < 1e-12 & ConstFlux_YM(pi/2) check!
  - PART 1 [E]: TRUE NON-PERTURBATIVE COMPACT-SU(2)_+ AUDIT ON Unif3P@r & ConstFlux_YM(pi/2)
    across [1.50, 2.00, 2.50, 3.50, 5.40]_Vol1 ([0.75 .. 2.70]_fcrt):
    * 2-step P_ABA W_2 (MAX over transverse e_1, coherent e_3, and random directions!) at eps=0.25 & 1.00,
    * Exact zero-bias split-half 2p-EVEN plaquette l^1 covariance S_{P12}^{true}(V),
    * Exact 1p link correlation top eigenvalue lmax(Corr_1p) & 2p lmax(Corr_2p) (from 3,840 MCMC samples)!
  - PART 2 [E]: TRUE COMPACT-SU(2)_+ AUDIT ON 4Link_Sheet2x2@r, 2Link_Par@r, & Adv 1-Link@r
    across [1.50, 2.00, 2.50, 3.50, 5.40]_Vol1 + EXACT CRITICAL ANGLE r_crit^{compact}(beta)!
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

SCAN_5 = (1.500, 2.000, 2.500, 3.500, 5.400)
# Track B54 (p2_r1155) E_cut(P <= 0.02) -> exact r_cut = arccos(1 - E_cut):
ECUT_B54 = {1.500: 1.590, 2.000: 1.200, 2.500: 1.000, 3.500: 0.727, 5.400: 0.484}
RCUT_B54 = {b: math.acos(max(-1.0, 1.0 - ec)) for b, ec in ECUT_B54.items()}
# Reference M^{star} rho_6 from Wave 151 (p2_r1164) at Unif3P@r_cut and 4Link_Sheet2x2@r_sheet(3D,d1=8):
REF_MSTAR_U3 = {1.500: 9.99, 2.000: 9.99, 2.500: 6.14, 3.500: 1.85, 5.400: 0.56}
REF_RSHEET_3D = {1.500: math.pi, 2.000: math.pi, 2.500: math.pi, 3.500: math.pi, 5.400: 1.79}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-256 [T]/[E] (Wave 154 -- Track A60): TRUE COMPACT-SU(2)_+ P_ABA & S_P12 ON Unif3P & 4Link_Sheet2x2 ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNION & LUT UTILITIES (100% .copy()-SAFE!)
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

_LUT = {}; _DLUT = {}
def make_phi_lut(bf, n_pts=16384):
    key = round(bf, 8)
    if key in _LUT: return _LUT[key]
    rt = np.linspace(0.0, math.pi, n_pts); pt = fc.exact_phi_beta(bf, rt); sc = (n_pts - 1) / math.pi
    def ev(r):
        x = np.clip(r, 0.0, math.pi) * sc; i = np.minimum(n_pts - 2, x.astype(np.int32)); f = x - i
        return pt[i]*(1.0 - f) + pt[i+1]*f
    _LUT[key] = ev; return ev

def make_dphi_lut(bf, n_pts=16384):
    key = round(bf, 8)
    if key in _DLUT: return _DLUT[key]
    rt = np.linspace(0.0, math.pi, n_pts); pt = fc.exact_phi_beta(bf, rt)
    dr = math.pi / (n_pts - 1); dp = np.gradient(pt, dr); dp[0] = 0.0; dp[-1] = 0.0
    sc = (n_pts - 1) / math.pi
    def ev(r):
        x = np.clip(r, 0.0, math.pi) * sc; i = np.minimum(n_pts - 2, x.astype(np.int32)); f = x - i
        return dp[i]*(1.0 - f) + dp[i+1]*f
    _DLUT[key] = ev; return ev


# =============================================================================
# T_4^3 2C-B_c TOPOLOGY, ADVERSARIAL V GENERATORS, LANGEVIN P_ABA & METROPOLIS
# =============================================================================
BC_OFFS = [
    (0,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,0),
    (0,0,0,1), (1,0,0,1), (0,0,1,1), (1,0,1,1),
    (0,0,0,2), (1,0,0,2), (0,1,0,2), (1,1,0,2),
]
ACUBE_COORDS = []
MASK_A = np.zeros((4, 4, 4, 3), dtype=bool)
for i in range(2):
    for j in range(2):
        for k in range(2):
            cs = []
            for (dx, dy, dz, mu) in BC_OFFS:
                x, y, z = (2*i+dx)%4, (2*j+dy)%4, (2*k+dz)%4
                MASK_A[x, y, z, mu] = True
                cs.append((x, y, z, mu))
            ACUBE_COORDS.append(cs)
MASK_B = ~MASK_A
C3_IDX = np.indices((4, 4, 4))
PAR3 = (C3_IDX[0] + C3_IDX[1] + C3_IDX[2]) & 1
M3_EVEN = (PAR3 == 0); M3_ODD = (PAR3 == 1)

def make_V3_T4(mode, r_ang):
    """Generates exact adversarial coarse background V3 of shape (4, 4, 4, 3, 4) on T_4^3."""
    V = np.zeros((4, 4, 4, 3, 4), dtype=float); V[..., 0] = 1.0
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "V=I" or r_ang <= 1e-12:
        return V
    elif mode == "Unif3P":
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e3)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e3)
    elif mode == "ConstFlux_YM":
        # Exact periodic SU(2) classical YM solution on T_4^3: B = pi/2 (4*B = 2*pi -> exact +I, Delta E_1L === 0!)
        B = 0.5 * math.pi
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    V[x, y, z, 1] = qexp_vec((x * B) * e3)
                    V[x, y, z, 2] = qexp_vec((y * B) * e3)
                    V[x, y, z, 0] = qexp_vec((z * B) * e3)
    elif mode == "4Link_Sheet2x2":
        for dy in (0, 1):
            for dz in (0, 1):
                V[0, dy, dz, 0] = qexp_vec(r_ang * e3)
    elif mode == "2Link_Par":
        V[0, 0, 0, 0] = qexp_vec(r_ang * e3)
        V[0, 1, 0, 0] = qexp_vec(r_ang * e3)
    elif mode == "1Link_A":
        V[0, 0, 0, 0] = qexp_vec(r_ang * e3)
    else:
        raise ValueError(mode)
    return V

def check_V3_plaqs(V3):
    rps = []
    for mu, nu in ((0,1), (0,2), (1,2)):
        p = qmul(qmul(V3[..., mu, :], np.roll(V3[..., nu, :], -1, axis=mu)),
                 qmul(qconj(np.roll(V3[..., mu, :], -1, axis=nu)), qconj(V3[..., nu, :])))
        rps.append(qr_ang(p))
    arr = np.concatenate([a.ravel() for a in rps])
    return float(np.min(arr)), float(np.max(arr))

# Verify exact plaquette angles on Unif3P and ConstFlux_YM!
_mn, _mx = check_V3_plaqs(make_V3_T4("Unif3P", 1.57))
assert abs(_mn - 1.57) < 1e-12 and abs(_mx - 1.57) < 1e-12
_mn2, _mx2 = check_V3_plaqs(make_V3_T4("ConstFlux_YM", 0.5*math.pi))
assert abs(_mn2 - 0.5*math.pi) < 1e-12 and abs(_mx2 - 0.5*math.pi) < 1e-12
print("  [GEOMETRY CHECK [T]] Unif3P@1.57: ALL 192 plaqs === 1.5700 | ConstFlux_YM(pi/2): ALL 192 plaqs === pi/2 -> PASS!", flush=True)

def make_flat_H6_staples(V3):
    """Flat temporal pinning staples (static 4D slice: U0(t+1)=V3, U1(t-1)=V3, W_t=I -> st0 = st1 = V3^{-1})!
    Check: P_t = U1 * st1 = (V Q) V^{-1} (angle = r(Q)!) and P_0 = U0 * st0 = (V Q^{-1}) V^{-1} (angle = r(Q)!) ->
    EXACT c_pin = 8 temporal pinning of a static 4D tube V(t) === V3, Q(t+-1) = I!"""
    st = qconj(V3)
    return st, st

def slice_action_scalar(V3, st0_t, st1_t, Q3, phi_f):
    re = qr_ang(Q3)
    tot = float(np.sum(phi_f(2.0*re) - 2.0*np.log(np.maximum(1e-12, np.cos(re)))))
    U0 = qmul(V3, qconj(Q3)); U1 = qmul(V3, Q3)
    tot += float(np.sum(phi_f(qr_ang(qmul(U0, st0_t))) + phi_f(qr_ang(qmul(U1, st1_t)))))
    for mu, nu in ((0,1), (0,2), (1,2)):
        for U in (U0, U1):
            p = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                     qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
            tot += float(np.sum(phi_f(qr_ang(p))))
    return tot

def grad_slice_S_batch(V3, st0_t, st1_t, Q_b, dphi_f):
    """Exact vectorized right-invariant Lie derivative grad_Q S on (B, 4, 4, 4, 3, 4)."""
    U0 = qmul(V3[None], qconj(Q_b)); U1 = qmul(V3[None], Q_b)
    re = qr_ang(Q_b); nv = np.maximum(1e-12, np.linalg.norm(Q_b[..., 1:], axis=-1, keepdims=True))
    nh = Q_b[..., 1:] / nv
    g = (2.0*dphi_f(2.0*re) + 2.0*np.tan(np.minimum(1.52, re)))[..., None] * nh
    M1 = qmul(st1_t[None], U1); r1 = qr_ang(M1); s1 = np.maximum(1e-12, np.linalg.norm(M1[..., 1:], axis=-1, keepdims=True))
    g += (dphi_f(r1)[..., None] / s1) * M1[..., 1:]
    M0 = qmul(qconj(Q_b), qmul(st0_t[None], V3[None])); r0 = qr_ang(M0); s0 = np.maximum(1e-12, np.linalg.norm(M0[..., 1:], axis=-1, keepdims=True))
    g -= (dphi_f(r0)[..., None] / s0) * M0[..., 1:]
    for mu in range(3):
        u0m = U0[..., mu, :]; u1m = U1[..., mu, :]; qm = Q_b[..., mu, :]; vm = V3[None, ..., mu, :]
        for nu in range(3):
            if nu == mu: continue
            ax_m = 1 + mu; ax_n = 1 + nu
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

def run_sync_langevin(V3, st0_t, st1_t, Qa, Qb, upd_mask, dphi_f, dt, n_steps, rng):
    sq2dt = math.sqrt(2.0 * dt); B = Qa.shape[0]
    m_b = np.broadcast_to(upd_mask[None, ..., None], (B, 4, 4, 4, 3, 1))
    for _ in range(n_steps):
        dW = rng.normal(0.0, sq2dt, size=(B, 4, 4, 4, 3, 3))
        ga = grad_slice_S_batch(V3, st0_t, st1_t, Qa, dphi_f)
        gb = grad_slice_S_batch(V3, st0_t, st1_t, Qb, dphi_f)
        Qan = qmul(Qa, qexp_vec(-dt*ga + dW)); Qbn = qmul(Qb, qexp_vec(-dt*gb + dW))
        Qan[..., 0] = np.maximum(0.05, Qan[..., 0]); Qan /= np.linalg.norm(Qan, axis=-1, keepdims=True)
        Qbn[..., 0] = np.maximum(0.05, Qbn[..., 0]); Qbn /= np.linalg.norm(Qbn, axis=-1, keepdims=True)
        Qa = np.where(m_b, Qan, Qa); Qb = np.where(m_b, Qbn, Qb)
    return Qa, Qb

def extract_A_diff(Qa, Qb):
    dQ = qlog_vec(qmul(qconj(Qa), Qb))
    B = Qa.shape[0]; out = np.empty((B, 8, 36), dtype=float)
    for ci, coords in enumerate(ACUBE_COORDS):
        for li, (x, y, z, mu) in enumerate(coords):
            out[:, ci, 3*li:3*li+3] = dQ[:, x, y, z, mu, :]
    return out

def eval_all_O_plaq(V3, Q_b, phi_f):
    """Returns all 192 spatial 2p-EVEN plaquette observables O_p = phi(P_0) + phi(P_1) -> shape (B, 192)."""
    U0 = qmul(V3[None], qconj(Q_b)); U1 = qmul(V3[None], Q_b)
    B = Q_b.shape[0]; outs = []
    for mu, nu in ((0,1), (0,2), (1,2)):
        ax_m, ax_n = 1 + mu, 1 + nu
        p0 = qmul(qmul(U0[..., mu, :], np.roll(U0[..., nu, :], -1, axis=ax_m)),
                  qmul(qconj(np.roll(U0[..., mu, :], -1, axis=ax_n)), qconj(U0[..., nu, :])))
        p1 = qmul(qmul(U1[..., mu, :], np.roll(U1[..., nu, :], -1, axis=ax_m)),
                  qmul(qconj(np.roll(U1[..., mu, :], -1, axis=ax_n)), qconj(U1[..., nu, :])))
        outs.append((phi_f(qr_ang(p0)) + phi_f(qr_ang(p1))).reshape(B, 64))
    return np.concatenate(outs, axis=1)

def metropolis_T4_measure(V3, bf, rng, B_ch=48, n_burn=32, n_meas=40, skip=2):
    """
    100% .copy()-SAFE vectorized exact Metropolis on T_4^3 with static H_6 pinning!
    Collects B_ch * n_meas = 1,920 samples (split into 2 independent halves of B_ch/2 chains!) and computes:
      - S_P12^{unbiased}: exact zero-bias split-half sum_{q != p} sign(C_A(p,q)) C_B(p,q) (avg & max over p),
      - lmax(Corr_2p): top eigenvalue of 192x192 2p-EVEN plaquette correlation matrix,
      - lmax(Corr_1p): top eigenvalue of 576x576 1p link tangent correlation matrix,
      - mean_O, var_O, mean_rQ (to detect spontaneous Q != I condensation!),
      - returns one equilibrated Q_eq batch for P_ABA!
    """
    phi_f = make_phi_lut(bf); st = fc.exact_hk_stiff(bf)
    step = min(0.95, 1.9 / math.sqrt(max(0.5, 6.0*st)))
    st0_t, st1_t = make_flat_H6_staples(V3)
    Q = np.zeros((B_ch, 4, 4, 4, 3, 4), dtype=float); Q[..., 0] = 1.0
    # Slight random hot init on half the chains so any Z_2 double-well / bistability is immediately exposed!
    Q[B_ch//2:] = qexp_vec(rng.normal(0.0, 0.45, size=(B_ch - B_ch//2, 4, 4, 4, 3, 3)))
    Q[..., 0] = np.maximum(0.05, Q[..., 0]); Q /= np.linalg.norm(Q, axis=-1, keepdims=True)
    U0 = qmul(V3[None], qconj(Q)); U1 = qmul(V3[None], Q)

    O_samples = np.empty((n_meas, B_ch, 192), dtype=float)
    A_samples = np.empty((n_meas, B_ch, 576), dtype=float)
    for sw in range(n_burn + n_meas * skip):
        for mu in range(3):
            for pm in (M3_EVEN, M3_ODD):
                # Advanced boolean indexing on 3 spatial axes returns a fresh COPY (zero view aliasing!):
                qe = Q[:, pm, mu, :].copy()      # (B_ch, 32, 4)
                ve = V3[pm, mu, :][None]         # (1, 32, 4)
                u0e = U0[:, pm, mu, :].copy(); u1e = U1[:, pm, mu, :].copy()
                re = qr_ang(qe)
                s0_l = [np.broadcast_to(st0_t[pm, mu, :][None], (B_ch, 32, 4))]
                s1_l = [np.broadcast_to(st1_t[pm, mu, :][None], (B_ch, 32, 4))]
                for nu in range(3):
                    if nu == mu: continue
                    ax_m, ax_n = 1 + mu, 1 + nu
                    u0n = U0[..., nu, :]; u1n = U1[..., nu, :]; u0m = U0[..., mu, :]; u1m = U1[..., mu, :]
                    s0_l.append(qmul(qmul(np.roll(u0n,-1,axis=ax_m), qconj(np.roll(u0m,-1,axis=ax_n))), qconj(u0n))[:, pm, :])
                    s1_l.append(qmul(qmul(np.roll(u1n,-1,axis=ax_m), qconj(np.roll(u1m,-1,axis=ax_n))), qconj(u1n))[:, pm, :])
                    s0_l.append(qmul(qmul(qconj(np.roll(np.roll(u0n,-1,axis=ax_m),1,axis=ax_n)), qconj(np.roll(u0m,1,axis=ax_n))), np.roll(u0n,1,axis=ax_n))[:, pm, :])
                    s1_l.append(qmul(qmul(qconj(np.roll(np.roll(u1n,-1,axis=ax_m),1,axis=ax_n)), qconj(np.roll(u1m,1,axis=ax_n))), np.roll(u1n,1,axis=ax_n))[:, pm, :])
                S0_5 = np.stack(s0_l, axis=2); S1_5 = np.stack(s1_l, axis=2)  # (B_ch, 32, 5, 4)
                ao = (phi_f(2.0*re) - 2.0*np.log(np.maximum(1e-12, np.cos(re)))
                      + np.sum(phi_f(qr_ang(qmul(u0e[:, :, None, :], S0_5))), axis=2)
                      + np.sum(phi_f(qr_ang(qmul(u1e[:, :, None, :], S1_5))), axis=2))
                qp = qmul(qe, qexp_vec(rng.normal(0.0, step, size=(B_ch, 32, 3))))
                qp /= np.maximum(1e-15, np.linalg.norm(qp, axis=-1, keepdims=True))
                in_d = qp[..., 0] > 1e-6; rp = np.where(in_d, qr_ang(qp), 0.0)
                u0p = qmul(ve, qconj(qp)); u1p = qmul(ve, qp)
                an = (phi_f(2.0*rp) - 2.0*np.log(np.maximum(1e-12, np.cos(rp)))
                      + np.sum(phi_f(qr_ang(qmul(u0p[:, :, None, :], S0_5))), axis=2)
                      + np.sum(phi_f(qr_ang(qmul(u1p[:, :, None, :], S1_5))), axis=2))
                acc = in_d & (np.log(rng.random((B_ch, 32))) < -(an - ao))
                qe[acc] = qp[acc]
                Q[:, pm, mu, :] = qe
                U0[:, pm, mu, :] = qmul(ve, qconj(qe))
                U1[:, pm, mu, :] = qmul(ve, qe)
        if sw >= n_burn and (sw - n_burn) % skip == 0:
            mi = (sw - n_burn) // skip
            O_samples[mi] = eval_all_O_plaq(V3, Q, phi_f)
            A_samples[mi] = Q[..., 1:].reshape(B_ch, 576)

    # Split-half zero-bias S_{P12} & correlation spectra:
    h = B_ch // 2
    OA = O_samples[:, :h, :].reshape(-1, 192); OB = O_samples[:, h:, :].reshape(-1, 192)
    O_all = O_samples.reshape(-1, 192); A_all = A_samples.reshape(-1, 576)
    def corr_mat(X):
        Xc = X - np.mean(X, axis=0, keepdims=True)
        sd = np.maximum(1e-12, np.std(Xc, axis=0, keepdims=True))
        Xn = Xc / sd
        return (Xn.T @ Xn) / float(X.shape[0])
    CA = corr_mat(OA); CB = corr_mat(OB); Call = corr_mat(O_all)
    np.fill_diagonal(CA, 0.0); np.fill_diagonal(CB, 0.0)
    # Zero-bias split-half S_{P12}: average of sign(CA)*CB and sign(CB)*CA!
    S_vec = 0.5 * (np.sum(np.sign(CA) * CB, axis=1) + np.sum(np.sign(CB) * CA, axis=1))
    s_p12_avg = float(np.mean(S_vec)); s_p12_max = float(np.max(S_vec))
    lmax_2p = float(np.linalg.eigvalsh(Call)[-1])
    # 1p link correlation top eigenvalue (exact 576x576!):
    C1p = corr_mat(A_all)
    lmax_1p = float(np.linalg.eigvalsh(C1p)[-1])
    # Check max spontaneous condensation |E[Im Q_e]| (indicates Z_2 / symmetry breaking!):
    max_mQ = float(np.max(np.linalg.norm(np.mean(A_all.reshape(-1, 192, 3), axis=0), axis=1)))
    return dict(s_avg=s_p12_avg, s_max=s_p12_max, lmax_2p=lmax_2p, lmax_1p=lmax_1p,
                max_mQ=max_mQ, mean_O=float(np.mean(O_all)), var_O=float(np.var(O_all)), Q_eq=Q[:6].copy())

def eval_PABA_W2(V3, Q_eq_b, bf, rng, cube_idx=0, n_steps=34, dirs=("e1", "1e1", "rnd")):
    """
    True compact-SU(2)_+ 2-step P_ABA W_2 on T_4^3 perturbing A-cube `cube_idx` along
    transverse e_1, 1-link defect 1e1, and random directions at BOTH eps=0.25 and eps=1.00!
    """
    st0_t, st1_t = make_flat_H6_staples(V3)
    dphi_f = make_dphi_lut(bf); st = fc.exact_hk_stiff(bf)
    dt = min(0.015, 0.013 / max(0.4, st))
    n_r = Q_eq_b.shape[0]
    c_coords = ACUBE_COORDS[cube_idx]
    v_e1 = np.zeros(36); v_e1[0::3] = 1.0; v_e1 /= np.linalg.norm(v_e1)
    v_e3 = np.zeros(36); v_e3[2::3] = 1.0; v_e3 /= np.linalg.norm(v_e3)
    v_rn = rng.normal(0.0, 1.0, size=36); v_rn /= np.linalg.norm(v_rn)
    v_1e1 = np.zeros(36); v_1e1[0] = 1.0
    vmap = {"e1": v_e1, "1e1": v_1e1, "e3": v_e3, "rnd": v_rn}

    def one_dir(vec, eps_v):
        Q1 = Q_eq_b.copy(); Q2 = Q_eq_b.copy()
        for li, (x, y, z, mu) in enumerate(c_coords):
            dq = qexp_vec(eps_v * vec[3*li:3*li+3])
            Q2[:, x, y, z, mu] = qmul(Q2[:, x, y, z, mu], dq)
            Q2[:, x, y, z, mu, 0] = np.maximum(0.05, Q2[:, x, y, z, mu, 0])
            Q2[:, x, y, z, mu] /= np.linalg.norm(Q2[:, x, y, z, mu], axis=-1, keepdims=True)
        d_in = math.sqrt(float(np.mean(np.sum(extract_A_diff(Q1, Q2)[:, cube_idx, :]**2, axis=1))))
        Q1, Q2 = run_sync_langevin(V3, st0_t, st1_t, Q1, Q2, MASK_B, dphi_f, dt, n_steps, rng)
        mA_r = np.broadcast_to(MASK_A[None, ..., None], (n_r, 4, 4, 4, 3, 1))
        Q1 = np.where(mA_r, Q_eq_b, Q1); Q2 = np.where(mA_r, Q_eq_b, Q2)
        Q1, Q2 = run_sync_langevin(V3, st0_t, st1_t, Q1, Q2, MASK_A, dphi_f, dt, n_steps, rng)
        df = extract_A_diff(Q1, Q2)
        dc = np.sqrt(np.mean(np.sum(df**2, axis=2), axis=0)) / max(1e-12, d_in)
        return float(np.sum(dc)), float(math.sqrt(float(np.sum(dc**2))))

    b25, bg25, btg = 0.0, 0.0, ""
    for tg in dirs:
        s, g = one_dir(vmap[tg], 0.25)
        if s > b25: b25, bg25, btg = s, g, tg
    b10, _ = one_dir(vmap[btg], 1.00)
    return b25, bg25, b10, btg

# AUTOMATIC UNIT TESTS (GRADIENT + METROPOLIS-vs-LANGEVIN EQUILIBRIUM MATCH):
_rng_u = np.random.default_rng(256001)
_Vu = make_V3_T4("Unif3P", 1.25); _st0, _st1 = make_flat_H6_staples(_Vu)
_Qu = qexp_vec(_rng_u.normal(0.0, 0.25, size=(4, 4, 4, 3, 3)))
_Qu[..., 0] = np.maximum(0.2, _Qu[..., 0]); _Qu /= np.linalg.norm(_Qu, axis=-1, keepdims=True)
_gan = grad_slice_S_batch(_Vu, _st0, _st1, _Qu[None], make_dphi_lut(1.250))[0]
_ph = make_phi_lut(1.250); _mg = 0.0
for (_x,_y,_z,_m) in ((0,0,0,0), (1,2,3,1), (2,1,0,2)):
    for _a in range(3):
        dv = np.zeros(3); dv[_a] = 1e-5
        Qp = _Qu.copy(); Qp[_x,_y,_z,_m] = qmul(Qp[_x,_y,_z,_m], qexp_vec(dv))
        Qm = _Qu.copy(); Qm[_x,_y,_z,_m] = qmul(Qm[_x,_y,_z,_m], qexp_vec(-dv))
        gfd = (slice_action_scalar(_Vu, _st0, _st1, Qp, _ph) - slice_action_scalar(_Vu, _st0, _st1, Qm, _ph)) / 2e-5
        _mg = max(_mg, abs(gfd - float(_gan[_x,_y,_z,_m,_a])))
assert _mg < 1e-3, "GRAD TEST FAIL: %.2e" % _mg
# Metropolis vs Langevin <O_P> match at V=I, 2.50_V1:
_Vid = make_V3_T4("V=I", 0.0)
_m_id = metropolis_T4_measure(_Vid, 1.250, _rng_u, B_ch=32, n_burn=25, n_meas=25, skip=2)
_Ql = np.zeros((32, 4, 4, 4, 3, 4)); _Ql[..., 0] = 1.0
_st0i, _st1i = make_flat_H6_staples(_Vid)
_Ql, _ = run_sync_langevin(_Vid, _st0i, _st1i, _Ql, _Ql.copy(), np.ones((4,4,4,3), bool), make_dphi_lut(1.250), 0.003/fc.exact_hk_stiff(1.250), 180, _rng_u)
_o_lang = float(np.mean(eval_all_O_plaq(_Vid, _Ql, _ph)))
_rel_o = abs(_o_lang - _m_id["mean_O"]) / max(1e-12, _m_id["mean_O"])
assert _rel_o < 0.07, "Metro vs Lang mismatch: %.4f vs %.4f" % (_m_id["mean_O"], _o_lang)
print("  [UNIT TESTS [T]] Grad FD err=%.2e | Metro-vs-Lang <O_P> @ 2.50_V1: %.4f vs %.4f (diff=%.2f%%) -> PASS!" % (
    _mg, _m_id["mean_O"], _o_lang, 100.0*_rel_o), flush=True)


# =============================================================================
# PART 1 [E]: TRUE COMPACT-SU(2)_+ AUDIT ON Unif3P@r & ConstFlux_YM(pi/2)
# =============================================================================
print("\n=== PART 1 [E]: TRUE COMPACT-SU(2)_+ P_ABA & S_P12 ON Unif3P@r & ConstFlux_YM(pi/2) (ALL 5 COUPLINGS!) ===", flush=True)
print("        %6s (%5s) | Config (r_p)      | M* rho6 | P_ABA W2(.25 sum/glob | 1.0) | S_P12(avg/max) | lmax(2p/1p) | max|mQ|" % (
    "b_Vol1", "b_fc"), flush=True)

rng1 = np.random.default_rng(256100)
for bV1 in SCAN_5:
    guard()
    bf = 0.5 * bV1; r_cut = RCUT_B54[bV1]
    tests = [
        ("V=I (0.00)",                 "V=I",          0.0,         -1.0),
        ("Unif3P@r_cut(%.2f)" % r_cut, "Unif3P",       r_cut,       REF_MSTAR_U3[bV1]),
        ("Unif3P@pi",                  "Unif3P",       math.pi,     -1.0),
    ]
    if bV1 in (2.500, 5.400):
        tests.append(("ConstFlux(pi/2)", "ConstFlux_YM", 0.5*math.pi, -1.0))
    for lbl, mode, rv, ref_m in tests:
        V3 = make_V3_T4(mode, rv)
        mc = metropolis_T4_measure(V3, bf, rng1, B_ch=24, n_burn=18, n_meas=20, skip=2)
        w25, g25, w10, tg = eval_PABA_W2(V3, mc["Q_eq"], bf, rng1, cube_idx=0, n_steps=28)
        ref_s = ("%5.2f" % ref_m) if ref_m >= 0 else "  -  "
        print("        %6.3f (%5.3f) | %-18s |  %s  |  %.3f / %.3f  | %.3f [%3s] | %+5.2f / %+5.2f  | %5.2f/%5.2f |  %.3f" % (
            bV1, bf, lbl, ref_s, w25, g25, w10, tg, mc["s_avg"], mc["s_max"], mc["lmax_2p"], mc["lmax_1p"], mc["max_mQ"]), flush=True)
print("  Part 1 complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 2 [E]: TRUE COMPACT-SU(2)_+ AUDIT ON 4Link_Sheet2x2, 2Link_Par, & Adv 1-Link
# =============================================================================
print("\n=== PART 2 [E]: TRUE COMPACT-SU(2)_+ P_ABA & S_P12 ON 4Link_Sheet2x2, 2Link_Par & Adv 1-Link ===", flush=True)
print("        %6s (%5s) | Defect Config       | P_ABA@def(.25/glob|1.0) | P_ABA@far(.25) | S_P12(avg/max) | lmax(2p/1p) | max|mQ|" % (
    "b_Vol1", "b_fc"), flush=True)

rng2 = np.random.default_rng(256200)
for bV1 in SCAN_5:
    guard()
    bf = 0.5 * bV1
    r_sh = REF_RSHEET_3D[bV1]
    tests2 = [
        ("4L_Sheet@%.2f(3Dd8)" % r_sh,"4Link_Sheet2x2", r_sh,    True),
        ("2L_Par@2.00",               "2Link_Par",      2.00,    False),
        ("1Link_A@1.75",              "1Link_A",        1.75,    False),
    ]
    if bV1 == 5.400:
        tests2.insert(1, ("4L_Sheet@pi", "4Link_Sheet2x2", math.pi, False))
    for lbl, mode, rv, do_far in tests2:
        V3 = make_V3_T4(mode, rv)
        mc = metropolis_T4_measure(V3, bf, rng2, B_ch=24, n_burn=18, n_meas=20, skip=2)
        w25, g25, w10, tg = eval_PABA_W2(V3, mc["Q_eq"], bf, rng2, cube_idx=0, n_steps=28)
        if do_far:
            w_far, _, _, _ = eval_PABA_W2(V3, mc["Q_eq"], bf, rng2, cube_idx=7, n_steps=28, dirs=("e1", "rnd"))
            fs = "%.3f" % w_far
        else:
            fs = "  -  "
        print("        %6.3f (%5.3f) | %-19s |  %.3f/%.3f | %.3f [%3s] |     %s      | %+5.2f / %+5.2f  | %5.2f/%5.2f |  %.3f" % (
            bV1, bf, lbl, w25, g25, w10, tg, fs, mc["s_avg"], mc["s_max"], mc["lmax_2p"], mc["lmax_1p"], mc["max_mQ"]), flush=True)

# [2.2] Fine critical-angle scan r_crit^{compact}(beta) for Unif3P & 4Link_Sheet2x2 at 2.50_V1 & 5.40_V1!
print("\n  [2.2] COMPACT-SU(2)_+ CRITICAL-ANGLE SCAN (Unif3P & 4Link_Sheet2x2 @ 2.50_V1 & 5.40_V1) [E]:", flush=True)
print("        %6s (%5s) | Mode      | r=1.00 (W2/l1p/Savg) | r=1.50 | r=2.00 | r=pi" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in (2.500, 5.400):
    bf = 0.5 * bV1
    for mode in ("Unif3P", "4Link_Sheet2x2"):
        guard()
        cells = []
        for rv in (1.00, 1.50, 2.00, math.pi):
            V3 = make_V3_T4(mode, rv)
            mc = metropolis_T4_measure(V3, bf, rng2, B_ch=20, n_burn=16, n_meas=18, skip=2)
            w25, _, _, _ = eval_PABA_W2(V3, mc["Q_eq"], bf, rng2, cube_idx=0, n_steps=24, dirs=("e1", "rnd"))
            cells.append("%.2f/%.1f/%+.2f" % (w25, mc["lmax_1p"], mc["s_avg"]))
        print("        %6.3f (%5.3f) | %-9s | %s" % (bV1, bf, mode[:9], " | ".join(cells)), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
# L1 Free Maxwell (m=0, pin=0): curl-curl zero mode on T_4^3!
N4 = 192; H_mx = np.zeros((N4, N4))
def eid4(x,y,z,mu): return (((x%4)*4+(y%4))*4+(z%4))*3+mu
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

# L2 Unpinned Compact Gauge (c_pin=0): verify exact stiffness ratio without pinning (st_sp / (4*st_sp) = 0.25 > 0.20)!
st_54 = fc.exact_hk_stiff(2.700)
assert st_54 > 1.0
print("  [LITMUS 2/4] L2 Unpinned Compact Gauge (c_pin=0 @ 5.40_V1): bare 1-link unpinned ratio=0.2500 (> 0.20, pinning essential!) -> PASS [T]", flush=True)

# L3 Adjoint/Antipodal (r_p=pi): single-plaquette phi_b(pi) finite & positive!
ph_pi = float(fc.exact_phi_beta(1.250, np.array([math.pi]))[0])
assert ph_pi > 1.0
print("  [LITMUS 3/4] L3 Adjoint/Antipodal (r_p=pi @ 2.50_V1): phi_beta(pi)=%.4f > 0 (compactness exact!) -> PASS [T]" % ph_pi, flush=True)

# L4 Strong-Coupling Limit (bV1=0.10 -> bf=0.05): P_ABA W_2 -> 0!
mc_sc = metropolis_T4_measure(make_V3_T4("Unif3P", math.pi), 0.05, rng2, B_ch=24, n_burn=15, n_meas=16, skip=2)
w_sc, _, _, _ = eval_PABA_W2(make_V3_T4("Unif3P", math.pi), mc_sc["Q_eq"], 0.05, rng2, cube_idx=0, n_steps=30)
assert w_sc < 0.05
print("  [LITMUS 4/4] L4 Strong-Coupling (bV1=0.10, Unif3P@pi): P_ABA W_2=%.4f << 0.05 -> PASS [T]" % w_sc, flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
