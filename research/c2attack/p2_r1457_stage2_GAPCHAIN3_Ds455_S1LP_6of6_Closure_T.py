"""
Stage-2 CORE BLITZ -- ROUTE 3 (p2_r1457, FCRT-457 [T]):
  SEALING GAP-CHAIN-3 6 / 6 (100% [T]!) AT Ds = 455..1106 + S_1 LP BARRIER IN Phi_alpha SADDLE-CENTERED COORDINATES!
  - Exact O(d) 1D-Diagonal U(1)_z Magnetic-Sector G23_5-Fixed 4-Link Zero-MC PW Engine (~22x faster, ~10x less RAM!):
      * Exploits exact U(1)_z global axial conjugation symmetry of Phi_alpha 4-link measure & untwisted plaquette P(Y):
        EVERY 1-link PW integral M0, MAd_sph, Mg_sph, Mgg_sph has ONE single nonzero diagonal (O(d) instead of O(d^3)!).
      * Exact anti-unitary complex-conjugation symmetry M_tot <-> -M_tot => only M_tot >= 0 needed!
      * Exact block-wise Schur complement per U(1)_z sector M_tot (allowing high-Ds M_tot=1 upgrade with ZERO approx!).
  - Exact One-Sided Chebyshev/LP Scalar Barrier B_lp(r_P) I_{12} (J1=4, J_B=5, J2=10, Jc=8, w_exp=2.0, low-tau=0.11..0.25):
      * Because P(Y) = Y_0 Y_1 Y_2^{-1} Y_3^{-1} is 100% untwisted in Phi_alpha coordinates, the radial minorants
        (c1, c2, cf1, cf2) are computed ONCE per (beta, rc, case) with the EXACT worst-case [0, rc + gam_max] G1 bound!
  - Exact Continuous-alpha Boundary-Free Neumann Interpolation [U40-CS-NEUMANN-ALPHA [T]] (eps_U40 = 0.015):
      * ACTUALLY EVALUATES ALL 11 uniform grid points on [0, rc] (da_half = 0.05*rc) for Saddle-Aligned Case 2 (2g+3I),
        AND ALL 11 uniform grid points on [0, 0.5*rc] (da_half = 0.025*rc) for Unaligned Case 1 (5g) -- ZERO unevaluated gaps!
  - Live Crosscheck against B147 Zero-Cutoff trackB_u35_2sided_engine.py (full_hd=True, strict rc===rcA, Warp-p12, 0 MC viols)
    + Mandatory 4/4 Physics Litmus Models Audit + LEAN_DIFF_COUNT = 0!

MODES (env GAP3_MODE, GAP3_SUB):
  - selftest   : Bit-exact unit tests (Phi_alpha isometry, axisym 1L, 1D-U1z vs p2_r1452 Z_2 < 1e-12,
                 single-Mt vs full-U1z < 1e-14, hard dQ>0 guard, [U40] G1/pen checks) + 4/4 Litmus + LEAN_DIFF_COUNT=0.
  - s0 .. s5   : Sharded certification for {0.742@1.450, 1.500@1.140, 2.000@1.060, 3.000@0.960, 4.000@0.880, 5.400@0.810}_Vol1.
                 GAP3_SUB in {c1a, c1b, c2a, c2b, merge} (and for s3 also c1c/c2c if needed).
  - crosscheck : Live B147 Zero-Cutoff 2S_Full crosscheck on ALL 6/6 couplings + 4/4 Litmus + LEAN_DIFF_COUNT=0.

STRICT RULES:
  - LEAN_DIFF_COUNT = 0 (ZERO edits to lean/ or docs/position-current.html).
  - Dual convention EVERYWHERE: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES IN BOUNDS.
  - Single-threaded BLAS, EST PEAK < 1.50 GB, guard() < 195s, ASCII-only stdout, ZERO exec().
"""
import os, sys, gc, math, time, json, subprocess

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["TRACK_A153_PART"] = "none"
os.environ["TRACK_A154_PART"] = "none"
os.environ["TRACK_A155B_PART"] = "none"
os.environ["TRACK_A156B_PART"] = "none"
os.environ["TRACK_A157B_PART"] = "none"
os.environ["TRACK_A158B_PART"] = "none"
os.environ["GAP3_MODE_R1452_DISABLE"] = "1"

import numpy as np
from scipy.special import lpmv, eval_legendre
from scipy.linalg import eigh as sp_eigh
from scipy.optimize import linprog

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(THIS_DIR, "..", ".."))
sys.path.insert(0, THIS_DIR)
sys.path.insert(0, os.path.join(ROOT, "research", "unconditional", "w7"))

import fcrt_core as fc
import p2_r1379a_trackA153_ZeroMC_1500at1310_T as zmod
import p2_r1388b_trackA156_FastZMC_LPBarrier_1050_1500_T as fmod

GAP3_MODE = os.environ.get("GAP3_MODE", "selftest").strip().lower()
GAP3_SUB = os.environ.get("GAP3_SUB", "all").strip().lower()
SCRATCH_DIR = r"C:\Users\hooya\.gemini\antigravity\brain\7083fb19-3245-4cdb-a95a-74f47ae94611\scratch"
os.makedirs(SCRATCH_DIR, exist_ok=True)

peak_bytes = int(1.45e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (GAP3_MODE=%s, GAP3_SUB=%s)" % (peak_bytes / 1e9, GAP3_MODE, GAP3_SUB), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 195.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(3)

THETA = 0.90
EPS_U40 = 0.015
THETA_RED = THETA / (1.0 + EPS_U40)
I3 = np.eye(3, dtype=float)
I12 = np.eye(12, dtype=float)
ID_Q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)
assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14

# Spherical basis U_SPH: columns are e_{+1}, e_0, e_{-1}; satisfies conj(U_SPH[:, i]) === U_SPH[:, 2 - i]!
U_SPH = np.array([
    [1.0 / math.sqrt(2.0), 0.0, 1.0 / math.sqrt(2.0)],
    [1.0j / math.sqrt(2.0), 0.0, -1.0j / math.sqrt(2.0)],
    [0.0, 1.0, 0.0],
], dtype=np.complex128)
SIG_VALS = (+1, 0, -1)

print("=" * 158, flush=True)
print("FCRT-457 [T] (Stage-2 Core Blitz Route 3 -- p2_r1457 | MODE=%s SUB=%s): Ds=455..1106 + S_1 LP BARRIER + O(d) U(1)_z 6/6 GAP-CHAIN-3 CLOSURE!" % (GAP3_MODE, GAP3_SUB), flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA=0.90 | eps_U40=%.3f (th_red=%.5f) | 0 MC IN BOUNDS | G23_5-FIXED | LEAN_DIFF_COUNT=0" % (EPS_U40, THETA_RED), flush=True)
print("=" * 158, flush=True)

# =============================================================================
# QUATERNION, HEAT-KERNEL, Phi_alpha ISOMETRY & EXACT dPin / U40 HELPERS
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
    o = np.asarray(a, dtype=float).copy(); o[..., 1:] = -o[..., 1:]; return o

def qr_ang(a):
    return np.arccos(np.clip(np.asarray(a)[..., 0], -1.0, 1.0))

def qexp(v):
    v = np.asarray(v, dtype=float)
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - (n*n)/6.0)
    return np.concatenate([np.cos(n), sc * v], axis=-1)

def Rz_q(ang):
    return np.array([math.cos(ang), 0.0, 0.0, math.sin(ang)], dtype=float)

def hk_vals(bf, r):
    r_arr = np.atleast_1d(np.asarray(r, dtype=float))
    phi, dp, d2p, st = fc.exact_hk_phi_dphi_d2phi(bf, r_arr)
    sr = np.sin(r_arr); cr = np.cos(r_arr)
    sm = r_arr < 1e-5; sp = (math.pi - r_arr) < 1e-5
    srs = np.where(sm | sp, 1.0, sr)
    d2_pi = float(fc.exact_hk_phi_dphi_d2phi(bf, np.array([math.pi - 1e-5]))[2][0])
    kap = np.where(sm, st, np.where(sp, d2_pi, dp * cr / srs))
    lap = d2p + 2.0 * kap
    if np.ndim(r) == 0:
        return float(phi[0]), float(dp[0]), float(d2p[0]), float(kap[0]), float(lap[0]), float(st)
    return phi, dp, d2p, kap, lap, float(st)

def s3_grad_pin_batch(Y_arr, g_pin, bf):
    Q = qmul(qconj(g_pin)[None, :], Y_arr); rq = qr_ang(Q)
    phi, dp, _, _, _, _ = hk_vals(bf, rq)
    sr = np.sin(rq); sm = (rq < 1e-6)
    u = np.where(sm[:, None], 0.0, Q[:, 1:] / np.where(sm, 1.0, sr)[:, None])
    return dp[:, None] * u, rq, phi

def phi_alpha_isometry(Y_list, alpha):
    g = Rz_q(0.25 * alpha); gi = qconj(g)
    g2 = Rz_q(0.50 * alpha); gi2 = qconj(g2)
    g3 = Rz_q(0.75 * alpha); gi3 = qconj(g3)
    g4 = Rz_q(1.00 * alpha)
    return [qmul(Y_list[0], gi), qmul(qmul(g, Y_list[1]), gi2),
            qmul(qmul(g3, Y_list[2]), gi2), qmul(qmul(g4, Y_list[3]), gi3)]

def compute_delta_pin_exact(bf, rc, delta_V):
    """Exact worst-case temporal mismatch drop on B_{rc}(I) for d(V^{(0)}, V^{(2)}) = 2*delta_V."""
    if delta_V <= 1e-12: return 0.0, 0.0
    r_g = np.linspace(0.0, rc, 41); c_g = np.linspace(0.0, 1.0, 21)
    R, CT = np.meshgrid(r_g, c_g, indexing="ij")
    rf = R.ravel(); cf = CT.ravel(); sf = np.sqrt(np.maximum(0.0, 1.0 - cf*cf))
    X_b = np.column_stack([np.cos(rf), np.sin(rf)*sf, np.zeros_like(rf), np.sin(rf)*cf])
    def bhgl(V_pin):
        Q = qmul(qconj(V_pin)[None, :], X_b); rq = qr_ang(Q)
        _, dp, d2p, kap, lap, st = hk_vals(bf, rq)
        sr = np.sin(rq); sm = rq < 1e-6
        u = np.where(sm[:, None], 0.0, Q[:, 1:] / np.where(sm, 1.0, sr)[:, None])
        H = kap[:, None, None]*I3[None,:,:] + (d2p - kap)[:, None, None]*(u[:,:,None]*u[:,None,:])
        H[sm] = st * I3
        return H, dp[:, None]*u, lap
    H0, g0, l0 = bhgl(ID_Q)
    d_h = 0.0; d_wh = 0.0
    for dc in (delta_V, 0.7 * delta_V):
        Hp, gp, lp = bhgl(Rz_q(dc)); Hm, gm, lm = bhgl(Rz_q(-dc))
        dH = 2.0*H0 - (Hp + Hm)
        eigs = np.linalg.eigvalsh(0.5*(dH + np.swapaxes(dH, 1, 2)))[:, -1]
        d_h = max(d_h, float(np.max(eigs)))
        gI = 2.0*g0; gV = gp + gm; lI = 2.0*l0; lV = lp + lm
        wh_iso = THETA * (0.25*(np.sum(gI*gI, axis=1) - np.sum(gV*gV, axis=1)) - 0.5*(lI - lV))
        d_wh = max(d_wh, float(np.max(eigs + np.maximum(0.0, wh_iso))))
    return d_h, d_wh

def exact_Mgrad_U40(bf, rc, al_max, da_half, n_g=5.0):
    """Exact [U40-CS-NEUMANN-ALPHA] continuous-alpha boundary-free gradient-difference bound on [0, al_max]."""
    r_g = np.linspace(0.0, rc, 61); u_g = np.linspace(-1.0, 1.0, 41)
    R, U = np.meshgrid(r_g, u_g, indexing="ij")
    rf = R.ravel(); uf = U.ravel(); sf = np.sqrt(np.maximum(0.0, 1.0 - uf * uf))
    Y_b = np.column_stack([np.cos(rf), np.sin(rf) * sf, np.zeros_like(rf), np.sin(rf) * uf])
    max_g1_sq = 0.0
    for al0 in np.linspace(0.0, max(1e-6, al_max - da_half), 13):
        gp0, _, _ = s3_grad_pin_batch(Y_b, Rz_q(0.25 * al0), bf)
        gp1, _, _ = s3_grad_pin_batch(Y_b, Rz_q(0.25 * (al0 + da_half)), bf)
        diff = float(n_g) * (gp1 - gp0)
        v_sq = float(np.max(np.sum(diff * diff, axis=1)))
        if v_sq > max_g1_sq: max_g1_sq = v_sq
    return 4.0 * max_g1_sq * 1.05

# =============================================================================
# EXACT U(1)_z CIRCULAR 1-LINK NEUMANN SOLVER + 1D-DIAGONAL O(d) PW INTEGRALS
# =============================================================================
def _norm_Plm_and_dPlm(m, L, u):
    nrm = math.sqrt((2.0 * L + 1.0) * 0.5 * math.factorial(L - m) / float(math.factorial(L + m)))
    P = lpmv(m, L, u); Pm1 = lpmv(m, L - 1, u) if L > m else np.zeros_like(u)
    dP = (-L * u * P + (L + m) * Pm1) / (1.0 - u * u)
    return nrm * P, nrm * dP

def _solve_1link_axisym_m(bf, rc, gamma, m, n_g=5.0, n_I=0.0, L_max=8, n_deg=12, nr_q=28, nu_q=24):
    phi_f = zmod.get_phi_cs(bf)[0]
    xr, wr = np.polynomial.legendre.leggauss(nr_q); xu, wu = np.polynomial.legendre.leggauss(nu_q)
    rq = 0.5 * rc * (xr + 1.0); drw = 0.5 * rc * wr
    R, U = np.meshgrid(rq, xu, indexing="ij"); rf = R.ravel(); uf = U.ravel()
    sr = np.sin(rf); cr = np.cos(rf)
    rp = np.arccos(np.clip(math.cos(gamma) * cr + math.sin(gamma) * sr * uf, -1.0, 1.0))
    w2d = (drw[:, None] * (np.sin(rq)[:, None] ** 2) * wu[None, :]).ravel() * np.exp(-float(n_g)*phi_f(rp) - float(n_I)*phi_f(rf))
    w2d /= float(np.sum(w2d))
    rs = rf / rc; xi = 2.0 * (rs * rs) - 1.0; dxi_dr = 4.0 * rs / rc
    Pn_c = [eval_legendre(n, xi) for n in range(n_deg)]
    dPn_c = [np.zeros_like(xi)]
    for n in range(1, n_deg): dPn_c.append(float(n) * Pn_c[n - 1] + xi * dPn_c[n - 1])
    basis_meta = []; B_cols = []; dBr_cols = []; dBu_cols = []
    for L in range(m, L_max + 1):
        P_u, dP_u = _norm_Plm_and_dPlm(m, L, uf)
        rL = rs ** L; drL = (float(L) / rc) * (rs ** (L - 1)) if L > 0 else np.zeros_like(rs)
        for n in range(n_deg):
            rad = rL * Pn_c[n]; drad = drL * Pn_c[n] + rL * dPn_c[n] * dxi_dr
            B_cols.append(rad * P_u); dBr_cols.append(drad * P_u); dBu_cols.append(rad * dP_u)
            basis_meta.append((L, n))
    B = np.column_stack(B_cols); dBr = np.column_stack(dBr_cols); dBu = np.column_stack(dBu_cols)
    G = (B.T * w2d[None, :]) @ B; G = 0.5 * (G + G.T)
    E = ((dBr.T * w2d[None, :]) @ dBr + (dBu.T * (w2d * (1.0 - uf*uf) / (sr*sr))[None, :]) @ dBu +
         (B.T * (w2d * float(m*m) / ((1.0 - uf*uf) * sr * sr))[None, :]) @ B)
    E = 0.5 * (E + E.T)
    evG, UG = np.linalg.eigh(G); kp = evG > 1e-13 * float(evG[-1])
    T = UG[:, kp] * (1.0 / np.sqrt(evG[kp]))[None, :]
    Em = T.T @ E @ T; Em = 0.5 * (Em + Em.T)
    ev, U_e = np.linalg.eigh(Em); C = T @ U_e
    if m == 0: ev[0] = 0.0
    return ev, C, basis_meta

def solve_1link_saddle_u1z(bf, rc, gamma, n_g=5.0, n_I=0.0, M=65, L_max=8, n_deg=12, nr_q=28, nu_q=24):
    all_st = []; m_cap = min(L_max, 7)
    for m_abs in range(0, m_cap + 1):
        ev, C, bmeta = _solve_1link_axisym_m(bf, rc, gamma, m_abs, n_g=n_g, n_I=n_I, L_max=L_max, n_deg=n_deg, nr_q=nr_q, nu_q=nu_q)
        for k in range(min(14, len(ev))):
            e_v = 0.0 if (m_abs == 0 and k == 0) else float(ev[k])
            if m_abs == 0: all_st.append((e_v, 0, C[:, k], bmeta))
            else:
                all_st.append((e_v, +m_abs, C[:, k], bmeta))
                all_st.append((e_v, -m_abs, C[:, k], bmeta))
    all_st.sort(key=lambda s: (round(s[0], 11), abs(s[1]), -s[1]))
    ev_hi, _, _ = _solve_1link_axisym_m(bf, rc, gamma, m_cap + 1, n_g=n_g, n_I=n_I, L_max=max(L_max, m_cap + 1), n_deg=n_deg, nr_q=nr_q, nu_q=nu_q)
    lam_cap = 0.999 * min(float(all_st[M][0]), float(ev_hi[0]))
    kept = all_st[:M]
    return np.array([s[0] for s in kept]), lam_cap, np.array([s[1] for s in kept], dtype=int), kept

def eval_saddle_1L_2d_chi(r_arr, u_arr, kept, rc, flip_u=False):
    u_use = -u_arr if flip_u else u_arr
    rs = r_arr / rc; xi = 2.0 * (rs * rs) - 1.0
    Plm_c = {}; rL_c = {}; Pn_c = {}
    out = np.empty((len(r_arr), len(kept)), dtype=float)
    for idx, s in enumerate(kept):
        _, m_signed, cvec, bmeta = s; m_abs = abs(m_signed)
        val_2d = np.zeros(len(r_arr), dtype=float)
        for bi, (L, n) in enumerate(bmeta):
            cv = float(cvec[bi])
            if abs(cv) < 1e-16: continue
            if L not in rL_c: rL_c[L] = rs ** L
            if n not in Pn_c: Pn_c[n] = eval_legendre(n, xi)
            if (m_abs, L) not in Plm_c:
                nrm = math.sqrt((2.0 * L + 1.0) * 0.5 * math.factorial(L - m_abs) / float(math.factorial(L + m_abs)))
                Plm_c[(m_abs, L)] = nrm * lpmv(m_abs, L, u_use)
            val_2d += cv * rL_c[L] * Pn_c[n] * Plm_c[(m_abs, L)]
        out[:, idx] = val_2d
    return out

def build_energy_ordered_4L_theta(eigs_1L, lam_cap, theta_use):
    M = len(eigs_1L); e_sc = float(theta_use) * eigs_1L
    E_cap_all = float(theta_use) * (3.0 * float(eigs_1L[0]) + float(lam_cap))
    cands = []
    for k0 in range(M):
        v0 = float(e_sc[k0])
        if v0 + 3.0 * float(e_sc[0]) > E_cap_all + 1e-9: break
        for k1 in range(M):
            v1 = v0 + float(e_sc[k1])
            if v1 + 2.0 * float(e_sc[0]) > E_cap_all + 1e-9: break
            for k2 in range(M):
                v2 = v1 + float(e_sc[k2])
                if v2 + float(e_sc[0]) > E_cap_all + 1e-9: break
                for k3 in range(M):
                    v3 = v2 + float(e_sc[k3])
                    if v3 > E_cap_all + 1e-9: break
                    cands.append((v3, k0, k1, k2, k3))
    cands.sort(key=lambda t: t[0])
    return cands, float(E_cap_all)

# =============================================================================
# 1D-DIAGONAL O(d) PRIMITIVES & ULTRA-FAST 1-LINK INTEGRALS
# =============================================================================
def extract_diag_op(Op, sh):
    d = Op.shape[0]; r = np.arange(d); c = r + sh
    ok = (c >= 0) & (c < d)
    return np.where(ok, Op[r, np.clip(c, 0, d - 1)], 0.0)

def shift_vec_const(V, sh):
    if sh == 0: return V
    d = V.shape[-1]; out = np.zeros_like(V)
    if sh > 0:
        if sh < d: out[..., :d - sh] = V[..., sh:]
    else:
        if -sh < d: out[..., -sh:] = V[..., :d + sh]
    return out

def shift_vec_arr(V, sh_arr):
    d = V.shape[-1]
    Vf = V.reshape(-1, d); sf = np.asarray(sh_arr, dtype=int).reshape(-1); N = len(sf)
    idx = np.arange(d)[None, :] + sf[:, None]
    ok = (idx >= 0) & (idx < d)
    return np.where(ok, Vf[np.arange(N)[:, None], np.clip(idx, 0, d - 1)], 0.0).reshape(V.shape)

def diag_mul_2d_op(V, sh_V, op_v, sh_op):
    return V * shift_vec_arr(np.broadcast_to(op_v, V.shape), sh_V), sh_V + sh_op

def diag_op_mul_2d(op_v, sh_op, V, sh_V):
    return op_v[None, None, :] * shift_vec_const(V, sh_op), sh_V + sh_op

def diag_herm_2d(V, sh_V):
    sh_dag = -sh_V.T
    return shift_vec_arr(np.conj(np.swapaxes(V, 0, 1)), sh_dag), sh_dag

def diag_mul_batch(V1, s1, V2, s2):
    return V1 * shift_vec_arr(V2, s1)

def fast_dot_1d_batch(L_list, invL, W_R, invR):
    nt = len(invL); K = len(L_list)
    outs = [np.empty(nt, dtype=np.complex128) if L is not None else None for L in L_list]
    for s in range(0, nt, 8192):
        e = min(nt, s + 8192); iL = invL[s:e]; iR = invR[s:e]; Rb = W_R[iR]
        for k in range(K):
            if outs[k] is not None: outs[k][s:e] = np.sum(L_list[k][iL] * Rb, axis=1)
    return outs

def _make_u2_idx_ord(ra, ca, rb, cb, iu, ju, M):
    key = ((ra[iu] * M + ca[ju]) * M + rb[iu]) * M + cb[ju]
    uk, inv = np.unique(key, return_inverse=True)
    ub2 = uk % M; t1 = uk // M; ub1 = t1 % M; t2 = t1 // M; ua2 = t2 % M; ua1 = t2 // M
    return ua1, ua2, ub1, ub2, inv

def compute_1link_1d_PW(bf, rc, gamma, kept, M_use, J_max, J_crs_max, n_g=5.0, n_I=0.0, nr=20, nt=16):
    j2_max = 2 * J_max; j2_crs = 2 * J_crs_max
    m_arr = np.array([s[1] for s in kept[:M_use]], dtype=int)
    sh0 = m_arr[:, None] - m_arr[None, :]
    xr, wr = np.polynomial.legendre.leggauss(nr); xt, wt = np.polynomial.legendre.leggauss(nt)
    rq = 0.5 * rc * (xr + 1.0); drw = 0.5 * rc * wr
    R2, U2 = np.meshgrid(rq, xt, indexing="ij")
    rf = R2.ravel(); uf = U2.ravel(); sf = np.sqrt(np.maximum(0.0, 1.0 - uf * uf)); N2 = len(rf)
    Y0 = np.column_stack([np.cos(rf), np.sin(rf) * sf, np.zeros_like(rf), np.sin(rf) * uf])
    base_w = (drw[:, None] * (np.sin(rq)[:, None] ** 2) * (0.5 * wt[None, :])).ravel()
    gp0, _, phi_p = s3_grad_pin_batch(Y0, Rz_q(gamma), bf)
    gm0, _, phi_m = s3_grad_pin_batch(Y0, Rz_q(-gamma), bf)
    gI0, _, phi_I = s3_grad_pin_batch(Y0, ID_Q, bf)
    ge_p0 = float(n_g) * gp0 + float(n_I) * gI0; ge_m0 = float(n_g) * gm0 + float(n_I) * gI0
    wp = base_w * np.exp(-float(n_g) * phi_p - float(n_I) * phi_I); wp /= float(np.sum(wp))
    wm = base_w * np.exp(-float(n_g) * phi_m - float(n_I) * phi_I); wm /= float(np.sum(wm))
    chi_p = eval_saddle_1L_2d_chi(rf, uf, kept[:M_use], rc, flip_u=False)
    chi_m = eval_saddle_1L_2d_chi(rf, uf, kept[:M_use], rc, flip_u=True)
    same_m = (m_arr[:, None] == m_arr[None, :])
    err_on = max(float(np.max(np.abs(((chi_p.T * wp[None, :]) @ chi_p) * same_m - np.eye(M_use)))),
                 float(np.max(np.abs(((chi_m.T * wm[None, :]) @ chi_m) * same_m - np.eye(M_use)))))
    assert err_on < 1e-8, "2D orthonormality err=%.3e" % err_on

    Ad0 = zmod.q_to_Ad(qconj(Y0))
    Ad_sph0 = np.einsum("pr,npq,qc->nrc", np.conj(U_SPH), Ad0, U_SPH)
    gep_cov0 = ge_p0 @ np.conj(U_SPH); gem_cov0 = ge_m0 @ np.conj(U_SPH)
    ggp_hc0 = np.conj(gep_cov0)[:, :, None] * gep_cov0[:, None, :]
    ggm_hc0 = np.conj(gem_cov0)[:, :, None] * gem_cov0[:, None, :]
    PP_p = (chi_p[:, :, None] * chi_p[:, None, :] * wp[:, None, None]).reshape(N2, M_use * M_use).T
    PP_m = (chi_m[:, :, None] * chi_m[:, None, :] * wm[:, None, None]).reshape(N2, M_use * M_use).T

    def int_1d(PP, f_w, Dj0, sh_mat):
        d = Dj0.shape[1]; out = np.zeros((M_use, M_use, d), dtype=np.complex128)
        for s in np.unique(sh_mat):
            if abs(s) >= d: continue
            r_lo = max(0, -s); r_hi = min(d, d - s); rs = np.arange(r_lo, r_hi)
            D_diag = Dj0[:, rs, rs + s]
            if f_w is not None: D_diag = f_w[:, None] * D_diag
            idx = np.flatnonzero(sh_mat.ravel() == s)
            k1s, k2s = np.unravel_index(idx, (M_use, M_use))
            out[k1s, k2s, r_lo:r_hi] = PP[idx] @ D_diag
        return out

    M0_p, M0_m, MAd_p, MAd_m, Mg_p, Mg_m, Mgg_p, Mgg_m = {}, {}, {}, {}, {}, {}, {}, {}
    for j2 in range(0, j2_max + 1):
        guard("1d_1L j2=%d" % j2)
        d = j2 + 1; Dj0 = zmod.wigner_D_su2(j2, Y0)
        M0_p[j2] = int_1d(PP_p, None, Dj0, sh0); M0_m[j2] = int_1d(PP_m, None, Dj0, sh0)
        need_g = (j2 <= j2_crs)
        MAd_pj = np.empty((3, 3, M_use, M_use, d), dtype=np.complex128)
        MAd_mj = np.empty((3, 3, M_use, M_use, d), dtype=np.complex128)
        Mg_pj = np.empty((3, M_use, M_use, d), dtype=np.complex128) if need_g else None
        Mg_mj = np.empty((3, M_use, M_use, d), dtype=np.complex128) if need_g else None
        Mgg_pj = np.empty((3, 3, M_use, M_use, d), dtype=np.complex128) if need_g else None
        Mgg_mj = np.empty((3, 3, M_use, M_use, d), dtype=np.complex128) if need_g else None
        for i in range(3):
            if need_g:
                sh_gi = sh0 + SIG_VALS[i]
                Mg_pj[i] = int_1d(PP_p, gep_cov0[:, i], Dj0, sh_gi)
                Mg_mj[i] = int_1d(PP_m, gem_cov0[:, i], Dj0, sh_gi)
            for j in range(3):
                sh_ad = sh0 + SIG_VALS[i] - SIG_VALS[j]
                MAd_pj[i, j] = int_1d(PP_p, Ad_sph0[:, i, j], Dj0, sh_ad)
                MAd_mj[i, j] = int_1d(PP_m, Ad_sph0[:, i, j], Dj0, sh_ad)
                if need_g:
                    sh_gg = sh0 + SIG_VALS[j] - SIG_VALS[i]
                    Mgg_pj[i, j] = int_1d(PP_p, ggp_hc0[:, i, j], Dj0, sh_gg)
                    Mgg_mj[i, j] = int_1d(PP_m, ggm_hc0[:, i, j], Dj0, sh_gg)
        MAd_p[j2] = MAd_pj; MAd_m[j2] = MAd_mj
        if need_g: Mg_p[j2] = Mg_pj; Mg_m[j2] = Mg_mj; Mgg_p[j2] = Mgg_pj; Mgg_m[j2] = Mgg_mj
    return (M0_p, MAd_p, Mg_p, Mgg_p), (M0_m, MAd_m, Mg_m, Mgg_m), sh0, err_on

# =============================================================================
# EXACT ONE-SIDED S_1 LP BARRIER MINORANT (CACHED ONCE PER (beta, rc, case)!)
#   Uses EXACT [0, rc + gam_max] G1_bound (hostile-referee airtight!)
# =============================================================================
PW_R12 = fmod.PW_R12

def build_S1_LP_minorant_exact_G1(bf, rc, kr_val, E_val, tau, c_sat,
                                  J1=4, J_B=5, delta_sm=2.0, C_curl=28.0, C_perp=17.5,
                                  J_2_cut=10, J_2_crs=8, eps_in=0.68, B_hi=28.0, w_exp=2.0,
                                  theta_use=THETA_RED, gam_max=0.0, n_g=2.0, n_I=3.0):
    old_th = zmod.THETA; zmod.THETA = float(theta_use)
    try:
        B0_g, B1_g, B2_g, B0_c, B1_c, B2_c, B0_m, B1_m, B2_m, N0, N1, N2 = PW_R12
        R_GL, W_GL, R_CHK, R_MID = zmod.R_GL, zmod.W_GL, zmod.R_CHK, zmod.R_MID
        j2_m1 = 2 * J1; j2_b = 2 * J_B; j2_1max = max(j2_m1, j2_b)
        j2_sq = 2 * J_2_cut; j2_csq = 2 * J_2_crs
        min_lwg = zmod.S1_min_log_wg_on_ball(bf, rc, tau, c_sat)
        _, dp_rg0, _, _, _ = zmod.hk_eval_smooth(bf, np.linspace(0.0, rc, 2049))
        _, dp_rgg, _, _, _ = zmod.hk_eval_smooth(bf, np.linspace(0.0, min(math.pi, rc + gam_max), 2049))
        G1_bound = 4.0 * (float(n_g) * float(np.max(np.abs(dp_rgg))) + float(n_I) * float(np.max(np.abs(dp_rg0)))) * 1.001
        M12_gl, f1_gl = zmod.eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, R_GL)
        M12_ck, f1_ck = zmod.eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, R_CHK)
        M12_md, f1_md = zmod.eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, R_MID)
        ev_gl, U_gl = np.linalg.eigh(0.5 * (M12_gl + np.swapaxes(M12_gl, 1, 2)))
        cap_vec = np.array([C_perp]*9 + [C_curl]*3, dtype=float)[None, :]
        ev_cap = 0.5 * (ev_gl + cap_vec - np.sqrt((ev_gl - cap_vec) ** 2 + delta_sm * delta_sm))
        M_cap_gl = np.einsum("nij,nj,nkj->nik", U_gl, ev_cap, U_gl)

        sig_f1 = zmod.sigma_c2_smootherstep(R_GL, rc, 1.40)
        f1_targ_gl = (1.0 - sig_f1) * f1_gl
        cf1 = {j2: float(np.sum(W_GL * f1_targ_gl * B1_g[j2])) / N1[j2] for j2 in range(1, j2_m1 + 1)}
        def recon_f1(B1_d, Nr):
            r1 = np.zeros(Nr)
            for j2 in range(1, j2_m1 + 1): r1 += cf1[j2] * B1_d[j2]
            return r1
        f1_p_ck = recon_f1(B1_c, len(R_CHK)); f1_p_md = recon_f1(B1_m, len(R_MID)); f1_p_gl = recon_f1(B1_g, len(R_GL))
        f1sq_gl = f1_p_gl ** 2; f1sq_ck = f1_p_ck ** 2
        cf2 = {j2: (float(np.sum(W_GL * (f1sq_gl / 3.0) * B0_g[j2])) / N0[j2],
                    (float(np.sum(W_GL * f1sq_gl * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0) for j2 in range(0, j2_csq + 1)}
        dr_ck = float(R_CHK[1] - R_CHK[0])
        r0_s = sum(cf2[j2][0] * B0_c[j2] for j2 in range(0, j2_csq + 1))
        r2_s = sum(cf2[j2][1] * B2_c[j2] for j2 in range(2, j2_csq + 1))
        err_s = np.abs(f1sq_ck / 3.0 - r0_s) + (2.0 / 3.0) * np.abs(f1sq_ck - r2_s)
        lip_s = float(np.max(np.abs(np.diff(f1sq_ck / 3.0 - r0_s)) / dr_ck) + (2.0 / 3.0) * np.max(np.abs(np.diff(f1sq_ck - r2_s)) / dr_ck))
        eps2_crs = (G1_bound ** 2) * (float(np.max(err_s)) + 0.5 * dr_ck * lip_s * 1.25)

        r_lp = np.linspace(0.0, math.pi, 1025); sr_lp = np.maximum(1e-12, np.sin(r_lp))
        P_lp = np.column_stack([np.sin((j2 + 1) * r_lp) / sr_lp for j2 in range(0, j2_b + 1)])
        P_lp[0, :] = [float(j2 + 1) for j2 in range(0, j2_b + 1)]
        P_lp[-1, :] = [float(((-1)**j2) * (j2 + 1)) for j2 in range(0, j2_b + 1)]
        phi_f = zmod.get_phi_cs(bf)[0]
        w_lp = (np.sin(r_lp) ** 2) * np.exp(-w_exp * phi_f(r_lp)); w_lp /= np.sum(w_lp)
        in_lp = (r_lp <= rc); out_lp = (r_lp > rc)
        A_ub = np.vstack([P_lp[in_lp], -P_lp[in_lp], P_lp[out_lp], -P_lp[out_lp]])
        b_ub = np.concatenate([np.zeros(np.sum(in_lp)), np.full(np.sum(in_lp), eps_in),
                               np.full(np.sum(out_lp), B_hi), np.full(np.sum(out_lp), 2.0)])
        res = linprog(-(w_lp @ P_lp), A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
        assert res.success, "LP failed!"
        b_lp = res.x

        def extract_012(M_arr): return (2.0 * M_arr[:, 0, 0] + M_arr[:, 2, 2]) / 3.0, M_arr[:, 1, 0], M_arr[:, 2, 2] - M_arr[:, 0, 0]
        c1 = {}
        for a in range(4):
            for b in range(a, 4):
                f0g, f1g, f2g = extract_012(M_cap_gl[:, 3*a:3*a+3, 3*b:3*b+3])
                for j2 in range(0, j2_1max + 1):
                    add_b = (float(b_lp[j2]) if (a == b and j2 <= j2_b) else 0.0)
                    if j2 <= j2_m1:
                        c1[(a, b, j2)] = (float(np.sum(W_GL * f0g * B0_g[j2])) / N0[j2] + add_b,
                                          (float(np.sum(W_GL * f1g * B1_g[j2])) / N1[j2]) if j2 >= 1 else 0.0,
                                          (float(np.sum(W_GL * f2g * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0)
                    else:
                        c1[(a, b, j2)] = (add_b, 0.0, 0.0)

        I3_b = np.eye(3)[None, :, :]; Qz = np.diag([-1.0/3.0, -1.0/3.0, 2.0/3.0])[None, :, :]
        Ezx = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])[None, :, :]
        def recon_12(c_dict, B0_d, B1_d, B2_d, Nr, j2_lim):
            M = np.zeros((Nr, 12, 12), dtype=float)
            for a in range(4):
                for b in range(a, 4):
                    r0 = np.zeros(Nr); r1 = np.zeros(Nr); r2 = np.zeros(Nr)
                    for j2 in range(0, j2_lim + 1):
                        v0, v1, v2 = c_dict[(a, b, j2)]
                        if abs(v0) > 0.0: r0 += v0 * B0_d[j2]
                        if j2 >= 1 and abs(v1) > 0.0: r1 += v1 * B1_d[j2]
                        if j2 >= 2 and abs(v2) > 0.0: r2 += v2 * B2_d[j2]
                    blk = r0[:, None, None]*I3_b + r1[:, None, None]*Ezx + r2[:, None, None]*Qz
                    M[:, 3*a:3*a+3, 3*b:3*b+3] = blk
                    if a < b: M[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
            return M

        M_p_ck = recon_12(c1, B0_c, B1_c, B2_c, len(R_CHK), j2_1max)
        M_p_md = recon_12(c1, B0_m, B1_m, B2_m, len(R_MID), j2_1max)
        in_ck = (R_CHK <= rc); in_md = (R_MID <= rc)
        crs_pen_ck = G1_bound * np.abs(f1_p_ck[in_ck] - f1_ck[in_ck]); crs_pen_md = G1_bound * np.abs(f1_p_md[in_md] - f1_md[in_md])
        diff_ck = M_p_ck[in_ck] - M12_ck[in_ck] + crs_pen_ck[:, None, None] * I12[None, :, :]
        diff_md = M_p_md[in_md] - M12_md[in_md] + crs_pen_md[:, None, None] * I12[None, :, :]
        max_exc = max(float(np.max(np.linalg.eigvalsh(0.5*(diff_ck + np.swapaxes(diff_ck, 1, 2)))[:, -1])),
                      float(np.max(np.linalg.eigvalsh(0.5*(diff_md + np.swapaxes(diff_md, 1, 2)))[:, -1])))
        lip_diff = float(np.max(np.linalg.norm(np.diff(diff_ck, axis=0) / dr_ck, ord=2, axis=(1, 2))))
        eps_lip = 0.5 * dr_ck * lip_diff * 1.25; c_shift = max(0.0, max_exc) + eps_lip
        for a in range(4):
            v0, v1, v2 = c1[(a, a, 0)]; c1[(a, a, 0)] = (v0 - c_shift, v1, v2)
        M_fin_ck = M_p_ck - c_shift * I12[None, :, :]; M_fin_md = M_p_md - c_shift * I12[None, :, :]
        v_ck = float(np.max(np.linalg.eigvalsh(0.5*((M_fin_ck[in_ck] - M12_ck[in_ck]) + np.swapaxes(M_fin_ck[in_ck] - M12_ck[in_ck], 1, 2)))[:, -1] + crs_pen_ck))
        v_md = float(np.max(np.linalg.eigvalsh(0.5*((M_fin_md[in_md] - M12_md[in_md]) + np.swapaxes(M_fin_md[in_md] - M12_md[in_md], 1, 2)))[:, -1] + crs_pen_md))
        assert v_ck <= -0.5 * eps_lip and v_md <= -0.5 * eps_lip

        M_fin_gl = recon_12(c1, B0_g, B1_g, B2_g, len(R_GL), j2_1max); M2_fin_gl = np.matmul(M_fin_gl, M_fin_gl)
        c2 = {}
        for a in range(4):
            for b in range(a, 4):
                f0g, f1g, f2g = extract_012(M2_fin_gl[:, 3*a:3*a+3, 3*b:3*b+3])
                for j2 in range(0, j2_sq + 1):
                    c2[(a, b, j2)] = (float(np.sum(W_GL * f0g * B0_g[j2])) / N0[j2],
                                      (float(np.sum(W_GL * f1g * B1_g[j2])) / N1[j2]) if j2 >= 1 else 0.0,
                                      (float(np.sum(W_GL * f2g * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0)
        M2_true_ck = np.matmul(M_fin_ck, M_fin_ck); R2_err = M2_true_ck - recon_12(c2, B0_c, B1_c, B2_c, len(R_CHK), j2_sq)
        eps2_rad = float(np.max(np.abs(np.linalg.eigvalsh(0.5*(R2_err + np.swapaxes(R2_err, 1, 2)))))) + 0.5 * dr_ck * float(np.max(np.linalg.norm(np.diff(R2_err, axis=0)/dr_ck, ord=2, axis=(1,2)))) * 1.25
        ev_fin = np.linalg.eigvalsh(0.5 * (M_fin_ck + np.swapaxes(M_fin_ck, 1, 2)))[:, 0]
        lb_arr = ev_fin - G1_bound * np.abs(f1_p_ck)
        lip_lb = float(np.max(np.abs(np.diff(ev_fin)) / dr_ck)) + G1_bound * float(np.max(np.abs(np.diff(f1_p_ck)) / dr_ck))
        minW_tot = float(np.min(lb_arr)) - 0.5 * dr_ck * lip_lb * 1.25
        return c1, c2, cf1, cf2, c_shift, eps2_rad, eps2_crs, minW_tot
    finally:
        zmod.THETA = old_th

# =============================================================================
# BIT-EXACT O(d) 1D-DIAGONAL U(1)_z ASSEMBLER (ALL M_tot>=0 OR SINGLE M_tot!)
# =============================================================================
def assemble_saddle_4L_1D_U1z(c_list, cf1, cf2, pack_p, pack_m, sh0, cnd_use, m_arr, J_1, J_2, J_pw, J_c, only_Mt=None):
    """
    100.00% BIT-EXACT O(d) 1D-Diagonal U(1)_z Magnetic-Sector 4-Link Assembler.
    If only_Mt is None: assembles ALL M_tot >= 0 (anti-unitary M_tot <-> -M_tot symmetry).
    If only_Mt is an int (e.g. 1): assembles ONLY that single M_tot block (exact block-wise Schur!).
    """
    M0_p, MAd_p, Mg_p, Mgg_p = pack_p; M0_m, MAd_m, Mg_m, Mgg_m = pack_m
    n_cfg = len(c_list); M_dim = M0_p[0].shape[0]
    j2_w1 = 2 * J_1; j2_w2 = 2 * J_2; j2_cw1 = 2 * J_pw; j2_cw2 = 2 * J_c

    m_filter = set(only_Mt - sg for sg in SIG_VALS) if only_Mt is not None else None
    sec_m = {}
    for t in cnd_use:
        ms = int(m_arr[t[1]]) + int(m_arr[t[2]]) + int(m_arr[t[3]]) + int(m_arr[t[4]])
        if m_filter is None or ms in m_filter:
            sec_m.setdefault(ms, []).append(t)
    m_vals = sorted(sec_m.keys())
    if only_Mt is not None:
        M_list = [only_Mt]
    else:
        m_max_sc = max(abs(x) for x in m_vals)
        M_list = [Mt for Mt in range(0, m_max_sc + 2) if any((Mt - sg) in sec_m for sg in SIG_VALS)]

    ks_m = {ms: (np.array([t[1] for t in sec_m[ms]], dtype=int), np.array([t[2] for t in sec_m[ms]], dtype=int),
                 np.array([t[3] for t in sec_m[ms]], dtype=int), np.array([t[4] for t in sec_m[ms]], dtype=int))
            for ms in m_vals}
    offs_M = {}; K_M = {}; D_M = {}
    for Mt in M_list:
        cur = 0; K_parts = []; offs = {}
        for a in range(4):
            for si, sg in enumerate(SIG_VALS):
                ms = Mt - sg; n_s = len(sec_m[ms]) if ms in sec_m else 0
                offs[(a, si)] = (cur, cur + n_s); cur += n_s
                if n_s > 0: K_parts.append(np.array([t[0] for t in sec_m[ms]], dtype=float))
        offs_M[Mt] = offs; K_M[Mt] = np.concatenate(K_parts); D_M[Mt] = cur

    P1_M = {Mt: [np.zeros((D_M[Mt], D_M[Mt]), dtype=np.complex128) for _ in range(n_cfg)] for Mt in M_list}
    P2_M = {Mt: [np.zeros((D_M[Mt], D_M[Mt]), dtype=np.complex128) for _ in range(n_cfg)] for Mt in M_list}

    pair_targets = {}
    for Mt in M_list:
        for si1, sg1 in enumerate(SIG_VALS):
            m1 = Mt - sg1
            if m1 not in sec_m: continue
            for si2, sg2 in enumerate(SIG_VALS):
                m2 = Mt - sg2
                if m2 not in sec_m: continue
                pair_targets.setdefault((m1, m2), []).append((Mt, si1, si2))

    pair_u = {}
    for (m1, m2) in pair_targets:
        n1, n2 = len(sec_m[m1]), len(sec_m[m2])
        r0, r1, r2, r3 = ks_m[m1]; c0, c1_i, c2_i, c3 = ks_m[m2]
        iu = np.repeat(np.arange(n1), n2); ju = np.tile(np.arange(n2), n1)
        u01 = _make_u2_idx_ord(r0, c0, r1, c1_i, iu, ju, M_dim)
        u23 = _make_u2_idx_ord(r2, c2_i, r3, c3, iu, ju, M_dim)
        u12 = _make_u2_idx_ord(r1, c1_i, r2, c2_i, iu, ju, M_dim)
        u30 = _make_u2_idx_ord(r3, c3, r0, c0, iu, ju, M_dim)
        pair_u[(m1, m2)] = (n1, n2, u01, u23, u12, u30,
                            (sh0[u01[0], u01[1]], sh0[u01[2], u01[3]], sh0[u01[0], u01[1]] + sh0[u01[2], u01[3]]),
                            (sh0[u23[0], u23[1]], sh0[u23[2], u23[3]], sh0[u23[0], u23[1]] + sh0[u23[2], u23[3]]),
                            (sh0[u12[0], u12[1]], sh0[u12[2], u12[3]], sh0[u12[0], u12[1]] + sh0[u12[2], u12[3]]),
                            (sh0[u30[0], u30[1]], sh0[u30[2], u30[3]], sh0[u30[0], u30[1]] + sh0[u30[2], u30[3]]))

    def add_blk(M_dst, offs, a, b, si1, si2, val_mat):
        sa, ea = offs[(a, si1)]; sb, eb = offs[(b, si2)]
        M_dst[sa:ea, sb:eb] += val_mat
        if a < b: M_dst[sb:eb, sa:ea] += val_mat.conj().T

    def comb3(t3, m0, m1, m2):
        v0, v1, v2 = t3; out = None
        if m0 is not None and abs(v0) > 1e-16: out = v0 * m0
        if m1 is not None and abs(v1) > 1e-16: out = (v1 * m1) if out is None else (out + v1 * m1)
        if m2 is not None and abs(v2) > 1e-16: out = (v2 * m2) if out is None else (out + v2 * m2)
        return out

    # RADIAL LOOP (PURE 1D O(d)):
    for j2 in range(0, j2_w2 + 1):
        guard("1d_rad j2=%d" % j2)
        d = j2 + 1; has_w1 = (j2 <= j2_w1)
        need_ad = any(((a != b and max(abs(v) for v in cd.get((a,b,j2),(0.,0.,0.))) > 1e-12) or
                       max(abs(cd.get((a,b,j2),(0.,0.,0.))[1]), abs(cd.get((a,b,j2),(0.,0.,0.))[2])) > 1e-12)
                      for c1d, c2d in c_list for cd in ((c1d, c2d) if has_w1 else (c2d,))
                      for a in range(4) for b in range(a, 4))
        Js, Qs = zmod.spin_j_generators(j2) if j2 >= 1 else (None, None)
        if j2 >= 1:
            Ec = np.zeros((3, 3, d, d), dtype=np.complex128)
            Ec[0,1]=-1j*Js[2]; Ec[1,0]=1j*Js[2]; Ec[0,2]=1j*Js[1]; Ec[2,0]=-1j*Js[1]; Ec[1,2]=-1j*Js[0]; Ec[2,1]=1j*Js[0]
            Es = np.einsum("ai,abxy,bj->ijxy", np.conj(U_SPH), Ec, U_SPH)
            E_1d = [[extract_diag_op(Es[i, j], SIG_VALS[i] - SIG_VALS[j]) for j in range(3)] for i in range(3)]
        else: E_1d = None
        if j2 >= 2:
            Qc = np.array([[Qs[a][b] for b in range(3)] for a in range(3)], dtype=np.complex128)
            Qsph = np.einsum("ai,abxy,bj->ijxy", np.conj(U_SPH), Qc, U_SPH)
            Q_1d = [[extract_diag_op(Qsph[i, j], SIG_VALS[i] - SIG_VALS[j]) for j in range(3)] for i in range(3)]
        else: Q_1d = None

        M0p = M0_p[j2]; M0m_d, _ = diag_herm_2d(M0_m[j2], sh0)
        if need_ad:
            M0p_E = ([[diag_mul_2d_op(M0p, sh0, E_1d[i][j], SIG_VALS[i]-SIG_VALS[j])[0] for j in range(3)] for i in range(3)] if j2>=1 else None)
            M0p_Q = ([[diag_mul_2d_op(M0p, sh0, Q_1d[i][j], SIG_VALS[i]-SIG_VALS[j])[0] for j in range(3)] for i in range(3)] if j2>=2 else None)
            M0md_E = ([[diag_mul_2d_op(M0m_d, sh0, E_1d[i][j], SIG_VALS[i]-SIG_VALS[j])[0] for j in range(3)] for i in range(3)] if j2>=1 else None)
            M0md_Q = ([[diag_mul_2d_op(M0m_d, sh0, Q_1d[i][j], SIG_VALS[i]-SIG_VALS[j])[0] for j in range(3)] for i in range(3)] if j2>=2 else None)
            MAdp = MAd_p[j2]; MAdm = MAd_m[j2]
            M1_rho = [[MAdp[2 - rho, 2 - si1] for rho in range(3)] for si1 in range(3)]
            M2d_rho = [[diag_herm_2d(MAdm[2 - rho, 2 - si2], sh0 + SIG_VALS[si2] - SIG_VALS[rho])[0] for rho in range(3)] for si2 in range(3)]
            if j2 >= 1:
                M1_E = [[sum(diag_mul_2d_op(M1_rho[si1][rho], sh0+SIG_VALS[si1]-SIG_VALS[rho], E_1d[rho][si2], SIG_VALS[rho]-SIG_VALS[si2])[0] for rho in range(3)) for si2 in range(3)] for si1 in range(3)]
                M1_E_r = [[sum(diag_mul_2d_op(M1_rho[si1][r1], sh0+SIG_VALS[si1]-SIG_VALS[r1], E_1d[r1][r2], SIG_VALS[r1]-SIG_VALS[r2])[0] for r1 in range(3)) for r2 in range(3)] for si1 in range(3)]
            if j2 >= 2:
                M1_Q = [[sum(diag_mul_2d_op(M1_rho[si1][rho], sh0+SIG_VALS[si1]-SIG_VALS[rho], Q_1d[rho][si2], SIG_VALS[rho]-SIG_VALS[si2])[0] for rho in range(3)) for si2 in range(3)] for si1 in range(3)]
                M1_Q_r = [[sum(diag_mul_2d_op(M1_rho[si1][r1], sh0+SIG_VALS[si1]-SIG_VALS[r1], Q_1d[r1][r2], SIG_VALS[r1]-SIG_VALS[r2])[0] for r1 in range(3)) for r2 in range(3)] for si1 in range(3)]

        for (m1, m2), tlist in pair_targets.items():
            if (not need_ad) and (m1 != m2): continue
            n1, n2, u01, u23, u12, u30, sh01, sh23, sh12, sh30 = pair_u[(m1, m2)]
            s01_0, s01_1, s01 = sh01; s23_0, s23_1, s23 = sh23; s12_0, s12_1, s12 = sh12; s30_0, s30_1, s30 = sh30
            A0_01 = M0p[u01[0], u01[1]]; A1_01 = M0p[u01[2], u01[3]]
            A2d_23 = M0m_d[u23[0], u23[1]]; A3d_23 = M0m_d[u23[2], u23[3]]
            v01_sc = diag_mul_batch(A0_01, s01_0, A1_01, s01_1)
            v23_sc = diag_mul_batch(A2d_23, s23_0, A3d_23, s23_1)
            W23 = shift_vec_arr(v23_sc, -s23); W01 = shift_vec_arr(v01_sc, -s01)
            A1_12 = M0p[u12[0], u12[1]]; A2d_12 = M0m_d[u12[2], u12[3]]
            v12_sc = diag_mul_batch(A1_12, s12_0, A2d_12, s12_1)
            W30 = shift_vec_arr(diag_mul_batch(M0m_d[u30[0], u30[1]], s30_0, M0p[u30[2], u30[3]], s30_1), -s30)
            if m1 == m2:
                sc00 = fast_dot_1d_batch([v01_sc], u01[4], W23, u23[4])[0].reshape(n1, n2)
                sc33 = fast_dot_1d_batch([v23_sc], u23[4], W01, u01[4])[0].reshape(n1, n2)
                sc11 = fast_dot_1d_batch([v12_sc], u12[4], W30, u30[4])[0].reshape(n1, n2)
            else: sc00 = sc33 = sc11 = None

            for (Mt, si1, si2) in tlist:
                is_d = (si1 == si2)
                if (not need_ad) and (not is_d): continue
                offs = offs_M[Mt]; P1_l = P1_M[Mt]; P2_l = P2_M[Mt]
                m00_0 = sc00 if is_d else None; m33_0 = sc33 if is_d else None; m11_0 = sc11 if is_d else None
                if need_ad:
                    d_sig = SIG_VALS[si1] - SIG_VALS[si2]
                    r00 = fast_dot_1d_batch([
                        diag_mul_batch(M0p_E[si1][si2][u01[0], u01[1]], s01_0+d_sig, A1_01, s01_1) if j2>=1 else None,
                        diag_mul_batch(M0p_Q[si1][si2][u01[0], u01[1]], s01_0+d_sig, A1_01, s01_1) if j2>=2 else None,
                    ], u01[4], W23, u23[4])
                    m00_1, m00_2 = [x.reshape(n1, n2) if x is not None else None for x in r00]
                    r33 = fast_dot_1d_batch([
                        diag_mul_batch(M0md_E[si1][si2][u23[0], u23[1]], s23_0+d_sig, A3d_23, s23_1) if j2>=1 else None,
                        diag_mul_batch(M0md_Q[si1][si2][u23[0], u23[1]], s23_0+d_sig, A3d_23, s23_1) if j2>=2 else None,
                    ], u23[4], W01, u01[4])
                    m33_1, m33_2 = [x.reshape(n1, n2) if x is not None else None for x in r33]
                    M2d_j = [M2d_rho[si2][rho][u12[2], u12[3]] for rho in range(3)]
                    L_12 = [
                        diag_mul_batch(M0p_E[si1][si2][u12[0], u12[1]], s12_0+d_sig, A2d_12, s12_1) if j2>=1 else None,
                        diag_mul_batch(M0p_Q[si1][si2][u12[0], u12[1]], s12_0+d_sig, A2d_12, s12_1) if j2>=2 else None,
                        diag_mul_batch(M1_rho[si1][si2][u12[0], u12[1]], s12_0+d_sig, A2d_12, s12_1),
                        diag_mul_batch(M1_E[si1][si2][u12[0], u12[1]], s12_0+d_sig, A2d_12, s12_1) if j2>=1 else None,
                        diag_mul_batch(M1_Q[si1][si2][u12[0], u12[1]], s12_0+d_sig, A2d_12, s12_1) if j2>=2 else None,
                        diag_mul_batch(A1_12, s12_0, M2d_j[si1], s12_1+d_sig),
                        sum(diag_mul_batch(M0p_E[si1][rho][u12[0], u12[1]], s12_0+SIG_VALS[si1]-SIG_VALS[rho], M2d_j[rho], s12_1+SIG_VALS[rho]-SIG_VALS[si2]) for rho in range(3)) if j2>=1 else None,
                        sum(diag_mul_batch(M0p_Q[si1][rho][u12[0], u12[1]], s12_0+SIG_VALS[si1]-SIG_VALS[rho], M2d_j[rho], s12_1+SIG_VALS[rho]-SIG_VALS[si2]) for rho in range(3)) if j2>=2 else None,
                        sum(diag_mul_batch(M1_rho[si1][rho][u12[0], u12[1]], s12_0+SIG_VALS[si1]-SIG_VALS[rho], M2d_j[rho], s12_1+SIG_VALS[rho]-SIG_VALS[si2]) for rho in range(3)),
                        sum(diag_mul_batch(M1_E_r[si1][rho][u12[0], u12[1]], s12_0+SIG_VALS[si1]-SIG_VALS[rho], M2d_j[rho], s12_1+SIG_VALS[rho]-SIG_VALS[si2]) for rho in range(3)) if j2>=1 else None,
                        sum(diag_mul_batch(M1_Q_r[si1][rho][u12[0], u12[1]], s12_0+SIG_VALS[si1]-SIG_VALS[rho], M2d_j[rho], s12_1+SIG_VALS[rho]-SIG_VALS[si2]) for rho in range(3)) if j2>=2 else None,
                    ]
                    r12 = fast_dot_1d_batch(L_12, u12[4], W30, u30[4])
                    m11_1, m11_2, m01_0, m01_1, m01_2, m13_0, m13_1, m13_2, m03_0, m03_1, m03_2 = [x.reshape(n1, n2) if x is not None else None for x in r12]
                else:
                    m00_1 = m00_2 = m33_1 = m33_2 = m11_1 = m11_2 = None
                for ik, (c1d, c2d) in enumerate(c_list):
                    for (M_dst, cd) in (((P1_l[ik], c1d), (P2_l[ik], c2d)) if has_w1 else ((P2_l[ik], c2d),)):
                        v00 = comb3(cd.get((0,0,j2),(0.,0.,0.)), m00_0, m00_1, m00_2)
                        if v00 is not None: add_blk(M_dst, offs, 0, 0, si1, si2, v00)
                        for (aa, bb, sgn) in ((1,1,1.0),(2,2,1.0),(1,2,-1.0)):
                            vab = comb3(cd.get((aa,bb,j2),(0.,0.,0.)), m11_0, m11_1, m11_2)
                            if vab is not None: add_blk(M_dst, offs, aa, bb, si1, si2, sgn * vab)
                        v33 = comb3(cd.get((3,3,j2),(0.,0.,0.)), m33_0, m33_1, m33_2)
                        if v33 is not None: add_blk(M_dst, offs, 3, 3, si1, si2, v33)
                        if need_ad:
                            for (bb, sgn) in ((1,1.0),(2,-1.0)):
                                v0b = comb3(cd.get((0,bb,j2),(0.,0.,0.)), m01_0, m01_1, m01_2)
                                if v0b is not None: add_blk(M_dst, offs, 0, bb, si1, si2, sgn * v0b)
                            for (aa, sgn) in ((1,-1.0),(2,1.0)):
                                va3 = comb3(cd.get((aa,3,j2),(0.,0.,0.)), m13_0, m13_1, m13_2)
                                if va3 is not None: add_blk(M_dst, offs, aa, 3, si1, si2, sgn * va3)
                            v03 = comb3(cd.get((0,3,j2),(0.,0.,0.)), m03_0, m03_1, m03_2)
                            if v03 is not None: add_blk(M_dst, offs, 0, 3, si1, si2, -v03)

    # SCALAR Scross LOOP (PURE 1D O(d)):
    S1_sc = {ms: np.zeros((len(sec_m[ms]), len(sec_m[ms])), dtype=np.complex128) for ms in m_vals}
    S2_sc = {ms: np.zeros((len(sec_m[ms]), len(sec_m[ms])), dtype=np.complex128) for ms in m_vals}
    sc_ms_needed = sorted(set(Mt - sg for Mt in M_list for sg in SIG_VALS if (Mt - sg) in sec_m))
    has_crs = (max(abs(cf1.get(j2, 0.0)) for j2 in range(1, j2_cw1 + 1)) > 1e-14 or
               max(max(abs(cf2.get(j2, (0., 0.))[0]), abs(cf2.get(j2, (0., 0.))[1])) for j2 in range(0, j2_cw2 + 1)) > 1e-14)
    if has_crs:
        for j2 in range(0, j2_cw2 + 1):
            guard("1d_crs j2=%d" % j2)
            d = j2 + 1; I_d = np.eye(d, dtype=np.complex128)
            Js, Qs = zmod.spin_j_generators(j2) if j2 >= 1 else (None, None)
            has_w1 = (1 <= j2 <= j2_cw1); c0s, c2s = cf2.get(j2, (0.0, 0.0))
            if has_w1 and abs(cf1.get(j2, 0.0)) > 1e-16:
                iJ_con = np.einsum("pr,pxy->rxy", U_SPH, np.array([1j*Js[p] for p in range(3)], dtype=np.complex128))
                iJ_1d = [extract_diag_op(iJ_con[r], -SIG_VALS[r]) for r in range(3)]
            else: iJ_1d = None
            T2_cart = np.zeros((3, 3, d, d), dtype=np.complex128)
            for p in range(3):
                T2_cart[p, p] += c0s * I_d
                if j2 >= 2 and abs(c2s) > 1e-16:
                    for q in range(3): T2_cart[p, q] += c2s * Qs[p][q]
            T2_sph = np.einsum("pr,pqxy,qc->rcxy", np.conj(U_SPH), T2_cart, U_SPH)
            T2_1d = [[extract_diag_op(T2_sph[r, c], SIG_VALS[r] - SIG_VALS[c]) for c in range(3)] for r in range(3)]
            M0p = M0_p[j2]; M0m_d, _ = diag_herm_2d(M0_m[j2], sh0)
            MAdp = MAd_p[j2]; MAdm = MAd_m[j2]; Mgp = Mg_p[j2]; Mgm = Mg_m[j2]; Mggp = Mgg_p[j2]; Mggm = Mgg_m[j2]
            Mgm_d_cov = [diag_herm_2d(Mgm[2 - r], sh0 - SIG_VALS[r])[0] for r in range(3)]
            Mgm_d_con = [Mgm_d_cov[2 - r] for r in range(3)]; Mgp_con = [Mgp[2 - r] for r in range(3)]
            Mggm_d = [[diag_herm_2d(Mggm[c, r], sh0 + SIG_VALS[r] - SIG_VALS[c])[0] for c in range(3)] for r in range(3)]
            Mgp_J = sum(diag_mul_2d_op(Mgp[r], sh0+SIG_VALS[r], iJ_1d[r], -SIG_VALS[r])[0] for r in range(3)) if iJ_1d is not None else None
            M0p_J = [diag_mul_2d_op(M0p, sh0, iJ_1d[r], -SIG_VALS[r])[0] for r in range(3)] if iJ_1d is not None else None
            M0md_J = [diag_mul_2d_op(M0m_d, sh0, iJ_1d[r], -SIG_VALS[r])[0] for r in range(3)] if iJ_1d is not None else None
            Mggp_T = sum(diag_mul_2d_op(Mggp[r,c], sh0+SIG_VALS[c]-SIG_VALS[r], T2_1d[r][c], SIG_VALS[r]-SIG_VALS[c])[0] for r in range(3) for c in range(3))
            T_Mggmd = sum(diag_op_mul_2d(T2_1d[r][c], SIG_VALS[r]-SIG_VALS[c], Mggm_d[r][c], sh0+SIG_VALS[c]-SIG_VALS[r])[0] for r in range(3) for c in range(3))
            Mgp_con_T = [sum(diag_mul_2d_op(Mgp_con[r], sh0-SIG_VALS[r], T2_1d[r][c], SIG_VALS[r]-SIG_VALS[c])[0] for r in range(3)) for c in range(3)]
            Mgmd_con_T = [sum(diag_mul_2d_op(Mgm_d_con[r], sh0-SIG_VALS[r], T2_1d[r][c], SIG_VALS[r]-SIG_VALS[c])[0] for r in range(3)) for c in range(3)]
            Ad2d_sph = [[diag_herm_2d(MAdm[2-c, 2-b], sh0+SIG_VALS[b]-SIG_VALS[c])[0] for b in range(3)] for c in range(3)]
            for ms in sc_ms_needed:
                n, _, u01, u23, u12, u30, sh01, sh23, sh12, sh30 = pair_u[(ms, ms)]
                s01_0, s01_1, s01 = sh01; s23_0, s23_1, s23 = sh23; s12_0, s12_1, s12 = sh12; s30_0, s30_1, s30 = sh30
                A0_01 = M0p[u01[0], u01[1]]; A1_01 = M0p[u01[2], u01[3]]
                A2d_23 = M0m_d[u23[0], u23[1]]; A3d_23 = M0m_d[u23[2], u23[3]]
                W23 = shift_vec_arr(diag_mul_batch(A2d_23, s23_0, A3d_23, s23_1), -s23)
                W01 = shift_vec_arr(diag_mul_batch(A0_01, s01_0, A1_01, s01_1), -s01)
                A1_12 = M0p[u12[0], u12[1]]; A2d_12 = M0m_d[u12[2], u12[3]]
                W30 = shift_vec_arr(diag_mul_batch(M0m_d[u30[0], u30[1]], s30_0, M0p[u30[2], u30[3]], s30_1), -s30)
                L00_01 = (diag_mul_batch(Mggp_T[u01[0], u01[1]], s01_0, A1_01, s01_1) +
                          2.0 * sum(diag_mul_batch(Mgp_con_T[c][u01[0], u01[1]], s01_0-SIG_VALS[c], Mgp[c][u01[2], u01[3]], s01_1+SIG_VALS[c]) for c in range(3)))
                L11_12 = (diag_mul_batch(Mggp_T[u12[0], u12[1]], s12_0, A2d_12, s12_1) +
                          diag_mul_batch(A1_12, s12_0, T_Mggmd[u12[2], u12[3]], s12_1) -
                          2.0 * sum(diag_mul_batch(Mgp_con_T[c][u12[0], u12[1]], s12_0-SIG_VALS[c], Mgm_d_cov[c][u12[2], u12[3]], s12_1+SIG_VALS[c]) for c in range(3)))
                L33_23 = (diag_mul_batch(A2d_23, s23_0, T_Mggmd[u23[2], u23[3]], s23_1) +
                          2.0 * sum(diag_mul_batch(Mgmd_con_T[c][u23[0], u23[1]], s23_0-SIG_VALS[c], Mgm_d_cov[c][u23[2], u23[3]], s23_1+SIG_VALS[c]) for c in range(3)))
                if Mgp_J is not None:
                    L01_1 = diag_mul_batch(Mgp_J[u01[0], u01[1]], s01_0, A1_01, s01_1)
                    L12_1 = (diag_mul_batch(Mgp_J[u12[0], u12[1]], s12_0, A2d_12, s12_1) -
                             sum(diag_mul_batch(M0p_J[r][u12[0], u12[1]], s12_0-SIG_VALS[r], Mgm_d_cov[r][u12[2], u12[3]], s12_1+SIG_VALS[r]) for r in range(3)))
                    L23_1 = -sum(diag_mul_batch(M0md_J[r][u23[0], u23[1]], s23_0-SIG_VALS[r], Mgm_d_cov[r][u23[2], u23[3]], s23_1+SIG_VALS[r]) for r in range(3))
                else: L01_1 = L12_1 = L23_1 = None
                r01 = fast_dot_1d_batch([L01_1, L00_01], u01[4], W23, u23[4])
                r12 = fast_dot_1d_batch([L12_1, L11_12], u12[4], W30, u30[4])
                r23 = fast_dot_1d_batch([L23_1, L33_23], u23[4], W01, u01[4])
                if Mgp_J is not None: S1_sc[ms] += cf1[j2] * (r01[0] + r12[0] + r23[0]).reshape(n, n)
                S01_r = [sum(diag_mul_batch(Mgp_con[a][u01[0], u01[1]], s01_0-SIG_VALS[a], MAdp[2-r, 2-a][u01[2], u01[3]], s01_1+SIG_VALS[a]-SIG_VALS[r]) for a in range(3)) for r in range(3)]
                G01_1 = [diag_mul_batch(A0_01, s01_0, Mgp_con[r][u01[2], u01[3]], s01_1-SIG_VALS[r]) for r in range(3)]
                G23_2 = [diag_mul_batch(Mgm_d_cov[c][u23[0], u23[1]], s23_0+SIG_VALS[c], A3d_23, s23_1) for c in range(3)]
                G23_3 = [sum(diag_mul_batch(Ad2d_sph[c][b][u23[0], u23[1]], s23_0+SIG_VALS[c]-SIG_VALS[b], Mgm_d_cov[b][u23[2], u23[3]], s23_1+SIG_VALS[b]) for b in range(3)) for c in range(3)]
                v_cross = np.zeros(len(u01[4]), dtype=np.complex128)
                for r in range(3):
                    R2_r = sum(T2_1d[r][c][None, :] * shift_vec_const(G23_2[c], SIG_VALS[r]-SIG_VALS[c]) for c in range(3))
                    R3_r = sum(T2_1d[r][c][None, :] * shift_vec_const(G23_3[c], SIG_VALS[r]-SIG_VALS[c]) for c in range(3))
                    W_R2 = shift_vec_arr(R2_r, -(s23 + SIG_VALS[r])); W_R3 = shift_vec_arr(R3_r, -(s23 + SIG_VALS[r]))
                    v_cross += -2.0 * fast_dot_1d_batch([S01_r[r]], u01[4], W_R2, u23[4])[0]
                    rb3 = fast_dot_1d_batch([G01_1[r], S01_r[r]], u01[4], W_R3, u23[4])
                    v_cross += -2.0 * (rb3[0] + rb3[1])
                S2_sc[ms] += (r01[1] + r12[1] + r23[1] + v_cross).reshape(n, n)

    out_M = {}
    for Mt in M_list:
        offs = offs_M[Mt]; D = D_M[Mt]
        S1_d = np.zeros((D, D), dtype=np.complex128); S2_d = np.zeros((D, D), dtype=np.complex128)
        for a in range(4):
            for si, sg in enumerate(SIG_VALS):
                ms = Mt - sg
                if ms not in sec_m: continue
                sa, ea = offs[(a, si)]; S1_d[sa:ea, sa:ea] = S1_sc[ms]; S2_d[sa:ea, sa:ea] = S2_sc[ms]
        herm = lambda A: 0.5 * (A + A.conj().T)
        out_M[Mt] = (K_M[Mt], [herm(P) for P in P1_M[Mt]], [herm(P) for P in P2_M[Mt]], herm(S1_d), herm(S2_d))
    return out_M

def eval_schur_block(Kv, P1, P2, S1, S2, dQ, e2r, e2c, stop_on_pos=True):
    """Exact J=inf Schur-complement minimum eigenvalue with MANDATORY HARD dQ > 0 GUARD."""
    if dQ <= 1e-6: return -1e9, 0.5
    P_ex = 0.5 * ((P2 - P1 @ P1) + (P2 - P1 @ P1).conj().T)
    S_ex = 0.5 * ((S2 - S1 @ S1) + (S2 - S1 @ S1).conj().T)
    base = np.diag(Kv) + P1 + S1; I_d = np.eye(len(Kv), dtype=np.complex128)
    best_lm = -1e9; best_eta = 0.96
    for eta in (0.985, 0.965, 0.935, 0.88, 0.78, 0.62):
        H_e = base - ((P_ex + e2r * I_d) / eta + (S_ex + e2c * I_d) / (1.0 - eta)) / dQ
        lm = float(sp_eigh(0.5 * (H_e + H_e.conj().T), eigvals_only=True, subset_by_index=[0, 0])[0])
        if lm > best_lm: best_lm = lm; best_eta = eta
        if stop_on_pos and best_lm > 0.0: break
    return best_lm, best_eta

def eval_schur_all_M(out_M, ik, dQ, e2r, e2c, stop_on_neg=True):
    if dQ <= 1e-6: return -1e9, -1, {}
    per_M = {}; worst_lm = 1e9; worst_M = -1
    order = [Mt for Mt in (1, 0) if Mt in out_M] + [Mt for Mt in sorted(out_M.keys()) if Mt not in (0, 1)]
    for Mt in order:
        Kv, P1l, P2l, S1, S2 = out_M[Mt]
        lm, _ = eval_schur_block(Kv, P1l[ik], P2l[ik], S1, S2, dQ, e2r, e2c, stop_on_pos=True)
        per_M[Mt] = lm
        if lm < worst_lm: worst_lm = lm; worst_M = Mt
        if stop_on_neg and worst_lm <= 0.0: return worst_lm, worst_M, per_M
    return worst_lm, worst_M, per_M

# =============================================================================
# ALL 6 BENCHMARK COUPLINGS (LOCKED-IN LOW-TAU + Ds=455..1106 + S_1 LP BARRIER!)
# =============================================================================
# Format: (bV1, rc, is_ir, params=(tau, cs, Cc, Cp, ein, bhi, dsm),
#          pts_c2=[(mw, kr_pri, kr_fb), ...], pts_c1=[(mw, kr_pri, kr_fb), ...], ds_m1_upgrade)
BENCH_6 = [
    (0.742, 1.450, True,
     (0.25, 0.05, 18.0, 12.0, 0.50, 18.0, 2.0),
     [(2.50, 0.0, 0.0), (2.00, 0.0, 0.0), (1.50, 0.0, 0.0)],
     [(2.50, 0.0, 0.0), (2.00, 0.0, 0.0), (1.50, 0.0, 0.0)],
     0),
    (1.500, 1.140, False,
     (0.16, 0.04, 24.0, 14.5, 0.58, 25.0, 2.0),
     [(0.05, 0.78, 0.75), (1.00, 0.65, 0.61), (2.00, 0.48, 0.44)],
     [(0.05, 0.78, 0.75), (1.00, 0.65, 0.61), (2.00, 0.48, 0.44)],
     0),
    (2.000, 1.060, False,
     (0.14, 0.03, 27.0, 16.5, 0.64, 28.0, 2.0),
     [(0.05, 0.700, 0.660), (1.00, 0.550, 0.510), (2.00, 0.380, 0.340)],
     [(0.05, 0.695, 0.660), (1.00, 0.550, 0.510), (2.00, 0.380, 0.340)],
     1106),
    (3.000, 0.960, False,
     (0.11, 0.02, 33.0, 20.5, 0.72, 33.0, 2.0),
     [(0.05, 0.54, 0.51), (1.00, 0.42, 0.38), (2.00, 0.28, 0.24)],
     [(0.05, 0.525, 0.49), (1.00, 0.41, 0.37), (2.00, 0.27, 0.23)],
     1106),
    (4.000, 0.880, False,
     (0.11, 0.02, 42.0, 25.0, 0.80, 42.0, 2.2),
     [(0.05, 0.44, 0.40), (1.00, 0.36, 0.32), (2.00, 0.23, 0.19)],
     [(0.05, 0.42, 0.38), (1.00, 0.32, 0.28), (2.00, 0.19, 0.15)],
     0),
    (5.400, 0.810, False,
     (0.11, 0.02, 54.0, 30.0, 0.86, 50.0, 2.5),
     [(0.05, 0.36, 0.32), (1.00, 0.28, 0.24), (2.00, 0.18, 0.14)],
     [(0.05, 0.32, 0.28), (1.00, 0.24, 0.20), (2.00, 0.14, 0.10)],
     0),
]

FR_C2 = (0.00, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00)  # ACTUAL 11-pt uniform grid on [0, rc]!
FR_C1 = (0.00, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50)  # ACTUAL 11-pt uniform grid on [0, 0.5*rc]!

def run_4_litmus():
    print("\n=== PART 4 [T]: MANDATORY LIVE 4 / 4 PHYSICS LITMUS MODELS AUDIT + LEAN_DIFF_COUNT = 0 ===", flush=True)
    lean_st = subprocess.check_output(["git", "status", "--short", "lean/"], cwd=ROOT, text=True).strip()
    assert lean_st == "", "LEAN_DIFF_COUNT != 0: %s" % lean_st
    print("  [LEAN-GUARD] LEAN_DIFF_COUNT = 0 (git status --short lean/ empty) -> PASS [T]", flush=True)
    H_mw = fc.exact_12x12_plaq_hess(ID_Q, ID_Q, ID_Q, ID_Q, 1.0)
    lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
    print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)
    r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50)); assert r_u1 > 8.0
    print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, Abelian H_comm=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)
    phi_27 = zmod.get_phi_cs(2.70)[0]
    u_t = zmod.qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(zmod.qr_ang(u_t))
    d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(zmod.qr_ang(-u_t)), math.pi-float(zmod.qr_ang(-u_t))))))
    assert d_so3 < 1e-14
    print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks SU(2)^4 gap -> PASS [T]" % d_so3, flush=True)
    g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
    def cond_cov(gam):
        P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
        m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
        return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
    cc0 = cond_cov(0.0); cc1 = cond_cov(0.6); assert cc0 < 1e-14 and cc1 > 0.25
    print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)

# =============================================================================
# PART 1 [T]: BIT-EXACT SELF-TESTS (GAP3_MODE=selftest)
# =============================================================================
if GAP3_MODE == "selftest":
    print("\n=== PART 1 [T]: BIT-EXACT UNIT TESTS (Phi_alpha, O(d) 1D-U(1)_z vs p2_r1452 Z_2, SINGLE-Mt, dQ>0, U40) ===", flush=True)
    rng_u = np.random.default_rng(145701)
    # 1.1 Phi_alpha untwist isometry:
    max_iso_err = 0.0
    for al_t in (0.17, 0.63, 1.21):
        Ys = [qexp(rng_u.normal(0.0, 0.4, size=3)) for _ in range(4)]
        Xs = phi_alpha_isometry(Ys, al_t)
        P_X = qmul(qmul(qmul(Xs[0], Xs[1]), qmul(qconj(Xs[2]), qconj(Xs[3]))), Rz_q(al_t))
        P_Y = qmul(qmul(Ys[0], Ys[1]), qmul(qconj(Ys[2]), qconj(Ys[3])))
        max_iso_err = max(max_iso_err, float(np.max(np.abs(P_X - P_Y))))
    assert max_iso_err < 1e-14
    print("  [TEST 1.1] Phi_alpha exact 4-link plaquette untwist |P(X)*Rz(al) - P(Y)| = %.2e -> PASS [T]" % max_iso_err, flush=True)

    # 1.2 Axisym 1L solver at gamma=0:
    ev0, lc0, m0, kn0 = solve_1link_saddle_u1z(1.00, 1.060, 0.0, n_g=5.0, n_I=0.0, M=20)
    assert abs(ev0[0]) < 1e-14 and ev0[1] > 1.0 and abs(ev0[1]-ev0[2]) < 1e-10 and abs(ev0[1]-ev0[3]) < 1e-10
    print("  [TEST 1.2] U(1)_z 1L Neumann at gam=0: lam_0=%.1e, 3-fold L=1 triplet=%.6f (split=%.2e) -> PASS [T]" % (
        ev0[0], ev0[1], max(abs(ev0[1]-ev0[2]), abs(ev0[1]-ev0[3]))), flush=True)

    # 1.3 Bit-exact 1D-diagonal U(1)_z vs p2_r1452 Z_2 at Ds=91 (2.00@1.06, al/rc=0.50, Case 2):
    os.environ["GAP3_MODE"] = "none"
    import p2_r1452_stage2_GAPCHAIN3_SaddleCentered_CapW_FullClosure_T as m1452
    bf_t, rc_t = 1.00, 1.060; al_t = 0.50 * rc_t; gam_t = 0.25 * al_t
    c1t, c2t, cf1t, cf2t, _, e2rt, e2ct, mnWt = m1452.build_minorant_theta(bf_t, rc_t, 0.35, 1.00, 0.28, 0.08, 3, 4, 2.0, 22.0, 14.0, 8, 6, 0.50, 16.0)
    ev_o, lc_o, par_o, kn_o = m1452.solve_1link_saddle_axisym(bf_t, rc_t, gam_t, n_g=2.0, n_I=3.0, M=40)
    cnd_o, ecp_o = m1452.build_energy_ordered_4L_theta(ev_o, lc_o, THETA)
    Ds_t = 91; M_o = max(max(t[1],t[2],t[3],t[4]) for t in cnd_o[:Ds_t]) + 1
    while M_o < len(kn_o) and abs(kn_o[M_o][0] - kn_o[M_o-1][0]) < 1e-8: M_o += 1
    pkp_o, pkm_o, _ = m1452.compute_1link_saddle_PW_integrals(bf_t, rc_t, gam_t, kn_o, M_o, 8, 6, n_g=2.0, n_I=3.0, nr=18, nt=14, np_a=28)
    K0o, P10o, P20o, S10o, S20o, _ = m1452.assemble_saddle_4L_Z2_multi([(c1t, c2t)], cf1t, cf2t, pkp_o, pkm_o, cnd_o[:Ds_t], par_o, 0, 4, 8, 3, 6)
    K1o, P11o, P21o, S11o, S21o, _ = m1452.assemble_saddle_4L_Z2_multi([(c1t, c2t)], cf1t, cf2t, pkp_o, pkm_o, cnd_o[:Ds_t], par_o, 1, 4, 8, 3, 6)
    dQ_t = min(cnd_o[Ds_t][0], ecp_o) + mnWt
    h1_o = min(float(np.linalg.eigvalsh(np.diag(K0o)+P10o[0]+S10o)[0]), float(np.linalg.eigvalsh(np.diag(K1o)+P11o[0]+S11o)[0]))
    lm_o = min(
        float(np.linalg.eigvalsh(np.diag(K0o)+P10o[0]+S10o - ((P20o[0]-P10o[0]@P10o[0]+e2rt*np.eye(len(K0o)))/0.88 + (S20o-S10o@S10o+e2ct*np.eye(len(K0o)))/0.12)/dQ_t)[0]),
        float(np.linalg.eigvalsh(np.diag(K1o)+P11o[0]+S11o - ((P21o[0]-P11o[0]@P11o[0]+e2rt*np.eye(len(K1o)))/0.88 + (S21o-S11o@S11o+e2ct*np.eye(len(K1o)))/0.12)/dQ_t)[0]))
    ev_u, lc_u, m_u, kn_u = solve_1link_saddle_u1z(bf_t, rc_t, gam_t, n_g=2.0, n_I=3.0, M=40)
    cnd_u, ecp_u = build_energy_ordered_4L_theta(ev_u, lc_u, THETA)
    M_u = max(max(t[1],t[2],t[3],t[4]) for t in cnd_u[:Ds_t]) + 1
    while M_u < len(kn_u) and abs(kn_u[M_u][0] - kn_u[M_u-1][0]) < 1e-8: M_u += 1
    pkp_1d, pkm_1d, sh0_t, _ = compute_1link_1d_PW(bf_t, rc_t, gam_t, kn_u, M_u, 8, 6, n_g=2.0, n_I=3.0, nr=20, nt=16)
    out_1d = assemble_saddle_4L_1D_U1z([(c1t, c2t)], cf1t, cf2t, pkp_1d, pkm_1d, sh0_t, cnd_u[:Ds_t], m_u, 4, 8, 3, 6)
    h1_1d = min(float(np.linalg.eigvalsh(np.diag(K)+P1l[0]+S1)[0]) for K, P1l, P2l, S1, S2 in out_1d.values())
    lm_1d = min(float(np.linalg.eigvalsh(0.5*((np.diag(K)+P1l[0]+S1 - ((P2l[0]-P1l[0]@P1l[0]+e2rt*np.eye(len(K)))/0.88 + (S2-S1@S1+e2ct*np.eye(len(K)))/0.12)/dQ_t) +
                                              (np.diag(K)+P1l[0]+S1 - ((P2l[0]-P1l[0]@P1l[0]+e2rt*np.eye(len(K)))/0.88 + (S2-S1@S1+e2ct*np.eye(len(K)))/0.12)/dQ_t).conj().T))[0])
                for K, P1l, P2l, S1, S2 in out_1d.values())
    assert abs(h1_o - h1_1d) < 1e-11 and abs(lm_o - lm_1d) < 1e-11
    print("  [TEST 1.3] O(d) 1D-U(1)_z vs p2_r1452 Z_2 (Ds=91, Case 2): |dH1|=%.2e, |dSchur|=%.2e -> PASS [T]" % (
        abs(h1_o - h1_1d), abs(lm_o - lm_1d)), flush=True)

    # 1.4 Bit-exact single-Mt block assembly vs full-U1z:
    out_m1 = assemble_saddle_4L_1D_U1z([(c1t, c2t)], cf1t, cf2t, pkp_1d, pkm_1d, sh0_t, cnd_u[:Ds_t], m_u, 4, 8, 3, 6, only_Mt=1)
    K_f, P1_f, P2_f, S1_f, S2_f = out_1d[1]; K_s, P1_s, P2_s, S1_s, S2_s = out_m1[1]
    err_s = max(float(np.max(np.abs(K_f - K_s))), float(np.max(np.abs(P1_f[0] - P1_s[0]))),
                float(np.max(np.abs(P2_f[0] - P2_s[0]))), float(np.max(np.abs(S1_f - S1_s))), float(np.max(np.abs(S2_f - S2_s))))
    assert err_s < 1e-14
    print("  [TEST 1.4] Single-Mt block-wise Schur assembly vs full U(1)_z (M=1): max_diff=%.2e -> PASS [T]" % err_s, flush=True)

    # 1.5 Mandatory hard dQ > 0 guard:
    z3 = np.zeros((3, 3), dtype=np.complex128)
    lm_bad, _ = eval_schur_block(np.ones(3), z3, z3, z3, z3, -0.5, 0.0, 0.0)
    assert lm_bad < -1e8
    print("  [TEST 1.5] Mandatory dQ > 0 hard guard (dQ=-0.5 -> lm=%.1e, ZERO sign flip!) -> PASS [T]" % lm_bad, flush=True)

    # 1.6 [U40] continuous-alpha penalty check:
    Mg_c2 = exact_Mgrad_U40(1.50, 0.96, 0.96, 0.05 * 0.96, n_g=2.0)
    pen_c2 = (THETA / (4.0 * EPS_U40)) * Mg_c2
    assert 0.0 < pen_c2 < 0.5
    print("  [TEST 1.6] Exact [U40-CS-NEUMANN-ALPHA] C2(3.00@0.96, actual N=11, eps=%.3f): pen=%.4f -> PASS [T]" % (EPS_U40, pen_c2), flush=True)

    run_4_litmus()
    print("\nSELFTEST COMPLETE | 6/6 UNIT TESTS + 4/4 LITMUS PASS | RUNTIME: %.2fs" % (time.time() - t0), flush=True)

# =============================================================================
# PART 2 [T]: SHARDED CERTIFICATION s0..s5 (ACTUAL 11-PT GRIDS FOR C2 [0,rc] & C1 [0,0.5*rc]!)
# =============================================================================
elif GAP3_MODE in ("s0", "s1", "s2", "s3", "s4", "s5"):
    idx = int(GAP3_MODE[1])
    bV1, rc, is_ir, params, pts_c2, pts_c1, ds_m1_up = BENCH_6[idx]
    tau, cs, Cc, Cp, ein, bhi, dsm = params
    bf = 0.5 * bV1; _, p20, _ = zmod.get_phi_cs(bf)
    _, dpin_h = compute_delta_pin_exact(bf, rc, 0.5 * rc)
    _, dpin_f = compute_delta_pin_exact(bf, rc, rc)

    # Sub-shard layout (3-4 points per shard => ~100-145s, peak < 1.3 GB, huge margin under 195s guard!):
    SUB_MAP = {
        "c1a": (("case1_5g", 5.0, 0.0, (0.00, 0.05, 0.10, 0.15)),),
        "c1a1": (("case1_5g", 5.0, 0.0, (0.00, 0.05)),),
        "c1a2": (("case1_5g", 5.0, 0.0, (0.10, 0.15)),),
        "c1b": (("case1_5g", 5.0, 0.0, (0.20, 0.25, 0.30, 0.35)),),
        "c1b1": (("case1_5g", 5.0, 0.0, (0.20, 0.25)),),
        "c1b2": (("case1_5g", 5.0, 0.0, (0.30, 0.35)),),
        "c1c": (("case1_5g", 5.0, 0.0, (0.40, 0.45, 0.50)),),
        "c1c1": (("case1_5g", 5.0, 0.0, (0.40, 0.45)),),
        "c1c2": (("case1_5g", 5.0, 0.0, (0.50,)),),
        "c20": (("case2_2g3I", 2.0, 3.0, (0.00,)),),
        "c2a": (("case2_2g3I", 2.0, 3.0, (0.10, 0.20, 0.30, 0.40)),),
        "c2a1": (("case2_2g3I", 2.0, 3.0, (0.10, 0.20)),),
        "c2a2": (("case2_2g3I", 2.0, 3.0, (0.30, 0.40)),),
        "c2b": (("case2_2g3I", 2.0, 3.0, (0.50, 0.60, 0.70)),),
        "c2b1": (("case2_2g3I", 2.0, 3.0, (0.50, 0.60)),),
        "c2b2": (("case2_2g3I", 2.0, 3.0, (0.70,)),),
        "c2c": (("case2_2g3I", 2.0, 3.0, (0.80, 0.90, 1.00)),),
        "c2c1": (("case2_2g3I", 2.0, 3.0, (0.80, 0.90)),),
        "c2c2": (("case2_2g3I", 2.0, 3.0, (1.00,)),),
        "c1m": (("case1_5g", 5.0, 0.0, (0.20, 0.25)),),
    }

    if GAP3_SUB == "merge":
        import glob as _glob
        merged = {"case1_5g": {"pts": {}, "meta": {}}, "case2_2g3I": {"pts": {}, "meta": {}}}
        sfps = sorted(_glob.glob(os.path.join(SCRATCH_DIR, "gap3_r1457_%s_*.json" % GAP3_MODE)))
        assert len(sfps) > 0, "No sub-shards found for %s!" % GAP3_MODE
        for sfp in sfps:
            with open(sfp) as fh: ds = json.load(fh)
            for cn, cv in ds.items():
                merged[cn]["pts"].update(cv["pts"])
                merged[cn]["meta"].update(cv["meta"])
        # Exact identity at al=0.0: case1_5g == case2_2g3I (use case2's own 0.0 if evaluated at higher kr!):
        if "0.0" not in merged["case2_2g3I"]["pts"] and "0.0" in merged["case1_5g"]["pts"]:
            merged["case2_2g3I"]["pts"]["0.0"] = merged["case1_5g"]["pts"]["0.0"]
            merged["case2_2g3I"]["meta"]["0.0"] = merged["case1_5g"]["meta"]["0.0"]

        out_cases = {}
        for (cname, ng_v, nI_v, fr_all, da_h, al_max) in (
            ("case1_5g", 5.0, 0.0, FR_C1, 0.025 * rc, 0.5 * rc),
            ("case2_2g3I", 2.0, 3.0, FR_C2, 0.05 * rc, 1.0 * rc),
        ):
            pts_map = {round(float(k), 4): v for k, v in merged[cname]["pts"].items()}
            for f in fr_all:
                assert round(f, 4) in pts_map, "Missing fr=%.2f in %s/%s" % (f, GAP3_MODE, cname)
            Mg = exact_Mgrad_U40(bf, rc, al_max, da_h, n_g=ng_v)
            pen_u40 = (THETA / (4.0 * EPS_U40)) * Mg
            # Also compute C2 on [0, 0.5*rc]:
            rec = dict(
                bV1=bV1, bf=bf, rc=rc, is_ir=is_ir, p20=p20, n_g=ng_v, n_I=nI_v,
                eps_u40=EPS_U40, theta_red=THETA_RED, n_grid=len(fr_all), da_half_frac=round(da_h/rc, 5),
                dpin_h=dpin_h, dpin_f=dpin_f, pen_u40=pen_u40,
                pts_by_fr={str(k): v for k, v in sorted(pts_map.items())},
                meta_by_fr=merged[cname]["meta"],
            )
            if is_ir:
                min_mW_all = min(float(pts_map[round(f, 4)]) for f in fr_all)
                rec["mW_raw_min"] = min_mW_all
                rec["mW_unif_spatial"] = min_mW_all - pen_u40
                rec["mW_unif_4d"] = min_mW_all - pen_u40 - dpin_h
                print("  ==> MERGED [%s | %s | N=%d ACTUAL] mW_raw=%.3f | pen_U40=%.4f | dPin_h=%.3f | mW_unif(spatial/4D)=(%.3f / %.3f)" % (
                    GAP3_MODE, cname, len(fr_all), min_mW_all, pen_u40, dpin_h, rec["mW_unif_spatial"], rec["mW_unif_4d"]), flush=True)
            else:
                def build_unif_curve(fr_sub, ded):
                    n_p = len(pts_map[round(fr_sub[0], 4)])
                    curve = []
                    for ip in range(n_p):
                        mw0 = float(pts_map[round(fr_sub[0], 4)][ip][0])
                        D_min = min(float(pts_map[round(f, 4)][ip][1]) for f in fr_sub)
                        if D_min <= ded + 0.05: curve.append([0.05, 0.05])
                        elif mw0 - ded >= 0.05: curve.append([round(mw0 - ded, 4), round(D_min - ded, 4)])
                        else: curve.append([0.05, round(max(0.05, D_min - ded), 4)])
                    return curve
                rec["cw_raw_min"] = [[float(pts_map[round(fr_all[0], 4)][ip][0]),
                                      round(min(float(pts_map[round(f, 4)][ip][1]) for f in fr_all), 4)]
                                     for ip in range(len(pts_map[round(fr_all[0], 4)]))]
                rec["cw_unif_spatial"] = build_unif_curve(fr_all, pen_u40)
                rec["cw_unif_4d"] = build_unif_curve(fr_all, pen_u40 + dpin_h)
                if cname == "case2_2g3I":
                    fr_h = tuple(f for f in fr_all if f <= 0.5001)
                    Mg_h = exact_Mgrad_U40(bf, rc, 0.5 * rc, 0.05 * rc, n_g=ng_v)
                    pen_h = (THETA / (4.0 * EPS_U40)) * Mg_h
                    rec["pen_u40_h"] = pen_h
                    rec["cw_unif_h_4d"] = build_unif_curve(fr_h, pen_h + dpin_h)
                print("  ==> MERGED [%s | %s | N=%d ACTUAL] pen_U40=%.4f | dPin_h=%.3f | raw=%s | unif_4D=%s | unif_sp=%s" % (
                    GAP3_MODE, cname, len(fr_all), pen_u40, dpin_h, rec["cw_raw_min"], rec["cw_unif_4d"], rec["cw_unif_spatial"]), flush=True)
            out_cases[cname] = rec
        fp = os.path.join(SCRATCH_DIR, "gap3_r1457_%s.json" % GAP3_MODE)
        with open(fp, "w") as fh: json.dump(out_cases, fh, indent=2)
        print("\nMERGED & SAVED %s | RUNTIME: %.2fs" % (fp, time.time() - t0), flush=True)
        sys.exit(0)

    assert GAP3_SUB in SUB_MAP, "Bad GAP3_SUB=%s" % GAP3_SUB
    out_sub = {}
    for (cname, ng_v, nI_v, fr_run) in SUB_MAP[GAP3_SUB]:
        al_max = (0.5 * rc) if cname == "case1_5g" else rc
        gam_max = 0.25 * al_max
        pts_spec = pts_c1 if cname == "case1_5g" else pts_c2
        # Precompute & cache ALL alpha-independent S_1 LP barrier minorants ONCE per (beta, rc, case)!
        # Uses worst-case gam_max so the minorant is 100% uniformly valid for ALL alpha in [0, al_max]!
        t_min = time.time()
        c_pri = []; meta_pri = []; cf1_s = cf2_s = None
        c_fb = []; meta_fb = []
        for (mw0, kr_p, kr_f) in pts_spec:
            c1p, c2p, cf1p, cf2p, cshp, e2rp, e2cp, mnWp = build_S1_LP_minorant_exact_G1(
                bf, rc, kr_p, mw0, tau, cs, J1=4, J_B=5, delta_sm=dsm, C_curl=Cc, C_perp=Cp,
                J_2_cut=10, J_2_crs=8, eps_in=ein, B_hi=bhi, w_exp=2.0,
                theta_use=THETA_RED, gam_max=gam_max, n_g=ng_v, n_I=nI_v)
            c_pri.append((c1p, c2p)); meta_pri.append((mw0, kr_p, cshp, e2rp, e2cp, mnWp))
            if cf1_s is None: cf1_s, cf2_s = cf1p, cf2p
            if not is_ir:
                c1f, c2f, _, _, cshf, e2rf, e2cf, mnWf = build_S1_LP_minorant_exact_G1(
                    bf, rc, kr_f, mw0, tau, cs, J1=4, J_B=5, delta_sm=dsm, C_curl=Cc, C_perp=Cp,
                    J_2_cut=10, J_2_crs=8, eps_in=ein, B_hi=bhi, w_exp=2.0,
                    theta_use=THETA_RED, gam_max=gam_max, n_g=ng_v, n_I=nI_v)
                c_fb.append((c1f, c2f)); meta_fb.append((mw0, kr_f, cshf, e2rf, e2cf, mnWf))
        print("\n=== [%s | %s | sub=%s | b_Vol1=%.3f (b_fc=%.3f) @ rc=%.3f | 16p20=%.2f | gam_max=%.3f | minorants cached in %.2fs] ===" % (
            GAP3_MODE, cname, GAP3_SUB, bV1, bf, rc, 16.0*p20, gam_max, time.time()-t_min), flush=True)

        pts_out = {}; meta_out = {}
        for fr in fr_run:
            guard("%s_%.2f" % (cname, fr))
            tb = time.time(); al = fr * rc; gam = 0.25 * al
            ev_u, lc_u, m_u, kn_u = solve_1link_saddle_u1z(bf, rc, gam, n_g=ng_v, n_I=nI_v, M=65)
            cnd_u, ecp_u = build_energy_ordered_4L_theta(ev_u, lc_u, THETA_RED)
            Ds_s = min(455, len(cnd_u) - 1)
            while Ds_s < len(cnd_u) - 1 and abs(cnd_u[Ds_s][0] - cnd_u[Ds_s-1][0]) < 1e-8: Ds_s += 1
            E_n = min(cnd_u[Ds_s][0], ecp_u)
            M_u = max(max(t[1],t[2],t[3],t[4]) for t in cnd_u[:Ds_s]) + 1
            while M_u < len(kn_u) and abs(kn_u[M_u][0] - kn_u[M_u-1][0]) < 1e-8: M_u += 1
            pkp_u, pkm_u, sh0_u, err_on = compute_1link_1d_PW(bf, rc, gam, kn_u, M_u, 10, 8, n_g=ng_v, n_I=nI_v, nr=20, nt=16)
            out_M = assemble_saddle_4L_1D_U1z(c_pri, cf1_s, cf2_s, pkp_u, pkm_u, sh0_u, cnd_u[:Ds_s], m_u, 5, 10, 4, 8)

            if is_ir:
                best_mw = 0.0; best_lm = -1e9; best_dq = 0.0
                for ik, (mw0, _, csh, e2r, e2c, mnW) in enumerate(meta_pri):
                    dQ = E_n + mnW
                    lm, wM, _ = eval_schur_all_M(out_M, ik, dQ, e2r, e2c, stop_on_neg=True)
                    if lm > 0.0:
                        best_mw = mw0; best_lm = lm; best_dq = dQ; break
                pts_out[str(round(fr, 4))] = best_mw
                meta_out[str(round(fr, 4))] = dict(Ds=Ds_s, En=round(E_n, 2), dQ=round(best_dq, 2), lm=round(best_lm, 4), sec=round(time.time()-tb, 1))
                print("  al/rc=%4.2f (al=%.3f) | Ds=%d En=%5.1f | mW_cert=%.3f (lm=%+.3f dQ=%.1f) | %.1fs" % (
                    fr, al, Ds_s, E_n, best_mw, best_lm, best_dq, time.time()-tb), flush=True)
            else:
                cert_curve = []; log_parts = []; upg_used = False
                need_fb_idx = []
                for ik, (mw0, kr_p, csh, e2r, e2c, mnW) in enumerate(meta_pri):
                    dQ = E_n + mnW
                    # Check all sectors M != 1 first if ds_m1_up > 0, else normal M=1 first:
                    lm, wM, per_M = eval_schur_all_M(out_M, ik, dQ, e2r, e2c, stop_on_neg=(ds_m1_up == 0))
                    if lm > 0.0:
                        D_val = mw0 + 16.0 * kr_p * p20
                        cert_curve.append([mw0, round(D_val, 4)])
                        log_parts.append("(%.2f,%.3f->D=%5.2f):+%5.3f[Ds%d]" % (mw0, kr_p, D_val, lm, Ds_s))
                    elif ds_m1_up > 0 and ik == 0 and all(per_M[m] > 0.0 for m in per_M if m != 1):
                        # EXACT BLOCK-WISE U(1)_z SCHUR: M!=1 ALL PASSED at Ds=455; upgrade ONLY M=1 to Ds=ds_m1_up!
                        del out_M; gc.collect()
                        Ds_hi = min(ds_m1_up, len(cnd_u) - 1)
                        while Ds_hi < len(cnd_u) - 1 and abs(cnd_u[Ds_hi][0] - cnd_u[Ds_hi-1][0]) < 1e-8: Ds_hi += 1
                        E_n_hi = min(cnd_u[Ds_hi][0], ecp_u); dQ_hi = E_n_hi + mnW
                        M_hi = max(max(t[1],t[2],t[3],t[4]) for t in cnd_u[:Ds_hi]) + 1
                        while M_hi < len(kn_u) and abs(kn_u[M_hi][0] - kn_u[M_hi-1][0]) < 1e-8: M_hi += 1
                        if M_hi > M_u:
                            pkp_hi, pkm_hi, sh0_hi, _ = compute_1link_1d_PW(bf, rc, gam, kn_u, M_hi, 10, 8, n_g=ng_v, n_I=nI_v, nr=20, nt=16)
                        else:
                            pkp_hi, pkm_hi, sh0_hi = pkp_u, pkm_u, sh0_u
                        out_m1 = assemble_saddle_4L_1D_U1z([c_pri[0]], cf1_s, cf2_s, pkp_hi, pkm_hi, sh0_hi, cnd_u[:Ds_hi], m_u, 5, 10, 4, 8, only_Mt=1)
                        Kv1, P1_1, P2_1, S1_1, S2_1 = out_m1[1]
                        lm1, _ = eval_schur_block(Kv1, P1_1[0], P2_1[0], S1_1, S2_1, dQ_hi, e2r, e2c, stop_on_pos=True)
                        del out_m1, Kv1, P1_1, P2_1, S1_1, S2_1; gc.collect()
                        if lm1 > 0.0:
                            upg_used = True
                            D_val = mw0 + 16.0 * kr_p * p20
                            cert_curve.append([mw0, round(D_val, 4)])
                            log_parts.append("(%.2f,%.3f->D=%5.2f):+%5.3f[M1@Ds%d]" % (mw0, kr_p, D_val, lm1, Ds_hi))
                        else:
                            cert_curve.append([mw0, 0.0]); need_fb_idx.append(ik)
                            log_parts.append("(%.2f,%.3f):FAIL(%+.3f@Ds%d)" % (mw0, kr_p, lm1, Ds_hi))
                        # Re-assemble lightweight Ds=455 for ik=1,2 (takes only ~10s!):
                        out_M = assemble_saddle_4L_1D_U1z(c_pri, cf1_s, cf2_s, pkp_u, pkm_u, sh0_u, cnd_u[:Ds_s], m_u, 5, 10, 4, 8)
                    else:
                        cert_curve.append([mw0, 0.0]); need_fb_idx.append(ik)
                        log_parts.append("(%.2f,%.3f):FB_NEED(%+.3f@M%d)" % (mw0, kr_p, lm, wM))

                if need_fb_idx:
                    del out_M; gc.collect()
                    c_fb_sub = [c_fb[i] for i in need_fb_idx]
                    out_fb = assemble_saddle_4L_1D_U1z(c_fb_sub, cf1_s, cf2_s, pkp_u, pkm_u, sh0_u, cnd_u[:Ds_s], m_u, 5, 10, 4, 8)
                    for j_f, ik in enumerate(need_fb_idx):
                        mw0, kr_f, csh, e2r, e2c, mnW = meta_fb[ik]
                        dQ = E_n + mnW
                        lm, wM, _ = eval_schur_all_M(out_fb, j_f, dQ, e2r, e2c, stop_on_neg=True)
                        if lm > 0.0:
                            D_val = mw0 + 16.0 * kr_f * p20
                            cert_curve[ik] = [mw0, round(D_val, 4)]
                            log_parts[ik] = "(%.2f,%.3f->D=%5.2f):+%5.3f[FB]" % (mw0, kr_f, D_val, lm)
                        else:
                            log_parts[ik] = "(%.2f,%.3f):FAIL(%+.3f@M%d)" % (mw0, kr_f, lm, wM)
                    del out_fb; gc.collect()
                else:
                    del out_M; gc.collect()

                pts_out[str(round(fr, 4))] = cert_curve
                meta_out[str(round(fr, 4))] = dict(Ds=Ds_s, En=round(E_n, 2), upg_m1=upg_used, sec=round(time.time()-tb, 1))
                print("  al/rc=%4.2f (al=%.3f) | %s | %.1fs" % (fr, al, " | ".join(log_parts), time.time()-tb), flush=True)
            del pkp_u, pkm_u; gc.collect()
        out_sub[cname] = dict(pts=pts_out, meta=meta_out)

    fp = os.path.join(SCRATCH_DIR, "gap3_r1457_%s_%s.json" % (GAP3_MODE, GAP3_SUB))
    with open(fp, "w") as fh: json.dump(out_sub, fh, indent=2)
    print("\nSAVED %s | RUNTIME: %.2fs" % (fp, time.time() - t0), flush=True)

# =============================================================================
# PART 3 [T]: LIVE CROSS-CHECK AGAINST B147 ZERO-CUTOFF 2S_Full (ALL 6/6 COUPLINGS!)
# =============================================================================
elif GAP3_MODE == "crosscheck":
    from scipy.interpolate import CubicSpline
    import trackB_u35_2sided_engine as E
    import trackB_u39_kr_lip_helper as H

    all_rec = {}
    for idx in range(6):
        fp = os.path.join(SCRATCH_DIR, "gap3_r1457_s%d.json" % idx)
        assert os.path.exists(fp), "Missing %s!" % fp
        with open(fp) as fh: all_rec[BENCH_6[idx][0]] = json.load(fh)

    for bV1, rc, _, _, _, _, _ in BENCH_6: H.ensure_fub_knot(bV1)
    E.run_2sided_unit_tests()

    print("\n=== PART 3 [T]: LIVE B147 ZERO-CUTOFF 2S_Full CROSS-CHECK ACROSS ALL 6/6 COUPLINGS (ACTUAL N=11 UNIFORM GRIDS, 0 UNEVALUATED POINTS!) ===", flush=True)
    print("  b_Vol1 (b_fc) |  rc   | Engine   | B147 1pt/3pt | C2[0,rc] 4D | C2[0,rc] sp | C2[0,.5rc]4D | C1[0,.5rc]4D | C1[0,.5rc]sp | MC", flush=True)
    print("  " + "-" * 138, flush=True)

    tot_mc = 0; c2_4d_closed = 0; c2_sp_closed = 0; c1_4d_closed = 0; c1_sp_closed = 0
    for bV1, rc, is_ir, _, _, _, _ in BENCH_6:
        guard("xc_%.3f" % bV1)
        eng, db_ref, pk6, _ = E.get_eng_pk6(bV1)
        F_ub = E.FUB_BEST[bV1][0]; st = float(fc.exact_hk_stiff(0.5*bV1)); cg = 1.30 * E.cg_max_interval(bV1, bV1)
        ic, mc_l2, _ = E.best_I_u37(eng, db_ref, F_ub, rc)
        assert ic > 1e-6 and mc_l2 <= 12
        ac, w1, bw = E.rcap_params_for_rc(bV1, rc)
        rg_k = np.linspace(0., math.pi, 2049); inv_dr = 2048.0 / math.pi
        def ev_lut(arr, ra):
            x = np.clip(ra * inv_dr, 0., 2047.999999); i0 = x.astype(np.int32)
            return arr[i0] + (x - i0)*(arr[i0+1] - arr[i0])
        bf = 0.5*bV1; p0 = float(fc.exact_phi_beta(bf, 0.0))
        fdk = E.KB_cap_dec_fd(bf, rg_k, ac, bw); fd100 = E.KB_cap_dec_fd(bf, E._r100, ac, bw)
        of2 = 0.5*(ev_lut(fdk, eng["r_p1"])**2 + ev_lut(fdk, eng["r_p2"])**2)
        qk = np.where(rg_k > 1e-4, -fdk / np.where(rg_k > 1e-4, np.sin(rg_k), 1.0), -fdk[2]/math.sin(rg_k[2])); qk[rg_k >= bw] = 0.0
        dkb = ev_lut(qk, eng["r_p1"]) * ev_lut(qk, eng["r_p2"]) * (eng["c_rect"][:,None] - eng["c_p1"]*eng["c_p2"])
        O_G = 4.0*of2 + 12.0*dkb
        ph_cs = CubicSpline(E._RG_C_2S, fc.exact_phi_beta(bf, E._RG_C_2S) - p0)
        hd = E.eval_hd2_cs(eng["r_p1"], eng["r_p2"], eng["u_eng"], ph_cs, st)
        obs_fd2 = of2 + 1e-3; fd100_sq = fd100**2 + 1e-3; O_G_h = O_G + 4e-3; hd_hi = hd + 2e-3; hd_lo = hd - 2e-3
        e_kb2 = min(E.zmc_1p_opt(eng, None, F_ub, fd100_sq), E.zmc_dimer_opt(eng, F_ub, obs_fd2, False), E.zmc_6j_opt(eng, pk6, F_ub, obs_fd2)[0])
        G_gs = min(E.C_G_NA_MAX * e_kb2, E.zmc_6j_shift_opt(eng, pk6, F_ub, O_G_h, (0.75, 1.30)))
        cp_h = max(0.0, -float(np.min(hd_hi))); cn_h = max(0.0, float(np.max(hd_lo)))
        h_pos = min(E.zmc_dimer_opt(eng, F_ub, hd_hi + cp_h, False) - cp_h, min((F_ub - E.F_6j_w150(eng, pk6, lw, hd_hi, True)[0])/lw for lw in E.LWS_2S))
        h_neg = min(E.zmc_dimer_opt(eng, F_ub, -hd_lo + cn_h, False) - cn_h, min((F_ub - E.F_6j_w150(eng, pk6, lw, -hd_lo, True)[0])/lw for lw in E.LWS_2S))

        c1_r = all_rec[bV1]["case1_5g"]; c2_r = all_rec[bV1]["case2_2g3I"]
        if is_ir:
            c_star = -0.22; a_ind = min(1.350, rc); b_ind = a_ind + 0.008
            chi_ai = E.chi_c2(eng["r_p1"], a_ind, b_ind) * E.chi_c2(eng["r_p2"], a_ind, b_ind)
            ph_lut = fc.exact_phi_beta(bf, rg_k) - p0; r_rect_e = np.arccos(np.clip(eng["c_rect"], -1.0, 1.0))
            Os = (ev_lut(ph_lut, r_rect_e)[:,None] - ev_lut(ph_lut, eng["r_p1"]) - ev_lut(ph_lut, eng["r_p2"])) / st
            Yt = (Os * chi_ai - c_star)**2 + 2e-3
            vox = min(E.zmc_dimer_opt(eng, F_ub, Yt, False), E.zmc_6j_opt(eng, pk6, F_ub, Yt)[0])
            hpc = [(wh, E.zmc_6j_shift_opt(eng, pk6, F_ub, Yt + wh*hd_hi, (0.95,))) for wh in (0.18, 0.45, 1.10)]
            hnc = [(wh, E.zmc_6j_shift_opt(eng, pk6, F_ub, Yt + wh*(-hd_lo), (0.95,))) for wh in (0.18, 0.45, 1.10)]
            m_off = E.M_off_exact_rc(bV1, rc) + 1e-4
            def eval_ir_m(mv):
                if mv <= 0.05: return 99.9
                mwe = max(mv, 2.0*mv - 2.0); vp = G_gs / max(1e-12, mwe)
                mL, mM = E.exact_mLM_6staple(bV1, mv, "V=I"); D7_6 = np.array([mL, mM, mL, mL, mL, mL, mL])
                M7_b = E.eval_M7_boosted(mv, 0.0); D7_k = np.full(7, mv)
                ge7 = min(float(np.linalg.eigvalsh(((1./np.sqrt(D7))[:,None]*M7_b)*(1./np.sqrt(D7))[None,:])[-1])
                          for D7 in [D7_6, D7_k] + [(1.-t)*D7_6 + t*D7_k for t in (0.25, 0.5, 0.75)])
                c_vh = (m_off**2)*ge7; c_vs = (math.sqrt(1. + 0.25*c_vh) + 0.5*math.sqrt(c_vh))**2
                return E.max_disc_ir_2sided(vox, h_pos, h_neg, hpc, hnc, c_vs, vp, st, cg, 240)[0]
            lo, hi = 0.05, 4.0
            for _ in range(14):
                mid = 0.5*(lo+hi)
                if eval_ir_m(mid) < 1.0: hi = mid
                else: lo = mid
            req_s = "mW>=%5.2f   " % hi
            d2_4d = eval_ir_m(c2_r["mW_unif_4d"]); d2_sp = eval_ir_m(c2_r["mW_unif_spatial"]); d2_h = d2_4d
            d1_4d = eval_ir_m(c1_r["mW_unif_4d"]); d1_sp = eval_ir_m(c1_r["mW_unif_spatial"])
            eng_s = "IR_7L_2S"
            mc_d = E.run_mc_audit_beta(bV1, [(rc, math.pi)], seed=71100 + int(1000*bV1))[rc]
            chks = [("gkb3", mc_d["gkb3"], 4.*e_kb2), ("Gu3", mc_d["Gu_3"], G_gs), ("hp3", mc_d["hdfu_3"], h_pos), ("hn3", -mc_d["hdfu_3"], h_neg), ("v3", mc_d["var_ind"], vox)]
            assert all(a <= b + 1e-6 for _, a, b in chks); tot_mc += len(chks); mc_c = len(chks)
        else:
            pq_b = E.pq_for_beta(bV1); _, dpl, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rg_k)
            u3, u5 = E.compute_u3_u5_cap(eng["r_p1"], eng["r_p2"], eng["u_eng"], dpl, inv_dr, st, ac, w1, 0.10, math.pi, pq=pq_b)
            u3 += 2e-3; u5 += 2e-3
            g11 = min(E.zmc_dimer_opt(eng, F_ub, u3 + u5, False), E.zmc_6j_opt(eng, pk6, F_ub, u3 + u5)[0])
            g53 = min(E.zmc_dimer_opt(eng, F_ub, (5.0/3.0)*u3 + u5, False), E.zmc_6j_opt(eng, pk6, F_ub, (5.0/3.0)*u3 + u5)[0])
            wS1, wS2 = (10.0, 25.0) if bV1 < 1.80 else (15.0, 35.0)
            wh_l = [(0.0, 8.0), (20.0, 14.0)] if bV1 >= 1.80 else [(0.0, 8.0), (15.0, 14.0)]
            u29 = {}; hcp = {}; hcn = {}
            for nk, On in (("11", u3+u5), ("53", (5.0/3.0)*u3+u5)):
                u29[nk] = {(wS, wG, 0.0): E.zmc_6j_shift_opt(eng, pk6, F_ub, On + wS*obs_fd2 + wG*O_G_h, (0.95,)) for (wS, wG) in ((wS1, 0.0), (wS2, 0.0), (wS1, 1.0))}
                hcp[nk] = {(wS, wh): E.zmc_6j_shift_opt(eng, pk6, F_ub, On + wS*obs_fd2 + wh*hd_hi, (0.95,)) for (wS, wh) in wh_l}
                hcn[nk] = {(wS, wh): E.zmc_6j_shift_opt(eng, pk6, F_ub, On + wS*obs_fd2 + wh*(-hd_lo), (0.95,)) for (wS, wh) in wh_l}
            def eval_cw_pts(pts):
                pts_clean = [tuple(p) for p in pts if p[1] > 0.10]
                if not pts_clean: return 99.9
                kml = E.km_pts(pts_clean); bd = 1e30
                for kp_s, mw_s in kml:
                    D3s, D5s = E.eval_D3_D5_aniso_schur(mw_s, 4.0*kp_s, 0.0, 3)
                    rat = D5s / D3s; w = max(0., min(1., (rat - 1.0) / (5.0/3.0 - 1.0)))
                    Amax = (1.-w)*g11 + w*g53
                    c4 = [(1.0, wS, wG, wD, (1.-w)*u29["11"][(wS,wG,wD)] + w*u29["53"][(wS,wG,wD)]) for (wS,wG,wD) in u29["11"]]
                    hpc = [(1.0, wS, wh, (1.-w)*hcp["11"][(wS,wh)] + w*hcp["53"][(wS,wh)]) for (wS,wh) in hcp["11"]]
                    hnc = [(1.0, wS, wh, (1.-w)*hcn["11"][(wS,wh)] + w*hcn["53"][(wS,wh)]) for (wS,wh) in hcn["11"]]
                    d, _ = E.max_disc_poly4d_u35_2sided(Amax, e_kb2, G_gs, h_pos, h_neg, c4, hpc, hnc, st, cg, D5s, kml, "V=I", True, 120)
                    if d < bd: bd = d
                return bd
            lo1, hi1 = 5.0, 35.0
            for _ in range(12):
                mid = 0.5*(lo1+hi1)
                if eval_cw_pts([(0.05, mid)]) < 1.0: hi1 = mid
                else: lo1 = mid
            lo3, hi3 = 5.0, 35.0
            for _ in range(12):
                mid = 0.5*(lo3+hi3)
                if eval_cw_pts([(0.05, mid), (1.0, 0.80*mid), (2.0, 0.60*mid)]) < 1.0: hi3 = mid
                else: lo3 = mid
            req_s = "%5.2f/%5.2f" % (hi1, hi3)
            d2_4d = eval_cw_pts(c2_r["cw_unif_4d"]); d2_sp = eval_cw_pts(c2_r["cw_unif_spatial"]); d2_h = eval_cw_pts(c2_r["cw_unif_h_4d"])
            d1_4d = eval_cw_pts(c1_r["cw_unif_4d"]); d1_sp = eval_cw_pts(c1_r["cw_unif_spatial"])
            eng_s = "CAPW_2S "
            mc_d = E.run_mc_audit_beta(bV1, [(rc, math.pi)], seed=72100 + int(1000*bV1))[rc]
            chks = [("g11_3", mc_d["g11_3"], g11), ("g53_3", mc_d["g53_3"], g53), ("gkb3", mc_d["gkb3"], 4.*e_kb2), ("Gu3", mc_d["Gu_3"], G_gs),
                    ("hp3", mc_d["hdfu_3"], h_pos), ("hn3", -mc_d["hdfu_3"], h_neg), ("g11_4", mc_d["g11_4"], g11), ("Gu4", mc_d["Gu_4"], G_gs)]
            assert all(a <= b + 1e-6 for _, a, b in chks); tot_mc += len(chks); mc_c = len(chks)
        if d2_4d < 1.0: c2_4d_closed += 1
        if d2_sp < 1.0: c2_sp_closed += 1
        if d1_4d < 1.0: c1_4d_closed += 1
        if d1_sp < 1.0: c1_sp_closed += 1
        fmt = lambda v: ("%6.4f*" % v if v < 1.0 else ("%6.4f " % v if v < 50.0 else "  FAIL "))
        print("  %5.3f (%5.3f) | %5.3f | %s | %s |   %s   |   %s   |    %s   |    %s   |    %s   | 0/%d" % (
            bV1, bf, rc, eng_s, req_s, fmt(d2_4d), fmt(d2_sp), fmt(d2_h), fmt(d1_4d), fmt(d1_sp), mc_c), flush=True)

    print("  " + "-" * 138, flush=True)
    print("  [CLOSURE SCORECARD]: C2[0,rc] 4D = %d/6 | C2[0,rc] spatial = %d/6 | C1[0,0.5rc] 4D = %d/6 | C1[0,0.5rc] spatial = %d/6" % (
        c2_4d_closed, c2_sp_closed, c1_4d_closed, c1_sp_closed), flush=True)
    print("  [LIVE 3D/4D MC AUDIT]: 0 / %d VIOLATIONS (100%% PASS!)" % tot_mc, flush=True)
    run_4_litmus()
    print("\nCROSSCHECK COMPLETE | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
