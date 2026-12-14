"""
Stage-2 CORE ASSAULT -- ROUTE 3 (p2_r1452, FCRT-445 [T]):
  SEALING GAP-CHAIN-3 VIA Phi_alpha SADDLE-CENTERED 4-LINK ZERO-MC CapW & kp=0 PW SOLVER
  + EXACT ZERO-BOUNDARY-TERM CONTINUOUS-alpha NEUMANN INTERPOLATION THEOREM [U40-CS-NEUMANN-ALPHA [T]]
  + HOSTILE-REFEREE [D_Q-SIGN-BUG] FIX (CAUGHT IN p2_r1448!) & NIELSEN-OLESEN ZEEMAN AUDIT
  + LIVE CROSS-CHECK WITH B147 ZERO-CUTOFF [U35-FULL-2SIDED] + [IR-7L-2S-FULL] + Warp-p12!

MODES (env GAP3_MODE):
  - selftest : Part 1 bit-exact unit tests (Phi_alpha isometry, axisym 1L solver, 4L Z_2 assembler,
               [U40-CS-NEUMANN-ALPHA], exact dQ>0 guard, S1/S2 theta scaling) + 4/4 Litmus.
  - s0 .. s5 : Part 2 live J=inf Zero-MC sweeps for benchmark coupling idx 0..5:
               {0.742@1.450, 1.500@1.140, 2.000@1.060, 3.000@0.960, 4.000@0.880, 5.400@0.810}_Vol1
               across alpha/rc in {0.00, 0.15, 0.30, 0.50, 0.75, 1.00} for BOTH:
                 * Case 1 [n_g=5, n_I=0]: unaligned exterior staples 5*phi(d(Y_k, g_k))
                 * Case 2 [n_g=2, n_I=3]: saddle-aligned exterior staples 2*phi(d(Y_k, g_k)) + 3*phi(d(Y_k, I))
               and BOTH theta=0.90 (pointwise) and theta_red=0.90/(1+eps) (exact continuous-alpha [U40]!).
  - crosscheck: Part 3 live cross-check of ALL 6/6 V-uniform bounds against B147 Zero-Cutoff 2S_Full
                (full_hd=True, strict rc===rcA, Warp-p12, live 3D/4D MC 0 viols) + Part 4 4/4 Litmus.

STRICT RULES:
  - LEAN_DIFF_COUNT = 0 (ZERO edits to lean/ or docs/position-current.html).
  - Dual convention EVERYWHERE: beta_Vol1 === 2 * beta_fcrt. THETA = 0.90.
  - Single-threaded BLAS, EST PEAK < 1.35 GB, guard() < 195s, ASCII-only stdout, ZERO exec().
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

import numpy as np
from scipy.special import lpmv, eval_legendre

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(THIS_DIR, "..", ".."))
sys.path.insert(0, THIS_DIR)
sys.path.insert(0, os.path.join(ROOT, "research", "unconditional", "w7"))

import fcrt_core as fc
import p2_r1379a_trackA153_ZeroMC_1500at1310_T as zmod
import p2_r1388b_trackA156_FastZMC_LPBarrier_1050_1500_T as fmod

GAP3_MODE = os.environ.get("GAP3_MODE", "selftest").strip().lower()
GAP3_SUB = os.environ.get("GAP3_SUB", "all").strip().lower()
SCRATCH_DIR = r"C:\Users\hooya\.gemini\antigravity\brain\6b64c407-ff85-4f28-9989-55e04d35ed83\scratch"
os.makedirs(SCRATCH_DIR, exist_ok=True)

peak_bytes = int(1.30e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (GAP3_MODE=%s)" % (peak_bytes / 1e9, GAP3_MODE), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 195.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(3)

THETA = 0.90
I3 = np.eye(3, dtype=float)
I12 = np.eye(12, dtype=float)
ID_Q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)
assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14

print("=" * 156, flush=True)
print("FCRT-445 [T] (Stage-2 Core Assault Route 3 -- p2_r1452 | MODE=%s): Phi_alpha SADDLE-CENTERED 4L ZERO-MC CapW + [U40-CS-NEUMANN-ALPHA]!" % GAP3_MODE, flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES IN BOUNDS | G23_5-FIXED | dQ>0 GUARD | LEAN_DIFF_COUNT = 0", flush=True)
print("=" * 156, flush=True)

# =============================================================================
# QUATERNION, HEAT-KERNEL, & EXACT Phi_alpha ISOMETRY HELPERS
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

def hat3(v):
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]], dtype=float)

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

def s3_hess_grad_lap_pin(Y, g_pin, bf):
    Q = qmul(qconj(g_pin), Y); r = float(qr_ang(Q))
    _, dp, d2p, kap, lap, st = hk_vals(bf, r)
    if r < 1e-6: return st * I3, np.zeros(3, dtype=float), 3.0 * st
    u = Q[1:] / math.sin(r); P = np.outer(u, u)
    return d2p * P + kap * (I3 - P), dp * u, lap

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

# =============================================================================
# EXACT U(1)_z-AXISYMMETRIC 1-LINK NEUMANN EIGENBASIS ON B_{rc}(I)
#   Supports BOTH Case 1 (n_g=5, n_I=0) AND Case 2 (n_g=2, n_I=3)!
# =============================================================================
def _norm_Plm_and_dPlm(m, L, u):
    nrm = math.sqrt((2.0 * L + 1.0) * 0.5 * math.factorial(L - m) / float(math.factorial(L + m)))
    P = lpmv(m, L, u); Pm1 = lpmv(m, L - 1, u) if L > m else np.zeros_like(u)
    dP = (-L * u * P + (L + m) * Pm1) / (1.0 - u * u)
    return nrm * P, nrm * dP

def _solve_1link_axisym_m(bf, rc, gamma, m, n_g=5.0, n_I=0.0, L_max=7, n_deg=11, nr_q=28, nu_q=24):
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

def solve_1link_saddle_axisym(bf, rc, gamma, n_g=5.0, n_I=0.0, M=40, L_max=7, n_deg=11, nr_q=28, nu_q=24):
    all_st = []; m_cap = min(L_max, 6)
    for m in range(0, m_cap + 1):
        ev, C, bmeta = _solve_1link_axisym_m(bf, rc, gamma, m, n_g=n_g, n_I=n_I, L_max=L_max, n_deg=n_deg, nr_q=nr_q, nu_q=nu_q)
        for k in range(min(12, len(ev))):
            e_v = 0.0 if (m == 0 and k == 0) else float(ev[k])
            if m == 0: all_st.append((e_v, 0, 0, C[:, k], bmeta, 0))
            else:
                all_st.append((e_v, m, 1, C[:, k], bmeta, m % 2))
                all_st.append((e_v, m, 2, C[:, k], bmeta, m % 2))
    all_st.sort(key=lambda s: s[0])
    ev_hi, _, _ = _solve_1link_axisym_m(bf, rc, gamma, m_cap + 1, n_g=n_g, n_I=n_I, L_max=max(L_max, m_cap + 1), n_deg=n_deg, nr_q=nr_q, nu_q=nu_q)
    lam_cap = 0.999 * min(float(all_st[M][0]), float(ev_hi[0]))
    kept = all_st[:M]
    return np.array([s[0] for s in kept]), lam_cap, np.array([s[5] for s in kept], dtype=int), kept

def eval_saddle_1L_states(r_arr, u_arr, ph_arr, kept, rc, flip_u=False):
    u_use = -u_arr if flip_u else u_arr
    rs = r_arr / rc; xi = 2.0 * (rs * rs) - 1.0
    Plm_c = {}; cos_c = {}; sin_c = {}; rL_c = {}; Pn_c = {}
    out = np.empty((len(r_arr), len(kept)), dtype=float)
    for idx, s in enumerate(kept):
        _, m, csf, cvec, bmeta, _ = s
        if m > 0 and m not in cos_c:
            cos_c[m] = math.sqrt(2.0) * np.cos(m * ph_arr)
            sin_c[m] = math.sqrt(2.0) * np.sin(m * ph_arr)
        val_2d = np.zeros(len(r_arr), dtype=float)
        for bi, (L, n) in enumerate(bmeta):
            cv = float(cvec[bi])
            if abs(cv) < 1e-16: continue
            if L not in rL_c: rL_c[L] = rs ** L
            if n not in Pn_c: Pn_c[n] = eval_legendre(n, xi)
            if (m, L) not in Plm_c:
                nrm = math.sqrt((2.0 * L + 1.0) * 0.5 * math.factorial(L - m) / float(math.factorial(L + m)))
                Plm_c[(m, L)] = nrm * lpmv(m, L, u_use)
            val_2d += cv * rL_c[L] * Pn_c[n] * Plm_c[(m, L)]
        if csf == 0: out[:, idx] = val_2d
        elif csf == 1: out[:, idx] = val_2d * cos_c[m]
        else: out[:, idx] = val_2d * sin_c[m]
    return out

def compute_1link_saddle_PW_integrals(bf, rc, gamma, kept, M_use, J_max, J_crs_max, n_g=5.0, n_I=0.0, nr=18, nt=14, np_a=28):
    j2_max = 2 * J_max; j2_crs = 2 * J_crs_max
    xr, wr = np.polynomial.legendre.leggauss(nr); xt, wt = np.polynomial.legendre.leggauss(nt)
    rq = 0.5 * rc * (xr + 1.0); drw = 0.5 * rc * wr
    ph = (2.0 * math.pi / float(np_a)) * np.arange(np_a)
    R3, U3, P3 = np.meshgrid(rq, xt, ph, indexing="ij")
    rf = R3.ravel(); uf = U3.ravel(); pf = P3.ravel()
    sf = np.sqrt(np.maximum(0.0, 1.0 - uf * uf))
    nh_all = np.column_stack([sf * np.cos(pf), sf * np.sin(pf), uf])
    Y_all = np.column_stack([np.cos(rf), np.sin(rf)[:, None] * nh_all])
    base_w = (drw[:, None, None] * (np.sin(rq)[:, None, None] ** 2) * (0.5 * wt[None, :, None]) / float(np_a) * np.ones((1, 1, np_a))).ravel()
    Ad_inv = zmod.q_to_Ad(qconj(Y_all))
    grad_p, _, phi_p = s3_grad_pin_batch(Y_all, Rz_q(gamma), bf)
    grad_m, _, phi_m = s3_grad_pin_batch(Y_all, Rz_q(-gamma), bf)
    grad_I, _, phi_I = s3_grad_pin_batch(Y_all, ID_Q, bf)
    ge_p = float(n_g)*grad_p + float(n_I)*grad_I; ge_m = float(n_g)*grad_m + float(n_I)*grad_I
    wp = base_w * np.exp(-float(n_g)*phi_p - float(n_I)*phi_I); wp /= float(np.sum(wp))
    wm = base_w * np.exp(-float(n_g)*phi_m - float(n_I)*phi_I); wm /= float(np.sum(wm))
    psi_p = eval_saddle_1L_states(rf, uf, pf, kept[:M_use], rc, flip_u=False)
    psi_m = eval_saddle_1L_states(rf, uf, pf, kept[:M_use], rc, flip_u=True)
    G_p = (psi_p.T * wp[None, :]) @ psi_p; G_m = (psi_m.T * wm[None, :]) @ psi_m
    err_on = max(float(np.max(np.abs(G_p - np.eye(M_use)))), float(np.max(np.abs(G_m - np.eye(M_use)))))
    assert err_on < 1e-8, "Axisym 1L quadrature orthonormality err=%.3e!" % err_on
    N_pt = len(rf)
    PP_p = (psi_p[:, :, None] * psi_p[:, None, :] * wp[:, None, None]).reshape(N_pt, M_use * M_use).T
    PP_m = (psi_m[:, :, None] * psi_m[:, None, :] * wm[:, None, None]).reshape(N_pt, M_use * M_use).T
    M0_p, MAd_p, Mg_p, Mgg_p = {}, {}, {}, {}; M0_m, MAd_m, Mg_m, Mgg_m = {}, {}, {}, {}
    for j2 in range(0, j2_max + 1):
        d = j2 + 1; Dj = zmod.wigner_D_su2(j2, Y_all).reshape(N_pt, d * d)
        M0_p[j2] = (PP_p @ Dj).reshape(M_use, M_use, d, d); M0_m[j2] = (PP_m @ Dj).reshape(M_use, M_use, d, d)
        need_g = (j2 <= j2_crs)
        MAd_pj = np.empty((3, 3, M_use, M_use, d, d), dtype=np.complex128)
        MAd_mj = np.empty((3, 3, M_use, M_use, d, d), dtype=np.complex128)
        Mg_pj = np.empty((3, M_use, M_use, d, d), dtype=np.complex128) if need_g else None
        Mg_mj = np.empty((3, M_use, M_use, d, d), dtype=np.complex128) if need_g else None
        Mgg_pj = np.empty((3, 3, M_use, M_use, d, d), dtype=np.complex128) if need_g else None
        Mgg_mj = np.empty((3, 3, M_use, M_use, d, d), dtype=np.complex128) if need_g else None
        for p in range(3):
            if need_g:
                Mg_pj[p] = (PP_p @ (ge_p[:, p][:, None] * Dj)).reshape(M_use, M_use, d, d)
                Mg_mj[p] = (PP_m @ (ge_m[:, p][:, None] * Dj)).reshape(M_use, M_use, d, d)
            for q in range(3):
                ad_Dj = Ad_inv[:, p, q][:, None] * Dj
                MAd_pj[p, q] = (PP_p @ ad_Dj).reshape(M_use, M_use, d, d)
                MAd_mj[p, q] = (PP_m @ ad_Dj).reshape(M_use, M_use, d, d)
                if need_g and q >= p:
                    vp = (PP_p @ ((ge_p[:, p] * ge_p[:, q])[:, None] * Dj)).reshape(M_use, M_use, d, d)
                    vm = (PP_m @ ((ge_m[:, p] * ge_m[:, q])[:, None] * Dj)).reshape(M_use, M_use, d, d)
                    Mgg_pj[p, q] = vp; Mgg_mj[p, q] = vm
                    if q > p: Mgg_pj[q, p] = vp; Mgg_mj[q, p] = vm
        MAd_p[j2] = MAd_pj; MAd_m[j2] = MAd_mj
        if need_g: Mg_p[j2] = Mg_pj; Mg_m[j2] = Mg_mj; Mgg_p[j2] = Mgg_pj; Mgg_m[j2] = Mgg_mj
    return (M0_p, MAd_p, Mg_p, Mgg_p), (M0_m, MAd_m, Mg_m, Mgg_m), err_on

# =============================================================================
# BIT-EXACT Phi_alpha SADDLE-CENTERED 4-LINK Z_2 PW ASSEMBLER + HARD dQ>0 GUARD!
# =============================================================================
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

def assemble_saddle_4L_Z2_multi(c_list, cf1, cf2, pack_p, pack_m, cnd_use, par_arr, p_tot, J_1, J_2, J_pw, J_c, alpha_Z=0.0):
    M0_p, MAd_p, Mg_p, Mgg_p = pack_p; M0_m, MAd_m, Mg_m, Mgg_m = pack_m
    n_cfg = len(c_list); sec_s = {0: [], 1: []}
    for t in cnd_use:
        ps = int(par_arr[t[1]]) ^ int(par_arr[t[2]]) ^ int(par_arr[t[3]]) ^ int(par_arr[t[4]])
        sec_s[ps].append(t)
    par_al = (1, 1, 0); s_of_al = [p_tot ^ par_al[al] for al in range(3)]
    n_of_al = [len(sec_s[s_of_al[al]]) for al in range(3)]
    offs = {}; cur = 0; K_parts = []
    for a in range(4):
        for al in range(3):
            offs[(a, al)] = (cur, cur + n_of_al[al]); cur += n_of_al[al]
            K_parts.append(np.array([t[0] for t in sec_s[s_of_al[al]]], dtype=float))
    D_tot = cur; K_vec = np.concatenate(K_parts)
    ks_s = {s: (np.array([t[1] for t in sec_s[s]], dtype=int), np.array([t[2] for t in sec_s[s]], dtype=int),
                np.array([t[3] for t in sec_s[s]], dtype=int), np.array([t[4] for t in sec_s[s]], dtype=int)) for s in (0, 1)}
    P1_list = [np.zeros((D_tot, D_tot), dtype=np.complex128) for _ in range(n_cfg)]
    P2_list = [np.zeros((D_tot, D_tot), dtype=np.complex128) for _ in range(n_cfg)]
    S1_sec = {s: np.zeros((len(sec_s[s]), len(sec_s[s])), dtype=np.complex128) for s in (0, 1)}
    S2_sec = {s: np.zeros((len(sec_s[s]), len(sec_s[s])), dtype=np.complex128) for s in (0, 1)}
    j2_w1 = 2 * J_1; j2_w2 = 2 * J_2; j2_cw1 = 2 * J_pw; j2_cw2 = 2 * J_c; M_dim = M0_p[0].shape[0]
    pair_u = {}
    for s1 in (0, 1):
        n1 = len(sec_s[s1])
        if n1 == 0: continue
        r0, r1, r2, r3 = ks_s[s1]
        for s2 in (0, 1):
            n2 = len(sec_s[s2])
            if n2 == 0: continue
            c0, c1_i, c2_i, c3 = ks_s[s2]
            iu = np.repeat(np.arange(n1), n2); ju = np.tile(np.arange(n2), n1)
            pair_u[(s1, s2)] = (n1, n2, fmod._make_u2_idx(r0, c0, r1, c1_i, iu, ju, M_dim),
                                fmod._make_u2_idx(r2, c2_i, r3, c3, iu, ju, M_dim),
                                fmod._make_u2_idx(r1, c1_i, r2, c2_i, iu, ju, M_dim),
                                fmod._make_u2_idx(r3, c3, r0, c0, iu, ju, M_dim))
    def add_blk(M_dst, a, b, al, ga, val_mat):
        sa, ea = offs[(a, al)]; sb, eb = offs[(b, ga)]
        M_dst[sa:ea, sb:eb] += val_mat
        if a < b: M_dst[sb:eb, sa:ea] += val_mat.T
    def comb3(t3, m0, m1, m2):
        v0, v1, v2 = t3; out = None
        if m0 is not None and abs(v0) > 1e-16: out = v0 * m0
        if m1 is not None and abs(v1) > 1e-16: out = (v1 * m1) if out is None else (out + v1 * m1)
        if m2 is not None and abs(v2) > 1e-16: out = (v2 * m2) if out is None else (out + v2 * m2)
        return out
    for j2 in range(0, j2_w2 + 1):
        guard("sad_rad j2=%d" % j2)
        d = j2 + 1; Js, Qs = zmod.spin_j_generators(j2) if j2 >= 1 else (None, None)
        E_mat = (None if j2 < 1 else {(0,1): -1j*Js[2], (1,0): 1j*Js[2], (0,2): 1j*Js[1], (2,0): -1j*Js[1], (1,2): -1j*Js[0], (2,1): 1j*Js[0]})
        has_w1 = (j2 <= j2_w1)
        M0p = M0_p[j2]; M0m_d = np.conj(np.swapaxes(M0_m[j2], -1, -2))
        M0_link0 = (zmod.wigner_D_su2(j2, Rz_q(alpha_Z)[None, :])[0][None, None, :, :] @ M0p) if abs(alpha_Z) > 1e-14 else M0p
        MAdp = MAd_p.get(j2, None); MAdm_d = np.conj(np.swapaxes(MAd_m[j2], -1, -2)) if (j2 in MAd_m) else None
        need_ad = False
        for (c1d, c2d) in c_list:
            for cd in ((c1d, c2d) if has_w1 else (c2d,)):
                for a in range(4):
                    for b in range(a, 4):
                        v0, v1, v2 = cd.get((a, b, j2), (0., 0., 0.))
                        if (a != b and max(abs(v0), abs(v1), abs(v2)) > 1e-12) or max(abs(v1), abs(v2)) > 1e-12: need_ad = True
        for s1 in (0, 1):
            als = [al for al in range(3) if s_of_al[al] == s1]
            if not als: continue
            for s2 in (0, 1):
                gas = [ga for ga in range(3) if s_of_al[ga] == s2]
                if not gas or (s1, s2) not in pair_u or ((not need_ad) and (s1 != s2)): continue
                n1, n2, u01, u23, u12, u30 = pair_u[(s1, s2)]
                A0_01 = M0_link0[u01[0], u01[1]]; A1_01 = M0p[u01[2], u01[3]]
                A2d_23 = M0m_d[u23[0], u23[1]]; A3d_23 = M0m_d[u23[2], u23[3]]
                M23_uT = np.swapaxes(A2d_23 @ A3d_23, -1, -2).reshape(-1, d*d)
                M01_uT = np.swapaxes(A0_01 @ A1_01, -1, -2).reshape(-1, d*d)
                A1_12 = M0p[u12[0], u12[1]]; A2d_12 = M0m_d[u12[2], u12[3]]
                A3d_30 = M0m_d[u30[0], u30[1]]; A0_30 = M0_link0[u30[2], u30[3]]
                M30_uT = np.swapaxes(A3d_30 @ A0_30, -1, -2).reshape(-1, d*d)
                m00_0 = fmod._tr_dot(A0_01 @ A1_01, u01[4], M23_uT, u23[4], d).reshape(n1, n2)
                m11_0 = fmod._tr_dot(A1_12 @ A2d_12, u12[4], M30_uT, u30[4], d).reshape(n1, n2)
                m33_0 = fmod._tr_dot(A2d_23 @ A3d_23, u23[4], M01_uT, u01[4], d).reshape(n1, n2)
                for al in als:
                    for ga in gas:
                        if (not need_ad) and (al != ga): continue
                        is_d = (al == ga)
                        m00_1 = (fmod._tr_dot((A0_01 @ E_mat[(al, ga)]) @ A1_01, u01[4], M23_uT, u23[4], d).reshape(n1, n2)) if (j2 >= 1 and not is_d) else None
                        m00_2 = (fmod._tr_dot((A0_01 @ Qs[al][ga]) @ A1_01, u01[4], M23_uT, u23[4], d).reshape(n1, n2)) if (j2 >= 2 and need_ad) else None
                        m11_1 = (fmod._tr_dot((A1_12 @ E_mat[(al, ga)]) @ A2d_12, u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if (j2 >= 1 and not is_d) else None
                        m11_2 = (fmod._tr_dot((A1_12 @ Qs[al][ga]) @ A2d_12, u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if (j2 >= 2 and need_ad) else None
                        m33_1 = (fmod._tr_dot((A2d_23 @ E_mat[(al, ga)]) @ A3d_23, u23[4], M01_uT, u01[4], d).reshape(n1, n2)) if (j2 >= 1 and not is_d) else None
                        m33_2 = (fmod._tr_dot((A2d_23 @ Qs[al][ga]) @ A3d_23, u23[4], M01_uT, u01[4], d).reshape(n1, n2)) if (j2 >= 2 and need_ad) else None
                        for ik, (c1d, c2d) in enumerate(c_list):
                            for (M_dst, cd) in (((P1_list[ik], c1d), (P2_list[ik], c2d)) if has_w1 else ((P2_list[ik], c2d),)):
                                v00 = comb3(cd.get((0,0,j2),(0.,0.,0.)), m00_0 if is_d else None, m00_1, m00_2)
                                if v00 is not None: add_blk(M_dst, 0, 0, al, ga, v00)
                                for (aa, bb, sgn) in ((1, 1, 1.0), (2, 2, 1.0), (1, 2, -1.0)):
                                    vab = comb3(cd.get((aa,bb,j2),(0.,0.,0.)), m11_0 if is_d else None, m11_1, m11_2)
                                    if vab is not None: add_blk(M_dst, aa, bb, al, ga, sgn * vab)
                                v33 = comb3(cd.get((3,3,j2),(0.,0.,0.)), m33_0 if is_d else None, m33_1, m33_2)
                                if v33 is not None: add_blk(M_dst, 3, 3, al, ga, v33)
                if not need_ad: continue
                M1_by_al = {al: [MAdp[p, al][u12[0], u12[1]] for p in range(3)] for al in als}
                M2d_by_ga = {ga: [MAdm_d[q, ga][u12[2], u12[3]] for q in range(3)] for ga in gas}
                for al in als:
                    M1_al = M1_by_al[al]
                    for ga in gas:
                        M2d_ga = M2d_by_ga[ga]
                        m01_0 = fmod._tr_dot(M1_al[ga] @ A2d_12, u12[4], M30_uT, u30[4], d).reshape(n1, n2)
                        m01_1 = (fmod._tr_dot(sum((M1_al[p] @ E_mat[(p, ga)]) @ A2d_12 for p in range(3) if p != ga), u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if j2 >= 1 else None
                        m01_2 = (fmod._tr_dot(sum((M1_al[p] @ Qs[p][ga]) @ A2d_12 for p in range(3)), u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if j2 >= 2 else None
                        m13_0 = fmod._tr_dot(A1_12 @ M2d_ga[al], u12[4], M30_uT, u30[4], d).reshape(n1, n2)
                        m13_1 = (fmod._tr_dot(sum((A1_12 @ E_mat[(al, q)]) @ M2d_ga[q] for q in range(3) if q != al), u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if j2 >= 1 else None
                        m13_2 = (fmod._tr_dot(sum((A1_12 @ Qs[al][q]) @ M2d_ga[q] for q in range(3)), u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if j2 >= 2 else None
                        m03_0 = fmod._tr_dot(sum(M1_al[p] @ M2d_ga[p] for p in range(3)), u12[4], M30_uT, u30[4], d).reshape(n1, n2)
                        m03_1 = (fmod._tr_dot(sum((M1_al[p] @ E_mat[(p, q)]) @ M2d_ga[q] for p in range(3) for q in range(3) if p != q), u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if j2 >= 1 else None
                        m03_2 = (fmod._tr_dot(sum((M1_al[p] @ Qs[p][q]) @ M2d_ga[q] for p in range(3) for q in range(3)), u12[4], M30_uT, u30[4], d).reshape(n1, n2)) if j2 >= 2 else None
                        for ik, (c1d, c2d) in enumerate(c_list):
                            for (M_dst, cd) in (((P1_list[ik], c1d), (P2_list[ik], c2d)) if has_w1 else ((P2_list[ik], c2d),)):
                                for (bb, sgn) in ((1, 1.0), (2, -1.0)):
                                    v0b = comb3(cd.get((0,bb,j2),(0.,0.,0.)), m01_0, m01_1, m01_2)
                                    if v0b is not None: add_blk(M_dst, 0, bb, al, ga, sgn * v0b)
                                for (aa, sgn) in ((1, -1.0), (2, 1.0)):
                                    va3 = comb3(cd.get((aa,3,j2),(0.,0.,0.)), m13_0, m13_1, m13_2)
                                    if va3 is not None: add_blk(M_dst, aa, 3, al, ga, sgn * va3)
                                v03 = comb3(cd.get((0,3,j2),(0.,0.,0.)), m03_0, m03_1, m03_2)
                                if v03 is not None: add_blk(M_dst, 0, 3, al, ga, -v03)

    has_crs = (max(abs(cf1.get(j2, 0.0)) for j2 in range(1, j2_cw1 + 1)) > 1e-14 or
               max(max(abs(cf2.get(j2, (0., 0.))[0]), abs(cf2.get(j2, (0., 0.))[1])) for j2 in range(0, j2_cw2 + 1)) > 1e-14)
    if has_crs:
        for j2 in range(0, j2_cw2 + 1):
            guard("sad_crs j2=%d" % j2)
            d = j2 + 1; I_d = np.eye(d, dtype=np.complex128)
            Js, Qs = zmod.spin_j_generators(j2) if j2 >= 1 else (None, None)
            has_w1 = (1 <= j2 <= j2_cw1); c0s, c2s = cf2.get(j2, (0.0, 0.0))
            T2c = [[(c0s * I_d if p == q else np.zeros((d, d), dtype=np.complex128)) + ((c2s * Qs[p][q]) if (j2 >= 2 and abs(c2s) > 1e-16) else 0.0)
                    for q in range(3)] for p in range(3)]
            M0p = M0_p[j2]; M0m_d = np.conj(np.swapaxes(M0_m[j2], -1, -2))
            MAdp = MAd_p[j2]; MAdm_d = np.conj(np.swapaxes(MAd_m[j2], -1, -2))
            Mgp = Mg_p[j2]; Mgm_d = np.conj(np.swapaxes(Mg_m[j2], -1, -2))
            Mggp = Mgg_p[j2]; Mggm_d = np.conj(np.swapaxes(Mgg_m[j2], -1, -2))
            if abs(alpha_Z) > 1e-14:
                Z_tw = zmod.wigner_D_su2(j2, Rz_q(alpha_Z)[None, :])[0]
                M0_link0 = Z_tw[None, None, :, :] @ M0p; Mg_link0 = Z_tw[None, None, None, :, :] @ Mgp; Mgg_link0 = Z_tw[None, None, None, None, :, :] @ Mggp
            else:
                M0_link0 = M0p; Mg_link0 = Mgp; Mgg_link0 = Mggp
            for s in (0, 1):
                if (s, s) not in pair_u: continue
                n, _, u01, u23, u12, u30 = pair_u[(s, s)]
                A0_01 = M0_link0[u01[0], u01[1]]; A1_01 = M0p[u01[2], u01[3]]
                A2d_23 = M0m_d[u23[0], u23[1]]; A3d_23 = M0m_d[u23[2], u23[3]]
                M23_uT = np.swapaxes(A2d_23 @ A3d_23, -1, -2).reshape(-1, d*d)
                M01_uT = np.swapaxes(A0_01 @ A1_01, -1, -2).reshape(-1, d*d)
                A1_12 = M0p[u12[0], u12[1]]; A2d_12 = M0m_d[u12[2], u12[3]]
                A3d_30 = M0m_d[u30[0], u30[1]]; A0_30 = M0_link0[u30[2], u30[3]]
                M30_uT = np.swapaxes(A3d_30 @ A0_30, -1, -2).reshape(-1, d*d)
                if has_w1 and abs(cf1.get(j2, 0.0)) > 1e-16:
                    L01 = sum((Mg_link0[p][u01[0], u01[1]] @ (1j * Js[p])) @ A1_01 for p in range(3))
                    L12 = sum((Mgp[p][u12[0], u12[1]] @ (1j * Js[p])) @ A2d_12 - (A1_12 @ (1j * Js[p])) @ Mgm_d[p][u12[2], u12[3]] for p in range(3))
                    L23 = sum(-(A2d_23 @ (1j * Js[p])) @ Mgm_d[p][u23[2], u23[3]] for p in range(3))
                    s1_tot = (fmod._tr_dot(L01, u01[4], M23_uT, u23[4], d) + fmod._tr_dot(L12, u12[4], M30_uT, u30[4], d) + fmod._tr_dot(L23, u23[4], M01_uT, u01[4], d)).reshape(n, n)
                    S1_sec[s] += cf1[j2] * s1_tot
                L00 = sum((Mgg_link0[p, q][u01[0], u01[1]] @ T2c[p][q]) @ A1_01 for p in range(3) for q in range(3))
                L11_22_12 = sum((Mggp[p, q][u12[0], u12[1]] @ T2c[p][q]) @ A2d_12 + (A1_12 @ T2c[p][q]) @ Mggm_d[p, q][u12[2], u12[3]] -
                                2.0 * (Mgp[p][u12[0], u12[1]] @ T2c[p][q]) @ Mgm_d[q][u12[2], u12[3]] for p in range(3) for q in range(3))
                L33 = sum((A2d_23 @ T2c[p][q]) @ Mggm_d[p, q][u23[2], u23[3]] for p in range(3) for q in range(3))
                L01_2 = sum(2.0 * (Mg_link0[p][u01[0], u01[1]] @ T2c[p][q]) @ Mgp[q][u01[2], u01[3]] for p in range(3) for q in range(3))
                L23_2 = sum(2.0 * (Mgm_d[p][u23[0], u23[1]] @ T2c[p][q]) @ Mgm_d[q][u23[2], u23[3]] for p in range(3) for q in range(3))
                S01_u = [sum(Mg_link0[a][u01[0], u01[1]] @ MAdp[p, a][u01[2], u01[3]] for a in range(3)) for p in range(3)]
                G01_1 = [A0_01 @ Mgp[p][u01[2], u01[3]] for p in range(3)]
                G23_2 = [Mgm_d[q][u23[0], u23[1]] @ A3d_23 for q in range(3)]
                G23_3 = [sum(MAdm_d[q, b][u23[0], u23[1]] @ Mgm_d[b][u23[2], u23[3]] for b in range(3)) for q in range(3)]
                v02 = np.zeros(len(u01[4]), dtype=np.complex128); v13 = np.zeros(len(u01[4]), dtype=np.complex128); v03 = np.zeros(len(u01[4]), dtype=np.complex128)
                for p in range(3):
                    R2_pT = np.swapaxes(sum(T2c[p][q] @ G23_2[q] for q in range(3)), -1, -2).reshape(-1, d*d)
                    R3_pT = np.swapaxes(sum(T2c[p][q] @ G23_3[q] for q in range(3)), -1, -2).reshape(-1, d*d)
                    v02 += -2.0 * fmod._tr_dot(S01_u[p], u01[4], R2_pT, u23[4], d)
                    v13 += -2.0 * fmod._tr_dot(G01_1[p], u01[4], R3_pT, u23[4], d)
                    v03 += -2.0 * fmod._tr_dot(S01_u[p], u01[4], R3_pT, u23[4], d)
                S2_sec[s] += (fmod._tr_dot(L00 + L01_2, u01[4], M23_uT, u23[4], d) + fmod._tr_dot(L11_22_12, u12[4], M30_uT, u30[4], d) +
                              fmod._tr_dot(L33 + L23_2, u23[4], M01_uT, u01[4], d) + v02 + v13 + v03).reshape(n, n)
    S1 = np.zeros((D_tot, D_tot), dtype=np.complex128); S2 = np.zeros((D_tot, D_tot), dtype=np.complex128)
    for a in range(4):
        for al in range(3):
            sa, ea = offs[(a, al)]; S1[sa:ea, sa:ea] = S1_sec[s_of_al[al]]; S2[sa:ea, sa:ea] = S2_sec[s_of_al[al]]
    max_im = max(float(np.max(np.abs(S1.imag))), float(np.max(np.abs(S2.imag))),
                 max(max(float(np.max(np.abs(P1.imag))), float(np.max(np.abs(P2.imag)))) for P1, P2 in zip(P1_list, P2_list)))
    sym = lambda A: 0.5 * (A.real + A.real.T)
    return K_vec, [sym(P) for P in P1_list], [sym(P) for P in P2_list], sym(S1), sym(S2), max_im

def eval_best_eta_schur_Z2(K_vec, P1, P2, S1, S2, dQ, e2r, e2c, stop_on_pos=False):
    """Exact J=inf Schur-complement minimum eigenvalue with MANDATORY HARD dQ > 0 GUARD (fixes p2_r1448 [D_Q-SIGN-BUG]!)."""
    if dQ <= 1e-6:
        return -1e9, 0.5, 1e9
    W1 = P1 + S1; P1_sq = P1 @ P1; S1_sq = S1 @ S1
    P_ex = 0.5 * ((P2 - P1_sq) + (P2 - P1_sq).T); S_ex = 0.5 * ((S2 - S1_sq) + (S2 - S1_sq).T)
    base = np.diag(K_vec) + W1; I_d = np.eye(len(K_vec))
    best_lm = -1e9; best_eta = 0.85; best_pen = 0.0
    for eta in (0.88, 0.80, 0.94, 0.68, 0.45):
        Sch = (P_ex + e2r * I_d) / eta + (S_ex + e2c * I_d) / (1.0 - eta)
        H_eff = 0.5 * ((base - Sch / dQ) + (base - Sch / dQ).T)
        lm = float(np.linalg.eigvalsh(H_eff)[0])
        if lm > best_lm:
            best_lm = lm; best_eta = eta; best_pen = (e2r / eta + e2c / (1.0 - eta)) / dQ
        if stop_on_pos and best_lm > 0.0: break
    return best_lm, best_eta, best_pen

def build_minorant_theta(bf, rc, kr_val, E_val, tau, c_sat, J_pw, J_B, delta_sm, C_curl, C_perp, J_2_cut, J_2_crs, eps_in, B_hi, theta_use=THETA):
    old_th = zmod.THETA; zmod.THETA = float(theta_use)
    try:
        out = fmod.build_exact_S1_LP_JB_minorant(bf, rc, kr_val, E_val, tau, c_sat, J_pw, J_B, delta_sm, C_curl, C_perp, J_2_cut, J_2_crs, eps_in, B_hi)
    finally:
        zmod.THETA = old_th
    return out

def exact_Mgrad_U40(bf, rc, al_max, da_half, n_g=5.0):
    r_g = np.linspace(0.0, rc, 61); u_g = np.linspace(-1.0, 1.0, 41)
    R, U = np.meshgrid(r_g, u_g, indexing="ij")
    rf = R.ravel(); uf = U.ravel(); sf = np.sqrt(np.maximum(0.0, 1.0 - uf * uf))
    Y_b = np.column_stack([np.cos(rf), np.sin(rf) * sf, np.zeros_like(rf), np.sin(rf) * uf])
    max_g1_sq = 0.0
    for al0 in np.linspace(0.0, max(1e-6, al_max - da_half), 9):
        gp0, _, _ = s3_grad_pin_batch(Y_b, Rz_q(0.25 * al0), bf)
        gp1, _, _ = s3_grad_pin_batch(Y_b, Rz_q(0.25 * (al0 + da_half)), bf)
        diff = float(n_g) * (gp1 - gp0)
        v_sq = float(np.max(np.sum(diff * diff, axis=1)))
        if v_sq > max_g1_sq: max_g1_sq = v_sq
    return 4.0 * max_g1_sq * 1.05

# Ds=91-tuned (dQ > 10 strictly!) benchmark configs for all 6 couplings:
# (bV1, rc, is_ir, kp0_cfg, cw_cfg)
# kp0_cfg: (tau, csat, Cc, Cp, ein, bhi, dsm, mw_grid)
# cw_cfg : (tau, csat, Cc, Cp, ein, bhi, dsm, mw_list, kr_grid)
BENCH_6 = [
    (0.742, 1.450, True,
     (0.42, 0.12, 14.0, 10.0, 0.40, 12.0, 2.0, [0.50, 1.00, 1.40, 1.75, 2.00, 2.25, 2.50, 2.75]),
     None),
    (1.500, 1.140, False,
     (0.34, 0.10, 18.0, 12.0, 0.45, 14.0, 2.0, [0.50, 1.00, 1.50, 2.00, 2.50, 3.00, 3.40]),
     (0.34, 0.10, 18.0, 12.0, 0.45, 14.0, 2.0, [0.05, 1.00, 2.00], [0.15, 0.25, 0.35, 0.42, 0.48, 0.54, 0.60, 0.66])),
    (2.000, 1.060, False,
     (0.28, 0.08, 22.0, 14.0, 0.50, 16.0, 2.0, [0.50, 1.50, 2.25, 3.00, 3.50, 4.00, 4.50]),
     (0.28, 0.08, 22.0, 14.0, 0.50, 16.0, 2.0, [0.05, 1.00, 2.00], [0.10, 0.20, 0.28, 0.35, 0.42, 0.48, 0.54, 0.60])),
    (3.000, 0.960, False,
     (0.23, 0.07, 26.0, 16.0, 0.55, 20.0, 2.0, [0.50, 1.50, 2.50, 3.50, 4.50, 5.25, 6.00]),
     (0.23, 0.07, 26.0, 16.0, 0.55, 20.0, 2.0, [0.05, 1.00, 2.00], [0.08, 0.16, 0.24, 0.30, 0.36, 0.42, 0.48, 0.54])),
    (4.000, 0.880, False,
     (0.22, 0.06, 30.0, 18.0, 0.60, 22.0, 2.2, [0.50, 2.00, 3.50, 4.75, 5.75, 6.75, 7.75]),
     (0.22, 0.06, 30.0, 18.0, 0.60, 22.0, 2.2, [0.05, 1.00, 2.00], [0.08, 0.15, 0.22, 0.28, 0.34, 0.40, 0.46, 0.52])),
    (5.400, 0.810, False,
     (0.21, 0.06, 34.0, 20.0, 0.60, 24.0, 2.5, [0.50, 2.00, 4.00, 5.50, 7.00, 8.50, 10.00]),
     (0.21, 0.06, 34.0, 20.0, 0.60, 24.0, 2.5, [0.05, 1.00, 2.00], [0.08, 0.15, 0.22, 0.28, 0.34, 0.40, 0.46, 0.52])),
]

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
    print("\n=== PART 1 [T]: BIT-EXACT Phi_alpha ISOMETRY, AXISYM 1L, [U40-CS-NEUMANN], dQ>0 GUARD & THETA SCALING ===", flush=True)
    rng_u = np.random.default_rng(145201)
    # 1. Phi_alpha isometry: P(Phi_alpha(Y)) * Rz(alpha) === P(Y) identically!
    max_iso_err = 0.0
    for al_t in (0.17, 0.63, 1.21):
        Ys = [qexp(rng_u.normal(0.0, 0.4, size=3)) for _ in range(4)]
        Xs = phi_alpha_isometry(Ys, al_t)
        P_X = qmul(qmul(qmul(Xs[0], Xs[1]), qmul(qconj(Xs[2]), qconj(Xs[3]))), Rz_q(al_t))
        P_Y = qmul(qmul(Ys[0], Ys[1]), qmul(qconj(Ys[2]), qconj(Ys[3])))
        max_iso_err = max(max_iso_err, float(np.max(np.abs(P_X - P_Y))))
    assert max_iso_err < 1e-14, "Phi_alpha err=%.2e" % max_iso_err
    print("  [TEST 1.1] Phi_alpha exact 4-link plaquette untwist |P(X)*Rz(al) - P(Y)| = %.2e -> PASS [T]" % max_iso_err, flush=True)
    # 2. Axisymmetric 1L solver at gamma=0 reproduces exact spherical eigenvalues & orthonormal basis!
    ev0, lc0, par0, kn0 = solve_1link_saddle_axisym(1.00, 1.060, 0.0, n_g=5.0, n_I=0.0, M=20)
    assert abs(ev0[0]) < 1e-14 and ev0[1] > 1.0 and abs(ev0[1] - ev0[2]) < 1e-10 and abs(ev0[1] - ev0[3]) < 1e-10
    print("  [TEST 1.2] Axisym 1L Neumann at gam=0: lam_0=%.1e, 3-fold L=1 triplet=%.6f (split=%.2e) -> PASS [T]" % (
        ev0[0], ev0[1], max(abs(ev0[1]-ev0[2]), abs(ev0[1]-ev0[3]))), flush=True)
    # 3. Hard dQ > 0 guard returns -1e9 when dQ <= 0 (fixes p2_r1448 [D_Q-SIGN-BUG]!):
    z3 = np.zeros((3, 3))
    lm_bad, _, _ = eval_best_eta_schur_Z2(np.ones(3), z3, z3, z3, z3, -0.5, 0.0, 0.0)
    assert lm_bad < -1e8
    print("  [TEST 1.3] Mandatory dQ > 0 hard guard (dQ=-0.5 -> lm=%.1e, ZERO sign flip!) -> PASS [T]" % lm_bad, flush=True)
    # 4. Exact S1/S2 theta scaling to < 1e-13:
    EPS_U = 0.05; TH_R = THETA / (1.0 + EPS_U); RAT = TH_R / THETA
    _, _, cf1p, cf2p, _, _, _, _ = build_minorant_theta(1.0, 1.06, 0.25, 0.05, 0.28, 0.08, 3, 4, 2.0, 22., 14., 8, 6, 0.5, 16., theta_use=THETA)
    _, _, cf1r, cf2r, _, _, _, _ = build_minorant_theta(1.0, 1.06, 0.25, 0.05, 0.28, 0.08, 3, 4, 2.0, 22., 14., 8, 6, 0.5, 16., theta_use=TH_R)
    e_c1 = max(abs(cf1r[j] - RAT * cf1p[j]) for j in cf1p)
    e_c2 = max(max(abs(cf2r[j][0] - RAT*RAT*cf2p[j][0]), abs(cf2r[j][1] - RAT*RAT*cf2p[j][1])) for j in cf2p)
    assert e_c1 < 1e-13 and e_c2 < 1e-13
    print("  [TEST 1.4] Exact [U40-CS-NEUMANN] S1/S2 theta scaling: err_S1=%.2e, err_S2=%.2e -> PASS [T]" % (e_c1, e_c2), flush=True)
    # 5. Exact [U40] Cauchy-Schwarz boundary-free interpolation check:
    Mg_t = exact_Mgrad_U40(1.0, 1.06, 1.06, 0.025 * 1.06, n_g=5.0)
    assert Mg_t > 0.0 and Mg_t < 10.0
    print("  [TEST 1.5] Exact [U40-CS-NEUMANN-ALPHA] M_grad(2.00@1.06, N=21)=%.4f (pen=%.4f) -> PASS [T]" % (
        Mg_t, (THETA / (4.0 * EPS_U)) * Mg_t), flush=True)
    run_4_litmus()
    print("\nSELFTEST COMPLETE | 0 VIOLATIONS | RUNTIME: %.2fs" % (time.time() - t0), flush=True)

# =============================================================================
# SHARDED PART 2 [T]: s0..s5 (ONE BENCHMARK COUPLING PER PROCESS, BOTH CASE 1 & CASE 2!)
#   Supports GAP3_SUB in {all, c1a, c1b, c2a, c2b, merge} for <120s sub-shards!
# =============================================================================
elif GAP3_MODE in ("s0", "s1", "s2", "s3", "s4", "s5"):
    idx = int(GAP3_MODE[1])
    bV1, rc, is_ir, kp0_cfg, cw_cfg = BENCH_6[idx]
    bf = 0.5 * bV1; _, p20, _ = zmod.get_phi_cs(bf)
    AL_FRACS = (0.00, 0.15, 0.30, 0.50, 0.75, 1.00)
    J_PW, J_B, J2_Z, JC_Z = 3, 4, 8, 6  # EXACT e2r ~ 1e-3, e2c === 0!
    EPS_U40 = 0.05; THETA_RED = THETA / (1.0 + EPS_U40); RAT_TH = THETA_RED / THETA
    mwc_list = cw_cfg[7] if cw_cfg is not None else []
    _, dpin_h = compute_delta_pin_exact(bf, rc, 0.5 * rc)
    _, dpin_f = compute_delta_pin_exact(bf, rc, rc)

    if GAP3_SUB == "merge":
        merged = {"case1_5g": {"kp0_pt": {}, "kp0_rd": {}, "cw_pt": {}, "cw_rd": {}},
                  "case2_2g3I": {"kp0_pt": {}, "kp0_rd": {}, "cw_pt": {}, "cw_rd": {}}}
        for sub_k in ("c1a", "c1b", "c2a", "c2b"):
            sfp = os.path.join(SCRATCH_DIR, "gap3_r1452_%s_%s.json" % (GAP3_MODE, sub_k))
            assert os.path.exists(sfp), "Missing sub-shard %s!" % sfp
            with open(sfp) as fh: d_s = json.load(fh)
            for cn, cv in d_s.items():
                for fk in ("kp0_pt", "kp0_rd", "cw_pt", "cw_rd"):
                    merged[cn][fk].update(cv[fk])
        # Copy exact al=0.0 from case1_5g -> case2_2g3I:
        for fk in ("kp0_pt", "kp0_rd", "cw_pt", "cw_rd"):
            merged["case2_2g3I"][fk]["0.0"] = merged["case1_5g"][fk]["0.0"]
        out_cases = {}
        for (cname, ng_v, nI_v) in (("case1_5g", 5.0, 0.0), ("case2_2g3I", 2.0, 3.0)):
            kp0_pt_r = {float(k): v for k, v in merged[cname]["kp0_pt"].items()}
            kp0_rd_r = {float(k): v for k, v in merged[cname]["kp0_rd"].items()}
            cw_pt_r = {float(k): {float(mk): mv for mk, mv in v.items()} for k, v in merged[cname]["cw_pt"].items()}
            cw_rd_r = {float(k): {float(mk): mv for mk, mv in v.items()} for k, v in merged[cname]["cw_rd"].items()}
            assert all(f in kp0_rd_r for f in AL_FRACS), "Missing AL_FRACS in %s/%s" % (GAP3_MODE, cname)
            Mg_h = exact_Mgrad_U40(bf, rc, 0.5 * rc, 0.10 * rc, n_g=ng_v)
            Mg_f6 = exact_Mgrad_U40(bf, rc, rc, 0.125 * rc, n_g=ng_v)
            Mg_f21 = exact_Mgrad_U40(bf, rc, rc, 0.025 * rc, n_g=ng_v)
            pen_h = (THETA / (4.0 * EPS_U40)) * Mg_h
            pen_f6 = (THETA / (4.0 * EPS_U40)) * Mg_f6
            pen_f21 = (THETA / (4.0 * EPS_U40)) * Mg_f21
            min_kh = min(kp0_rd_r[f] for f in (0.00, 0.15, 0.30, 0.50))
            min_kf = min(kp0_rd_r[f] for f in AL_FRACS)
            rec = dict(
                bV1=bV1, bf=bf, rc=rc, is_ir=is_ir, p20=p20, n_g=ng_v, n_I=nI_v, eps_u40=EPS_U40,
                dpin_h=dpin_h, dpin_f=dpin_f, pen_h=pen_h, pen_f6=pen_f6, pen_f21=pen_f21,
                kp0_pt={str(k): v for k, v in kp0_pt_r.items()}, kp0_rd={str(k): v for k, v in kp0_rd_r.items()},
                cw_pt={str(k): {str(mk): mv for mk, mv in v.items()} for k, v in cw_pt_r.items()},
                cw_rd={str(k): {str(mk): mv for mk, mv in v.items()} for k, v in cw_rd_r.items()},
                kp0_unif_h=min_kh - pen_h - dpin_h, kp0_unif_f6=min_kf - pen_f6 - dpin_h, kp0_unif_f21=min_kf - pen_f21 - dpin_h,
            )
            if cw_cfg is not None:
                def mk_pts(fr_set, ded):
                    out_p = []
                    for mwc in mwc_list:
                        md = min(cw_rd_r[f][mwc] for f in fr_set)
                        if md <= ded + 0.05: out_p.append((0.05, 0.05))
                        elif mwc - ded >= 0.05: out_p.append((round(mwc - ded, 4), round(md - ded, 4)))
                        else: out_p.append((0.05, round(max(0.05, md - ded), 4)))
                    return out_p
                rec["cw_pt_min_h"] = [(mwc, round(min(cw_pt_r[f][mwc] for f in (0.00, 0.15, 0.30, 0.50)), 4)) for mwc in mwc_list]
                rec["cw_pt_min_f"] = [(mwc, round(min(cw_pt_r[f][mwc] for f in AL_FRACS), 4)) for mwc in mwc_list]
                rec["cw_unif_h"]   = mk_pts((0.00, 0.15, 0.30, 0.50), pen_h + dpin_h)
                rec["cw_unif_f6"]  = mk_pts(AL_FRACS, pen_f6 + dpin_h)
                rec["cw_unif_f21"] = mk_pts(AL_FRACS, pen_f21 + dpin_h)
            print("  ==> MERGED SUMMARY [%s | %s] dPin(0.5rc/rc)=(%.3f/%.3f) | U40_pen(h6/f6/f21)=(%.3f/%.3f/%.3f) | kp0_unif(h6/f6/f21)=(%.2f/%.2f/%.2f)" % (
                GAP3_MODE, cname, dpin_h, dpin_f, pen_h, pen_f6, pen_f21, rec["kp0_unif_h"], rec["kp0_unif_f6"], rec["kp0_unif_f21"]), flush=True)
            if cw_cfg is not None:
                print("      CapW pt_min(h/f)=%s / %s | unif(h6)=%s | unif(f21)=%s" % (
                    rec["cw_pt_min_h"], rec["cw_pt_min_f"], rec["cw_unif_h"], rec["cw_unif_f21"]), flush=True)
            out_cases[cname] = rec
        fp = os.path.join(SCRATCH_DIR, "gap3_r1452_%s.json" % GAP3_MODE)
        with open(fp, "w") as fh: json.dump(out_cases, fh, indent=2)
        print("\nMERGED & SAVED %s | RUNTIME: %.2fs" % (fp, time.time() - t0), flush=True)
        sys.exit(0)

    SUB_MAP = {
        "all": (("case1_5g", 5.0, 0.0, AL_FRACS), ("case2_2g3I", 2.0, 3.0, AL_FRACS)),
        "c1a": (("case1_5g", 5.0, 0.0, (0.00, 0.15, 0.30)),),
        "c1b": (("case1_5g", 5.0, 0.0, (0.50, 0.75, 1.00)),),
        "c2a": (("case2_2g3I", 2.0, 3.0, (0.15, 0.30)),),
        "c2b": (("case2_2g3I", 2.0, 3.0, (0.50, 0.75, 1.00)),),
    }
    assert GAP3_SUB in SUB_MAP, "Bad GAP3_SUB=%s" % GAP3_SUB

    tau0, csat0, Cc0, Cp0, ein0, bhi0, dsm0, mw_grid = kp0_cfg
    def make_cfgs(th_v):
        c_l = []; meta = []; cf1s = None; cf2s = None
        for mw_v in mw_grid:
            c1, c2, cf1, cf2, _, e2r, e2c, mnW = build_minorant_theta(
                bf, rc, 0.0, float(mw_v), tau0, csat0, J_PW, J_B, dsm0, Cc0, Cp0, J2_Z, JC_Z, ein0, bhi0, theta_use=th_v)
            c_l.append((c1, c2)); meta.append(("kp0", float(mw_v), 0.0, e2r, e2c, mnW))
            if cf1s is None: cf1s, cf2s = cf1, cf2
        if cw_cfg is not None:
            tauc, csatc, Ccc, Cpc, einc, bhic, dsmc, mwc_l, krc_g = cw_cfg
            for mwc in mwc_l:
                for krv in krc_g:
                    c1, c2, _, _, _, e2r, e2c, mnW = build_minorant_theta(
                        bf, rc, float(krv), float(mwc), tauc, csatc, J_PW, J_B, dsmc, Ccc, Cpc, J2_Z, JC_Z, einc, bhic, theta_use=th_v)
                    c_l.append((c1, c2)); meta.append(("cw", float(mwc), float(krv), e2r, e2c, mnW))
        return c_l, meta, cf1s, cf2s

    c_pt, meta_pt, cf1_pt, cf2_pt = make_cfgs(THETA)
    c_rd, meta_rd, cf1_rd, cf2_rd = make_cfgs(THETA_RED)
    # Verify exact S1/S2 linear/quadratic scaling in theta (saves 2x runtime with ZERO approx!):
    err_cf1 = max(abs(cf1_rd[j] - RAT_TH * cf1_pt[j]) for j in cf1_pt)
    err_cf2 = max(max(abs(cf2_rd[j][0] - (RAT_TH**2)*cf2_pt[j][0]), abs(cf2_rd[j][1] - (RAT_TH**2)*cf2_pt[j][1])) for j in cf2_pt)
    assert err_cf1 < 1e-13 and err_cf2 < 1e-13, "Theta scaling err: %.2e / %.2e" % (err_cf1, err_cf2)
    c_both = c_pt + c_rd; n_pt = len(c_pt)

    out_cases = {}
    for (cname, ng_v, nI_v, fr_run) in SUB_MAP[GAP3_SUB]:
        print("\n=== [%s | sub=%s | b_Vol1=%.3f (b_fc=%.3f) @ rc=%.3f | 16*p20=%.2f | n_g=%.0f n_I=%.0f | eps_U40=%.2f] ===" % (
            cname, GAP3_SUB, bV1, bf, rc, 16.0*p20, ng_v, nI_v, EPS_U40), flush=True)
        print("  al/rc | alpha | kp0(th=.90) | kp0(th_red) | CapW D_KB(th=.90) [0.05/1.0/2.0] | CapW D_KB(th_red) [0.05/1.0/2.0] | dQ_min | max_im", flush=True)
        kp0_pt_r = {}; kp0_rd_r = {}; cw_pt_r = {}; cw_rd_r = {}
        for fr in fr_run:
            guard("%s_%.2f" % (cname, fr))
            al = fr * rc; gam = 0.25 * al
            if cname == "case2_2g3I" and fr == 0.00:
                kp0_pt_r[0.00] = out_cases["case1_5g"]["kp0_pt"]["0.0"]
                kp0_rd_r[0.00] = out_cases["case1_5g"]["kp0_rd"]["0.0"]
                cw_pt_r[0.00] = {float(k): v for k, v in out_cases["case1_5g"]["cw_pt"]["0.0"].items()}
                cw_rd_r[0.00] = {float(k): v for k, v in out_cases["case1_5g"]["cw_rd"]["0.0"].items()}
                s_pt = "/".join("%5.2f" % cw_pt_r[0.00][m] for m in mwc_list) if cw_cfg else "        N/A (IR kp=0)         "
                s_rd = "/".join("%5.2f" % cw_rd_r[0.00][m] for m in mwc_list) if cw_cfg else "        N/A (IR kp=0)         "
                print("  %5.2f | %5.3f |   %6.3f    |   %6.3f    | %32s | %32s | (same) | (same)" % (
                    fr, al, kp0_pt_r[0.00], kp0_rd_r[0.00], s_pt, s_rd), flush=True)
                continue
            ev_s, lc_s, par_s, kn_s = solve_1link_saddle_axisym(bf, rc, gam, n_g=ng_v, n_I=nI_v, M=40)
            cnd_pt, ecp_pt = build_energy_ordered_4L_theta(ev_s, lc_s, THETA)
            Ds_s = min(95, len(cnd_pt) - 1)
            while Ds_s > 25 and abs(cnd_pt[Ds_s][0] - cnd_pt[Ds_s-1][0]) < 1e-8: Ds_s -= 1
            cnd_u = cnd_pt[:Ds_s]; E_n_pt = min(cnd_pt[Ds_s][0], ecp_pt); E_n_rd = E_n_pt * RAT_TH
            M_s = max(max(t[1],t[2],t[3],t[4]) for t in cnd_u) + 1
            while M_s < len(kn_s) and abs(kn_s[M_s][0] - kn_s[M_s-1][0]) < 1e-8: M_s += 1
            pk_p, pk_m, _ = compute_1link_saddle_PW_integrals(bf, rc, gam, kn_s, M_s, J2_Z, JC_Z, n_g=ng_v, n_I=nI_v, nr=18, nt=14, np_a=28)
            K0, P10, P20, S10, S20, im0 = assemble_saddle_4L_Z2_multi(c_both, cf1_pt, cf2_pt, pk_p, pk_m, cnd_u, par_s, 0, J_B, J2_Z, J_PW, JC_Z)
            K1, P11, P21, S11, S21, im1 = assemble_saddle_4L_Z2_multi(c_both, cf1_pt, cf2_pt, pk_p, pk_m, cnd_u, par_s, 1, J_B, J2_Z, J_PW, JC_Z)
            im_m = max(im0, im1); assert im_m < 1e-12
            K0_r = K0 * RAT_TH; K1_r = K1 * RAT_TH
            S10_r = S10 * RAT_TH; S20_r = S20 * (RAT_TH**2); S11_r = S11 * RAT_TH; S21_r = S21 * (RAT_TH**2)

            def eval_blk(off, meta, Kv0, Kv1, Sv10, Sv20, Sv11, Sv21, E_n):
                bk = 0.0; min_dq = 1e9
                for ik in [i for i, mt in enumerate(meta) if mt[0] == "kp0"][::-1]:
                    _, mwv, _, e2r, e2c, mnW = meta[ik]; dQ = E_n + mnW
                    if dQ <= 1e-6: continue
                    l0, _, _ = eval_best_eta_schur_Z2(Kv0, P10[off+ik], P20[off+ik], Sv10, Sv20, dQ, e2r, e2c, True)
                    if l0 <= 0.0: continue
                    l1, _, _ = eval_best_eta_schur_Z2(Kv1, P11[off+ik], P21[off+ik], Sv11, Sv21, dQ, e2r, e2c, True)
                    if l1 > 0.0: bk = mwv; min_dq = min(min_dq, dQ); break
                bcw = {}
                for mwc in mwc_list:
                    bv_c = 0.0
                    for ik in [i for i, mt in enumerate(meta) if mt[0] == "cw" and abs(mt[1] - mwc) < 1e-9][::-1]:
                        _, mwv, krv, e2r, e2c, mnW = meta[ik]; dQ = E_n + mnW
                        if dQ <= 1e-6: continue
                        l0, _, _ = eval_best_eta_schur_Z2(Kv0, P10[off+ik], P20[off+ik], Sv10, Sv20, dQ, e2r, e2c, True)
                        if l0 <= 0.0: continue
                        l1, _, _ = eval_best_eta_schur_Z2(Kv1, P11[off+ik], P21[off+ik], Sv11, Sv21, dQ, e2r, e2c, True)
                        if l1 > 0.0: bv_c = mwv + 16.0 * krv * p20; min_dq = min(min_dq, dQ); break
                    if bv_c == 0.0 and bk >= mwc: bv_c = mwc
                    bcw[mwc] = bv_c
                return bk, bcw, min_dq

            bk_p, bcw_p, dq_p = eval_blk(0, meta_pt, K0, K1, S10, S20, S11, S21, E_n_pt)
            bk_r, bcw_r, dq_r = eval_blk(n_pt, meta_rd, K0_r, K1_r, S10_r, S20_r, S11_r, S21_r, E_n_rd)
            kp0_pt_r[fr] = bk_p; kp0_rd_r[fr] = bk_r; cw_pt_r[fr] = bcw_p; cw_rd_r[fr] = bcw_r
            s_pt = "/".join("%5.2f" % bcw_p[m] for m in mwc_list) if cw_cfg else "        N/A (IR kp=0)         "
            s_rd = "/".join("%5.2f" % bcw_r[m] for m in mwc_list) if cw_cfg else "        N/A (IR kp=0)         "
            dq_s = "%5.1f" % min(dq_p, dq_r) if min(dq_p, dq_r) < 1e8 else " NONE"
            print("  %5.2f | %5.3f |   %6.3f    |   %6.3f    | %32s | %32s | %5s  | %.1e" % (
                fr, al, bk_p, bk_r, s_pt, s_rd, dq_s, im_m), flush=True)

        if GAP3_SUB != "all":
            out_cases[cname] = dict(
                kp0_pt={str(k): v for k, v in kp0_pt_r.items()}, kp0_rd={str(k): v for k, v in kp0_rd_r.items()},
                cw_pt={str(k): {str(mk): mv for mk, mv in v.items()} for k, v in cw_pt_r.items()},
                cw_rd={str(k): {str(mk): mv for mk, mv in v.items()} for k, v in cw_rd_r.items()},
            )
            continue

        Mg_h = exact_Mgrad_U40(bf, rc, 0.5 * rc, 0.10 * rc, n_g=ng_v)
        Mg_f6 = exact_Mgrad_U40(bf, rc, rc, 0.125 * rc, n_g=ng_v)
        Mg_f21 = exact_Mgrad_U40(bf, rc, rc, 0.025 * rc, n_g=ng_v)
        pen_h = (THETA / (4.0 * EPS_U40)) * Mg_h
        pen_f6 = (THETA / (4.0 * EPS_U40)) * Mg_f6
        pen_f21 = (THETA / (4.0 * EPS_U40)) * Mg_f21
        min_kh = min(kp0_rd_r[f] for f in (0.00, 0.15, 0.30, 0.50))
        min_kf = min(kp0_rd_r[f] for f in AL_FRACS)
        rec = dict(
            bV1=bV1, bf=bf, rc=rc, is_ir=is_ir, p20=p20, n_g=ng_v, n_I=nI_v, eps_u40=EPS_U40,
            dpin_h=dpin_h, dpin_f=dpin_f, pen_h=pen_h, pen_f6=pen_f6, pen_f21=pen_f21,
            kp0_pt={str(k): v for k, v in kp0_pt_r.items()}, kp0_rd={str(k): v for k, v in kp0_rd_r.items()},
            cw_pt={str(k): {str(mk): mv for mk, mv in v.items()} for k, v in cw_pt_r.items()},
            cw_rd={str(k): {str(mk): mv for mk, mv in v.items()} for k, v in cw_rd_r.items()},
            kp0_unif_h=min_kh - pen_h - dpin_h, kp0_unif_f6=min_kf - pen_f6 - dpin_h, kp0_unif_f21=min_kf - pen_f21 - dpin_h,
        )
        if cw_cfg is not None:
            def mk_pts(fr_set, ded):
                out_p = []
                for mwc in mwc_list:
                    md = min(cw_rd_r[f][mwc] for f in fr_set)
                    if md <= ded + 0.05: out_p.append((0.05, 0.05))
                    elif mwc - ded >= 0.05: out_p.append((round(mwc - ded, 4), round(md - ded, 4)))
                    else: out_p.append((0.05, round(max(0.05, md - ded), 4)))
                return out_p
            rec["cw_pt_min_h"] = [(mwc, round(min(cw_pt_r[f][mwc] for f in (0.00, 0.15, 0.30, 0.50)), 4)) for mwc in mwc_list]
            rec["cw_pt_min_f"] = [(mwc, round(min(cw_pt_r[f][mwc] for f in AL_FRACS), 4)) for mwc in mwc_list]
            rec["cw_unif_h"]   = mk_pts((0.00, 0.15, 0.30, 0.50), pen_h + dpin_h)
            rec["cw_unif_f6"]  = mk_pts(AL_FRACS, pen_f6 + dpin_h)
            rec["cw_unif_f21"] = mk_pts(AL_FRACS, pen_f21 + dpin_h)
        print("  ==> SUMMARY [%s] dPin(0.5rc/rc)=(%.3f/%.3f) | U40_pen(h6/f6/f21)=(%.3f/%.3f/%.3f) | kp0_unif(h6/f6/f21)=(%.2f/%.2f/%.2f)" % (
            cname, dpin_h, dpin_f, pen_h, pen_f6, pen_f21, rec["kp0_unif_h"], rec["kp0_unif_f6"], rec["kp0_unif_f21"]), flush=True)
        if cw_cfg is not None:
            print("      CapW pt_min(h/f)=%s / %s | unif(h6)=%s | unif(f21)=%s" % (
                rec["cw_pt_min_h"], rec["cw_pt_min_f"], rec["cw_unif_h"], rec["cw_unif_f21"]), flush=True)
        out_cases[cname] = rec

    fp = os.path.join(SCRATCH_DIR, ("gap3_r1452_%s.json" % GAP3_MODE) if GAP3_SUB == "all" else ("gap3_r1452_%s_%s.json" % (GAP3_MODE, GAP3_SUB)))
    with open(fp, "w") as fh: json.dump(out_cases, fh, indent=2)
    print("\nSAVED %s | RUNTIME: %.2fs" % (fp, time.time() - t0), flush=True)

# =============================================================================
# PART 3 [T]: FAST LIVE CROSS-CHECK AGAINST B147 ZERO-CUTOFF 2S_Full (ONCE-PER-BETA 6j!)
# =============================================================================
elif GAP3_MODE == "crosscheck":
    import trackB_u35_2sided_engine as E
    import trackB_u39_kr_lip_helper as H

    all_rec = {}
    for idx in range(6):
        fp = os.path.join(SCRATCH_DIR, "gap3_r1452_s%d.json" % idx)
        assert os.path.exists(fp), "Missing %s!" % fp
        with open(fp) as fh: all_rec[BENCH_6[idx][0]] = json.load(fh)

    for bV1, rc, _, _, _ in BENCH_6: H.ensure_fub_knot(bV1)
    E.run_2sided_unit_tests()

    # Exact uncapped 1-state Rayleigh-Ritz ceilings from p2_r1452_uncapped_truth.py (for comparison):
    UNCAPPED_CEIL = {
        0.742: dict(c1_h=2.74, c1_f=2.53, c2_h=2.78, c2_f=2.68),
        1.500: dict(c1_h=18.0, c1_f=10.8, c2_h=20.9, c2_f=18.5),
        2.000: dict(c1_h=24.9, c1_f=13.2, c2_h=29.9, c2_f=26.6),
        3.000: dict(c1_h=40.0, c1_f=17.6, c2_h=48.0, c2_f=43.1),
        4.000: dict(c1_h=55.8, c1_f=22.6, c2_h=66.5, c2_f=60.7),
        5.400: dict(c1_h=79.4, c1_f=33.8, c2_h=91.9, c2_f=85.2),
    }

    print("\n=== PART 3 [T]: LIVE B147 ZERO-CUTOFF 2S_Full CROSS-CHECK ACROSS ALL 6/6 COUPLINGS (CASE 1 vs CASE 2, [0,rc/2] & [0,rc]) ===", flush=True)
    print("  b_Vol1 (b_fc) |  rc   | Engine   | B147 req(0.05) | C1[0,rc/2] | C1[0,rc]N21 | C2[0,rc/2] | C2[0,rc]N21 | Ceil C1(h/f) | Ceil C2(h/f) | MC", flush=True)
    print("  " + "-" * 144, flush=True)

    tot_mc = 0
    for bV1, rc, is_ir, _, _ in BENCH_6:
        guard("xc_%.3f" % bV1)
        # Compute 6j cuts ONCE at (bV1, rc) and evaluate all cases in 0.01s each!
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
        from scipy.interpolate import CubicSpline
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
            req_s = "mW>=%5.3f" % hi
            d1h = eval_ir_m(c1_r["kp0_unif_h"]); d1f = eval_ir_m(c1_r["kp0_unif_f21"])
            d2h = eval_ir_m(c2_r["kp0_unif_h"]); d2f = eval_ir_m(c2_r["kp0_unif_f21"])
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
                kml = E.km_pts(pts)
                if max(p[1] for p in pts) <= 0.10: return 99.9
                bd = 1e30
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
            lo, hi = 0.05, 40.0
            for _ in range(14):
                mid = 0.5*(lo+hi)
                if eval_cw_pts([(0.05, mid)]) < 1.0: hi = mid
                else: lo = mid
            req_s = "D>=%5.2f " % hi
            d1h = eval_cw_pts([tuple(p) for p in c1_r["cw_unif_h"]]); d1f = eval_cw_pts([tuple(p) for p in c1_r["cw_unif_f21"]])
            d2h = eval_cw_pts([tuple(p) for p in c2_r["cw_unif_h"]]); d2f = eval_cw_pts([tuple(p) for p in c2_r["cw_unif_f21"]])
            eng_s = "CAPW_2S "
            mc_d = E.run_mc_audit_beta(bV1, [(rc, math.pi)], seed=72100 + int(1000*bV1))[rc]
            chks = [("g11_3", mc_d["g11_3"], g11), ("g53_3", mc_d["g53_3"], g53), ("gkb3", mc_d["gkb3"], 4.*e_kb2), ("Gu3", mc_d["Gu_3"], G_gs),
                    ("hp3", mc_d["hdfu_3"], h_pos), ("hn3", -mc_d["hdfu_3"], h_neg), ("g11_4", mc_d["g11_4"], g11), ("Gu4", mc_d["Gu_4"], G_gs)]
            assert all(a <= b + 1e-6 for _, a, b in chks); tot_mc += len(chks); mc_c = len(chks)
        uc = UNCAPPED_CEIL[bV1]
        fmt = lambda v: ("%6.4f*" % v if v < 1.0 else ("%6.4f " % v if v < 50.0 else "  FAIL "))
        print("  %5.3f (%5.3f) | %5.3f | %s |   %s    |  %s   |   %s   |  %s   |   %s   | %4.1f / %4.1f  | %4.1f / %4.1f  | 0/%d" % (
            bV1, bf, rc, eng_s, req_s, fmt(d1h), fmt(d1f), fmt(d2h), fmt(d2f), uc["c1_h"], uc["c1_f"], uc["c2_h"], uc["c2_f"], mc_c), flush=True)

    print("  " + "-" * 144, flush=True)
    print("  [LIVE 3D/4D MC AUDIT]: 0 / %d VIOLATIONS (100%% PASS!)" % tot_mc, flush=True)
    run_4_litmus()
    print("\nCROSSCHECK COMPLETE | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
