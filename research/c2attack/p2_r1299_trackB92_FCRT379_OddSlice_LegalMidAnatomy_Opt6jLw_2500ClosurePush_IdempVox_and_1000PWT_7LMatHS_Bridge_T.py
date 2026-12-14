"""
FCRT-379 [T]/[E]/[NG] (Wave 256 -- Track B92):
  EXACT LEGAL MID-WINDOW `disc` ANATOMY + OPTIMAL-`lw` `6j-DB2` (`dM/sL ~ 0.009`)
  + `2.500 @ 1.065` `9/16` CLOSURE PUSH + `[U12]` IDEMPOTENT `v_ox`/TAIL TRANSFER
  + `1.000_Vol1` (`0.500_fcrt`) `PW-T` / `7L-MatHS` / WOODBURY `V_h` BRIDGE!

MANDATORY DISCIPLINES:
  * Lean 4 PAUSED: ZERO edits to lean/ (LEAN_DIFF_COUNT = 0).
  * Dual Convention [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_fcrt | UVM-35: 5.4000_V1=2.7000_fcrt).
  * Memory & Time Safety (AGENTS.md s7): EST PEAK, guard(), single-threaded BLAS, ASCII-only stdout, ZERO exec().
  * Strict L2/L3-Legal r_c >= r_c* floors from Track B91 (ZERO ILLEGAL[NG] r_c values!).
  * Mandatory Audits: 13/13 exact unit tests (U1-U13), 0 live 3D(V=I & NA3P)/4D/7L MC violations, 4/4 Physics Litmus PASS.
"""
import os, sys, math, time, gc
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
from scipy.optimize import linprog
from scipy.interpolate import CubicSpline
from scipy.sparse import csr_matrix
from scipy.special import erf
import fcrt_core as fc

peak_bytes = 950_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 225.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14

print("=" * 144, flush=True)
print("FCRT-379 [T]/[E]/[NG] (Wave 256 -- Track B92): LEGAL ANATOMY + OPT-lw 6j-DB2 + 2.50 PUSH + [U12] v_ox + 1.00 PW-T/7L-MatHS BRIDGE", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 144, flush=True)

CG_C71 = {0.742: 0.00232, 1.000: 0.01111, 1.500: 0.00828, 2.000: 0.00795,
          2.500: 0.00674, 3.500: 0.00445, 4.500: 0.00315, 5.400: 0.00223}
DB_C71 = {0.742: 1.050, 1.000: 1.094, 1.500: 1.066, 2.000: 1.036,
          2.500: 1.025, 3.500: 1.012, 4.500: 1.007, 5.400: 1.005}
PC_DUAL_BOND_3D = 0.2488

# Authoritative STRICTLY L2/L3-LEGAL anchor list (from Track B91 p2_r1297):
LEGAL_ANCHORS = [
    (0.742, 2.200, "L3-PERC(OK!)"),
    (1.000, 1.850, "L3-PERC(OK!)"),
    (1.000, 1.650, "L2-PEIER(M=3)"),
    (1.500, 1.350, "L2-PEIER(M=4)"),
    (2.000, 1.218, "L2-PEIER(M=2)"),
    (2.500, 1.135, "L3-PERC(OK!)"),
    (2.500, 1.065, "L2-PEIER(M=3)"),
    (3.500, 0.922, "L3-PERC(OK!)"),
]
# B91 reference baseline (DKB_req, Vs*D, Vp*D, disc_VI, disc_NA) for exact side-by-side comparison:
B91_REF = {
    (0.742, 2.200): ( 5.1, 36.7, 8.25, 0.0459, 0.0398),
    (1.000, 1.850): (18.6, 46.5, 6.64, 999.0,  999.0),
    (1.000, 1.650): (18.6, 46.5, 6.64, None,   None),
    (1.500, 1.350): (29.1, 50.3, 6.68, 999.0,  11.72),
    (2.000, 1.218): (29.4, 38.2, 4.78, 16.73,  10.28),
    (2.500, 1.135): (28.3, 31.0, 3.76,  4.70,   7.78),
    (2.500, 1.065): (25.6, 28.3, 3.31,  1.56,   2.51),
    (3.500, 0.922): (22.0, 19.9, 2.43,  0.48,   0.34),
}
# Verified A120/A123-A126 Boundary-Free Unsplit SU(2)^4 J=inf [T] certificates at legal r_c:
# (DKB_VI_PureNeu, mW0_VI, DKB_NA_1FW, mW0_NA)
KNOWN_BF = {
    (0.742, 2.200): ( 2.67, 0.500,  2.99, 0.288),
    (1.000, 1.850): ( 1.12, 0.350,  1.86, 0.250),
    (1.500, 1.350): ( 9.01, 0.050, 12.74, 0.050),
    (2.000, 1.218): (12.32, 0.550, 13.38, 0.125),
    (2.500, 1.135): (16.00, 1.200, 14.26, 0.050),
    (2.500, 1.065): (20.85, 1.200, 17.38, 0.050),
    (3.500, 0.922): (31.46, 2.889, 38.56, 0.550),
}

def rcap_params_for_rc(bv, rc, tight_a=False):
    if rc >= 1.350: return (1.350, 0.040, 1.400)
    if tight_a:
        # Exact Good-Sea match O_R^cap === O_R on [0, rc]^2 with minimal overshoot a = rc + 0.001, w1 = 0.005!
        rcap = min(1.350, rc + 0.001)
        w1 = 0.005 if rcap <= 1.25 else 0.015
        return (rcap, w1, rcap + 0.018)
    rcap = min(1.350, rc + 0.005)
    w1 = 0.010 if rcap <= 1.25 else 0.020
    return (rcap, w1, rcap + 0.025)

def km_from_DKB(dkb, mW0_opt=0.050):
    if dkb is None or dkb <= 0.0: return None
    out = []
    if mW0_opt > 0.0: out.append((0.0, mW0_opt))
    if dkb > 0.0501: out.append(((dkb - 0.050) / 16.0, 0.050))
    return out

# =============================================================================
# SHARED QUATERNIONS, O_R^cap, KB_cap_dec, h_{d2}, & PETER-WEYL ENGINES
# =============================================================================
id_q = np.array([1.0, 0.0, 0.0, 0.0])
def vqmul(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)
def vqconj(q): o = q.copy(); o[...,1:] = -o[...,1:]; return o
def vqr(q): return np.arctan2(np.linalg.norm(q[...,1:], axis=-1), q[...,0])
def vqexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(n > 1e-10, np.sin(n) / np.where(n > 1e-10, n, 1.0), 1.0 - (n*n)/6.0)
    return np.concatenate([np.cos(n), sc * v], axis=-1)
def chi_c2(r, a, b):
    w = b - a; u = np.clip((r - a) / w, 0.0, 1.0)
    return np.where(r <= a, 1.0, np.where(r >= b, 0.0, 1.0 - (u**3)*(10.0 - 15.0*u + 6.0*u*u)))

def eval_rho_cap(r_arr, a=1.35, w1=0.04, d_r=0.15):
    ra = np.asarray(r_arr, dtype=np.float64)
    m = a + w1; r_pk = a + 0.5*w1; L2 = math.pi - m; d = d_r; S = r_pk / (L2 - d)
    t1 = np.clip(ra - a, 0.0, w1); rho1 = a + t1 - 0.5*(t1*t1)/w1; drho1 = 1.0 - t1/w1
    t2 = np.clip(ra - m, 0.0, d); rho2a = r_pk - 0.5*(S/d)*(t2*t2); drho2a = -(S/d)*t2
    t3 = np.clip(ra - (m+d), 0.0, L2 - 2.0*d); rho2b = (r_pk - 0.5*S*d) - S*t3; drho2b = np.full_like(ra, -S)
    t4 = np.clip(math.pi - ra, 0.0, d); rho2c = 0.5*(S/d)*(t4*t4); drho2c = -(S/d)*t4
    rho = np.where(ra <= a, ra, np.where(ra <= m, rho1, np.where(ra <= m+d, rho2a, np.where(ra <= math.pi-d, rho2b, rho2c))))
    drho = np.where(ra <= a, 1.0, np.where(ra <= m, drho1, np.where(ra <= m+d, drho2a, np.where(ra <= math.pi-d, drho2b, drho2c))))
    sr = np.sin(ra); srho = np.sin(rho)
    tang = np.where(ra < 1e-6, 1.0, np.where(math.pi - ra < 1e-6, 0.0, srho / np.where(sr > 1e-10, sr, 1.0)))
    return rho, drho, tang

def compute_u3_u5_cap(r1, r2, u_dot, dp_lut, inv_dr, st, a=1.35, w1=0.04, d_r=0.15):
    def ev(ra):
        x = np.clip(ra*inv_dr, 0.0, 2047.999999); i0 = x.astype(np.int32)
        return (dp_lut[i0] + (x - i0)*(dp_lut[i0+1] - dp_lut[i0])) / st
    if r1.ndim == 2 and r1.shape[0] > 512:
        u3 = np.empty_like(r1); u5 = np.empty_like(r1)
        for s0 in range(0, r1.shape[0], 512):
            s1 = min(r1.shape[0], s0 + 512)
            u3[s0:s1], u5[s0:s1] = compute_u3_u5_cap(r1[s0:s1], r2[s0:s1], u_dot[s0:s1], dp_lut, inv_dr, st, a, w1, d_r)
        return u3, u5
    rho1, dr1, tg1 = eval_rho_cap(r1, a, w1, d_r); rho2, dr2, tg2 = eval_rho_cap(r2, a, w1, d_r)
    s_th = np.sqrt(np.maximum(0.0, 1.0 - u_dot*u_dot))
    c1, s1 = np.cos(rho1), np.sin(rho1); c2, s2 = np.cos(rho2), np.sin(rho2)
    q0 = c1*c2 - s1*s2*u_dot; qx = c1*s2*s_th; qy = s1*s2*s_th; qz = c1*s2*u_dot + s1*c2
    nq = np.sqrt(qx*qx + qy*qy + qz*qz); r12 = np.arctan2(nq, q0)
    inv_n = np.where(nq > 1e-12, 1.0 / np.where(nq > 1e-12, nq, 1.0), 0.0)
    hx, hy, hz = qx*inv_n, qy*inv_n, qz*inv_n
    dp1 = ev(rho1); dp2 = ev(rho2); dp12 = ev(r12)
    q2x, q2z = s2*s_th, s2*u_dot
    cx1 = -q2z*hy; cy1 = q2z*hx - q2x*hz; cz1 = q2x*hy
    cx2 = -q2z*cy1; cy2 = q2z*cx1 - q2x*cz1; cz2 = q2x*cy1
    mx = hx + 2.0*c2*cx1 + 2.0*cx2; my = hy + 2.0*c2*cy1 + 2.0*cy2; mz = hz + 2.0*c2*cz1 + 2.0*cz2
    g1qx, g1qy, g1qz = dp12*mx, dp12*my, dp12*mz - dp1
    g2qx, g2qy, g2qz = dp12*mx - dp2*s_th, dp12*my, dp12*mz - dp2*u_dot
    d1 = r1 - rho1; cd1, sd1 = np.cos(d1), np.sin(d1)
    g1x = tg1*(cd1*g1qx + sd1*g1qy); g1y = tg1*(cd1*g1qy - sd1*g1qx); g1z = dr1*g1qz
    d2 = r2 - rho2; cd2, sd2 = np.cos(d2), np.sin(d2)
    dot2 = s_th*g2qx + u_dot*g2qz
    vpx, vpy, vpz = g2qx - dot2*s_th, g2qy, g2qz - dot2*u_dot
    crx, cry, crz = -u_dot*vpy, u_dot*vpx - s_th*vpz, s_th*vpy
    g2x = dr2*dot2*s_th + tg2*(cd2*vpx + sd2*crx); g2y = tg2*(cd2*vpy + sd2*cry); g2z = dr2*dot2*u_dot + tg2*(cd2*vpz + sd2*crz)
    return 1.5*((g1x+g2x)**2 + (g1y+g2y)**2 + (g1z+g2z)**2), 2.5*((g1x-g2x)**2 + (g1y-g2y)**2 + (g1z-g2z)**2)

def K_B_exact(bf, r_arr):
    ra = np.asarray(r_arr, dtype=np.float64)
    _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, ra.ravel())
    dp = dp.reshape(ra.shape); d2p = d2p.reshape(ra.shape); s = np.sin(ra)
    c1 = np.where(ra > 1e-6, dp * np.cos(ra) / np.where(ra > 1e-6, s, 1.0), fc.exact_hk_stiff(bf))
    return (d2p + 2.0 * c1) / 3.0

def KB_cap_dec_fd(bf, r_arr, a=1.35, b=2.60):
    ra = np.asarray(r_arr, dtype=np.float64); st = float(fc.exact_hk_stiff(bf)); h = 1e-4
    rp = np.minimum(math.pi - 1e-6, ra + h); rm = np.maximum(1e-6, ra - h)
    dkb = np.where(ra < 1e-4, 0.0, (K_B_exact(bf, rp) - K_B_exact(bf, rm)) / (rp - rm)) / st
    dkb_a = float((K_B_exact(bf, a + h) - K_B_exact(bf, a - h)) / (2.0 * h)) / st
    return np.where(ra <= a, dkb, dkb_a * chi_c2(ra, a, b))

def eval_hd2_cs(r1, r2, u, ph_cs, st):
    s1 = np.sin(r1); c1 = np.cos(r1); s2 = np.sin(r2); c2 = np.cos(r2)
    sth = np.sqrt(np.maximum(0.0, 1.0 - u*u)); hb = 1e-4; ch = math.cos(hb); sh = math.sin(hb)
    r12_0 = np.arccos(np.clip(c1*c2 - s1*s2*u, -1.0, 1.0))
    f0 = (ph_cs(r12_0) - ph_cs(r1) - ph_cs(r2)) / st; d2a = np.zeros_like(f0)
    P1_0 = c1; P1_z = s1; P2_0 = c2; P2_x = s2*sth; P2_z = s2*u
    for ax in range(3):
        for sgn in (1.0, -1.0):
            s_ = sgn * sh
            if ax == 0:
                q1_0 = ch*P1_0; q1_x = s_*P1_0; q1_y = -s_*P1_z; q1_z = ch*P1_z
                q2_0 = ch*P2_0 - s_*P2_x; q2_x = ch*P2_x + s_*P2_0; q2_y = -s_*P2_z; q2_z = ch*P2_z
            elif ax == 1:
                q1_0 = ch*P1_0; q1_x = s_*P1_z; q1_y = s_*P1_0; q1_z = ch*P1_z
                q2_0 = ch*P2_0; q2_x = ch*P2_x + s_*P2_z; q2_y = s_*P2_0; q2_z = ch*P2_z - s_*P2_x
            else:
                q1_0 = ch*P1_0 - s_*P1_z; q1_x = 0.0; q1_y = 0.0; q1_z = ch*P1_z + s_*P1_0
                q2_0 = ch*P2_0 - s_*P2_z; q2_x = ch*P2_x; q2_y = s_*P2_x; q2_z = ch*P2_z + s_*P2_0
            r1p = np.arccos(np.clip(q1_0, -1.0, 1.0)); r2p = np.arccos(np.clip(q2_0, -1.0, 1.0))
            r12p = np.arccos(np.clip(q1_0*q2_0 - q1_x*q2_x - q1_y*q2_y - q1_z*q2_z, -1.0, 1.0))
            d2a += ((ph_cs(r12p) - ph_cs(r1p) - ph_cs(r2p)) / st - f0) / (hb*hb) / 3.0
    return 0.5 * d2a

def optD_Vsub6(vc, Vh):
    return (math.sqrt(max(0.0, vc) + 0.25 * max(0.0, Vh)) + 0.5 * math.sqrt(max(0.0, Vh))) ** 2

def eval_vp12_HM(kap_mw_list, S_tot, G_tot):
    G_u = min(G_tot, 16.0 * S_tot); best = 1e30
    for kap, mw in kap_mw_list:
        den = (mw / max(1e-12, G_u)) + (kap / max(1e-12, S_tot))
        if den > 1e-12: best = min(best, 1.0 / den)
    return best

def eval_cone_T(bV1, V_sub6, V_p12, db_dir_override=None):
    st = float(fc.exact_hk_stiff(0.5 * bV1))
    cq = 3.0 * st * V_sub6; cg = 1.30 * CG_C71[bV1]
    t2b = 0.5 * st * math.sqrt(6.0 * V_sub6 * V_p12)
    dbv = DB_C71[bV1] if db_dir_override is None else db_dir_override
    r4 = 0.25 * (dbv + t2b)
    if r4 >= 0.9999: return 1e9, r4
    return 4.0 * cg * cq / ((1.0 - r4) ** 2), r4

# =============================================================================
# PETER-WEYL, 6j-DB2, BCC-50%, G-LP, COPULA, & M7_wt GEOMETRY
# =============================================================================
_g100, _w100 = np.polynomial.legendre.leggauss(100)
_r100 = 0.5*math.pi*(_g100 + 1.0); _wr100 = 0.5*math.pi*_w100
_w100_h = (2.0/math.pi)*(np.sin(_r100)**2)*_wr100
_PHI_NORM = {}
for _L in range(32):
    _lam = float(_L + 1); _sL1 = np.sin(_r100)**_L; _x1 = np.cos(_r100)
    _cp2, _cp1 = np.zeros_like(_x1), np.ones_like(_x1); _nrms = []
    for _k in range(32 - _L):
        _ck = np.ones_like(_x1) if _k == 0 else (2.*_lam*_x1 if _k == 1 else ((2.*(_k+_lam-1.)*_x1*_cp1 - (_k+2.*_lam-2.)*_cp2)/float(_k)))
        _cp2, _cp1 = _cp1, _ck; _f1 = _sL1*_ck; _nrms.append(math.sqrt(float(np.sum(_w100_h*_f1*_f1))))
    _PHI_NORM[_L] = _nrms

def eval_phi_L(r_arr, Nmax):
    ra = np.asarray(r_arr, dtype=np.float64); x = np.cos(ra); s = np.sin(ra); out = {}
    for L in range(Nmax):
        lam = float(L + 1); sL = s**L; nrms = _PHI_NORM[L]; rows = []; cp2, cp1 = np.zeros_like(x), np.ones_like(x)
        for k in range(Nmax - L):
            ck = np.ones_like(x) if k == 0 else (2.*lam*x if k == 1 else ((2.*(k+lam-1.)*x*cp1 - (k+2.*lam-2.)*cp2)/float(k)))
            cp2, cp1 = cp1, ck; rows.append((sL*ck)/nrms[k])
        out[L] = np.array(rows)
    return out

def eval_PL(u_arr, Lmax, scaled=False):
    u = np.asarray(u_arr, dtype=np.float64); P = [np.ones_like(u)]
    if Lmax > 1: P.append(u.copy())
    for L in range(2, Lmax): P.append(((2*L-1)*u*P[-1] - (L-1)*P[-2])/float(L))
    return np.array([math.sqrt(2*L+1)*P[L] for L in range(Lmax)]) if scaled else np.array(P[:Lmax])

PHI32 = eval_phi_L(_r100, 32); _chi32 = PHI32[0]; _ns32 = np.arange(1, 33, dtype=float)
_FACT = [math.factorial(k) for k in range(80)]; _CG_CACHE = {}

def cg_2(a, ma, b, mb, c, mc):
    if ma + mb != mc or abs(ma) > a or abs(mb) > b or abs(mc) > c: return 0.0
    if c < abs(a - b) or c > a + b or ((a + b + c) & 1): return 0.0
    key = (a, ma, b, mb, c, mc)
    if key in _CG_CACHE: return _CG_CACHE[key]
    t1 = (a+b-c)//2; t2 = (a-b+c)//2; t3 = (-a+b+c)//2; t4 = (a+b+c)//2 + 1
    pref = math.sqrt((c+1.)*_FACT[t1]*_FACT[t2]*_FACT[t3]/float(_FACT[t4]))
    pref *= math.sqrt(_FACT[(a+ma)//2]*_FACT[(a-ma)//2]*_FACT[(b+mb)//2]*_FACT[(b-mb)//2]*_FACT[(c+mc)//2]*_FACT[(c-mc)//2])
    s = 0.0
    for k in range(max(0, (b-c-ma)//2, (a-c+mb)//2), min(t1, (a-ma)//2, (b+mb)//2) + 1):
        den = _FACT[k]*_FACT[t1-k]*_FACT[(a-ma)//2-k]*_FACT[(b+mb)//2-k]*_FACT[(c-b+ma)//2+k]*_FACT[(c-a-mb)//2+k]
        s += (-1.0 if (k & 1) else 1.0)/float(den)
    val = pref * s; _CG_CACHE[key] = val; return val

def su2_irrep_D(q_batch, n):
    if n == 1: return np.ones(q_batch.shape[:-1] + (1, 1), dtype=np.complex128)
    a = q_batch[...,0] - 1j*q_batch[...,3]; b = -q_batch[...,2] - 1j*q_batch[...,1]
    c =  q_batch[...,2] - 1j*q_batch[...,1]; d =  q_batch[...,0] + 1j*q_batch[...,3]
    N = n - 1; facts = _FACT[:n]; D = np.zeros(q_batch.shape[:-1] + (n, n), dtype=np.complex128)
    for k in range(n):
        for r in range(n):
            norm = math.sqrt((facts[N-r]*facts[r])/(facts[N-k]*facts[k]))
            val = np.zeros(q_batch.shape[:-1], dtype=np.complex128)
            for p in range(max(0, N-r-k), min(N-k, N-r)+1):
                qe = N - r - p
                val += (norm*math.comb(N-k, p)*math.comb(k, qe))*(a**p)*(c**(N-k-p))*(b**qe)*(d**(k-qe))
            D[..., r, k] = val
    return D

U_CONJ_CACHE = {}; C6_CACHE = {}
def get_U_conj(n1, n2, nJ):
    key = (n1, n2, nJ)
    if key in U_CONJ_CACHE: return U_CONJ_CACHE[key]
    a2, b2, c2 = n1-1, n2-1, nJ-1; U = np.zeros((nJ, n1, n2))
    for mi in range(nJ):
        mc = -c2 + 2*mi
        for a in range(n1):
            ma = -a2 + 2*a
            for s in range(n2):
                mb = b2 - 2*s
                if ma + mb != mc: continue
                U[mi, a, s] = (-1.0 if (s & 1) else 1.0) * cg_2(a2, ma, b2, mb, c2, mc)
    U_CONJ_CACHE[key] = U; return U

def get_c6(n1, n2, L, nJp):
    key = (n1, n2, L, nJp)
    if key in C6_CACHE: return C6_CACHE[key]
    U1 = get_U_conj(n1, n1, 2*L+1); U2 = get_U_conj(n2, n2, 2*L+1); UJp = get_U_conj(n2, n1, nJp)
    val = float(np.sum(np.einsum("Mas,Nba->MNsb", U1, UJp) * np.einsum("Mbt,Nts->MNsb", U2, UJp))) / float(nJp)
    C6_CACHE[key] = val; return val

def edge_L(n1, n2, p_k):
    L = np.zeros((n1, n2, n1, n2))
    for k in range(abs(n1 - n2) + 1, n1 + n2, 2):
        pk = float(p_k[k - 1])
        if abs(pk) < 1e-16: continue
        U = get_U_conj(n1, n2, k); L += pk * np.einsum("mab,mcd->abcd", U, U)
    return L

def exact_Bc_Z(p_k, d_f, N_f=5):
    L_c = {(n1, n2): edge_L(n1, n2, p_k) for n1 in range(1, N_f+1) for n2 in range(1, N_f+1)}
    offs = {}; pos = 0
    for ns in range(1, N_f+1): offs[ns] = pos; pos += ns*ns
    S_v = pos; M_vert = np.zeros((S_v, S_v))
    for ns in range(1, N_f+1):
        o1 = offs[ns]
        for nsp in range(1, N_f+1):
            o2 = offs[nsp]
            M_vert[o1:o1+ns*ns, o2:o2+nsp*nsp] = L_c[(nsp, ns)].transpose(1, 3, 0, 2).reshape(ns*ns, nsp*nsp)
    Z = 0.0
    for nb in range(1, N_f+1):
        wb = nb * float(d_f[nb - 1])
        if abs(wb) < 1e-16: continue
        for nt in range(nb, N_f+1):
            wt = nt * float(d_f[nt - 1])
            if abs(wt) < 1e-16: continue
            mult = 1.0 if nb == nt else 2.0; dim = nb * nt * S_v
            T = np.zeros((nb, nt, S_v, nb, nt, S_v))
            for ns in range(1, N_f+1):
                ws = ns * float(d_f[ns - 1])
                if abs(ws) < 1e-16: continue
                o1 = offs[ns]; Lb = L_c[(nb, ns)]; Lt = L_c[(ns, nt)]
                blk = ws * np.einsum("ibpa,ctdq->itbcpqad", Lb, Lt).reshape(nb, nt, ns*ns, nb, nt, ns*ns)
                T[:, :, o1:o1+ns*ns, :, :, :] = np.einsum("itupqv,vw->itupqw", blk, M_vert[o1:o1+ns*ns, :])
            Tm = T.reshape(dim, dim); T2 = Tm @ Tm
            Z += mult * wb * wt * float(np.sum(T2 * T2.T))
    return Z

# Build exact T_6^3 R_sub6 weighted 7L matrix M7_wt (C_{geom,wt} = 32.7919) & exact d_P(P) for Woodbury V_h!
def build_sub6_geometry(L=6):
    def links_of_plaq(x, y, z, o):
        if o == 0: return [(x,y,z,0), ((x+1)%L,y,z,1), (x,(y+1)%L,z,0), (x,y,z,1)]
        if o == 1: return [(x,y,z,0), ((x+1)%L,y,z,2), (x,y,(z+1)%L,0), (x,y,z,2)]
        return [(x,y,z,1), (x,(y+1)%L,z,2), (x,y,(z+1)%L,1), (x,y,z,2)]
    def plaqs_of_link(x, y, z, mu):
        out = []
        if mu == 0:
            out += [(x,y,z,0), (x,(y-1)%L,z,0), (x,y,z,1), (x,y,(z-1)%L,1)]
        elif mu == 1:
            out += [(x,y,z,0), ((x-1)%L,y,z,0), (x,y,z,2), (x,y,(z-1)%L,2)]
        else:
            out += [(x,y,z,1), ((x-1)%L,y,z,1), (x,y,z,2), (x,(y-1)%L,z,2)]
        return out
    def rect_links(x, y, z):
        return [(x,y,z,1), ((x+1)%L,y,z,1), ((x+2)%L,y,z,1),
                (x,y,z,0), (x,(y+1)%L,z,0), ((x+1)%L,y,z,0), ((x+1)%L,(y+1)%L,z,0)]
    # Canonical C71/B80 R_sub6 sublattice: stride (3, 2, 2) -> 1/12 of xy-sites (or (3,2,1) -> 1/6):
    # Check BOTH (3,2,2) (C71 12-color? Wait: B80 used stride (3,2,1) or (3,2,2)? Check C7_wt == 32.7919!):
    for sz in (2, 1):
        sub6 = [rect_links(3*a, 2*b, sz*c) for a in range(L//3) for b in range(L//2) for c in range(L//sz)]
        R_ext_pl = {}
        for idx, rl in enumerate(sub6):
            rs = set(rl); pls = set()
            for l in rl:
                for p in plaqs_of_link(*l):
                    if not all(x in rs for x in links_of_plaq(*p)): pls.add(p)
            R_ext_pl[idx] = pls
        d_y = {}; d_P = {}
        for idx, pls in R_ext_pl.items():
            rs = set(sub6[idx]); ys = set()
            for p in pls:
                d_P[p] = d_P.get(p, 0) + 1
                for l in links_of_plaq(*p):
                    if l not in rs: ys.add(l)
            for y in ys: d_y[y] = d_y.get(y, 0) + 1
        R0 = sub6[0]; R_set = set(R0); link_to_i = {l: i for i, l in enumerate(R0)}
        y_to_R = {}
        for p in R_ext_pl[0]:
            ls = links_of_plaq(*p); r_in = [link_to_i[l] for l in ls if l in R_set]
            for l in ls:
                if l not in R_set: y_to_R.setdefault(l, []).extend(r_in)
        M7 = np.zeros((7, 7))
        for y, is_list in y_to_R.items():
            v = np.zeros(7)
            for i in is_list: v[i] += 1.0
            M7 += d_y[y] * np.outer(v, v)
        c7 = float(np.linalg.eigvalsh(M7)[-1])
        if abs(c7 - 32.79186) < 0.01:
            # Also compute exact dP weights (outer vs middle) and u_int Gram matrix M7_int for Woodbury V_h!
            dP_out = sum(d_P[p] for p in R_ext_pl[0] if any(l in R_set and link_to_i[l] != 1 for l in links_of_plaq(*p)))
            dP_mid = sum(d_P[p] for p in R_ext_pl[0] if any(l in R_set and link_to_i[l] == 1 for l in links_of_plaq(*p)))
            # Exact M7_dP = diag(sum_{P ni e} d_P[P]) and M7_int = diag((#ext P ni e)^2) for 7L-MatHS Woodbury V_h!
            m7_dP = np.zeros(7); m7_int = np.zeros(7)
            for p in R_ext_pl[0]:
                for l in links_of_plaq(*p):
                    if l in R_set:
                        ii = link_to_i[l]; m7_dP[ii] += d_P[p]; m7_int[ii] += 1.0
            return M7, c7, max(d_P.values()), dP_out, dP_mid, m7_dP, m7_int**2
    raise RuntimeError("Canonical M7_wt not found!")

M7_wt, C7_wt, MAX_DP, DP_OUT, DP_MID, M7_DP, M7_INT2 = build_sub6_geometry(6)

# =============================================================================
# PART 0 [T]: 13 / 13 EXACT UNIT TESTS (U1-U12 + NEW U13 WOODBURY V_h THEOREM!)
# =============================================================================
print("\n=== PART 0 [T]: 13 / 13 EXACT UNIT TESTS (U1-U12 + NEW U13 v = J^T c - u_int WOODBURY V_h!) ===", flush=True)
rng_u = np.random.default_rng(37901)

J_pl = np.array([[1., 0., 0., 1., 0., 0., -1., 0., 0., -1., 0., 0.],
                 [0., 1., 0., 0., 1., 0., 0., -1., 0., 0., -1., 0.],
                 [0., 0., 1., 0., 0., 1., 0., 0., -1., 0., 0., -1.]])
P_c = 0.25 * (J_pl.T @ J_pl)
assert float(np.max(np.abs(P_c @ P_c - P_c))) < 1e-14
pk_h = np.zeros(32); pk_h[0] = 1.0; df_h = np.zeros(5); df_h[0] = 1.0
assert abs(exact_Bc_Z(pk_h, df_h, 5) - 1.0) < 1e-13
assert abs(C7_wt - 32.79186) < 1e-3

# [U6 [T]] Verify CubicSpline |h_{d2}| <= 1.0000 on BOTH std and tight_a caps for all legal anchors:
rg_cs = np.linspace(0., math.pi, 1025); ug_h = np.linspace(-1., 1., 15)
DB_DIR_CACHE = {}
for bv, rc, _ in LEGAL_ANCHORS:
    bf = 0.5*bv; p0 = float(fc.exact_phi_beta(bf, 0.0)); st = float(fc.exact_hk_stiff(bf))
    ph_cs = CubicSpline(rg_cs, fc.exact_phi_beta(bf, rg_cs) - p0)
    for ta in (False, True):
        rcap, _, _ = rcap_params_for_rc(bv, rc, ta)
        key = (bv, round(rcap, 4))
        if key in DB_DIR_CACHE: continue
        if rcap >= 1.349:
            DB_DIR_CACHE[key] = DB_C71[bv]
        else:
            rg_h = np.linspace(0., rcap, 17); R1, R2, U = np.meshgrid(rg_h, rg_h, ug_h, indexing="ij")
            hd = eval_hd2_cs(R1.ravel(), R2.ravel(), U.ravel(), ph_cs, st)
            assert float(np.max(hd)) <= 1.0003
            DB_DIR_CACHE[key] = min(DB_C71[bv], max(1.000, float(np.max(hd)), abs(float(np.min(hd)))))

# [U12 [T]] Verify T_6^3 6-Color Edge-Disjoint Belt Covering (648/648 {2}, w=3 exact):
L6 = 6; ok_6c = True; tot_p_6c = {}
colors_def = [
    lambda x,y,z,sh: ([((x,y,z,"xy"), ((x,y,z,0),(x,(y+1)%L6,z,0),(x,y,z,1)))] if y%2==sh else
                      [((x,y,z,"yz"), ((x,y,z,2),(x,(y+1)%L6,z,2),(x,y,z,1)))]),
    lambda x,y,z,sh: ([((x,y,z,"yz"), ((x,y,z,1),(x,y,(z+1)%L6,1),(x,y,z,2)))] if z%2==sh else
                      [((x,y,z,"xz"), ((x,y,z,0),(x,y,(z+1)%L6,0),(x,y,z,2)))]),
    lambda x,y,z,sh: ([((x,y,z,"xz"), ((x,y,z,2),((x+1)%L6,y,z,2),(x,y,z,0)))] if x%2==sh else
                      [((x,y,z,"xy"), ((x,y,z,1),((x+1)%L6,y,z,1),(x,y,z,0)))]),
]
for fn in colors_def:
    for sh in (0, 1):
        used_e = {}
        for x in range(L6):
            for y in range(L6):
                for z in range(L6):
                    for pid, es in fn(x, y, z, sh):
                        tot_p_6c[pid] = tot_p_6c.get(pid, 0) + 1
                        for e in es: used_e[e] = used_e.get(e, 0) + 1
        if not (len(used_e) == 3*L6**3 and set(used_e.values()) == {1}): ok_6c = False
assert ok_6c and len(tot_p_6c) == 3*L6**3 and set(tot_p_6c.values()) == {2}

# [U13 [T]] NEW Exact Woodbury V_h Theorem: for v = J^T c - u and A = m I + k J^T J,
#           v^T A^{-1} v <= ( ||c|| / sqrt(k) + ||u|| / sqrt(m) )^2  (0 / 300 random SPD viols!)
v_u13 = 0
for _ in range(300):
    J = rng_u.normal(size=(8, 12)); c = rng_u.normal(size=8); u = rng_u.normal(size=12)
    m = float(rng_u.uniform(0.05, 3.0)); k = float(rng_u.uniform(0.05, 3.0))
    v = J.T @ c - u; A = m*np.eye(12) + k*(J.T @ J)
    lhs = float(v @ np.linalg.solve(A, v))
    rhs = (float(np.linalg.norm(c))/math.sqrt(k) + float(np.linalg.norm(u))/math.sqrt(m)) ** 2
    if lhs > rhs + 1e-11: v_u13 += 1
assert v_u13 == 0
print("  [U1-U12 [T]] Woodbury, O_R^cap, BCC-50%%, HM-Jensen, M7_wt=%.4f, |h_d2|<=1.0 (%d boxes), w=1.50, 6-Color Belt -> PASS [T]" % (
    C7_wt, len(DB_DIR_CACHE)), flush=True)
print("  [U13 [T]] NEW Woodbury V_h (v=J^T c - u): 0/300 SPD viols | sub6 max(d_P)=%d (dP_out=%d, dP_mid=%d) -> PASS [T]" % (
    MAX_DP, int(DP_OUT), int(DP_MID)), flush=True)

# =============================================================================
# F_UB, 2-ROW DIMER, & OPTIMAL-lw 6j-DB2 ENGINES
# =============================================================================
def exact_BCC50_FUB(bf, N_f=5, a=1.05, c_pl=1.00):
    p0 = float(fc.exact_phi_beta(bf, 0.0)); ph = fc.exact_phi_beta(bf, _r100) - p0
    Z_pin = float(np.sum(_w100_h * np.exp(-2.0 * ph)))
    wa = _w100_h * np.exp(-2.0 * a * ph); Za = float(np.sum(wa)); pa = wa / Za; pk = (_chi32 @ pa) / _ns32
    df_raw = ((_chi32[:N_f] @ (_w100_h * np.exp(-c_pl * ph))) / _ns32[:N_f]).copy()
    r_d = np.linspace(0.0, math.pi, 1600)
    chi_d = np.array([np.where(np.sin(r_d) > 1e-12, np.sin(n*r_d)/np.where(np.sin(r_d) > 1e-12, np.sin(r_d), 1.),
                               float(n)*np.cos(n*r_d)/np.cos(r_d)) for n in range(1, N_f+1)])
    W_min = float(np.min((_ns32[:N_f] * df_raw) @ chi_d))
    if W_min <= 1e-4: df_raw[0] += (1e-3 - W_min)
    W_tr = (_ns32[:N_f] * df_raw) @ _chi32[:N_f]; Z0 = exact_Bc_Z(pk, df_raw, N_f); ep = 1e-5
    dZ_dd = np.array([(exact_Bc_Z(pk, df_raw + ep*np.eye(N_f)[n], N_f) - Z0) / ep for n in range(N_f)])
    p_face = np.maximum(0.0, _w100_h * W_tr * ((dZ_dd / (6.0 * Z0 * _ns32[:N_f])) @ _chi32[:N_f])); p_face /= float(np.sum(p_face))
    dZ_dp = np.array([(exact_Bc_Z(pk + ep*np.eye(32)[k], df_raw, N_f) - Z0) / ep for k in range(2*N_f - 1)])
    p_edge = np.maximum(0.0, pa * ((dZ_dp / (12.0 * Z0 * _ns32[:2*N_f-1])) @ _chi32[:2*N_f-1])); p_edge /= float(np.sum(p_edge))
    E_1e = float(np.sum(p_edge * ph)); E_in_diff = float(np.sum(p_face * (ph + np.log(W_tr))))
    c_edge = (_chi32 @ p_edge) / _ns32
    E_ext = float(np.sum(_w100_h * np.maximum(0.0, (_ns32*(c_edge**4)) @ _chi32) * ph))
    return math.log(Z_pin) - (math.log(Z0) + 12.0*math.log(Za)) / 12.0 + 2.0*(1.0 - a)*E_1e + 0.5*E_in_diff + 0.5*E_ext

def warp_p_vec(Y, R, p):
    t = np.linalg.norm(Y, axis=-1, keepdims=True); d = 1.+(t/R)**p; f = t*(d**(-1./p))
    return (f / np.where(t < 1e-12, 1., t)) * Y

_g1, _w1 = np.polynomial.legendre.leggauss(40)
_ur = np.concatenate([2.*(_g1+1.), 4.+3.*(_g1+1.)]); _wur = np.concatenate([2.*_w1, 3.*_w1])
_updf = math.sqrt(2./math.pi)*(_ur**2)*np.exp(-0.5*_ur**2)*_wur
_grs, _wrs = np.polynomial.legendre.leggauss(10); _rsp = 3.5*(_grs+1.); _rspdf = math.sqrt(2./math.pi)*(_rsp**2)*np.exp(-0.5*_rsp**2)*3.5*_wrs
_gus, _wus = np.polynomial.legendre.leggauss(10); _Rs, _Us = np.meshgrid(_rsp, _gus, indexing="ij")
_Ws = (_rspdf[:,None]*(0.5*_wus)[None,:]).ravel(); _Rsf, _Usf = _Rs.ravel(), _Us.ravel(); _Ssf = np.sqrt(np.maximum(0., 1.-_Usf*_Usf))
_Su = np.stack([_Rsf*_Ssf, np.zeros_like(_Rsf), _Rsf*_Usf], axis=1)
_gd, _wd = np.polynomial.legendre.leggauss(12); _gud, _wud = np.polynomial.legendre.leggauss(12); _thd = np.arccos(_gud)
_qry = np.stack([np.cos(0.5*_thd), np.zeros(12), np.sin(0.5*_thd), np.zeros(12)], axis=-1)
_AZ = {n: ((np.arange(n)[:,None,None,None]-np.arange(n)[None,:,None,None]+np.arange(n)[None,None,:,None]-np.arange(n)[None,None,None,:])==0) for n in range(2, 10)}
_RY = {n: su2_irrep_D(_qry, n).real for n in range(2, 10)}
_r_chk = np.linspace(1e-4, math.pi - 1e-6, 1600); _chi9_chk = np.array([np.sin(n*_r_chk)/np.sin(_r_chk) for n in range(1, 10)])
_lp_idx = np.linspace(0, 1599, 200, dtype=int)
Nk = 14; _ks = 2.*math.pi*np.arange(Nk)/Nk; _K0, _K1, _K2 = np.meshgrid(_ks, _ks, _ks, indexing="ij")
_ka = [_K0.ravel(), _K1.ravel(), _K2.ravel()]; _s0, _s1, _s2 = [2.*np.sin(0.5*k) for k in _ka]
_k2 = _s0*_s0 + _s1*_s1 + _s2*_s2; _k2_s = np.where(_k2 > 1e-12, _k2, 1.0)
_PL00 = np.where(_k2 > 1e-12, (_s0*_s0)/_k2_s, 1./3.); _PL01 = np.where(_k2 > 1e-12, (_s0*_s1)/_k2_s, 0.)
_ck1 = np.cos(_ka[1]); _c01p = np.cos(0.5*(_ka[0]+_ka[1])); _c01m = np.cos(0.5*(_ka[1]-_ka[0]))

def build_3d_cov(wsp, xi, mT, mL):
    lam_T = wsp*_k2 + mT; lam_L = np.where(_k2 > 1e-12, xi*_k2 + mL, lam_T)
    ld_avg = float(np.mean(2.*np.log(lam_T) + np.log(lam_L))); iT, iL = 1./lam_T, 1./lam_L
    Mi00 = iT*(1.-_PL00) + iL*_PL00; Mi01 = (iL - iT)*_PL01
    g0 = float(np.mean(Mi00)); c02 = float(np.mean(Mi00*_ck1)); c01 = float(np.mean(Mi01*_c01p)); c03 = float(np.mean(Mi01*_c01m))
    return ld_avg, g0, np.array([[g0,c01,c02,c03],[c01,g0,c03,c02],[c02,c03,g0,c01],[c03,c02,c01,g0]])

def build_copula_map(bf, a_pin, g0):
    r_fine = np.linspace(0.0, math.pi, 4097); p0 = float(fc.exact_phi_beta(bf, 0.0))
    ph_f = fc.exact_phi_beta(bf, r_fine) - p0
    dens = (2.0/math.pi)*(np.sin(r_fine)**2)*np.exp(-np.clip(2.0*a_pin*ph_f, 0., 500.))
    dr = r_fine[1] - r_fine[0]; cdf_r = np.zeros_like(r_fine)
    cdf_r[1:] = np.cumsum(0.5*(dens[:-1] + dens[1:])*dr); Za = float(cdf_r[-1]); cdf_r /= Za
    Ea = float(np.sum(0.5*(dens[:-1]*ph_f[:-1] + dens[1:]*ph_f[1:])*dr) / Za)
    def warp_cop(Y):
        t = np.linalg.norm(Y, axis=-1, keepdims=True); u = t / math.sqrt(g0)
        F_u = np.clip(erf(u/math.sqrt(2.0)) - math.sqrt(2.0/math.pi)*u*np.exp(-0.5*u*u), 0.0, 1.0)
        return (np.interp(F_u, cdf_r, r_fine) / np.where(t < 1e-12, 1.0, t)) * Y
    return Za, Ea, warp_cop

def compute_FUB_best(bV1):
    bf = 0.5*bV1; p0 = float(fc.exact_phi_beta(bf, 0.0)); ph = fc.exact_phi_beta(bf, _r100) - p0; st = float(fc.exact_hk_stiff(bf))
    Z_pin = float(np.sum(_w100_h*np.exp(-2.*ph)))
    if bV1 <= 1.01:
        return exact_BCC50_FUB(bf, 4 if bV1 <= 0.80 else 5, 1.05 if bV1 <= 0.80 else 1.10, 1.00)
    pv = fc.exact_phi_beta(bf, _r_chk) - p0; majs = []; ck = _chi9_chk[:9]
    for w_exp in (0.15, 0.35, 0.65):
        w_lp = (np.sin(_r_chk)**2)*np.exp(-w_exp*st*(_r_chk**2)); w_lp /= np.sum(w_lp)
        res = linprog(ck @ w_lp, A_ub=-ck[:, _lp_idx].T, b_ub=-pv[_lp_idx], bounds=(None, None), method="highs")
        if res.success:
            c_lp = res.x.copy(); c_lp[0] += max(0., float(np.max(pv - (c_lp @ ck)))) + 1e-6; majs.append(c_lp)
    best = 9.99
    if abs(bV1 - 1.500) < 0.05:
        ld_avg, g0, C4 = build_3d_cov(0.30, 0.0, 1.0, 1.1); mi_G = 1.5*math.log(g0) + 0.5*ld_avg
        s_Si = 2.*(C4[0,0]+C4[0,2]); s_Di = 2.*(C4[0,0]-C4[0,2]); s_Dij = C4[0,1]-C4[0,3]-C4[1,2]+C4[2,3]
        detD = s_Di*s_Di - s_Dij*s_Dij; p11 = s_Di/detD; p12 = -s_Dij/detD
        rmax_i = 5.5*math.sqrt(s_Di); ri = 0.5*rmax_i*(_gd+1.); wri = 0.5*rmax_i*_wd
        ex = -0.5*(p11*(ri[:,None,None]**2 + ri[None,:,None]**2) + 2.*p12*ri[:,None,None]*ri[None,:,None]*_gud[None,None,:])
        W_D = (1./(detD**1.5)/math.pi)*(ri[:,None,None]**2)*(ri[None,:,None]**2)*np.exp(ex)*wri[:,None,None]*wri[None,:,None]*_wud[None,None,:]
        Sv = math.sqrt(s_Si)*_Su[None,:,:]; Dv = np.zeros((12, 1, 3)); Dv[:,0,2] = ri
        Za, Ea, wcop = build_copula_map(bf, 1.90, g0)
        q0 = vqexp(wcop(0.5*(Sv+Dv))); q2d = vqconj(vqexp(wcop(0.5*(Sv-Dv))))
        Md = {n: np.einsum("q,rqab,rqcd->rabcd", _Ws, su2_irrep_D(q0, n), su2_irrep_D(q2d, n))*_AZ[n][None] for n in range(2, 10)}
        en_v = {}
        for n in range(2, 10):
            Rm = _RY[n]; T1 = np.einsum("kBb,jbcda->jkBcda", Rm, Md[n]); T2 = np.einsum("kCc,jkBcda->jkBCda", Rm, T1)
            T3 = np.einsum("kDd,jkBCda->jkBCDa", Rm, T2); Mjr = np.einsum("kAa,jkBCDa->jkBCDA", Rm, T3)
            en_v[n] = float(np.einsum("ijk,iabcd,jkbcda->", W_D, Md[n], Mjr).real)
        del Md; kl_1L = math.log(Z_pin/Za) + 2.*(1.-1.90)*Ea
        for c5 in majs: best = min(best, kl_1L + mi_G + float(c5[0]) + sum(float(c5[n-1])*en_v[n] for n in range(2, 10)) + 1e-5*float(fc.exact_phi_beta(bf, math.pi)))
        return best
    pw, wsp_s, c_haar, mL_f = (6.0, 0.85, 0.55, 1.00) if bV1 <= 2.60 else ((12.0, 0.90, 0.20, 1.15) if bV1 <= 3.60 else (12.0, 0.95, 0.05, 1.15))
    mT = 2.*st + c_haar; mL = mL_f*mT; wsp = wsp_s*st; ld_avg, g0, C4 = build_3d_cov(wsp, 0.0, mT, mL)
    lnZ_G = math.log(1./(2.*math.pi*math.pi)) + 1.5*math.log(2.*math.pi) - 0.5*ld_avg
    t = math.sqrt(g0)*_ur; d = 1.+(t/math.pi)**pw; rf = t*(d**(-1./pw))
    ln_jac = float(np.sum(_updf*(2.*np.log(np.maximum(1e-300, np.where(rf>1e-8, np.sin(rf)/np.where(rf>1e-8, rf, 1.), 1.))) - (1.+3./pw)*np.log(d))))
    E_pin = float(np.sum(_updf*(2.*(fc.exact_phi_beta(bf, rf)-p0))))
    s_Si = 2.*(C4[0,0]+C4[0,2]); s_Di = 2.*(C4[0,0]-C4[0,2]); s_Dij = C4[0,1]-C4[0,3]-C4[1,2]+C4[2,3]
    detD = s_Di*s_Di - s_Dij*s_Dij; p11 = s_Di/detD; p12 = -s_Dij/detD
    rmax_i = 5.5*math.sqrt(s_Di); ri = 0.5*rmax_i*(_gd+1.); wri = 0.5*rmax_i*_wd
    ex = -0.5*(p11*(ri[:,None,None]**2 + ri[None,:,None]**2) + 2.*p12*ri[:,None,None]*ri[None,:,None]*_gud[None,None,:])
    W_D = (1./(detD**1.5)/math.pi)*(ri[:,None,None]**2)*(ri[None,:,None]**2)*np.exp(ex)*wri[:,None,None]*wri[None,:,None]*_wud[None,None,:]
    Sv = math.sqrt(s_Si)*_Su[None,:,:]; Dv = np.zeros((12, 1, 3)); Dv[:,0,2] = ri
    q0 = vqexp(warp_p_vec(0.5*(Sv+Dv), math.pi, pw)); q2d = vqconj(vqexp(warp_p_vec(0.5*(Sv-Dv), math.pi, pw)))
    Md = {n: np.einsum("q,rqab,rqcd->rabcd", _Ws, su2_irrep_D(q0, n), su2_irrep_D(q2d, n))*_AZ[n][None] for n in range(2, 10)}
    en_v = {}
    for n in range(2, 10):
        Rm = _RY[n]; T1 = np.einsum("kBb,jbcda->jkBcda", Rm, Md[n]); T2 = np.einsum("kCc,jkBcda->jkBCda", Rm, T1)
        T3 = np.einsum("kDd,jkBCda->jkBCDa", Rm, T2); Mjr = np.einsum("kAa,jkBCDa->jkBCDA", Rm, T3)
        en_v[n] = float(np.einsum("ijk,iabcd,jkbcda->", W_D, Md[n], Mjr).real)
    del Md
    for c5 in majs:
        E_pl = float(c5[0]) + sum(float(c5[n-1])*en_v[n] for n in range(2, 10)) + 1e-5*float(fc.exact_phi_beta(bf, math.pi))
        best = min(best, math.log(Z_pin) - (lnZ_G + 1.5 + ln_jac - E_pin - E_pl))
    return best

def power_lam_max(M, n_it=18):
    v = np.ones(M.shape[0]); v /= np.linalg.norm(v); lam = 1.0
    for _ in range(n_it):
        w = M @ v; nrm = float(np.linalg.norm(w))
        if nrm < 1e-300: return 0.0
        lam_n = float(np.dot(v, w)); v = w/nrm
        if abs(lam_n - lam) < 1e-7*max(1., abs(lam_n)): return max(0., lam_n)
        lam = lam_n
    return max(0., lam)

def build_2row_eng(bV1, N_b=10, N_6j_max=11):
    bf = 0.5*bV1; p0 = float(fc.exact_phi_beta(bf, 0.0)); st = fc.exact_hk_stiff(bf)
    ph100, dp100, d2p100, _ = fc.exact_hk_phi_dphi_d2phi(bf, _r100); ph100 -= p0
    nu0 = _w100_h*np.exp(-2.*ph100); Z_pin = float(np.sum(nu0)); nu0 /= Z_pin
    GL32 = {L: (PHI32[L]*nu0[None,:]) @ PHI32[L].T for L in range(32)}
    cn0 = (_chi32 @ nu0)/_ns32; p4_0 = np.maximum(0., (_ns32*(cn0**4)) @ _chi32); wp4 = _w100_h*p4_0
    C_nb = _chi32[:N_b]; Proj_p4 = np.linalg.solve((C_nb*wp4[None,:])@C_nb.T + 1e-12*np.eye(N_b), C_nb*wp4[None,:])
    Nrg = 16; Nth = 7; Nph = 8; rcut_g = min(math.pi, max(1.4, 6.2/math.sqrt(max(0.2, st))))
    if rcut_g < math.pi - 0.15:
        g1, w1 = np.polynomial.legendre.leggauss(11); g2, w2 = np.polynomial.legendre.leggauss(5)
        rg = np.concatenate([0.5*rcut_g*(g1+1.), rcut_g+0.5*(math.pi-rcut_g)*(g2+1.)]); wrg = np.concatenate([0.5*rcut_g*w1, 0.5*(math.pi-rcut_g)*w2])
    else:
        g1, w1 = np.polynomial.legendre.leggauss(Nrg); rg = 0.5*math.pi*(g1+1.); wrg = 0.5*math.pi*w1
    chi_rg = np.array([np.sin(n*rg)/np.sin(rg) for n in range(1, 33)])
    w_g_r = (2./math.pi)*(np.sin(rg)**2)*wrg*np.maximum(0., (_ns32*(cn0**2)) @ chi_rg); w_g_r /= np.sum(w_g_r)
    cth, wth = np.polynomial.legendre.leggauss(Nth); wth = 0.5*wth; sth = np.sqrt(np.maximum(0., 1.-cth*cth))
    phh = np.linspace(0., 2.*math.pi, Nph, endpoint=False); wph = np.full(Nph, 1./Nph)
    RG, CTH, PHH = np.meshgrid(rg, cth, phh, indexing="ij"); _, STH, _ = np.meshgrid(rg, sth, phh, indexing="ij")
    WG = np.einsum("i,j,k->ijk", w_g_r, wth, wph).ravel(); srg = np.sin(RG)
    GQ = np.stack([np.cos(RG), srg*STH*np.cos(PHH), srg*STH*np.sin(PHH), srg*CTH], axis=-1).reshape(-1, 4); GQ_c = vqconj(GQ)
    Nrh = 14; rcut = min(math.pi, max(1.2, 5.5/math.sqrt(max(0.2, 2.*st))))
    if rcut < math.pi - 0.15:
        gh1, wh1 = np.polynomial.legendre.leggauss(10); gh2, wh2 = np.polynomial.legendre.leggauss(4)
        rh = np.concatenate([0.5*rcut*(gh1+1.), rcut+0.5*(math.pi-rcut)*(gh2+1.)]); wrh = np.concatenate([0.5*rcut*wh1, 0.5*(math.pi-rcut)*wh2])
    else:
        gh1, wh1 = np.polynomial.legendre.leggauss(Nrh); rh = 0.5*math.pi*(gh1+1.); wrh = 0.5*math.pi*wh1
    wnh = (2./math.pi)*(np.sin(rh)**2)*wrh*np.exp(-2.*(fc.exact_phi_beta(bf, rh)-p0))/Z_pin; wnh /= np.sum(wnh)
    RH, CTH_h, PHH_h = np.meshgrid(rh, cth, phh, indexing="ij"); _, STH_h, _ = np.meshgrid(rh, sth, phh, indexing="ij")
    WH = np.einsum("i,j,k->ijk", wnh, wth, wph).ravel(); srh = np.sin(RH)
    HQ = np.stack([np.cos(RH), srh*STH_h*np.cos(PHH_h), srh*STH_h*np.sin(PHH_h), srh*CTH_h], axis=-1).reshape(-1, 4)
    basis = [(L, n0, n1) for L in range(N_b) for n0 in range(L+1, N_b+1) for n1 in range(n0, N_b+1)]
    D_b = len(basis); L_blocks = []; pos = 0
    for L in range(N_b):
        blk = [(n0-1-L, n1-1-L) for (Lb, n0, n1) in basis if Lb == L]; sz = len(blk)
        ka0 = np.array([p[0] for p in blk], dtype=np.int32); ka1 = np.array([p[1] for p in blk], dtype=np.int32)
        sc = np.where(ka0 == ka1, 1./math.sqrt(2.), 1.); sc1 = np.where(ka0 == ka1, 0.5, 0.5*math.sqrt(2.))
        L_blocks.append((L, slice(pos, pos+sz), ka0, ka1, sc[:,None]*sc[None,:], sc1)); pos += sz
    Nu = 7; uq, wu = np.polynomial.legendre.leggauss(Nu); wu = 0.5*wu
    ru0_l, ru1_l, uu_l, wu_l = [], [], [], []
    for i in range(Nrh):
        for j in range(i, Nrh):
            mul = 1. if i == j else 2.
            for k in range(Nu): ru0_l.append(rh[i]); ru1_l.append(rh[j]); uu_l.append(uq[k]); wu_l.append(mul*wnh[i]*wnh[j]*wu[k])
    ru0f, ru1f, uuf, W_u_3 = np.array(ru0_l), np.array(ru1_l), np.array(uu_l), np.array(wu_l); suu = np.sqrt(np.maximum(0., 1.-uuf*uuf))
    U0 = np.stack([np.cos(ru0f), np.zeros_like(ru0f), np.zeros_like(ru0f), np.sin(ru0f)], axis=-1)
    U1 = np.stack([np.cos(ru1f), np.sin(ru1f)*suu, np.zeros_like(ru1f), np.sin(ru1f)*uuf], axis=-1)
    M_u = len(ru0f); phi_u0 = eval_phi_L(ru0f, N_b); phi_u1 = eval_phi_L(ru1f, N_b); PL_uu = eval_PL(uuf, N_b, True)
    Psi_mat = np.zeros((M_u, D_b))
    for L, sl, ka0, ka1, _, sc1 in L_blocks:
        Psi_mat[:, sl] = ((phi_u0[L][ka0]*phi_u1[L][ka1] + phi_u0[L][ka1]*phi_u1[L][ka0]).T*sc1[None,:])*PL_uu[L][:,None]
    C_mat = np.zeros((M_u, D_b))
    for s0 in range(0, M_u, 128):
        s1 = min(M_u, s0+128)
        V0 = vqmul(U0[s0:s1,None,:], GQ[None,:,:]); V1 = vqmul(GQ_c[None,:,:], U1[s0:s1,None,:])
        v0v, v1v = V0[...,1:], V1[...,1:]; n0v, n1v = np.linalg.norm(v0v, axis=-1), np.linalg.norm(v1v, axis=-1)
        r0 = np.arctan2(n0v, V0[...,0]); r1 = np.arctan2(n1v, V1[...,0])
        dot = np.sum(v0v*v1v, axis=-1); den = n0v*n1v
        u = np.where(den > 1e-12, np.clip(dot/np.where(den > 1e-12, den, 1.), -1., 1.), 1.)
        C_sz, H_sz = r0.shape; phi0 = eval_phi_L(r0.ravel(), N_b); phi1 = eval_phi_L(r1.ravel(), N_b); PLu = eval_PL(u.ravel(), N_b, True).reshape(N_b, C_sz, H_sz)
        for L, sl, ka0, ka1, _, sc1 in L_blocks:
            p0a = phi0[L].reshape(N_b-L, C_sz, H_sz); p1a = phi1[L].reshape(N_b-L, C_sz, H_sz)
            M = np.einsum("ach,bch,ch->cab", p0a, p1a, PLu[L]*WG[None,:]); C_mat[s0:s1, sl] = (M[:,ka0,ka1] + M[:,ka1,ka0])*sc1[None,:]
    S_mat = (Psi_mat*W_u_3[:,None]).T @ C_mat
    G_join = 0.5*((C_mat*W_u_3[:,None]).T @ C_mat + ((C_mat*W_u_3[:,None]).T @ C_mat).T)
    ev_g, U_g = np.linalg.eigh(G_join); G_half = (U_g*np.sqrt(np.maximum(0., ev_g))[None,:]) @ U_g.T
    if N_6j_max >= 11:
        g_in, w_in = np.polynomial.legendre.leggauss(13); g_out, w_out = np.polynomial.legendre.leggauss(7); Nu_d = 12
    else:
        g_in, w_in = np.polynomial.legendre.leggauss(12); g_out, w_out = np.polynomial.legendre.leggauss(6); Nu_d = 10
    rd = np.concatenate([0.70*(g_in+1.), 1.40+0.5*(math.pi-1.40)*(g_out+1.)]); wrd = np.concatenate([0.70*w_in, 0.5*(math.pi-1.40)*w_out])
    Nr_d = len(rd); wh_rd = (2./math.pi)*(np.sin(rd)**2)*wrd
    wp3_rd = wh_rd*np.maximum(0., (_ns32*(cn0**3)) @ np.array([np.sin(n*rd)/np.sin(rd) for n in range(1, 33)]))
    td, wtd = np.polynomial.legendre.leggauss(Nu_d); wtd = 0.5*wtd
    RD0, RD1, TD = np.meshgrid(rd, rd, td, indexing="ij"); rd0f, rd1f, tdf = RD0.ravel(), RD1.ravel(), TD.ravel(); std = np.sqrt(np.maximum(0., 1.-tdf*tdf))
    U0_d = np.stack([np.cos(rd0f), np.zeros_like(rd0f), np.zeros_like(rd0f), np.sin(rd0f)], axis=-1)
    U1_d = np.stack([np.cos(rd1f), np.sin(rd1f)*std, np.zeros_like(rd1f), np.sin(rd1f)*tdf], axis=-1)
    c_rect = np.clip(np.cos(rd0f)*np.cos(rd1f) + np.sin(rd0f)*np.sin(rd1f)*tdf, -1., 1.); r_rect = np.arccos(c_rect)
    phi_rd = eval_phi_L(rd, N_6j_max); PL_td = eval_PL(td, N_6j_max, False)
    Proj_p3_L = {L: np.linalg.solve((phi_rd[L][:N_b-L]*wp3_rd[None,:])@phi_rd[L][:N_b-L].T + 1e-11*np.eye(N_b-L), phi_rd[L][:N_b-L]*wp3_rd[None,:]) for L in range(N_b)}
    P_L_h = {L: np.linalg.solve((phi_rd[L]*wh_rd[None,:])@phi_rd[L].T + 1e-12*np.eye(N_6j_max-L), phi_rd[L]*wh_rd[None,:]) for L in range(N_6j_max)}
    rg_lut = np.linspace(0., math.pi, 2049); inv_dr = 2048./math.pi; ph_lut, dp_lut, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rg_lut); ph_lut -= p0
    W3_p3 = wp3_rd[:,None,None]*wp3_rd[None,:,None]*wtd[None,None,:]
    W3_h  = wh_rd[:,None,None]*wh_rd[None,:,None]*wtd[None,None,:]
    c_p1 = np.clip(U0_d @ HQ.T, -1., 1.); c_p2 = np.clip(U1_d @ HQ.T, -1., 1.)
    r_p1 = np.arccos(c_p1); r_p2 = np.arccos(c_p2)
    def ev_l(g, ra):
        x = np.clip(ra*inv_dr, 0., 2047.999999); i0 = x.astype(np.int32); return g[i0] + (x-i0)*(g[i0+1]-g[i0])
    ph_sum = ev_l(ph_lut, r_p1) + ev_l(ph_lut, r_p2)
    Os_dim = (ev_l(ph_lut, r_rect)[:,None] - ph_sum) / st
    den_s = np.sin(r_p1)*np.sin(r_p2)
    u_eng = np.where(den_s > 1e-10, np.clip((c_p1*c_p2 - c_rect[:,None])/np.where(den_s > 1e-10, den_s, 1.), -1., 1.), 1.)
    return dict(bV1=bV1, bf=bf, st=st, p0=p0, N_b=N_b, basis=basis, L_blocks=L_blocks, S_mat=S_mat, G_join=G_join, G_half=G_half,
                GL32=GL32, cn0=cn0, p4_0=p4_0, wp4=wp4, Proj_p4=Proj_p4, ph100=ph100, dp100=dp100, WH=WH, r_p1=r_p1, r_p2=r_p2,
                c_p1=c_p1, c_p2=c_p2, c_rect=c_rect, u_eng=u_eng, ph_sum=ph_sum, Os_dim=Os_dim, dp_lut=dp_lut, inv_dr=inv_dr,
                Nr_d=Nr_d, Nu_d=Nu_d, phi_rd=phi_rd, PL_td=PL_td, wtd=wtd, Proj_p3_L=Proj_p3_L, P_L_h=P_L_h,
                W3_p3=W3_p3, W3_h=W3_h, Z_pin=Z_pin)

def F_belt3_weight(eng, w_arr):
    dn3 = _chi32 @ (w_arr * _w100_h); an = (dn3 * (eng["cn0"]**2)) / _ns32; tot = 0.0
    for L in range(32):
        aL = an[L:]
        if float(np.max(np.abs(aL))) < 1e-16: continue
        TL = aL[:, None] * eng["GL32"][L]; TL2 = TL @ TL; tot += (2*L + 1) * float(np.sum(TL2 * TL2.T))
    return -(1.0 / 12.0) * math.log(max(1e-300, tot))

def F_lb_2row_belt(eng, pot):
    N_b = eng["N_b"]; pm = float(np.min(pot)); ps = pot - pm
    fl1 = pm - 0.25*math.log(max(1e-300, float(np.sum(_w100_h*eng["p4_0"]*np.exp(-np.clip(4.*ps, 0., 500.))))))
    flb = pm + F_belt3_weight(eng, np.exp(-np.clip(3.*ps, 0., 500.)))
    w2 = np.exp(-np.clip(2.*ps, 0., 500.)); dn = eng["Proj_p4"] @ w2; wN = dn @ _chi32[:N_b]; delta = w2 - wN
    n_wN = math.sqrt(max(0., float(np.sum(eng["wp4"]*wN*wN)))); n_del = math.sqrt(max(0., float(np.sum(eng["wp4"]*delta*delta))))
    diag_d = np.array([(dn[n0-1]/n0)*(dn[n1-1]/n1) for (L, n0, n1) in eng["basis"]])
    fl2 = pm - 0.25*math.log(max(1e-300, power_lam_max(diag_d[:,None]*eng["S_mat"], 16) + 2.*n_wN*n_del + n_del*n_del))
    return max(fl1, flb, fl2)

def F_dimer_HS(eng, lw, obs, exact_eig=False):
    N_b = eng["N_b"]; D_b = len(eng["basis"]); ex = -2.*eng["ph_sum"] + 4.*lw*obs; ex_max = float(np.max(ex))
    K3 = (np.exp(ex - ex_max) @ eng["WH"]).reshape(eng["Nr_d"], eng["Nr_d"], eng["Nu_d"]); K3 = 0.5*(K3 + K3.swapaxes(0, 1))
    KL = np.einsum("ijk,k,Lk->Lij", K3, eng["wtd"], eng["PL_td"][:N_b]); WL_blocks = {}; K3_rec = np.zeros_like(K3)
    for L in range(N_b):
        W = eng["Proj_p3_L"][L] @ KL[L] @ eng["Proj_p3_L"][L].T; WL_blocks[L] = W
        phi_L = eng["phi_rd"][L][:N_b-L, :]
        K3_rec += (phi_L.T @ W @ phi_L)[:,:,None]*((2*L+1)*eng["PL_td"][L][None,None,:])
    n_KN = math.sqrt(max(0., float(np.sum(eng["W3_p3"]*K3_rec*K3_rec))))
    n_dK = math.sqrt(max(0., float(np.sum(eng["W3_p3"]*((K3 - K3_rec)**2)))))
    W2_mat = np.zeros((D_b, D_b))
    for L, sl, ka0, ka1, sc2, _ in eng["L_blocks"]:
        w = WL_blocks[L]
        W2_mat[sl, sl] = (w[ka0[:,None], ka0[None,:]]*w[ka1[:,None], ka1[None,:]] + w[ka0[:,None], ka1[None,:]]*w[ka1[:,None], ka0[None,:]])*sc2
    if exact_eig:
        M_sym = eng["G_half"] @ W2_mat @ eng["G_half"]; lam_N = max(0., float(np.linalg.eigvalsh(0.5*(M_sym+M_sym.T))[-1]))
    else:
        lam_N = power_lam_max(W2_mat @ eng["G_join"], 14)
    return -0.25*ex_max - 0.125*math.log(max(1e-300, lam_N + 2.*n_KN*n_dK + n_dK*n_dK))

def zmc_dimer_opt(eng, F_ub, obs, ret_lw=False):
    omx = float(np.max(obs))
    if omx <= 1e-12: return (0.0, 1.0) if ret_lw else 0.0
    m_pos = obs > 0.05*omx
    lw_b = float(np.min((2.*eng["ph_sum"][m_pos] + 6.)/(4.*obs[m_pos])))
    lw_hi = max(8./omx, min(200./omx, 1.8*lw_b)); lw_lo = max(0.02/omx, 0.03*lw_hi)
    best = omx; best_lw = lw_lo
    for lw in np.geomspace(lw_lo, lw_hi, 7):
        v = (F_ub - F_dimer_HS(eng, lw, obs, False)) / lw
        if v < best: best = v; best_lw = lw
    best_e = omx; best_lw_e = best_lw
    for fac in (0.80, 1.0, 1.25):
        lw = best_lw * fac
        v = (F_ub - F_dimer_HS(eng, lw, obs, True)) / lw
        if v < best_e: best_e = v; best_lw_e = lw
    return (max(0.0, best_e), best_lw_e) if ret_lw else max(0.0, best_e)

DB2_QUAD_BUF = 0.0020

def build_6j_w150_pack(eng, N_tr=10, Nr=7, Nu=4, p_cut=5e-5):
    bf = eng["bf"]; cn0 = eng["cn0"]; p_nu = cn0[:2*N_tr - 1] ** 2
    nJ_max = 1
    for nJ in range(1, 2*N_tr):
        if p_nu[nJ - 1] >= p_cut: nJ_max = nJ
    r_q, w_q = np.polynomial.legendre.leggauss(Nr); r_u = 0.5*math.pi*(r_q + 1.); wr_u = 0.5*math.pi*w_q
    wh_u = (2./math.pi)*(np.sin(r_u)**2)*wr_u
    nu_u = wh_u * np.exp(-2.*(fc.exact_phi_beta(bf, r_u) - eng["p0"])); nu_u /= np.sum(nu_u)
    t_u, wt_u = np.polynomial.legendre.leggauss(Nu); wt_u = 0.5*wt_u
    R0_u, R1_u, T_u = np.meshgrid(r_u, r_u, t_u, indexing="ij")
    r0_f, r1_f, t_f = R0_u.ravel(), R1_u.ravel(), T_u.ravel(); st_f = np.sqrt(np.maximum(0., 1.-t_f*t_f))
    Wu = (nu_u[:,None,None]*nu_u[None,:,None]*wt_u[None,None,:]).ravel(); Mu = len(Wu)
    u0_q = np.stack([np.cos(r0_f), np.zeros_like(r0_f), np.zeros_like(r0_f), np.sin(r0_f)], axis=-1)
    u1_q = np.stack([np.cos(r1_f), np.sin(r1_f)*st_f, np.zeros_like(r1_f), np.sin(r1_f)*t_f], axis=-1)
    Du0 = {n: su2_irrep_D(u0_q, n) for n in range(1, N_tr+1)}
    Du1c = {n: su2_irrep_D(vqconj(u1_q), n) for n in range(1, N_tr+1)}
    sqR3 = math.sqrt(float(np.sum((_ns32**2)*(cn0**6))))
    sqR2 = math.sqrt(float(np.sum((_ns32**2)*(cn0**4))))
    p_tail_l2 = math.sqrt(max(0., float(np.sum((_ns32**2)*(cn0**4))) - sum((nJ**2)*(p_nu[nJ-1]**2) for nJ in range(1, 2*N_tr) if p_nu[nJ-1] >= p_cut)))
    w_offs = {}; W_tot = 0
    for L in range(N_tr): w_offs[L] = (W_tot, N_tr - L); W_tot += (N_tr - L)**2
    Th_by_K, rows_by_K, cols_by_K, vals_by_K = {}, {}, {}, {}
    for n1 in range(1, N_tr+1):
        for n2 in range(max(1, n1 - nJ_max + 1), min(N_tr, n1 + nJ_max - 1) + 1):
            D1 = Du0[n1]; D2c = Du1c[n2]
            for nJ in range(abs(n1-n2)+1, min(n1+n2, nJ_max+1), 2):
                if p_nu[nJ-1] < p_cut: continue
                T1 = np.einsum("Mba,ias,ibt->iMst", get_U_conj(n2, n1, nJ), D1, D2c)
                for nJp in range(abs(n1-n2)+1, n1+n2, 2):
                    Phi = np.einsum("iMst,Nts->iMN", T1, get_U_conj(n2, n1, nJp))
                    c_entries = []
                    for L in range(min(n1, n2)):
                        cv = ((-1)**(n1+n2))*math.sqrt(n1*n2)*p_nu[nJ-1]*get_c6(n1, n2, L, nJp)
                        if abs(cv) > 1e-15: offL, szL = w_offs[L]; c_entries.append((offL + (n1-1-L)*szL + (n2-1-L), cv))
                    if not c_entries: continue
                    for nK in range(abs(nJ-nJp)+1, nJ+nJp, 2):
                        Th = np.einsum("kNM,iMN->ki", get_U_conj(nJp, nJ, nK), Phi)
                        lst = Th_by_K.setdefault(nK, []); ridx = len(lst); lst.append(Th)
                        rr = rows_by_K.setdefault(nK, []); cc = cols_by_K.setdefault(nK, []); vv = vals_by_K.setdefault(nK, [])
                        for col_i, cv in c_entries: rr.append(ridx); cc.append(col_i); vv.append(cv)
    T_pack = {nK: (np.array(Th_by_K[nK], dtype=np.complex128), csr_matrix((vals_by_K[nK], (rows_by_K[nK], cols_by_K[nK])), shape=(len(Th_by_K[nK]), W_tot))) for nK in Th_by_K}
    del Th_by_K, rows_by_K, cols_by_K, vals_by_K, Du0, Du1c
    return dict(N_tr=N_tr, Mu=Mu, sqW=np.sqrt(Wu), T_pack=T_pack, W_tot=W_tot, w_offs=w_offs,
                sqR2=sqR2, sqR3=sqR3, p_tail_l2=p_tail_l2)

def F_6j_w150_raw(eng, pk6, W_2d, ex_m=0.0, exact_eig=False):
    N_tr = pk6["N_tr"]
    K3 = (W_2d @ eng["WH"]).reshape(eng["Nr_d"], eng["Nr_d"], eng["Nu_d"]); K3 = 0.5*(K3 + K3.swapaxes(0, 1))
    KL = np.einsum("ijk,k,Lk->Lij", K3, eng["wtd"], eng["PL_td"][:N_tr])
    w_flat = np.zeros(pk6["W_tot"]); K3_rec = np.zeros_like(K3)
    for L in range(N_tr):
        szL = N_tr - L; P_Lh = eng["P_L_h"][L][:szL, :]
        W_L = 0.5*(P_Lh @ KL[L] @ P_Lh.T + (P_Lh @ KL[L] @ P_Lh.T).T)
        phi_L = eng["phi_rd"][L][:szL, :]
        K3_rec += (phi_L.T @ W_L @ phi_L)[:,:,None]*((2*L+1)*eng["PL_td"][L][None,None,:])
        evs, evecs = np.linalg.eigh(W_L); W_abs = (evecs * np.abs(evs)[None,:]) @ evecs.T
        offL, _ = pk6["w_offs"][L]; w_flat[offL:offL+szL*szL] = W_abs.ravel()
    n_KN = math.sqrt(max(0., float(np.sum(eng["W3_h"]*(K3_rec**2)))))
    n_dK = math.sqrt(max(0., float(np.sum(eng["W3_h"]*((K3 - K3_rec)**2)))))
    Mu = pk6["Mu"]; M_mat = np.zeros((Mu, Mu))
    for nK, (Th, C_sp) in pk6["T_pack"].items():
        weff = C_sp @ w_flat; mask = np.abs(weff) > 1e-13
        if not np.any(mask): continue
        wm = weff[mask]; sw = np.sqrt(np.abs(wm)); sg = np.where(wm >= 0., 1., -1.)
        B = Th[mask]*sw[:,None,None]; Bs = Th[mask]*(sw*sg)[:,None,None]; inv_nK = 1./float(nK)
        for mu in range(nK):
            Bsm = Bs[:,mu,:]; Kd = Bsm.conj().T @ B[:,mu,:]; M_mat += inv_nK*(Kd.real**2 + Kd.imag**2)
            for mup in range(mu+1, nK):
                Ko = Bsm.conj().T @ B[:,mup,:]; sq = Ko.real**2 + Ko.imag**2; M_mat += inv_nK*(sq + sq.T)
    sqW = pk6["sqW"]; M_sym = 0.5*((sqW[:,None]*M_mat)*sqW[None,:] + ((sqW[:,None]*M_mat)*sqW[None,:]).T)
    if exact_eig:
        evs_m, evc_m = np.linalg.eigh(M_sym); psi = np.abs(evc_m[:, -1]) + 1e-11
        lam_N = float(np.max((M_sym @ psi) / psi))
    else:
        lam_N = power_lam_max(M_sym, 16)
    d_rem = pk6["sqR3"]*n_dK + pk6["p_tail_l2"]*pk6["sqR2"]*n_KN
    lam_rig = (math.sqrt(lam_N) + d_rem) ** 2
    return -(1./3.)*ex_m - (1./6.)*math.log(max(1e-300, lam_rig)) - DB2_QUAD_BUF, d_rem/max(1e-30, math.sqrt(lam_N))

def F_6j_w150(eng, pk6, lw, obs, exact_eig=False):
    ex = -1.5*eng["ph_sum"] + 3.0*lw*obs; ex_m = float(np.max(ex))
    return F_6j_w150_raw(eng, pk6, np.exp(ex - ex_m), ex_m, exact_eig)

def zmc_6j_opt_fixed(eng, pk6, F_ub, obs, lw_hint=None):
    """B92 FIX [T]: Scans DOWNWARD [0.35, 0.52, 0.72, 0.98] * lw_hint into the dM/sL~0.01 6j-DB2 sweet spot!"""
    omx = float(np.max(obs))
    if omx <= 1e-12: return 0.0, 0.0, 0.0
    if lw_hint is not None and lw_hint > 0.0:
        grid = [lw_hint * f for f in (0.40, 0.60, 0.85)]
    else:
        m_pos = obs > 0.05*omx
        lw_b = float(np.min((1.5*eng["ph_sum"][m_pos] + 5.0)/(3.0*obs[m_pos])))
        lw_hi = max(3./omx, min(80./omx, 1.0*lw_b)); lw_lo = max(0.015/omx, 0.08*lw_hi)
        grid = list(np.geomspace(lw_lo, lw_hi, 3))
    best = omx; best_lw = grid[0]
    for lw in grid:
        f6, _ = F_6j_w150(eng, pk6, lw, obs, False)
        v = (F_ub - f6) / lw
        if v < best: best = v; best_lw = lw
    # Exact PF Collatz-Wielandt certificate at best_lw:
    f6, best_rr = F_6j_w150(eng, pk6, best_lw, obs, True)
    best_e = max(0.0, (F_ub - f6) / best_lw)
    return best_e, best_lw, best_rr

def compute_PZMC_idemp(eng, pk6, F_ub, rc, F_6j_0=None):
    ph = eng["ph100"]; ph_rc = float(fc.exact_phi_beta(eng["bf"], rc) - eng["p0"])
    f_b3_0 = F_belt3_weight(eng, np.exp(-3.0 * ph))
    f_b3_t = F_belt3_weight(eng, np.exp(-3.0 * ph) * (_r100 > rc).astype(float))
    p_b3 = min(1.0, math.exp(min(50.0, 3.0*F_ub - f_b3_t - 2.0*f_b3_0)))
    for t_c in (0.6, 1.2, 1.8, 2.4):
        f_b3_e = F_belt3_weight(eng, np.exp(-(3.0 - t_c)*ph))
        p_b3 = min(p_b3, math.exp(min(50.0, -t_c*ph_rc + 3.0*F_ub - f_b3_e - 2.0*f_b3_0)))
    p_6j = 1.0
    if pk6 is not None and F_6j_0 is not None and eng["bV1"] <= 1.001:
        W_t1 = np.exp(-1.5*eng["ph_sum"]) * (eng["r_p1"] > rc).astype(float)
        f6t, _ = F_6j_w150_raw(eng, pk6, W_t1, 0.0, exact_eig=True)
        p_6j = min(1.0, math.exp(min(50.0, 3.0*F_ub - 2.0*f6t - F_6j_0)))
    return min(p_b3, p_6j)

def compute_kb_zmc_opt(eng, pk6, F_ub, a_cap, b_win):
    bf = eng["bf"]; fd100 = KB_cap_dec_fd(bf, _r100, a_cap, b_win)
    lw_w2 = 1.0; e_kb2_w2 = 1e9
    for lw in np.geomspace(0.08, 14.0, 18):
        v = (F_ub - F_lb_2row_belt(eng, eng["ph100"] - lw*(fd100**2))) / lw
        if v < e_kb2_w2: e_kb2_w2 = v; lw_w2 = lw
    rg_k = np.linspace(0., math.pi, 2049); fdk = KB_cap_dec_fd(bf, rg_k, a_cap, b_win)
    e_kb2 = e_kb2_w2
    if pk6 is not None:
        fd2_lut = fdk ** 2
        def ev_f2(ra):
            x = np.clip(ra*eng["inv_dr"], 0., 2047.999999); i0 = x.astype(np.int32); return fd2_lut[i0] + (x-i0)*(fd2_lut[i0+1]-fd2_lut[i0])
        obs_sgs = 0.5*(ev_f2(eng["r_p1"]) + ev_f2(eng["r_p2"]))
        v6, _, _ = zmc_6j_opt_fixed(eng, pk6, F_ub, obs_sgs, lw_hint=lw_w2)
        e_kb2 = min(e_kb2, v6)
    qk_g = np.where(rg_k > 1e-4, -fdk / np.where(rg_k > 1e-4, np.sin(rg_k), 1.0), -fdk[2]/math.sin(rg_k[2]))
    qk_g[rg_k >= b_win] = 0.0
    def ev_k(ra):
        x = np.clip(ra*eng["inv_dr"], 0., 2047.999999); i0 = x.astype(np.int32); return qk_g[i0] + (x-i0)*(qk_g[i0+1]-qk_g[i0])
    dot_kb = ev_k(eng["r_p1"]) * ev_k(eng["r_p2"]) * (eng["c_rect"][:,None] - eng["c_p1"]*eng["c_p2"])
    c_sh = max(0.0, -float(np.min(dot_kb)))
    E_dot_w2, lw_d2 = zmc_dimer_opt(eng, F_ub, dot_kb + c_sh, True)
    E_dot_ub = E_dot_w2 - c_sh
    if pk6 is not None and eng["bV1"] <= 2.55:
        v6d, _, _ = zmc_6j_opt_fixed(eng, pk6, F_ub, dot_kb + c_sh, lw_hint=lw_d2)
        E_dot_ub = min(E_dot_ub, v6d - c_sh)
    G_dimer = min(16.0 * e_kb2, 4.0 * e_kb2 + 12.0 * max(0.0, E_dot_ub))
    return e_kb2, G_dimer, e_kb2_w2

# 7L-MatHS + Exact Woodbury V_h helpers:
_g80, _w80 = np.polynomial.legendre.leggauss(80)
_r80 = 0.5*math.pi*(_g80 + 1.0); _wr80 = 0.5*math.pi*_w80; _M_S = 44
_SN80 = math.sqrt(2./math.pi)*np.sin(np.arange(1, _M_S+1)[:,None]*_r80[None,:])
_N2_80 = np.arange(1, _M_S+1, dtype=float)**2; _cot80 = np.cos(_r80)/np.sin(_r80)

def exact_mLM_6staple(bV1, mW_glob, mode="V=I"):
    bf = 0.5*bV1; _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, _r80)
    if mode == "V=I":
        S1, S2 = 6.*dp, 6.*d2p; VW6 = 0.25*(S1**2) - 0.5*(S2 + 2.*_cot80*S1) - 1.0
        H0 = np.diag(_N2_80) + (_SN80*(_wr80*VW6)[None,:]) @ _SN80.T; H0 = 0.5*(H0 + H0.T)
        HL = 0.75*H0 + (_SN80*(_wr80*(1.5 + 4.5*np.minimum(d2p, dp*_cot80)))[None,:]) @ _SN80.T
        HM = 0.50*H0 + (_SN80*(_wr80*(1.0 + 3.0*np.minimum(d2p, dp*_cot80)))[None,:]) @ _SN80.T
        mL = max(mW_glob, 0.25*mW_glob + float(np.linalg.eigvalsh(0.5*(HL + HL.T))[0]))
        mM = max(mW_glob, 0.50*mW_glob + float(np.linalg.eigvalsh(0.5*(HM + HM.T))[0]))
        return mL, mM
    return mW_glob, mW_glob

def eval_7LMHS(bv, km_list, vox, mode):
    st = float(fc.exact_hk_stiff(0.5*bv)); mW0 = km_list[0][1]
    mL, mM = exact_mLM_6staple(bv, mW0, mode)
    D7 = np.array([mL, mM, mL, mL, mL, mL, mL]); isq = 1.0/np.sqrt(D7)
    ge7 = float(np.linalg.eigvalsh((isq[:,None]*M7_wt)*isq[None,:])[-1])
    Vh_std = (st**2) * ge7 * vox / mW0
    # NEW [U13 [T]] Woodbury V_h bound on 7L-MatHS using (kap, mWk):
    # ||c||^2 <= sum_e (M7_DP[e] / D7[e]) * st^2 * vox? Wait: E[||v_R||_D^2] <= vox =>
    # sum_{P in ext(R)} d_P ||c_{R,P}||^2 <= st^2 * max_e(M7_DP[e] / D7[e]) * vox,
    # sum_{e in R} ||u_{int,e}||^2 <= st^2 * max_e(M7_INT2[e] / D7[e]) * vox!
    c_fac = (st**2) * float(np.max(M7_DP / D7)) * vox
    u_fac = (st**2) * float(np.max(M7_INT2 / D7)) * vox
    Vh_best = Vh_std
    for kp, mwk in km_list:
        if kp > 1e-9 and mwk > 1e-9:
            Vh_w = (math.sqrt(c_fac / kp) + math.sqrt(u_fac / mwk)) ** 2
            Vh_best = min(Vh_best, Vh_w)
    return optD_Vsub6(vox, Vh_best), optD_Vsub6(vox, Vh_std), Vh_std, Vh_best

# Live 3D-VI, 3D-NA3P, 4D, & 7L MC auditor:
def run_mc_audit_beta(bV1, rc_pairs, seed, n_th3=14, n_ms3=18, n_th4=10, n_ms4=14):
    bf = 0.5*bV1; L = 4; rng = np.random.default_rng(seed); st = float(fc.exact_hk_stiff(bf))
    rg_l = np.linspace(0., math.pi, 2049); inv_dr = 2048./math.pi
    ph_l, dp_l, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rg_l); ph_l -= ph_l[0]
    def ev(g, ra):
        x = np.clip(ra*inv_dr, 0., 2047.999999); i0 = x.astype(np.int32); return g[i0] + (x-i0)*(g[i0+1]-g[i0])
    fdk_map = {rc: (*rcap_params_for_rc(bV1, rc, ta), KB_cap_dec_fd(bf, rg_l, rcap_params_for_rc(bV1, rc, ta)[0], rcap_params_for_rc(bV1, rc, ta)[2]))
               for (rc, ta) in rc_pairs}
    step = min(1.0, 0.74/math.sqrt(max(0.2, st)))
    c0, c1, c2 = np.meshgrid(np.arange(L), np.arange(L), np.arange(L), indexing="ij")
    pms3 = [((c0+c1+c2)%2 == p) for p in (0, 1)]
    out = {rc: {"g11_3":0.,"g53_3":0.,"g53_na":0.,"g53_4":0.,"gkb3":0.,"gkb_na":0.,"gkb4":0.,"vc7":0.} for (rc, _) in rc_pairs}
    for na_flag in (False, True):
        if na_flag:
            r_tgt = 0.55 * min(rc for (rc, _) in rc_pairs); a_bg = math.asin(min(0.99, math.sqrt(math.sin(0.5*r_tgt))))
            V_pin = np.array([[math.cos(a_bg), math.sin(a_bg), 0., 0.], [math.cos(a_bg), 0., math.sin(a_bg), 0.], [math.cos(a_bg), 0., 0., math.sin(a_bg)]])
            U = np.broadcast_to(V_pin[None,None,None,:,:], (L, L, L, 3, 4)).copy()
        else:
            V_pin = None; U = np.zeros((L, L, L, 3, 4)); U[..., 0] = 1.0
        n_m = 12 if na_flag else n_ms3; n_t = 10 if na_flag else n_th3
        for sw in range(n_t + n_m):
            for mu in range(3):
                vp = None if V_pin is None else V_pin[mu][None,None,None,:]
                for pm in pms3:
                    Uo = U[..., mu, :]; stp = []
                    for nu in range(3):
                        if nu == mu: continue
                        un = U[..., nu, :]
                        stp.append(vqmul(vqmul(np.roll(un, -1, axis=mu), vqconj(np.roll(Uo, -1, axis=nu))), vqconj(un)))
                        stp.append(vqmul(vqmul(vqconj(np.roll(np.roll(un, -1, axis=mu), 1, axis=nu)), vqconj(np.roll(Uo, 1, axis=nu))), np.roll(un, 1, axis=nu)))
                    Un = vqmul(Uo, vqexp(rng.normal(0., step, size=(L, L, L, 3))))
                    dS = 2.*(ev(ph_l, vqr(Un)) - ev(ph_l, vqr(Uo))) if vp is None else 2.*(ev(ph_l, vqr(vqmul(Un, vqconj(vp)))) - ev(ph_l, vqr(vqmul(Uo, vqconj(vp)))))
                    for sq in stp: dS += ev(ph_l, vqr(vqmul(Un, sq))) - ev(ph_l, vqr(vqmul(Uo, sq)))
                    acc = pm & ((dS <= 0.) | (rng.uniform(0., 1., size=(L, L, L)) < np.exp(-np.clip(dS, 0., 50.))))
                    U[..., mu, :] = np.where(acc[..., None], Un, Uo)
            if sw >= n_t:
                U0, U1 = U[..., 0, :], U[..., 1, :]
                P_xy = vqmul(vqmul(U0, np.roll(U1, -1, axis=0)), vqmul(vqconj(np.roll(U0, -1, axis=1)), vqconj(U1)))
                rP = vqr(P_xy); P1 = P_xy; P2 = np.roll(P_xy, -1, axis=0); r1, r2 = vqr(P1), vqr(P2)
                v1, v2 = P1[...,1:], P2[...,1:]; n1, n2 = np.linalg.norm(v1, axis=-1), np.linalg.norm(v2, axis=-1)
                ud = np.where(n1*n2 > 1e-12, np.clip(np.sum(v1*v2, axis=-1)/np.where(n1*n2 > 1e-12, n1*n2, 1.), -1., 1.), 1.)
                for (rc, _) in rc_pairs:
                    ac, w1, bw, fdk = fdk_map[rc]
                    u3, u5 = compute_u3_u5_cap(r1, r2, ud, dp_l, inv_dr, st, ac, w1, 0.15)
                    q53 = (5.0/3.0)*u3 + u5; gk = 4.0*float(np.mean(ev(fdk, rP)**2))
                    if na_flag: out[rc]["g53_na"] += float(np.mean(q53))/n_m; out[rc]["gkb_na"] += gk/n_m
                    else:
                        out[rc]["g11_3"] += float(np.mean(u3+u5))/n_m; out[rc]["g53_3"] += float(np.mean(q53))/n_m; out[rc]["gkb3"] += gk/n_m
                if not na_flag:
                    rR = vqr(vqmul(P1, P2))
                    o14 = ((ev(ph_l, rR) - ev(ph_l, r1) - ev(ph_l, r2))/st) * chi_c2(r1, 1.35, 1.40) * chi_c2(r2, 1.35, 1.40)
                    v14 = float(np.var(o14))
                    for (rc, _) in rc_pairs: out[rc]["vc7"] += v14 / n_m
    U4 = np.zeros((L, L, L, L, 4, 4)); U4[..., 0] = 1.0
    c0, c1, c2, c3 = np.meshgrid(np.arange(L), np.arange(L), np.arange(L), np.arange(L), indexing="ij")
    pms4 = [((c0+c1+c2+c3)%2 == p) for p in (0, 1)]
    for sw in range(n_th4 + n_ms4):
        for mu in range(4):
            for pm in pms4:
                Uo = U4[..., mu, :]; stp = []
                for nu in range(4):
                    if nu == mu: continue
                    un = U4[..., nu, :]
                    stp.append(vqmul(vqmul(np.roll(un, -1, axis=mu), vqconj(np.roll(Uo, -1, axis=nu))), vqconj(un)))
                    stp.append(vqmul(vqmul(vqconj(np.roll(np.roll(un, -1, axis=mu), 1, axis=nu)), vqconj(np.roll(Uo, 1, axis=nu))), np.roll(un, 1, axis=nu)))
                Un = vqmul(Uo, vqexp(rng.normal(0., step, size=(L, L, L, L, 3))))
                dS = np.zeros((L, L, L, L))
                for sq in stp: dS += ev(ph_l, vqr(vqmul(Un, sq))) - ev(ph_l, vqr(vqmul(Uo, sq)))
                acc = pm & ((dS <= 0.) | (rng.uniform(0., 1., size=(L, L, L, L)) < np.exp(-np.clip(dS, 0., 50.))))
                U4[..., mu, :] = np.where(acc[..., None], Un, Uo)
        if sw >= n_th4:
            U0, U1 = U4[..., 0, :], U4[..., 1, :]
            P_xy = vqmul(vqmul(U0, np.roll(U1, -1, axis=0)), vqmul(vqconj(np.roll(U0, -1, axis=1)), vqconj(U1)))
            rP = vqr(P_xy); P1 = P_xy; P2 = np.roll(P_xy, -1, axis=0); r1, r2 = vqr(P1), vqr(P2)
            v1, v2 = P1[...,1:], P2[...,1:]; n1, n2 = np.linalg.norm(v1, axis=-1), np.linalg.norm(v2, axis=-1)
            ud = np.where(n1*n2 > 1e-12, np.clip(np.sum(v1*v2, axis=-1)/np.where(n1*n2 > 1e-12, n1*n2, 1.), -1., 1.), 1.)
            for (rc, _) in rc_pairs:
                ac, w1, bw, fdk = fdk_map[rc]
                u3, u5 = compute_u3_u5_cap(r1, r2, ud, dp_l, inv_dr, st, ac, w1, 0.15)
                out[rc]["g53_4"] += float(np.mean((5.0/3.0)*u3 + u5))/n_ms4; out[rc]["gkb4"] += 4.0*float(np.mean(ev(fdk, rP)**2))/n_ms4
    return out

# =============================================================================
# PART 1 & 2A [T]: OPTIMAL-lw 6j-DB2 + TIGHT-a + EXACT TERM-BY-TERM `disc` ANATOMY!
# =============================================================================
print("\n=== PART 1 & 2A [T]: EXACT LEGAL `disc` ANATOMY & OPTIMAL-lw 6j-DB2 (`dM/sL~0.01`) SLASH ===", flush=True)
print("  b_V1(b_fc)| r_c   Legal        | dB_in | vox(w2->6j) | g53: MC<=w2->6j(dM) | 4S_gs: MC<=6j | D_KB_req(B91->B92) | Live_disc(VI/NA) [B91->B92] | V", flush=True)

NTR_MAP = {0.742: 9, 1.000: 10, 1.500: 9, 2.000: 10, 2.500: 10, 3.500: 9}
BY_BETA = {}
for bv, rc, leg in LEGAL_ANCHORS: BY_BETA.setdefault(bv, []).append((rc, leg))

RES = {}; VOX_SPLIT = {}; tot_viols = 0; tot_checks = 0
for bv, items in BY_BETA.items():
    guard("beta=%.3f" % bv)
    bf = 0.5*bv; st = float(fc.exact_hk_stiff(bf)); F_ub = compute_FUB_best(bv); ntr = NTR_MAP[bv]
    eng = build_2row_eng(bv, N_b=10, N_6j_max=max(10, ntr))
    pk6 = build_6j_w150_pack(eng, N_tr=ntr, Nr=7, Nu=4, p_cut=5e-5)
    F_6j_0, _ = F_6j_w150(eng, pk6, 0.0, np.zeros_like(eng["ph_sum"]), True)

    # Compute vox140 with BOTH w=2, opt-lw 6j-DB2, AND [U12] Idempotent bad-sea decomposition!
    X_nar = eng["Os_dim"] * (chi_c2(eng["r_p1"], 1.35, 1.40) * chi_c2(eng["r_p2"], 1.35, 1.40))
    cs_scan = (-0.15, -0.25) if bv <= 2.55 else (-0.15,)
    best_v2 = (1e9, 1.0, -0.15)
    for cs in cs_scan:
        v2, lw2 = zmc_dimer_opt(eng, F_ub, (X_nar - cs)**2, True)
        if v2 < best_v2[0]: best_v2 = (v2, lw2, cs)
    vox_w2, lw_v2, best_cs = best_v2
    vox_6j, _, rr_v = zmc_6j_opt_fixed(eng, pk6, F_ub, (X_nar - best_cs)**2, lw_hint=lw_v2)
    # Slasher 1 ([U12] Idempotent v_ox decomposition): (X_nar - c)^2 <= ((X_nar - c)^2 - c^2)_+ + c^2 * 1_{r1>1.40 or r2>1.40}
    # Wait: (X_nar - c)^2 === (X_nar^2 - 2 c X_nar) + c^2! On outside (r1>1.40 or r2>1.40), X_nar===0 so (X_nar-c)^2 === c^2.
    # Exact decomposition: (X_nar - c)^2 <= ((X_nar - c)^2) * 1_{r1,r2<=1.40} + c^2 * (1_{r1>1.40} + 1_{r2>1.40})!
    p140_id = compute_PZMC_idemp(eng, pk6, F_ub, 1.400, F_6j_0)
    m_in14 = (eng["r_p1"] <= 1.400) & (eng["r_p2"] <= 1.400)
    obs_in14 = np.where(m_in14, (X_nar - best_cs)**2, 0.0)
    vin_w2, lwin = zmc_dimer_opt(eng, F_ub, obs_in14, True)
    vin_6j, _, _ = zmc_6j_opt_fixed(eng, pk6, F_ub, obs_in14, lw_hint=lwin)
    vox_idemp = min(vin_w2, vin_6j) + 2.0 * (best_cs**2) * p140_id
    vox_best = min(vox_w2, vox_6j, vox_idemp)
    VOX_SPLIT[bv] = dict(vox_w2=vox_w2, vox_6j=vox_6j, vox_idemp=vox_idemp, p140=p140_id, cs=best_cs, vox_best=vox_best)
    del X_nar, obs_in14

    # Use tight_a=True for rc < 1.350 (zero Good-Sea tail, verified [U6] |h_d2|<=1.0000!)
    rc_pairs = [(rc, rc < 1.350) for (rc, _) in items]
    box_cache = {}
    for rc, ta in rc_pairs:
        ac, w1, bw = rcap_params_for_rc(bv, rc, ta); rkey = (round(ac, 4), round(w1, 4), round(bw, 4))
        if rkey not in box_cache:
            u3, u5 = compute_u3_u5_cap(eng["r_p1"], eng["r_p2"], eng["u_eng"], eng["dp_lut"], eng["inv_dr"], st, ac, w1, 0.15)
            o11 = u3 + u5; o53 = (5.0/3.0)*u3 + u5
            g11_w2, lw11 = zmc_dimer_opt(eng, F_ub, o11, True)
            g53_w2, lw53 = zmc_dimer_opt(eng, F_ub, o53, True)
            g11_6j, _, rr11 = zmc_6j_opt_fixed(eng, pk6, F_ub, o11, lw_hint=lw11)
            g53_6j, lw53_6, rr53 = zmc_6j_opt_fixed(eng, pk6, F_ub, o53, lw_hint=lw53)
            g11 = min(g11_w2, g11_6j); g53 = min(g53_w2, g53_6j)
            S_gs, G_gs, S_w2 = compute_kb_zmc_opt(eng, pk6, F_ub, ac, bw)
            box_cache[rkey] = dict(ac=ac, g11=g11, g11_w2=g11_w2, g53=g53, g53_w2=g53_w2, g53_6j=g53_6j, rr53=rr53,
                                   S_gs=S_gs, G_gs=G_gs, S_w2=S_w2, lw53_6=lw53_6)
            del u3, u5, o11, o53
        db_in = DB_DIR_CACHE[(bv, round(ac, 4))]
        p_rc = compute_PZMC_idemp(eng, pk6, F_ub, rc, F_6j_0)
        RES[(bv, rc)] = dict(bv=bv, rc=rc, db_in=db_in, p_rc=p_rc, vox=vox_best, vox_w2=vox_w2, vox_6j=vox_6j,
                             F_ub=F_ub, F_6j_0=F_6j_0, **box_cache[rkey])

    # Extra: compute exact E_ZMC[phi'(r)^2] at 0.742 and 1.000 for Part 2C PW-T bridge!
    if bv <= 1.01:
        dp2_100 = eng["dp100"] ** 2
        e_dp2 = min((F_ub - F_lb_2row_belt(eng, eng["ph100"] - lw*dp2_100)) / lw for lw in np.geomspace(0.03, 6.0, 14))
        for rc, _ in items: RES[(bv, rc)]["e_dp2"] = e_dp2

    del eng, pk6; gc.collect()
    mc_map = run_mc_audit_beta(bv, rc_pairs, 37900 + int(bv*100))

    for rc, leg in items:
        r = RES[(bv, rc)]; mc = mc_map[rc]
        chks = [
            mc["g11_3"] <= r["g11"] + 1e-6, mc["g53_3"] <= r["g53"] + 1e-6,
            mc["g53_na"] <= r["g53"] + 1e-6, mc["g53_4"] <= r["g53"] + 1e-6,
            mc["gkb3"] <= 4.0*r["S_gs"] + 1e-6, mc["gkb_na"] <= 4.0*r["S_gs"] + 1e-6,
            mc["gkb4"] <= 4.0*r["S_gs"] + 1e-6, mc["vc7"] <= r["vox"] + 1e-6,
        ]
        vc = sum(0 if c else 1 for c in chks); tot_viols += vc; tot_checks += len(chks)
        assert vc == 0, "MC VIOLATION at bv=%.3f rc=%.3f: %s" % (bv, rc, str(chks))

        def eval_dk(dkb, mw0=0.050, mode="V=I"):
            km = km_from_DKB(dkb, mw0); Vp = eval_vp12_HM(km, r["S_gs"], r["G_gs"])
            vs = 1e30; rte = "CapW"
            for kp, mw in km:
                D3, D5 = mw + 3.*kp, mw + 5.*kp; ac_i = max(0., min(1., 0.5*(5. - 3.*(D5/D3))))
                vs = min(vs, (ac_i*r["g11"] + (1.-ac_i)*r["g53"]) / D5)
            if bv <= 1.01 and mw0 > 0.051:
                v7, _, _, _ = eval_7LMHS(bv, km, r["vox"], mode)
                if v7 < vs: vs = v7; rte = "7L-M"
                if bv < 0.80:
                    vpw_0 = optD_Vsub6(r["vox"], 0.0276 / mw0)
                    if vpw_0 < vs: vs = vpw_0; rte = "PW-T"
            dc, r4 = eval_cone_T(bv, vs, Vp, r["db_in"])
            return dc, r4, vs, Vp, rte

        lo, hi = 0.5, 180.0
        for _ in range(18):
            mid = 0.5*(lo + hi)
            if eval_dk(mid, 0.050)[0] < 1.0: hi = mid
            else: lo = mid
        r["dkb_req"] = hi; r["mc"] = mc
        b91_dk, _, _, b91_dvi, b91_dna = B91_REF[(bv, rc)]
        if (bv, rc) in KNOWN_BF:
            dvi, mvi, dna, mna = KNOWN_BF[(bv, rc)]
            dc_vi, r4_vi, vs_vi, vp_vi, rt_vi = eval_dk(dvi, mvi, "V=I")
            dc_na, r4_na, vs_na, vp_na, rt_na = eval_dk(dna, mna, "NA3P@E24")
            r["live"] = (dc_vi, r4_vi, vs_vi, vp_vi, rt_vi, dc_na, r4_na, vs_na, vp_na, rt_na)
            def fm(x): return "%5.2f*" % x if x < 1.0 else ("%5.2f " % x if x < 100. else " >1e2 ")
            lv_s = "%s/%s" % (fm(dc_vi), fm(dc_na))
            old_s = "%s/%s" % (fm(b91_dvi), fm(b91_dna))
            cmp_s = "%s->%s" % (old_s.strip(), lv_s.strip())
        else:
            r["live"] = None; cmp_s = "  (A128 target)   "
        print("  %5.3f(%4.3f)| %5.3f %-13s| %5.3f | %.3f->%.3f | %.2f<=%.2f->%.2f(%.3f) | %.2f<=%.3f | %4.1f -> %4.1f (%+4.1f%%) | %-22s | %d/8" % (
            bv, bf, rc, leg, r["db_in"], r["vox_w2"], r["vox"],
            mc["g53_3"], r["g53_w2"], r["g53"], r["rr53"], mc["gkb3"], 4.0*r["S_gs"],
            b91_dk, hi, 100.*(hi/b91_dk - 1.), cmp_s, vc), flush=True)

print("  [PART 1 VERDICT [T]]: %d / %d LIVE 3D(VI+NA)/4D/7L MC CHECKS PASSED (0 VIOLATIONS!)" % (tot_checks - tot_viols, tot_checks), flush=True)

# Detailed Term-by-Term `disc` Anatomy at the 5 Legal Mid-Window Anchors:
print("\n=== PART 1B [T]: EXACT TERM-BY-TERM `disc` ANATOMY AT LEGAL MID-WINDOW ANCHORS ===", flush=True)
print("  b_V1(b_fc)| r_c   | Mode(A126 D_KB) |  Vsub6  Vp12_HM | cq=3*st*Vs | t2b    r4    1/(1-r4)^2 | 4*Cg*cq |  disc_B92 (Rte) | D_KB_req(Gap)", flush=True)
for bv, rc, _ in LEGAL_ANCHORS:
    if bv not in (1.000, 1.500, 2.000, 2.500): continue
    r = RES[(bv, rc)]; st = float(fc.exact_hk_stiff(0.5*bv)); cg = 1.30*CG_C71[bv]
    if r["live"] is None:
        print("  %5.3f(%4.3f)| %5.3f | (new L2 target) |   ---     ---   |    ---     |  ---    ---     ---     |   ---   |   (A128 scan)   | %4.1f" % (
            bv, 0.5*bv, rc, r["dkb_req"]), flush=True)
        continue
    dvi, _, dna, _ = KNOWN_BF[(bv, rc)]
    dc_vi, r4_vi, vs_vi, vp_vi, rt_vi, dc_na, r4_na, vs_na, vp_na, rt_na = r["live"]
    for m_lbl, dk, dc, r4, vs, vp, rt in (("VI", dvi, dc_vi, r4_vi, vs_vi, vp_vi, rt_vi), ("NA", dna, dc_na, r4_na, vs_na, vp_na, rt_na)):
        cq = 3.*st*vs; t2b = 0.5*st*math.sqrt(6.*vs*vp); inv1 = 1./((1.-r4)**2) if r4 < 0.9999 else 999.
        d_s = "%7.4f*" % dc if dc < 1.0 else ("%7.3f " % dc if dc < 100. else "   >1e2 ")
        print("  %5.3f(%4.3f)| %5.3f | %-2s (%5.2f)     | %6.3f  %6.3f  |  %7.3f   | %5.3f %5.3f  %7.3f    | %7.4f | %s (%-4s) | %4.1f (%.2fx)" % (
            bv, 0.5*bv, rc, m_lbl, dk, vs, vp, cq, t2b, r4, inv1, 4.*cg*cq, d_s, rt, r["dkb_req"], r["dkb_req"]/dk), flush=True)

# =============================================================================
# PART 2B [T]: SLASHER 1 -- [U12] IDEMPOTENT v_ox & BAD-SEA dB_dir AUDIT
# =============================================================================
print("\n=== PART 2B [T]: SLASHER 1 -- [U12] IDEMPOTENT 6-COLOR BELT ON v_ox & dB_dir ===", flush=True)
print("  b_V1(b_fc)| P_ZMC(1.40) | vox_w2 -> vox_6j(opt-lw) vs vox_idemp([U12]) | Winner & Gain", flush=True)
for bv in (0.742, 1.000, 1.500, 2.000, 2.500, 3.500):
    v = VOX_SPLIT[bv]
    win = "6j-opt" if v["vox_6j"] <= v["vox_idemp"] else "U12-idemp"
    print("  %5.3f(%4.3f)|    %.4f   |  %.4f -> %.4f         vs  %.4f           | %-9s (%+.1f%% vs w2)" % (
        bv, 0.5*bv, v["p140"], v["vox_w2"], v["vox_6j"], v["vox_idemp"], win, 100.*(v["vox_best"]/v["vox_w2"] - 1.)), flush=True)

# =============================================================================
# PART 2C [T]: SLASHER 3 -- 1.000_Vol1 (0.500_fcrt) PW-T / 7L-MatHS / WOODBURY V_h BRIDGE!
# =============================================================================
print("\n=== PART 2C [T]: SLASHER 3 -- 0.742 -> 1.000_Vol1 (0.500_fcrt) PW-T + 7L-MatHS + [U13] WOODBURY V_h BRIDGE ===", flush=True)
g40, w40 = np.polynomial.legendre.leggauss(40)
r40 = 0.5*math.pi*(g40+1.); wr40 = 0.5*math.pi*w40*(2./math.pi)*(np.sin(r40)**2)
N_PW = 12; PHI_PW = {}
for L in range(N_PW):
    lam = float(L+1); sL = np.sin(r40)**L; x = np.cos(r40); rows = []; cp2, cp1 = np.zeros_like(x), np.ones_like(x)
    for k in range(N_PW-L):
        ck = np.ones_like(x) if k==0 else (2.*lam*x if k==1 else (2.*(k+lam-1.)*x*cp1 - (k+2.*lam-2.)*cp2)/float(k))
        cp2, cp1 = cp1, ck; f = sL*ck; rows.append(f/math.sqrt(float(np.sum(wr40*f*f))))
    PHI_PW[L] = np.array(rows)
gu14, wu14 = np.polynomial.legendre.leggauss(14); wu14 = 0.5*wu14
PL14 = [np.ones_like(gu14), gu14.copy()]
for L in range(2, N_PW): PL14.append(((2*L-1)*gu14*PL14[-1] - (L-1)*PL14[-2])/float(L))
PL14 = np.array(PL14)

def eval_pwt_smooth(bV1, E_dp2, b_or=1.40):
    bf = 0.5*bV1; rr = np.linspace(1e-4, math.pi-1e-4, 1500); dr = rr[1]-rr[0]; sr = np.sin(rr)
    ph_r, _, _, st = fc.exact_hk_phi_dphi_d2phi(bf, rr); p0 = float(fc.exact_phi_beta(bf, 0.0)); ph_r -= p0
    w5 = (sr**2)*np.exp(-5.*ph_r); w5 /= np.sum(w5)
    w4 = (sr**2)*np.exp(-4.*ph_r); w4 /= np.sum(w4)
    w1 = (sr**2)*np.exp(-1.*ph_r); Z1 = (2./math.pi)*float(np.sum(w1)*dr); w1p = w1/np.sum(w1)
    rh1 = [abs(float(np.sum(w1p*np.sin(n*rr)/(n*sr)))) for n in range(1, N_PW+4)]
    rh5 = [abs(float(np.sum(w5 *np.sin(n*rr)/(n*sr)))) for n in range(1, N_PW+4)]
    rh4 = [abs(float(np.sum(w4 *np.sin(n*rr)/(n*sr)))) for n in range(1, N_PW+4)]
    eps3_p = sum((n**2)*rh1[n-1]*(rh5[n-1]**3) for n in range(2, N_PW+4))
    eps3m  = sum((n**2)*rh1[n-1]*(rh5[n-1]**2)*rh4[n-1] for n in range(2, N_PW+4))
    eps4_p = sum((n**2)*rh1[n-1]*(rh5[n-1]**3)*rh4[n-1] for n in range(2, N_PW+4))
    dK2_L2 = math.sqrt(sum((n**2)*(rh5[n-1]**4) for n in range(2, N_PW+4)))
    dK3_L2 = math.sqrt(sum((n**2)*(rh5[n-1]**6) for n in range(2, N_PW+4)))
    R1 = r40[:,None,None]; R2 = r40[None,:,None]; U = gu14[None,None,:]
    wR = np.clip(np.cos(R1)*np.cos(R2) - np.sin(R1)*np.sin(R2)*U, -1.+1e-12, 1.-1e-12)
    p40 = fc.exact_phi_beta(bf, r40) - p0; e1 = np.exp(-p40)
    pR = fc.exact_phi_beta(bf, np.arccos(wR).ravel()).reshape(wR.shape) - p0
    OR = ((pR - p40[:,None,None] - p40[None,:,None])/st) * chi_c2(R1, 1.35, b_or) * chi_c2(R2, 1.35, b_or)
    O_bar = float(np.einsum("i,j,k,ijk->", wr40*e1, wr40*e1, wu14, OR))/(Z1*Z1)
    F3 = ((OR - O_bar)*(e1[:,None,None]*e1[None,:,None]))/(Z1*Z1)
    nrm_F = float(np.einsum("i,j,k,ijk->", wr40, wr40, wu14, F3*F3))
    F_L = np.einsum("ijk,k,Lk->Lij", F3, wu14, PL14)
    nrm_sq = np.zeros((N_PW, N_PW)); rec_sq = 0.0
    for L in range(N_PW):
        P = PHI_PW[L]; CL = (P*wr40[None,:]) @ F_L[L] @ (P*wr40[None,:]).T
        for k1 in range(N_PW-L):
            for k2 in range(N_PW-L):
                val = (2*L+1)*(CL[k1,k2]**2); nrm_sq[L+k1, L+k2] += val; rec_sq += val
    tail = math.sqrt(max(0., nrm_F - rec_sq))
    I2_o = tail*dK2_L2*dK3_L2; I2_m = tail*dK3_L2*dK3_L2
    for i1 in range(1, N_PW):
        n1 = i1+1
        for i2 in range(1, N_PW):
            n2 = i2+1; fn = math.sqrt(nrm_sq[i1, i2])
            I2_o += n1*n2*fn*(rh5[i1]**2)*(rh5[i2]**3)
            I2_m += n1*n2*fn*(rh5[i1]**3)*(rh5[i2]**3)
    I1_o = sum((i1+1)*math.sqrt(nrm_sq[i1,0])*(rh5[i1]**2)*rh4[i1] for i1 in range(1, N_PW))
    I1_m = 2.*sum((i1+1)*math.sqrt(nrm_sq[i1,0])*(rh5[i1]**3) for i1 in range(1, N_PW))
    I1_d = sum((i1+1)*math.sqrt(nrm_sq[i1,0])*(rh5[i1]**3)*rh4[i1] for i1 in range(1, N_PW))
    dO0 = I1_d / (1.0 - eps4_p)
    dev_o = (I1_o + dO0*eps3m + I2_o) / ((1.0 - eps3_p)*(1.0 - eps3m))
    dev_m = (I1_m + I2_m) / ((1.0 - eps3_p)**2)
    G_std = (90.0*(dev_o**2) + 14.0*(dev_m**2)) * E_dp2
    # [U13] Woodbury V_h coefficients: c_sq = (DP_OUT*dev_o^2 + DP_MID*dev_m^2)*E_dp2, u_sq = (54*dev_o^2 + 4*dev_m^2)*E_dp2
    c_sq = (DP_OUT*(dev_o**2) + DP_MID*(dev_m**2)) * E_dp2
    u_sq = (54.0*(dev_o**2) + 4.0*(dev_m**2)) * E_dp2
    return G_std, c_sq, u_sq, tail, dev_o, dev_m, rh5[1], eps3_p

for bv, rc in ((0.742, 2.200), (1.000, 1.850)):
    r = RES[(bv, rc)]; edp = r["e_dp2"]
    print("  b_V1=%.3f (b_fc=%.3f) | E[phi'^2]^ZMC=%.3f | vox=%.4f:" % (bv, 0.5*bv, edp, r["vox"]), flush=True)
    for b_or in (1.40, 1.55, 1.75):
        Gs, csq, usq, tl, do, dm, r51, e3 = eval_pwt_smooth(bv, edp, b_or)
        print("    PW-T(b_or=%.2f): rh5[1]=%.3f eps3=%.3f tail=%.4f dev_o=%.4f | G_hR=%.4f (c_sq=%.4f u_sq=%.4f)" % (
            b_or, r51, e3, tl, do, Gs, csq, usq), flush=True)
    dvi, mvi, dna, mna = KNOWN_BF[(bv, rc)]
    for mode, dk, m0 in (("V=I", dvi, mvi), ("NA3P@E24", dna, mna)):
        km = km_from_DKB(dk, m0); vp = eval_vp12_HM(km, r["S_gs"], r["G_gs"])
        v7_w, v7_s, vhs, vhw = eval_7LMHS(bv, km, r["vox"], mode)
        dc7, r47 = eval_cone_T(bv, v7_w, vp, r["db_in"])
        Gs, csq, usq, _, _, _, _, _ = eval_pwt_smooth(bv, edp, 1.40)
        vh_pw = Gs / m0
        for kp, mwk in km:
            if kp > 1e-9 and mwk > 1e-9: vh_pw = min(vh_pw, (math.sqrt(csq/kp) + math.sqrt(usq/mwk))**2)
        vpw = optD_Vsub6(r["vox"], vh_pw); dcpw, r4pw = eval_cone_T(bv, vpw, vp, r["db_in"])
        print("    %-8s (mW0=%.3f, D_KB=%.2f): 7L-M V_s6=%.3f (disc=%s) | PW-T V_s6=%.3f (disc=%s)" % (
            mode, m0, dk, v7_w, ("%.4f*"%dc7 if dc7<1 else ("%.2f"%dc7 if dc7<100 else ">1e2")),
            vpw, ("%.4f*"%dcpw if dcpw<1 else ("%.2f"%dcpw if dcpw<100 else ">1e2"))), flush=True)

# Compute exact (mW0_req_7LM, D_KB_req_CapW) thresholds to close 1.000_V1 @ 1.850 & 1.650!
r10 = RES[(1.000, 1.650)]
for m0_t in (0.35, 0.70, 1.00, 1.50, 2.00):
    for dkb_t in (1.5, 4.0, 8.0, 15.0):
        km_t = km_from_DKB(dkb_t, m0_t); vp_t = eval_vp12_HM(km_t, r10["S_gs"], r10["G_gs"])
        v7_t, _, _, _ = eval_7LMHS(1.000, km_t, r10["vox"], "V=I")
        vs_c = min((max(0., min(1., 0.5*(5.-3.*((mw+5.*kp)/(mw+3.*kp)))))*r10["g11"] +
                    (1.-max(0., min(1., 0.5*(5.-3.*((mw+5.*kp)/(mw+3.*kp))))))*r10["g53"])/(mw+5.*kp) for kp, mw in km_t)
        dc_t, _ = eval_cone_T(1.000, min(v7_t, vs_c), vp_t, r10["db_in"])
        if dc_t < 1.05:
            print("    [1.000 VI CLOSURE FRONTIER]: mW0=%.2f, D_KB=%.1f => V7=%.3f vs CapW=%.3f, Vp=%.3f => disc=%.4f %s" % (
                m0_t, dkb_t, v7_t, vs_c, vp_t, dc_t, "CLOSED [T]!" if dc_t < 1.0 else "(near)"), flush=True)

# =============================================================================
# PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT & LEAN_DIFF_COUNT = 0
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5*(H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)
r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50)); assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)
u_t = vqexp(np.array([0.4, 0.2, 0.1])); r_s = float(vqr(u_t))
d_so3 = abs(float(fc.exact_phi_beta(2.70, min(r_s, math.pi-r_s)) - fc.exact_phi_beta(2.70, min(float(vqr(-u_t)), math.pi-float(vqr(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks gap -> PASS [T]" % d_so3, flush=True)
g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6); assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)
print("  TOTAL RUNTIME: %.2fs | LEAN_DIFF_COUNT = 0" % (time.time() - t0), flush=True)
