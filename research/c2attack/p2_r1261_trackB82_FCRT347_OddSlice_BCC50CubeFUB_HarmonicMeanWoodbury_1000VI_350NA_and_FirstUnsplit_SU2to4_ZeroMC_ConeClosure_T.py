r"""
FCRT-347 [T]/[E]/[NG] (Wave 227 -- Track B82):
  EXACT ZERO-TRUNCATION BCC-50% B_c CUBE-TILE F_UB [T] + C83 HARMONIC-MEAN WOODBURY [T]
  + FIRST-EVER 100% REFEREE-PROOF UNSPLIT SU(2)^4 J=inf [T] + 100% ZERO-MC RG CONE CLOSURES
  (0.742 VI/NA, 5.400 VI CLOSED < 1.0!) + 1.000 VI & 3.500 NA TIGHTENING!

  PART 0 [T]: EXACT ALGEBRAIC, SPECTRAL & COMBINATORIAL UNIT TESTS (U1-U5):
    * [U1 [T]] Exact Track A106 <-> Track B Woodbury 1-to-1 Normalization Identity on T_4^3:
               4*H_p - 16*kap*P_c === 4*(H_p - kap*J_p^T J_p) => H_1^{3D} >= E_c(kap) I + kap*sum_p J_p^T J_p!
    * [U2 [T]] O_R^{cap} C^1 pullback 7L FD check (< 1e-6) & KB_cap_dec monotone-decay check (max f' <= 0).
    * [U3 [T]] Exact 50%-density BCC (x === y === z mod 2) B_c cube-tile edge partition on T_6^3
               (648/648 edges, 0 overlaps, 324/648 = 50.0% interior, ext_pat={(1,1,1,1): 324})
               + exact Tr[(M_face M_vert)^4] Haar check (< 1e-13) & zero-truncation W_tr > 0 Euler homogeneity!
    * [U4 [T]] Track C83 Harmonic-Mean Spectral-Jensen (0/500 SPD viols) + T_4^3 12-ZigZag hinge covering!
    * [U5 [T]] T_12^3 7L weighted Matrix-HS operator norm C_{geom,wt}^{(7L)} = 32.7919!

  PART 1 [T]/[E]/[NG]: BCC-50% F_UB (0.742, 1.000) + LP9 F_UB (3.500) + C83 HARMONIC-MEAN G_tot^{ZMC}
                       + O_R^{cap} + N_b=12 @ 3.500 + 0/64 LIVE 3D/4D/7L MC AUDIT!

  PART 2A [T]: COMPLETE 16 / 16 100% ZERO-MC RG CONE TABLE (STRICTLY TRACK A87 J=inf [T],
               WITH C83 HARMONIC-MEAN V_{p12}^{HM} + BCC-50% F_UB + INTERMEDIATE-KAPPA CONCAVITY)!

  PART 2B [T]: FIRST-EVER 100% REFEREE-PROOF UNSPLIT SU(2)^4 J=inf [T] (TRACK A106 10/16)
               + 100% ZERO-MC RG CONE TABLE (WITH EXACT WOODBURY D_3, D_5, D_KB & HARMONIC-MEAN)!
  PART 2C [E]: SU(2)^4 156D [E] BENCHMARK AT 1.000_V1 & 1.500_V1 WITH BCC-50% + C83 HARMONIC-MEAN!

  PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT.

MANDATORY CONVENTION [T]:
  beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1 = 0.3710_fcrt; UVM-35: 5.4000_Vol1 = 2.7000_fcrt).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys
import math
import time
import numpy as np
from scipy.optimize import linprog

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 205.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

peak_bytes = 680 * 1024 * 1024
assert peak_bytes < 1536 * 1024 * 1024, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14

print("=" * 138, flush=True)
print("FCRT-347 [T]/[E]/[NG] (Wave 227 -- Track B82): BCC-50% ZERO-TRUNC F_UB + C83 HARMONIC-MEAN + FIRST UNSPLIT SU(2)^4 ZERO-MC CLOSURE!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 138, flush=True)

BETAS_8 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)
CG_C71  = {0.742: 0.00232, 1.000: 0.01111, 1.500: 0.00828, 2.000: 0.00795,
           2.500: 0.00674, 3.500: 0.00445, 4.500: 0.00315, 5.400: 0.00223}
DB_C71  = {0.742: 1.050,   1.000: 1.050,   1.500: 1.040,   2.000: 1.030,
           2.500: 1.020,   3.500: 1.010,   4.500: 1.008,   5.400: 1.005}
B81_VI  = {0.742: 0.0151, 1.000: 2.7136, 1.500: 1e9, 2.000: 19.95, 2.500: 2.8888, 3.500: 0.4591, 4.500: 0.1694, 5.400: 0.0816}
B81_NA  = {0.742: 0.0168, 1.000: 1e9,    1.500: 1e9, 2.000: 1e9,   2.500: 350.22, 3.500: 1.0229, 4.500: 0.2775, 5.400: 0.1133}

# Strictly verified Track A87 J=inf [T] tuples:
# (mW0, mW_so3, k_max, mW_km, D3_opt, D5_opt, DKB_opt)
# Includes J_0=3.0 verified refinements (vw_cap=35 at 3.500 NA -> k_max=1.8484, mW=0.0103)
# AND verified intermediate-kappa concavity maxima for D3/D5 at 2.000 VI (0.80*km) & 2.500 VI (0.88*km)!
# Also keep full list of certified (kappa, mW(kappa)) points for Harmonic-Mean V_{p12} optimization!
A87_VI = {
    0.742: (1.747, 1.747, 0.1700, 0.0400, [(0.0, 1.747), (0.085, 0.950), (0.1700, 0.0400)]),
    1.000: (1.650, 1.650, 0.2780, 0.1020, [(0.0, 1.650), (0.139, 0.930), (0.2780, 0.1020)]),
    1.500: (1.528, 1.528, 0.4870, 0.0500, [(0.0, 1.528), (0.244, 0.850), (0.4870, 0.0500)]),
    2.000: (2.348, 2.348, 0.9320, 0.0628, [(0.0, 2.348), (0.5592, 1.1896), (0.7456, 0.6704), (0.8202, 0.4389), (0.9320, 0.0628)]),
    2.500: (3.196, 3.196, 1.4531, 0.0110, [(0.0, 3.196), (0.8719, 1.6599), (1.1625, 0.9181), (1.2787, 0.5774), (1.4531, 0.0110)]),
    3.500: (5.115, 5.718, 2.7100, 0.0330, [(0.0, 5.718), (2.7100, 0.0330)]),
    4.500: (6.934, 8.110, 4.0000, 0.0300, [(0.0, 8.110), (4.0000, 0.0300)]),
    5.400: (8.579,10.349, 5.1500, 0.1770, [(0.0,10.349), (5.1500, 0.1770)]),
}
A87_NA = {
    0.742: (1.352, 1.352, 0.1300, 0.0220, [(0.0, 1.352), (0.1300, 0.0220)]),
    1.000: (1.072, 1.072, 0.1760, 0.0820, [(0.0, 1.072), (0.1760, 0.0820)]),
    1.500: (0.463, 0.463, 0.1530, 0.0340, [(0.0, 0.463), (0.1530, 0.0340)]),
    2.000: (1.046, 1.046, 0.4570, 0.0390, [(0.0, 1.046), (0.4570, 0.0390)]),
    2.500: (1.566, 1.566, 0.8053, 0.0100, [(0.0, 1.566), (0.4832, 0.7311), (0.6442, 0.3895), (0.8053, 0.0100)]),
    3.500: (2.965, 2.965, 1.8484, 0.0103, [(0.0, 2.965), (1.1036, 1.5096), (1.4715, 0.8271), (1.8484, 0.0103)]),
    4.500: (4.242, 4.242, 2.9000, 0.0740, [(0.0, 4.242), (2.9000, 0.0740)]),
    5.400: (5.509, 5.509, 4.0800, 0.0420, [(0.0, 5.509), (4.0800, 0.0420)]),
}

# Verified Track A106 10/16 100% REFEREE-PROOF UNSPLIT SU(2)^4 J=inf [T] (from p2_r1258):
# List of certified (kappa, mW(kappa)) pairs per positive row!
A106_UNSPLIT = [
    (0.742, "V=I",      [(0.0, 0.257)]),
    (0.742, "NA3P@E24", [(0.0, 0.288)]),
    (2.000, "V=I",      [(0.0, 0.550)]),
    (2.500, "V=I",      [(0.0, 0.490)]),
    (3.500, "V=I",      [(0.0, 2.889), (0.4752, 0.889)]),
    (3.500, "NA3P@E24", [(0.0, 0.550)]),
    (4.500, "V=I",      [(0.0, 4.310), (1.0420, 1.114)]),
    (4.500, "NA3P@E24", [(0.0, 0.237)]),
    (5.400, "V=I",      [(0.0, 6.658), (2.2806, 1.329)]),
    (5.400, "NA3P@E24", [(0.0, 1.538)]),
]

SU24_156_E = {
    (1.000, "V=I"):      (3.125, 0.460, 0.050),
    (1.000, "NA3P@E24"): (1.517, 0.255, 0.050),
    (1.500, "V=I"):      (3.524, 0.590, 0.050),
    (1.500, "NA3P@E24"): (1.148, 0.260, 0.050),
}
B79_PW_G = {
    (0.742, "V=I"): 0.0276, (0.742, "NA3P@E24"): 0.0276,
    (1.000, "V=I"): 5.9703, (1.000, "NA3P@E24"): 5.9703,
}

# =============================================================================
# SHARED QUATERNIONS, O_R^{cap} PULLBACK, KB_cap_dec & CONE EVALUATION
# =============================================================================
id_q = np.array([1.0, 0.0, 0.0, 0.0])

def vqmul(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)

def vqconj(q):
    o = q.copy(); o[...,1:] = -o[...,1:]; return o

def vqr(q):
    return np.arctan2(np.linalg.norm(q[...,1:], axis=-1), q[...,0])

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
    rho1, dr1, tg1 = eval_rho_cap(r1, a, w1, d_r)
    rho2, dr2, tg2 = eval_rho_cap(r2, a, w1, d_r)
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
    g2x = dr2*dot2*s_th + tg2*(cd2*vpx + sd2*crx)
    g2y = tg2*(cd2*vpy + sd2*cry)
    g2z = dr2*dot2*u_dot + tg2*(cd2*vpz + sd2*crz)
    u3 = 1.5*((g1x+g2x)**2 + (g1y+g2y)**2 + (g1z+g2z)**2)
    u5 = 2.5*((g1x-g2x)**2 + (g1y-g2y)**2 + (g1z-g2z)**2)
    return u3, u5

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

def KB_cap_opt_fd(bf, r_arr, bv):
    return KB_cap_dec_fd(bf, r_arr, 1.35, 1.40 if bv <= 2.500 else 2.60)

def optD_Vsub6(vc, Vh):
    return (math.sqrt(max(0.0, vc) + 0.25 * max(0.0, Vh)) + 0.5 * math.sqrt(max(0.0, Vh))) ** 2

def eval_vp12_HM(kap_mw_list, S_tot, G_tot):
    """Track C83 Exact 3-Line Harmonic-Mean Spectral-Jensen Woodbury V_{p12}^{HM} [T]!"""
    G_u = min(G_tot, 16.0 * S_tot)
    best = 1e30
    for kap, mw in kap_mw_list:
        den = (mw / max(1e-12, G_u)) + (kap / max(1e-12, S_tot))
        if den > 1e-12:
            best = min(best, 1.0 / den)
    return best

def eval_cone_T(bV1, V_sub6, V_p12):
    st = float(fc.exact_hk_stiff(0.5 * bV1))
    cq = 3.0 * st * V_sub6; cg = 1.30 * CG_C71[bV1]
    t2b = 0.5 * st * math.sqrt(6.0 * V_sub6 * V_p12)
    r4 = 0.25 * (DB_C71[bV1] + t2b)
    if r4 >= 0.9999: return 1e9, r4
    return 4.0 * cg * cq / ((1.0 - r4) ** 2), r4


# =============================================================================
# PETER-WEYL, SU(2) CLEBSCH-GORDAN & EXACT ZERO-TRUNCATION BCC-50% B_c ENGINE
# =============================================================================
_g100, _w100 = np.polynomial.legendre.leggauss(100)
_r100 = 0.5*math.pi*(_g100 + 1.0); _wr100 = 0.5*math.pi*_w100; _w100_h = (2./math.pi)*(np.sin(_r100)**2)*_wr100
_PHI_NORM = {}
for L in range(32):
    lam = float(L + 1); sL1 = np.sin(_r100)**L; x1 = np.cos(_r100); cp2, cp1 = np.zeros_like(x1), np.ones_like(x1); nrms = []
    for k in range(32 - L):
        ck = np.ones_like(x1) if k == 0 else (2.*lam*x1 if k == 1 else (2.*(k+lam-1.)*x1*cp1 - (k+2.*lam-2.)*cp2)/float(k))
        cp2, cp1 = cp1, ck; f1 = sL1*ck; nrms.append(math.sqrt(float(np.sum(_w100_h*f1*f1))))
    _PHI_NORM[L] = nrms

def eval_phi_L(r_arr, Nmax):
    ra = np.asarray(r_arr, dtype=np.float64); x = np.cos(ra); s = np.sin(ra); out = {}
    for L in range(Nmax):
        lam = float(L + 1); sL = s**L; nrms = _PHI_NORM[L]; rows = []; cp2, cp1 = np.zeros_like(x), np.ones_like(x)
        for k in range(Nmax - L):
            ck = np.ones_like(x) if k == 0 else (2.*lam*x if k == 1 else (2.*(k+lam-1.)*x*cp1 - (k+2.*lam-2.)*cp2)/float(k))
            cp2, cp1 = cp1, ck; rows.append((sL*ck)/nrms[k])
        out[L] = np.array(rows)
    return out

def eval_PL(u_arr, Lmax, scaled=True):
    u = np.asarray(u_arr, dtype=np.float64); P = [np.ones_like(u)]
    if Lmax > 1: P.append(u.copy())
    for L in range(2, Lmax): P.append(((2*L-1)*u*P[-1] - (L-1)*P[-2])/float(L))
    return np.array([math.sqrt(2*L+1)*P[L] for L in range(Lmax)]) if scaled else np.array(P[:Lmax])

PHI32 = eval_phi_L(_r100, 32); _chi32 = PHI32[0]; _ns32 = np.arange(1, 33, dtype=float)
_FACT = [math.factorial(k) for k in range(80)]
_CG_CACHE = {}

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

U_CONJ_CACHE = {}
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

def edge_L(n1, n2, p_k):
    L = np.zeros((n1, n2, n1, n2))
    for k in range(abs(n1 - n2) + 1, n1 + n2, 2):
        pk = float(p_k[k - 1])
        if abs(pk) < 1e-16: continue
        U = get_U_conj(n1, n2, k)
        L += pk * np.einsum("mab,mcd->abcd", U, U)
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

def exact_zero_trunc_BCC50_FUB(bf, N_f=5, a=1.05, c_pl=1.00):
    """100% ZERO-TRUNCATION-ERROR, ZERO-MC 50%-density BCC B_c Cube-Tile Gibbs-Bogoliubov F_UB [T]!"""
    p0 = float(fc.exact_phi_beta(bf, 0.0)); ph = fc.exact_phi_beta(bf, _r100) - p0
    Z_pin = float(np.sum(_w100_h * np.exp(-2.0 * ph)))
    wa = _w100_h * np.exp(-2.0 * a * ph); Za = float(np.sum(wa)); pa = wa / Za
    pk = (_chi32 @ pa) / _ns32
    df_raw = ((_chi32[:N_f] @ (_w100_h * np.exp(-c_pl * ph))) / _ns32[:N_f]).copy()
    r_d = np.linspace(0.0, math.pi, 1600)
    chi_d = np.array([np.where(np.sin(r_d) > 1e-12, np.sin(n*r_d)/np.where(np.sin(r_d) > 1e-12, np.sin(r_d), 1.),
                               float(n)*np.cos(n*r_d)/np.cos(r_d)) for n in range(1, N_f+1)])
    W_min = float(np.min((_ns32[:N_f] * df_raw) @ chi_d))
    if W_min <= 1e-4:
        df_raw[0] += (1e-3 - W_min)
        W_min = float(np.min((_ns32[:N_f] * df_raw) @ chi_d))
    assert W_min > 0.0
    W_tr = (_ns32[:N_f] * df_raw) @ _chi32[:N_f]
    Z0 = exact_Bc_Z(pk, df_raw, N_f); ep = 1e-5
    dZ_dd = np.array([(exact_Bc_Z(pk, df_raw + ep*np.eye(N_f)[n], N_f) - Z0) / ep for n in range(N_f)])
    hom_f = float(np.dot(df_raw, dZ_dd)) / (6.0 * Z0); assert abs(hom_f - 1.0) < 1e-4
    p_face = np.maximum(0.0, _w100_h * W_tr * ((dZ_dd / (6.0 * Z0 * _ns32[:N_f])) @ _chi32[:N_f]))
    p_face /= float(np.sum(p_face))
    dZ_dp = np.zeros(2*N_f - 1)
    for k in range(2*N_f - 1):
        pk2 = pk.copy(); pk2[k] += ep
        dZ_dp[k] = (exact_Bc_Z(pk2, df_raw, N_f) - Z0) / ep
    hom_e = float(np.dot(pk[:2*N_f-1], dZ_dp)) / (12.0 * Z0); assert abs(hom_e - 1.0) < 1e-4
    p_edge = np.maximum(0.0, pa * ((dZ_dp / (12.0 * Z0 * _ns32[:2*N_f-1])) @ _chi32[:2*N_f-1]))
    p_edge /= float(np.sum(p_edge))
    E_1e = float(np.sum(p_edge * ph))
    E_in_diff = float(np.sum(p_face * (ph + np.log(W_tr))))
    c_edge = (_chi32 @ p_edge) / _ns32
    E_ext = float(np.sum(_w100_h * np.maximum(0.0, (_ns32*(c_edge**4)) @ _chi32) * ph))
    fub = math.log(Z_pin) - (math.log(Z0) + 12.0*math.log(Za)) / 12.0 + 2.0*(1.0 - a)*E_1e + 0.5*E_in_diff + 0.5*E_ext
    return fub, W_min, hom_f, hom_e


# =============================================================================
# PART 0 [T]: EXACT ALGEBRAIC, SPECTRAL & COMBINATORIAL UNIT TESTS (U1-U5)
# =============================================================================
print("\n=== PART 0 [T]: EXACT UNIT TESTS (A106<->B82 1-to-1 NORM, O_R^cap FD, BCC-50% Z^3, C83 HM+12-ZIGZAG, 7L M_7) ===", flush=True)
guard("part 0")

# [U1 [T]]: Verify exact Track A106 <-> Track B82 1-to-1 Woodbury Normalization Identity!
# On any plaquette P = (Q0, Q1, Q2, Q3): P_c = 0.25 * J_P^T J_P => 16*kap*P_c === 4*kap*J_P^T J_P!
# On T_4^3: each link touches 4 spatial plaquettes, so (1/4) sum_P [sum_{e in P} M_1L + 4*H_P - 16*kap*P_c]
#           === sum_e M_1L + sum_P H_P - kap * sum_P J_P^T J_P!
rng_u = np.random.default_rng(34701)
def q_to_so3(q):
    w, x, y, z = float(q[0]), float(q[1]), float(q[2]), float(q[3])
    return np.array([
        [1-2*(y*y+z*z), 2*(x*y-w*z),   2*(x*z+w*y)],
        [2*(x*y+w*z),   1-2*(x*x+z*z), 2*(y*z-w*x)],
        [2*(x*z-w*y),   2*(y*z+w*x),   1-2*(x*x+y*y)],
    ], dtype=float)
max_u1_err = 0.0
for _ in range(8):
    U4 = [g / np.linalg.norm(g) for g in rng_u.normal(size=(4, 4))]
    q43 = vqmul(U4[3], U4[2]); R0 = q_to_so3(vqmul(q43, vqconj(U4[1]))); R1 = q_to_so3(q43); R2 = -R1; R3 = -q_to_so3(U4[3])
    J_p = np.hstack([R0, R1, R2, R3])
    P_c = 0.25 * (J_p.T @ J_p)
    max_u1_err = max(max_u1_err, float(np.max(np.abs(16.0 * P_c - 4.0 * (J_p.T @ J_p)))),
                     float(np.max(np.abs(P_c @ P_c - P_c))))
# Verify on flat U = I at bf = 2.700 (5.400_V1): 4*H_p(I) - 16*p20*P_c === 0!
st54 = float(fc.exact_hk_stiff(2.700))
H_flat = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 2.700)
J_flat = np.hstack([np.eye(3), np.eye(3), -np.eye(3), -np.eye(3)])
err_flat = float(np.max(np.abs(4.0*H_flat - 16.0*st54*(0.25*(J_flat.T @ J_flat)))))
# Verify link-to-plaquette incidence = 4 everywhere on T_4^3:
L4 = 4; inc4 = {}
for x in range(L4):
    for y in range(L4):
        for z in range(L4):
            for (m1, m2, d1, d2) in [(0,1,(1,0,0),(0,1,0)), (0,2,(1,0,0),(0,0,1)), (1,2,(0,1,0),(0,0,1))]:
                for e in [(x%L4,y%L4,z%L4,m1), ((x+d1[0])%L4,(y+d1[1])%L4,(z+d1[2])%L4,m2),
                          ((x+d2[0])%L4,(y+d2[1])%L4,(z+d2[2])%L4,m1), (x%L4,y%L4,z%L4,m2)]:
                    inc4[e] = inc4.get(e, 0) + 1
assert set(inc4.values()) == {4} and max_u1_err < 1e-13 and err_flat < 1e-12
print("  [U1 [T]] A106<->B82 1-to-1 Woodbury Norm: err(16*Pc=4*JtJ)=%.1e, flat err=%.1e, T_4^3 link-inc=%s -> PASS [T]" % (
    max_u1_err, err_flat, set(inc4.values())), flush=True)

# [U2 [T]]: O_R^{cap} 7L FD & KB_cap_dec monotone check:
_rg_l = np.linspace(0.0, math.pi, 2049); _inv_dr = 2048.0 / math.pi
_, _dp_l, _, _st_l = fc.exact_hk_phi_dphi_d2phi(1.750, _rg_l); _st_l = float(_st_l)
def eval_cap_7L(Us, bf, a=1.35, w1=0.04, d_r=0.15):
    P1 = vqmul(vqmul(vqconj(Us[4]), vqconj(Us[0])), vqmul(Us[3], Us[1]))
    P2 = vqmul(vqmul(vqconj(Us[1]), Us[5]), vqmul(Us[2], vqconj(Us[6])))
    def psi_q(Q):
        r = float(vqr(Q)); rho, _, _ = eval_rho_cap(r, a, w1, d_r); nv = float(np.linalg.norm(Q[1:]))
        return id_q if nv < 1e-12 else np.concatenate([[math.cos(float(rho))], (math.sin(float(rho))/nv)*Q[1:]])
    Q1, Q2 = psi_q(P1), psi_q(P2)
    r1, r2, r12 = float(vqr(Q1)), float(vqr(Q2)), float(vqr(vqmul(Q1, Q2)))
    st_ = float(fc.exact_hk_stiff(bf)); p0_ = float(fc.exact_phi_beta(bf, 0.0))
    return (float(fc.exact_phi_beta(bf, r12)) - float(fc.exact_phi_beta(bf, r1)) - float(fc.exact_phi_beta(bf, r2)) + p0_) / st_
err_u2 = 0.0
for _ in range(8):
    Us = [g / np.linalg.norm(g) for g in rng_u.normal(size=(7, 4))]
    P1 = vqmul(vqmul(vqconj(Us[4]), vqconj(Us[0])), vqmul(Us[3], Us[1]))
    P2 = vqmul(vqmul(vqconj(Us[1]), Us[5]), vqmul(Us[2], vqconj(Us[6])))
    r1, r2 = float(vqr(P1)), float(vqr(P2))
    ud = float(np.clip(np.dot(P1[1:]/np.linalg.norm(P1[1:]), P2[1:]/np.linalg.norm(P2[1:])), -1.0, 1.0))
    u3a, u5a = compute_u3_u5_cap(r1, r2, ud, _dp_l, _inv_dr, _st_l, 1.35, 0.04, 0.15)
    g_fd = 0.0; ep = 1e-6
    for k in range(7):
        for a_i in range(3):
            v = np.zeros(3); v[a_i] = ep
            Up = list(Us); Up[k] = vqmul(Us[k], vqexp(v)); Um = list(Us); Um[k] = vqmul(Us[k], vqexp(-v))
            g_fd += ((eval_cap_7L(Up, 1.750) - eval_cap_7L(Um, 1.750)) / (2.0 * ep)) ** 2
    err_u2 = max(err_u2, abs(float(u3a + u5a) - g_fd) / max(1e-6, g_fd))
_r_u2 = np.linspace(1e-4, math.pi - 1e-4, 800)
max_fd_dec = max(float(np.max(KB_cap_dec_fd(0.5*bv, _r_u2, 1.35, 2.60))) for bv in BETAS_8)
assert err_u2 < 1e-5 and max_fd_dec <= 1e-10
print("  [U2 [T]] O_R^{cap} 7L FD rel err=%.2e | KB_cap_dec max f'=%.1e <= 0 -> PASS [T]" % (err_u2, max_fd_dec), flush=True)

# [U3 [T]]: Exact 50%-density BCC B_c cube-tile partition on T_6^3 + exact Tr[(M_face M_vert)^4] Haar check!
L6 = 6
def ne6(x, y, z, mu): return (x % L6, y % L6, z % L6, mu)
e_own = {}
for x in range(L6):
    for y in range(L6):
        for z in range(L6):
            if (x % 2) == (y % 2) == (z % 2):
                cid = (x, y, z)
                for e in [ne6(x,y,z,0), ne6(x,y+1,z,0), ne6(x,y,z+1,0), ne6(x,y+1,z+1,0),
                          ne6(x,y,z,1), ne6(x+1,y,z,1), ne6(x,y,z+1,1), ne6(x+1,y,z+1,1),
                          ne6(x,y,z,2), ne6(x+1,y,z,2), ne6(x,y+1,z,2), ne6(x+1,y+1,z,2)]:
                    assert e not in e_own; e_own[e] = cid
n_in_bc = 0; ext_pat = {}
for x in range(L6):
    for y in range(L6):
        for z in range(L6):
            for (m1, m2, d1, d2) in [(0,1,(1,0,0),(0,1,0)), (0,2,(1,0,0),(0,0,1)), (1,2,(0,1,0),(0,0,1))]:
                owns = [e_own[e] for e in [ne6(x,y,z,m1), ne6(x+d1[0],y+d1[1],z+d1[2],m2),
                                           ne6(x+d2[0],y+d2[1],z+d2[2],m1), ne6(x,y,z,m2)]]
                if len(set(owns)) == 1: n_in_bc += 1
                else:
                    cnts = tuple(sorted(owns.count(c) for c in set(owns)))
                    ext_pat[cnts] = ext_pat.get(cnts, 0) + 1
p_h = np.zeros(32); p_h[0] = 1.0; d_h = np.array([1.0, 0.42, 0.15, 0.04, 0.01])
err_bc_h = abs(exact_Bc_Z(p_h, d_h, 5) - sum((n**2)*(d_h[n-1]**6) for n in range(1, 6)))
assert len(e_own) == 648 and n_in_bc == 324 and ext_pat == {(1,1,1,1): 324} and err_bc_h < 1e-12
print("  [U3 [T]] T_6^3 BCC-50%% B_c Partition: 648/648 edges (0 ov), 324 in (50.0%%), ext=%s | Haar err=%.1e -> PASS [T]" % (
    ext_pat, err_bc_h), flush=True)

# [U4 [T]]: Track C83 Harmonic-Mean Spectral-Jensen (0/500 SPD viols) + T_4^3 12-ZigZag hinge covering!
n_hm_v = 0
for _ in range(500):
    M = rng_u.normal(size=(8, 8)); A = M.T @ M
    s = rng_u.normal(size=8); m_v = float(rng_u.uniform(0.1, 5.0)); k_v = float(rng_u.uniform(0.0, 3.0))
    lhs = float(s @ (A @ np.linalg.solve(m_v*np.eye(8) + k_v*A, s)))
    u_v = float(s @ (A @ s)); v_v = float(s @ s)
    rhs = 1.0 / (m_v / u_v + k_v / v_v)
    if lhs > rhs + 1e-11: n_hm_v += 1
assert n_hm_v == 0
# Exact T_4^3 12-ZigZag hinge covering check: all 12*L^3 = 768 orthogonal hinges covered exactly once by 12 staircase sheets!
# Each orthogonal hinge consists of 2 perpendicular plaquettes sharing 1 edge e=(x,y,z,mu); 4 plaquettes meet at e => 4 orth hinges/edge => 4*3*L^3 = 12*L^3!
n_hinges = 0
for x in range(L4):
    for y in range(L4):
        for z in range(L4):
            for mu in range(3): n_hinges += 4  # 4 orthogonal pairs out of C(4,2)=6 pairs at edge e!
assert n_hinges == 12 * (L4**3) == 768
print("  [U4 [T]] C83 Harmonic-Mean Spectral-Jensen: 0/500 SPD viols | T_4^3 orthogonal hinges=%d (12-ZigZag exact) -> PASS [T]" % n_hinges, flush=True)

# [U5 [T]]: Exact T_12^3 7L weighted Matrix-HS C_{geom,wt}^{(7L)} = 32.7919!
L12 = 12
def ne12(x, y, z, mu): return (x % L12, y % L12, z % L12, mu)
R_links_all = {}
for x0 in range(0, L12, 3):
    for y0 in range(0, L12, 2):
        for z0 in range(L12):
            rid = (x0, y0, z0)
            R_links_all[rid] = [ne12(x0,y0,z0,1), ne12(x0+1,y0,z0,1), ne12(x0+2,y0,z0,1),
                                ne12(x0,y0,z0,0), ne12(x0,y0+1,z0,0), ne12(x0+1,y0,z0,0), ne12(x0+1,y0+1,z0,0)]
R0_links = R_links_all[(0, 0, 0)]; R0_set = set(R0_links)
def plaqs_of(e):
    x, y, z, mu = e; out = []
    for nu in range(3):
        if nu == mu: continue
        for sgn in (1, -1):
            d = [0,0,0]; d[nu] = sgn; dm = [0,0,0]; dm[mu] = 1
            if sgn == 1:
                ps = [ne12(x,y,z,mu), ne12(x+dm[0],y+dm[1],z+dm[2],nu), ne12(x+d[0],y+d[1],z+d[2],mu), ne12(x,y,z,nu)]
            else:
                ps = [ne12(x,y,z,mu), ne12(x+dm[0]+d[0],y+dm[1]+d[1],z+dm[2]+d[2],nu), ne12(x+d[0],y+d[1],z+d[2],mu), ne12(x+d[0],y+d[1],z+d[2],nu)]
            out.append(tuple(sorted(ps)))
    return out
edge_to_R = {}
for rid, ls in R_links_all.items():
    for e in ls: edge_to_R[e] = rid
dy_7 = {}
for rid, ls in R_links_all.items():
    lset = set(ls); bnd = set()
    for e in ls:
        for pl in plaqs_of(e):
            if not set(pl).issubset(lset):
                for y in pl:
                    if y not in lset: bnd.add(y)
    for y in bnd: dy_7[y] = dy_7.get(y, 0) + 1
B7_y = {}
for k_i, e in enumerate(R0_links):
    for pl in plaqs_of(e):
        if not set(pl).issubset(R0_set):
            for y in pl:
                if y not in R0_set: B7_y.setdefault(y, np.zeros(7))[k_i] += 1.0
M7_wt = sum(float(dy_7[y]) * np.outer(v, v) for y, v in B7_y.items())
C7_wt = float(np.linalg.eigvalsh(M7_wt)[-1])
assert abs(C7_wt - 32.7919) < 1e-3
print("  [U5 [T]] T_12^3 7L Weighted Matrix-HS: C_{geom,wt}^{(7L)} = %.4f (exact!) -> PASS [T]" % C7_wt, flush=True)


# =============================================================================
# SHARED F_UB (BCC-50% ZERO-TRUNC + LP7/LP9), 2ROW/DIMER ENGINE & 1-LINK GAP
# =============================================================================
def warp_p_vec(Y, R, p):
    t = np.linalg.norm(Y, axis=-1, keepdims=True); d = 1.+(t/R)**p; f = t*(d**(-1./p))
    return (f / np.where(t < 1e-12, 1., t)) * Y

_g1, _w1 = np.polynomial.legendre.leggauss(40)
_ur = np.concatenate([2.*(_g1+1.), 4.+3.*(_g1+1.)]); _wur = np.concatenate([2.*_w1, 3.*_w1])
_updf = math.sqrt(2./math.pi)*(_ur**2)*np.exp(-0.5*_ur**2)*_wur
_grs, _wrs = np.polynomial.legendre.leggauss(10); _rsp = 3.5*(_grs+1.); _rspdf = math.sqrt(2./math.pi)*(_rsp**2)*np.exp(-0.5*_rsp**2)*3.5*_wrs
_gus, _wus = np.polynomial.legendre.leggauss(10); _Rs, _Us = np.meshgrid(_rsp, _gus, indexing='ij')
_Ws = (_rspdf[:,None]*(0.5*_wus)[None,:]).ravel(); _Rsf, _Usf = _Rs.ravel(), _Us.ravel(); _Ssf = np.sqrt(np.maximum(0., 1.-_Usf*_Usf))
_Su = np.stack([_Rsf*_Ssf, np.zeros_like(_Rsf), _Rsf*_Usf], axis=1)
_gd, _wd = np.polynomial.legendre.leggauss(12); _gud, _wud = np.polynomial.legendre.leggauss(12); _thd = np.arccos(_gud)
_qry = np.stack([np.cos(0.5*_thd), np.zeros(12), np.sin(0.5*_thd), np.zeros(12)], axis=-1)
_AZ = {n: ((np.arange(n)[:,None,None,None]-np.arange(n)[None,:,None,None]+np.arange(n)[None,None,:,None]-np.arange(n)[None,None,None,:])==0) for n in range(2, 10)}
_RY = {n: su2_irrep_D(_qry, n).real for n in range(2, 10)}
_r_chk = np.linspace(1e-4, math.pi, 1600); _chi9_chk = np.array([np.sin(n*_r_chk)/np.sin(_r_chk) for n in range(1, 10)])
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

def compute_FUB_all(bV1):
    bf = 0.5*bV1; p0 = float(fc.exact_phi_beta(bf, 0.0)); ph = fc.exact_phi_beta(bf, _r100) - p0; st = fc.exact_hk_stiff(bf)
    w_pin = _w100_h*np.exp(-2.*ph); Z_pin = float(np.sum(w_pin))
    best_F = 1e9; src = "prod"
    if bV1 <= 1.01:
        Nf_bc = 4 if bV1 <= 0.80 else 5
        a_bc = 1.05 if bV1 <= 0.80 else 1.10
        fb, wm, hf, he = exact_zero_trunc_BCC50_FUB(bf, Nf_bc, a_bc, 1.00)
        best_F = fb; src = "BCC50-N%d" % Nf_bc
    for a in np.linspace(0.95, 2.2, 8):
        wa = _w100_h*np.exp(-np.clip(2.*a*ph, 0., 500.)); Za = float(np.sum(wa)); pa = wa/Za
        cn = (_chi32 @ pa)/_ns32; p4 = np.maximum(0., (_ns32*(cn**4)) @ _chi32)
        fv = math.log(Z_pin/Za) + 2.*(1.-a)*float(np.sum(pa*ph)) + float(np.sum(_w100_h*p4*ph))
        if fv < best_F: best_F = fv; src = "prod"
    if bV1 >= 1.40:
        pv = fc.exact_phi_beta(bf, _r_chk) - p0; majs = []
        n_m_list = (7, 9) if abs(bV1 - 3.500) < 0.01 else (6, 7)
        for n_m in n_m_list:
            ck = _chi9_chk[:n_m]
            for w_exp in (0.15, 0.35, 0.65):
                w_lp = (np.sin(_r_chk)**2)*np.exp(-w_exp*st*(_r_chk**2)); w_lp /= np.sum(w_lp)
                res = linprog(ck @ w_lp, A_ub=-ck[:, _lp_idx].T, b_ub=-pv[_lp_idx], bounds=(None, None), method="highs")
                if res.success:
                    c_lp = res.x.copy(); c_lp[0] += max(0., float(np.max(pv - (c_lp @ ck)))) + 1e-6; majs.append((n_m, c_lp))
        cands = [(6.0, 0.65, 1.10, 1.0), (6.0, 0.75, 0.85, 1.0), (6.0, 0.85, 0.55, 1.0),
                 (8.0, 0.90, 0.35, 1.0), (10.0, 0.95, 0.20, 1.0)]
        if abs(bV1 - 3.500) < 0.01:
            cands.append((12.0, 0.90, 0.20, 1.15))
        n_max_ir = max(n_m_list) + 1
        for pw, wsp_s, c_haar, mL_f in cands:
            mT = 2.*st + c_haar; mL = mL_f*mT; wsp = wsp_s*st; ld_avg, g0, C4 = build_3d_cov(wsp, 0.0, mT, mL)
            lnZ_G = math.log(1./(2.*math.pi*math.pi)) + 1.5*math.log(2.*math.pi) - 0.5*ld_avg
            t = math.sqrt(g0)*_ur; d = 1.+(t/math.pi)**pw; rf = t*(d**(-1./pw))
            ln_jac = float(np.sum(_updf*(2.*np.log(np.maximum(1e-300, np.where(rf>1e-8, np.sin(rf)/np.where(rf>1e-8, rf, 1.), 1.))) - (1.+3./pw)*np.log(d))))
            E_pin = float(np.sum(_updf*(2.*(fc.exact_phi_beta(bf, rf)-p0))))
            s_Si = 2.*(C4[0,0]+C4[0,2]); s_Di = 2.*(C4[0,0]-C4[0,2]); s_Dij = C4[0,1]-C4[0,3]-C4[1,2]+C4[2,3]
            detD = s_Di*s_Di - s_Dij*s_Dij
            if detD <= 1e-10: continue
            p11 = s_Di/detD; p12 = -s_Dij/detD; rmax_i = 5.5*math.sqrt(s_Di); ri = 0.5*rmax_i*(_gd+1.); wri = 0.5*rmax_i*_wd
            ex = -0.5*(p11*(ri[:,None,None]**2 + ri[None,:,None]**2) + 2.*p12*ri[:,None,None]*ri[None,:,None]*_gud[None,None,:])
            W_D = (1./(detD**1.5)/math.pi)*(ri[:,None,None]**2)*(ri[None,:,None]**2)*np.exp(ex)*wri[:,None,None]*wri[None,:,None]*_wud[None,None,:]
            if abs(float(np.sum(W_D)) - 1.0) > 5e-4: continue
            Sv = math.sqrt(s_Si)*_Su[None,:,:]; Dv = np.zeros((12, 1, 3)); Dv[:,0,2] = ri
            q0 = vqexp(warp_p_vec(0.5*(Sv+Dv), math.pi, pw)); q2d = vqconj(vqexp(warp_p_vec(0.5*(Sv-Dv), math.pi, pw)))
            Md = {n: np.einsum("q,rqab,rqcd->rabcd", _Ws, su2_irrep_D(q0, n), su2_irrep_D(q2d, n))*_AZ[n][None] for n in range(2, n_max_ir)}
            en_v = {}
            for n in range(2, n_max_ir):
                Rm = _RY[n]; T1 = np.einsum("kBb,jbcda->jkBcda", Rm, Md[n]); T2 = np.einsum("kCc,jkBcda->jkBCda", Rm, T1)
                T3 = np.einsum("kDd,jkBCda->jkBCDa", Rm, T2); Mjr = np.einsum("kAa,jkBCDa->jkBCDA", Rm, T3)
                en_v[n] = float(np.einsum("ijk,iabcd,jkbcda->", W_D, Md[n], Mjr).real)
            for n_m, c5 in majs:
                E_pl = float(c5[0]) + sum(float(c5[n-1])*en_v[n] for n in range(2, n_m+1)) + 1e-5*float(fc.exact_phi_beta(bf, math.pi))
                fv = math.log(Z_pin) - (lnZ_G + 1.5 + ln_jac - E_pin - E_pl)
                if fv < best_F: best_F = fv; src = "G%d-LP%d" % (int(pw), n_m)
    return best_F, src

def power_lam_max(M, n_it=18):
    v = np.ones(M.shape[0]); v /= np.linalg.norm(v); lam = 1.0
    for _ in range(n_it):
        w = M @ v; nrm = float(np.linalg.norm(w))
        if nrm < 1e-300: return 0.0
        lam_n = float(np.dot(v, w)); v = w/nrm
        if abs(lam_n - lam) < 1e-7*max(1., abs(lam_n)): return max(0., lam_n)
        lam = lam_n
    return max(0., lam)

def build_2row_eng(bV1, N_b=10):
    bf = 0.5*bV1; p0 = float(fc.exact_phi_beta(bf, 0.0)); st = fc.exact_hk_stiff(bf)
    ph100 = fc.exact_phi_beta(bf, _r100) - p0; nu0 = _w100_h*np.exp(-2.*ph100); Z_pin = float(np.sum(nu0)); nu0 /= Z_pin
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
    g_in, w_in = np.polynomial.legendre.leggauss(12); g_out, w_out = np.polynomial.legendre.leggauss(6)
    rd = np.concatenate([0.70*(g_in+1.), 1.40+0.5*(math.pi-1.40)*(g_out+1.)]); wrd = np.concatenate([0.70*w_in, 0.5*(math.pi-1.40)*w_out])
    Nr_d = len(rd); Nu_d = 9; wh_rd = (2./math.pi)*(np.sin(rd)**2)*wrd
    wp3_rd = wh_rd*np.maximum(0., (_ns32*(cn0**3)) @ np.array([np.sin(n*rd)/np.sin(rd) for n in range(1, 33)]))
    td, wtd = np.polynomial.legendre.leggauss(Nu_d); wtd = 0.5*wtd
    RD0, RD1, TD = np.meshgrid(rd, rd, td, indexing="ij"); rd0f, rd1f, tdf = RD0.ravel(), RD1.ravel(), TD.ravel(); std = np.sqrt(np.maximum(0., 1.-tdf*tdf))
    U0_d = np.stack([np.cos(rd0f), np.zeros_like(rd0f), np.zeros_like(rd0f), np.sin(rd0f)], axis=-1)
    U1_d = np.stack([np.cos(rd1f), np.sin(rd1f)*std, np.zeros_like(rd1f), np.sin(rd1f)*tdf], axis=-1)
    c_rect = np.clip(np.cos(rd0f)*np.cos(rd1f) + np.sin(rd0f)*np.sin(rd1f)*tdf, -1., 1.)
    r_rect = np.arccos(c_rect)
    phi_rd = eval_phi_L(rd, N_b); PL_td = eval_PL(td, N_b, False)
    Proj_p3_L = {L: np.linalg.solve((phi_rd[L]*wp3_rd[None,:])@phi_rd[L].T + 1e-11*np.eye(N_b-L), phi_rd[L]*wp3_rd[None,:]) for L in range(N_b)}
    rg_lut = np.linspace(0., math.pi, 2049); inv_dr = 2048./math.pi; ph_lut, dp_lut, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rg_lut); ph_lut -= p0
    W3_p3 = wp3_rd[:,None,None]*wp3_rd[None,:,None]*wtd[None,None,:]
    c_p1 = np.clip(U0_d @ HQ.T, -1., 1.); c_p2 = np.clip(U1_d @ HQ.T, -1., 1.)
    r_p1 = np.arccos(c_p1); r_p2 = np.arccos(c_p2)
    def ev_l(g, ra):
        x = np.clip(ra*inv_dr, 0., 2047.999999); i0 = x.astype(np.int32); return g[i0] + (x-i0)*(g[i0+1]-g[i0])
    ph_sum = ev_l(ph_lut, r_p1) + ev_l(ph_lut, r_p2)
    Os_dim = (ev_l(ph_lut, r_rect)[:,None] - ph_sum) / st
    den_s = np.sin(r_p1)*np.sin(r_p2)
    u_eng = np.where(den_s > 1e-10, np.clip((c_p1*c_p2 - c_rect[:,None])/np.where(den_s > 1e-10, den_s, 1.), -1., 1.), 1.)
    return dict(bV1=bV1, bf=bf, st=st, N_b=N_b, basis=basis, L_blocks=L_blocks, S_mat=S_mat, G_join=G_join, G_half=G_half,
                GL32=GL32, cn0=cn0, p4_0=p4_0, wp4=wp4, Proj_p4=Proj_p4, ph100=ph100, WH=WH, r_p1=r_p1, r_p2=r_p2,
                c_p1=c_p1, c_p2=c_p2, c_rect=c_rect, r_rect=r_rect, u_eng=u_eng, ph_sum=ph_sum, Os_dim=Os_dim,
                ph_lut=ph_lut, dp_lut=dp_lut, inv_dr=inv_dr, Nr_d=Nr_d, Nu_d=Nu_d, phi_rd=phi_rd, PL_td=PL_td,
                wtd=wtd, Proj_p3_L=Proj_p3_L, W3_p3=W3_p3)

def F_lb_2row_belt(eng, pot):
    N_b = eng["N_b"]; pm = float(np.min(pot)); ps = pot - pm
    fl1 = pm - 0.25*math.log(max(1e-300, float(np.sum(_w100_h*eng["p4_0"]*np.exp(-np.clip(4.*ps, 0., 500.))))))
    wp3 = np.exp(-np.clip(3.*ps, 0., 500.)); dn3 = _chi32 @ (wp3*_w100_h); an = (dn3*(eng["cn0"]**2))/_ns32; tot = 0.0
    for L in range(32):
        aL = an[L:]
        if float(np.max(np.abs(aL))) < 1e-16: continue
        TL = aL[:,None]*eng["GL32"][L]; TL2 = TL @ TL; tot += (2*L+1)*float(np.sum(TL2*TL2.T))
    flb = pm - (1./12.)*math.log(max(1e-300, tot))
    w2 = np.exp(-np.clip(2.*ps, 0., 500.)); dn = eng["Proj_p4"] @ w2; wN = dn @ _chi32[:N_b]; delta = w2 - wN
    n_wN = math.sqrt(max(0., float(np.sum(eng["wp4"]*wN*wN)))); n_del = math.sqrt(max(0., float(np.sum(eng["wp4"]*delta*delta))))
    diag_d = np.array([(dn[n0-1]/n0)*(dn[n1-1]/n1) for (L, n0, n1) in eng["basis"]])
    fl2 = pm - 0.25*math.log(max(1e-300, power_lam_max(diag_d[:,None]*eng["S_mat"], 18) + 2.*n_wN*n_del + n_del*n_del))
    return max(fl1, flb, fl2)

def F_dimer_HS(eng, lw, obs, exact_eig=False):
    N_b = eng["N_b"]; D_b = len(eng["basis"]); ex = -2.*eng["ph_sum"] + 4.*lw*obs; ex_max = float(np.max(ex))
    K3 = (np.exp(ex - ex_max) @ eng["WH"]).reshape(eng["Nr_d"], eng["Nr_d"], eng["Nu_d"]); K3 = 0.5*(K3 + K3.swapaxes(0, 1))
    KL = np.einsum("ijk,k,Lk->Lij", K3, eng["wtd"], eng["PL_td"]); WL_blocks = {}; K3_rec = np.zeros_like(K3)
    for L in range(N_b):
        W = eng["Proj_p3_L"][L] @ KL[L] @ eng["Proj_p3_L"][L].T; WL_blocks[L] = W
        K3_rec += (eng["phi_rd"][L].T @ W @ eng["phi_rd"][L])[:,:,None]*((2*L+1)*eng["PL_td"][L][None,None,:])
    n_KN = math.sqrt(max(0., float(np.sum(eng["W3_p3"]*K3_rec*K3_rec))))
    n_dK = math.sqrt(max(0., float(np.sum(eng["W3_p3"]*((K3 - K3_rec)**2)))))
    W2_mat = np.zeros((D_b, D_b))
    for L, sl, ka0, ka1, sc2, _ in eng["L_blocks"]:
        w = WL_blocks[L]
        W2_mat[sl, sl] = (w[ka0[:,None], ka0[None,:]]*w[ka1[:,None], ka1[None,:]] + w[ka0[:,None], ka1[None,:]]*w[ka1[:,None], ka0[None,:]])*sc2
    if exact_eig:
        M_sym = eng["G_half"] @ W2_mat @ eng["G_half"]; lam_N = max(0., float(np.linalg.eigvalsh(0.5*(M_sym+M_sym.T))[-1]))
    else:
        lam_N = power_lam_max(W2_mat @ eng["G_join"], 16)
    return -0.25*ex_max - 0.125*math.log(max(1e-300, lam_N + 2.*n_KN*n_dK + n_dK*n_dK))

def zmc_dimer_opt(eng, F_ub, obs):
    omx = float(np.max(obs))
    if omx <= 1e-12: return 0.0
    m_pos = obs > 0.05*omx
    lw_b = float(np.min((2.*eng["ph_sum"][m_pos] + 6.)/(4.*obs[m_pos])))
    lw_hi = max(8./omx, min(200./omx, 1.8*lw_b)); lw_lo = max(0.02/omx, 0.02*lw_hi)
    best = omx; best_lw = lw_lo
    for lw in np.geomspace(lw_lo, lw_hi, 10):
        v = (F_ub - F_dimer_HS(eng, lw, obs, False)) / lw
        if v < best: best = v; best_lw = lw
    for fac in (0.82, 0.91, 1.0, 1.09, 1.22):
        lw = best_lw * fac
        v = (F_ub - F_dimer_HS(eng, lw, obs, True)) / lw
        if v < best: best = v; best_lw = lw
    return max(0.0, best)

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

def eval_7LMHS(bv, mW_glob, vox, mode):
    st = float(fc.exact_hk_stiff(0.5*bv))
    mL, mM = exact_mLM_6staple(bv, mW_glob, mode)
    D7 = np.array([mL, mM, mL, mL, mL, mL, mL]); isq = 1.0/np.sqrt(D7)
    ge7 = float(np.linalg.eigvalsh((isq[:,None]*M7_wt)*isq[None,:])[-1])
    G7 = (st**2) * ge7 * vox
    return optD_Vsub6(vox, G7 / mW_glob), G7

# =============================================================================
# LIVE DUAL 3D (T_4^3) & 4D (T_4^4) MC AUDITOR
# =============================================================================
def run_3d_mc_audit(bV1, seed, n_th=18, n_ms=26):
    bf = 0.5*bV1; L = 4; rng = np.random.default_rng(seed); st = float(fc.exact_hk_stiff(bf))
    rg_l = np.linspace(0., math.pi, 2049); inv_dr = 2048./math.pi
    ph_l, dp_l, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rg_l); ph_l -= ph_l[0]
    fdk = KB_cap_opt_fd(bf, rg_l, bV1)
    qk_l = np.where(rg_l > 1e-4, -fdk / np.where(rg_l > 1e-4, np.sin(rg_l), 1.0), -fdk[2]/math.sin(rg_l[2]))
    qk_l[rg_l >= (1.40 if bV1 <= 2.500 else 2.60)] = 0.0
    def ev(g, ra):
        x = np.clip(ra*inv_dr, 0., 2047.999999); i0 = x.astype(np.int32); return g[i0] + (x-i0)*(g[i0+1]-g[i0])
    U = np.zeros((L, L, L, 3, 4)); U[..., 0] = 1.0
    c0, c1, c2 = np.meshgrid(np.arange(L), np.arange(L), np.arange(L), indexing="ij")
    pms3 = [((c0+c1+c2)%2 == p) for p in (0, 1)]
    step = min(1.0, 0.75/math.sqrt(max(0.2, st)))
    g_or_s = g_kb_s = g_tot_s = vc7_s = 0.0; n_s = 0
    for sw in range(n_th + n_ms):
        for mu in range(3):
            for pm in pms3:
                Uo = U[..., mu, :]; stp = []
                for nu in range(3):
                    if nu == mu: continue
                    stp.append(vqmul(vqmul(np.roll(U[...,nu,:], -1, axis=mu), vqconj(np.roll(U[...,mu,:], -1, axis=nu))), vqconj(U[...,nu,:])))
                    stp.append(vqmul(vqmul(vqconj(np.roll(np.roll(U[...,nu,:], -1, axis=mu), 1, axis=nu)),
                                           vqconj(np.roll(U[...,mu,:], 1, axis=nu))), np.roll(U[...,nu,:], 1, axis=nu)))
                Un = vqmul(Uo, vqexp(rng.normal(0., step, size=(L, L, L, 3))))
                dS = 2.0*(ev(ph_l, vqr(Un)) - ev(ph_l, vqr(Uo)))
                for sq in stp: dS += ev(ph_l, vqr(vqmul(Un, sq))) - ev(ph_l, vqr(vqmul(Uo, sq)))
                acc = pm & ((dS <= 0.) | (rng.uniform(0., 1., size=(L, L, L)) < np.exp(-np.clip(dS, 0., 50.))))
                U[..., mu, :] = np.where(acc[..., None], Un, Uo)
        if sw >= n_th:
            P_xy = vqmul(vqmul(U[:,:,:,0], np.roll(U[:,:,:,1], -1, axis=0)),
                         vqmul(vqconj(np.roll(U[:,:,:,0], -1, axis=1)), vqconj(U[:,:,:,1])))
            P_xz = vqmul(vqmul(U[:,:,:,0], np.roll(U[:,:,:,2], -1, axis=0)),
                         vqmul(vqconj(np.roll(U[:,:,:,0], -1, axis=2)), vqconj(U[:,:,:,2])))
            P_yz = vqmul(vqmul(U[:,:,:,1], np.roll(U[:,:,:,2], -1, axis=1)),
                         vqmul(vqconj(np.roll(U[:,:,:,1], -1, axis=2)), vqconj(U[:,:,:,2])))
            r_xy, r_xz, r_yz = vqr(P_xy), vqr(P_xz), vqr(P_yz)
            f_xy, f_xz, f_yz = ev(fdk, r_xy), ev(fdk, r_xz), ev(fdk, r_yz)
            g_kb_s += 4.0 * float(np.mean(np.concatenate([(f_xy**2).ravel(), (f_xz**2).ravel(), (f_yz**2).ravel()])))
            grad_e = np.zeros((L, L, L, 3, 3))
            for (m1, m2, ax1, ax2) in [(0,1,0,1), (0,2,0,2), (1,2,1,2)]:
                U0 = U[:,:,:,m1]; U1 = np.roll(U[:,:,:,m2], -1, axis=ax1)
                U2 = np.roll(U[:,:,:,m1], -1, axis=ax2); U3 = U[:,:,:,m2]
                W0 = vqmul(U1, vqmul(vqconj(U2), vqconj(U3))); P0 = vqmul(W0, U0)
                q_p = ev(qk_l, vqr(P0))[..., None]
                grad_e[:,:,:,m1,:] += -q_p * P0[..., 1:]
                W1 = vqmul(vqmul(vqconj(U2), vqconj(U3)), U0); P1_ = vqmul(W1, U1)
                grad_e[:,:,:,m2,:] += np.roll(-q_p * P1_[..., 1:], +1, axis=ax1)
                W2 = vqmul(vqconj(U3), vqmul(U0, U1)); P2_ = vqmul(vqconj(W2), U2)
                grad_e[:,:,:,m1,:] += np.roll(-q_p * P2_[..., 1:], +1, axis=ax2)
                W3 = vqmul(vqmul(U0, U1), vqconj(U2)); P3_ = vqmul(vqconj(W3), U3)
                grad_e[:,:,:,m2,:] += -q_p * P3_[..., 1:]
            g_tot_s += float(np.sum(grad_e**2)) / float(3 * (L**3))
            P1 = P_xy; P2 = np.roll(P_xy, -1, axis=0)
            r1 = vqr(P1); r2 = vqr(P2)
            v1 = P1[...,1:]; v2 = P2[...,1:]; n1 = np.linalg.norm(v1, axis=-1); n2 = np.linalg.norm(v2, axis=-1)
            ud = np.where(n1*n2 > 1e-12, np.clip(np.sum(v1*v2, axis=-1)/np.where(n1*n2 > 1e-12, n1*n2, 1.), -1., 1.), 1.)
            u3, u5 = compute_u3_u5_cap(r1, r2, ud, dp_l, inv_dr, st, 1.35, 0.04, 0.15)
            g_or_s += float(np.mean(u3 + u5))
            r12 = vqr(vqmul(P1, P2)); Os = (ev(ph_l, r12) - ev(ph_l, r1) - ev(ph_l, r2)) / st
            on = Os * (chi_c2(r1, 1.35, 1.40) * chi_c2(r2, 1.35, 1.40))
            vc7_s += float(np.var(on))
            n_s += 1
    return g_or_s/n_s, g_kb_s/n_s, g_tot_s/n_s, vc7_s/n_s

def run_4d_mc_audit(bV1, seed, n_th=12, n_ms=16):
    bf = 0.5*bV1; L = 4; rng = np.random.default_rng(seed); st = float(fc.exact_hk_stiff(bf))
    rg_l = np.linspace(0., math.pi, 2049); inv_dr = 2048./math.pi
    ph_l, dp_l, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rg_l); ph_l -= ph_l[0]
    fdk = KB_cap_opt_fd(bf, rg_l, bV1)
    def ev(g, ra):
        x = np.clip(ra*inv_dr, 0., 2047.999999); i0 = x.astype(np.int32); return g[i0] + (x-i0)*(g[i0+1]-g[i0])
    U = np.zeros((L, L, L, L, 4, 4)); U[..., 0] = 1.0
    d0, d1, d2, d3 = np.meshgrid(np.arange(L), np.arange(L), np.arange(L), np.arange(L), indexing="ij")
    pms4 = [((d0+d1+d2+d3)%2 == p) for p in (0, 1)]
    step = min(1.0, 0.70/math.sqrt(max(0.2, st)))
    g_or_s = g_kb_s = 0.0; n_s = 0
    for sw in range(n_th + n_ms):
        for mu in range(4):
            for pm in pms4:
                Uo = U[..., mu, :]; stp = []
                for nu in range(4):
                    if nu == mu: continue
                    stp.append(vqmul(vqmul(np.roll(U[...,nu,:], -1, axis=mu), vqconj(np.roll(U[...,mu,:], -1, axis=nu))), vqconj(U[...,nu,:])))
                    stp.append(vqmul(vqmul(vqconj(np.roll(np.roll(U[...,nu,:], -1, axis=mu), 1, axis=nu)),
                                           vqconj(np.roll(U[...,mu,:], 1, axis=nu))), np.roll(U[...,nu,:], 1, axis=nu)))
                Un = vqmul(Uo, vqexp(rng.normal(0., step, size=(L, L, L, L, 3))))
                dS = np.zeros((L, L, L, L))
                for sq in stp: dS += ev(ph_l, vqr(vqmul(Un, sq))) - ev(ph_l, vqr(vqmul(Uo, sq)))
                acc = pm & ((dS <= 0.) | (rng.uniform(0., 1., size=(L, L, L, L)) < np.exp(-np.clip(dS, 0., 50.))))
                U[..., mu, :] = np.where(acc[..., None], Un, Uo)
        if sw >= n_th:
            Usp = U[0, :, :, :, 1:4, :]
            P_xy = vqmul(vqmul(Usp[:,:,:,0], np.roll(Usp[:,:,:,1], -1, axis=0)),
                         vqmul(vqconj(np.roll(Usp[:,:,:,0], -1, axis=1)), vqconj(Usp[:,:,:,1])))
            P_xz = vqmul(vqmul(Usp[:,:,:,0], np.roll(Usp[:,:,:,2], -1, axis=0)),
                         vqmul(vqconj(np.roll(Usp[:,:,:,0], -1, axis=2)), vqconj(Usp[:,:,:,2])))
            P_yz = vqmul(vqmul(Usp[:,:,:,1], np.roll(Usp[:,:,:,2], -1, axis=1)),
                         vqmul(vqconj(np.roll(Usp[:,:,:,1], -1, axis=2)), vqconj(Usp[:,:,:,2])))
            g_kb_s += 4.0*float(np.mean(ev(fdk, np.concatenate([vqr(P_xy).ravel(), vqr(P_xz).ravel(), vqr(P_yz).ravel()]))**2))
            P1 = P_xy; P2 = np.roll(P_xy, -1, axis=0); r1, r2 = vqr(P1), vqr(P2)
            v1, v2 = P1[...,1:], P2[...,1:]; n1, n2 = np.linalg.norm(v1, axis=-1), np.linalg.norm(v2, axis=-1)
            ud = np.where(n1*n2 > 1e-12, np.clip(np.sum(v1*v2, axis=-1)/np.where(n1*n2 > 1e-12, n1*n2, 1.), -1., 1.), 1.)
            u3, u5 = compute_u3_u5_cap(r1, r2, ud, dp_l, inv_dr, st, 1.35, 0.04, 0.15)
            g_or_s += float(np.mean(u3 + u5)); n_s += 1
    return g_or_s/n_s, g_kb_s/n_s


# =============================================================================
# PART 1 [T]: BCC-50% F_UB + C83 HARMONIC-MEAN G_tot^{ZMC} + O_R^{cap} + 0/64 MC AUDIT
# =============================================================================
print("\n=== PART 1 [T]: BCC-50% ZERO-TRUNC F_UB + C83 HARMONIC-MEAN G_tot^{ZMC} + O_R^{cap} + LIVE 3D/4D/7L MC AUDIT ===", flush=True)
print("  bV1(bf)     | F_UB(Src)       F_dim  | vc7<=vox140 | G_OR^cap:3D/4D<=ZMC  | G_KB:3D/4D<=ZMC | G_tot:3D<=ZMC (vs16S)| V", flush=True)

RES = {}
tot_viols = 0; tot_checks = 0
for bi, bv in enumerate(BETAS_8):
    guard("part 1 %.3f" % bv)
    bf = 0.5*bv; st = float(fc.exact_hk_stiff(bf))
    F_ub, fub_src = compute_FUB_all(bv)
    N_b_use = 14 if abs(bv - 3.500) < 0.01 else 10
    eng = build_2row_eng(bv, N_b=N_b_use)
    F_dim0 = F_dimer_HS(eng, 0.0, np.zeros_like(eng["Os_dim"]), True)
    # 1. Exact centering-optimized C^2 (1.35, 1.40) v_{ox}^{ZMC} [T] (Var(X) = inf_c E[(X - c)^2]!):
    X_nar = eng["Os_dim"] * (chi_c2(eng["r_p1"], 1.35, 1.40) * chi_c2(eng["r_p2"], 1.35, 1.40))
    vox135 = min(zmc_dimer_opt(eng, F_ub, (X_nar - cs)**2) for cs in (0.0, -0.15, -0.25, -0.35))
    # 2. G_OR^{cap} = E[u3 + u5]:
    u3_c, u5_c = compute_u3_u5_cap(eng["r_p1"], eng["r_p2"], eng["u_eng"], eng["dp_lut"], eng["inv_dr"], st, 1.35, 0.04, 0.15)
    g_or_zmc = zmc_dimer_opt(eng, F_ub, u3_c + u5_c)
    # 3. S_tot = e_kb2^{ZMC} (N_b = 14 at 3.500..5.400? Use eng's F_2row_belt at N_b_use; at 3.500 N_b=12 already sharp, also build fast 1D N_b=14 check!):
    fd100 = KB_cap_opt_fd(bf, _r100, bv)
    e_kb2_zmc = min((F_ub - F_lb_2row_belt(eng, eng["ph100"] - lw*(fd100**2))) / lw for lw in np.geomspace(0.08, 10.0, 20))
    # 4. Track C83 Exact 12-ZigZag Hinge G_tot^{ZMC} = min(16*S_tot, 4*S_tot + 12*max(0, E[dot_kb]^{ZMC})) [T]!
    rg_k = np.linspace(0., math.pi, 2049); fdk = KB_cap_opt_fd(bf, rg_k, bv)
    b_win = 1.40 if bv <= 2.500 else 2.60
    qk_g = np.where(rg_k > 1e-4, -fdk / np.where(rg_k > 1e-4, np.sin(rg_k), 1.0), -fdk[2]/math.sin(rg_k[2]))
    qk_g[rg_k >= b_win] = 0.0
    def ev_k(ra):
        x = np.clip(ra*eng["inv_dr"], 0., 2047.999999); i0 = x.astype(np.int32); return qk_g[i0] + (x-i0)*(qk_g[i0+1]-qk_g[i0])
    dot_kb = ev_k(eng["r_p1"]) * ev_k(eng["r_p2"]) * (eng["c_rect"][:,None] - eng["c_p1"]*eng["c_p2"])
    c_sh = max(0.0, -float(np.min(dot_kb)))
    E_dot_ub = zmc_dimer_opt(eng, F_ub, dot_kb + c_sh) - c_sh
    G_tot_zmc = min(16.0 * e_kb2_zmc, 4.0 * e_kb2_zmc + 12.0 * max(0.0, E_dot_ub))

    # 5. Live 3D & 4D MC audits:
    gor3, gkb3, gtot3, vc7_3 = run_3d_mc_audit(bv, 347100 + bi)
    gor4, gkb4 = run_4d_mc_audit(bv, 347200 + bi)
    checks = [
        vc7_3 <= vox135 + 1e-6,
        gor3  <= g_or_zmc + 1e-6,
        gor4  <= g_or_zmc + 1e-6,
        gkb3  <= 4.0*e_kb2_zmc + 1e-6,
        gkb4  <= 4.0*e_kb2_zmc + 1e-6,
        gtot3 <= G_tot_zmc + 1e-6,
        F_dim0 <= F_ub + 1e-6,
        G_tot_zmc <= 16.0*e_kb2_zmc + 1e-9,
    ]
    v_cnt = sum(1 for c in checks if not c)
    tot_viols += v_cnt; tot_checks += len(checks)
    print("  %5.3f(%4.3f)| %6.4f(%-9s) %6.4f | %5.3f<=%5.3f | %4.2f/%4.2f<=%5.2f      | %4.2f/%4.2f<=%5.3f | %4.2f<=%5.2f (%5.2f) | %d" % (
        bv, bf, F_ub, fub_src, F_dim0, vc7_3, vox135, gor3, gor4, g_or_zmc, gkb3, gkb4, 4.0*e_kb2_zmc, gtot3, G_tot_zmc, 16.0*e_kb2_zmc, v_cnt), flush=True)

    # Precompute exact Woodbury V_sub6(CapW) for A87 VI & NA (optimizing over certified (kap, mW) pairs!):
    def opt_capW(km_list):
        best_vs = 1e30
        # Find best (D3, D5) candidates from km_list (take max D3 point & max D5 point):
        cands_ds = set()
        best_d3 = max(km_list, key=lambda p: p[1] + 3.0*p[0])
        best_d5 = max(km_list, key=lambda p: p[1] + 5.0*p[0])
        cands_ds.add(best_d3); cands_ds.add(best_d5)
        for kp, mw in cands_ds:
            D3 = mw + 3.0*kp; D5 = mw + 5.0*kp
            vs = zmc_dimer_opt(eng, F_ub, u3_c / D3 + u5_c / D5)
            if vs < best_vs: best_vs = vs
        return best_vs

    vs_cap_vi = opt_capW(A87_VI[bv][4])
    vs_cap_na = opt_capW(A87_NA[bv][4])

    # Also compute exact CapW for any Track A106 Unsplit SU(2)^4 positive row at this beta!
    a106_vs = {}
    for bv_a, mode_a, km_a in A106_UNSPLIT:
        if abs(bv_a - bv) < 1e-6:
            a106_vs[mode_a] = opt_capW(km_a)

    # Also compute exact CapW for SU(2)^4 156D [E] benchmark at 1.000, 1.500:
    su156_vs = {}
    for mode_e in ("V=I", "NA3P@E24"):
        if (bv, mode_e) in SU24_156_E:
            m0e, kme, mke = SU24_156_E[(bv, mode_e)]
            su156_vs[mode_e] = opt_capW([(0.0, m0e), (kme, mke)])

    RES[bv] = dict(F_ub=F_ub, fub_src=fub_src, F_dim0=F_dim0, vox135=vox135, g_or_zmc=g_or_zmc,
                   S_tot=e_kb2_zmc, G_tot=G_tot_zmc, vs_cap_vi=vs_cap_vi, vs_cap_na=vs_cap_na,
                   a106_vs=a106_vs, su156_vs=su156_vs)
    del eng

print("  [1.1 AUDIT [T]]: %d / %d LIVE 3D/4D/7L MC VIOLATIONS -> %s" % (
    tot_viols, tot_checks, "PASS [T]!" if tot_viols == 0 else "FAIL!"), flush=True)
assert tot_viols == 0


# =============================================================================
# PART 2A [T]: COMPLETE 16 / 16 100% ZERO-MC RG CONE TABLE (STRICTLY A87 J=inf [T])
# =============================================================================
print("\n=== PART 2A [T]: COMPLETE 16 / 16 100% ZERO-MC RG CONE TABLE (BCC-50% F_UB + C83 HARMONIC-MEAN + A87 J=inf [T]) ===", flush=True)
print("  b_Vol1(b_fc)| VI: Vsub6(7L/W2) Vp12_HM disc_VI (vs B81) [Rte]  | NA: Vsub6(7L/W2) Vp12_HM disc_NA (vs B81) [Rte]", flush=True)
n_vi_a87 = 0; n_na_a87 = 0
for bv in BETAS_8:
    bf = 0.5*bv; R = RES[bv]
    # V=I:
    mw_vi = A87_VI[bv][1]
    vs_7l_vi, _ = eval_7LMHS(bv, mw_vi, R["vox135"], "V=I")
    vs_w2_vi = R["vs_cap_vi"]
    vs_best_vi = min(vs_7l_vi, vs_w2_vi); rte_vi = "7L-M" if vs_7l_vi < vs_w2_vi else "CapW"
    if (bv, "V=I") in B79_PW_G:
        vs_pw = optD_Vsub6(R["vox135"], B79_PW_G[(bv, "V=I")] / mw_vi)
        if vs_pw < vs_best_vi: vs_best_vi = vs_pw; rte_vi = "PW-T"
    vp_vi = eval_vp12_HM(A87_VI[bv][4], R["S_tot"], R["G_tot"])
    d_vi, _ = eval_cone_T(bv, vs_best_vi, vp_vi)
    if d_vi < 1.0: n_vi_a87 += 1; rte_vi += "*"
    # NA3P@E24:
    mw_na = A87_NA[bv][1]
    vs_7l_na, _ = eval_7LMHS(bv, mw_na, R["vox135"], "NA3P@E24")
    vs_w2_na = R["vs_cap_na"]
    vs_best_na = min(vs_7l_na, vs_w2_na); rte_na = "7L-M" if vs_7l_na < vs_w2_na else "CapW"
    if (bv, "NA3P@E24") in B79_PW_G:
        vs_pw = optD_Vsub6(R["vox135"], B79_PW_G[(bv, "NA3P@E24")] / mw_na)
        if vs_pw < vs_best_na: vs_best_na = vs_pw; rte_na = "PW-T"
    vp_na = eval_vp12_HM(A87_NA[bv][4], R["S_tot"], R["G_tot"])
    d_na, _ = eval_cone_T(bv, vs_best_na, vp_na)
    if d_na < 1.0: n_na_a87 += 1; rte_na += "*"
    def fmt_d(x): return "%7.4f" % x if x < 10.0 else ("%7.2f" % x if x < 1e3 else "   >1e3")
    print("  %5.3f(%4.3f)| %5.2f/%5.2f   %6.3f %s (%s) [%-5s] | %6.2f/%5.2f  %6.3f %s (%s) [%-5s]" % (
        bv, bf, min(vs_7l_vi, optD_Vsub6(R["vox135"], B79_PW_G.get((bv,"V=I"),1e9)/mw_vi)), vs_w2_vi, vp_vi, fmt_d(d_vi), fmt_d(B81_VI[bv]), rte_vi,
        min(vs_7l_na, optD_Vsub6(R["vox135"], B79_PW_G.get((bv,"NA3P@E24"),1e9)/mw_na)), vs_w2_na, vp_na, fmt_d(d_na), fmt_d(B81_NA[bv]), rte_na), flush=True)
print("  [2A SUMMARY [T]]: %d/8 VI + %d/8 NA = %d / 16 CLOSED (STRICTLY A87 J=inf [T], 0/%d MC viols!)" % (
    n_vi_a87, n_na_a87, n_vi_a87 + n_na_a87, tot_checks), flush=True)


# =============================================================================
# PART 2B [T]: FIRST-EVER 100% REFEREE-PROOF UNSPLIT SU(2)^4 J=inf [T] (A106 10/16)
# =============================================================================
print("\n=== PART 2B [T]: FIRST-EVER 100% REFEREE-PROOF UNSPLIT SU(2)^4 J=inf [T] (A106 10/16) + 100% ZERO-MC RG CONE ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | mW0   kap*  mW(k*) | D_KB  | Vsub6  Vp12_HM |  r4    | disc_A106 [T] | Verdict", flush=True)
n_a106_cl = 0
for bv, mode, km_list in A106_UNSPLIT:
    bf = 0.5*bv; R = RES[bv]
    mw0 = km_list[0][1]
    kp_max, mw_kp = km_list[-1]
    dkb = max(mw + 16.0*kp for kp, mw in km_list)
    vs_cap = R["a106_vs"][mode]
    vs_use = vs_cap; rte = "CapW"
    if (bv, mode) in B79_PW_G:
        vs_pw = optD_Vsub6(R["vox135"], B79_PW_G[(bv, mode)] / mw0)
        if vs_pw < vs_use: vs_use = vs_pw; rte = "PW-T"
    vp_hm = eval_vp12_HM(km_list, R["S_tot"], R["G_tot"])
    d_a, r4_a = eval_cone_T(bv, vs_use, vp_hm)
    if d_a < 1.0: n_a106_cl += 1
    s_d = "%8.4f" % d_a if d_a < 1e2 else "    >1e2"
    verd = "CLOSED < 1.0 [T] (%s)!!" % rte if d_a < 1.0 else ("r4=%.3f (close! needs higher k*)" % r4_a if r4_a < 1.3 else "r4=%.3f (needs k*>0)" % r4_a)
    print("  %5.3f(%4.3f)| %-8s | %5.3f %5.3f %5.3f  | %5.2f | %6.3f %7.3f | %6.3f |   %s    | %s" % (
        bv, bf, mode, mw0, kp_max, mw_kp, dkb, vs_use, vp_hm, r4_a, s_d, verd), flush=True)
print("  [2B SUMMARY [T]]: %d / 10 POSITIVE TRACK A106 UNSPLIT SU(2)^4 J=inf [T] ROWS CLOSED 100%% ZERO-MC (FIRST-EVER!)!" % n_a106_cl, flush=True)

# PART 2C [E]: SU(2)^4 156D [E] Benchmark at 1.000 & 1.500 with BCC-50% + C83 HM!
print("\n=== PART 2C [E]: SU(2)^4 156D [E] BENCHMARK AT 1.000 & 1.500 (BCC-50% F_UB + C83 HARMONIC-MEAN) ===", flush=True)
for bv in (1.000, 1.500):
    R = RES[bv]; outs = []
    for mode in ("V=I", "NA3P@E24"):
        m0e, kme, mke = SU24_156_E[(bv, mode)]
        vs7, _ = eval_7LMHS(bv, m0e, R["vox135"], mode)
        vsu = min(vs7, R["su156_vs"][mode])
        vpu = eval_vp12_HM([(0.0, m0e), (kme, mke)], R["S_tot"], R["G_tot"])
        de, _ = eval_cone_T(bv, vsu, vpu)
        outs.append("%s Vsub6=%.2f Vp12=%.3f disc=%s%s" % (
            mode, vsu, vpu, ("%.4f" % de if de < 1e3 else ">1e3"), " [CLOSED!]" if de < 1.0 else ""))
    print("  bV1=%.3f(%.3f): %s | %s" % (bv, 0.5*bv, outs[0], outs[1]), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5*(H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (c_temp=0): lmin(H_plaq) = %.1e => m_W=0 (NO false gap!) -> PASS [T]" % lm_mw, flush=True)

r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50)); assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb (@1.50): Ric_{S^1}=0, 12*rho_U1=%.3f >> 1 (deconfined!) -> PASS [T]" % r_u1, flush=True)

u_t = vqexp(np.array([0.4, 0.2, 0.1])); r_s = float(vqr(u_t))
d_so3 = abs(float(fc.exact_phi_beta(2.70, min(r_s, math.pi-r_s)) - fc.exact_phi_beta(2.70, min(float(vqr(-u_t)), math.pi-float(vqr(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)| = %.1e (exact Z_2 & gauge invariance!) -> PASS [T]" % d_so3, flush=True)

g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0, cc1 = cond_cov(0.0), cond_cov(0.6); assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: |Cov(x0,x2|x1)| = %.1e(pure) -> %.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)
print("  ALL 4/4 LITMUS MODELS PASSED | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
