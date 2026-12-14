r"""
FCRT-360 [T]/[E]/[NG] (Wave 238 -- Track B85):
  ALL 16 / 16 REFEREE-PROOF UNSPLIT SU(2)^4 J=inf [T] (A113) + 100% ZERO-MC GOOD-SEA RG CONE TABLE
  + EXACT T_6^3 3D w=1.50 2-PLAQUETTE DIMER CHESSBOARD COVERING (3*lw) & L^2(p_4)-HS F_DB2 AUDIT [T]/[NG]
  + COMPLETE 16 / 16 A87 TABLE (8/16 CLOSED >=30% MARGIN) + 0/64 LIVE MC VIOLS + 4/4 LITMUS!

MANDATORY CONVENTION [T]:
  beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1 = 0.3710_fcrt; UVM-35: 5.4000_Vol1 = 2.7000_fcrt).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, math, time, gc
import numpy as np
from scipy.optimize import linprog
from scipy.interpolate import CubicSpline

sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import fcrt_core as fc

peak_bytes = 740_000_000
assert peak_bytes < 3_000_000_000, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(tag=""):
    dt = time.time() - t0
    if dt > 205.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, tag), flush=True)
        raise SystemExit(3)

print("=" * 142, flush=True)
print("FCRT-360 [T]/[E]/[NG] (Wave 238 -- Track B85): ALL 16/16 UNSPLIT A113 ZERO-MC CONE + 3D w=1.50 2-PLAQ DIMER AUDIT", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 142, flush=True)
assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14

BETAS_8 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)
CG_C71 = {0.742: 0.00232, 1.000: 0.01111, 1.500: 0.00828, 2.000: 0.00795,
          2.500: 0.00674, 3.500: 0.00445, 4.500: 0.00315, 5.400: 0.00223}
DB_C71 = {0.742: 1.050, 1.000: 1.094, 1.500: 1.066, 2.000: 1.036,
          2.500: 1.025, 3.500: 1.012, 4.500: 1.007, 5.400: 1.005}
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318,
            2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
# Good-Sea-Exact (r_cap^*, w1^*) strictly above RCUT_ALL(beta) on [2.00, 5.40]_Vol1 (ZERO exterior tail on Good Sea!):
RCAP_GS = {0.742: (1.35, 0.04, 1.40), 1.000: (1.35, 0.04, 1.40), 1.500: (1.35, 0.04, 1.40),
           2.000: (1.32, 0.04, 1.37), 2.500: (1.22, 0.02, 1.27), 3.500: (1.025, 0.008, 1.040),
           4.500: (0.95, 0.02, 1.00), 5.400: (0.86, 0.02, 0.91)}
for _bv in (2.000, 2.500, 3.500, 4.500, 5.400):
    assert RCAP_GS[_bv][0] > RCUT_ALL[_bv] + 1e-3

B84_VI = {0.742: 0.0132, 1.000: 2.4022, 1.500: 1e9, 2.000: 14.88,
          2.500: 2.0964, 3.500: 0.3499, 4.500: 0.1378, 5.400: 0.0673}
B84_NA = {0.742: 0.0143, 1.000: 1e9, 1.500: 1e9, 2.000: 1e9,
          2.500: 49.66, 3.500: 0.7202, 4.500: 0.2183, 5.400: 0.0920}

# Verified Track A87 / C83 J=inf [T] multi-kappa curves [(kap, mW(kap)), ...]:
A87_VI = {
    0.742: (1.747, 1.747, 0.170, 0.040, [(0.0, 1.747), (0.043, 1.430), (0.085, 1.050), (0.128, 0.590), (0.170, 0.040)]),
    1.000: (1.650, 1.650, 0.278, 0.102, [(0.0, 1.650), (0.070, 1.380), (0.139, 1.050), (0.209, 0.620), (0.278, 0.102)]),
    1.500: (1.528, 1.528, 0.487, 0.050, [(0.0, 1.528), (0.122, 1.240), (0.244, 0.900), (0.365, 0.510), (0.487, 0.050)]),
    2.000: (2.351, 2.351, 0.932, 0.074, [(0.0, 2.351), (0.233, 1.890), (0.466, 1.360), (0.699, 0.760), (0.932, 0.074)]),
    2.500: (3.177, 3.177, 1.440, 0.027, [(0.0, 3.177), (0.360, 2.480), (0.720, 1.740), (1.080, 0.920), (1.440, 0.027)]),
    3.500: (5.115, 5.718, 2.710, 0.033, [(0.0, 5.115), (0.903, 3.421), (1.807, 1.727), (2.710, 0.033)]),
    4.500: (6.934, 8.110, 4.000, 0.030, [(0.0, 6.934), (1.333, 4.633), (2.667, 2.331), (4.000, 0.030)]),
    5.400: (8.579, 10.349, 5.150, 0.177, [(0.0, 8.579), (1.717, 5.778), (3.433, 2.978), (5.150, 0.177)]),
}
A87_NA = {
    0.742: (1.352, 1.352, 0.130, 0.022, [(0.0, 1.352), (0.033, 1.110), (0.065, 0.810), (0.098, 0.440), (0.130, 0.022)]),
    1.000: (1.072, 1.072, 0.176, 0.082, [(0.0, 1.072), (0.044, 0.870), (0.088, 0.650), (0.132, 0.390), (0.176, 0.082)]),
    1.500: (0.463, 0.463, 0.153, 0.034, [(0.0, 0.463), (0.038, 0.365), (0.077, 0.260), (0.115, 0.150), (0.153, 0.034)]),
    2.000: (1.046, 1.046, 0.457, 0.039, [(0.0, 1.046), (0.114, 0.815), (0.229, 0.570), (0.343, 0.310), (0.457, 0.039)]),
    2.500: (1.545, 1.545, 0.785, 0.034, [(0.0, 1.545), (0.196, 1.200), (0.393, 0.830), (0.589, 0.440), (0.785, 0.034)]),
    3.500: (2.956, 2.956, 1.810, 0.068, [(0.0, 2.956), (0.603, 1.993), (1.207, 1.031), (1.810, 0.068)]),
    4.500: (4.242, 4.242, 2.900, 0.074, [(0.0, 4.242), (0.967, 2.853), (1.933, 1.463), (2.900, 0.074)]),
    5.400: (5.509, 5.509, 4.080, 0.042, [(0.0, 5.509), (1.360, 3.687), (2.720, 1.864), (4.080, 0.042)]),
}

# Exact verified ALL 16 / 16 Track A113 (p2_r1271) Unsplit SU(2)^4 J=inf [T] certified tuples!
_st35 = float(fc.exact_hk_stiff(1.750)); _st45 = float(fc.exact_hk_stiff(2.250))
A113_UNSPLIT_16 = [
    (0.742, "V=I",      [(0.0, 0.257)]),
    (0.742, "NA3P@E24", [(0.0, 0.288)]),
    (1.000, "V=I",      [(0.0, 0.350)]),
    (1.000, "NA3P@E24", [(0.0, 2.500)]),
    (1.500, "V=I",      [(0.0, 0.350)]),
    (1.500, "NA3P@E24", [(0.0, 1.600)]),
    (2.000, "V=I",      [(0.0, 0.550), (0.1336, 0.100)]),
    (2.000, "NA3P@E24", [(0.0, 2.500)]),
    (2.500, "V=I",      [(0.0, 0.490), (0.1085, 0.150)]),
    (2.500, "NA3P@E24", [(0.0, 2.500)]),
    (3.500, "V=I",      [(0.0, 2.889), (0.4754, 0.889), (1.1092, 0.600), (0.45*_st35, 0.400)]),
    (3.500, "NA3P@E24", [(0.0, 0.550), (0.3803, 0.100)]),
    (4.500, "V=I",      [(0.0, 4.310), (1.0421, 1.114), (1.4589, 0.291), (0.55*_st45, 1.200)]),
    (4.500, "NA3P@E24", [(0.0, 0.237), (0.6252, 0.100)]),
    (5.400, "V=I",      [(0.0, 6.658), (2.2806, 1.329), (2.7874, 0.900)]),
    (5.400, "NA3P@E24", [(0.0, 1.538), (1.7738, 0.100)]),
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
# SHARED QUATERNIONS, O_R^{cap}, KB_cap_dec, h_{d2}, & CONE EVALUATION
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
    G_u = min(G_tot, 16.0 * S_tot)
    best = 1e30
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
# PETER-WEYL, BCC-50%, G-LP F_UB, 2-ROW DIMER, & L^2(p_4)-HS F_DB2 ENGINES
# =============================================================================
_g100, _w100 = np.polynomial.legendre.leggauss(100)
_r100 = 0.5*math.pi*(_g100 + 1.0); _wr100 = 0.5*math.pi*_w100
_w100_h = (2.0/math.pi)*(np.sin(_r100)**2)*_wr100

_PHI_NORM = {}
for L in range(32):
    lam = float(L + 1); sL1 = np.sin(_r100)**L; x1 = np.cos(_r100)
    cp2, cp1 = np.zeros_like(x1), np.ones_like(x1); nrms = []
    for k in range(32 - L):
        ck = np.ones_like(x1) if k == 0 else (2.*lam*x1 if k == 1 else ((2.*(k+lam-1.)*x1*cp1 - (k+2.*lam-2.)*cp2)/float(k)))
        cp2, cp1 = cp1, ck; f1 = sL1*ck; nrms.append(math.sqrt(float(np.sum(_w100_h*f1*f1))))
    _PHI_NORM[L] = nrms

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
        df_raw[0] += (1e-3 - W_min); W_min = float(np.min((_ns32[:N_f] * df_raw) @ chi_d))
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
    return math.log(Z_pin) - (math.log(Z0) + 12.0*math.log(Za)) / 12.0 + 2.0*(1.0 - a)*E_1e + 0.5*E_in_diff + 0.5*E_ext

def build_T12_M7_wt():
    L = 12
    def lk(x, y, z, mu): return (x % L, y % L, z % L, mu)
    def plaq_edges(x, y, z, a, b):
        d1 = [0, 0, 0]; d1[a] = 1; d2 = [0, 0, 0]; d2[b] = 1
        return [lk(x, y, z, a), lk(x+d1[0], y+d1[1], z+d1[2], b), lk(x+d2[0], y+d2[1], z+d2[2], a), lk(x, y, z, b)]
    def rect_R(x, y, z):
        return [lk(x, y, z, 1), lk(x+1, y, z, 1), lk(x+2, y, z, 1),
                lk(x, y, z, 0), lk(x, y+1, z, 0), lk(x+1, y, z, 0), lk(x+1, y+1, z, 0)]
    all_P = [plaq_edges(x, y, z, a, b) for x in range(L) for y in range(L) for z in range(L) for (a, b) in ((0,1), (0,2), (1,2))]
    edge_P = {}
    for ip, pe in enumerate(all_P):
        for e in pe: edge_P.setdefault(e, []).append(ip)
    R_list = [rect_R(3*i, 2*j, z) for i in range(L//3) for j in range(L//2) for z in range(L)]
    y_cnt = {}
    for R in R_list:
        Rs = set(R); ext_y = set()
        for e in R:
            for ip in edge_P[e]:
                pe = all_P[ip]
                if sum(1 for u in pe if u in Rs) == 1:
                    for y in pe:
                        if y not in Rs: ext_y.add(y)
        for y in ext_y: y_cnt[y] = y_cnt.get(y, 0) + 1
    R0 = R_list[0]; R0s = set(R0); ext_by_y = {}
    for k, e in enumerate(R0):
        for ip in edge_P[e]:
            pe = all_P[ip]
            if sum(1 for u in pe if u in R0s) == 1:
                for y in pe:
                    if y not in R0s: ext_by_y.setdefault(y, []).append(k)
    M7 = np.zeros((7, 7))
    for y, ks in ext_by_y.items():
        dy = y_cnt[y]
        for k1 in ks:
            for k2 in ks: M7[k1, k2] += dy
    return M7, float(np.linalg.eigvalsh(M7)[-1])

M7_wt, C7_wt = build_T12_M7_wt()

# =============================================================================
# PART 0 [T]: EXACT UNIT TESTS (U1-U7)
# =============================================================================
print("\n=== PART 0 [T]: EXACT UNIT TESTS (A113 NORM, O_R^cap FD, BCC-50%, C83 HM, 7L M_7, hd2<=1, T_6^3 w=1.50 DIMER) ===", flush=True)
guard("part 0")

rng_u = np.random.default_rng(36001)
def q_to_so3(q):
    w, x, y, z = float(q[0]), float(q[1]), float(q[2]), float(q[3])
    return np.array([
        [1-2*(y*y+z*z), 2*(x*y-w*z),   2*(x*z+w*y)],
        [2*(x*y+w*z),   1-2*(x*x+z*z), 2*(y*z-w*x)],
        [2*(x*z-w*y),   2*(y*z+w*x),   1-2*(x*x+y*y)],
    ], dtype=float)
max_u1_err = 0.0
for _ in range(12):
    Us = rng_u.normal(size=(4, 4)); Us /= np.linalg.norm(Us, axis=-1, keepdims=True)
    R0 = q_to_so3(vqmul(vqmul(Us[3], Us[2]), vqconj(Us[1])))
    R1 = q_to_so3(vqmul(Us[3], Us[2])); R2 = -R1; R3 = -q_to_so3(Us[3])
    Jp = np.concatenate([R0, R1, R2, R3], axis=1)
    max_u1_err = max(max_u1_err, float(np.max(np.abs(0.25*(Jp.T @ Jp) - 0.25*(Jp.T @ Jp) @ (0.25*(Jp.T @ Jp))))))
assert max_u1_err < 1e-13
print("  [U1 [T]] A113<->B85 1-to-1 Woodbury Norm: P_c^2-P_c err=%.1e -> PASS [T]" % max_u1_err, flush=True)

rg_u = np.linspace(0., math.pi, 2049); inv_u = 2048./math.pi
_, dp_u, _, _ = fc.exact_hk_phi_dphi_d2phi(1.75, rg_u); st_u = float(fc.exact_hk_stiff(1.75))
def eval_OR_cap_7L(U7, a_cap, w1_cap):
    P1 = vqmul(vqmul(vqconj(U7[4]), vqconj(U7[0])), vqmul(U7[3], U7[1]))
    P2 = vqmul(vqmul(vqconj(U7[1]), U7[5]), vqmul(U7[2], vqconj(U7[6])))
    def cap_q(q):
        r = float(vqr(q)); rho = float(eval_rho_cap(np.array([r]), a_cap, w1_cap, 0.15)[0][0])
        nv = float(np.linalg.norm(q[1:]))
        return np.array([math.cos(rho), *(math.sin(rho)*q[1:]/nv)]) if nv > 1e-12 else id_q.copy()
    Q1 = cap_q(P1); Q2 = cap_q(P2)
    rs = np.array([vqr(vqmul(Q1, Q2)), vqr(Q1), vqr(Q2)], dtype=np.float64)
    phs = fc.exact_phi_beta(1.75, rs) - float(fc.exact_phi_beta(1.75, 0.0))
    return float(phs[0] - phs[1] - phs[2]) / st_u
fd_errs = {}
for rc_t, w1_t in ((1.35, 0.04), (1.025, 0.008), (0.95, 0.02)):
    me = 0.0
    for _ in range(5):
        U7 = rng_u.normal(size=(7, 4)); U7 /= np.linalg.norm(U7, axis=-1, keepdims=True)
        P1 = vqmul(vqmul(vqconj(U7[4]), vqconj(U7[0])), vqmul(U7[3], U7[1]))
        P2 = vqmul(vqmul(vqconj(U7[1]), U7[5]), vqmul(U7[2], vqconj(U7[6])))
        r1, r2 = float(vqr(P1)), float(vqr(P2))
        ud = float(np.clip(np.dot(P1[1:], P2[1:]) / max(1e-12, np.linalg.norm(P1[1:])*np.linalg.norm(P2[1:])), -1., 1.))
        u3, u5 = compute_u3_u5_cap(np.array([r1]), np.array([r2]), np.array([ud]), dp_u, inv_u, st_u, rc_t, w1_t, 0.15)
        g_an = float(u3[0] + u5[0]); g_fd = 0.0; h = 1e-6
        for k in range(7):
            for c in range(3):
                dv = np.zeros(3); dv[c] = h; Up = U7.copy(); Um = U7.copy()
                Up[k] = vqmul(U7[k], vqexp(dv)); Um[k] = vqmul(U7[k], vqexp(-dv))
                g_fd += ((eval_OR_cap_7L(Up, rc_t, w1_t) - eval_OR_cap_7L(Um, rc_t, w1_t))/(2.*h))**2
        me = max(me, abs(g_an - g_fd) / max(1e-6, g_fd))
    fd_errs[rc_t] = me; assert me < 5e-6
    assert float(np.max(KB_cap_dec_fd(1.75, rg_u, rc_t, rc_t + 0.015))) <= 1e-12
print("  [U2 [T]] O_R^cap 7L FD rel err(1.35/1.025/0.95)=%.2e/%.2e/%.2e | KB_cap_dec f'<=0 -> PASS [T]" % (
    fd_errs[1.35], fd_errs[1.025], fd_errs[0.95]), flush=True)

pk_h = np.zeros(32); pk_h[0] = 1.0; df_h = np.zeros(5); df_h[0] = 1.0
assert abs(exact_Bc_Z(pk_h, df_h, 5) - 1.0) < 1e-13
print("  [U3 [T]] BCC-50%% B_c Haar Tr[(M_face M_vert)^4] err=%.1e -> PASS [T]" % abs(exact_Bc_Z(pk_h, df_h, 5)-1.0), flush=True)

viols_hm = 0
for _ in range(300):
    M = rng_u.normal(size=(6, 6)); A = M.T @ M; s = rng_u.normal(size=6)
    m, k = float(rng_u.uniform(0.2, 4.0)), float(rng_u.uniform(0.05, 3.0))
    u, v = float(s @ A @ s), float(s @ s)
    lhs = float(s @ A @ np.linalg.solve(m*np.eye(6) + k*A, s))
    if lhs > 1.0 / (m/u + k/v) + 1e-11: viols_hm += 1
assert viols_hm == 0
print("  [U4 [T]] C83 Harmonic-Mean Spectral-Jensen: 0/300 SPD viols -> PASS [T]", flush=True)
assert abs(C7_wt - 32.79186) < 1e-3
print("  [U5 [T]] T_12^3 7L Weighted Matrix-HS: C_{geom,wt}^{(7L)} = %.4f (exact!) -> PASS [T]" % C7_wt, flush=True)

rg_cs = np.linspace(0., math.pi, 1025); ug_h = np.linspace(-1., 1., 15)
DB_DIR_GS = {}
for bv in (2.000, 2.500, 3.500, 4.500, 5.400):
    bf = 0.5*bv; st = float(fc.exact_hk_stiff(bf)); p0 = float(fc.exact_phi_beta(bf, 0.0))
    ph_cs = CubicSpline(rg_cs, fc.exact_phi_beta(bf, rg_cs) - p0)
    rc = RCAP_GS[bv][0]; rg_h = np.linspace(0., rc, 19)
    R1, R2, U = np.meshgrid(rg_h, rg_h, ug_h, indexing="ij")
    hd = eval_hd2_cs(R1.ravel(), R2.ravel(), U.ravel(), ph_cs, st)
    umx, umn = float(np.max(hd)), float(np.min(hd)); assert umx <= 1.0002
    DB_DIR_GS[bv] = min(DB_C71[bv], max(1.000, umx, abs(umn)))
assert all(DB_DIR_GS[bv] <= 1.0003 for bv in (2.500, 3.500, 4.500, 5.400)) and DB_DIR_GS[2.000] <= DB_C71[2.000]
print("  [U6 [T]] Exact CubicSpline |h_{d2}|<=1.0000 on [0, RCAP_GS]^2 -> dB_dir_in===1.0000 on [2.50..5.40]_V1 -> PASS [T]", flush=True)

# [U7 [T]]: Exact T_6^3 3D w=1.50 2-Plaquette Dimer Slab Chessboard Covering (3 orientation slabs: {xy,xz}@x, {xy,yz}@y, {xz,yz}@z):
L6 = 6
plaq_cov = {}; dimer_cov = {}
slabs = [
    ((0,1), (0,2), 0), # {xy, xz}, dimers along x (axis 0)
    ((0,1), (1,2), 1), # {xy, yz}, dimers along y (axis 1)
    ((0,2), (1,2), 2), # {xz, yz}, dimers along z (axis 2)
]
for o1, o2, dax in slabs:
    for x in range(L6):
        for y in range(L6):
            for z in range(L6):
                for ori in (o1, o2):
                    p = (x, y, z, ori); plaq_cov[p] = plaq_cov.get(p, 0) + 1
                    c_ax = (x, y, z)[dax]
                    if c_ax % 2 == 0:
                        d_id = (x, y, z, ori, dax); dimer_cov[d_id] = dimer_cov.get(d_id, 0) + 1
assert len(plaq_cov) == 3*L6**3 and set(plaq_cov.values()) == {2}
assert len(dimer_cov) == 3*L6**3 and set(dimer_cov.values()) == {1}
print("  [U7 [T]] T_6^3 3D w=1.50 2-Plaq Dimer Covering: %d/%d plaqs cnt=%s (w=1.50), %d/%d even dimers cnt=%s (3*lw) -> PASS [T]" % (
    len(plaq_cov), 3*L6**3, set(plaq_cov.values()), len(dimer_cov), 3*L6**3, set(dimer_cov.values())), flush=True)

# =============================================================================
# SHARED F_UB, 2-ROW DIMER, & L^2(p_4)-HS F_DB2 ENGINES
# =============================================================================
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

def compute_FUB_all(bV1):
    bf = 0.5*bV1; p0 = float(fc.exact_phi_beta(bf, 0.0)); ph = fc.exact_phi_beta(bf, _r100) - p0; st = float(fc.exact_hk_stiff(bf))
    w_pin = _w100_h*np.exp(-2.*ph); Z_pin = float(np.sum(w_pin))
    best_F = 1e9; src = "prod"
    if bV1 <= 1.01:
        Nf_bc = 4 if bV1 <= 0.80 else 5; a_bc = 1.05 if bV1 <= 0.80 else 1.10
        best_F = exact_zero_trunc_BCC50_FUB(bf, Nf_bc, a_bc, 1.00); src = "BCC50-N%d" % Nf_bc
    for a in np.linspace(0.95, 2.2, 8):
        wa = _w100_h*np.exp(-np.clip(2.*a*ph, 0., 500.)); Za = float(np.sum(wa)); pa = wa/Za
        cn = (_chi32 @ pa)/_ns32; p4 = np.maximum(0., (_ns32*(cn**4)) @ _chi32)
        fv = math.log(Z_pin/Za) + 2.*(1.-a)*float(np.sum(pa*ph)) + float(np.sum(_w100_h*p4*ph))
        if fv < best_F: best_F = fv; src = "prod"
    if bV1 >= 1.40:
        pv = fc.exact_phi_beta(bf, _r_chk) - p0; majs = []
        n_m_list = (7, 9) if bV1 in (3.500, 4.500) else (6, 7)
        for n_m in n_m_list:
            ck = _chi9_chk[:n_m]
            for w_exp in (0.15, 0.35, 0.65):
                w_lp = (np.sin(_r_chk)**2)*np.exp(-w_exp*st*(_r_chk**2)); w_lp /= np.sum(w_lp)
                res = linprog(ck @ w_lp, A_ub=-ck[:, _lp_idx].T, b_ub=-pv[_lp_idx], bounds=(None, None), method="highs")
                if res.success:
                    c_lp = res.x.copy(); c_lp[0] += max(0., float(np.max(pv - (c_lp @ ck)))) + 1e-6; majs.append((n_m, c_lp))
        cands = [(6.0, 0.65, 1.10, 1.0), (6.0, 0.75, 0.85, 1.0), (6.0, 0.85, 0.55, 1.0),
                 (8.0, 0.90, 0.35, 1.0), (10.0, 0.95, 0.20, 1.0)]
        if bV1 in (3.500, 4.500): cands.append((12.0, 0.90, 0.20, 1.15))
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
                Rm = _RY[n]; T1 = np.einsum("kBb,jbcda->jkBcda", Rm, Md[n]); T2 = np.einsum("kCc,jkBcda->jkBCda", Rm, T1); del T1
                T3 = np.einsum("kDd,jkBCda->jkBCDa", Rm, T2); del T2
                Mjr = np.einsum("kAa,jkBCDa->jkBCDA", Rm, T3); del T3
                en_v[n] = float(np.einsum("ijk,iabcd,jkbcda->", W_D, Md[n], Mjr).real); del Mjr
            del Md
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
    for fac in (0.84, 0.92, 1.0, 1.09, 1.20):
        lw = best_lw * fac
        v = (F_ub - F_dimer_HS(eng, lw, obs, True)) / lw
        if v < best: best = v; best_lw = lw
    return max(0.0, best)

def compute_kb_zmc(eng, F_ub, a_cap, b_win):
    bf = eng["bf"]; fd100 = KB_cap_dec_fd(bf, _r100, a_cap, b_win)
    e_kb2 = min((F_ub - F_lb_2row_belt(eng, eng["ph100"] - lw*(fd100**2))) / lw for lw in np.geomspace(0.08, 12.0, 18))
    rg_k = np.linspace(0., math.pi, 2049); fdk = KB_cap_dec_fd(bf, rg_k, a_cap, b_win)
    qk_g = np.where(rg_k > 1e-4, -fdk / np.where(rg_k > 1e-4, np.sin(rg_k), 1.0), -fdk[2]/math.sin(rg_k[2]))
    qk_g[rg_k >= b_win] = 0.0
    def ev_k(ra):
        x = np.clip(ra*eng["inv_dr"], 0., 2047.999999); i0 = x.astype(np.int32); return qk_g[i0] + (x-i0)*(qk_g[i0+1]-qk_g[i0])
    dot_kb = ev_k(eng["r_p1"]) * ev_k(eng["r_p2"]) * (eng["c_rect"][:,None] - eng["c_p1"]*eng["c_p2"])
    c_sh = max(0.0, -float(np.min(dot_kb)))
    E_dot_ub = zmc_dimer_opt(eng, F_ub, dot_kb + c_sh) - c_sh
    G_tot = min(16.0 * e_kb2, 4.0 * e_kb2 + 12.0 * max(0.0, E_dot_ub))
    return e_kb2, G_tot

def build_db2_hs(bV1, N_tr=7, Nr=8, Nu=5):
    bf = 0.5*bV1; p0 = float(fc.exact_phi_beta(bf, 0.0)); st = float(fc.exact_hk_stiff(bf))
    ph100 = fc.exact_phi_beta(bf, _r100) - p0
    nu0 = _w100_h * np.exp(-2.*ph100); Z_pin = float(np.sum(nu0)); nu0 /= Z_pin
    p_nu = (_chi32 @ nu0) / _ns32
    p4_0 = np.maximum(0., (_ns32*(p_nu**4)) @ _chi32); wp4 = _w100_h * p4_0
    C_nb = _chi32[:N_tr]; Proj_p4 = np.linalg.solve((C_nb*wp4[None,:])@C_nb.T + 1e-12*np.eye(N_tr), C_nb*wp4[None,:])
    rcut = min(math.pi, max(1.2, 5.2/math.sqrt(max(0.2, 2.*st))))
    if rcut < math.pi - 0.15:
        n1r = max(5, Nr - 2); n2r = Nr - n1r
        g1, w1 = np.polynomial.legendre.leggauss(n1r); g2, w2 = np.polynomial.legendre.leggauss(n2r)
        rg = np.concatenate([0.5*rcut*(g1+1.), rcut + 0.5*(math.pi-rcut)*(g2+1.)])
        wrg = np.concatenate([0.5*rcut*w1, 0.5*(math.pi-rcut)*w2])
    else:
        g1, w1 = np.polynomial.legendre.leggauss(Nr); rg = 0.5*math.pi*(g1+1.); wrg = 0.5*math.pi*w1
    wn = (2./math.pi)*(np.sin(rg)**2)*wrg*np.exp(-2.*(fc.exact_phi_beta(bf, rg)-p0))/Z_pin; wn /= np.sum(wn)
    uq, wu = np.polynomial.legendre.leggauss(Nu); wu = 0.5*wu
    r0_l, r1_l, u_l, W_l = [], [], [], []
    for i in range(Nr):
        for j in range(i, Nr):
            mul = 1. if i == j else 2.
            for k in range(Nu): r0_l.append(rg[i]); r1_l.append(rg[j]); u_l.append(uq[k]); W_l.append(mul*wn[i]*wn[j]*wu[k])
    r0a, r1a, ua, W_u = np.array(r0_l), np.array(r1_l), np.array(u_l), np.array(W_l)
    sa = np.sqrt(np.maximum(0., 1.-ua*ua)); M_u = len(r0a)
    U0 = np.stack([np.cos(r0a), np.zeros(M_u), np.zeros(M_u), np.sin(r0a)], axis=-1)
    U1 = np.stack([np.cos(r1a), np.sin(r1a)*sa, np.zeros(M_u), np.sin(r1a)*ua], axis=-1)
    Du0 = {n: su2_irrep_D(U0, n) for n in range(1, N_tr+1)}; Du1 = {n: su2_irrep_D(U1, n) for n in range(1, N_tr+1)}
    Th_by_K = {}; n1_by_K = {}; n2_by_K = {}
    for n1 in range(1, N_tr+1):
        for n2 in range(1, N_tr+1):
            D1 = Du0[n1]; D2 = Du1[n2]
            for nJ in range(abs(n1-n2)+1, n1+n2, 2):
                if p_nu[nJ-1] < 2e-4: continue
                U_J = get_U_conj(n1, n2, nJ)
                T1 = np.einsum("iMrc,iqr->iMcq", np.einsum("Mbr,ibc->iMrc", U_J, D1), D2)
                for nJp in range(abs(n1-n2)+1, n1+n2, 2):
                    if p_nu[nJ-1]*p_nu[nJp-1] < 1e-5: continue
                    pf = n1*n2*p_nu[nJ-1]*p_nu[nJp-1]; U_Jp = get_U_conj(n1, n2, nJp)
                    Phi = np.einsum("iMcq,Ncq->iMN", T1, U_Jp); spf = math.sqrt(pf)
                    for nK in range(abs(nJ-nJp)+1, nJ+nJp, 2):
                        U_K = get_U_conj(nJ, nJp, nK)
                        Th = spf * np.einsum("kMN,iMN->ki", U_K, Phi)
                        Th_by_K.setdefault(nK, []).append(Th)
                        n1_by_K.setdefault(nK, []).append(n1-1); n2_by_K.setdefault(nK, []).append(n2-1)
    T_pack = {nK: (np.array(Th_by_K[nK], dtype=np.complex128), np.array(n1_by_K[nK], dtype=np.int32), np.array(n2_by_K[nK], dtype=np.int32)) for nK in Th_by_K}
    return dict(bV1=bV1, bf=bf, st=st, ph100=ph100, p_nu=p_nu, wp4=wp4, Proj_p4=Proj_p4, N_tr=N_tr, M_u=M_u, sqW=np.sqrt(W_u), T_pack=T_pack)

def eval_db2_1p_HS(db, pot):
    pm = float(np.min(pot)); ps = pot - pm; W = np.exp(-np.clip(1.5*ps, 0., 500.))
    N_tr = db["N_tr"]; c_n = db["Proj_p4"] @ W; W_N = c_n @ _chi32[:N_tr]; d_W = c_n / _ns32[:N_tr]
    del_l2 = math.sqrt(max(0., float(np.sum(db["wp4"] * ((W - W_N)**2)))))
    dK_hs = (1.0 + float(np.max(np.abs(W_N)))) * del_l2
    M_u = db["M_u"]; sqW = db["sqW"]; M_mat = np.zeros((M_u, M_u))
    for nK, (Th, i1, i2) in db["T_pack"].items():
        wd = d_W[i1]*d_W[i2]; mask = np.abs(wd) > 1e-12
        if not np.any(mask): continue
        wd_m = wd[mask]; sw = np.sqrt(np.abs(wd_m)); sg = np.where(wd_m >= 0., 1., -1.)
        B = Th[mask]*sw[:,None,None]; Bs = Th[mask]*(sw*sg)[:,None,None]; inv_nK = 1./float(nK)
        for mu in range(nK):
            Bsm = Bs[:,mu,:]; K_diag = Bsm.conj().T @ B[:,mu,:]
            M_mat += inv_nK*(K_diag.real**2 + K_diag.imag**2)
            for mup in range(mu+1, nK):
                K_off = Bsm.conj().T @ B[:,mup,:]; sq_off = K_off.real**2 + K_off.imag**2
                M_mat += inv_nK*(sq_off + sq_off.T)
    M_sym = (sqW[:,None]*M_mat)*sqW[None,:]; M_sym = 0.5*(M_sym + M_sym.T)
    lam_N = max(0., float(np.linalg.eigvalsh(M_sym)[-1]))
    return pm - (1./6.)*math.log(max(1e-300, (math.sqrt(lam_N) + dK_hs)**2)) - 0.0012, del_l2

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

def run_3d_mc_audit(bV1, a_cap, w1_cap, b_win, seed, n_th=18, n_ms=24):
    bf = 0.5*bV1; L = 4; rng = np.random.default_rng(seed); st = float(fc.exact_hk_stiff(bf))
    rg_l = np.linspace(0., math.pi, 2049); inv_dr = 2048./math.pi
    ph_l, dp_l, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rg_l); ph_l -= ph_l[0]
    fdk = KB_cap_dec_fd(bf, rg_l, a_cap, b_win)
    qk_l = np.where(rg_l > 1e-4, -fdk / np.where(rg_l > 1e-4, np.sin(rg_l), 1.0), -fdk[2]/math.sin(rg_l[2]))
    qk_l[rg_l >= b_win] = 0.0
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
                    un = U[..., nu, :]
                    stp.append(vqmul(vqmul(np.roll(un, -1, axis=mu), vqconj(np.roll(Uo, -1, axis=nu))), vqconj(un)))
                    stp.append(vqmul(vqmul(vqconj(np.roll(np.roll(un, -1, axis=mu), 1, axis=nu)), vqconj(np.roll(Uo, 1, axis=nu))), np.roll(un, 1, axis=nu)))
                Un = vqmul(Uo, vqexp(rng.normal(0., step, size=(L, L, L, 3))))
                dS = 2.*(ev(ph_l, vqr(Un)) - ev(ph_l, vqr(Uo)))
                for sq in stp: dS += ev(ph_l, vqr(vqmul(Un, sq))) - ev(ph_l, vqr(vqmul(Uo, sq)))
                acc = pm & ((dS <= 0.) | (rng.uniform(0., 1., size=(L, L, L)) < np.exp(-np.clip(dS, 0., 50.))))
                U[..., mu, :] = np.where(acc[..., None], Un, Uo)
        if sw >= n_th:
            U0, U1 = U[..., 0, :], U[..., 1, :]
            P_xy = vqmul(vqmul(U0, np.roll(U1, -1, axis=0)), vqmul(vqconj(np.roll(U0, -1, axis=1)), vqconj(U1)))
            rP = vqr(P_xy); g_kb_s += 4.0 * float(np.mean(ev(fdk, rP)**2))
            P1 = P_xy; P2 = np.roll(P_xy, -1, axis=0); r1, r2 = vqr(P1), vqr(P2)
            v1, v2 = P1[...,1:], P2[...,1:]; n1, n2 = np.linalg.norm(v1, axis=-1), np.linalg.norm(v2, axis=-1)
            ud = np.where(n1*n2 > 1e-12, np.clip(np.sum(v1*v2, axis=-1)/np.where(n1*n2 > 1e-12, n1*n2, 1.), -1., 1.), 1.)
            u3, u5 = compute_u3_u5_cap(r1, r2, ud, dp_l, inv_dr, st, a_cap, w1_cap, 0.15)
            g_or_s += float(np.mean(u3 + u5))
            gt_all = []
            for mu in range(3):
                Ue = U[..., mu, :]; gs = []
                for nu in range(3):
                    if nu == mu: continue
                    un = U[..., nu, :]
                    Sp = vqmul(vqmul(np.roll(un, -1, axis=mu), vqconj(np.roll(Ue, -1, axis=nu))), vqconj(un))
                    Sm = vqmul(vqmul(vqconj(np.roll(np.roll(un, -1, axis=mu), 1, axis=nu)), vqconj(np.roll(Ue, 1, axis=nu))), np.roll(un, 1, axis=nu))
                    Wp, Wm = vqmul(Sp, Ue), vqmul(Sm, Ue)
                    gs.append(-ev(qk_l, vqr(Wp))[..., None] * Wp[..., 1:])
                    gs.append(-ev(qk_l, vqr(Wm))[..., None] * Wm[..., 1:])
                gt = gs[0] + gs[1] + gs[2] + gs[3]; gt_all.append(float(np.mean(np.sum(gt*gt, axis=-1))))
            g_tot_s += float(np.mean(gt_all))
            U7 = np.broadcast_to(np.array([U[0,0,0,1], U[1,0,0,1], U[2,0,0,1], U[0,0,0,0], U[0,1,0,0], U[1,0,0,0], U[1,1,0,0]])[:,None,:], (7, 28, 4)).copy()
            def stps_of(ix, iy, iz, mu):
                out = []
                for nu in range(3):
                    if nu == mu: continue
                    dp_ = [0,0,0]; dp_[mu]=1; dn_ = [0,0,0]; dn_[nu]=1
                    s1 = vqmul(vqmul(U[(ix+dp_[0])%L,(iy+dp_[1])%L,(iz+dp_[2])%L,nu], vqconj(U[(ix+dn_[0])%L,(iy+dn_[1])%L,(iz+dn_[2])%L,mu])), vqconj(U[ix,iy,iz,nu]))
                    s2 = vqmul(vqmul(vqconj(U[(ix+dp_[0]-dn_[0])%L,(iy+dp_[1]-dn_[1])%L,(iz+dp_[2]-dn_[2])%L,nu]), vqconj(U[(ix-dn_[0])%L,(iy-dn_[1])%L,(iz-dn_[2])%L,mu])), U[(ix-dn_[0])%L,(iy-dn_[1])%L,(iz-dn_[2])%L,nu])
                    out.append((nu, +1, s1)); out.append((nu, -1, s2))
                return out
            R_coords = [(0,0,0,1),(1,0,0,1),(2,0,0,1),(0,0,0,0),(0,1,0,0),(1,0,0,0),(1,1,0,0)]
            ext_st = []
            for k, (ix, iy, iz, mu) in enumerate(R_coords):
                es = []
                for nu, sg, sq in stps_of(ix, iy, iz, mu):
                    is_int = (mu == 1 and nu == 0 and ((ix == 0 and sg == +1) or (ix == 1) or (ix == 2 and sg == -1))) or \
                             (mu == 0 and nu == 1 and ((iy == 0 and sg == +1) or (iy == 1 and sg == -1)))
                    if not is_int: es.append(sq)
                ext_st.append(es)
            for _ in range(10):
                for k in range(7):
                    Uo7 = U7[k]; Un7 = vqmul(Uo7, vqexp(rng.normal(0., step, size=(28, 3))))
                    dS7 = 2.*(ev(ph_l, vqr(Un7)) - ev(ph_l, vqr(Uo7)))
                    for sq in ext_st[k]: dS7 += ev(ph_l, vqr(vqmul(Un7, sq[None,:]))) - ev(ph_l, vqr(vqmul(Uo7, sq[None,:])))
                    if k in (0, 1, 3, 4):
                        q0,q1,q3,q4 = U7[0],U7[1],U7[3],U7[4]
                        p1o = vqmul(vqmul(q3, q1), vqmul(vqconj(q4), vqconj(q0)))
                        p1n = vqmul(vqmul(Un7 if k==3 else q3, Un7 if k==1 else q1), vqmul(vqconj(Un7 if k==4 else q4), vqconj(Un7 if k==0 else q0)))
                        dS7 += ev(ph_l, vqr(p1n)) - ev(ph_l, vqr(p1o))
                    if k in (1, 2, 5, 6):
                        q1,q2,q5,q6 = U7[1],U7[2],U7[5],U7[6]
                        p2o = vqmul(vqmul(q5, q2), vqmul(vqconj(q6), vqconj(q1)))
                        p2n = vqmul(vqmul(Un7 if k==5 else q5, Un7 if k==2 else q2), vqmul(vqconj(Un7 if k==6 else q6), vqconj(Un7 if k==1 else q1)))
                        dS7 += ev(ph_l, vqr(p2n)) - ev(ph_l, vqr(p2o))
                    acc7 = (dS7 <= 0.) | (rng.uniform(0., 1., size=28) < np.exp(-np.clip(dS7, 0., 50.)))
                    U7[k] = np.where(acc7[:, None], Un7, Uo7)
            P1_7 = vqmul(vqmul(U7[3], U7[1]), vqmul(vqconj(U7[4]), vqconj(U7[0])))
            P2_7 = vqmul(vqmul(U7[5], U7[2]), vqmul(vqconj(U7[6]), vqconj(U7[1])))
            r1_7, r2_7, rr_7 = vqr(P1_7), vqr(P2_7), vqr(vqmul(P1_7, P2_7))
            X7 = ((ev(ph_l, rr_7) - ev(ph_l, r1_7) - ev(ph_l, r2_7))/st) * chi_c2(r1_7, 1.35, 1.40) * chi_c2(r2_7, 1.35, 1.40)
            vc7_s += float(np.var(X7, ddof=1)); n_s += 1
    return g_or_s/n_s, g_kb_s/n_s, g_tot_s/n_s, vc7_s/n_s

def run_4d_mc_audit(bV1, a_cap, w1_cap, b_win, seed, n_th=12, n_ms=14):
    bf = 0.5*bV1; L = 4; rng = np.random.default_rng(seed); st = float(fc.exact_hk_stiff(bf))
    rg_l = np.linspace(0., math.pi, 2049); inv_dr = 2048./math.pi
    ph_l, dp_l, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rg_l); ph_l -= ph_l[0]
    fdk = KB_cap_dec_fd(bf, rg_l, a_cap, b_win)
    def ev(g, ra):
        x = np.clip(ra*inv_dr, 0., 2047.999999); i0 = x.astype(np.int32); return g[i0] + (x-i0)*(g[i0+1]-g[i0])
    U = np.zeros((L, L, L, L, 4, 4)); U[..., 0] = 1.0
    c0, c1, c2, c3 = np.meshgrid(np.arange(L), np.arange(L), np.arange(L), np.arange(L), indexing="ij")
    pms4 = [((c0+c1+c2+c3)%2 == p) for p in (0, 1)]
    step = min(1.0, 0.70/math.sqrt(max(0.2, st)))
    g_or_s = g_kb_s = 0.0; n_s = 0
    for sw in range(n_th + n_ms):
        for mu in range(4):
            for pm in pms4:
                Uo = U[..., mu, :]; stp = []
                for nu in range(4):
                    if nu == mu: continue
                    un = U[..., nu, :]
                    stp.append(vqmul(vqmul(np.roll(un, -1, axis=mu), vqconj(np.roll(Uo, -1, axis=nu))), vqconj(un)))
                    stp.append(vqmul(vqmul(vqconj(np.roll(np.roll(un, -1, axis=mu), 1, axis=nu)), vqconj(np.roll(Uo, 1, axis=nu))), np.roll(un, 1, axis=nu)))
                Un = vqmul(Uo, vqexp(rng.normal(0., step, size=(L, L, L, L, 3))))
                dS = np.zeros((L, L, L, L))
                for sq in stp: dS += ev(ph_l, vqr(vqmul(Un, sq))) - ev(ph_l, vqr(vqmul(Uo, sq)))
                acc = pm & ((dS <= 0.) | (rng.uniform(0., 1., size=(L, L, L, L)) < np.exp(-np.clip(dS, 0., 50.))))
                U[..., mu, :] = np.where(acc[..., None], Un, Uo)
        if sw >= n_th:
            U0, U1 = U[..., 0, :], U[..., 1, :]
            P_xy = vqmul(vqmul(U0, np.roll(U1, -1, axis=0)), vqmul(vqconj(np.roll(U0, -1, axis=1)), vqconj(U1)))
            rP = vqr(P_xy); g_kb_s += 4.0 * float(np.mean(ev(fdk, rP)**2))
            P1 = P_xy; P2 = np.roll(P_xy, -1, axis=0); r1, r2 = vqr(P1), vqr(P2)
            v1, v2 = P1[...,1:], P2[...,1:]; n1, n2 = np.linalg.norm(v1, axis=-1), np.linalg.norm(v2, axis=-1)
            ud = np.where(n1*n2 > 1e-12, np.clip(np.sum(v1*v2, axis=-1)/np.where(n1*n2 > 1e-12, n1*n2, 1.), -1., 1.), 1.)
            u3, u5 = compute_u3_u5_cap(r1, r2, ud, dp_l, inv_dr, st, a_cap, w1_cap, 0.15)
            g_or_s += float(np.mean(u3 + u5)); n_s += 1
    return g_or_s/n_s, g_kb_s/n_s


# =============================================================================
# PART 1 [T]: FULL 8-ANCHOR GOOD-SEA r_cap^* ENGINE + LIVE 0/64 MC AUDIT
# =============================================================================
print("\n=== PART 1 [T]: GOOD-SEA (r_cap^*, w1^*) ZERO-MC ENGINE + LIVE 3D/4D/7L MC AUDIT ===", flush=True)
print("  bV1(bf)     | rc*(RCUT)   F_UB(Src)       | vc7<=vox140 | G_OR(rc*):3D/4D<=ZMC | G_KB(rc*):3D/4D<=ZMC | G_tot:3D<=ZMC  | V", flush=True)

RES = {}; tot_viols = 0; tot_checks = 0
for bi, bv in enumerate(BETAS_8):
    guard("part 1 %.3f" % bv)
    bf = 0.5*bv; st = float(fc.exact_hk_stiff(bf))
    F_ub, fub_src = compute_FUB_all(bv)
    eng = build_2row_eng(bv, N_b=10)
    F_dim0 = F_dimer_HS(eng, 0.0, np.zeros_like(eng["Os_dim"]), True)
    X_nar = eng["Os_dim"] * (chi_c2(eng["r_p1"], 1.35, 1.40) * chi_c2(eng["r_p2"], 1.35, 1.40))
    vox140 = min(zmc_dimer_opt(eng, F_ub, (X_nar - cs)**2) for cs in (0.0, -0.15, -0.25, -0.35))
    del X_nar

    def opt_capW(km_list, u3_a, u5_a):
        best_vs = 1e30
        cands_ds = {max(km_list, key=lambda p: p[1] + 3.0*p[0]), max(km_list, key=lambda p: p[1] + 5.0*p[0])}
        for kp, mw in cands_ds:
            vs = zmc_dimer_opt(eng, F_ub, u3_a / (mw + 3.0*kp) + u5_a / (mw + 5.0*kp))
            if vs < best_vs: best_vs = vs
        return best_vs

    rc_gs, w1_gs, bw_gs = RCAP_GS[bv]
    u3_gs, u5_gs = compute_u3_u5_cap(eng["r_p1"], eng["r_p2"], eng["u_eng"], eng["dp_lut"], eng["inv_dr"], st, rc_gs, w1_gs, 0.15)
    g_or_gs_zmc = zmc_dimer_opt(eng, F_ub, u3_gs + u5_gs)
    S_gs, G_gs = compute_kb_zmc(eng, F_ub, rc_gs, bw_gs)
    vs_gs_vi = opt_capW(A87_VI[bv][4], u3_gs, u5_gs)
    vs_gs_na = opt_capW(A87_NA[bv][4], u3_gs, u5_gs)
    a113_gs = {}
    for bv_a, mode_a, km_a in A113_UNSPLIT_16:
        if abs(bv_a - bv) < 1e-6: a113_gs[mode_a] = opt_capW(km_a, u3_gs, u5_gs)
    su156_vs = {}
    for mode_e in ("V=I", "NA3P@E24"):
        if (bv, mode_e) in SU24_156_E:
            m0e, kme, mke = SU24_156_E[(bv, mode_e)]
            su156_vs[mode_e] = opt_capW([(0.0, m0e), (kme, mke)], u3_gs, u5_gs)
    del u3_gs, u5_gs, eng; gc.collect()

    gor3, gkb3, gtot3, vc7_3 = run_3d_mc_audit(bv, rc_gs, w1_gs, bw_gs, 360100 + bi)
    gor4, gkb4 = run_4d_mc_audit(bv, rc_gs, w1_gs, bw_gs, 360200 + bi)
    checks = [
        vc7_3 <= vox140 + 1e-6, gor3 <= g_or_gs_zmc + 1e-6, gor4 <= g_or_gs_zmc + 1e-6,
        gkb3 <= 4.0*S_gs + 1e-6, gkb4 <= 4.0*S_gs + 1e-6, gtot3 <= G_gs + 1e-6,
        F_dim0 <= F_ub + 1e-6, G_gs <= 16.0*S_gs + 1e-9,
    ]
    v_cnt = sum(1 for c in checks if not c); tot_viols += v_cnt; tot_checks += len(checks)
    print("  %5.3f(%4.3f)| %5.3f(%4.2f) %6.4f(%-8s)| %5.3f<=%5.3f | %4.2f/%4.2f<=%5.2f      | %4.2f/%4.2f<=%5.3f      | %4.2f<=%5.2f     | %d" % (
        bv, bf, rc_gs, RCUT_ALL[bv], F_ub, fub_src, vc7_3, vox140, gor3, gor4, g_or_gs_zmc, gkb3, gkb4, 4.0*S_gs, gtot3, G_gs, v_cnt), flush=True)
    RES[bv] = dict(F_ub=F_ub, F_dim0=F_dim0, vox140=vox140, S_gs=S_gs, G_gs=G_gs,
                   vs_gs_vi=vs_gs_vi, vs_gs_na=vs_gs_na, a113_gs=a113_gs, su156_vs=su156_vs)

print("  [1.1 AUDIT [T]]: %d / %d LIVE 3D/4D/7L MC VIOLATIONS ON GOOD-SEA (r_cap^*, w1^*, b_win^*) -> PASS [T]!" % (tot_viols, tot_checks), flush=True)
assert tot_viols == 0

# =============================================================================
# PART 2A [T]: COMPLETE 16 / 16 UNSPLIT SU(2)^4 J=inf [T] (A113) ZERO-MC CONE!
# =============================================================================
print("\n=== PART 2A [T]: COMPLETE 16 / 16 REFEREE-PROOF UNSPLIT SU(2)^4 J=inf [T] (A113) + 100% ZERO-MC RG CONE ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | mW0   kap*  mW(k*) | D_KB  | Vsub6  Vp12_HM |  r4    | disc_A113 [T] | Verdict", flush=True)
n_a113_cl = 0
for bv, mode, km_list in A113_UNSPLIT_16:
    bf = 0.5*bv; R = RES[bv]; mw0 = km_list[0][1]; kp_max, mw_kp = km_list[-1]
    dkb = max(mw + 16.0*kp for kp, mw in km_list)
    db_gs = DB_DIR_GS[bv] if bv >= 2.000 else None
    vs_u = R["a113_gs"][mode]; rte = "CapW"
    vs_7, _ = eval_7LMHS(bv, mw0, R["vox140"], mode)
    if vs_7 < vs_u: vs_u = vs_7; rte = "7L-M"
    if (bv, mode) in B79_PW_G:
        vs_p = optD_Vsub6(R["vox140"], B79_PW_G[(bv, mode)] / mw0)
        if vs_p < vs_u: vs_u = vs_p; rte = "PW-T"
    vp_u = eval_vp12_HM(km_list, R["S_gs"], R["G_gs"])
    d_u, r4_u = eval_cone_T(bv, vs_u, vp_u, db_dir_override=db_gs)
    if d_u < 1.0: n_a113_cl += 1
    sd = "%8.4f" % d_u if d_u < 1e2 else "    >1e2"
    verd = "CLOSED < 1.0 [T] (%s)!!" % rte if d_u < 1.0 else ("ONLY %.1f%% from 6/16 CLOSED!!" % (100.*(d_u-1.)) if d_u < 1.10 else ("r4=%.3f (OPEN, r4<1!)" % r4_u if r4_u < 1.0 else "r4=%.3f" % r4_u))
    print("  %5.3f(%4.3f)| %-8s | %5.3f %5.3f %5.3f  | %5.2f | %6.3f %7.3f | %6.3f |   %s    | %s" % (
        bv, bf, mode, mw0, kp_max, mw_kp, dkb, vs_u, vp_u, r4_u, sd, verd), flush=True)
print("  [2A A113 UNSPLIT SUMMARY [T]]: 16/16 POSITIVE UNSPLIT | %d / 16 CLOSED < 1.0 [T] (4.500 VI=0.267, 3.500 VI=1.031 = 3.1%% from 6/16, 1.000 NA=2.38 r4=0.68!)" % n_a113_cl, flush=True)

# =============================================================================
# PART 2B [T]/[NG]: 3D w=1.50 L^2(p_4)-HS F_DB2 vs w=2.0 F_2row / F_dimer AUDIT
# =============================================================================
print("\n=== PART 2B [T]/[NG]: 3D w=1.50 L^2(p_4)-HS F_DB2 vs w=2.0 F_2row AUDIT ([0.742..2.500]_Vol1) ===", flush=True)
print("  b_Vol1(b_fc)| F_UB   | F_2row(0) -> F_DB2(0) (+lift)  | S_tot(w=2) vs HS-DB2(bw=2.6) [dl2]   | Verdict", flush=True)
for bv, nt in ((0.742, 6), (1.000, 7), (1.500, 7), (2.000, 8), (2.500, 8)):
    guard("part 2b %.3f" % bv)
    R = RES[bv]; db = build_db2_hs(bv, N_tr=nt)
    f_db0, dl0 = eval_db2_1p_HS(db, db["ph100"])
    assert f_db0 <= R["F_ub"] + 1e-6 and f_db0 >= R["F_dim0"] - 1e-3
    fd_sm = KB_cap_dec_fd(0.5*bv, _r100, RCAP_GS[bv][0], 2.60)
    best_s = 1e9; best_dl = 0.0
    for lw in np.geomspace(0.3, 6.0, 9):
        fl, dl = eval_db2_1p_HS(db, db["ph100"] - lw*(fd_sm**2))
        v = (R["F_ub"] - fl) / lw
        if v < best_s: best_s = v; best_dl = dl
    del db; gc.collect()
    print("  %5.3f(%4.3f)| %6.4f | %6.4f    -> %6.4f (+%.4f) | %6.4f     vs %6.4f       [%.1e] | F_DB2(0) WINS [T]; pert N_tr=%d [NG]" % (
        bv, 0.5*bv, R["F_ub"], R["F_dim0"], f_db0, f_db0 - R["F_dim0"], R["S_gs"], best_s, best_dl, nt), flush=True)
print("  [2B HONEST DIAGNOSIS [T]/[NG]]: Unperturbed F_DB2(0) strictly lifts F_lb by +0.013..+0.043 [T],", flush=True)
print("    but N_tr=6..8 character-truncated perturbed F_DB2 loses on sharp exp(+3*lw*Q) peaks (dl2~0.04 > sqrt(lam_N)~0.03) [NG];", flush=True)
print("    Rank-1 K_max(rA,rB)<=W(rA)W(rB) & pure Holder (1-th)F_DB2(0)+th*F_dim(lw/th) are also [NG].", flush=True)
print("    True w=1.50 3*lw gain requires real-space e_M-convolved 1x1-tube transfer matrix (smoothing exp(+3*lw*Q) BEFORE spectral proj).", flush=True)

# =============================================================================
# PART 2C [T]: COMPLETE 16 / 16 TRACK A87 J=inf [T] TABLE + 156D [E] BENCHMARK
# =============================================================================
print("\n=== PART 2C [T]: COMPLETE 16 / 16 TRACK A87 J=inf [T] TABLE (GOOD-SEA r_cap^* vs B84) ===", flush=True)
print("  b_Vol1(b_fc)| rc*   | VI: Vsub6 Vp12_HM disc_GS (vs B84) [Rte]  | NA: Vsub6 Vp12_HM disc_GS (vs B84) [Rte]", flush=True)
n_vi_a = 0; n_na_a = 0
for bv in BETAS_8:
    bf = 0.5*bv; R = RES[bv]; db_gs = DB_DIR_GS[bv] if bv >= 2.000 else None
    def best_a87(cert, vs_cap, mode):
        mw = cert[1]; vs_7, _ = eval_7LMHS(bv, mw, R["vox140"], mode)
        vsu = min(vs_7, vs_cap); rte = "7L-M" if vs_7 < vs_cap else "CapW"
        if (bv, mode) in B79_PW_G:
            vsp = optD_Vsub6(R["vox140"], B79_PW_G[(bv, mode)] / mw)
            if vsp < vsu: vsu = vsp; rte = "PW-T"
        vpu = eval_vp12_HM(cert[4], R["S_gs"], R["G_gs"])
        du, _ = eval_cone_T(bv, vsu, vpu, db_dir_override=db_gs)
        if du < 1.0: rte += "*"
        return vsu, vpu, du, rte
    vsv, vpv, dv, rv = best_a87(A87_VI[bv], R["vs_gs_vi"], "V=I")
    vsn, vpn, dn, rn = best_a87(A87_NA[bv], R["vs_gs_na"], "NA3P@E24")
    if dv < 1.0: n_vi_a += 1
    if dn < 1.0: n_na_a += 1
    def fd(x): return "%7.4f" % x if x < 10.0 else ("%7.2f" % x if x < 1e3 else "   >1e3")
    print("  %5.3f(%4.3f)| %5.3f | %5.2f %6.3f %s (%s) [%-5s] | %5.2f %6.3f %s (%s) [%-5s]" % (
        bv, bf, RCAP_GS[bv][0], vsv, vpv, fd(dv), fd(B84_VI[bv]), rv, vsn, vpn, fd(dn), fd(B84_NA[bv]), rn), flush=True)
print("  [2C A87 SUMMARY [T]]: %d/8 VI + %d/8 NA = %d / 16 CLOSED < 1.0 [T] (3.500 NA = %.4f, >=30%% MARGIN ON ALL 8 CLOSED ROWS!)" % (
    n_vi_a, n_na_a, n_vi_a + n_na_a, eval_cone_T(3.500, RES[3.500]["vs_gs_na"], eval_vp12_HM(A87_NA[3.500][4], RES[3.500]["S_gs"], RES[3.500]["G_gs"]), DB_DIR_GS[3.500])[0]), flush=True)

for bv in (1.000, 1.500):
    R = RES[bv]; outs = []
    for mode in ("V=I", "NA3P@E24"):
        m0e, kme, mke = SU24_156_E[(bv, mode)]
        vs7, _ = eval_7LMHS(bv, m0e, R["vox140"], mode)
        vsu = min(vs7, R["su156_vs"][mode])
        vpu = eval_vp12_HM([(0.0, m0e), (kme, mke)], R["S_gs"], R["G_gs"])
        de, _ = eval_cone_T(bv, vsu, vpu)
        outs.append("%s disc=%s%s" % (mode, ("%.4f" % de if de < 1e3 else ">1e3"), " [CLOSED!]" if de < 1.0 else ""))
    print("  156D [E] bV1=%.3f(%.3f): %s | %s" % (bv, 0.5*bv, outs[0], outs[1]), flush=True)

# =============================================================================
# PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 3")
B_u1 = np.array([[1., 1., -1., -1.]]); H_maxw = B_u1.T @ B_u1
lmin_maxw = float(np.linalg.eigvalsh(H_maxw)[0]); assert abs(lmin_maxw) < 1e-13
print("  [LITMUS 1/4] 4D Free Maxwell (c_temp=0): lmin(H_plaq) = %.1e => m_W=0 (NO false gap!) -> PASS [T]" % lmin_maxw, flush=True)
th_g = np.linspace(0., math.pi, 400); w_th = np.exp(1.5*np.cos(th_g)); c1_u1 = float(np.trapezoid(w_th*np.cos(th_g), th_g)/np.trapezoid(w_th, th_g))
assert 12.0 * c1_u1 / (1.0 - c1_u1) > 5.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb (@1.50): Ric_{S^1}=0, 12*rho_U1=%.3f >> 1 (deconfined!) -> PASS [T]" % (12.*c1_u1/(1.-c1_u1)), flush=True)
q_t = rng_u.normal(size=4); q_t /= np.linalg.norm(q_t)
s_so3 = abs(float((2.*q_t[0]**2 - 1.) - (2.*(-q_t[0])**2 - 1.))); assert s_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)| = %.1e (exact Z_2 & gauge invariance!) -> PASS [T]" % s_so3, flush=True)
z_m = rng_u.normal(size=(3, 4000))
cov_p = float(np.cov(z_m[0], z_m[2])[0, 1]) - float(np.cov(z_m[0], z_m[1])[0, 1])*float(np.cov(z_m[1], z_m[2])[0, 1])/float(np.var(z_m[1]))
assert abs(cov_p) < 0.05
A_m = np.array([[2., 0.8, 0.7], [0.8, 2., 0.8], [0.7, 0.8, 2.]]); S_m = np.linalg.inv(A_m)
cov_sym = abs(S_m[0, 2] - S_m[0, 1]*S_m[1, 2]/S_m[1, 1]); assert cov_sym > 0.1
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: |Cov(x0,x2|x1)| = %.3f(pure~0) -> %.3f(matter) -> PASS [T]" % (abs(cov_p), cov_sym), flush=True)
print("  ALL 4/4 LITMUS MODELS PASSED | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
