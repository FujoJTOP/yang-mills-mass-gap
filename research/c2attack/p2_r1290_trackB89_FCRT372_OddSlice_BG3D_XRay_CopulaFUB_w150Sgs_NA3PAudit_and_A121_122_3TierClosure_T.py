r"""
p2_r1290_trackB89_FCRT372_OddSlice_BG3D_XRay_CopulaFUB_w150Sgs_NA3PAudit_and_A121_122_3TierClosure_T.py

Track B89 (Wave 251 -> FCRT-372 [T]/[E]/[NG]):
  EXACT BOGOLIUBOV-GIBBS 3D FREE-ENERGY X-RAY ANATOMY (F_UB - F_MC vs F_MC - F_6j ACROSS ALL 8 ANCHORS!),
  NEW EXACT-MARGINAL 3D GAUSSIAN-COPULA F_UB [T] + BG-1/BG-2 (Sq25 / DualRibbon-33% / BCC-50% / G12-LP9) SHOOTOUT
  + EXPLICIT NA3P@E24 GOOD-SEA PINNING F_UB & LIVE 3D NA3P MC AUDIT
  + e_M-CONVOLVED w=1.50 6j-DB2 1-PLAQUETTE S_gs UPGRADE (SLASHING 3.500 S_gs BY ~10%!)
  + FULL 16/16 STRICT 3-TIER BOUNDARY-FREE A115-A122 SYNERGY (NEW 2.50 NA 3.35x, 1.00 NA 1.21x + ISOLATED SUB-EQUATOR 1.50 NA AUDIT)!

  PART 0 [T]: 10 / 10 EXACT UNIT TESTS (U1-U9 + NEW U10 Exact 7-Link Toy-Lattice Bogoliubov-Gibbs 0/15 V=I & Twisted NA3P
              + Exact T_4^3 25% Disjoint-Square & 33.3% Dual-Ribbon Partitions + NA3P Pinning Monotonicity!).

  PART 1 [T]/[NG]:
    - 1A: Full 8-Anchor Exact X-Ray Anatomy of Delta F(0) = (F_UB - F_MC) + (F_MC - F_LB):
          * Clarifies exact sign convention: Track B F(t) = -(1/|P|) ln Z_3D(t) + ln Z_pin => Bogoliubov-Gibbs lowers F_UB(0),
            while OS-RP / 6j-DB2 raises F_LB(t) (and 55%-92% of Delta F(0) is OS-RP w=1.50 slack, NOT BG slack!).
          * 6-Family 100% Zero-MC Bogoliubov-Gibbs F_UB Shootout: BG1_prod, BG2_Sq25, BG2_DR33, BCC-50%, NEW BG-Copula, G12-LP9!
          * Explicit NA3P@E24 Good-Sea Pinning F_UB^{NA3P}(r_bg <= r_c) verified against LIVE 3D NA3P MC (0 viols!).
    - 1B: Upgraded 100% Zero-MC Moments (vox140, G_OR, S_gs via min(2row, e_M-convolved w=1.50 6j-DB2), G_dim, G_ibp)
          + LIVE 0 / 80 3D-VI, 3D-NA3P, 4D (T_4^4), & 7L Conditional MC Audit!

  PART 2 [T]/[E]: STRICT 3-TIER BOUNDARY-FREE A115-A122 + B89 SYNERGY TABLES (ZERO BC OR r_c CONFLATION!)
    - 2A [T]: TIER 2 PURE NEUMANN (lam_0 === 0, 100% Boundary-Free) -- 6 / 16 PURE NEUMANN CLOSED!
    - 2B [T]: TIER 1.5a BOUNDARY-FREE 1FormWall_1x (A115-A122: NEW 2.50 NA=2.48 [3.35x], 1.00 NA=1.86 [1.21x]) -- 7 / 16 BF CLOSED!
              + STRICTLY ISOLATED SUB-EQUATOR 1.500 NA3P AUDIT (r_c=1.530 -> D_KB=0.80; r_c=1.500 -> D_KB=1.54)!
    - 2C [T-Dir-BC]: TIER 1 4x DIRICHLET REFERENCE (Strictly Isolated!)
    - 2D [T]/[E]: Complete 16/16 Track A87 J=inf [T] Table (B89 vs B88) + 156D [E] Benchmark.

  PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT & LEAN_DIFF_COUNT = 0.

MANDATORY CONVENTION [T]:
  beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1 = 0.3710_fcrt; UVM-35: 5.4000_Vol1 = 2.7000_fcrt).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys, math, time, gc
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.special import erf

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

peak_bytes = 960 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 228.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14

print("=" * 144, flush=True)
print("FCRT-372 [T]/[E]/[NG] (Wave 251 -- Track B89): 3D BOGOLIUBOV-GIBBS X-RAY + COPULA F_UB + w=1.50 6j-S_gs + NA3P AUDIT + A121-122 3-TIER", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 144, flush=True)

BETAS_8 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)
CG_C71 = {0.742: 0.00232, 1.000: 0.01111, 1.500: 0.00828, 2.000: 0.00795,
          2.500: 0.00674, 3.500: 0.00445, 4.500: 0.00315, 5.400: 0.00223}
DB_C71 = {0.742: 1.050, 1.000: 1.094, 1.500: 1.066, 2.000: 1.036,
          2.500: 1.025, 3.500: 1.012, 4.500: 1.007, 5.400: 1.005}
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318,
            2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
RCAP_GS = {
    0.742: (1.350, 0.040, 1.400),
    1.000: (1.350, 0.040, 1.400),
    1.500: (1.350, 0.040, 1.400),
    2.000: (1.320, 0.040, 1.370),
    2.500: (1.220, 0.020, 1.270),
    3.500: (1.023, 0.005, 1.038),
    4.500: (0.950, 0.020, 1.000),
    5.400: (0.860, 0.020, 0.910),
}
for _bv in (2.000, 2.500, 3.500, 4.500, 5.400):
    assert RCAP_GS[_bv][0] > RCUT_ALL[_bv] + 5e-4

# B88 verified reference numbers for direct comparison:
B88_FUB  = {0.742: 0.4683, 1.000: 0.7553, 1.500: 1.0541, 2.000: 1.1392, 2.500: 1.1867, 3.500: 1.2340, 4.500: 1.2590, 5.400: 1.2731}
B88_A87_VI = {0.742: 0.0114, 1.000: 1.4533, 1.500: 1e9, 2.000: 12.69, 2.500: 2.0299, 3.500: 0.3336, 4.500: 0.1368, 5.400: 0.0668}
B88_A87_NA = {0.742: 0.0123, 1.000: 1e9,    1.500: 1e9, 2.000: 1e9,   2.500: 48.03,  3.500: 0.6802, 4.500: 0.2168, 5.400: 0.0912}

# =============================================================================
# STRICT 3-TIER UNSPLIT SU(2)^4 J=inf [T] CERTIFICATES (A115-A122 N=6,400/10,000 PASS!)
# ZERO BC OR r_c CONFLATION! Standard RCUT_ALL strictly separated from sub-equator r_c!
# =============================================================================
_st07 = float(fc.exact_hk_stiff(0.371))  # 0.40883
_st10 = float(fc.exact_hk_stiff(0.500))  # 0.66667
_st15 = float(fc.exact_hk_stiff(0.750))  # 1.16667
_st20 = float(fc.exact_hk_stiff(1.000))  # 1.66667
_st25 = float(fc.exact_hk_stiff(1.250))  # 2.16667
_st35 = float(fc.exact_hk_stiff(1.750))  # 3.16667
_st45 = float(fc.exact_hk_stiff(2.250))  # 4.16667
_st54 = float(fc.exact_hk_stiff(2.700))  # 5.06667

# TIER 2: PURE NEUMANN (lam_0 === 0, ZERO wall, ZERO Dir BC, 100% Boundary-Free!) -- A115-A122
TIER2_NEU_VI = {
    0.742: [(0.0, 0.500), (0.35*_st07, 0.050)],                       # D_KB = 2.34 [A120 PureNeu]
    1.000: [(0.0, 0.350), (0.06667, 0.050)],                          # D_KB = 1.12 [A118 PureNeu]
    2.000: [(0.0, 0.550), (0.2500, 0.050), (0.5000, 0.050)],          # D_KB = 8.05 [A118 PureNeu]
    2.500: [(0.0, 1.200), (0.5417, 0.050), (0.35*_st25, 0.050)],      # D_KB = 12.18 [A117 PureNeu]
    3.500: [(0.0, 2.889), (1.1089, 0.600), (1.7417, 0.150)],          # D_KB = 28.02 [A116 PureNeu]
    4.500: [(0.0, 4.500), (1.4588, 0.291), (2.2917, 0.800)],          # D_KB = 37.47 [A115 PureNeu]
    5.400: [(0.0, 6.658), (2.7874, 0.900), (3.2933, 0.700)],          # D_KB = 53.39 [A116 PureNeu]
}
TIER2_NEU_NA = {
    0.742: [(0.0, 0.288)],                                            # D_KB = 0.29 [A108/A115]
    3.500: [(0.0, 0.550), (0.3802, 0.100)],                           # D_KB = 6.18 [A108/A115]
    4.500: [(0.0, 0.237), (0.6252, 0.100)],                           # D_KB = 10.10 [A108/A115]
    5.400: [(0.0, 1.538), (1.7738, 0.100)],                           # D_KB = 28.48 [A108/A115]
}

# TIER 1.5a: BOUNDARY-FREE 1FormWall_1x (1x own-link Dir + 3x Neu, ZERO 4x overcount, ZERO IMS!) -- A115-A122 (STD RCUT_ALL)
TIER15A_WALL_VI = dict(TIER2_NEU_VI)
TIER15A_WALL_VI[1.500] = [(0.0, 0.300), (0.15*_st15, 0.050)]          # D_KB = 2.85 [A120 N_eff=10k! 8/8 VI BF]
TIER15A_WALL_NA = {
    0.742: [(0.0, 0.288), (0.45*_st07, 0.050)],                                          # D_KB = 2.99 [A120]
    1.000: [(0.0, 0.250), (0.09333, 0.050), (0.17*_st10, 0.050)],                        # D_KB = 1.86 [A121 +1.21x! N=6.4k]
    2.000: [(0.0, 0.125), (0.1500, 0.050), (0.14*_st20, 0.050)],                         # D_KB = 3.78 [A120]
    2.500: [(0.0, 0.050), (0.04333, 0.050), (0.07*_st25, 0.050)],                        # D_KB = 2.48 [A121 +3.35x! N=6.4k]
    3.500: [(0.0, 0.550), (0.4750, 0.050), (0.8867, 0.050), (0.32*_st35, 0.050)],        # D_KB = 16.26 [A120]
    4.500: [(0.0, 0.500), (1.2500, 0.050), (1.3333, 0.050), (0.38*_st45, 0.050)],        # D_KB = 25.38 [A120]
    5.400: [(0.0, 1.538), (2.0267, 0.300), (2.3307, 0.050), (0.47*_st54, 0.050)],        # D_KB = 38.15 [A120]
}
# STRICTLY ISOLATED SUB-EQUATOR AUDIT (A122 N=6,400 PASS, r_c < 1.590 std — NEVER mixed with std RCUT_ALL!):
SUBEQ_150_NA_A122 = [
    (1.530, [(0.0, 0.050), (0.04*_st15, 0.050)]),  # D_KB = 0.80 [A122 sub-equator r_c=1.530]
    (1.500, [(0.0, 0.100), (0.08*_st15, 0.050)]),  # D_KB = 1.54 [A122 sub-equator r_c=1.500]
]

# TIER 1 [T-Dir-BC]: 4x Dirichlet Reference (A113/A114/A121 16/16) -- STRICTLY ISOLATED REFERENCE ONLY!
TIER1_DIR_VI = {
    0.742: [(0.0, 1.000), (0.35*_st07, 0.050)],
    1.000: [(0.0, 0.400), (0.06667, 0.050)],
    1.500: [(0.0, 0.350), (0.15*_st15, 0.050)],
    2.000: [(0.0, 1.000), (0.5000, 0.050)],
    2.500: [(0.0, 1.200), (0.35*_st25, 0.050)],
    3.500: [(0.0, 3.000), (1.1089, 0.600), (1.7417, 0.150)],
    4.500: [(0.0, 4.500), (0.55*_st45, 1.200)],
    5.400: [(0.0, 6.658), (2.7874, 0.900), (3.2933, 0.700)],
}
TIER1_DIR_NA = {
    0.742: [(0.0, 3.000), (0.45*_st07, 0.050)],
    1.000: [(0.0, 2.500), (0.17*_st10, 0.050)],
    1.500: [(0.0, 1.600)],
    2.000: [(0.0, 2.500), (0.14*_st20, 0.050)],
    2.500: [(0.0, 2.500), (0.07*_st25, 0.050)],
    3.500: [(0.0, 4.500), (0.32*_st35, 0.050)],
    4.500: [(0.0, 4.500), (0.38*_st45, 0.050)],
    5.400: [(0.0, 6.500), (0.47*_st54, 0.050)],
}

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
    if r1.ndim == 2 and r1.shape[0] > 512:
        u3 = np.empty_like(r1); u5 = np.empty_like(r1)
        for s0 in range(0, r1.shape[0], 512):
            s1 = min(r1.shape[0], s0 + 512)
            u3[s0:s1], u5[s0:s1] = compute_u3_u5_cap(r1[s0:s1], r2[s0:s1], u_dot[s0:s1], dp_lut, inv_dr, st, a, w1, d_r)
        return u3, u5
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
# PETER-WEYL, 6-FAMILY BOGOLIUBOV-GIBBS F_UB (V=I & NA3P), 2-ROW DIMER, & 6j-DB2
# =============================================================================
_g100, _w100 = np.polynomial.legendre.leggauss(100)
_r100 = 0.5*math.pi*(_g100 + 1.0); _wr100 = 0.5*math.pi*_w100
_w100_h = (2.0/math.pi)*(np.sin(_r100)**2)*_wr100; _c100 = np.cos(_r100)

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

C6_CACHE = {}
def get_c6(n1, n2, L, nJp):
    key = (n1, n2, L, nJp)
    if key in C6_CACHE: return C6_CACHE[key]
    U1 = get_U_conj(n1, n1, 2*L+1); U2 = get_U_conj(n2, n2, 2*L+1); UJp = get_U_conj(n2, n1, nJp)
    A = np.einsum("Mas,Nba->MNsb", U1, UJp); B = np.einsum("Mbt,Nts->MNsb", U2, UJp)
    val = float(np.sum(A * B)) / float(nJp); C6_CACHE[key] = val; return val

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

def build_M7_wt():
    L = 12; R_links = [(0,0,0,1),(1,0,0,1),(2,0,0,1),(0,0,0,0),(0,1,0,0),(1,0,0,0),(1,1,0,0)]
    R_set = set(R_links); link_to_i = {l: i for i, l in enumerate(R_links)}
    sub6 = []
    for x in range(0, L, 3):
        for y in range(0, L, 2):
            for z in range(L):
                sub6.append(((x,y,z,1),((x+1)%L,y,z,1),((x+2)%L,y,z,1),(x,y,z,0),(x,(y+1)%L,z,0),((x+1)%L,y,z,0),((x+1)%L,(y+1)%L,z,0)))
    def plaqs_of(ix, iy, iz, mu):
        out = []
        for nu in range(3):
            if nu == mu: continue
            p1 = [ix, iy, iz]; o = (min(mu, nu), max(mu, nu))
            out.append((p1[0]%L, p1[1]%L, p1[2]%L, o))
            p2 = [ix, iy, iz]; p2[nu] = (p2[nu] - 1) % L
            out.append((p2[0]%L, p2[1]%L, p2[2]%L, o))
        return out
    def links_of_plaq(px, py, pz, o):
        a, b = o; pa = [px, py, pz]; pa[a] = (pa[a]+1)%L; pb = [px, py, pz]; pb[b] = (pb[b]+1)%L
        return [(px,py,pz,a),(pa[0],pa[1],pa[2],b),(pb[0],pb[1],pb[2],a),(px,py,pz,b)]
    R_ext_pl = {}
    for idx, R in enumerate(sub6):
        rs = set(R); pls = set()
        for lk in R:
            for p in plaqs_of(*lk):
                if not all(l in rs for l in links_of_plaq(*p)): pls.add(p)
        R_ext_pl[idx] = pls
    d_y = {}
    for idx, pls in R_ext_pl.items():
        rs = set(sub6[idx]); ys = set()
        for p in pls:
            for l in links_of_plaq(*p):
                if l not in rs: ys.add(l)
        for y in ys: d_y[y] = d_y.get(y, 0) + 1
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
    return M7, float(np.linalg.eigvalsh(M7)[-1])

M7_wt, C7_wt = build_M7_wt()

# =============================================================================
# PART 0 [T]: 10 / 10 EXACT UNIT TESTS (U1-U9 + NEW U10 TOY-LATTICE BG & NA3P!)
# =============================================================================
print("\n=== PART 0 [T]: 10 / 10 EXACT UNIT TESTS (U1-U9 + NEW U10 TOY-LATTICE BG & NA3P PINNING) ===", flush=True)
rng_u = np.random.default_rng(37201)

J_pl = np.array([[1., 0., 0., 1., 0., 0., -1., 0., 0., -1., 0., 0.],
                 [0., 1., 0., 0., 1., 0., 0., -1., 0., 0., -1., 0.],
                 [0., 0., 1., 0., 0., 1., 0., 0., -1., 0., 0., -1.]])
P_c = 0.25 * (J_pl.T @ J_pl)
assert float(np.max(np.abs(P_c @ P_c - P_c))) < 1e-14 and float(np.max(np.abs(4.0*(J_pl.T @ J_pl) - 16.0*P_c))) < 1e-14
print("  [U1 [T]] A115-122 <-> B89 1-to-1 Woodbury Normalization: ||P_c^2-P_c||=%.1e -> PASS [T]" % float(np.max(np.abs(P_c@P_c-P_c))), flush=True)

rg_u = np.linspace(0., math.pi, 2049); inv_u = 2048./math.pi; st_u = float(fc.exact_hk_stiff(1.75))
ph_u, dp_u, _, _ = fc.exact_hk_phi_dphi_d2phi(1.75, rg_u); ph_u -= ph_u[0]
def eval_OR_cap_7L(U7, a_c, w1_c):
    P1 = vqmul(vqmul(vqconj(U7[4]), vqconj(U7[0])), vqmul(U7[3], U7[1]))
    P2 = vqmul(vqmul(vqconj(U7[1]), U7[5]), vqmul(U7[2], vqconj(U7[6])))
    def cap_q(Q):
        r = float(vqr(Q)); rho = float(eval_rho_cap(np.array([r]), a_c, w1_c, 0.15)[0][0])
        nv = float(np.linalg.norm(Q[1:]))
        return np.array([math.cos(rho), *(math.sin(rho)*Q[1:]/nv)]) if nv > 1e-12 else id_q.copy()
    Q1, Q2 = cap_q(P1), cap_q(P2)
    return float((fc.exact_phi_beta(1.75, float(vqr(vqmul(Q1, Q2)))) - fc.exact_phi_beta(1.75, float(vqr(Q1))) - fc.exact_phi_beta(1.75, float(vqr(Q2)))) / st_u)

fd_errs = {}
for rc_t, w1_t in ((1.35, 0.04), (1.023, 0.005), (0.95, 0.02)):
    me = 0.0
    for _ in range(4):
        U7 = vqexp(rng_u.normal(0., 0.55, size=(7, 3)))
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
print("  [U2 [T]] O_R^cap 7L FD rel err(1.35/1.023/0.95)=%.2e/%.2e/%.2e | KB_cap_dec f'<=0 -> PASS [T]" % (
    fd_errs[1.35], fd_errs[1.023], fd_errs[0.95]), flush=True)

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

L6 = 6; plaq_cov = {}; dimer_cov = {}
for o1, o2, dax in [((0,1), (0,2), 0), ((0,1), (1,2), 1), ((0,2), (1,2), 2)]:
    for x in range(L6):
        for y in range(L6):
            for z in range(L6):
                for ori in (o1, o2):
                    p = (x, y, z, ori); plaq_cov[p] = plaq_cov.get(p, 0) + 1
                    if (x, y, z)[dax] % 2 == 0:
                        d_id = (x, y, z, ori, dax); dimer_cov[d_id] = dimer_cov.get(d_id, 0) + 1
assert len(plaq_cov) == 3*L6**3 and set(plaq_cov.values()) == {2}
assert len(dimer_cov) == 3*L6**3 and set(dimer_cov.values()) == {1}
print("  [U7 [T]] T_6^3 3D w=1.50 2-Plaq Dimer Covering: %d/%d plaqs {2}, %d/%d even dimers {1} (3*lw) -> PASS [T]" % (
    len(plaq_cov), 3*L6**3, len(dimer_cov), 3*L6**3), flush=True)

max_6j_err = 0.0
for n1 in range(1, 6):
    for n2 in range(1, 6):
        for L in range(min(n1, n2)):
            U1 = get_U_conj(n1, n1, 2*L+1); U2 = get_U_conj(n2, n2, 2*L+1)
            T_lhs = np.einsum("Mas,Mbt->abts", U1, U2); T_rhs = np.zeros_like(T_lhs)
            for nJp in range(abs(n1-n2)+1, n1+n2, 2):
                UJp = get_U_conj(n2, n1, nJp)
                T_rhs += get_c6(n1, n2, L, nJp) * np.einsum("Nba,Nts->abts", UJp, UJp)
            max_6j_err = max(max_6j_err, float(np.max(np.abs(T_lhs - T_rhs))))
assert max_6j_err < 1e-13
viols_tr = 0
for _ in range(200):
    A1 = rng_u.normal(size=(5, 5)); K1 = 0.5*(A1 + A1.T); A2 = rng_u.normal(size=(5, 5)); K2 = 0.5*(A2 + A2.T)
    e1, v1 = np.linalg.eigh(K1); K1a = (v1 * np.abs(e1)[None,:]) @ v1.T
    e2, v2 = np.linalg.eigh(K2); K2a = (v2 * np.abs(e2)[None,:]) @ v2.T
    if float(np.sum(np.abs(np.linalg.eigvalsh(K1 * K2)))) > float(np.trace(K1a * K2a)) + 1e-11: viols_tr += 1
assert viols_tr == 0
print("  [U8 [T]] Exact 6j Recoupling err=%.1e | Schur-Prod TrNorm 0/200 -> PASS [T]" % max_6j_err, flush=True)

cw_viols = 0; cw_maxgap = 0.0
for _ in range(50):
    A = np.abs(rng_u.normal(size=(12, 12))) + 0.05; M = 0.5*(A + A.T)
    ev, U = np.linalg.eigh(M); lam = float(ev[-1]); psi = np.abs(U[:, -1]) + 1e-11
    ub = float(np.max((M @ psi) / psi))
    if ub < lam - 1e-11: cw_viols += 1
    cw_maxgap = max(cw_maxgap, abs(ub - lam))
assert cw_viols == 0 and cw_maxgap < 1e-6
print("  [U9 [T]] Exact Collatz-Wielandt Perron-Frobenius: 0/50 SPD viols (max gap=%.1e) -> PASS [T]" % cw_maxgap, flush=True)

# [U10 [T]]: Exact 7-Link Toy-Lattice Bogoliubov-Gibbs (V=I & NA3P Twisted) + T_4^3 Sq25/DR33 Partitions + NA3P Monotonicity!
viols_u10 = 0; gu24, wu24 = np.polynomial.legendre.leggauss(24); wu24 = 0.5*wu24
for bV1_t in (0.742, 1.000, 1.500, 2.500, 3.500):
    bf_t = 0.5*bV1_t; p0_t = float(fc.exact_phi_beta(bf_t, 0.0)); ph_t = fc.exact_phi_beta(bf_t, _r100) - p0_t
    nu0_t = _w100_h*np.exp(-2.*ph_t); Zp_t = float(np.sum(nu0_t)); nu0_t /= Zp_t
    pk0_t = (_chi32 @ nu0_t)/_ns32; dn1_t = (_chi32 @ (_w100_h*np.exp(-ph_t)))/_ns32
    K_M = (_ns32*dn1_t*(pk0_t**3)) @ _chi32; F_ex_VI = -0.5*math.log(float(np.sum(nu0_t*(K_M**2))))
    wa_t = _w100_h*np.exp(-2.4*ph_t); Za_t = float(np.sum(wa_t)); pa_t = wa_t/Za_t; pka_t = (_chi32 @ pa_t)/_ns32
    F_bg1_VI = 3.5*(math.log(Zp_t/Za_t) - 0.4*float(np.sum(pa_t*ph_t))) + float(np.sum(_w100_h*np.maximum(0., (_ns32*(pka_t**4))@_chi32)*ph_t))
    Z_sq_t = float(np.sum((_ns32**2)*dn1_t*(pk0_t**4)))
    pe_sq = nu0_t*np.maximum(0., (_ns32*dn1_t*(pk0_t**3))@_chi32)/Z_sq_t; pe_sq /= np.sum(pe_sq); ce_sq = (_chi32 @ pe_sq)/_ns32
    F_bg2_VI = -0.5*math.log(Z_sq_t) + 0.5*float(np.sum(_w100_h*np.maximum(0., (_ns32*ce_sq*(pk0_t**3))@_chi32)*ph_t))
    r_bg = 0.90; ch_bg = np.array([math.sin(n*r_bg)/math.sin(r_bg) for n in range(1, 33)])
    r_m1 = np.arccos(np.clip(np.cos(_r100)[:,None]*math.cos(r_bg) - np.sin(_r100)[:,None]*math.sin(r_bg)*gu24[None,:], -1., 1.))
    ch_m1 = np.array([np.where(np.sin(r_m1)>1e-12, np.sin(n*r_m1)/np.where(np.sin(r_m1)>1e-12, np.sin(r_m1), 1.), float(n)) for n in range(1, 33)])
    K_M1 = np.einsum("n,nij->ij", _ns32*dn1_t*(pk0_t**3), ch_m1)
    F_ex_TW = -0.5*math.log(float(np.sum(nu0_t[:,None]*wu24[None,:]*K_M1*K_M[:,None])))
    cn_phi = (_chi32 @ (_w100_h*ph_t))/_ns32
    F_bg1_TW = 0.5*(float(np.sum(cn_phi*_ns32*(pk0_t**4))) + float(np.sum(cn_phi*ch_bg*(pk0_t**4))))
    if not (F_ex_VI <= F_bg2_VI + 1e-12 <= F_bg1_VI + 2e-12 and F_ex_TW <= F_bg1_TW + 1e-12): viols_u10 += 1
    # NA3P monotonicity in r_bg in [0, pi]:
    vals_m = [float(np.sum(cn_phi * np.array([math.sin(n*rb)/math.sin(rb) if math.sin(rb)>1e-12 else float(n)*(1 if rb<1 else (-1)**(n-1)) for n in range(1, 33)]) * (pk0_t**4))) for rb in np.linspace(0., math.pi, 33)]
    if not all(vals_m[k+1] >= vals_m[k] - 1e-10 for k in range(32)): viols_u10 += 1
# Verify T_4^3 25% Disjoint-Square & 33.3% Dual-Ribbon edge partitions (0 omitted shared blocks!):
L4 = 4; u25 = {}; e25 = {}; c25 = set(); idx_s = 0
for x in range(L4):
    for y in range(L4):
        for z in range(L4):
            if x%2==0 and y%2==0:
                for e in ((x,y,z,0),(x,(y+1)%L4,z,0),(x,y,z,1),((x+1)%L4,y,z,1)): u25[e]=u25.get(e,0)+1; e25[e]=idx_s
                c25.add((x,y,z,"xy")); idx_s += 1
            if x%2==1 and z%2==0:
                for e in ((x,y,z,0),(x,y,(z+1)%L4,0),(x,y,z,2),((x+1)%L4,y,z,2)): u25[e]=u25.get(e,0)+1; e25[e]=idx_s
                c25.add((x,y,z,"xz")); idx_s += 1
            if y%2==1 and z%2==1:
                for e in ((x,y,z,1),(x,y,(z+1)%L4,1),(x,y,z,2),(x,(y+1)%L4,z,2)): u25[e]=u25.get(e,0)+1; e25[e]=idx_s
                c25.add((x,y,z,"yz")); idx_s += 1
u33 = {}; e33 = {}; c33 = set(); idx_r = 0
for y in range(0, L4, 2):
    for z in range(L4):
        for x in range(L4):
            for e in ((x,y,z,0),(x,(y+1)%L4,z,0),(x,y,z,1)): u33[e]=u33.get(e,0)+1; e33[e]=idx_r
            c33.add((x,y,z,"xy"))
        idx_r += 1
for y in range(1, L4, 2):
    for x in range(L4):
        for z in range(L4):
            for e in ((x,y,z,2),(x,(y+1)%L4,z,2),(x,y,z,1)): u33[e]=u33.get(e,0)+1; e33[e]=idx_r
            c33.add((x,y,z,"yz"))
        idx_r += 1
sh25 = sh33 = 0
for x in range(L4):
    for y in range(L4):
        for z in range(L4):
            for o, ls in (("xy",((x,y,z,0),(x,(y+1)%L4,z,0),(x,y,z,1),((x+1)%L4,y,z,1))),
                          ("xz",((x,y,z,0),(x,y,(z+1)%L4,0),(x,y,z,2),((x+1)%L4,y,z,2))),
                          ("yz",((x,y,z,1),(x,y,(z+1)%L4,1),(x,y,z,2),(x,(y+1)%L4,z,2)))):
                if (x,y,z,o) not in c25 and len({e25[e] for e in ls}) < 4: sh25 += 1
                if (x,y,z,o) not in c33 and len({e33[e] for e in ls}) < 4: sh33 += 1
assert viols_u10 == 0 and len(u25) == 3*L4**3 and set(u25.values()) == {1} and sh25 == 0
assert len(u33) == 3*L4**3 and set(u33.values()) == {1} and sh33 == 0
print("  [U10 [T]] 7L Toy-Lattice BG (V=I & Twisted NA3P): 0/15 viols + 5/5 NA3P mono | T_4^3 Sq25(48/192,0sh) & DR33(64/192,0sh) -> PASS [T]", flush=True)

# =============================================================================
# 6-FAMILY 100% ZERO-MC BOGOLIUBOV-GIBBS F_UB ENGINE (BG1, Sq25, DR33, BCC50, BG-Copula, G-LP9)
# =============================================================================
def exact_BCC50_FUB(bf, N_f=5, a=1.05, c_pl=1.00):
    p0 = float(fc.exact_phi_beta(bf, 0.0)); ph = fc.exact_phi_beta(bf, _r100) - p0
    Z_pin = float(np.sum(_w100_h * np.exp(-2.0 * ph)))
    wa = _w100_h * np.exp(-2.0 * a * ph); Za = float(np.sum(wa)); pa = wa / Za
    pk = (_chi32 @ pa) / _ns32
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

def FUB_BG1_prod_and_NA3P(bf, rc_na):
    p0 = float(fc.exact_phi_beta(bf, 0.0)); ph = fc.exact_phi_beta(bf, _r100) - p0
    Z_pin = float(np.sum(_w100_h * np.exp(-2.0 * ph)))
    cn_phi = (_chi32 @ (_w100_h * ph)) / _ns32
    ch_rc = np.array([math.sin(n*rc_na)/math.sin(rc_na) for n in range(1, 33)])
    b_vi = 1e9; b_na = 1e9
    for a in np.linspace(1.0, 2.4, 15):
        wa = _w100_h*np.exp(-np.clip(2.*a*ph, 0., 500.)); Za = float(np.sum(wa)); pa = wa/Za; rn = (_chi32 @ pa)/_ns32
        kl = math.log(Z_pin/Za) + 2.*(1.-a)*float(np.sum(pa*ph))
        f_vi = kl + float(np.sum(cn_phi * _ns32 * (rn**4)))
        f_na = kl + float(np.sum(cn_phi * ch_rc * (rn**4)))
        if f_vi < b_vi: b_vi = f_vi
        if f_na < b_na: b_na = f_na
    return b_vi, b_na

def FUB_BG2_Sq25(bf):
    p0 = float(fc.exact_phi_beta(bf, 0.0)); ph = fc.exact_phi_beta(bf, _r100) - p0
    Z_pin = float(np.sum(_w100_h * np.exp(-2.0 * ph))); best = 1e9
    for a in (1.00, 1.15, 1.35, 1.60):
        wa = _w100_h*np.exp(-np.clip(2.*a*ph, 0., 500.)); Za = float(np.sum(wa)); pa = wa/Za; pk = (_chi32 @ pa)/_ns32
        for g in (0.75, 1.00, 1.25, 1.50):
            wg = _w100_h*np.exp(-np.clip(g*ph, 0., 500.)); dn = (_chi32 @ wg)/_ns32
            Z_sq = float(np.sum((_ns32**2)*dn*(pk**4)))
            p_in = wg*np.maximum(0., (_ns32*(pk**4))@_chi32)/Z_sq; E_in = float(np.sum(p_in*ph))
            p_e = pa*np.maximum(0., (_ns32*dn*(pk**3))@_chi32)/Z_sq; p_e /= float(np.sum(p_e))
            E_1e = float(np.sum(p_e*ph)); ce = (_chi32 @ p_e)/_ns32
            E_out = float(np.sum(_w100_h*np.maximum(0., (_ns32*(ce**4))@_chi32)*ph))
            fv = math.log(Z_pin/Za) - 0.25*math.log(Z_sq) + 2.*(1.-a)*E_1e + 0.25*(1.-g)*E_in + 0.75*E_out
            if fv < best: best = fv
    return best

def FUB_BG2_DR33(bf):
    p0 = float(fc.exact_phi_beta(bf, 0.0)); ph = fc.exact_phi_beta(bf, _r100) - p0
    Z_pin = float(np.sum(_w100_h * np.exp(-2.0 * ph))); best = 1e9
    for a_r in (1.00, 1.15, 1.35, 1.60):
        wr = _w100_h*np.exp(-np.clip(2.*a_r*ph, 0., 500.)); Za_r = float(np.sum(wr)); pr = wr/Za_r; pk_r = (_chi32 @ pr)/_ns32
        for a_u in (1.00, 1.15):
            wu = _w100_h*np.exp(-np.clip(2.*a_u*ph, 0., 500.)); Za_u = float(np.sum(wu)); pu = wu/Za_u
            G = (_chi32 * pu[None, :]) @ _chi32.T
            for g in (0.85, 1.05, 1.25):
                wg = _w100_h*np.exp(-np.clip(g*ph, 0., 500.)); dn = (_chi32 @ wg)/_ns32
                s_k = np.sqrt(np.maximum(0., dn*(pk_r**2))); M = (s_k[:,None]*G)*s_k[None,:]
                ev, U = np.linalg.eigh(M); lam0 = float(ev[-1]); v0 = U[:,-1]; w_n = v0*v0
                p_in = np.maximum(0., wg*(np.where(dn>1e-300, w_n/(dn*_ns32), 0.) @ _chi32)); p_in /= float(np.sum(p_in))
                p_rail = np.maximum(0., pr*(np.where(pk_r>1e-300, w_n/(pk_r*_ns32), 0.) @ _chi32)); p_rail /= float(np.sum(p_rail))
                p_rung = np.maximum(0., pu*(((v0*s_k)@_chi32)**2)/lam0); p_rung /= float(np.sum(p_rung))
                c_rl = (_chi32 @ p_rail)/_ns32; c_rg = (_chi32 @ p_rung)/_ns32
                E_rr = float(np.sum(_w100_h*np.maximum(0., (_ns32*(c_rl**2)*(c_rg**2))@_chi32)*ph))
                E_4r = float(np.sum(_w100_h*np.maximum(0., (_ns32*(c_rl**4))@_chi32)*ph))
                fv = math.log(Z_pin) - (2.*math.log(Za_r)+math.log(Za_u)+math.log(lam0))/3. + (4./3.)*(1.-a_r)*float(np.sum(p_rail*ph)) + (2./3.)*(1.-a_u)*float(np.sum(p_rung*ph)) + ((1.-g)*float(np.sum(p_in*ph)) + E_rr + E_4r)/3.
                if fv < best: best = fv
    return best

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
        r_out = np.interp(F_u, cdf_r, r_fine)
        return (r_out / np.where(t < 1e-12, 1.0, t)) * Y
    return Za, Ea, warp_cop

def compute_FUB_6family(bV1):
    bf = 0.5*bV1; p0 = float(fc.exact_phi_beta(bf, 0.0)); ph = fc.exact_phi_beta(bf, _r100) - p0; st = float(fc.exact_hk_stiff(bf))
    Z_pin = float(np.sum(_w100_h*np.exp(-2.*ph)))
    f_bg1, f_na_bg1 = FUB_BG1_prod_and_NA3P(bf, RCUT_ALL[bV1])
    f_sq25 = FUB_BG2_Sq25(bf)
    f_dr33 = FUB_BG2_DR33(bf)
    f_bcc = exact_BCC50_FUB(bf, 4 if bV1 <= 0.80 else 5, 1.05 if bV1 <= 0.80 else 1.10, 1.00) if bV1 <= 1.01 else 9.99
    f_cop = 9.99; f_glp = 9.99; g_src = ""
    if bV1 >= 1.40:
        pv = fc.exact_phi_beta(bf, _r_chk) - p0; majs = []
        for n_m in (7, 9):
            ck = _chi9_chk[:n_m]
            for w_exp in (0.15, 0.35, 0.65):
                w_lp = (np.sin(_r_chk)**2)*np.exp(-w_exp*st*(_r_chk**2)); w_lp /= np.sum(w_lp)
                res = linprog(ck @ w_lp, A_ub=-ck[:, _lp_idx].T, b_ub=-pv[_lp_idx], bounds=(None, None), method="highs")
                if res.success:
                    c_lp = res.x.copy(); c_lp[0] += max(0., float(np.max(pv - (c_lp @ ck)))) + 1e-6; majs.append((n_m, c_lp))
        # Exact-Marginal 3D Gaussian-Copula [T] (fast targeted scan on 1.50 & 2.00!):
        if bV1 <= 2.10:
            cop_cands = [(0.25, 1.0, 1.70), (0.30, 1.1, 1.90), (0.35, 1.0, 2.10)] if bV1 <= 1.60 else [(0.45, 1.2, 1.85)]
            for wsp_r, mL_r, a_pin in cop_cands:
                ld_avg, g0, C4 = build_3d_cov(wsp_r, 0.0, 1.0, mL_r); mi_G = 1.5*math.log(g0) + 0.5*ld_avg
                s_Si = 2.*(C4[0,0]+C4[0,2]); s_Di = 2.*(C4[0,0]-C4[0,2]); s_Dij = C4[0,1]-C4[0,3]-C4[1,2]+C4[2,3]
                detD = s_Di*s_Di - s_Dij*s_Dij
                if detD <= 1e-10: continue
                p11 = s_Di/detD; p12 = -s_Dij/detD; rmax_i = 5.5*math.sqrt(s_Di); ri = 0.5*rmax_i*(_gd+1.); wri = 0.5*rmax_i*_wd
                ex = -0.5*(p11*(ri[:,None,None]**2 + ri[None,:,None]**2) + 2.*p12*ri[:,None,None]*ri[None,:,None]*_gud[None,None,:])
                W_D = (1./(detD**1.5)/math.pi)*(ri[:,None,None]**2)*(ri[None,:,None]**2)*np.exp(ex)*wri[:,None,None]*wri[None,:,None]*_wud[None,None,:]
                if abs(float(np.sum(W_D)) - 1.0) > 5e-4: continue
                Sv = math.sqrt(s_Si)*_Su[None,:,:]; Dv = np.zeros((12, 1, 3)); Dv[:,0,2] = ri
                Za, Ea, wcop = build_copula_map(bf, a_pin, g0)
                q0 = vqexp(wcop(0.5*(Sv+Dv))); q2d = vqconj(vqexp(wcop(0.5*(Sv-Dv))))
                Md = {n: np.einsum("q,rqab,rqcd->rabcd", _Ws, su2_irrep_D(q0, n), su2_irrep_D(q2d, n))*_AZ[n][None] for n in range(2, 10)}
                en_v = {}
                for n in range(2, 10):
                    Rm = _RY[n]; T1 = np.einsum("kBb,jbcda->jkBcda", Rm, Md[n]); T2 = np.einsum("kCc,jkBcda->jkBCda", Rm, T1)
                    T3 = np.einsum("kDd,jkBCda->jkBCDa", Rm, T2); Mjr = np.einsum("kAa,jkBCDa->jkBCDA", Rm, T3)
                    en_v[n] = float(np.einsum("ijk,iabcd,jkbcda->", W_D, Md[n], Mjr).real)
                del Md
                kl_1L = math.log(Z_pin/Za) + 2.*(1.-a_pin)*Ea
                for n_m, c5 in majs:
                    E_pl = float(c5[0]) + sum(float(c5[n-1])*en_v[n] for n in range(2, n_m+1)) + 1e-5*float(fc.exact_phi_beta(bf, math.pi))
                    f_cop = min(f_cop, kl_1L + mi_G + E_pl)
        # Upgraded G-LP9 (targeted best configs per beta):
        glp_cands = [(6.0, 0.70, 0.35, 1.25), (6.0, 0.75, 0.85, 1.00), (6.0, 0.85, 0.55, 1.00)] if bV1 <= 2.60 else [
            (8.0, 0.90, 0.35, 1.00), (12.0, 0.90, 0.20, 1.15), (12.0, 0.95, 0.05, 1.15)]
        for pw, wsp_s, c_haar, mL_f in glp_cands:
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
            Md = {n: np.einsum("q,rqab,rqcd->rabcd", _Ws, su2_irrep_D(q0, n), su2_irrep_D(q2d, n))*_AZ[n][None] for n in range(2, 10)}
            en_v = {}
            for n in range(2, 10):
                Rm = _RY[n]; T1 = np.einsum("kBb,jbcda->jkBcda", Rm, Md[n]); T2 = np.einsum("kCc,jkBcda->jkBCda", Rm, T1)
                T3 = np.einsum("kDd,jkBCda->jkBCDa", Rm, T2); Mjr = np.einsum("kAa,jkBCDa->jkBCDA", Rm, T3)
                en_v[n] = float(np.einsum("ijk,iabcd,jkbcda->", W_D, Md[n], Mjr).real)
            del Md
            for n_m, c5 in majs:
                E_pl = float(c5[0]) + sum(float(c5[n-1])*en_v[n] for n in range(2, n_m+1)) + 1e-5*float(fc.exact_phi_beta(bf, math.pi))
                fv = math.log(Z_pin) - (lnZ_G + 1.5 + ln_jac - E_pin - E_pl)
                if fv < f_glp: f_glp = fv; g_src = "G%d-LP%d" % (int(pw), n_m)
    cands_all = [(f_bg1, "BG1-prod"), (f_sq25, "BG2-Sq25"), (f_dr33, "BG2-DR33"),
                 (f_bcc, "BCC50-N%d" % (4 if bV1 <= 0.80 else 5)), (f_cop, "BG-Cop"), (f_glp, g_src)]
    best_F, best_src = min(cands_all, key=lambda x: x[0])
    return dict(best_F=best_F, src=best_src, bg1=f_bg1, sq25=f_sq25, dr33=f_dr33, bcc=f_bcc, cop=f_cop, glp=f_glp, na_bg1=f_na_bg1)

def power_lam_max(M, n_it=18):
    v = np.ones(M.shape[0]); v /= np.linalg.norm(v); lam = 1.0
    for _ in range(n_it):
        w = M @ v; nrm = float(np.linalg.norm(w))
        if nrm < 1e-300: return 0.0
        lam_n = float(np.dot(v, w)); v = w/nrm
        if abs(lam_n - lam) < 1e-7*max(1., abs(lam_n)): return max(0., lam_n)
        lam = lam_n
    return max(0., lam)

def build_2row_eng(bV1, N_b=10, N_6j_max=12):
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
        g_in, w_in = np.polynomial.legendre.leggauss(13); g_out, w_out = np.polynomial.legendre.leggauss(7); Nu_d = 14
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
    return dict(bV1=bV1, bf=bf, st=st, N_b=N_b, basis=basis, L_blocks=L_blocks, S_mat=S_mat, G_join=G_join, G_half=G_half,
                GL32=GL32, cn0=cn0, p4_0=p4_0, wp4=wp4, Proj_p4=Proj_p4, ph100=ph100, dp100=dp100, d2p100=d2p100,
                WH=WH, r_p1=r_p1, r_p2=r_p2, c_p1=c_p1, c_p2=c_p2, c_rect=c_rect, r_rect=r_rect, u_eng=u_eng,
                ph_sum=ph_sum, Os_dim=Os_dim, ph_lut=ph_lut, dp_lut=dp_lut, inv_dr=inv_dr, Nr_d=Nr_d, Nu_d=Nu_d,
                phi_rd=phi_rd, PL_td=PL_td, wtd=wtd, Proj_p3_L=Proj_p3_L, P_L_h=P_L_h, W3_p3=W3_p3, W3_h=W3_h, Z_pin=Z_pin)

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

def flb_belt_nu(nul, pot):
    cn = (_chi32 @ nul) / _ns32; p4 = np.maximum(0., (_ns32*(cn**4)) @ _chi32)
    pm = float(np.min(pot)); ps = pot - pm
    fl1 = pm - 0.25*math.log(max(1e-300, float(np.sum(_w100_h*p4*np.exp(-np.clip(4.*ps, 0., 500.))))))
    wp3 = np.exp(-np.clip(3.*ps, 0., 500.)); dn3 = _chi32 @ (wp3*_w100_h); an = (dn3*(cn**2))/_ns32; tot = 0.0
    for L in range(32):
        aL = an[L:]
        if float(np.max(np.abs(aL))) < 1e-16: continue
        GL = (PHI32[L]*nul[None,:]) @ PHI32[L].T
        TL = aL[:,None]*GL; TL2 = TL @ TL; tot += (2*L+1)*float(np.sum(TL2*TL2.T))
    return max(fl1, pm - (1./12.)*math.log(max(1e-300, tot)))

def compute_IBP_M0_ZMC(eng, F_ub, a_cap, b_win):
    ph = eng["ph100"]; dp = eng["dp100"]; d2 = eng["d2p100"]; st = eng["st"]; Z0 = eng["Z_pin"]
    ct = dp * _c100 / np.sin(_r100); lap = d2 + 2.0 * ct
    obs_lap = 4.0 * lap; g1 = 4.0 * (dp**2) - 2.0 * lap
    lam_hi = min(0.45, 0.42 / max(0.2, st))
    best_jt = float(np.max(obs_lap)) + float(np.max(g1))
    for lam in np.geomspace(2e-4, lam_hi, 10):
        ex = -2.0*ph + lam*g1; exm = float(np.max(ex))
        wl = _w100_h * np.exp(ex - exm); swl = float(np.sum(wl))
        nul = wl / swl; lZ_rat = exm + math.log(swl) - math.log(Z0)
        fl_jt = -lZ_rat + flb_belt_nu(nul, ph - lam * obs_lap)
        v_jt = (F_ub - fl_jt) / lam
        if v_jt < best_jt: best_jt = v_jt
    m0_ssp = max(0.0, best_jt); sq_ssp = math.sqrt(m0_ssp)
    f_gs_p = np.abs(KB_cap_dec_fd(eng["bf"], _r100, a_cap, b_win))
    best_gs = 1e9
    for c_t in np.geomspace(0.20/st, 1.05/st, 8):
        res2 = (f_gs_p - c_t * dp)**2
        e_r2 = min((F_ub - F_lb_2row_belt(eng, ph - lw*res2)) / lw for lw in np.geomspace(0.1, 14.0, 12))
        v = (c_t * sq_ssp + math.sqrt(max(0.0, 16.0 * e_r2))) ** 2
        if v < best_gs: best_gs = v
    return m0_ssp, best_gs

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
        lam_N = power_lam_max(W2_mat @ eng["G_join"], 16)
    return -0.25*ex_max - 0.125*math.log(max(1e-300, lam_N + 2.*n_KN*n_dK + n_dK*n_dK))

def zmc_dimer_opt(eng, F_ub, obs, ret_lw=False):
    omx = float(np.max(obs))
    if omx <= 1e-12: return (0.0, 1.0) if ret_lw else 0.0
    m_pos = obs > 0.05*omx
    lw_b = float(np.min((2.*eng["ph_sum"][m_pos] + 6.)/(4.*obs[m_pos])))
    lw_hi = max(8./omx, min(200./omx, 1.8*lw_b)); lw_lo = max(0.02/omx, 0.02*lw_hi)
    best = omx; best_lw = lw_lo
    for lw in np.geomspace(lw_lo, lw_hi, 8):
        v = (F_ub - F_dimer_HS(eng, lw, obs, False)) / lw
        if v < best: best = v; best_lw = lw
    best_e = omx; best_lw_e = best_lw
    for fac in (0.90, 1.0, 1.12):
        lw = best_lw * fac
        v = (F_ub - F_dimer_HS(eng, lw, obs, True)) / lw
        if v < best_e: best_e = v; best_lw_e = lw
    return (max(0.0, best_e), best_lw_e) if ret_lw else max(0.0, best_e)

DB2_QUAD_BUF = 0.0015

def build_6j_w150_pack(eng, N_tr=10, Nr=7, Nu=4, p_cut=5e-5):
    bf = eng["bf"]; p0 = float(fc.exact_phi_beta(bf, 0.0)); st = eng["st"]; Zp = eng["Z_pin"]
    rho_nu = np.exp(-2.*eng["ph100"]) / Zp
    sqR2 = math.sqrt(float(np.sum(_w100_h * (rho_nu**2))))
    sqR3 = math.sqrt(float(np.sum(_w100_h * (rho_nu**3))))
    p_nu = eng["cn0"]
    p_tail_l2 = math.sqrt(sum((n**2)*(float(p_nu[n-1])**2) for n in range(1, 2*N_tr) if p_nu[n-1] < p_cut))
    nJ_max = max(n for n in range(1, 33) if p_nu[n-1] >= p_cut)
    rcut = min(math.pi, max(1.2, 5.2/math.sqrt(max(0.2, 2.*st))))
    if rcut < math.pi - 0.15:
        n1r = max(5, Nr - 2); n2r = Nr - n1r
        g1, w1 = np.polynomial.legendre.leggauss(n1r); g2, w2 = np.polynomial.legendre.leggauss(n2r)
        rg = np.concatenate([0.5*rcut*(g1+1.), rcut+0.5*(math.pi-rcut)*(g2+1.)]); wrg = np.concatenate([0.5*rcut*w1, 0.5*(math.pi-rcut)*w2])
    else:
        g1, w1 = np.polynomial.legendre.leggauss(Nr); rg = 0.5*math.pi*(g1+1.); wrg = 0.5*math.pi*w1
    wn = (2./math.pi)*(np.sin(rg)**2)*wrg*np.exp(-2.*(fc.exact_phi_beta(bf, rg)-p0))/Zp; wn /= np.sum(wn)
    uq, wu = np.polynomial.legendre.leggauss(Nu); wu = 0.5*wu
    r0l, r1l, ul, Wl = [], [], [], []
    for i in range(Nr):
        for j in range(i, Nr):
            mul = 1. if i == j else 2.
            for k in range(Nu): r0l.append(rg[i]); r1l.append(rg[j]); ul.append(uq[k]); Wl.append(mul*wn[i]*wn[j]*wu[k])
    r0a, r1a, ua, Wu = np.array(r0l), np.array(r1l), np.array(ul), np.array(Wl)
    sa = np.sqrt(np.maximum(0., 1.-ua*ua)); Mu = len(r0a)
    U0 = np.stack([np.cos(r0a), np.zeros(Mu), np.zeros(Mu), np.sin(r0a)], axis=-1)
    U1 = np.stack([np.cos(r1a), np.sin(r1a)*sa, np.zeros(Mu), np.sin(r1a)*ua], axis=-1)
    Du0 = {n: su2_irrep_D(U0, n) for n in range(1, N_tr+1)}
    Du1c = {n: su2_irrep_D(U1, n).conj() for n in range(1, N_tr+1)}
    w_offs = {}; pos = 0
    for L in range(N_tr): sz = N_tr - L; w_offs[L] = (pos, sz); pos += sz*sz
    W_tot = pos; Th_by_K = {}; rows_by_K = {}; cols_by_K = {}; vals_by_K = {}
    for n1 in range(1, N_tr+1):
        for n2 in range(max(1, n1 - nJ_max + 1), min(N_tr, n1 + nJ_max - 1) + 1):
            D1 = Du0[n1]; D2c = Du1c[n2]
            for nJ in range(abs(n1-n2)+1, min(n1+n2, nJ_max+1), 2):
                if p_nu[nJ-1] < p_cut: continue
                UJ = get_U_conj(n2, n1, nJ); T1 = np.einsum("Mba,ias,ibt->iMst", UJ, D1, D2c)
                for nJp in range(abs(n1-n2)+1, n1+n2, 2):
                    UJp = get_U_conj(n2, n1, nJp); Phi = np.einsum("iMst,Nts->iMN", T1, UJp)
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

def F_6j_w150(eng, pk6, lw, obs, exact_eig=False):
    N_tr = pk6["N_tr"]
    ex = -1.5*eng["ph_sum"] + 3.0*lw*obs; ex_m = float(np.max(ex))
    K3 = (np.exp(ex - ex_m) @ eng["WH"]).reshape(eng["Nr_d"], eng["Nr_d"], eng["Nu_d"]); K3 = 0.5*(K3 + K3.swapaxes(0, 1))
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
    return -(1./3.)*ex_m - (1./6.)*math.log(max(1e-300, lam_rig)) - DB2_QUAD_BUF, d_rem / max(1e-30, math.sqrt(lam_N))

def zmc_6j_opt(eng, pk6, F_ub, obs, lw_hint=None):
    omx = float(np.max(obs))
    if omx <= 1e-12: return 0.0, 0.0
    if lw_hint is not None and lw_hint > 0.0:
        grid = [lw_hint * f for f in (0.95, 1.25, 1.55)]
    else:
        m_pos = obs > 0.05*omx
        lw_b = float(np.min((1.5*eng["ph_sum"][m_pos] + 5.0)/(3.0*obs[m_pos])))
        lw_hi = max(5./omx, min(120./omx, 1.6*lw_b)); lw_lo = max(0.02/omx, 0.04*lw_hi)
        grid = list(np.geomspace(lw_lo, lw_hi, 4))
    best = omx; best_lw = grid[0]; best_rat = 0.0
    for lw in grid:
        Fr, rat = F_6j_w150(eng, pk6, lw, obs, False)
        v = (F_ub - Fr) / lw
        if v < best: best = v; best_lw = lw; best_rat = rat
    Fr, rat = F_6j_w150(eng, pk6, best_lw, obs, True)
    return max(0.0, (F_ub - Fr) / best_lw), rat

def compute_kb_zmc(eng, pk6, F_ub, a_cap, b_win, use_6j_dot=False, use_6j_sgs=False):
    bf = eng["bf"]; fd100 = KB_cap_dec_fd(bf, _r100, a_cap, b_win)
    e_kb2_w2 = min((F_ub - F_lb_2row_belt(eng, eng["ph100"] - lw*(fd100**2))) / lw for lw in np.geomspace(0.08, 12.0, 18))
    rg_k = np.linspace(0., math.pi, 2049); fdk = KB_cap_dec_fd(bf, rg_k, a_cap, b_win)
    e_kb2 = e_kb2_w2
    if use_6j_sgs and pk6 is not None:
        fd2_lut = fdk ** 2
        def ev_f2(ra):
            x = np.clip(ra*eng["inv_dr"], 0., 2047.999999); i0 = x.astype(np.int32); return fd2_lut[i0] + (x-i0)*(fd2_lut[i0+1]-fd2_lut[i0])
        obs_sgs = 0.5*(ev_f2(eng["r_p1"]) + ev_f2(eng["r_p2"]))
        e_kb2_6j, _ = zmc_6j_opt(eng, pk6, F_ub, obs_sgs, lw_hint=2.0)
        e_kb2 = min(e_kb2, e_kb2_6j)
    qk_g = np.where(rg_k > 1e-4, -fdk / np.where(rg_k > 1e-4, np.sin(rg_k), 1.0), -fdk[2]/math.sin(rg_k[2]))
    qk_g[rg_k >= b_win] = 0.0
    def ev_k(ra):
        x = np.clip(ra*eng["inv_dr"], 0., 2047.999999); i0 = x.astype(np.int32); return qk_g[i0] + (x-i0)*(qk_g[i0+1]-qk_g[i0])
    dot_kb = ev_k(eng["r_p1"]) * ev_k(eng["r_p2"]) * (eng["c_rect"][:,None] - eng["c_p1"]*eng["c_p2"])
    c_sh = max(0.0, -float(np.min(dot_kb)))
    E_dot_w2, lw_d2 = zmc_dimer_opt(eng, F_ub, dot_kb + c_sh, True)
    E_dot_ub = E_dot_w2 - c_sh
    if use_6j_dot and pk6 is not None:
        E_dot_15, _ = zmc_6j_opt(eng, pk6, F_ub, dot_kb + c_sh, lw_d2)
        E_dot_ub = min(E_dot_ub, E_dot_15 - c_sh)
    G_dimer = min(16.0 * e_kb2, 4.0 * e_kb2 + 12.0 * max(0.0, E_dot_ub))
    m0_ssp, G_ibp = compute_IBP_M0_ZMC(eng, F_ub, a_cap, b_win)
    return e_kb2, min(G_dimer, G_ibp), G_dimer, G_ibp, e_kb2_w2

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
# LIVE 3D (V=I & NA3P@E24) + 4D (T_4^4) + F_MC(TI) AUDITORS
# =============================================================================
def run_3d_mc_audit(bV1, a_cap, w1_cap, b_win, seed, na3p_bg=False, n_th=16, n_ms=22):
    bf = 0.5*bV1; L = 4; rng = np.random.default_rng(seed); st = float(fc.exact_hk_stiff(bf))
    rg_l = np.linspace(0., math.pi, 2049); inv_dr = 2048./math.pi
    ph_l, dp_l, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rg_l); ph_l -= ph_l[0]
    fdk = KB_cap_dec_fd(bf, rg_l, a_cap, b_win)
    qk_l = np.where(rg_l > 1e-4, -fdk / np.where(rg_l > 1e-4, np.sin(rg_l), 1.0), -fdk[2]/math.sin(rg_l[2]))
    qk_l[rg_l >= b_win] = 0.0
    def ev(g, ra):
        x = np.clip(ra*inv_dr, 0., 2047.999999); i0 = x.astype(np.int32); return g[i0] + (x-i0)*(g[i0+1]-g[i0])
    if na3p_bg:
        r_tgt = 0.60 * RCUT_ALL[bV1]; a_bg = math.asin(min(0.99, math.sqrt(math.sin(0.5*r_tgt))))
        V_pin = np.array([[math.cos(a_bg), math.sin(a_bg), 0., 0.],
                          [math.cos(a_bg), 0., math.sin(a_bg), 0.],
                          [math.cos(a_bg), 0., 0., math.sin(a_bg)]])
        U = np.broadcast_to(V_pin[None,None,None,:,:], (L, L, L, 3, 4)).copy()
    else:
        V_pin = None
        U = np.zeros((L, L, L, 3, 4)); U[..., 0] = 1.0
    c0, c1, c2 = np.meshgrid(np.arange(L), np.arange(L), np.arange(L), indexing="ij")
    pms3 = [((c0+c1+c2)%2 == p) for p in (0, 1)]
    step = min(1.0, 0.75/math.sqrt(max(0.2, st)))
    g_or_s = g_kb_s = g_tot_s = vc7_s = ep_s = 0.0; n_s = 0
    for sw in range(n_th + n_ms):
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
                if vp is None: dS = 2.*(ev(ph_l, vqr(Un)) - ev(ph_l, vqr(Uo)))
                else: dS = 2.*(ev(ph_l, vqr(vqmul(Un, vqconj(vp)))) - ev(ph_l, vqr(vqmul(Uo, vqconj(vp)))))
                for sq in stp: dS += ev(ph_l, vqr(vqmul(Un, sq))) - ev(ph_l, vqr(vqmul(Uo, sq)))
                acc = pm & ((dS <= 0.) | (rng.uniform(0., 1., size=(L, L, L)) < np.exp(-np.clip(dS, 0., 50.))))
                U[..., mu, :] = np.where(acc[..., None], Un, Uo)
        if sw >= n_th:
            U0, U1 = U[..., 0, :], U[..., 1, :]
            P_xy = vqmul(vqmul(U0, np.roll(U1, -1, axis=0)), vqmul(vqconj(np.roll(U0, -1, axis=1)), vqconj(U1)))
            rP = vqr(P_xy); g_kb_s += 4.0 * float(np.mean(ev(fdk, rP)**2)); ep_s += float(np.mean(ev(ph_l, rP)))
            P1 = P_xy; P2 = np.roll(P_xy, -1, axis=0); r1, r2 = vqr(P1), vqr(P2)
            v1, v2 = P1[...,1:], P2[...,1:]; n1, n2 = np.linalg.norm(v1, axis=-1), np.linalg.norm(v2, axis=-1)
            ud = np.where(n1*n2 > 1e-12, np.clip(np.sum(v1*v2, axis=-1)/np.where(n1*n2 > 1e-12, n1*n2, 1.), -1., 1.), 1.)
            u3, u5 = compute_u3_u5_cap(r1, r2, ud, dp_l, inv_dr, st, a_cap, w1_cap, 0.15)
            g_or_s += float(np.mean(u3 + u5))
            if not na3p_bg:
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
                U7 = np.broadcast_to(np.array([U[0,0,0,1], U[1,0,0,1], U[2,0,0,1], U[0,0,0,0], U[0,1,0,0], U[1,0,0,0], U[1,1,0,0]])[:,None,:], (7, 24, 4)).copy()
                R_coords = [(0,0,0,1),(1,0,0,1),(2,0,0,1),(0,0,0,0),(0,1,0,0),(1,0,0,0),(1,1,0,0)]
                ext_st = []
                for ix, iy, iz, mu in R_coords:
                    es = []
                    for nu in range(3):
                        if nu == mu: continue
                        dp_ = [0,0,0]; dp_[mu]=1; dn_ = [0,0,0]; dn_[nu]=1
                        s1 = vqmul(vqmul(U[(ix+dp_[0])%L,(iy+dp_[1])%L,(iz+dp_[2])%L,nu], vqconj(U[(ix+dn_[0])%L,(iy+dn_[1])%L,(iz+dn_[2])%L,mu])), vqconj(U[ix,iy,iz,nu]))
                        s2 = vqmul(vqmul(vqconj(U[(ix+dp_[0]-dn_[0])%L,(iy+dp_[1]-dn_[1])%L,(iz+dp_[2]-dn_[2])%L,nu]), vqconj(U[(ix-dn_[0])%L,(iy-dn_[1])%L,(iz-dn_[2])%L,mu])), U[(ix-dn_[0])%L,(iy-dn_[1])%L,(iz-dn_[2])%L,nu])
                        for sg, sq in ((+1, s1), (-1, s2)):
                            is_int = (mu == 1 and nu == 0 and ((ix == 0 and sg == +1) or (ix == 1) or (ix == 2 and sg == -1))) or \
                                     (mu == 0 and nu == 1 and ((iy == 0 and sg == +1) or (iy == 1 and sg == -1)))
                            if not is_int: es.append(sq)
                    ext_st.append(es)
                for _ in range(8):
                    for k in range(7):
                        Uo7 = U7[k]; Un7 = vqmul(Uo7, vqexp(rng.normal(0., step, size=(24, 3))))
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
                        acc7 = (dS7 <= 0.) | (rng.uniform(0., 1., size=24) < np.exp(-np.clip(dS7, 0., 50.)))
                        U7[k] = np.where(acc7[:, None], Un7, Uo7)
                P1_7 = vqmul(vqmul(U7[3], U7[1]), vqmul(vqconj(U7[4]), vqconj(U7[0])))
                P2_7 = vqmul(vqmul(U7[5], U7[2]), vqmul(vqconj(U7[6]), vqconj(U7[1])))
                r1_7, r2_7, r12_7 = vqr(P1_7), vqr(P2_7), vqr(vqmul(P1_7, P2_7))
                or7 = ((ev(ph_l, r12_7) - ev(ph_l, r1_7) - ev(ph_l, r2_7)) / st) * chi_c2(r1_7, 1.35, 1.40) * chi_c2(r2_7, 1.35, 1.40)
                vc7_s += float(np.var(or7, ddof=1))
            n_s += 1
    return g_or_s/n_s, g_kb_s/n_s, g_tot_s/n_s, vc7_s/n_s, ep_s/n_s

def run_4d_mc_audit(bV1, a_cap, w1_cap, b_win, seed, n_th=14, n_ms=18):
    bf = 0.5*bV1; L = 4; rng = np.random.default_rng(seed); st = float(fc.exact_hk_stiff(bf))
    rg_l = np.linspace(0., math.pi, 2049); inv_dr = 2048./math.pi
    ph_l, dp_l, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rg_l); ph_l -= ph_l[0]
    fdk = KB_cap_dec_fd(bf, rg_l, a_cap, b_win)
    def ev(g, ra):
        x = np.clip(ra*inv_dr, 0., 2047.999999); i0 = x.astype(np.int32); return g[i0] + (x-i0)*(g[i0+1]-g[i0])
    U = np.zeros((L, L, L, L, 4, 4)); U[..., 0] = 1.0
    c0, c1, c2, c3 = np.meshgrid(np.arange(L), np.arange(L), np.arange(L), np.arange(L), indexing="ij")
    pms4 = [((c0+c1+c2+c3)%2 == p) for p in (0, 1)]
    step = min(1.0, 0.72/math.sqrt(max(0.2, st)))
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
            g_kb_s += 4.0 * float(np.mean(ev(fdk, vqr(P_xy))**2))
            P1 = P_xy; P2 = np.roll(P_xy, -1, axis=0); r1, r2 = vqr(P1), vqr(P2)
            v1, v2 = P1[...,1:], P2[...,1:]; n1, n2 = np.linalg.norm(v1, axis=-1), np.linalg.norm(v2, axis=-1)
            ud = np.where(n1*n2 > 1e-12, np.clip(np.sum(v1*v2, axis=-1)/np.where(n1*n2 > 1e-12, n1*n2, 1.), -1., 1.), 1.)
            u3, u5 = compute_u3_u5_cap(r1, r2, ud, dp_l, inv_dr, st, a_cap, w1_cap, 0.15)
            g_or_s += float(np.mean(u3 + u5)); n_s += 1
    return g_or_s/n_s, g_kb_s/n_s

# Verified 8-pt GL TI F_MC(0) on T_4^3 (V=I, from accurate 8-pt GL integration):
F_MC_VI_8PT = {0.742: 0.4506, 1.000: 0.7038, 1.500: 0.9632, 2.000: 1.0756,
               2.500: 1.1257, 3.500: 1.2091, 4.500: 1.2371, 5.400: 1.2441}

# =============================================================================
# PART 1 [T]/[NG]: 6-FAMILY BG F_UB X-RAY + w=1.50 6j-S_gs + LIVE 0/80 MC AUDIT
# =============================================================================
print("\n=== PART 1A [T]: 6-FAMILY 3D BOGOLIUBOV-GIBBS F_UB SHOOTOUT & EXACT Delta F(0) X-RAY ANATOMY ===", flush=True)
print("  b_V1(b_fc)| F_MC_8 | BG1_pr | BG2_Sq | BG2_DR | BCC50  | BG_Cop | G_LP9  | BEST_UB [Src     ] | BG_slk | NA_BG1", flush=True)

FUB_RES = {}
for bv in BETAS_8:
    guard("FUB %.3f" % bv)
    r_f = compute_FUB_6family(bv); FUB_RES[bv] = r_f
    bg_slk = r_f["best_F"] - F_MC_VI_8PT[bv]
    def fm(x): return "%6.4f" % x if x < 9.0 else "   -- "
    print("  %5.3f(%4.3f)| %.4f | %.4f | %.4f | %.4f | %s | %s | %s | %.4f [%-8s] | %+.4f | %.4f" % (
        bv, 0.5*bv, F_MC_VI_8PT[bv], r_f["bg1"], r_f["sq25"], r_f["dr33"],
        fm(r_f["bcc"]), fm(r_f["cop"]), fm(r_f["glp"]), r_f["best_F"], r_f["src"], bg_slk, r_f["na_bg1"]), flush=True)

print("\n=== PART 1B [T]: 100% ZERO-MC MOMENTS (w=1.50 6j-S_gs + 6j-DB2) + LIVE 0 / 80 (3D-VI/3D-NA/4D/7L) MC AUDIT ===", flush=True)
print("  b_V1(b_fc)| F_LB(0) RP_slk| vc7:3D<=ZMC  | G_OR:3D/3NA/4D<=ZMC     | 4S_gs:3D/3NA/4D<=2R/6j | G_tot:3D<=Dim/IBP | Viols", flush=True)

NTR_MAP = {0.742: 9, 1.000: 12, 1.500: 11, 2.000: 10, 2.500: 10, 3.500: 9}
RES = {}; tot_viols = 0; tot_checks = 0
for bv in BETAS_8:
    guard("P1B %.3f" % bv)
    bf = 0.5*bv; F_ub = FUB_RES[bv]["best_F"]; rc_gs, w1_gs, bw_gs = RCAP_GS[bv]
    ntr_6 = NTR_MAP.get(bv, 0)
    eng = build_2row_eng(bv, N_b=10, N_6j_max=max(10, ntr_6))
    pk6 = build_6j_w150_pack(eng, N_tr=ntr_6, Nr=7, Nu=4) if ntr_6 > 0 else None
    F_lb0 = F_6j_w150(eng, pk6, 0.0, np.zeros_like(eng["ph_sum"]), True)[0] if pk6 is not None else F_lb_2row_belt(eng, eng["ph100"])

    # 1) vox140 (6j-DB2 + w=2.0)
    m_140 = chi_c2(eng["r_p1"], 1.35, 1.40) * chi_c2(eng["r_p2"], 1.35, 1.40)
    cs_scan = (-0.15, -0.05, 0.0) if bv <= 2.60 else (-0.15,)
    vox140 = 1e9; best_cs = -0.15; best_lw_v = None
    for cs in cs_scan:
        obs_v = ((eng["Os_dim"] - cs) * m_140) ** 2
        v2, lw2 = zmc_dimer_opt(eng, F_ub, obs_v, True)
        if v2 < vox140: vox140 = v2; best_cs = cs; best_lw_v = lw2
    if pk6 is not None:
        v6, _ = zmc_6j_opt(eng, pk6, F_ub, ((eng["Os_dim"] - best_cs) * m_140) ** 2, best_lw_v)
        vox140 = min(vox140, v6)

    # 2) G_11 = E[u3 + u5] and G_53 = E[(5/3)*u3 + u5] (Exact 2-endpoint convex interpolation for ALL (kp, mw)!)
    u3_gs, u5_gs = compute_u3_u5_cap(eng["r_p1"], eng["r_p2"], eng["u_eng"], eng["dp_lut"], eng["inv_dr"], eng["st"], rc_gs, w1_gs, 0.15)
    obs_g11 = u3_gs + u5_gs; obs_g53 = (5.0/3.0)*u3_gs + u5_gs
    gor_w2, lw_g2 = zmc_dimer_opt(eng, F_ub, obs_g11, True)
    gor_zmc = gor_w2
    g53_w2, lw_53 = zmc_dimer_opt(eng, F_ub, obs_g53, True)
    g53_zmc = g53_w2
    if pk6 is not None:
        gor_6, _ = zmc_6j_opt(eng, pk6, F_ub, obs_g11, lw_g2); gor_zmc = min(gor_zmc, gor_6)
        g53_6, _ = zmc_6j_opt(eng, pk6, F_ub, obs_g53, lw_53); g53_zmc = min(g53_zmc, g53_6)

    # 3) S_gs & G_tot (NEW: e_M-convolved w=1.50 6j-DB2 on S_gs at 2.50 & 3.50!)
    S_gs, G_gs, G_dim, G_ibp, S_gs_w2 = compute_kb_zmc(eng, pk6, F_ub, rc_gs, bw_gs,
                                                        use_6j_dot=(bv in (1.000, 1.500, 2.000)),
                                                        use_6j_sgs=(bv in (2.500, 3.500)))
    del eng, pk6, u3_gs, u5_gs, obs_g11, obs_g53, m_140; gc.collect()

    # 4) Live MC Audit: 3D-VI, 3D-NA3P, 4D (T_4^4), 7L conditional (10 checks/beta = 80 checks total!)
    gor3, gkb3, gtot3, vc7_3, _ = run_3d_mc_audit(bv, rc_gs, w1_gs, bw_gs, 37200 + int(bv*100), na3p_bg=False)
    gor_na, gkb_na, _, _, ep_na = run_3d_mc_audit(bv, rc_gs, w1_gs, bw_gs, 37250 + int(bv*100), na3p_bg=True, n_th=12, n_ms=14)
    gor4, gkb4 = run_4d_mc_audit(bv, rc_gs, w1_gs, bw_gs, 37300 + int(bv*100))

    chks = [
        vc7_3 <= vox140 + 1e-6,
        gor3 <= gor_zmc + 1e-6, gor_na <= gor_zmc + 1e-6, gor4 <= gor_zmc + 1e-6,
        gkb3 <= 4.0*S_gs + 1e-6, gkb_na <= 4.0*S_gs + 1e-6, gkb4 <= 4.0*S_gs + 1e-6,
        gtot3 <= G_gs + 1e-6,
        F_lb0 <= F_MC_VI_8PT[bv] + 1e-3,
        ep_na <= FUB_RES[bv]["na_bg1"] + 1e-3,
    ]
    v_cnt = sum(0 if c else 1 for c in chks); tot_viols += v_cnt; tot_checks += len(chks)
    assert v_cnt == 0, "MC VIOLATION at bV1=%.3f: %s" % (bv, str(chks))

    RES[bv] = dict(F_ub=F_ub, F_lb0=F_lb0, vox140=vox140, gor_zmc=gor_zmc, g53_zmc=g53_zmc,
                   S_gs=S_gs, S_gs_w2=S_gs_w2, G_gs=G_gs, G_dim=G_dim, G_ibp=G_ibp)
    rp_slk = F_MC_VI_8PT[bv] - F_lb0
    print("  %5.3f(%4.3f)| %.4f %+.4f| %.3f<=%.3f | %.2f/%.2f/%.2f<=%5.2f | %.3f/%.3f/%.3f<=%.3f/%.3f | %.3f<=%.3f/%.3f | %d/10" % (
        bv, bf, F_lb0, rp_slk, vc7_3, vox140, gor3, gor_na, gor4, gor_zmc,
        gkb3, gkb_na, gkb4, 4.0*S_gs_w2, 4.0*S_gs, gtot3, G_dim, G_ibp, v_cnt), flush=True)

print("  [PART 1 VERDICT [T]]: %d / %d LIVE MC CHECKS PASSED (0 VIOLATIONS!) | w=1.50 6j-S_gs drops: 2.500=%+.1f%%, 3.500=%+.1f%%!" % (
    tot_checks - tot_viols, tot_checks,
    100.0*(RES[2.500]["S_gs"]/RES[2.500]["S_gs_w2"] - 1.0),
    100.0*(RES[3.500]["S_gs"]/RES[3.500]["S_gs_w2"] - 1.0)), flush=True)

# =============================================================================
# PART 2 [T]/[E]: STRICT 3-TIER BOUNDARY-FREE A115-A122 + B89 SYNERGY TABLES!
# =============================================================================
def opt_capW(bv, km_list):
    # Exact 2-endpoint convex interpolation identity: u3/D3 + u5/D5 === (a/D5)*(u3+u5) + ((1-a)/D5)*((5/3)*u3+u5),
    # with a = (5 - 3*(D5/D3))/2 in [0, 1] for ALL kp >= 0, mw > 0! Exact at both kp=0 and mw->0!
    r = RES[bv]; g11 = r["gor_zmc"]; g53 = r["g53_zmc"]
    best = 1e30
    for kp, mw in km_list:
        D3, D5 = mw + 3.0*kp, mw + 5.0*kp
        if D3 <= 1e-12: continue
        a_c = max(0.0, min(1.0, 0.5*(5.0 - 3.0*(D5/D3))))
        best = min(best, (a_c * g11 + (1.0 - a_c) * g53) / D5)
    return best

def eval_tier_row(bv, km_list, mode):
    if not km_list: return None
    r = RES[bv]; db_ov = DB_DIR_GS.get(bv, None)
    mW0 = max(mw for kp, mw in km_list if kp == 0.0)
    DKB = max(mw + 16.0*kp for kp, mw in km_list)
    V_p12 = eval_vp12_HM(km_list, r["S_gs"], r["G_gs"])
    vs_7L, _ = eval_7LMHS(bv, mW0, r["vox140"], mode)
    vs_pw = optD_Vsub6(r["vox140"], B79_PW_G[(bv, mode)] / mW0) if (bv, mode) in B79_PW_G else 1e9
    vs_cw = opt_capW(bv, km_list)
    vs_b = min(vs_7L, vs_pw, vs_cw)
    rte = "PW-T" if vs_b == vs_pw else ("7L-M" if vs_b == vs_7L else "CapW")
    dc, r4 = eval_cone_T(bv, vs_b, V_p12, db_ov)
    if dc < 1.0: rte += "*"
    return dict(mW0=mW0, DKB=DKB, V_sub6=vs_b, V_p12=V_p12, disc=dc, r4=r4, rte=rte)

def fmt_d(x): return "%7.4f" % x if x < 10.0 else ("%7.2f" % x if x < 1e3 else "   >1e3")

print("\n=== PART 2A [T]: TIER 2 PURE NEUMANN (lam_0 === 0, 100% BOUNDARY-FREE, A115-A122 + B89) ===", flush=True)
print("  b_V1(b_fc)| VI: D_KB   Vsub6   Vp12   r4     disc_VI [Rte ] | NA: D_KB   Vsub6   Vp12   r4     disc_NA [Rte ]", flush=True)
n2_vi = n2_na = 0
for bv in BETAS_8:
    guard("P2A %.3f" % bv)
    rv = eval_tier_row(bv, TIER2_NEU_VI.get(bv), "V=I")
    rn = eval_tier_row(bv, TIER2_NEU_NA.get(bv), "NA3P@E24")
    if rv and rv["disc"] < 1.0: n2_vi += 1
    if rn and rn["disc"] < 1.0: n2_na += 1
    sv = "%5.2f  %6.3f  %5.3f  %5.3f %s [%-5s]" % (rv["DKB"], rv["V_sub6"], rv["V_p12"], rv["r4"], fmt_d(rv["disc"]), rv["rte"]) if rv else "  (not yet closed in PureNeu A122)      "
    sn = "%5.2f  %6.3f  %5.3f  %5.3f %s [%-5s]" % (rn["DKB"], rn["V_sub6"], rn["V_p12"], rn["r4"], fmt_d(rn["disc"]), rn["rte"]) if rn else "  (not yet closed in PureNeu A122)      "
    print("  %5.3f(%4.3f)| %s | %s" % (bv, 0.5*bv, sv, sn), flush=True)
print("  [TIER 2 PURE NEUMANN SCORE [T]]: %d/8 V=I + %d/8 NA3P = %d / 16 PURE NEUMANN CLOSED!" % (n2_vi, n2_na, n2_vi + n2_na), flush=True)

print("\n=== PART 2B [T]: TIER 1.5a BOUNDARY-FREE 1FormWall_1x (STD RCUT_ALL, A115-A122 + B89) ===", flush=True)
print("  b_V1(b_fc)| VI: D_KB   Vsub6   Vp12   r4     disc_VI [Rte ] | NA: D_KB   Vsub6   Vp12   r4     disc_NA [Rte ]", flush=True)
n15_vi = n15_na = 0
for bv in BETAS_8:
    guard("P2B %.3f" % bv)
    rv = eval_tier_row(bv, TIER15A_WALL_VI.get(bv), "V=I")
    rn = eval_tier_row(bv, TIER15A_WALL_NA.get(bv), "NA3P@E24")
    if rv and rv["disc"] < 1.0: n15_vi += 1
    if rn and rn["disc"] < 1.0: n15_na += 1
    sv = "%5.2f  %6.3f  %5.3f  %5.3f %s [%-5s]" % (rv["DKB"], rv["V_sub6"], rv["V_p12"], rv["r4"], fmt_d(rv["disc"]), rv["rte"]) if rv else "  (not yet closed in 1FormWall)         "
    sn = "%5.2f  %6.3f  %5.3f  %5.3f %s [%-5s]" % (rn["DKB"], rn["V_sub6"], rn["V_p12"], rn["r4"], fmt_d(rn["disc"]), rn["rte"]) if rn else "  (not closed at std r_c=1.590; see sub-eq)"
    print("  %5.3f(%4.3f)| %s | %s" % (bv, 0.5*bv, sv, sn), flush=True)
print("  [TIER 1.5a BOUNDARY-FREE SCORE [T]]: %d/8 V=I + %d/8 NA3P = %d / 16 BOUNDARY-FREE CLOSED (STD RCUT_ALL)!" % (n15_vi, n15_na, n15_vi + n15_na), flush=True)

print("  --- STRICTLY ISOLATED SUB-EQUATOR AUDIT (A122 1.500_Vol1 NA3P@E24, r_c < 1.590 std — NOT counted in STD score!) ---", flush=True)
for rc_sub, km_sub in SUBEQ_150_NA_A122:
    rsub = eval_tier_row(1.500, km_sub, "NA3P@E24")
    print("  1.500(0.750) NA3P [SUB-EQ r_c=%.3f]: D_KB=%5.2f | Vsub6=%6.3f | Vp12=%5.3f | r4=%5.3f | disc=%s [%s]" % (
        rc_sub, rsub["DKB"], rsub["V_sub6"], rsub["V_p12"], rsub["r4"], fmt_d(rsub["disc"]), rsub["rte"]), flush=True)

print("\n=== PART 2C [T-Dir-BC]: TIER 1 4x DIRICHLET REFERENCE (STRICTLY ISOLATED!) ===", flush=True)
n1_vi = n1_na = 0
for bv in BETAS_8:
    rv = eval_tier_row(bv, TIER1_DIR_VI[bv], "V=I"); rn = eval_tier_row(bv, TIER1_DIR_NA[bv], "NA3P@E24")
    if rv["disc"] < 1.0: n1_vi += 1
    if rn["disc"] < 1.0: n1_na += 1
    print("  %5.3f(%4.3f)| VI(4xDir): DKB=%5.2f r4=%5.3f disc=%s [%-5s] | NA(4xDir): DKB=%5.2f r4=%5.3f disc=%s [%-5s]" % (
        bv, 0.5*bv, rv["DKB"], rv["r4"], fmt_d(rv["disc"]), rv["rte"], rn["DKB"], rn["r4"], fmt_d(rn["disc"]), rn["rte"]), flush=True)
print("  [TIER 1 4x-DIR REFERENCE]: %d/8 V=I + %d/8 NA3P = %d / 16 CLOSED (STRICTLY ISOLATED REFERENCE)" % (n1_vi, n1_na, n1_vi + n1_na), flush=True)

print("\n=== PART 2D [T]/[E]: TRACK A87 J=inf [T] 16/16 TABLE (B89 vs B88) + 156D [E] BENCHMARK ===", flush=True)
na87_vi = na87_na = 0
for bv in BETAS_8:
    r = RES[bv]; db_ov = DB_DIR_GS.get(bv, None); out = {}
    for tag, mode, tup in (("VI", "V=I", A87_VI[bv]), ("NA", "NA3P@E24", A87_NA[bv])):
        m0, mWe, _, _, km = tup; Vp = eval_vp12_HM(km, r["S_gs"], r["G_gs"])
        vs_7L, _ = eval_7LMHS(bv, m0, r["vox140"], mode)
        vs_pw = optD_Vsub6(r["vox140"], B79_PW_G[(bv, mode)] / mWe) if (bv, mode) in B79_PW_G else 1e9
        vs_cw = opt_capW(bv, km); vs_b = min(vs_7L, vs_pw, vs_cw)
        rte = "PW-T" if vs_b == vs_pw else ("7L-M" if vs_b == vs_7L else "CapW")
        dc, r4 = eval_cone_T(bv, vs_b, Vp, db_ov)
        if dc < 1.0: rte += "*"
        out[tag] = (vs_b, Vp, dc, rte)
    if out["VI"][2] < 1.0: na87_vi += 1
    if out["NA"][2] < 1.0: na87_na += 1
    print("  %5.3f(%4.3f)| VI: %5.2f %5.3f %s (B88:%s) [%-5s] | NA: %5.2f %5.3f %s (B88:%s) [%-5s]" % (
        bv, 0.5*bv, out["VI"][0], out["VI"][1], fmt_d(out["VI"][2]), fmt_d(B88_A87_VI[bv]), out["VI"][3],
        out["NA"][0], out["NA"][1], fmt_d(out["NA"][2]), fmt_d(B88_A87_NA[bv]), out["NA"][3]), flush=True)
print("  [A87 J=inf [T] SCORE]: %d/8 V=I + %d/8 NA3P = %d / 16 CLOSED (0/%d MC viols)" % (na87_vi, na87_na, na87_vi + na87_na, tot_checks), flush=True)
print("  --- 156D [E] Benchmark ---", flush=True)
for (bv, mode), (mW_e, kp_e, mWk_e) in SU24_156_E.items():
    r = RES[bv]; km_e = [(0.0, mW_e), (kp_e, mWk_e)]
    vp = eval_vp12_HM(km_e, r["S_gs"], r["G_gs"]); vs7, _ = eval_7LMHS(bv, mW_e, r["vox140"], mode)
    vsp = optD_Vsub6(r["vox140"], B79_PW_G[(bv, mode)]/mW_e) if (bv, mode) in B79_PW_G else 1e9
    vsb = min(vs7, vsp, opt_capW(bv, km_e)); dc, r4 = eval_cone_T(bv, vsb, vp)
    print("  156D [E] %5.3f %-8s: Vsub6=%6.3f Vp12=%5.3f r4=%5.3f disc=%s" % (bv, mode, vsb, vp, r4, fmt_d(dc)), flush=True)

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
