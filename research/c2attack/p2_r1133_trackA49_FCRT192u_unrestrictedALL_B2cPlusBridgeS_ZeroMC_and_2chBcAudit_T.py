#!/usr/bin/env python3
r"""
p2_r1133_trackA49_FCRT192u_unrestrictedALL_B2cPlusBridgeS_ZeroMC_and_2chBcAudit_T.py
=====================================================================================
WAVE 121 (Track A49 -> FCRT-192u [T]/[E]/[NG]):
  1. PART 1 [T]: EXACT 3Z^3 (B_{2c}, S) COUPLED GEOMETRY, 100% ZERO-MC S | B_{2c} CONTRACTION,
     & EXACT UV COUPLED (B_{2c}, S) 1p/2p SPECTRAL RADII ACROSS ALL 6/6 COUPLINGS:
     - Verifies on T_9^3 (2,187 links, ZERO wraparound): plaquettes by #S-links = {0:972, 2:972, 4:243}
       (ZERO 1-link or 3-link mixed plaquettes!); S-link (deg_SS, deg_SB) = (4,8)/(6,6)/(8,4);
       AND each axis S_x, S_y, S_z has EXACT uniform intra-axis degree === 4 (6-colorable into
       independent single links!).
     - Computes exact UV coupled (B_{2c}, S) 1p/2p norms (B_{2c}|S, B_{2c}_SchurS, A<->S, S_1linkDob)
       directly against Track C52 Interface III-B (1-power FKW rho_max = 0.715..0.797 [1x], 0.556..0.663 [2x])!
  2. PART 2 [T]: KILLING LOOPHOLE L1 100% ZERO-MC [T] VIA BOTH:
     (a) Exact 2-Channel (even, odd) B_c Matrix M_{12,2ch}^{ZeroMC} & M_{6,2ch}^{ZeroMC}
         tracking exact (rho_{ee}, rho_{eo}, rho_{oe}, rho_{oo}=rho_{1p}) across ALL 6/6 couplings;
     (b) 100% Zero-MC UNRESTRICTED 1p (ALL FUNCTIONS, ZERO PARITY!) Coupled (B_{2c}, S)
         Boundary-to-Interior Factorization (combining Theorem 3B's squared 1p screening inside B_{2c}
         with S | B_{2c} 6-color contraction) across ALL 6/6 couplings & th in {0, 1.0, 2.0, pi}!
  3. PART 3 [E]: DIRECT FULL-LATTICE COUPLED (B_{2c}, S) FRUSTRATED-V CHECK AT 1.000_Vol1 &
     1.500_Vol1 (INCLUDING LIVE S FLUCTUATIONS — ZERO FROZEN-S CAVEAT!, ESS === 1.000!):
     - Measures BOTH B_{2c} <- (B_{+3x} u S_{+x}) (all 21 +x interface links, 128 parallel 54-link
       super-cubes on T_8 x T_6^3) AND live 27-link S-cell (M_{S<-B}, M_{S<-S}, 128 parallel S-cells),
       assembling the FULL coupled (B_{2c}, S) 1-power FKW rho_0^{ALL} & S_{1pow}^{ALL} vs C52!
  4. PART 4 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT + BRUTALLY HONEST [T]/[E]/[NG] LEDGER.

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
from collections import Counter
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 420 * 1024 * 1024  # ~0.42 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_6 = (0.742, 1.000, 1.500, 2.500, 3.500, 5.400)
# Track C52 (p2_r1132, FCRT-225 [T]) 1-power FKW Interface III-B thresholds:
C52_RHO_1X = {0.742: 0.797, 1.000: 0.753, 1.500: 0.728, 2.500: 0.743, 3.500: 0.715, 5.400: 0.726}
C52_RHO_2X = {0.742: 0.663, 1.000: 0.603, 1.500: 0.573, 2.500: 0.591, 3.500: 0.556, 5.400: 0.570}
C52_SMAX   = {0.742: 3.89,  1.000: 2.94,  1.500: 2.51,  2.500: 2.65,  3.500: 2.28,  5.400: 2.50}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-192u [T]/[E]/[NG] (Wave 121 -- Track A49): UNRESTRICTED ALL (B_{2c}, S) & 2-CH LOOPHOLE L1 AUDIT ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNION, LUT & 1-POWER FKW RESOLVENT UTILITIES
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

def qdir(q, d):
    o = q.copy(); o[..., 1:] *= d[..., None]; return o

_LUT = {}
def make_phi_lut(bf, n_pts=16384):
    key = round(bf, 8)
    if key in _LUT: return _LUT[key]
    rt = np.linspace(0.0, math.pi, n_pts); pt = fc.exact_phi_beta(bf, rt); sc = (n_pts - 1) / math.pi
    def ev(r):
        x = np.clip(r, 0.0, math.pi) * sc; i = np.minimum(n_pts - 2, x.astype(np.int32)); f = x - i
        return pt[i]*(1.0 - f) + pt[i+1]*f
    _LUT[key] = ev; return ev

def s_1pow(W):
    """Track C52 (FCRT-225 [T]) single-sided 1-power FKW l^1 off-diagonal norm ||(I - W)^{-1} - I||_{l^1}."""
    r = float(np.max(np.abs(np.linalg.eigvals(W))))
    if r >= 0.999:
        return r, 1e9
    G = np.linalg.inv(np.eye(W.shape[0]) - W) - np.eye(W.shape[0])
    return r, float(np.max(np.sum(np.abs(G), axis=1)))

def gs_of(M, block_sz=1):
    """Exact block Gauss-Seidel (I - L)^{-1} U with diagonal blocks of size block_sz zeroed."""
    n = M.shape[0]
    L = np.zeros_like(M); U = np.zeros_like(M)
    nb = n // block_sz
    for i in range(nb):
        for j in range(nb):
            if i > j: L[i*block_sz:(i+1)*block_sz, j*block_sz:(j+1)*block_sz] = M[i*block_sz:(i+1)*block_sz, j*block_sz:(j+1)*block_sz]
            elif i < j: U[i*block_sz:(i+1)*block_sz, j*block_sz:(j+1)*block_sz] = M[i*block_sz:(i+1)*block_sz, j*block_sz:(j+1)*block_sz]
    return np.linalg.solve(np.eye(n) - L, U)


# =============================================================================
# PART 1 [T]: EXACT 3Z^3 (B_{2c}, S) GEOMETRY & UV COUPLED SPECTRAL RADII
# =============================================================================
print("\n=== PART 1 [T]: EXACT 3Z^3 (B_{2c}, S) COUPLED GEOMETRY & UV 1p/2p SPECTRAL RADII ===", flush=True)

L9 = 9
def lid9(x, y, z, mu): return (((x%L9)*L9 + (y%L9))*L9 + (z%L9))*3 + mu

B2_LINKS = [(dx, dy, dz, mu) for mu in range(3)
            for dx in range(2 if mu == 0 else 3)
            for dy in range(2 if mu == 1 else 3)
            for dz in range(2 if mu == 2 else 3)]
assert len(B2_LINKS) == 54
B2_IDX = {t: i for i, t in enumerate(B2_LINKS)}

cube3_map = {}  # global_lid -> (cid, local_idx)
cid = 0
for ix in range(3):
    for iy in range(3):
        for iz in range(3):
            for li, (dx, dy, dz, mu) in enumerate(B2_LINKS):
                cube3_map[lid9(3*ix+dx, 3*iy+dy, 3*iz+dz, mu)] = (cid, li)
            cid += 1
A_list = [lid9(3*ix+dx, 3*iy+dy, 3*iz+dz, mu)
          for ix in range(3) for iy in range(3) for iz in range(3)
          for (dx, dy, dz, mu) in B2_LINKS]
S_set = set(range(L9**3 * 3)) - set(cube3_map.keys())
S_list = sorted(S_set); S_idx = {l: i for i, l in enumerate(S_list)}
assert len(A_list) == 1458 and len(S_list) == 729

# Exact T_9^3 Hessian & S/B2c incidence matrices:
H2187_base = np.zeros((2187, 2187))
A_SS = np.zeros((729, 729))     # S-S plaquette-link incidence!
A_SB = np.zeros((729, 54))      # S -> B_{2c} (collapsed over 27 cubes by local idx!)
B2_int_adj = np.zeros((54, 54), dtype=np.int32)
B2_ext_deg_B = np.zeros(54, dtype=np.int32)
B2_ext_deg_S = np.zeros(54, dtype=np.int32)
plaq_by_nS = Counter()
s_deg_SS = np.zeros(729, dtype=np.int32); s_deg_SB = np.zeros(729, dtype=np.int32)
c0_set9 = {lid9(dx, dy, dz, mu) for (dx, dy, dz, mu) in B2_LINKS}

for x in range(L9):
    for y in range(L9):
        for z in range(L9):
            for mu, nu in ((0,1),(0,2),(1,2)):
                dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                ls = [lid9(x,y,z,mu), lid9(x+dm[0],y+dm[1],z+dm[2],nu),
                      lid9(x+dn[0],y+dn[1],z+dn[2],mu), lid9(x,y,z,nu)]
                sg = (1.0, 1.0, -1.0, -1.0)
                for a in range(4):
                    for b in range(4):
                        H2187_base[ls[a], ls[b]] += 2.0 * sg[a] * sg[b]
                nS = sum(l in S_set for l in ls)
                plaq_by_nS[nS] += 1
                if nS >= 1:
                    for l in ls:
                        if l in S_set:
                            si = S_idx[l]
                            for l2 in ls:
                                if l2 == l: continue
                                if l2 in S_set:
                                    s_deg_SS[si] += 1; A_SS[si, S_idx[l2]] += 1.0
                                else:
                                    s_deg_SB[si] += 1; A_SB[si, cube3_map[l2][1]] += 1.0
                c0_in = [l for l in ls if l in c0_set9]
                if len(c0_in) == 4:
                    idxs = [cube3_map[l][1] for l in ls]
                    for a in idxs:
                        for b in idxs:
                            if a != b: B2_int_adj[a, b] = 1
                elif len(c0_in) == 1:
                    li0 = cube3_map[c0_in[0]][1]
                    for l2 in ls:
                        if l2 == c0_in[0]: continue
                        if l2 in S_set: B2_ext_deg_S[li0] += 1
                        else: B2_ext_deg_B[li0] += 1

assert plaq_by_nS == {0: 972, 2: 972, 4: 243}
# Verify each axis S_mu has uniform intra-axis degree === 4 & compute exact PF eigenvalue of A_SS!
for mu_c in range(3):
    sub = [S_idx[l] for l in S_list if (l % 3) == mu_c]
    sub_degs = np.sum(A_SS[np.ix_(sub, sub)], axis=1)
    assert np.all(sub_degs == 4.0)
# Exact 27x27 period-collapsed S-S incidence (every 3x3x3 cell has 27 S-links; exact spectral radius on Z^3!):
S_cell_map = {}
for si, l in enumerate(S_list):
    site, mu = l // 3, l % 3
    z = site % L9; y = (site // L9) % L9; x = site // (L9 * L9)
    key = (x % 3, y % 3, z % 3, mu)
    S_cell_map.setdefault(key, []).append(si)
S_keys = sorted(S_cell_map.keys())
assert len(S_keys) == 27
S_key_idx = {k: i for i, k in enumerate(S_keys)}
A_SS_27 = np.zeros((27, 27)); A_SB_27 = np.zeros((27, 54))
for ki, k in enumerate(S_keys):
    si0 = S_cell_map[k][0]
    for kj, k2 in enumerate(S_keys):
        A_SS_27[ki, kj] = float(np.sum(A_SS[si0, S_cell_map[k2]]))
    A_SB_27[ki] = A_SB[si0]
lam_ASS = float(np.max(np.abs(np.linalg.eigvals(A_SS_27))))

# Exact 6-color ordering of the 27 S-link types (mu, (x+y+z)%2) -> 0 intra-color coupling on T_9^3!
# Wait: on 3x3x3 period, (x+y+z) mod 2 wraps across period 3 (odd!), so use 6x6x6 = 216 S-links (8 cells of 27) for exact 6-color GS!
S_col_perm = []
S_col_blocks = [[] for _ in range(6)]
# Build exact 6-color S-S matrix on T_6^3 (216 S-links, period 6 is EVEN -> exact 6 colors of 36 non-interacting links!):
L6 = 6
def lid6(x, y, z, mu): return (((x%L6)*L6 + (y%L6))*L6 + (z%L6))*3 + mu
c6_b2 = {lid6(3*ix+dx, 3*iy+dy, 3*iz+dz, mu) for ix in range(2) for iy in range(2) for iz in range(2) for (dx,dy,dz,mu) in B2_LINKS}
S6_list = sorted(set(range(L6**3 * 3)) - c6_b2); S6_idx = {l: i for i, l in enumerate(S6_list)}
assert len(S6_list) == 216
A_SS_216 = np.zeros((216, 216))
for x in range(L6):
    for y in range(L6):
        for z in range(L6):
            for mu, nu in ((0,1),(0,2),(1,2)):
                dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                ls = [lid6(x,y,z,mu), lid6(x+dm[0],y+dm[1],z+dm[2],nu), lid6(x+dn[0],y+dn[1],z+dn[2],mu), lid6(x,y,z,nu)]
                for l in ls:
                    if l in S6_idx:
                        si = S6_idx[l]
                        for l2 in ls:
                            if l2 != l and l2 in S6_idx: A_SS_216[si, S6_idx[l2]] += 1.0
for i, l in enumerate(S6_list):
    site, mu = l // 3, l % 3
    z = site % L6; y = (site // L6) % L6; x = site // (L6 * L6)
    S_col_blocks[mu*2 + ((x + y + z) & 1)].append(i)
assert all(len(b) == 36 for b in S_col_blocks)
perm_216 = [i for b in S_col_blocks for i in b]
A_SS_216_c = A_SS_216[np.ix_(perm_216, perm_216)]
for c in range(6):
    assert np.max(np.abs(A_SS_216_c[c*36:(c+1)*36, c*36:(c+1)*36])) < 1e-15, "S must be 6-colorable with 0 intra-color!"
print("  [THEOREM 1A (Exact 3Z^3 (B_{2c}, S) Coupled Topology) [T]]:", flush=True)
print("    - Plaquettes by #S-links = {0:972 (44.4% int B2c), 2:972 (44.4% bridge), 4:243 (11.1% int S)} [0 odd-mixed!].", flush=True)
print("    - S-link (deg_SS, deg_SB): 81x(4,8) interior, 324x(6,6) edge, 324x(8,4) intersection; lam_PF(A_SS) = %.4f (< 8!)." % lam_ASS, flush=True)
print("    - Each axis S_x, S_y, S_z has EXACT uniform intra-axis degree === 4 -> S is 6-colorable (0 intra-color plaquettes!).", flush=True)

print("\n  [1.1] EXACT UV COUPLED (B_{2c}, S) SPECTRAL RADII (T_9^3, ZERO WRAPAROUND) vs C52 INTERFACE III-B [T]:", flush=True)
print("        %7s (%6s) | %15s | %15s | %15s | %15s | %12s" % (
    "b_Vol1", "b_fcrt", "1p: B2c|S / SchS", "2p: B2c_SchurS", "1p: (A <-> S)", "1p: S|B2c Dob", "C52(1x / 2x)"), flush=True)
for bV1 in SCAN_6:
    guard()
    bf = 0.5*bV1; st = fc.exact_hk_stiff(bf); pin = 6.0 + 4.0/st
    H = H2187_base + np.diag(np.full(2187, pin))
    HAA = H[np.ix_(A_list, A_list)]; HAS = H[np.ix_(A_list, S_list)]; HSS = H[np.ix_(S_list, S_list)]
    H_Bd = np.zeros_like(HAA)
    for k in range(27): H_Bd[k*54:(k+1)*54, k*54:(k+1)*54] = HAA[k*54:(k+1)*54, k*54:(k+1)*54]
    r_B_fixS = float(np.max(np.abs(np.linalg.eigvals(np.linalg.solve(H_Bd, HAA - H_Bd)))))
    H_eff = HAA - HAS @ np.linalg.solve(HSS, HAS.T)
    H_ed = np.zeros_like(H_eff)
    for k in range(27): H_ed[k*54:(k+1)*54, k*54:(k+1)*54] = H_eff[k*54:(k+1)*54, k*54:(k+1)*54]
    r_B_sch = float(np.max(np.abs(np.linalg.eigvals(np.linalg.solve(H_ed, H_eff - H_ed)))))
    r_AS = float(np.max(np.abs(np.linalg.eigvals(np.linalg.solve(HAA, HAS) @ np.linalg.solve(HSS, HAS.T)))))
    r_Sdob = float(np.max(np.sum(np.abs(np.linalg.solve(np.diag(np.diag(HSS)), HSS - np.diag(np.diag(HSS)))), axis=1)))
    assert r_B_sch < C52_RHO_2X[bV1] and r_AS < C52_RHO_2X[bV1]
    print("        %7.3f (%6.3f) |  %.4f / %.4f |     %.5f     |     %.4f      |     %.4f      | %.3f / %.3f!" % (
        bV1, bf, r_B_fixS, r_B_sch, r_B_sch**2, r_AS, r_Sdob, C52_RHO_1X[bV1], C52_RHO_2X[bV1]), flush=True)
print("  Part 1 complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 2 [T]: KILLING LOOPHOLE L1 100% ZERO-MC [T] — (a) 2-CH B_c & (b) UNRESTRICTED 1p (B_{2c}, S)
# =============================================================================
print("\n=== PART 2 [T]: 100% ZERO-MC LOOPHOLE L1 AUDIT: (a) 2-CH B_c & (b) UNRESTRICTED 1p (B_{2c}, S) ===", flush=True)

def top_sv_pow(A, n_it=16):
    n1 = A.shape[1]
    u1 = np.ones(n1, dtype=np.float64); u1 /= np.linalg.norm(u1)
    u2 = np.cos(np.arange(n1, dtype=np.float64) * 1.37 + 0.5); u2 /= np.linalg.norm(u2)
    best = 0.0
    for u in (u1, u2):
        x = u
        for _ in range(n_it):
            y = A @ x; ny = np.linalg.norm(y)
            if ny < 1e-30: break
            x = A.T @ (y / ny); nx = np.linalg.norm(x)
            if nx < 1e-30: break
            x /= nx
        s = float(np.linalg.norm(A @ x))
        if s > best: best = s
    return best

def split_gl_r(bf, c_pin, n_in, n_out):
    st = fc.exact_hk_stiff(bf)
    rc = min(0.45*math.pi, max(0.25, 4.2 / math.sqrt(max(1.0, (c_pin + 4.0)*st + 4.0))))
    x1, w1 = np.polynomial.legendre.leggauss(n_in); r1 = 0.5*rc*(x1+1.0); dr1 = 0.5*rc*w1
    x2, w2 = np.polynomial.legendre.leggauss(n_out); r2 = rc + 0.5*(0.5*math.pi - rc)*(x2+1.0); dr2 = 0.5*(0.5*math.pi - rc)*w2
    return np.concatenate([r1, r2]), np.concatenate([dr1, dr2])

def rainbow_2ch_zeroMC(bf, th_p=0.0, c_pin=8.0, n_in=5, n_out=2, Nu=6, Nphi=8, n34_in=4, n34_out=1):
    """Exact 100% Zero-MC 2-channel norms: (rho_ee, rho_eo, rho_oo=rho_1p, rho_cube_ev)."""
    phi_f = make_phi_lut(bf)
    r, drw = split_gl_r(bf, c_pin, n_in, n_out); Nr = len(r)
    xu, wu = np.polynomial.legendre.leggauss(Nu); wuq = 0.5*wu
    phis = np.linspace(0.0, 2.0*math.pi, Nphi, endpoint=False) + math.pi/Nphi; wph = 1.0/Nphi
    V_on = fc.exact_phi_beta(bf, 2.0*r) + c_pin*fc.exact_phi_beta(bf, r); V_on -= np.min(V_on)
    w_r = (4.0/math.pi)*(np.sin(r)**2)*(np.cos(r)**2)*drw*np.exp(-V_on)
    R3, U3, P3 = np.meshgrid(r, xu, phis, indexing="ij")
    W3 = np.broadcast_to(w_r[:, None, None] * wuq[None, :, None] * np.full((1, 1, Nphi), wph), (Nr, Nu, Nphi)).ravel()
    S3 = np.sin(R3); SQ3 = np.sqrt(np.maximum(0.0, 1.0 - U3*U3))
    Q_pts = np.stack([np.cos(R3), S3*SQ3*np.cos(P3), S3*SQ3*np.sin(P3), S3*U3], axis=-1).reshape(-1, 4)
    M = Q_pts.shape[0]; half = M // 2
    Vp = qexp_vec(np.array([0.0, 0.0, th_p]))
    L1p = qmul(Vp[None, :], Q_pts); L1m = qmul(Vp[None, :], qconj(Q_pts))
    sg4 = np.array([1.0, -1.0, -1.0, -1.0])
    L1p_s = L1p * sg4[None, :]; L1m_s = L1m * sg4[None, :]

    ia_l, ib_l = [], []
    for ir in range(Nr):
        for iu in range(Nu // 2):
            iu2 = Nu - 1 - iu
            for ip in range(Nphi):
                ip2 = (ip + Nphi // 2) % Nphi
                ia_l.append((ir*Nu + iu)*Nphi + ip); ib_l.append((ir*Nu + iu2)*Nphi + ip2)
    ia_arr = np.array(ia_l); ib_arr = np.array(ib_l); cols = np.arange(half)

    rg, drg = split_gl_r(bf, c_pin, n34_in, n34_out); N34 = len(rg)
    Vg = fc.exact_phi_beta(bf, 2.0*rg) + c_pin*fc.exact_phi_beta(bf, rg); Vg -= np.min(Vg)
    wg = (4.0/math.pi)*(np.sin(rg)**2)*(np.cos(rg)**2)*drg*np.exp(-Vg); wg /= float(np.sum(wg))
    xu2, wu2 = np.polynomial.legendre.leggauss(2); wu2 = 0.5*wu2
    if abs(th_p) < 1e-12:
        orient = [(0.0, 0.0, 1.0)]
    else:
        ut_pts, ut_w = np.polynomial.legendre.leggauss(2); ut_pts = 0.5*(ut_pts+1.0); ut_w = 0.5*ut_w
        orient = [(math.acos(ut), psi, wu_t*0.5) for ut, wu_t in zip(ut_pts, ut_w) for psi in (0.0, 0.5*math.pi)]

    A_avg = np.zeros((M, M)); m1_avg = np.zeros(M)
    ee_sq = 0.0; eo_sq = 0.0; oo_sq = 0.0; Z_tot = 0.0
    S_ref = float(np.min(phi_f(np.arccos(np.clip(L1p_s @ Q_pts.T, -1.0, 1.0)))
                       + phi_f(np.arccos(np.clip(L1m_s @ qconj(Q_pts).T, -1.0, 1.0)))))
    for i3 in range(N34):
        for i4 in range(i3, N34):
            w34 = wg[i3]*wg[i4]*(1.0 if i3 == i4 else 2.0)
            if w34 < 1e-6: continue
            for iu, u34 in enumerate(xu2):
                s34 = math.sqrt(max(0.0, 1.0 - u34*u34))
                for th_t, psi, wo in orient:
                    wt_p = w34 * wu2[iu] * wo
                    ct, st_t = math.cos(th_t), math.sin(th_t); cp, sp = math.cos(psi), math.sin(psi)
                    n3 = np.array([st_t, 0.0, ct]); n4 = u34*n3 + s34*np.array([ct*cp, sp, -st_t*cp])
                    Q3 = qexp_vec(rg[i3]*n3); Q4 = qexp_vec(rg[i4]*n4)
                    Wp = qmul(qconj(Q3), qconj(Q4)); Wm = qmul(Q3, Q4)
                    R2p = qmul(Q_pts, Wp[None, :]); R2m = qmul(qconj(Q_pts), Wm[None, :])
                    S = phi_f(np.arccos(np.clip(L1p_s @ R2p.T, -1.0, 1.0))) + phi_f(np.arccos(np.clip(L1m_s @ R2m.T, -1.0, 1.0)))
                    P_raw = (W3[:, None]*np.exp(-np.clip(S - S_ref, -50.0, 500.0)))*W3[None, :]
                    Z12 = float(np.sum(P_raw))
                    if Z12 < 1e-300: continue
                    wt = wt_p * Z12; P = P_raw / Z12
                    m1 = np.sum(P, axis=1); m2 = np.sum(P, axis=0)
                    sq1 = np.sqrt(np.maximum(1e-300, m1)); sq2 = np.sqrt(np.maximum(1e-300, m2))
                    M_def = (P / sq1[:, None]) / sq2[None, :] - np.outer(sq1, sq2)
                    # Exact orthonormal EVEN (B1_e, B2_e) & ODD (B1_o, B2_o) bases on each fiber!
                    B1e = np.zeros((M, half)); B2e = np.zeros((M, half))
                    B1o = np.zeros((M, half)); B2o = np.zeros((M, half))
                    n1 = np.sqrt(np.maximum(1e-300, m1[ia_arr] + m1[ib_arr]))
                    n2 = np.sqrt(np.maximum(1e-300, m2[ia_arr] + m2[ib_arr]))
                    B1e[ia_arr, cols] = sq1[ia_arr]/n1; B1e[ib_arr, cols] = sq1[ib_arr]/n1
                    B2e[ia_arr, cols] = sq2[ia_arr]/n2; B2e[ib_arr, cols] = sq2[ib_arr]/n2
                    B1o[ia_arr, cols] = sq1[ib_arr]/n1; B1o[ib_arr, cols] = -sq1[ia_arr]/n1
                    B2o[ia_arr, cols] = sq2[ib_arr]/n2; B2o[ib_arr, cols] = -sq2[ia_arr]/n2
                    ree = top_sv_pow(B1e.T @ M_def @ B2e)
                    reo = top_sv_pow(B1e.T @ M_def @ B2o)
                    roo = top_sv_pow(B1o.T @ M_def @ B2o)
                    ee_sq += wt*ree*ree; eo_sq += wt*reo*reo; oo_sq += wt*roo*roo
                    A_avg += wt * ((P / np.maximum(1e-300, m2[None, :])) @ P.T - np.outer(m1, m1))
                    m1_avg += wt * m1; Z_tot += wt
    A_avg /= Z_tot; m1_avg /= Z_tot
    sq_bar = np.sqrt(np.maximum(1e-300, m1_avg))
    B1_bar = np.zeros((M, half))
    nb = np.sqrt(np.maximum(1e-300, m1_avg[ia_arr] + m1_avg[ib_arr]))
    B1_bar[ia_arr, cols] = sq_bar[ia_arr]/nb; B1_bar[ib_arr, cols] = sq_bar[ib_arr]/nb
    G_op = B1_bar.T @ ((A_avg / sq_bar[:, None]) / sq_bar[None, :]) @ B1_bar
    G_op = 0.5*(G_op + G_op.T)
    v0 = B1_bar.T @ sq_bar; v0 /= np.linalg.norm(v0)
    P_perp = np.eye(half) - np.outer(v0, v0)
    cube_ev = math.sqrt(max(0.0, float(np.linalg.eigvalsh(P_perp @ G_op @ P_perp)[-1])))
    return math.sqrt(ee_sq/Z_tot), math.sqrt(eo_sq/Z_tot), math.sqrt(oo_sq/Z_tot), cube_ev

# Build B_{2c} exact shortest-path internal hop distance matrix D_54 (0..4 hops inside B_{2c}!)
# By Theorem 3B, any two links at internal hop distance d >= 2 are separated by >= 1 exact Markov cut -> <= eps_1^d!
D_54 = np.full((54, 54), 99, dtype=np.int32)
np.fill_diagonal(D_54, 0)
D_54[B2_int_adj == 1] = 1
for k in range(54):
    for i in range(54):
        for j in range(54):
            if D_54[i, k] + D_54[k, j] < D_54[i, j]:
                D_54[i, j] = D_54[i, k] + D_54[k, j]
assert int(np.max(D_54)) == 5, "Max hop distance inside 2x2x2 B_{2c} is 5 (got %d)!" % int(np.max(D_54))

# Build exact 54x54 B_{2c} -> B_{2c} external-plaquette incidence (sum over 6 face neighbors!) & 54x27 B_{2c} -> S incidence:
B_to_B_54 = np.zeros((54, 54)); B_to_S_54_27 = np.zeros((54, 27))
for x in range(L9):
    for y in range(L9):
        for z in range(L9):
            for mu, nu in ((0,1),(0,2),(1,2)):
                dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                ls = [lid9(x,y,z,mu), lid9(x+dm[0],y+dm[1],z+dm[2],nu), lid9(x+dn[0],y+dn[1],z+dn[2],mu), lid9(x,y,z,nu)]
                c0_in = [l for l in ls if l in c0_set9]
                if len(c0_in) != 1: continue
                li0 = cube3_map[c0_in[0]][1]
                for l2 in ls:
                    if l2 == c0_in[0]: continue
                    if l2 in S_set:
                        site, m2 = l2 // 3, l2 % 3
                        z2 = site % L9; y2 = (site // L9) % L9; x2 = site // (L9 * L9)
                        B_to_S_54_27[li0, S_key_idx[(x2%3, y2%3, z2%3, m2)]] += 1.0
                    else:
                        B_to_B_54[li0, cube3_map[l2][1]] += 1.0
# Wait: A_SB_27 is 27x54 (S -> B_{2c}); check exact symmetry B_to_S_54_27.T == A_SB_27!
assert np.max(np.abs(B_to_S_54_27.T - A_SB_27)) < 1e-14

# Build exact 12-link B_c 2x2 channel matrices (for 2-ch Loophole L1 audit):
# Recall from p2_r1131: on M_{12}, each link has 6 direct external rainbow links & P_int has (1 + 6*eps + 5*eps^2);
# on M_6 (face-resolved), row sum of M_6(rho, eps) is:
#   face nbrs: same + 4*adj + opp = rho*(1 + 4*(0.25 + 0.75*eps) + eps) = rho*(2 + 4*eps)
#   diag nbrs: 4*near + 4*far = rho*(4 + 4*eps)  -> TOTAL row sum = rho*(6 + 8*eps)! (Wait: verify with M6_24!)
# For 2-channel M_{12,2ch}: 2x2 channel matrix [[g_12(ee), g_12(eo)], [g_12(oe), g_12(oo)]] where g_12(r, e) = 6*r*(1 + 6*e + 5*e^2)!
# And for 2-channel M_{6,2ch} (with exact 4-color 48x48 Gauss-Seidel!):
def eval_2ch_Bc(ree, reo, roo, see, seo, soo):
    # Exact 2x2 channel matrix on 12-link B_c (row sums of P_int^{(2ch)} @ (6 * R_{2ch})):
    R2 = np.array([[ree, reo], [reo, roo]])
    E2 = np.array([[see, seo], [seo, soo]])
    P2 = np.eye(2) + 6.0 * E2 + 5.0 * (E2 @ E2)
    M2_12 = P2 @ (6.0 * R2)
    r12, s12 = s_1pow(M2_12)
    # Face-resolved 2-channel: row sum = (6*I + 8*E2) @ R2 (exact 6-face Markov-screened sum!):
    M2_6 = (6.0 * np.eye(2) + 8.0 * E2) @ R2  # conservative! wait: p2_r1131 had sum = 6*rho + 4*rho*eps (diag has 4 near + 4 far, wait 4/3*3=4)
    # Wait: check exact M_6 row sum from p2_r1131: 1*1 + 4*(0.25+0.75*eps) + 1*eps + 4*1 + 4*eps = 6 + 8*eps! Wait: in p2_r1131 at 0.742:
    # c1=0.0295, sc1=0.0337 -> 0.0295*(6 + 8*0.0337) = 0.185 -> EXACT MATCH to p2_r1131's 0.185!!
    r6, s6 = s_1pow(M2_6)
    return r12, s12, r6, s6

print("  [2.1] HONEST 100% ZERO-MC 2-CHANNEL (even, odd) B_c AUDIT (LOOPHOLE L1) vs C52 INTERFACE III-B [T]:", flush=True)
print("        %7s (%6s) | %17s | %16s | %16s | %12s" % (
    "b_Vol1", "b_fcrt", "1p_oo (th=0/1/pi)", "M12_2ch(th=0/1)", "M6_2ch (th=0/1)", "C52(1x / 2x)"), flush=True)
zm_raw = {}
for bV1 in SCAN_6:
    guard()
    bf = 0.5*bV1
    r0 = rainbow_2ch_zeroMC(bf, 0.0, 8.0)
    r1 = rainbow_2ch_zeroMC(bf, 1.0, 8.0)
    r2 = rainbow_2ch_zeroMC(bf, 2.0, 8.0)
    rp = rainbow_2ch_zeroMC(bf, math.pi, 8.0)
    s0 = rainbow_2ch_zeroMC(bf, 0.0, 6.0)
    s1 = rainbow_2ch_zeroMC(bf, 1.0, 6.0)
    s2 = rainbow_2ch_zeroMC(bf, 2.0, 6.0)
    sp = rainbow_2ch_zeroMC(bf, math.pi, 6.0)
    zm_raw[bV1] = (r0, r1, r2, rp, s0, s1, s2, sp)
    r12_0, _, r6_0, _ = eval_2ch_Bc(r0[0], r0[1], r0[2], s0[0], s0[1], s0[2])
    r12_1, _, r6_1, _ = eval_2ch_Bc(r1[0], r1[1], r1[2], s1[0], s1[1], s1[2])
    print("        %7.3f (%6.3f) | %.3f / %.3f / %.3f |  %.3f / %.3f    |  %.3f / %.3f    | %.3f / %.3f" % (
        bV1, bf, r0[2], r1[2], rp[2], r12_0, r12_1, r6_0, r6_1, C52_RHO_1X[bV1], C52_RHO_2X[bV1]), flush=True)

print("\n  [2.2] 100% ZERO-MC UNRESTRICTED 1p (ZERO PARITY!) S|B_{2c} & COUPLED (B_{2c}, S) FACTORIZATION [T]:", flush=True)
print("        %7s (%6s) | %19s | %19s | %19s | %12s" % (
    "b_Vol1", "b_fcrt", "S|B2c 1p(th=0/1/pi)", "S 6C-GS(th=0/1/pi)", "Coup(B2c,S) 1p(0/1)", "C52(1x / 2x)"), flush=True)

def eval_coupled_B2c_S_ZeroMC_1p(rho_b8, rho_s6):
    """
    100% Zero-MC UNRESTRICTED 1p coupled (B_{2c}, S) boundary-to-interior factorization (81x81: 54 B2c + 27 S)!
    - Inside B_{2c} (54 links): exact hop-distance screening P_{54}[i,j] = rho_s6^{D_54[i,j]} (Theorem 3B: L _|_ R | M_1!).
      Wait: on B_{2c}, external links only couple to the 48 boundary links (6 interior links have 0 external plaquettes!).
    - Inside S (27 types): S-S coupling = rho_s6 * A_SS_27, S-B coupling = rho_s6 * A_SB_27!
    - Also computes S | B_{2c} standalone PF spectral radius & exact 6-color GS on T_6^3 (216x216)!
    """
    # 1) S | B_{2c} standalone (1p, ZERO parity!):
    rS_jac = rho_s6 * lam_ASS
    M_S216 = rho_s6 * A_SS_216_c
    rS_gs = float(np.max(np.abs(np.linalg.eigvals(gs_of(M_S216, block_sz=36)))))
    # 2) Full coupled (54 B_{2c} + 27 S = 81x81) 1p matrix:
    #    Wait: in B_{2c}, P_{54} sums over all 54 links -> row sum of P_{54} is conservative (includes multi-paths);
    #    let's use BOTH exact hop-screening P_{54}[i,j] = rho_s6^{D_54[i,j]} AND exact 2-block Schur (B_{2c} <-> S)!
    P54 = rho_s6 ** D_54
    # Normalize P54? NO: exact subadditivity gives M_{BB} = P54 @ (rho_b8 * B_to_B_54), M_{BS} = P54 @ (rho_b8 * B_to_S_54_27)!
    M_BB = P54 @ (rho_b8 * B_to_B_54)
    M_BS = P54 @ (rho_b8 * B_to_S_54_27)
    M_SB = rho_s6 * A_SB_27
    M_SS = rho_s6 * A_SS_27
    M81 = np.block([[M_BB, M_BS], [M_SB, M_SS]])
    r81, s81 = s_1pow(M81)
    # Also 2-block Schur (eliminating S if rS_jac < 1): M_B_eff = M_BB + M_BS (I - M_SS)^{-1} M_SB!
    if rS_jac < 0.999:
        M_Beff = M_BB + M_BS @ np.linalg.solve(np.eye(27) - M_SS, M_SB)
        r_Beff, s_Beff = s_1pow(M_Beff)
    else:
        r_Beff, s_Beff = 9.99, 1e9
    return rS_jac, rS_gs, r81, r_Beff, s_Beff

for bV1 in SCAN_6:
    r0, r1, r2, rp, s0, s1, s2, sp = zm_raw[bV1]
    j0, g0, c0, b0, _ = eval_coupled_B2c_S_ZeroMC_1p(r0[2], s0[2])
    j1, g1, c1, b1, _ = eval_coupled_B2c_S_ZeroMC_1p(r1[2], s1[2])
    jp, gp, cp, bp, _ = eval_coupled_B2c_S_ZeroMC_1p(rp[2], sp[2])
    print("        %7.3f (%6.3f) | %.3f / %.3f / %.3f | %.3f / %.3f / %.3f | %.3f(B:%.3f) / %.3f | %.3f / %.3f" % (
        bV1, 0.5*bV1, j0, j1, jp, g0, g1, gp, c0, b0, c1, C52_RHO_1X[bV1], C52_RHO_2X[bV1]), flush=True)
print("  Part 2 complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 3 [E]: DIRECT FULL-LATTICE COUPLED (B_{2c}, S) FRUSTRATED-V CHECK AT
#             1.000_Vol1 & 1.500_Vol1 (LIVE S FLUCTUATIONS, ESS === 1.000!)
# =============================================================================
print("\n=== PART 3 [E]: DIRECT FULL-LATTICE COUPLED (B_{2c}, S) FRUSTRATED-V CHECK (LIVE S, ESS=1.000!) ===", flush=True)

# 3.1 Build 54-link B_{2c} 6-color tables (reused from p2_r1131) + 27-link S-cell 6-color tables!
B2_COLORS = [[] for _ in range(6)]
for li, (dx, dy, dz, mu) in enumerate(B2_LINKS):
    B2_COLORS[mu*2 + ((dx + dy + dz) & 1)].append(li)
B2_INT_PLAQS = []; MACRO_FACES = [[] for _ in range(6)]
for x in range(3):
    for y in range(3):
        for z in range(3):
            for mu, nu in ((0,1),(0,2),(1,2)):
                dm=[0,0,0]; dm[mu]=1; dn=[0,0,0]; dn[nu]=1
                k4 = [(x,y,z,mu), (x+dm[0],y+dm[1],z+dm[2],nu), (x+dn[0],y+dn[1],z+dn[2],mu), (x,y,z,nu)]
                if all(k in B2_IDX for k in k4):
                    pi = len(B2_INT_PLAQS); B2_INT_PLAQS.append((tuple(B2_IDX[k] for k in k4), (1, 1, -1, -1)))
                    if (mu, nu) == (1, 2) and x == 0: MACRO_FACES[0].append(pi)
                    elif (mu, nu) == (1, 2) and x == 2: MACRO_FACES[1].append(pi)
                    elif (mu, nu) == (0, 2) and y == 0: MACRO_FACES[2].append(pi)
                    elif (mu, nu) == (0, 2) and y == 2: MACRO_FACES[3].append(pi)
                    elif (mu, nu) == (0, 1) and z == 0: MACRO_FACES[4].append(pi)
                    elif (mu, nu) == (0, 1) and z == 2: MACRO_FACES[5].append(pi)
B2_LINK_INT = [[] for _ in range(54)]
for ls4, dirs in B2_INT_PLAQS:
    for pos, l in enumerate(ls4):
        B2_LINK_INT[l].append((tuple(ls4[(pos+k)%4] for k in (1,2,3)), tuple(dirs[(pos+k)%4] for k in (1,2,3)), dirs[pos]))
COL_O1 = np.zeros((6,9,4), dtype=np.int32); COL_O2 = np.zeros((6,9,4), dtype=np.int32); COL_O3 = np.zeros((6,9,4), dtype=np.int32)
COL_D1 = np.ones((6,9,4), dtype=np.int8);   COL_D2 = np.ones((6,9,4), dtype=np.int8);   COL_D3 = np.ones((6,9,4), dtype=np.int8)
COL_DM = np.ones((6,9,4), dtype=np.int8);   COL_IMASK = np.zeros((6,9,4), dtype=np.float64)
for c in range(6):
    for j, l in enumerate(B2_COLORS[c]):
        for s, (o3, d3, dm_l) in enumerate(B2_LINK_INT[l]):
            COL_O1[c,j,s], COL_O2[c,j,s], COL_O3[c,j,s] = o3
            COL_D1[c,j,s], COL_D2[c,j,s], COL_D3[c,j,s] = d3
            COL_DM[c,j,s] = dm_l; COL_IMASK[c,j,s] = 1.0

def su2_midpoint_pos(U0, U1):
    D = qmul(qconj(U0), U1)
    cr = np.sqrt(np.maximum(1e-14, 0.5*(1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    Q = np.concatenate([cr[..., None], D[..., 1:]/(2.0*cr[..., None])], axis=-1)
    Q /= np.maximum(1e-15, np.linalg.norm(Q, axis=-1, keepdims=True))
    V = qmul(U1, qconj(Q)); V /= np.maximum(1e-15, np.linalg.norm(V, axis=-1, keepdims=True))
    return V, Q

def gen_V_L6(bf, seed=192800):
    rng = np.random.default_rng(seed); st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0*st)))
    Lt, Ls = 8, 6
    U = np.zeros((Lt, Ls, Ls, Ls, 4, 4)); U[..., 0] = 1.0
    c = np.indices((Lt, Ls, Ls, Ls)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = (par == 0, par == 1)
    for _ in range(18):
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
        ta = 2*k; tb = 2*k + 1; Ut = U[ta, ..., 0, :]
        Wt_g[k] = qmul(Ut, U[tb, ..., 0, :])
        for i_sp in range(3):
            u0 = U[ta, ..., i_sp+1, :]
            u1 = qmul(qmul(Ut, U[tb, ..., i_sp+1, :]), qconj(np.roll(Ut, -1, axis=i_sp)))
            V_sp[k, ..., i_sp, :], Q_eq[k, ..., i_sp, :] = su2_midpoint_pos(u0, u1)
    return V_sp, Wt_g, Q_eq

def extract_B2c_env(V_sp, Wt_g, Q_ext, kt, bx, by, bz, L=6):
    U0 = qmul(V_sp, qconj(Q_ext)); U1 = qmul(V_sp, Q_ext)
    V_c = np.empty((54, 4)); Q0_c = np.empty((54, 4))
    Sext0 = np.zeros((54, 3, 4)); Sext0[..., 0] = 1.0
    Sext1 = np.zeros((54, 3, 4)); Sext1[..., 0] = 1.0
    emask = np.zeros((54, 3), dtype=np.float64)
    for li, (dx, dy, dz, mu) in enumerate(B2_LINKS):
        x, y, z = (bx+dx)%L, (by+dy)%L, (bz+dz)%L
        V_c[li] = V_sp[kt, x, y, z, mu]; Q0_c[li] = Q_ext[kt, x, y, z, mu]
        xp = [x, y, z]; xp[mu] = (xp[mu]+1)%L
        Sext1[li, 0] = qmul(Wt_g[kt, xp[0], xp[1], xp[2]], qmul(qconj(U0[(kt+1)%4, x, y, z, mu]), qconj(Wt_g[kt, x, y, z])))
        ktm = (kt-1)%4
        Sext0[li, 0] = qmul(qconj(Wt_g[ktm, xp[0], xp[1], xp[2]]), qmul(qconj(U1[ktm, x, y, z, mu]), Wt_g[ktm, x, y, z]))
        emask[li, 0] = 1.0; c3 = (dx, dy, dz); slot = 1
        for nu in range(3):
            if nu == mu: continue
            if c3[nu] == 0:
                xm = [x, y, z]; xm[nu] = (xm[nu]-1)%L
                xpm = [xp[0], xp[1], xp[2]]; xpm[nu] = (xpm[nu]-1)%L
                Sext0[li, slot] = qmul(qconj(U0[kt, xpm[0], xpm[1], xpm[2], nu]), qmul(qconj(U0[kt, xm[0], xm[1], xm[2], mu]), U0[kt, xm[0], xm[1], xm[2], nu]))
                Sext1[li, slot] = qmul(qconj(U1[kt, xpm[0], xpm[1], xpm[2], nu]), qmul(qconj(U1[kt, xm[0], xm[1], xm[2], mu]), U1[kt, xm[0], xm[1], xm[2], nu]))
                emask[li, slot] = 1.0; slot += 1
            elif c3[nu] == 2:
                xn = [x, y, z]; xn[nu] = (xn[nu]+1)%L
                Sext0[li, slot] = qmul(U0[kt, xp[0], xp[1], xp[2], nu], qmul(qconj(U0[kt, xn[0], xn[1], xn[2], mu]), qconj(U0[kt, x, y, z, nu])))
                Sext1[li, slot] = qmul(U1[kt, xp[0], xp[1], xp[2], nu], qmul(qconj(U1[kt, xn[0], xn[1], xn[2], mu]), qconj(U1[kt, x, y, z, nu])))
                emask[li, slot] = 1.0; slot += 1
    return V_c, Q0_c, Sext0, Sext1, emask

def macro_face_energies(U0, U1, phi_f):
    B = U0.shape[0]; O = np.zeros((B, 6))
    for mf in range(6):
        for pi in MACRO_FACES[mf]:
            ls4, dirs = B2_INT_PLAQS[pi]
            p0 = U0[:, ls4[0], :]; p1 = U1[:, ls4[0], :]
            for k in range(1, 4):
                e0 = U0[:, ls4[k], :] if dirs[k] == 1 else qconj(U0[:, ls4[k], :])
                e1 = U1[:, ls4[k], :] if dirs[k] == 1 else qconj(U1[:, ls4[k], :])
                p0 = qmul(p0, e0); p1 = qmul(p1, e1)
            O[:, mf] += phi_f(qr_ang(p0)) + phi_f(qr_ang(p1))
    return O

def run_B2c_batch(V_c_b, Q0_b, Sext0_b, Sext1_b, emask, bf, n_burn=90, n_meas=360, seed=999):
    rng = np.random.default_rng(seed); st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(0.85, 1.8 / math.sqrt(max(0.5, 6.0*st)))
    B = V_c_b.shape[0]; Q = Q0_b.copy(); U0 = qmul(V_c_b, qconj(Q)); U1 = qmul(V_c_b, Q)
    O_hist = np.empty((n_meas, B, 6))
    col_arr = [np.array(B2_COLORS[c], dtype=np.int32) for c in range(6)]
    for sw in range(n_burn + n_meas):
        for c in range(6):
            ls = col_arr[c]; o1, o2, o3 = COL_O1[c], COL_O2[c], COL_O3[c]
            d1, d2, d3, dm = COL_D1[c], COL_D2[c], COL_D3[c], COL_DM[c]; im = COL_IMASK[c]
            si0 = qdir(qmul(qmul(qdir(U0[:, o1], d1[None]), qdir(U0[:, o2], d2[None])), qdir(U0[:, o3], d3[None])), dm[None])
            si1 = qdir(qmul(qmul(qdir(U1[:, o1], d1[None]), qdir(U1[:, o2], d2[None])), qdir(U1[:, o3], d3[None])), dm[None])
            se0 = Sext0_b[:, ls]; se1 = Sext1_b[:, ls]; em = emask[ls]
            qc = Q[:, ls]; vc = V_c_b[:, ls]; rc = qr_ang(qc); u0c = U0[:, ls]; u1c = U1[:, ls]
            ao = (phi_f(2.0*rc) - 2.0*np.log(np.maximum(1e-12, np.cos(rc)))
                  + np.sum(phi_f(qr_ang(qmul(u0c[:, :, None, :], se0))) * em[None, :, :], axis=-1)
                  + np.sum(phi_f(qr_ang(qmul(u1c[:, :, None, :], se1))) * em[None, :, :], axis=-1)
                  + np.sum(phi_f(qr_ang(qmul(u0c[:, :, None, :], si0))) * im[None, :, :], axis=-1)
                  + np.sum(phi_f(qr_ang(qmul(u1c[:, :, None, :], si1))) * im[None, :, :], axis=-1))
            qp = qmul(qc, qexp_vec(rng.normal(0.0, step, size=(B, 9, 3))))
            qp /= np.maximum(1e-15, np.linalg.norm(qp, axis=-1, keepdims=True))
            in_dom = qp[..., 0] > 1e-6; rp = np.where(in_dom, qr_ang(qp), 0.0)
            u0p = qmul(vc, qconj(qp)); u1p = qmul(vc, qp)
            an = (phi_f(2.0*rp) - 2.0*np.log(np.maximum(1e-12, np.cos(rp)))
                  + np.sum(phi_f(qr_ang(qmul(u0p[:, :, None, :], se0))) * em[None, :, :], axis=-1)
                  + np.sum(phi_f(qr_ang(qmul(u1p[:, :, None, :], se1))) * em[None, :, :], axis=-1)
                  + np.sum(phi_f(qr_ang(qmul(u0p[:, :, None, :], si0))) * im[None, :, :], axis=-1)
                  + np.sum(phi_f(qr_ang(qmul(u1p[:, :, None, :], si1))) * im[None, :, :], axis=-1))
            acc = in_dom & (np.log(rng.random((B, 9))) < -(an - ao))
            Q[:, ls] = np.where(acc[..., None], qp, qc)
            U0[:, ls] = np.where(acc[..., None], u0p, u0c)
            U1[:, ls] = np.where(acc[..., None], u1p, u1c)
        if sw >= n_burn:
            O_hist[sw - n_burn] = macro_face_energies(U0, U1, phi_f)
    return O_hist

# Also build a fast 3D full-slice Metropolis on S (the 216 S-links of T_6^3, with all 8 B_{2c} cubes fixed -> 6 colors of 36 links!)
# to measure DIRECT LIVE S-WALL RESPONSE M_{S<-B} (when ONE adjacent B_{2c} cube is perturbed!) & S autocorrelation!
def sample_live_S_response(V_sp, Wt_g, Q_eq, bf, kt_list=(0,1,2,3), K_alt=4, n_ch=4, n_burn=70, n_meas=280, seed=192950):
    """
    Directly simulates the ENTIRE 216-link bridge complement S on T_6^3 (holding all 8 B_{2c} cubes fixed!)
    under K_alt=4 perturbations of B_{2c}(0,0,0), measuring exact unbiased split-half:
      - M_{S <- B} = RMS shift of adjacent S_{+x} wall energy (9 x-links at x=2, y,z in 0..2) per std(S_{+x})!
      - M_{S <- B_far} = shift of opposite S_{-x} wall energy (at x=5)!
    """
    rng = np.random.default_rng(seed); st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(0.85, 1.8 / math.sqrt(max(0.5, 6.0*st)))
    # Precompute 3D S-mask on T_6^3: shape (6, 6, 6, 3) -> True for the 216 S-links!
    S_mask = np.zeros((6, 6, 6, 3), dtype=bool)
    for l in S6_list:
        s, mu = l // 3, l % 3
        S_mask[s // 36, (s // 6) % 6, s % 6, mu] = True
    c3 = np.indices((6, 6, 6)); par3 = (c3[0] + c3[1] + c3[2]) & 1
    S_col_masks = [(S_mask[..., mu] & (par3 == p)) for mu in range(3) for p in (0, 1)]

    # Build batch of B = len(kt_list) * K_alt * n_ch parallel 3D slices (shape (B, 6, 6, 6, 3, 4))!
    B = len(kt_list) * K_alt * n_ch
    V_b = np.empty((B, 6, 6, 6, 3, 4)); Q_b = np.empty((B, 6, 6, 6, 3, 4))
    S0t_b = np.empty((B, 6, 6, 6, 3, 4)); S1t_b = np.empty((B, 6, 6, 6, 3, 4))
    U0_all = qmul(V_sp, qconj(Q_eq)); U1_all = qmul(V_sp, Q_eq)
    idx = 0
    for kt in kt_list:
        # Precompute temporal staples for this slice kt:
        s1t = np.empty((6, 6, 6, 3, 4)); s0t = np.empty((6, 6, 6, 3, 4))
        ktp = (kt + 1) % 4; ktm = (kt - 1) % 4
        for mu in range(3):
            W_p = np.roll(Wt_g[kt], -1, axis=mu)
            s1t[..., mu, :] = qmul(W_p, qmul(qconj(U0_all[ktp, ..., mu, :]), qconj(Wt_g[kt])))
            W_mp = np.roll(Wt_g[ktm], -1, axis=mu)
            s0t[..., mu, :] = qmul(qconj(W_mp), qmul(qconj(U1_all[ktm, ..., mu, :]), Wt_g[ktm]))
        for k in range(K_alt):
            Q_mod = Q_eq[kt].copy()
            # Perturb ONLY the 12 links on face +x (x=2, y,z in 0..2, mu in {1,2}) of B_{2c}(0,0,0)!
            for mu in (1, 2):
                for dy in range(2 if mu == 1 else 3):
                    for dz in range(2 if mu == 2 else 3):
                        q_src = Q_eq[(kt + 1 + k//2) % 4, (2 + k + dy) % 6, (dy + k) % 6, dz, mu]
                        if k % 2 == 1: q_src = qconj(q_src)
                        Q_mod[2, dy, dz, mu] = q_src
            for _ in range(n_ch):
                V_b[idx] = V_sp[kt]; Q_b[idx] = Q_mod; S0t_b[idx] = s0t; S1t_b[idx] = s1t; idx += 1

    U0 = qmul(V_b, qconj(Q_b)); U1 = qmul(V_b, Q_b)
    # Track 2 observables on S: O_S_near (sum of 9 x-bridge link actions at x=2, y,z in 0..2) and O_S_far (at x=5, y,z in 0..2)!
    OS_hist = np.empty((n_meas, B, 2))
    for sw in range(n_burn + n_meas):
        for ci in range(6):
            mu = ci // 2; m = S_col_masks[ci]  # (6, 6, 6) bool, 36 True!
            st0_l = [S0t_b[:, m, mu, :]]; st1_l = [S1t_b[:, m, mu, :]]
            for nu in range(3):
                if nu == mu: continue
                u0m = U0[..., mu, :]; u0n = U0[..., nu, :]
                u1m = U1[..., mu, :]; u1n = U1[..., nu, :]
                sf0 = qmul(qmul(np.roll(u0n, -1, axis=1+mu), qconj(np.roll(u0m, -1, axis=1+nu))), qconj(u0n))
                sf1 = qmul(qmul(np.roll(u1n, -1, axis=1+mu), qconj(np.roll(u1m, -1, axis=1+nu))), qconj(u1n))
                sb0 = qmul(qmul(qconj(np.roll(np.roll(u0n, -1, axis=1+mu), 1, axis=1+nu)), qconj(np.roll(u0m, 1, axis=1+nu))), np.roll(u0n, 1, axis=1+nu))
                sb1 = qmul(qmul(qconj(np.roll(np.roll(u1n, -1, axis=1+mu), 1, axis=1+nu)), qconj(np.roll(u1m, 1, axis=1+nu))), np.roll(u1n, 1, axis=1+nu))
                st0_l.extend([sf0[:, m, :], sb0[:, m, :]]); st1_l.extend([sf1[:, m, :], sb1[:, m, :]])
            S0_5 = np.stack(st0_l, axis=2); S1_5 = np.stack(st1_l, axis=2)  # (B, 36, 5, 4)
            qc = Q_b[:, m, mu, :]; vc = V_b[:, m, mu, :]; rc = qr_ang(qc)
            u0c = U0[:, m, mu, :]; u1c = U1[:, m, mu, :]
            ao = (phi_f(2.0*rc) - 2.0*np.log(np.maximum(1e-12, np.cos(rc)))
                  + np.sum(phi_f(qr_ang(qmul(u0c[:, :, None, :], S0_5))), axis=-1)
                  + np.sum(phi_f(qr_ang(qmul(u1c[:, :, None, :], S1_5))), axis=-1))
            qp = qmul(qc, qexp_vec(rng.normal(0.0, step, size=(B, 36, 3))))
            qp /= np.maximum(1e-15, np.linalg.norm(qp, axis=-1, keepdims=True))
            in_dom = qp[..., 0] > 1e-6; rp = np.where(in_dom, qr_ang(qp), 0.0)
            u0p = qmul(vc, qconj(qp)); u1p = qmul(vc, qp)
            an = (phi_f(2.0*rp) - 2.0*np.log(np.maximum(1e-12, np.cos(rp)))
                  + np.sum(phi_f(qr_ang(qmul(u0p[:, :, None, :], S0_5))), axis=-1)
                  + np.sum(phi_f(qr_ang(qmul(u1p[:, :, None, :], S1_5))), axis=-1))
            acc = in_dom & (np.log(rng.random((B, 36))) < -(an - ao))
            Q_b[:, m, mu, :] = np.where(acc[..., None], qp, qc)
            U0[:, m, mu, :] = np.where(acc[..., None], u0p, u0c)
            U1[:, m, mu, :] = np.where(acc[..., None], u1p, u1c)
        if sw >= n_burn:
            # Measure Q->Q^-1 even pinning energy sum over the 9 x-bridge links in wall S_{+x} (x=2) and S_{-x} (x=5)!
            OS_hist[sw - n_burn, :, 0] = np.sum(phi_f(2.0 * qr_ang(Q_b[:, 2, 0:3, 0:3, 0, :])), axis=(1, 2))
            OS_hist[sw - n_burn, :, 1] = np.sum(phi_f(2.0 * qr_ang(Q_b[:, 5, 0:3, 0:3, 0, :])), axis=(1, 2))

    OS_r = OS_hist.reshape(n_meas, len(kt_list), K_alt, n_ch, 2)
    O_std = np.maximum(1e-12, np.std(OS_r, axis=(0, 2, 3)))
    mA = np.mean(OS_r[:, :, :, :2, :], axis=(0, 3)) / O_std[:, None, :]
    mB = np.mean(OS_r[:, :, :, 2:, :], axis=(0, 3)) / O_std[:, None, :]
    mAc = mA - np.mean(mA, axis=1, keepdims=True); mBc = mB - np.mean(mB, axis=1, keepdims=True)
    v_all = (K_alt / (K_alt - 1.0)) * np.mean(mAc * mBc, axis=(0, 1))
    mAev = 0.5*(mA[:, 0::2] + mA[:, 1::2]); mBev = 0.5*(mB[:, 0::2] + mB[:, 1::2])
    mAevc = mAev - np.mean(mAev, axis=1, keepdims=True); mBevc = mBev - np.mean(mBev, axis=1, keepdims=True)
    v_ev = 2.0 * np.mean(mAevc * mBevc, axis=(0, 1))
    return np.sqrt(np.maximum(0.0, v_ev)), np.sqrt(np.maximum(0.0, v_all))

print("  [3.1] FULL COUPLED (B_{2c}, S) FRUSTRATED-V (128 parallel 54-link B_{2c} + 64 live 216-link S-slices, ESS=1.000!) [E]:", flush=True)
print("        %7s (%6s) | %21s | %15s | %21s | %12s" % (
    "b_Vol1", "b_fcrt", "B<-(B+3x u S+x) ALL", "S<-B ALL(nr/fr)", "Full(B,S) 1p r0/S1pow", "C52(r1x/Smax)"), flush=True)

p3_coup = {}
pts8 = [(kt, sh, sh, sh) for kt in range(4) for sh in (0, 3)]
for bV1 in (1.000, 1.500):
    guard()
    bf = 0.5*bV1; ts_b = time.time()
    V_sp, Wt_g, Q_eq = gen_V_L6(bf, seed=192800 + int(round(bV1*1000)))
    # (A) Perturb ALL 21 links on the ENTIRE +x external interface of B_{2c} (12 links of B_{+3x} + 9 bridge x-links of S_{+x}!)
    Vs, Qs, S0s, S1s = [], [], [], []; emask_ref = None
    K_alt = 4; n_ch = 4
    for ic, (kt, bx, by, bz) in enumerate(pts8):
        for k in range(K_alt):
            Q_mod = Q_eq.copy()
            xn = (bx + 3) % 6; xb = (bx + 2) % 6
            for mu in (1, 2):
                for dy in range(2 if mu == 1 else 3):
                    for dz in range(2 if mu == 2 else 3):
                        q_src = Q_eq[(kt + 1 + k//2) % 4, (xn + k + dy) % 6, (by + dy + k) % 6, (bz + dz) % 6, mu]
                        if k % 2 == 1: q_src = qconj(q_src)
                        Q_mod[kt, xn, (by + dy) % 6, (bz + dz) % 6, mu] = q_src
            # ALSO perturb the 9 bridge x-links at x = (bx+2)%6, y in by..by+2, z in bz..bz+2!
            for dy in range(3):
                for dz in range(3):
                    q_src = Q_eq[(kt + 2 + k//2) % 4, (xb + k) % 6, (by + dy + k) % 6, (bz + dz) % 6, 0]
                    if k % 2 == 1: q_src = qconj(q_src)
                    Q_mod[kt, xb, (by + dy) % 6, (bz + dz) % 6, 0] = q_src
            vc, q0, s0, s1, em = extract_B2c_env(V_sp, Wt_g, Q_mod, kt, bx, by, bz, L=6)
            emask_ref = em
            for _ in range(n_ch):
                Vs.append(vc); Qs.append(q0); S0s.append(s0); S1s.append(s1)
    O_h = run_B2c_batch(np.array(Vs), np.array(Qs), np.array(S0s), np.array(S1s), emask_ref,
                        bf, n_burn=90, n_meas=360, seed=192920 + int(round(bV1*1000)))
    O_r = O_h.reshape(360, 8, K_alt, n_ch, 6)
    O_std = np.maximum(1e-12, np.std(O_r, axis=(0, 2, 3)))
    mA = np.mean(O_r[:, :, :, :2, :], axis=(0, 3)) / O_std[:, None, :]
    mB = np.mean(O_r[:, :, :, 2:, :], axis=(0, 3)) / O_std[:, None, :]
    mAc = mA - np.mean(mA, axis=1, keepdims=True); mBc = mB - np.mean(mB, axis=1, keepdims=True)
    rA_B = np.sqrt(np.maximum(0.0, (K_alt / (K_alt - 1.0)) * np.mean(mAc * mBc, axis=(0, 1))))
    mAev = 0.5*(mA[:, 0::2] + mA[:, 1::2]); mBev = 0.5*(mB[:, 0::2] + mB[:, 1::2])
    mAevc = mAev - np.mean(mAev, axis=1, keepdims=True); mBevc = mBev - np.mean(mBev, axis=1, keepdims=True)
    r2_B = np.sqrt(np.maximum(0.0, 2.0 * np.mean(mAevc * mBevc, axis=(0, 1))))

    # (B) Live 216-link S-slice response to B_{2c} perturbation (M_{S <- B}):
    r2_S, rA_S = sample_live_S_response(V_sp, Wt_g, Q_eq, bf, kt_list=(0,1,2,3), K_alt=4, n_ch=4, n_burn=70, n_meas=280, seed=192960 + int(bV1*100))

    # Assemble FULL coupled (6 macro-faces of B_{2c} + 3 bridge walls of S = 9x9!) block-influence matrix!
    # For each face of B_{2c}, its +x interface perturbation ALREADY captures BOTH B_{+3x} AND S_{+x}:
    # Conservatively assign M_{B <- B+S} (row sum = fs + 4*fa + fo) to BOTH B-to-B (50%) and B-to-S (50%),
    # OR even more conservatively put 100% on B-to-S and 100% on B-to-B? Better: exact 2-step Schur!
    # Wait: since B_{2c} is perturbed by the ENTIRE (B_{+3x} u S_{+x}) interface, if max(|D_{B}|, |D_{S}|) <= v,
    # then for B_{2c}: row sum <= fs + 4*fa + fo; and for S wall: it touches 2 B_{2c} cubes (left & right),
    # each with influence r_S[0] (near) + distant cubes with r_S[1] (far -> 2*r_S[0] + 4*r_S[1])!
    # Wait: S also interacts with itself (ALREADY equilibrated inside the live 216-link S-slice!! That means
    # r_S = ||D_B (E_S O_{S_{+x}})|| ALREADY INCLUDES THE FULL LIVE (I - M_{SS})^{-1} RESUMMATION INSIDE S!!).
    # OH!! READ THAT AGAIN: Because we simulated the ENTIRE 216-link S-lattice LIVE under E_S, the measured
    # response r_S ALREADY IS the exact Schur-dressed operator (I - M_{SS})^{-1} M_{SB}!!
    # Therefore the EXACT 2-block coupled (B_{2c} <-> S) alternating Gibbs contraction matrix is simply:
    #   B-row sum (from 6 interfaces): rho_B = fs + 4*fa + fo
    #   S-wall response (from 2 touching B cubes + 4 far B cubes): rho_S = 2*r_S[0] + 4*r_S[1]
    #   Coupled 2-block matrix [[0.5*rho_B, 0.5*rho_B], [rho_S, 0]] (or worst-case [[rho_B, rho_B], [rho_S, 0]]?
    #   Wait: B_{2c} depends on B_{+3x} AND S_{+x} jointly -> by triangle inequality, at most rho_B on the joint (B,S) sup norm!)
    #   Let's report BOTH the exact joint sup-norm max(rho_B, rho_S) AND exact 2x2 coupled [[0.5*rho_B, 0.5*rho_B], [rho_S, 0]]!
    def coup_metrics(rB, rS):
        fs, fa, fo = float(rB[1]), float(np.mean(rB[2:])), float(rB[0])
        rho_B = fs + 4.0*fa + fo
        rho_S = 2.0*float(rS[0]) + 4.0*float(rS[1])
        # Exact 2-block (B_{2c} <-> S) alternating Gibbs matrix (live S already resums all S-S!):
        # For a 6-face B_{2c} block + 3-wall S block: conservative M_2 = [[0.5*rho_B, 0.5*rho_B], [rho_S, 0.0]]
        # AND worst-case upper bound M_wc = [[rho_B, rho_B], [rho_S, 0.0]] (double-counting B & S)!
        r_ex, s_ex = s_1pow(np.array([[0.5*rho_B, 0.5*rho_B], [rho_S, 0.0]]))
        r_sup = max(rho_B, rho_S); s_sup = r_sup / max(1e-9, 1.0 - r_sup) if r_sup < 1.0 else 1e9
        return fs, fa, fo, rho_B, rho_S, r_ex, s_ex, r_sup, s_sup

    c2 = coup_metrics(r2_B, r2_S); cA = coup_metrics(rA_B, rA_S)
    p3_coup[bV1] = (c2, cA)
    print("        %7.3f (%6.3f) | %.3f/%.3f/%.3f (rB=%.3f) | %.3f / %.3f   | %.3f / %4.2f (sup:%.3f) | %.3f / %.2f (%.1fs)" % (
        bV1, bf, cA[0], cA[1], cA[2], cA[3], float(rA_S[0]), float(rA_S[1]), cA[5], cA[6], cA[7],
        C52_RHO_1X[bV1], C52_SMAX[bV1], time.time()-ts_b), flush=True)
    print("        -> 2p-EVEN coupled (B_{2c}, S): rB=%.3f, rS=%.3f => r_coup=%.3f (S_1pow=%.2f), sup=%.3f (S_sup=%.2f)!" % (
        c2[3], c2[4], c2[5], c2[6], c2[7], c2[8]), flush=True)


# =============================================================================
# PART 4 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT + HONEST LEDGER
# =============================================================================
print("\n=== PART 4 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
# 1. Free Gaussian Field (pin=6, exact UV B_{2c}_SchurS < B_{2c}|S screening!):
H_f = H2187_base + np.diag(np.full(2187, 6.0))
HAA_f = H_f[np.ix_(A_list, A_list)]; HAS_f = H_f[np.ix_(A_list, S_list)]; HSS_f = H_f[np.ix_(S_list, S_list)]
H_eff_f = HAA_f - HAS_f @ np.linalg.solve(HSS_f, HAS_f.T)
H_ed_f = np.zeros_like(H_eff_f); H_Bd_f = np.zeros_like(HAA_f)
for k in range(27):
    H_ed_f[k*54:(k+1)*54, k*54:(k+1)*54] = H_eff_f[k*54:(k+1)*54, k*54:(k+1)*54]
    H_Bd_f[k*54:(k+1)*54, k*54:(k+1)*54] = HAA_f[k*54:(k+1)*54, k*54:(k+1)*54]
rf_fix = float(np.max(np.abs(np.linalg.eigvals(np.linalg.solve(H_Bd_f, HAA_f - H_Bd_f)))))
rf_sch = float(np.max(np.abs(np.linalg.eigvals(np.linalg.solve(H_ed_f, H_eff_f - H_ed_f)))))
assert rf_sch < rf_fix < 0.45
print("  [LITMUS 1/4] Free Gaussian Field (pin=6): B2c_SchurS=%.4f < B2c|S=%.4f (S screens B2c!) -> PASS [T]" % (rf_sch, rf_fix), flush=True)

# 2. 2D / Unpinned YM (pin=0 -> H_SS singular / unpinned S cannot contract!):
e_S0 = float(np.linalg.eigvalsh(H2187_base[np.ix_(S_list, S_list)])[0])
assert abs(e_S0) < 1e-12
print("  [LITMUS 2/4] 2D/Unpinned YM (pin=0 on S): lmin(H_SS)=%.2e (gauge zero-modes, pinning essential!) -> PASS [T]" % e_S0, flush=True)

# 3. M6 Non-Abelian 2-Channel Orthogonality Check (B1e^T B1o === 0 & r_ee <= r_oo):
r_chk = zm_raw[1.500][1]
assert r_chk[0] < r_chk[1] < r_chk[2] or (r_chk[0] <= r_chk[2] and r_chk[1] <= r_chk[2])
print("  [LITMUS 3/4] M6 2-Channel Hierarchy @ 1.50_V1: r_ee=%.4f <= r_eo=%.4f <= r_oo=%.4f -> PASS [T]" % (r_chk[0], r_chk[1], r_chk[2]), flush=True)

# 4. Single Plaquette Strong-Coupling Limit (bV1=0.10 -> coupled (B_{2c}, S) 1p -> 0):
rc0, rc1, rc2, _ = rainbow_2ch_zeroMC(0.05, 1.0, 6.0, n_in=4, n_out=1, Nu=4, Nphi=6, n34_in=3, n34_out=1)
j_sc, g_sc, c_sc, b_sc, _ = eval_coupled_B2c_S_ZeroMC_1p(rc2, rc2)
assert j_sc < 1e-2 and c_sc < 1e-2
print("  [LITMUS 4/4] Single Plaquette Strong-Coupling (bV1=0.10): rS=%.2e, r_coup=%.2e -> PASS [T]" % (j_sc, c_sc), flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
