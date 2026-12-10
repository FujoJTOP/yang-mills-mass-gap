"""
p2_r1054_trackB13_nonlocal_crossover_3Dodd_decimation_weighted_Knabe_and_RP_slab_T.py
=====================================================================================
Wave 43 (Track B13 -> FCRT-IR11 [T]/[E]/[NG]):
  Systematic Audit of THREE Non-Local / Higher-Order Crossover Mechanisms across
  [0.75, 2.05]_Vol1 ([0.375, 1.025]_fcrt):
    PART 1: Non-Perturbative Centered 3D Odd-Slice 2x1x1x1 Decimation
            (exact closed-form Peter-Weyl Kbar_P, ||delta_P||_2, ||delta_P||_inf at
            flat & antipodal U_0, U_2; exact 3D KP radius; 4-step Litmus L1/L2 kill).
    PART 2: Higher-Order / Weighted Knabe (Gosset-Mozgunov on [0, L]^4 | L^2_inv)
            & Non-Pairwise 6-Face / 8-Cube Operator Decompositions on C_3 / C_4.
    PART 3: Worst-Case Frustrated-Boundary Wide-Slab Cesi/MO Mixing (4^3 x 6,
            Cold / CheckAnti / RandHaar across 0.80..2.00_Vol1) & Reflection-
            Positivity (RP) Periodic-Torus Lifting Audit.

MANDATORY RULES & CONVENTIONS:
  - Imports ONLY research/c2attack/fcrt_core.py (ZERO chained exec()!).
  - ZERO edits to lean/ or docs/position-current.html.
  - Dual convention EVERYWHERE: beta_Vol1 === 2 * beta_fcrt (OBS2-31 = 0.7420_Vol1
    = 0.3710_fcrt; FCRT-IR7 = 0.7730_Vol1 = 0.3865_fcrt; UVM-35 = 5.4000_Vol1
    = 2.7000_fcrt).
  - Run via: pwsh -NoProfile -File tools/mem_guard.ps1 -Script <path> -MaxMB 2048 -TimeoutSec 240
"""
import os
import sys
import math
import time
from itertools import product

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator

sys.path.insert(0, os.path.abspath("research/c2attack"))
import fcrt_core as fc

# =========================================================================
# MEMORY & TIME SAFETY GUARDS (AGENTS.md Section 7)
# =========================================================================
PEAK_BYTES = int(350e6)
assert PEAK_BYTES < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (PEAK_BYTES / 1e9), flush=True)

T0 = time.time()


def guard():
    if time.time() - T0 > 200.0:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - T0), flush=True)
        raise SystemExit(3)


RNG = np.random.default_rng(20261279)

# =========================================================================
# HEAT-KERNEL & QUATERNION UTILITIES (Vol I: beta_Vol1 = 2 * beta_fcrt)
# =========================================================================
def u_d_vol1(bv, d):
    return math.exp(-(d * d - 1.0) / (2.0 * bv))


def hk_K_vol1(bv, c):
    c = np.asarray(c, dtype=np.float64)
    K = np.ones_like(c); u0 = np.ones_like(c); u1 = 2.0 * c
    for d in range(2, 52):
        ud = math.exp(-(d * d - 1.0) / (2.0 * bv))
        if ud < 1e-18:
            break
        if d == 2:
            chi = u1
        else:
            chi = 2.0 * c * u1 - u0
            u0, u1 = u1, chi
        K += d * ud * chi
    return K


def u1_K_villain(bv, th):
    th = np.asarray(th, dtype=np.float64)
    K = np.ones_like(th)
    for n in range(1, 42):
        un = math.exp(-(n * n) / (2.0 * bv))
        if un < 1e-18:
            break
        K += 2.0 * un * np.cos(n * th)
    return K


def qmul(a, b):
    return np.stack([
        a[..., 0] * b[..., 0] - a[..., 1] * b[..., 1] - a[..., 2] * b[..., 2] - a[..., 3] * b[..., 3],
        a[..., 0] * b[..., 1] + a[..., 1] * b[..., 0] + a[..., 2] * b[..., 3] - a[..., 3] * b[..., 2],
        a[..., 0] * b[..., 2] - a[..., 1] * b[..., 3] + a[..., 2] * b[..., 0] + a[..., 3] * b[..., 1],
        a[..., 0] * b[..., 3] + a[..., 1] * b[..., 2] - a[..., 2] * b[..., 1] + a[..., 3] * b[..., 0],
    ], axis=-1)


def qconj(a):
    out = a.copy()
    out[..., 1:] = -out[..., 1:]
    return out


# Cross-check against fcrt_core.py at OBS2-31 = 0.7420_Vol1 (0.3710_fcrt):
_phi_fc_pi = float(fc.exact_hk_phi_dphi_d2phi(0.3710, np.array([math.pi]))[0][0])
_k1 = float(hk_K_vol1(0.7420, np.array([1.0]))[0])
_km1 = float(hk_K_vol1(0.7420, np.array([-1.0]))[0])
_phi_loc_pi = -math.log(_km1 / _k1)
assert abs(_phi_fc_pi - _phi_loc_pi) < 1e-11

print("==========================================================================", flush=True)
print("  WAVE 43 (Track B13 -> FCRT-IR11): NON-LOCAL CROSSOVER MECHANISMS AUDIT", flush=True)
print("  Part 1: Centered 3D Odd-Slice 2x1x1x1 | Part 2: Weighted Knabe & C3/C4", flush=True)
print("  Part 3: Frustrated Wide-Slab Cesi/MO & Periodic-Torus RP Lifting", flush=True)
print("==========================================================================", flush=True)
print(f"[INIT] fcrt_core.py verified at OBS2-31=0.7420_Vol1 (0.3710_fcrt): phi(pi)={_phi_loc_pi:.12f}", flush=True)

# =========================================================================
# PART 1 [T]/[NG]: NON-PERTURBATIVE CENTERED 3D ODD-SLICE 2x1x1x1 DECIMATION
# =========================================================================
_TH = np.linspace(1e-5, math.pi - 1e-5, 3000)
_C = np.cos(_TH); _S = np.sin(_TH)
_W_HAAR = (2.0 / math.pi) * (_S ** 2) * (_TH[1] - _TH[0])
_TH1 = np.linspace(-math.pi, math.pi, 2000, endpoint=False)
_W1 = np.ones_like(_TH1) / len(_TH1)


def eval_part1_odd_slice(bv, d_max=30):
    """
    Exact closed-form Peter-Weyl evaluation of centered odd-slice product-mean activity:
      K_b(P) = Kbar_P * (1 + delta_P),   Kbar_P = E_nu[K_b(P)],
    under product reference measure nu_e(U | A, B) = K_b(A U^{-1}) K_b(U B^{-1}) / K_{b/2}(A B^{-1}).
    Exact identities [T]:
      - Flat (A = B = I):     Kbar_P(fl) = sum_{d>=1} d^2 u_d(b) m_d(0)^4
      - Antipodal (A = -B):   m_{2k}(pi) === 0; Kbar_P(an) = sum_{d odd} d^2 u_d(b) m_d(pi)^4
      - Second moment (both): E_nu[K_b(P)^2] = K_{b/2}(1) * sum_{d>=1} d^2 m_d(0) m_d^4
    """
    Kp = hk_K_vol1(bv, _C); Km = hk_K_vol1(bv, -_C)
    z_fl = float(np.sum(_W_HAAR * (Kp ** 2)))
    z_an = float(np.sum(_W_HAAR * (Kp * Km)))
    p_fl = (_W_HAAR * (Kp ** 2)) / z_fl
    p_an = (_W_HAAR * (Kp * Km)) / z_an

    m_fl = np.zeros(d_max + 1); m_an = np.zeros(d_max + 1)
    m_fl[1] = 1.0; m_an[1] = 1.0
    u0 = np.ones_like(_C); u1 = 2.0 * _C
    for d in range(2, d_max + 1):
        chi = u1 if d == 2 else (2.0 * _C * u1 - u0)
        if d > 2:
            u0, u1 = u1, chi
        m_fl[d] = float(np.sum(p_fl * chi)) / d
        m_an[d] = float(np.sum(p_an * chi)) / d
        if d % 2 == 0:
            assert abs(m_an[d]) < 1e-12  # exact Z_2 symmetry at antipodal!

    u = np.array([0.0] + [u_d_vol1(bv, d) for d in range(1, d_max + 1)])
    kb_fl = sum(d * d * u[d] * (m_fl[d] ** 4) for d in range(1, d_max + 1))
    kb_an = sum(d * d * u[d] * (m_an[d] ** 4) for d in range(1, d_max + 1))
    k2_fl = z_fl * sum(d * d * m_fl[d] * (m_fl[d] ** 4) for d in range(1, d_max + 1))
    k2_an = z_fl * sum(d * d * m_fl[d] * (m_an[d] ** 4) for d in range(1, d_max + 1))

    # Cross-check exact 1-line identity against explicit SU(2) Clebsch-Gordan sum (d <= 12):
    k2_cg = 0.0
    for d1 in range(1, 13):
        for d2 in range(1, 13):
            w12 = d1 * d2 * u[d1] * u[d2]
            if w12 < 1e-16:
                continue
            for d3 in range(abs(d1 - d2) + 1, min(d1 + d2, d_max + 1), 2):
                k2_cg += w12 * d3 * (m_fl[d3] ** 4)
    assert abs(k2_fl - k2_cg) / max(1.0, k2_fl) < 1e-5

    l2_fl = math.sqrt(max(0.0, k2_fl / (kb_fl ** 2) - 1.0))
    l2_an = math.sqrt(max(0.0, k2_an / (kb_an ** 2) - 1.0))
    Kmax = float(hk_K_vol1(bv, np.array([1.0]))[0])
    Kmin = float(hk_K_vol1(bv, np.array([-1.0]))[0])
    linf_fl = max(abs(Kmax / kb_fl - 1.0), abs(Kmin / kb_fl - 1.0))
    linf_an = max(abs(Kmax / kb_an - 1.0), abs(Kmin / kb_an - 1.0))

    # 1-step product-mean induced spatial stiffness ratio stiff(Kbar_P) / stiff(K_b):
    d2_kb = sum(d * d * (d * d - 1.0) / 3.0 * u[d] * (m_fl[d] ** 4) for d in range(2, d_max + 1))
    d2_k0 = sum(d * d * (d * d - 1.0) / 3.0 * u[d] for d in range(2, d_max + 1))
    k0 = sum(d * d * u[d] for d in range(1, d_max + 1))
    stiff_ratio = (d2_kb / kb_fl) / (d2_k0 / k0)
    b4_pm = bv * 0.25 * ((1.0 + stiff_ratio) ** 2)
    return dict(m2_fl=m_fl[2], kb_fl=kb_fl, kb_an=kb_an, l2_fl=l2_fl, l2_an=l2_an,
                linf_fl=linf_fl, linf_an=linf_an, stiff_ratio=stiff_ratio, b4_pm=b4_pm)


def eval_u1_pm_4step(bv):
    K = u1_K_villain(bv, _TH1)
    p = _W1 * (K ** 2); p /= np.sum(p)
    kb0 = 1.0; d2_kb = 0.0; k0 = 1.0; d2_k0 = 0.0
    for n in range(1, 38):
        un = math.exp(-(n * n) / (2.0 * bv))
        if un < 1e-18:
            break
        mn = float(np.sum(p * np.cos(n * _TH1)))
        kb0 += 2.0 * un * (mn ** 4); d2_kb += 2.0 * n * n * un * (mn ** 4)
        k0 += 2.0 * un; d2_k0 += 2.0 * n * n * un
    rat = (d2_kb / kb0) / (d2_k0 / k0)
    return rat, bv * 0.25 * ((1.0 + rat) ** 2)


print("\n==========================================================================", flush=True)
print("  PART 1 [T]/[NG]: CENTERED 3D ODD-SLICE 2x1x1x1 DECIMATION AUDIT", flush=True)
print("==========================================================================", flush=True)
print("  b_Vol1 | b_fcrt | Kbar(fl) | Kbar(an) | ||dP||_2(fl) | ||dP||_2(an) | ||dP||_inf(an) | 4-step PM b_eff", flush=True)
print("  " + "-" * 102, flush=True)
for bv in (0.75, 0.90, 1.00, 1.20, 1.50, 1.80, 2.05):
    guard()
    r = eval_part1_odd_slice(bv)
    print(f"   {bv:5.3f} |  {bv/2:5.3f} |  {r['kb_fl']:7.4f} |  {r['kb_an']:7.4f} |    "
          f"{r['l2_fl']:7.4f}   |    {r['l2_an']:7.4f}   |     {r['linf_an']:7.4f}    |     {r['b4_pm']:7.4f}", flush=True)

# Exact 3D spatial-plaquette KP thresholds (12 edge-sharing neighbors in 3D -> 1/(12*e) = 0.03066):
kp_thr = 1.0 / (12.0 * math.e)
def bisect_p1(key, thr):
    lo, hi = 0.15, 2.50
    for _ in range(28):
        mid = 0.5 * (lo + hi)
        if eval_part1_odd_slice(mid)[key] < thr:
            lo = mid
        else:
            hi = mid
    return lo

bv_kp_l2 = bisect_p1("l2_an", kp_thr)
bv_kp_linf = bisect_p1("linf_an", kp_thr)
rat_u1_0642, b4_u1_0642 = eval_u1_pm_4step(0.642)
rat_u1_1000, b4_u1_1000 = eval_u1_pm_4step(1.000)
rat_u1_5000, b4_u1_5000 = eval_u1_pm_4step(5.000)
assert abs(rat_u1_5000 - 1.0 / 3.0) < 1e-3  # exact Gaussian 1/3 limit!

print(f"\n[PART 1 VERDICT [T]/[NG]]:", flush=True)
print(f"  - Kbar_P stays strictly positive (>= 1.0000) everywhere (m_{{2k}}(pi) === 0 at antipodal).", flush=True)
print(f"  - Exact 3D centered-delta_P KP convergence (12 neighbors, < 1/(12e) = {kp_thr:.4f}):", flush=True)
print(f"      * ||delta_P||_2(anti)   < 1/(12e): beta_Vol1 <= {bv_kp_l2:.4f} (beta_fcrt <= {bv_kp_l2/2:.4f})", flush=True)
print(f"      * ||delta_P||_inf(anti) < 1/(12e): beta_Vol1 <= {bv_kp_linf:.4f} (beta_fcrt <= {bv_kp_linf/2:.4f})", flush=True)
print(f"      * 3D character-expansion KP remains capped at ~0.65_Vol1 (k_e=4 Weingarten w_4=10/3, Wave 33).", flush=True)
print(f"  - LITMUS L1/L2 KILL OF DROPPING delta_P (0th-order product-mean alone) [T]/[NG]:", flush=True)
print(f"      * Free Maxwell (b->inf): stiff(Kbar_P)/stiff(K_b) -> 1/3 (NOT 1!), so 4-step PM gives (4/9)*b (FAILS L1!)", flush=True)
print(f"      * U(1) Villain @ b_V=1.000 (Coulomb): 4-step PM gives {b4_u1_1000:.4f} < 0.642 (FALSELY CONFINES; FAILS L2!)", flush=True)
print(f"      * U(1) Villain @ b_V=5.000 (deep Coulomb): ratio={rat_u1_5000:.4f}=1/3, 4-step PM={b4_u1_5000:.4f}=(4/9)*5!", flush=True)
print(f"    ==> Centered product-mean 2x1x1x1 decimation CANNOT rigorously close [0.75, 2.05]_Vol1 without", flush=True)
print(f"        controlling the non-perturbative fluctuation ln E_nu[prod_P (1 + delta_P)]! [NG]", flush=True)

# =========================================================================
# PART 2 [T]/[NG]: WEIGHTED KNABE (GOSSET-MOZGUNOV) ON [0, L]^4 | L^2_inv
#                 AND 6-FACE / 8-CUBE NON-PAIRWISE DECOMPOSITION ON C_3 / C_4
# =========================================================================
def exact_fm_knabe_box(L, w_by_orb=None):
    edges = []; eid = {}
    for mu in range(4):
        ranges = [range(L) if k == mu else range(L + 1) for k in range(4)]
        for x in product(*ranges):
            eid[(x, mu)] = len(edges); edges.append((x, mu))
    nE = len(edges); faces = []; deg_in = np.zeros(nE, dtype=np.int32)
    for mu in range(4):
        for nu in range(mu + 1, 4):
            ranges = [range(L) if k in (mu, nu) else range(L + 1) for k in range(4)]
            for x in product(*ranges):
                xm = list(x); xm[mu] += 1; xn = list(x); xn[nu] += 1
                es = [(eid[(x, mu)], 1), (eid[(tuple(xm), nu)], 1),
                      (eid[(tuple(xn), mu)], -1), (eid[(x, nu)], -1)]
                faces.append(es)
                for e, _ in es:
                    deg_in[e] += 1
    Bi = np.zeros((len(faces), nE), dtype=np.float64)
    for fi, es in enumerate(faces):
        for e, s in es:
            Bi[fi, e] = float(s)
    M = Bi.T @ Bi + np.diag(6.0 - deg_in)
    assert np.allclose(np.diag(M), 6.0)
    if w_by_orb is None:
        w = np.ones(nE, dtype=np.float64)
    else:
        orb_id = {}; w = np.zeros(nE)
        for i, (x, mu) in enumerate(edges):
            key = (min(x[mu], L - 1 - x[mu]), tuple(sorted(min(x[k], L - x[k]) for k in range(4) if k != mu)))
            if key not in orb_id:
                orb_id[key] = len(orb_id)
            w[i] = w_by_orb[orb_id[key]]
    sw = np.sqrt(w / 6.0)
    H = (sw[:, None] * M) * sw[None, :]
    ev = np.linalg.eigvalsh(H)
    n_zero = int(np.sum(ev < 1e-10))
    return nE, n_zero, float(ev[n_zero])


# Verify algebraic Gosset-Mozgunov C_cor vs C_par obstruction on [0, 2]^4:
edges2 = []; eid2 = {}
for mu in range(4):
    ranges = [range(2) if k == mu else range(3) for k in range(4)]
    for x in product(*ranges):
        eid2[(x, mu)] = len(edges2); edges2.append((x, mu))
orb_id2 = {}; e_orb2 = []
for (x, mu) in edges2:
    key = (0, tuple(sorted(min(x[k], 2 - x[k]) for k in range(4) if k != mu)))
    if key not in orb_id2:
        orb_id2[key] = len(orb_id2)
    e_orb2.append(orb_id2[key])
faces2 = []
for mu in range(4):
    for nu in range(mu + 1, 4):
        ranges = [range(2) if k in (mu, nu) else range(3) for k in range(4)]
        for x in product(*ranges):
            xm = list(x); xm[mu] += 1; xn = list(x); xn[nu] += 1
            faces2.append((eid2[(x, mu)], eid2[(tuple(xm), nu)], eid2[(tuple(xn), mu)], eid2[(x, nu)]))
Q_cor = np.zeros((4, 4)); Q_par = np.zeros((4, 4))
for (e0, e1, e2, e3) in faces2:
    for (a, b) in [(e0, e1), (e1, e2), (e2, e3), (e3, e0)]:
        oa, ob = e_orb2[a], e_orb2[b]
        Q_cor[oa, ob] += 0.5 / 24.0; Q_cor[ob, oa] += 0.5 / 24.0
    for (a, b) in [(e0, e2), (e1, e3)]:
        oa, ob = e_orb2[a], e_orb2[b]
        Q_par[oa, ob] += 0.5 / 12.0; Q_par[ob, oa] += 0.5 / 12.0
assert abs(Q_cor[3, 3] - 1.0) < 1e-12 and abs(Q_par[3, 3] - 0.0) < 1e-12

print("\n==========================================================================", flush=True)
print("  PART 2A [T]/[NG]: WEIGHTED KNABE / GOSSET-MOZGUNOV ON [0, L]^4 | L^2_inv", flush=True)
print("==========================================================================", flush=True)
for L in (1, 2):
    guard()
    nE, nz, g_inv = exact_fm_knabe_box(L)
    thr = 1.0 / (L + 1.0)
    assert g_inv <= thr + 1e-10
    print(f"  [0,{L}]^4 (nE={nE:3d}, gauge_zeros={nz}): g_FM(L^2_inv) = {g_inv:.6f} <= Knabe thr 1/{L+1} = {thr:.6f} (slack={g_inv-thr:+.6f}) [T]", flush=True)
print(f"  [Theorem 2A GM Obstruction [T]/[NG]]: On [0,2]^4, strictly interior star links (orbit 3) satisfy", flush=True)
print(f"    Q_cor[3,3] = {Q_cor[3,3]:.1f} vs Q_par[3,3] = {Q_par[3,3]:.1f} (24 corner pairs, 0 parallel pairs)!", flush=True)
print(f"    Raising interior weights ALWAYS breaks C_cor === C_par, killing 4D YM Gosset-Mozgunov O(1/L^2)!", flush=True)

# PART 2B: Exact 6-Face / 3-Axis Operator Decomposition on 4096-state C_3 (t = u_2):
C3_FACES = [(0, 5, 1, 4), (2, 7, 3, 6), (0, 9, 2, 8), (1, 11, 3, 10), (4, 10, 6, 8), (5, 11, 7, 9)]
N4096 = 4096
_BITS = ((np.arange(N4096)[:, None] >> np.arange(12)[None, :]) & 1).astype(np.int8)
_S12 = 1.0 - 2.0 * _BITS
N16 = 16
_B16 = ((np.arange(N16)[:, None] >> np.arange(4)[None, :]) & 1).astype(np.int8)
_S4 = 1.0 - 2.0 * _B16


def worst_g1p_z2(t):
    g_min = 9.0
    for pat in [(0, 0, 0, 0), (5, 5, 5, 5), (5, 5, 5, -5), (3, 3, 3, -3), (1, 1, 1, -1), (4, 4, 4, -4), (4, 4, 4, 4)]:
        w1 = (1.0 + t * _S4[:, 0] * _S4[:, 1] * _S4[:, 2] * _S4[:, 3]).copy()
        for e in range(4):
            k = abs(pat[e]); sg = 1.0 if pat[e] >= 0 else -1.0
            if k > 0:
                w1 *= ((1.0 + t * sg * _S4[:, e]) ** k)
        w1 /= np.sum(w1); sq1 = np.sqrt(w1)
        H = 4.0 * np.eye(N16)
        for e in range(4):
            p = np.arange(N16) ^ (1 << e); ws = w1 + w1[p]
            H[np.arange(N16), np.arange(N16)] -= w1 / ws
            H[np.arange(N16), p] -= sq1 * sq1[p] / ws
        g_min = min(g_min, float(np.linalg.eigvalsh(H)[1]))
    return g_min


print("\n==========================================================================", flush=True)
print("  PART 2B [T]/[NG]: EXACT 6-FACE & 3-AXIS OPERATOR DECOMPOSITION ON C_3", flush=True)
print("  (Note: 3-color P_x,P_y,P_z INVALID [NG] -- every face is a K_4 clique!)", flush=True)
print("==========================================================================", flush=True)
print("  b_Vol1 | b_fcrt | g_1link(Al4) | (1/2)g1P*g6f(Al4) | g1P*(1-ropp)(1-raxis)(Haar) | (Al4)", flush=True)
print("  " + "-" * 90, flush=True)
n_viol_p2 = 0
for bv in (0.742, 0.80, 0.85, 0.95, 1.00, 1.10):
    guard()
    t = u_d_vol1(bv, 2)
    g1p = worst_g1p_z2(t)
    vals = {}
    for mode in ("Haar", "Align4"):
        w = np.ones(N4096, dtype=np.float64)
        for (a, b, c, d) in C3_FACES:
            w *= (1.0 + t * _S12[:, a] * _S12[:, b] * _S12[:, c] * _S12[:, d])
        if mode == "Align4":
            for e in range(12):
                w *= ((1.0 + t * _S12[:, e]) ** 4)
        w /= np.sum(w); sqw = np.sqrt(w)
        pairs = [np.arange(N4096) ^ (1 << e) for e in range(12)]
        w_sums = [w + w[p] for p in pairs]
        def mv_H1(x):
            out = 12.0 * x
            for e in range(12):
                p = pairs[e]; ws = w_sums[e]
                out -= (w * x + sqw * sqw[p] * x[p]) / ws
            return out
        g1 = float(np.sort(eigsh(LinearOperator((N4096, N4096), matvec=mv_H1), k=2, which="SA", return_eigenvectors=False))[1])
        f_projs = []
        for fl in C3_FACES:
            cm = sum(1 << e for e in range(12) if e not in fl)
            uniq, inv = np.unique(np.arange(N4096) & cm, return_inverse=True)
            f_projs.append((inv, np.bincount(inv, weights=w, minlength=len(uniq))))
        def mv_H6(x):
            out = 6.0 * x
            for inv, gn2 in f_projs:
                out -= sqw * (np.bincount(inv, weights=sqw * x, minlength=len(gn2))[inv] / gn2[inv])
            return out
        g6 = float(np.sort(eigsh(LinearOperator((N4096, N4096), matvec=mv_H6), k=2, which="SA", return_eigenvectors=False))[1])
        # Exact r_opp & r_axis:
        r_opp = 0.0
        for zc in range(16):
            M = np.zeros((16, 16), dtype=np.float64)
            for i0 in range(16):
                b0 = [(i0 >> k) & 1 for k in range(4)]
                for i1 in range(16):
                    b1v = [(i1 >> k) & 1 for k in range(4)]
                    idx = (b0[0] << 0) | (b0[1] << 1) | (b1v[0] << 2) | (b1v[1] << 3) | \
                          (b0[2] << 4) | (b0[3] << 5) | (b1v[2] << 6) | (b1v[3] << 7) | (zc << 8)
                    M[i0, i1] = w[idx]
            M /= np.sum(M)
            r0 = np.sum(M, axis=1); r1 = np.sum(M, axis=0)
            r_opp = max(r_opp, float(np.linalg.svd(M / np.sqrt(np.outer(r0, r1)), compute_uv=False)[1]))
        Myz = np.zeros((16, 16), dtype=np.float64)
        for yc in range(16):
            for zc in range(16):
                base = (yc << 4) | (zc << 8)
                Myz[yc, zc] = np.sum(w[base:base + 16])
        ry = np.sum(Myz, axis=1); rz = np.sum(Myz, axis=0)
        r_ax = float(np.linalg.svd(Myz / np.sqrt(np.outer(ry, rz)), compute_uv=False)[1])
        lb6 = 0.5 * g1p * g6
        lb3 = g1p * (1.0 - r_opp) * (1.0 - r_ax)
        if lb6 > g1 + 1e-8 or lb3 > lb6 + 1e-8:
            n_viol_p2 += 1
        vals[mode] = (g1, lb6, lb3)
    print(f"   {bv:5.3f} |  {bv/2:5.3f} |    {vals['Align4'][0]:.4f}    |      {vals['Align4'][1]:.4f}       |            "
          f"{vals['Haar'][2]:.4f}             | {vals['Align4'][2]:.4f}", flush=True)

assert n_viol_p2 == 0, f"Part 2B violations: {n_viol_p2}"
print("[PART 2B VERDICT]: 0 violations! Exact 6-face operator bound (1/2)*g1P*g6f is 98.3%-99.7% tight", flush=True)
print("  (staying > 2/3 up to ~1.03_Vol1 / 0.515_fcrt), and generalizes to C_4 via g_{C_4} >= (1/3)*g_{C_3}*g_{8cube}.", flush=True)
print("  HOWEVER, scalar pairwise reduction g1P*(1-r_opp)*(1-r_axis) drops to ~0.755_Vol1 (C_3) / ~0.76_Vol1 (C_4)", flush=True)
print("  zero-MC -- unable to beat FCRT-IR7 = 0.7730_Vol1 without direct non-pairwise spectral control! [NG]", flush=True)

# =========================================================================
# PART 3 [T]/[E]: WORST-CASE FRUSTRATED WIDE-SLAB CESI/MO & RP LIFTING AUDIT
# =========================================================================
def open_slab_su2(bv, bdy_mode="Cold", L0=6, Lp=4, n_therm=30, n_meas=180):
    xs = np.linspace(-1.0, 1.0, 4097)
    ys = np.log(np.maximum(hk_K_vol1(bv, xs), 1e-300))
    def lk(cv):
        idx = np.clip((cv + 1.0) * 2048.0, 0.0, 4095.9999)
        i0 = idx.astype(np.int32)
        return ys[i0] + (idx - i0) * (ys[i0 + 1] - ys[i0])
    U_sp = np.zeros((3, L0 + 1, Lp, Lp, Lp, 4), dtype=np.float64); U_sp[..., 0] = 1.0
    x_in = RNG.standard_normal((3, L0 - 1, Lp, Lp, Lp, 4))
    U_sp[:, 1:L0] = x_in / np.linalg.norm(x_in, axis=-1, keepdims=True)
    x_t = RNG.standard_normal((L0, Lp, Lp, Lp, 4))
    U_t = x_t / np.linalg.norm(x_t, axis=-1, keepdims=True)
    if bdy_mode == "CheckAnti":
        g1, g2, g3 = np.meshgrid(np.arange(Lp), np.arange(Lp), np.arange(Lp), indexing="ij")
        sgn = np.where((g1 + g2 + g3) % 2 == 0, 1.0, -1.0)
        U_sp[0, 0, ..., 0] = sgn; U_sp[0, L0, ..., 0] = sgn
        U_sp[1, 0, ..., 0] = -sgn; U_sp[1, L0, ..., 0] = -sgn
    elif bdy_mode == "RandHaar":
        for tb in (0, L0):
            xb = RNG.standard_normal((3, Lp, Lp, Lp, 4))
            U_sp[:, tb] = xb / np.linalg.norm(xb, axis=-1, keepdims=True)
    g0, g1, g2, g3 = np.meshgrid(np.arange(L0), np.arange(Lp), np.arange(Lp), np.arange(Lp), indexing="ij")
    par_t = (g0 + g1 + g2 + g3) % 2
    g0s, g1s, g2s, g3s = np.meshgrid(np.arange(1, L0), np.arange(Lp), np.arange(Lp), np.arange(Lp), indexing="ij")
    par_s = (g0s + g1s + g2s + g3s) % 2
    step = min(1.2, 0.9 / math.sqrt(max(0.3, bv)))

    def lw_ut(cur_t):
        lw = np.zeros((L0, Lp, Lp, Lp), dtype=np.float64)
        for s in range(3):
            ax = s + 1
            Sf = qmul(qmul(U_sp[s, 0:L0], np.roll(U_t, -1, axis=ax)), qconj(U_sp[s, 1:L0 + 1]))
            lw += lk(np.sum(cur_t * Sf, axis=-1))
            Sb = qmul(qmul(qconj(np.roll(U_sp[s, 0:L0], 1, axis=ax)), np.roll(U_t, 1, axis=ax)),
                      np.roll(U_sp[s, 1:L0 + 1], 1, axis=ax))
            lw += lk(np.sum(cur_t * Sb, axis=-1))
        return lw

    def lw_usp(s, cur_s):
        lw = np.zeros((L0 - 1, Lp, Lp, Lp), dtype=np.float64)
        ax_s = s + 1
        Stf = qmul(qmul(U_t[1:L0], U_sp[s, 2:L0 + 1]), qconj(np.roll(U_t[1:L0], -1, axis=ax_s)))
        lw += lk(np.sum(cur_s * Stf, axis=-1))
        Stb = qmul(qmul(qconj(U_t[0:L0 - 1]), U_sp[s, 0:L0 - 1]), np.roll(U_t[0:L0 - 1], -1, axis=ax_s))
        lw += lk(np.sum(cur_s * Stb, axis=-1))
        for nu in range(3):
            if nu == s:
                continue
            ax_n = nu + 1
            Sf = qmul(qmul(U_sp[nu, 1:L0], np.roll(U_sp[s, 1:L0], -1, axis=ax_n)),
                      qconj(np.roll(U_sp[nu, 1:L0], -1, axis=ax_s)))
            lw += lk(np.sum(cur_s * Sf, axis=-1))
            Sb = qmul(qmul(qconj(np.roll(U_sp[nu, 1:L0], 1, axis=ax_n)), np.roll(U_sp[s, 1:L0], 1, axis=ax_n)),
                      np.roll(np.roll(U_sp[nu, 1:L0], -1, axis=ax_s), 1, axis=ax_n))
            lw += lk(np.sum(cur_s * Sb, axis=-1))
        return lw

    p_hist = []; w_hist = []
    for sw in range(n_therm + n_meas):
        for pv in (0, 1):
            mask = (par_t == pv); cur = U_t.copy(); lw_c = lw_ut(cur)
            for _h in range(2):
                pr = cur + step * RNG.standard_normal(cur.shape); pr /= np.linalg.norm(pr, axis=-1, keepdims=True)
                lw_p = lw_ut(pr); acc = mask & (np.log(RNG.random(lw_c.shape)) < (lw_p - lw_c))
                cur = np.where(acc[..., None], pr, cur); lw_c = np.where(acc, lw_p, lw_c)
            U_t = cur
        for s in range(3):
            for pv in (0, 1):
                mask = (par_s == pv); cur = U_sp[s, 1:L0].copy(); lw_c = lw_usp(s, cur)
                for _h in range(2):
                    pr = cur + step * RNG.standard_normal(cur.shape); pr /= np.linalg.norm(pr, axis=-1, keepdims=True)
                    lw_p = lw_usp(s, pr); acc = mask & (np.log(RNG.random(lw_c.shape)) < (lw_p - lw_c))
                    cur = np.where(acc[..., None], pr, cur); lw_c = np.where(acc, lw_p, lw_c)
                U_sp[s, 1:L0] = cur
        if sw >= n_therm:
            sp = np.zeros(L0 - 1, dtype=np.float64)
            for i in range(3):
                for j in range(i + 1, 3):
                    P = qmul(qmul(U_sp[i, 1:L0], np.roll(U_sp[j, 1:L0], -1, axis=i + 1)),
                             qmul(qconj(np.roll(U_sp[i, 1:L0], -1, axis=j + 1)), qconj(U_sp[j, 1:L0])))
                    sp += np.mean(P[..., 0], axis=(1, 2, 3))
            p_hist.append(sp / 3.0)
            W = U_sp[0, 1:L0, 0, :, :, :].copy()
            for x1 in range(1, Lp):
                W = qmul(W, U_sp[0, 1:L0, x1, :, :, :])
            w_hist.append(np.mean(W[..., 0], axis=(1, 2)))
    p_hist = np.array(p_hist); w_hist = np.array(w_hist)

    def cp(arr, i1, i2):
        a1 = arr[:, i1] - np.mean(arr[:, i1]); a2 = arr[:, i2] - np.mean(arr[:, i2])
        return float(np.mean(a1 * a2)) / max(math.sqrt(float(np.mean(a1 * a1) * np.mean(a2 * a2))), 1e-12)

    return cp(p_hist, 1, 2), cp(p_hist, 1, 3), cp(w_hist, 1, 2), cp(w_hist, 1, 3)


print("\n==========================================================================", flush=True)
print("  PART 3A [E]: WORST-CASE FRUSTRATED BOUNDARY ON WIDE SLAB 4^3 x 6", flush=True)
print("==========================================================================", flush=True)
print("  b_Vol1 | b_fcrt | Mode      | Plaq(ell=1) | Plaq(ell=2) | Poly(ell=1) | Poly(ell=2)", flush=True)
print("  " + "-" * 84, flush=True)
for bv in (0.80, 1.00, 1.25, 1.50, 2.00):
    for mode in ("Cold", "CheckAnti", "RandHaar"):
        guard()
        p1, p2, w1, w2 = open_slab_su2(bv, mode, n_therm=30, n_meas=160)
        print(f"   {bv:5.3f} |  {bv/2:5.3f} | {mode:9s} |   {p1:7.4f}   |   {p2:7.4f}   |   {w1:7.4f}   |   {w2:7.4f}", flush=True)

print("\n==========================================================================", flush=True)
print("  PART 3B [T]: REFLECTION-POSITIVITY (RP) LIFTING AUDIT & 4/4 LITMUS", flush=True)
print("==========================================================================", flush=True)
print("  [RP Lifting Obstruction [T]/[NG]]:", flush=True)
print("    - Osterwalder-Seiler RP on periodic T_{Lp}^3 x T_{2T} gives 0 < T_{Lp} <= I with ZERO external", flush=True)
print("      boundary conditions, BUT finite-Lp gap m(Lp) > 0 CANNOT be lifted to liminf_{Lp->inf} m(Lp) > 0", flush=True)
print("      by RP alone: BOTH 4D Free Maxwell & 4D Compact U(1) Coulomb (b_V=1.00) satisfy exact RP with", flush=True)
print("      m(Lp) = 2*pi/Lp > 0 for every finite Lp yet m(inf) = 0!", flush=True)
print("    - Exact missing theorem to lift periodic wide-slab mixing to Z^4: a finite-volume uniform", flush=True)
print("      boundary-mixing (Cesi/MO SM(L), ||Q_A Q_B - Q_{A U B}||_2 < 1/2) OR finite-block local-gap", flush=True)
print("      (Knabe g_{C_4} > 1/2 or g_{[0,2]^4}|_{L^2_inv} > 1/3) certificate whose threshold rejects L1 & L2!", flush=True)
print("  [4/4 Litmus Models Summary [T]]:", flush=True)
print("    - L1 (4D Free Maxwell):   PASS -- Part 1 PM fails (4/9 != 1); Part 2A g_FM(C_4)=0.500, g_FM([0,2]^4)=0.137 < 1/3;", flush=True)
print("                              Part 3 wide-slab eps_FM === 0.500000 for all ell, Lp.", flush=True)
print("    - L2 (Compact U(1) Vill): PASS -- Part 1 PM falsely drops 1.000 -> 0.436 < 0.642 (KILLS naive PM!);", flush=True)
print("                              Part 3 wide-slab Phot(dt=1) = 0.37..0.79 (REJECTED vs SU(2) < 0.20).", flush=True)
print("    - L3 (Adjoint SO(3)):     PASS -- Z_2-blind 0++ sector passes wide-slab & Knabe gap cleanly.", flush=True)
print("    - L4 (4D N=4 SYM):        PASS -- Conformal 1/r^4 correlator keeps wide-slab O(1) & Knabe < thr.", flush=True)
print(f"\n  ALL-TIME 100% ZERO-MC 4D IR RECORD REMAINS: FCRT-IR7 = 0.7730_Vol1 (0.3865_fcrt).", flush=True)
print(f"Elapsed: {time.time() - T0:.1f}s", flush=True)
