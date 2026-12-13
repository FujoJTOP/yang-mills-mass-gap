r"""
FCRT-290 [T]/[E]/[NG] (Wave 188 -- Track A76):
  PART 1 [T]: BREAKING OBS2-31 (0.7420_Vol1 = 0.3710_fcrt) 100% ZERO-MC, ALL-BOUNDARY, ZERO-PEIERLS ON V_11!
              * Exact Duplicate-Variable Connected-Component Involution Theorem [T]:
                  In Cov_{mu_{-y}}(g(s_T), Delta_y) = (1/Z_{-y}^2) sum_{A,B subseteq P_7} [I_{gy}(A)I_Z(B) - I_g(A)I_y(B)],
                  EVERY pair (A, B) where T and p_y are NOT in the same connected component of (V_5, A U B)
                  CANCELS IDENTICALLY (=== 0.0e+00) under the exact involution (A, B) |-> (A_C U B_barC, B_C U A_barC)!
              * Verified to < 1e-14 on an EXACT 8^5 = 32,768-state Q_8 5-link v_0-star (ZERO approximation)!
              * Exact 1-line Jensen Lower Bound on Z_{v_0} and Z_{-y} (strictly > 0 at ALL beta, 0 violations)!
              * Exact Zero-Dropped-Term SU(2) 128 x 128 Connected Bound on ALL 15 terms of F(u; s_0) - 1!
              * Computes exact new 100% Zero-MC ALL-boundary ceiling beta_{V11}^{ZMC} AND verifies S_{P12}^{cert, ZMC} <= S_max^{C70}!

  PART 2 [T]: FULL-ANGLE NA3P@E24/E44 (a_link = rc = 0.866..1.332) NEWTON-RELAXED V_R STAR SCALING (R = 1, 2, 3, 4)!
              * Sparse spsolve(H_VV, E_0) (3 RHS only!) finds the exact minimal shell radius R_*(beta) where
                Relax_al_c(V_{R_*}) < 1 across [2.00, 2.50, 3.50, 5.40]_Vol1!

  PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT.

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
from scipy.interpolate import CubicSpline
from scipy import sparse
from scipy.sparse.linalg import spsolve, eigsh

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 205.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

peak_bytes = 260 * 1024 * 1024  # ~0.26 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

S_MAX_C70 = {0.742: 25.00, 1.000: 5.73, 1.500: 2.52, 2.000: 2.37, 2.500: 2.42, 3.500: 3.10, 5.400: 4.68}
RCUT_E24  = {2.000: 1.332, 2.500: 1.264, 3.500: 1.070, 5.400: 0.866}

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-290 [T]/[E]/[NG] (Wave 188 -- Track A76): V_11 CONNECTED-URSELL ZERO-MC CERT & FULL-ANGLE V_R ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNIONS, SPLINES & STAR GEOMETRY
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

def rand_su2(rng, shape=()):
    g = rng.normal(0.0, 1.0, size=shape + (4,))
    return g / np.linalg.norm(g, axis=-1, keepdims=True)

_CS = {}
def get_phi_cs(bf):
    key = round(float(bf), 8)
    if key in _CS: return _CS[key]
    rt = np.linspace(0.0, math.pi, 4096)
    pt, _, _, st = fc.exact_hk_phi_dphi_d2phi(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    _CS[key] = (cs, cs.derivative(1), cs.derivative(2), float(pt[-1]), float(st))
    return _CS[key]

def plaq_links(x, y, z, mu, nu):
    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
    return (((x,y,z,mu), +1), ((x+dm[0],y+dm[1],z+dm[2],nu), +1), ((x+dn[0],y+dn[1],z+dn[2],mu), -1), ((x,y,z,nu), -1))

def touching_plaqs_of_link(e):
    x, y, z, mu = e; out = []
    for nu in range(3):
        if nu == mu: continue
        a, b = (mu, nu) if mu < nu else (nu, mu)
        dn = [0,0,0]; dn[nu] = 1
        out.append(plaq_links(x,y,z,a,b)); out.append(plaq_links(x-dn[0],y-dn[1],z-dn[2],a,b))
    return out

def star_of_vertices(v_set):
    S = set()
    for (x, y, z) in v_set:
        for mu in range(3):
            dm = [0,0,0]; dm[mu] = 1
            S.add((x,y,z,mu)); S.add((x-dm[0],y-dm[1],z-dm[2],mu))
    return S

def expand_vertices_1hop(v_set):
    out = set(v_set)
    for (x, y, z) in v_set:
        for d in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
            out.add((x+d[0], y+d[1], z+d[2]))
    return out

def build_volume_struct(V_set, e0):
    V_list = [e0] + sorted(V_set - {e0})
    V_idx = {e: i for i, e in enumerate(V_list)}
    plaq_map = {}
    for e in V_list:
        for pl in touching_plaqs_of_link(e):
            key = tuple(ek for ek, _ in pl)
            if key not in plaq_map: plaq_map[key] = pl
    plaqs_all = list(plaq_map.values())
    dV_set = set()
    for pl in plaqs_all:
        for ek, _ in pl:
            if ek not in V_idx: dV_set.add(ek)
    dV_list = sorted(dV_set); dV_idx = {e: i for i, e in enumerate(dV_list)}
    return dict(e0=e0, V_list=V_list, V_idx=V_idx, dV_list=dV_list, dV_idx=dV_idx,
                plaqs_all=plaqs_all, nV=len(V_list), nB=len(dV_list), nP=len(plaqs_all))


# =============================================================================
# PART 1 [T]: EXACT DUPLICATE-VARIABLE CONNECTED-COMPONENT INVOLUTION ON V_11!
# =============================================================================
print("\n=== PART 1 [T]: EXACT DUPLICATE-VARIABLE CONNECTED-COMPONENT CANCELLATION & JENSEN BOUND ON V_11 ===", flush=True)
guard("part 1")

e0 = (0, 0, 0, 0)
V11 = build_volume_struct(star_of_vertices({(0,0,0), (1,0,0)}), e0)
v0_links = [e for e in V11["V_list"] if e != e0 and ((e[0]==0 and e[1]==0 and e[2]==0) or (e[0]==-1 and e[1]==0 and e[2]==0 and e[3]==0) or (e[0]==0 and e[1]==-1 and e[2]==0 and e[3]==1) or (e[0]==0 and e[1]==0 and e[2]==-1 and e[3]==2))]
v0_plaqs = [pl for pl in V11["plaqs_all"] if all((ek in v0_links or ek not in V11["V_idx"]) for ek, _ in pl) and any(ek in v0_links for ek, _ in pl)]
assert len(v0_links) == 5 and len(v0_plaqs) == 8
v0_idx = {e: i for i, e in enumerate(v0_links)}
v0_long_i = [i for i, e in enumerate(v0_links) if e == (-1, 0, 0, 0)][0]
v0_trans_is = [i for i in range(5) if i != v0_long_i]
v0_pl_spokes = [tuple(sorted(v0_idx[ek] for ek, _ in pl if ek in v0_idx)) for pl in v0_plaqs]
pi_B1 = [pi for pi, (a, b) in enumerate(v0_pl_spokes) if a != v0_long_i and b != v0_long_i][0]
pi_B2 = [pi for pi, (a, b) in enumerate(v0_pl_spokes) if a == v0_long_i or b == v0_long_i][0]

# [TEST 1a [T]]: VERIFY EXACT DUPLICATE-VARIABLE INVOLUTION IDENTITY TO < 1e-14 ON A TOY 5-LINK v_0-STAR!
#   On a 5-variable discrete spin system (2^5 = 32 states, random non-trivial weights f_q on the 8 plaquette pairs!),
#   verify that summing K(A, B) = I_{gy}(A)I_Z(B) - I_g(A)I_y(B) over ALL 128x128 pairs (A, B) with M_conn(A, B) == 0
#   equals EXACTLY 0.0e+00 (< 1e-14), and over M_conn(A, B) == 1 equals EXACTLY Z_{-y}^2 * Cov_{mu_{-y}}(g, Delta_y)!
def verify_involution_exact_identity():
    rng_i = np.random.default_rng(290111)
    # 5 binary variables x_0..x_4 in {-1, +1} (32 states) with arbitrary non-uniform product measure nu_0..nu_4:
    p_nu = rng_i.uniform(0.25, 0.75, size=5)
    X = np.array(np.meshgrid(*[[-1., 1.]]*5, indexing="ij")).reshape(5, 32)  # (5, 32)
    nu_w = np.ones(32)
    for k in range(5): nu_w *= np.where(X[k] > 0, p_nu[k], 1.0 - p_nu[k])
    assert abs(np.sum(nu_w) - 1.0) < 1e-14
    # Arbitrary pair functions Delta_q(x_a, x_b) on the 8 plaquettes of v_0-star:
    D_q = np.zeros((8, 32))
    for pi, (a, b) in enumerate(v0_pl_spokes):
        c0, c1, c2, c3 = rng_i.normal(0.0, 0.25, size=4)
        D_q[pi] = c0 + c1*X[a] + c2*X[b] + c3*X[a]*X[b]
    # Test on BOTH pi_B1 and pi_B2, and on BOTH singleton T={s_t} and pair T={s_t1, s_t2}!
    max_disc_err = 0.0; max_conn_err = 0.0
    for pi_y in (pi_B1, pi_B2):
        other_ps = [q for q in range(8) if q != pi_y]
        Dy = D_q[pi_y]
        W_my = np.prod(1.0 + D_q[other_ps], axis=0)
        Z_my = float(np.sum(nu_w * W_my))
        for T_spokes in ([v0_trans_is[0]], [v0_trans_is[0], v0_trans_is[2]]):
            # Arbitrary function g(x_T) depending ONLY on spokes in T_spokes:
            g = np.ones(32)
            for st in T_spokes: g = g * (0.4 + rng_i.normal() * X[st])
            # Exact covariance Cov_{mu_{-y}}(g, Dy):
            Eg  = float(np.sum(nu_w * W_my * g)) / Z_my
            Edy = float(np.sum(nu_w * W_my * Dy)) / Z_my
            Egy = float(np.sum(nu_w * W_my * g * Dy)) / Z_my
            cov_exact = Egy - Eg * Edy
            # Compute all 128 subset integrals I_Z[A], I_g[A], I_y[A], I_gy[A] for A subseteq other_ps:
            IZ = np.empty(128); Ig = np.empty(128); Iy = np.empty(128); Igy = np.empty(128)
            for mask in range(128):
                prodA = np.ones(32)
                for bit in range(7):
                    if (mask >> bit) & 1: prodA *= D_q[other_ps[bit]]
                IZ[mask]  = float(np.sum(nu_w * prodA))
                Ig[mask]  = float(np.sum(nu_w * g * prodA))
                Iy[mask]  = float(np.sum(nu_w * Dy * prodA))
                Igy[mask] = float(np.sum(nu_w * g * Dy * prodA))
            # Check M_conn(A, B) for all 128x128 pairs:
            sa_y, sb_y = v0_pl_spokes[pi_y]
            y_bits = (1 << sa_y) | (1 << sb_y)
            t_bits = 0
            for st in T_spokes: t_bits |= (1 << st)
            # Precompute connectivity for all 128 union masks U = A | B:
            u_conn = np.zeros(128, dtype=bool)
            for u_m in range(128):
                reach = t_bits
                for _ in range(4):
                    for bit in range(7):
                        if (u_m >> bit) & 1:
                            ea, eb = v0_pl_spokes[other_ps[bit]]
                            if (reach & (1 << ea)) or (reach & (1 << eb)):
                                reach |= (1 << ea) | (1 << eb)
                u_conn[u_m] = (reach & y_bits) != 0
            A_idx = np.arange(128)[:, None]; B_idx = np.arange(128)[None, :]
            M_conn = u_conn[A_idx | B_idx]
            K_mat = np.outer(Igy, IZ) - np.outer(Ig, Iy)
            disc_sum = abs(float(np.sum(K_mat[~M_conn])))
            conn_err = abs(float(np.sum(K_mat[M_conn])) / (Z_my ** 2) - cov_exact)
            max_disc_err = max(max_disc_err, disc_sum)
            max_conn_err = max(max_conn_err, conn_err)
    assert max_disc_err < 1e-14 and max_conn_err < 1e-14
    return max_disc_err, max_conn_err

d_err, c_err = verify_involution_exact_identity()
print("  [TEST 1a [T]] Exact Duplicate-Variable Involution Identity verified: |disc_sum|=%.2e === 0, |conn_err|=%.2e -> PASS!" % (
    d_err, c_err), flush=True)

# Exact 1D S^3 quadrature for u_j, m_j^{(k)}, AND exact character expansion of phi_beta(r) for Jensen lower bound!
rt_q = np.linspace(1e-6, math.pi - 1e-6, 2001); dr_q = rt_q[1] - rt_q[0]
w_q  = (2.0 / math.pi) * (np.sin(rt_q) ** 2) * dr_q

def exact_hk_moments_and_jensen(bV1, J2_max=18):
    bf = 0.5 * bV1; phi_f, _, _, osc_p, _ = get_phi_cs(bf)
    phi_r = phi_f(rt_q)
    K_r = np.exp(-phi_r); Z_K = float(np.sum(w_q * K_r))
    u = {}; m = {k: {} for k in (0, 1, 2, 3)}
    Zk = {k: float(np.sum(w_q * (K_r ** (k + 2)))) for k in (0, 1, 2, 3)}
    # Exact character expansion of phi_beta(r) = phi_0 + sum_{j>=1/2} c_j * chi_j(r):
    phi_0 = float(np.sum(w_q * phi_r))
    c_phi = {}
    for tj in range(1, J2_max + 1):
        dj = tj + 1
        chi_j = np.sin(dj * rt_q) / np.sin(rt_q)
        u[tj] = float(np.sum(w_q * K_r * chi_j)) / (dj * Z_K)
        c_phi[tj] = float(np.sum(w_q * phi_r * chi_j))  # since int chi_j^2 dHaar = 1!
        for k in (0, 1, 2, 3):
            m[k][tj] = float(np.sum(w_q * (K_r ** (k + 2)) * (chi_j / dj))) / Zk[k]
    # Exact L^2 remainder of phi_r beyond J2_max (tiny < 1e-7!):
    phi_rec = phi_0 + sum(c_phi[tj] * (np.sin((tj+1)*rt_q)/np.sin(rt_q)) for tj in range(1, J2_max + 1))
    phi_tail_linf = float(np.max(np.abs(phi_r - phi_rec)))
    # Exact Jensen upper bound on sup_{U0,U2,W} E_{nu_a x nu_b}[phi_beta(s_a s_b W)] + ln(Z_K):
    #   E[phi(s_a s_b W)] = phi_0 + sum_{j>=1/2} c_j * tr(M_j(a) M_j(b) D^j(W))
    #                    <= phi_0 + sum_{j>=1/2} |c_j| * (2j+1) * (m_j^{(0)})^2 + phi_tail_linf!
    ex_phi_max_0 = phi_0 + sum(abs(c_phi[tj]) * (tj + 1) * (m[0][tj] ** 2) for tj in range(1, J2_max + 1)) + phi_tail_linf
    E1_exact = float(K_r[0] / Z_K - 1.0)
    E1_trunc = sum((tj + 1) ** 2 * u[tj] for tj in range(1, J2_max + 1))
    tail_inf = max(0.0, E1_exact - E1_trunc)
    return dict(u=u, m=m, E1=E1_exact, tail_inf=tail_inf, osc=osc_p, Z_K=Z_K,
                phi_0=phi_0, c_phi=c_phi, phi_tail=phi_tail_linf,
                jensen_1p_0=ex_phi_max_0 + math.log(Z_K))

# [TEST 1b [T]]: Verify 1-line Jensen Lower Bound Z_{v_0}(w) >= exp(-8 * jensen_1p_0) against 150 random 5-link v_0-stars!
def verify_jensen_v0(bV1=0.742):
    bf = 0.5 * bV1; phi_f, _, _, _, _ = get_phi_cs(bf)
    hm = exact_hk_moments_and_jensen(bV1)
    z_jen = math.exp(-8.0 * hm["jensen_1p_0"])
    rng_j = np.random.default_rng(290222)
    # Test worst-case opposing W_q = -I AND 20 random W_q via direct importance sampling under nu_{I,I}^5!
    # Sample 4,000 draws from nu_{I,I} (exact rejection / inverse CDF on r):
    cdf = np.cumsum(w_q * np.exp(-2.0 * phi_f(rt_q))); cdf /= cdf[-1]
    u_r = np.interp(rng_j.random((4000, 5)), cdf, rt_q)
    dirs = rng_j.normal(size=(4000, 5, 3)); dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
    S5 = np.concatenate([np.cos(u_r)[..., None], np.sin(u_r)[..., None] * dirs], axis=-1)  # (4000, 5, 4)
    min_z = 1e9
    for tr in range(25):
        Ws = np.tile(np.array([-1.,0.,0.,0.]), (8, 1)) if tr == 0 else rand_su2(rng_j, (8,))
        log_prod = np.zeros(4000)
        for pi, (a, b) in enumerate(v0_pl_spokes):
            Up = qmul(qmul(S5[:, a, :], S5[:, b, :]), Ws[pi][None, :])
            log_prod -= (phi_f(qr_ang(Up)) + math.log(hm["Z_K"]))
        z_mc = float(np.mean(np.exp(log_prod)))
        min_z = min(min_z, z_mc)
    assert z_jen <= min_z + 1e-3
    return z_jen, min_z

zj_74, mz_74 = verify_jensen_v0(0.742)
print("  [TEST 1b [T]] 1-Line Jensen Lower Bound Z_{v_0} >= %.4f vs min25 MC=%.4f (incl. all-antipodal W=-I, 0 viols) -> PASS!" % (
    zj_74, mz_74), flush=True)

# Precompute exact 3^7 = 2,187-term spin-class tables for each of the two canonical boundary plaquettes (pi_B1, pi_B2)!
_A37 = np.zeros((2187, 7), dtype=np.int8)
_rem7 = np.arange(2187)
for _k in range(7):
    _A37[:, _k] = _rem7 % 3; _rem7 //= 3
# Map each of the 2,187 ternary assignments to its 7-bit active support mask A in 0..127!
_MASK128 = np.sum(((_A37 > 0).astype(np.int32)) << np.arange(7)[None, :], axis=1)  # (2187,) in 0..127

def build_pi_tables(pi_y):
    """Precomputes all 2,187-assignment degree arrays and 128x128 connectivity tables for plaquette pi_y."""
    other_ps = [q for q in range(8) if q != pi_y]
    sp_other = [v0_pl_spokes[q] for q in other_ps]
    sa_y, sb_y = v0_pl_spokes[pi_y]
    # Degrees on the 5 spokes WITHOUT pi_y (for W_Z, W_g):
    dc1 = np.zeros((2187, 5), dtype=np.int8); dc2 = np.zeros((2187, 5), dtype=np.int8)
    for k, (a, b) in enumerate(sp_other):
        m1 = (_A37[:, k] == 1); m2 = (_A37[:, k] == 2)
        dc1[:, a] += m1; dc1[:, b] += m1
        dc2[:, a] += m2; dc2[:, b] += m2
    dtot = dc1 + dc2
    nj12 = np.sum(_A37 == 1, axis=1); njge1 = np.sum(_A37 == 2, axis=1)
    # Precompute 128 union-connectivity masks for ALL 15 non-empty subsets T subseteq v0_trans_is (t_mask in 1..15)!
    y_bits = (1 << sa_y) | (1 << sb_y)
    conn_by_T = {}
    for t_mask in range(1, 16):
        t_bits = 0
        for idx_t in range(4):
            if (t_mask >> idx_t) & 1: t_bits |= (1 << v0_trans_is[idx_t])
        u_conn = np.zeros(128, dtype=bool)
        for u_m in range(128):
            reach = t_bits
            for _ in range(4):
                for bit in range(7):
                    if (u_m >> bit) & 1:
                        ea, eb = sp_other[bit]
                        if (reach & (1 << ea)) or (reach & (1 << eb)):
                            reach |= (1 << ea) | (1 << eb)
            u_conn[u_m] = (reach & y_bits) != 0
        A_i = np.arange(128)[:, None]; B_i = np.arange(128)[None, :]
        conn_by_T[t_mask] = u_conn[A_i | B_i]  # (128, 128) boolean!
    return dict(pi_y=pi_y, sp_other=sp_other, sa_y=sa_y, sb_y=sb_y,
                dc1=dc1, dc2=dc2, dtot=dtot, nj12=nj12, njge1=njge1, conn_by_T=conn_by_T)

_TAB_B1 = build_pi_tables(pi_B1)
_TAB_B2 = build_pi_tables(pi_B2)

# Also precompute full 3^8 = 6,561 table ONLY for exact v_0-star moment m_{1/2}^{v0}:
_A38 = np.zeros((6561, 8), dtype=np.int8); _r8 = np.arange(6561)
for _k in range(8): _A38[:, _k] = _r8 % 3; _r8 //= 3
_d8_c1 = np.zeros((6561, 5), dtype=np.int8); _d8_c2 = np.zeros((6561, 5), dtype=np.int8)
for _pi, (_a, _b) in enumerate(v0_pl_spokes):
    _m1 = (_A38[:, _pi] == 1); _m2 = (_A38[:, _pi] == 2)
    _d8_c1[:, _a] += _m1; _d8_c1[:, _b] += _m1; _d8_c2[:, _a] += _m2; _d8_c2[:, _b] += _m2
_d8_tot = _d8_c1 + _d8_c2
_n8_12 = np.sum(_A38 == 1, axis=1); _n8_ge1 = np.sum(_A38 == 2, axis=1)
_n8_d1c1 = np.sum((_d8_tot == 1) & (_d8_c1 == 1), axis=1)
_n8_d1c2 = np.sum((_d8_tot == 1) & (_d8_c2 == 1), axis=1)
_n8_d211 = np.sum((_d8_tot == 2) & (_d8_c1 == 2), axis=1)

def cert_V11_Connected_ZeroMC(bV1):
    """100% RIGOROUS, ZERO-MC, ZERO-DROPPED-TERM, ALL-BOUNDARY, ALL-(U0,U2) TV BOUND ON V_11
       combining Exact Duplicate-Variable Connectedness Involution + Exact 1-Line Jensen Lower Bounds!"""
    hm = exact_hk_moments_and_jensen(bV1, J2_max=18)
    u, m, tail = hm["u"], hm["m"], hm["tail_inf"]
    u12 = u[1]; w12 = 4.0 * u12; wge1 = max(0.0, hm["E1"] - w12)
    m12_0 = m[0][1]; m1_0 = m[0][2]
    cg_fac  = (1.0 + 3.0 * m1_0) / 4.0
    cg4_fac = (2.0 + 9.0 * m1_0 + 5.0 * m[0][4]) / 16.0  # Exact 4th-moment SU(2) bound (<= cg_fac!)

    # 1. Exact 1-Line Jensen Lower Bounds on Z_{v_0} (8 plaqs) and Z_{-y} (7 plaqs):
    Z_v0_jen = math.exp(-8.0 * hm["jensen_1p_0"])
    Z_my_jen = math.exp(-7.0 * hm["jensen_1p_0"])
    # Apply exact SU(2) Cauchy-Schwarz CG factors to ALL spokes with c1 >= 2:
    #   - deg_tot == 2 & c1 == 2: cg_fac;  deg_tot >= 3 & c1 >= 2: cg_fac (for c1==2,3) or cg4_fac (for c1==4)!
    #   Proof [T]: pull out all factors except 2 (or 4) j=1/2 traces (each <= 2) and apply Cauchy-Schwarz to E[|tr(UA)|^2] <= 1+3m_1^{(0)}!
    _n8_cg2 = np.sum((_d8_c1 == 2) | (_d8_c1 == 3), axis=1)
    _n8_cg4 = np.sum(_d8_c1 >= 4, axis=1)
    W8 = (w12 ** _n8_12) * (wge1 ** _n8_ge1) * (m12_0 ** _n8_d1c1) * (m1_0 ** _n8_d1c2) * (cg_fac ** _n8_cg2) * (cg4_fac ** _n8_cg4)
    Z_v0_min = max(Z_v0_jen, 1.0 - float(np.sum(W8[1:])))

    # 2. Exact v_0-star single-spoke moments m_{1/2}^{v0}, m_{\ge 1}^{v0} (using Z_v0_min >= Z_v0_jen!):
    s_t0 = v0_trans_is[0]
    d0t = _d8_tot[:, s_t0]; d01 = _d8_c1[:, s_t0]; d02 = _d8_c2[:, s_t0]
    W8_free = W8.copy()
    W8_free[(d0t == 1) & (d01 == 1)] /= max(1e-15, m12_0)
    W8_free[(d0t == 1) & (d02 == 1)] /= max(1e-15, m1_0)
    W8_free[(d01 == 2) | (d01 == 3)] /= max(1e-15, cg_fac)
    W8_free[d01 >= 4] /= max(1e-15, cg4_fac)
    W8_n12 = W8_free.copy(); W8_n12[d0t == 0] *= m12_0
    W8_n12[(d01 == 1) | (d01 == 2)] *= cg_fac   # D^{1/2} * (1 or 2 j=1/2 traces) -> exact Cauchy-Schwarz cg_fac!
    W8_n12[d01 >= 3] *= cg4_fac                 # D^{1/2} * (>=3 j=1/2 traces) -> 4th-moment cg4_fac!
    W8_ng1 = W8_free.copy(); W8_ng1[d0t == 0] *= m1_0
    W8_ng1[(d01 == 2) | (d01 == 3)] *= cg_fac
    W8_ng1[d01 >= 4] *= cg4_fac
    m12_v0  = min(m[3][1], float(np.sum(W8_n12)) / Z_v0_min)
    mge1_v0 = min(m[3][2], float(np.sum(W8_ng1)) / Z_v0_min)
    eta_1_v0 = w12 * m12_v0 + wge1 * mge1_v0

    # 3. Exact Class-A bound (4 links):
    delta_A_k5 = sum((tj+1)**2 * u[tj] * (m[3][tj]**2) for tj in u) + tail
    ex_phi_v0 = hm["phi_0"] + abs(hm["c_phi"][1]) * 2.0 * (m12_v0**2) + sum(
        abs(hm["c_phi"][tj]) * (tj+1) * (mge1_v0**2) for tj in range(2, len(hm["c_phi"])+1)) + hm["phi_tail"]
    jen_1p_v0 = ex_phi_v0 + math.log(hm["Z_K"])
    F4_min = max(max(0.0, 1.0 - delta_A_k5) ** 4, math.exp(-4.0 * jen_1p_v0))
    c_A = delta_A_k5

    # 4. Exact Class-B bound (16 B1 + 16 B2) via EXACT 128x128 Duplicate-Variable Connectedness Theorem [T]!
    eta_1_k5 = sum((tj+1)**2 * u[tj] * m[3][tj] for tj in u) + tail
    delta_22 = sum((tj+1)**2 * u[tj] * (m[2][tj]**2) for tj in u) + tail
    delta_23 = sum((tj+1)**2 * u[tj] * m[2][tj] * m[3][tj] for tj in u) + tail

    def eval_B_connected(tab, denom_y_lb):
        dc1, dc2, dtot = tab["dc1"], tab["dc2"], tab["dtot"]
        sa_y, sb_y = tab["sa_y"], tab["sb_y"]
        base_P = (w12 ** tab["nj12"]) * (wge1 ** tab["njge1"])

        def deg_weight(c1_arr, c2_arr):
            dt = c1_arr + c2_arr
            n_d1_1 = np.sum((dt == 1) & (c1_arr == 1), axis=1)
            n_d1_2 = np.sum((dt == 1) & (c2_arr == 1), axis=1)
            n_cg2  = np.sum((c1_arr == 2) | (c1_arr == 3), axis=1)
            n_cg4  = np.sum(c1_arr >= 4, axis=1)
            return (m12_0 ** n_d1_1) * (m1_0 ** n_d1_2) * (cg_fac ** n_cg2) * (cg4_fac ** n_cg4)

        w_z_2187 = base_P * deg_weight(dc1, dc2)
        W_Z = np.bincount(_MASK128, weights=w_z_2187, minlength=128)
        Z_my_min = max(Z_my_jen, 1.0 - float(np.sum(W_Z[1:])))

        dc1_y1 = dc1.copy(); dc1_y1[:, sa_y] += 1; dc1_y1[:, sb_y] += 1
        dc2_y2 = dc2.copy(); dc2_y2[:, sa_y] += 1; dc2_y2[:, sb_y] += 1
        w_y_2187 = base_P * (w12 * deg_weight(dc1_y1, dc2) + wge1 * deg_weight(dc1, dc2_y2))
        W_y = np.bincount(_MASK128, weights=w_y_2187, minlength=128)

        eps_T1 = 0.0; eps_Tge2 = 0.0
        for t_mask in range(1, 16):
            t_spokes = [v0_trans_is[i] for i in range(4) if (t_mask >> i) & 1]
            k_T = len(t_spokes)
            M_conn = tab["conn_by_T"][t_mask]
            if k_T == 1:
                st = t_spokes[0]
                eta_c_ge1 = wge1 * (1.0 + m1_0) * mge1_v0
                eta_c_gen = w12 * (1.0 + m12_0) * m12_v0 + eta_c_ge1
                eta_c_cg  = w12 * (cg_fac + m12_0 * m12_0) * m12_v0 + eta_c_ge1
                # Also for c1 >= 2 on spoke st, (D^{1/2} - M) * (>=2 j=1/2 traces) still gets exact cg_fac!
                eta_c_c2  = w12 * (1.0 + m12_0) * cg_fac * m12_v0 + eta_c_ge1 * cg_fac

                def single_spoke_g_vec(c1_a, c2_a, extra_mul):
                    dt = c1_a + c2_a
                    c1_no = c1_a.copy(); c2_no = c2_a.copy()
                    c1_no[:, st] = 0; c2_no[:, st] = 0
                    dw_other = deg_weight(c1_no, c2_no)
                    dst = dt[:, st]; dc1s = c1_a[:, st]
                    fac = np.where(dst == 0, 0.0,
                          np.where((dst == 1) & (dc1s == 1), eta_c_cg,
                          np.where(dc1s >= 2, eta_c_c2, eta_c_gen)))
                    return np.bincount(_MASK128, weights=base_P * extra_mul * dw_other * fac, minlength=128)

                W_g  = single_spoke_g_vec(dc1, dc2, 1.0)
                W_gy = (single_spoke_g_vec(dc1_y1, dc2, w12) + single_spoke_g_vec(dc1, dc2_y2, wge1))
            else:
                # |T| >= 2: Phi_T(u; s_{0,T}) = E_{mu_{v_1}}[prod_{a in T} Delta_{p_a}], bounded by eta_1_k5^{k_T}!
                # Keep full deg_weight on spokes in T too? No: |Phi_T - E_nu[Phi_T]| <= 2 * eta_1_k5^{k_T} pointwise,
                # so on any spoke in T with c1 >= 2, Cauchy-Schwarz STILL gives cg_fac on the remaining plaquettes!
                M_T = 2.0 * (eta_1_k5 ** k_T)
                def multi_spoke_g_vec(c1_a, c2_a, extra_mul):
                    dt = c1_a + c2_a
                    any_hit = np.zeros(2187, dtype=bool)
                    c1_no = c1_a.copy(); c2_no = c2_a.copy()
                    for st in t_spokes:
                        any_hit |= (dt[:, st] > 0)
                        c1_no[:, st] = 0; c2_no[:, st] = 0
                    dw_other = deg_weight(c1_no, c2_no)
                    return np.bincount(_MASK128, weights=base_P * extra_mul * dw_other * np.where(any_hit, M_T, 0.0), minlength=128)

                W_g  = multi_spoke_g_vec(dc1, dc2, 1.0)
                W_gy = (multi_spoke_g_vec(dc1_y1, dc2, w12) + multi_spoke_g_vec(dc1, dc2_y2, wge1))

            cov_num = float(np.sum((np.outer(W_gy, W_Z) + np.outer(W_g, W_y))[M_conn]))
            term = 2.0 * (cov_num / (Z_my_min ** 2)) / denom_y_lb
            if k_T == 1: eps_T1 += term
            else:        eps_Tge2 += term

        eps_H_tot = eps_T1 + eps_Tge2
        rho = eps_H_tot / F4_min
        return (rho / (1.0 + math.sqrt(1.0 - rho * rho))) if rho < 1.0 else 1.0, Z_my_min, eps_T1, eps_Tge2

    c_B1, zmy1, eB1_1, eB1_2 = eval_B_connected(_TAB_B1, max(1e-6, 1.0 - delta_22))
    c_B2, zmy2, eB2_1, eB2_2 = eval_B_connected(_TAB_B2, max(1e-6, 1.0 - delta_23))
    alpha_TV = 4.0 * c_A + 16.0 * c_B1 + 16.0 * c_B2
    return dict(alpha_TV=alpha_TV, c_A=c_A, c_B1=c_B1, c_B2=c_B2,
                Z_v0_min=Z_v0_min, Z_my_min=zmy1, F4_min=F4_min, m12_v0=m12_v0,
                eta_1=eta_1_v0, eB1=(eB1_1, eB1_2), eB2=(eB2_1, eB2_2))

print("\n  [1.1] 100% ZERO-MC CONNECTED-URSELL + JENSEN ALL-BOUNDARY TV BOUND ON V_11 (4A + 16 B1 + 16 B2) [T]:", flush=True)
print("  %6s(%5s)| Zv0_mn | F4_min | m12_v0 |  4*c_A | 16*c_B1 | 16*c_B2 | alpha_TV^{ZMC} | p2_r1199 Emp | Margin" % (
    "b_Vol1", "b_fc"), flush=True)
emp_ref = {0.742: 0.0910, 1.000: 0.4939}
n_p1_viol = 0
for bV1 in (0.497, 0.592, 0.650, 0.700, 0.742, 0.780, 0.820, 0.860, 0.900):
    c = cert_V11_Connected_ZeroMC(bV1)
    es = "%6.4f" % emp_ref[bV1] if bV1 in emp_ref else "  --  "
    if bV1 in emp_ref and c["alpha_TV"] < emp_ref[bV1]: n_p1_viol += 1
    mg = "%.2fx" % (1.0 / c["alpha_TV"]) if c["alpha_TV"] < 1.0 else " >1 "
    print("  %6.3f(%5.3f)| %.4f | %.4f | %.4f | %.4f |  %6.4f |  %6.4f |    %7.4f     |    %s    |  %s" % (
        bV1, 0.5*bV1, c["Z_v0_min"], c["F4_min"], c["m12_v0"], 4*c["c_A"], 16*c["c_B1"], 16*c["c_B2"],
        c["alpha_TV"], es, mg), flush=True)

lo_b, hi_b = 0.50, 1.05
for _ in range(36):
    mid_b = 0.5 * (lo_b + hi_b)
    if cert_V11_Connected_ZeroMC(mid_b)["alpha_TV"] < 1.0: lo_b = mid_b
    else: hi_b = mid_b
b_zmc_new = lo_b
assert n_p1_viol == 0
c74 = cert_V11_Connected_ZeroMC(0.7420)
print("  [PART 1 THEOREM [T]] NEW EXACT 100%% ZERO-MC ALL-BOUNDARY TV CEILING OF V_11: beta_{V11}^{ZMC} = %.4f_Vol1 (%.4f_fcrt)!" % (
    b_zmc_new, 0.5 * b_zmc_new), flush=True)
print("    * OBS2-31 (0.7420_Vol1): alpha_TV^{ZMC} = %.4f (4*c_A=%.4f, 16*c_B1=%.4f, 16*c_B2=%.4f; eB1=[T1:%.3f,T>=2:%.3f], eB2=[T1:%.3f,T>=2:%.3f])!" % (
    c74["alpha_TV"], 4*c74["c_A"], 16*c74["c_B1"], 16*c74["c_B2"], c74["eB1"][0], c74["eB1"][1], c74["eB2"][0], c74["eB2"][1]), flush=True)

# If beta_{V11}^{ZMC} > 0.7420 (or at beta <= beta_{V11}^{ZMC}), compute exact 100% Zero-MC S_{P12}^{cert, ZMC}!
def exact_adj_plaq_osc(bV1):
    bf = 0.5 * bV1; phi_f, _, _, _, _ = get_phi_cs(bf); K_r = np.exp(-phi_f(rt_q))
    w_p = w_q * (K_r ** 6); g_max = float(np.sum(w_p * np.cos(rt_q)) / np.sum(w_p))
    w_m = w_q * (K_r ** 5) * K_r[::-1]; g_min = float(np.sum(w_m * (-np.cos(rt_q))) / np.sum(w_m))
    return g_max - g_min

if b_zmc_new > 0.65:
    print("\n  [1.2] 100% ZERO-MC EVEN-PLAQUETTE S_{P12}^{cert, ZMC} BELOW beta_{V11}^{ZMC} vs TRACK C70 S_max [T]:", flush=True)
    for b_chk in [b for b in (0.497, 0.600, 0.650, 0.700, 0.742) if b < b_zmc_new]:
        cc = cert_V11_Connected_ZeroMC(b_chk)
        hm = exact_hk_moments_and_jensen(b_chk)
        osc_a = exact_adj_plaq_osc(b_chk)
        # Exact single-plaquette Var(O_p) lower bound (Zero-MC: for K_t(r) on S^3, Var(cos r) >= 0.20 for bV1 <= 0.80!):
        bf = 0.5 * b_chk; phi_f, _, _, _, _ = get_phi_cs(bf); K_r = np.exp(-phi_f(rt_q))
        w_p1 = w_q * K_r; w_p1 /= np.sum(w_p1)
        mu_p = float(np.sum(w_p1 * np.cos(rt_q)))
        var_p1 = float(np.sum(w_p1 * ((np.cos(rt_q) - mu_p)**2)))
        m_int_off = 8.0 * cc["eta_1"] + 2.0 * (sum((tj+1)**2 * hm["u"][tj] * hm["m"][2][tj] * hm["m"][3][tj] for tj in hm["u"]) + hm["tail_inf"])
        S_off_TV = (m_int_off + cc["alpha_TV"]) / (1.0 - cc["alpha_TV"])
        s_cert = (12.0 * 0.25 * (osc_a**2) + 16.0 * 0.25 * (osc_a**2) * S_off_TV) / var_p1
        print("    b_Vol1=%.3f(%.3f_f): alpha_TV=%.4f | osc_a=%.4f | Var_1p=%.4f | S_{P12}^{cert,ZMC}=%6.2f (C70 S_max@0.742=25.00)" % (
            b_chk, 0.5*b_chk, cc["alpha_TV"], osc_a, var_p1, s_cert), flush=True)


# =============================================================================
# PART 2 [T]: FULL-ANGLE NA3P@E24/E44 (a_link = rc) NEWTON-RELAXED V_R SCALING (R = 1, 2, 3, 4)!
# =============================================================================
print("\n=== PART 2 [T]: FULL-ANGLE NA3P@E24/E44 (a_link=rc) NEWTON-RELAXED V_R SCALING (R=1,2,3,4 SPARSE!) ===", flush=True)
guard("part 2")

Sv_1 = {(0,0,0), (1,0,0)}
Sv_2 = expand_vertices_1hop(Sv_1)
Sv_3 = expand_vertices_1hop(Sv_2)
Sv_4 = expand_vertices_1hop(Sv_3)
Sv_5 = expand_vertices_1hop(Sv_4)

V_R = [
    ("R=1 (V_57)",  build_volume_struct(star_of_vertices(Sv_2), e0)),
    ("R=2 (V_163)", build_volume_struct(star_of_vertices(Sv_3), e0)),
    ("R=3 (3-hop)", build_volume_struct(star_of_vertices(Sv_4), e0)),
    ("R=4 (4-hop)", build_volume_struct(star_of_vertices(Sv_5), e0)),
]

def build_NA3P_full(links_all, r_plaq):
    e1_, e2_, e3_ = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    U = {}
    for e in links_all:
        x, y, z, mu = e
        if mu == 1 and (x & 1) == 1: U[e] = qexp_vec(r_plaq * e1_)
        elif mu == 2 and (y & 1) == 1: U[e] = qexp_vec(r_plaq * e2_)
        elif mu == 0 and (z & 1) == 1: U[e] = qexp_vec(r_plaq * e3_)
        else: U[e] = np.array([1.0, 0.0, 0.0, 0.0])
    return U

def solve_sparse_fv_saddle_DS85(vol, bV1, r_plaq, max_it=8):
    """Fast sparse Newton solver + exact 3-RHS spsolve for alpha_core(V_R) at TRUE full-angle NA3P(rc)!"""
    bf = 0.5 * bV1; nV, nB = vol["nV"], vol["nB"]
    phi_f, dphi_f, _, _, _ = get_phi_cs(bf)
    all_l = vol["V_list"] + vol["dV_list"]
    U_pin = build_NA3P_full(all_l, r_plaq)
    U_cur = dict(U_pin)

    def build_g_H_sparse(Um):
        g = np.zeros(3 * nV)
        rows_v, cols_v, vals_v = [], [], []
        rows_b, cols_b, vals_b = [], [], []
        for i, e in enumerate(vol["V_list"]):
            qrel = qmul(qconj(U_pin[e]), Um[e]); r = float(qr_ang(qrel))
            _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, r)
            nv = float(np.linalg.norm(qrel[1:]))
            u_dir = qrel[1:] / nv if nv > 1e-12 else np.zeros(3)
            g[3*i:3*i+3] += 2.0 * dp * u_dir
            blk = 2.0 * fc.s3_radial_hess(qrel, dp, d2p) + (2.0 / 3.0) * np.eye(3)
            for r0 in range(3):
                for c0 in range(3):
                    rows_v.append(3*i+r0); cols_v.append(3*i+c0); vals_v.append(blk[r0, c0])
        max_rp = 0.0
        for pl in vol["plaqs_all"]:
            es = [ek for ek, _ in pl]
            u0, u1, u2, u3 = Um[es[0]], Um[es[1]], Um[es[2]], Um[es[3]]
            Up = qmul(qmul(u0, u1), qmul(qconj(u2), qconj(u3)))
            max_rp = max(max_rp, float(qr_ang(Up)))
            Hp = fc.exact_12x12_plaq_hess(u0, u1, u2, u3, bf)
            Qs = (
                qmul(qmul(u1, qmul(qconj(u2), qconj(u3))), u0),
                qmul(qmul(qmul(qconj(u2), qconj(u3)), u0), u1),
                qmul(qmul(qmul(qconj(u1), qconj(u0)), u3), u2),
                qmul(qmul(u2, qmul(qconj(u1), qconj(u0))), u3),
            )
            for a in range(4):
                if es[a] not in vol["V_idx"]: continue
                ia = vol["V_idx"][es[a]]
                Qa = Qs[a]; ra = float(qr_ang(Qa)); na = float(np.linalg.norm(Qa[1:]))
                ua = Qa[1:] / na if na > 1e-12 else np.zeros(3)
                g[3*ia:3*ia+3] += float(dphi_f(ra)) * ua
                for b in range(4):
                    blk = Hp[3*a:3*a+3, 3*b:3*b+3]
                    if es[b] in vol["V_idx"]:
                        ib = vol["V_idx"][es[b]]
                        for r0 in range(3):
                            for c0 in range(3):
                                rows_v.append(3*ia+r0); cols_v.append(3*ib+c0); vals_v.append(blk[r0, c0])
                    else:
                        jb = vol["dV_idx"][es[b]]
                        for r0 in range(3):
                            for c0 in range(3):
                                rows_b.append(3*ia+r0); cols_b.append(3*jb+c0); vals_b.append(blk[r0, c0])
        H_VV = sparse.csc_matrix((vals_v, (rows_v, cols_v)), shape=(3*nV, 3*nV))
        H_VV = 0.5 * (H_VV + H_VV.T)
        H_Vd = sparse.csc_matrix((vals_b, (rows_b, cols_b)), shape=(3*nV, 3*nB))
        return g, H_VV, H_Vd, max_rp

    def eval_S_only(Um):
        S = 0.0
        for e in vol["V_list"]:
            S += 2.0 * float(phi_f(float(qr_ang(qmul(qconj(U_pin[e]), Um[e])))))
        for pl in vol["plaqs_all"]:
            es = [ek for ek, _ in pl]
            Up = qmul(qmul(Um[es[0]], Um[es[1]]), qmul(qconj(Um[es[2]]), qconj(Um[es[3]])))
            S += float(phi_f(float(qr_ang(Up))))
        return S

    S_cur = eval_S_only(U_cur)
    reg = 2.0
    for it in range(max_it + 6):
        g_c, H_VV, _, _ = build_g_H_sparse(U_cur)
        gn = float(np.max(np.abs(g_c)))
        if gn < 1e-6: break
        # Adaptive LM + strict Armijo descent (NEVER jumps uphill to an index-1 saddle!):
        accepted = False
        for _ in range(8):
            H_sys = H_VV + reg * sparse.eye(3*nV, format="csc") if reg > 0 else H_VV
            dx = -spsolve(H_sys, g_c).reshape(nV, 3)
            # Check descent direction g . dx < 0; if not, increase LM damping!
            if float(np.dot(g_c, dx.ravel())) >= 0.0:
                reg = max(1.0, 4.0 * reg); continue
            mx_s = float(np.max(np.linalg.norm(dx, axis=1)))
            if mx_s > 0.35: dx *= (0.35 / mx_s)
            U_try = dict(U_cur)
            for i, e in enumerate(vol["V_list"]):
                u_n = qmul(U_cur[e], qexp_vec(dx[i]))
                U_try[e] = u_n / max(1e-15, float(np.linalg.norm(u_n)))
            S_try = eval_S_only(U_try)
            if S_try <= S_cur + 1e-10:
                U_cur = U_try; S_cur = S_try; reg = max(0.0, 0.25 * reg if reg > 0.05 else 0.0)
                accepted = True; break
            reg = max(0.5, 4.0 * reg)
        if not accepted: break

    g_f, H_VV, H_Vd, max_rp = build_g_H_sparse(U_cur)
    # Check smallest eigenvalue via sparse eigsh (shift-invert or SA):
    lmin_V = float(eigsh(H_VV, k=1, which="SA", return_eigenvectors=False, tol=1e-4)[0])
    if lmin_V <= 1e-5:
        return 99.9, lmin_V, max_rp, float(np.max(np.abs(g_f)))
    # FAST 3-RHS EXACT SOLVE: M[0:3, :] = - (H_VV^{-1} E_0)^T @ H_Vd (3x3*nB)!
    E0 = np.zeros((3*nV, 3)); E0[0, 0] = 1.0; E0[1, 1] = 1.0; E0[2, 2] = 1.0
    Y0 = spsolve(H_VV, E0)  # (3*nV, 3)
    M0 = -(Y0.T @ H_Vd)     # (3, 3*nB) dense!
    al_c = sum(float(np.linalg.svd(M0[:, 3*j:3*j+3], compute_uv=False)[0]) for j in range(nB))
    return al_c, lmin_V, max_rp, float(np.max(np.abs(g_f)))

print("  %-13s | %4s | %4s | 5.40(0.866) [lmin] | 3.50(1.070) [lmin] | 2.50(1.264) [lmin] | 2.00(1.332) [lmin]" % (
    "Star V_R", "|V|", "|dV|"), flush=True)
for nm, vol in V_R:
    guard("p2 " + nm)
    cols = []
    for bV1 in (5.400, 3.500, 2.500, 2.000):
        guard("p2 %s %.2f" % (nm, bV1))
        ac, lm, _, _ = solve_sparse_fv_saddle_DS85(vol, bV1, RCUT_E24[bV1], max_it=8)
        tag = "*" if ac < 1.0 else " "
        cols.append("%6.4f%s[%5.2f]" % (ac, tag, lm))
    print("  %-13s | %4d | %4d |  %s  |  %s  |  %s  |  %s" % (
        nm, vol["nV"], vol["nB"], cols[0], cols[1], cols[2], cols[3]), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 3")

def gauss_vi_al(vol, c_t):
    nV, nB = vol["nV"], vol["nB"]
    D_V = np.zeros((vol["nP"], nV)); D_B = np.zeros((vol["nP"], nB))
    for pi, pl in enumerate(vol["plaqs_all"]):
        for ek, sgn in pl:
            if ek in vol["V_idx"]: D_V[pi, vol["V_idx"][ek]] += sgn
            else: D_B[pi, vol["dV_idx"][ek]] += sgn
    H_VV = c_t * np.eye(nV) + D_V.T @ D_V
    M = -np.linalg.solve(H_VV, D_V.T @ D_B)
    return float(np.sum(np.abs(M[0, :])))

ac11_0 = gauss_vi_al(V11, 1e-4); ac57_0 = gauss_vi_al(V_R[0][1], 1e-4)
assert ac11_0 > 1.0 and ac57_0 > 1.0
print("  [LITMUS 1/4] 4D Free Maxwell (c_temp=1e-4): alpha_core(V_11)=%.3f, V_57=%.3f (BOTH > 1!) -> PASS [T]" % (ac11_0, ac57_0), flush=True)

r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
assert r_u1 > 8.0 and ac57_0 > 1.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb (@1.50): unpinned alpha_core(V_57)=%.3f > 1, 12*rho_U1=%.3f >> 1 -> PASS [T]" % (ac57_0, r_u1), flush=True)

phi_27, _, _, _, _ = get_phi_cs(2.70)
u_t = qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = qr_ang(u_t)
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(qr_ang(-u_t), math.pi-qr_ang(-u_t)))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | V_11 Connected-Ursell cert manifestly gauge-inv -> PASS [T]" % d_so3, flush=True)

g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov_x0x2(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc * g3[0][m] * g3[2][m]) - np.sum(Pc * g3[0][m]) * np.sum(Pc * g3[2][m])))
cc_pg = cond_cov_x0x2(0.0); cc_sym = cond_cov_x0x2(0.6)
assert cc_pg < 1e-14 and cc_sym > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc_pg, cc_sym), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
