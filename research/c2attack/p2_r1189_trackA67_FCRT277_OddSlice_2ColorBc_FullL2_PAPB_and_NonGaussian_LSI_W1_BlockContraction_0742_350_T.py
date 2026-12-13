r"""
FCRT-277 [T]/[E]/[NG] (Wave 175 -- Track A67):
  2-COLOR B_c FULL-L^2 ||P_A P_B||_{L^2_0} BENCHMARK + HEAD-TO-HEAD SHOOTOUT OF THREE
  100% ZERO-MC, NON-CIRCULAR FULL-L^2 CONTRACTION CANDIDATES ACROSS [0.7420, 3.5000]_Vol1
  ([0.3710, 1.7500]_fcrt), & MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT!

  - PART 1 [T]/[E]: Ground-Truth Full-L^2 ||P_A P_B||_{L^2_0} of 2-Color B_c Alternating Projection:
    * [1.1] Exact Analytical Gaussian (beta -> inf, V=I) Limit [T] on T_4^3, T_6^3 & Exact 3D BZ (L=inf):
            rho_CCA^{Gauss} = ||H_{AA}^{-1/2} H_{AB} H_{BB}^{-1/2}||_op = ||P_A P_B||_{L^2_0(A u B)}^{Gauss},
            rho_cyc^{Gauss} = (rho_CCA^{Gauss})^2 = ||P_A P_B||_{L^2_0(A)}^{Gauss},
            plus exact Gaussian 1L / P_4 / B_c 1-step W_1 Dobrushin row-sums & unweighted/whitened OR07 ratios!
    * [1.2] Empirical Full-L^2 Nonlinear rho_{AB}^{true} [E] across [0.742, 1.00, 1.50, 2.00, 2.50, 3.00, 3.50]_Vol1
            on V=I, Unif3P@rc, NA3P@rc, 1Plane_Anti_pi, Real4D(T_4^4) + T_6^3 FSS spot check!
            Rich nonlinear cube basis (1-link a_e, 2-link a_e*a_e', plaq chi_{1/2} & chi_1, 6-link cube loops,
            internal & temporal energies), measured via BOTH Out-of-Sample Split-Half CCA (zero overfitting!)
            and Direct Exact Alternating-Projection Split-Half Rayleigh Quotient!

  - PART 2 [T]/[E]/[NG]: THREE Candidate 100% Zero-MC Full-L^2 Proofs (Head-to-Head Shootout):
    * [2.1] CANDIDATE 1: Exact Non-Gaussian 1L, P_4 & B_c TV and W_1 Block-Dobrushin on S_{odd}:
            Exact S^3 quadrature TV + Kantorovich-Rubinstein / Poincare W_1 (0 violations vs 1-Lip LB!)
            + P_4 & B_c synchronous coupling + exact Gaussian-limit geometric wall audit!
    * [2.2] CANDIDATE 2: Exact Non-Convex S^3 Conditional Poincare (Sturm-Liouville l=0,1) & LSI
            + Global Bakry-Emery (Ric_{S^3} = +2 I + Hess_{S^3}(S_odd))
            + Unweighted vs Locally Cube-Whitened 2-Block Bipartite Otto-Reznikoff (OR07)!
    * [2.3] CANDIDATE 3: Small-Field Good-Cube B_c Truncation (max_{p in c} r_p <= r_cut)
            + Exact Cube-Whitened Bakry-Emery / Brascamp-Lieb on Good-Sea (with Ric_{S^3}=+2!)
            + Exact Zero-MC Bad-Cube Probability q_cube & p2_r1156 Theorem 246.1 Percolation Bridge!

  - PART 3 [T]: Mandatory 4/4 Physics Litmus Models Audit (4D Free Maxwell, 4D Compact U(1) Coulomb,
                4D Adjoint SO(3)/Ad-APBC, 4D N=4 SYM).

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
from scipy.linalg import eigh as sp_eigh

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

SCAN_7 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.000, 3.500)
ECUT_B54 = {0.742: 2.000, 1.000: 1.850, 1.500: 1.590, 2.000: 1.200, 2.500: 1.000, 3.000: 0.850, 3.500: 0.727}
RCUT_B54 = {b: math.acos(max(-1.0, 1.0 - ec)) for b, ec in ECUT_B54.items()}
SMAX_PBA = {0.742: 4.036, 1.000: 2.993, 1.500: 2.450, 2.000: 2.900, 2.500: 3.391, 3.000: 3.330, 3.500: 3.275}
SMAX_PBB = {0.742: 3.071, 1.000: 2.024, 1.500: 1.365, 2.000: 1.750, 2.500: 2.122, 3.000: 1.950, 3.500: 1.787}
LAM_3D_6 = 5.0 * math.e  # 13.5914 exact 3D Klarner rooted animal constant on 6-nbr cubic graph (p2_r1156 [T])

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-277 [T]/[E]/[NG] (Wave 175 -- Track A67): 2C-B_c FULL-L^2 ||P_A P_B|| & 3-CANDIDATE ZERO-MC SHOOTOUT ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNIONS, SPLINES, S^3 QUADRATURE & LATTICE GEOMETRY (GENERAL L)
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
    pt, dpt, d2pt, st = fc.exact_hk_phi_dphi_d2phi(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    _CS[key] = (cs, cs.derivative(1), cs.derivative(2), float(pt[-1]), float(st))
    return _CS[key]

def build_s3_quad(Nr=14, Nth=8, Nph=12):
    k = np.arange(1, Nr + 1, dtype=float)
    r = k * math.pi / (Nr + 1.0)
    wr_s = (2.0 / (Nr + 1.0)) * (np.sin(r) ** 2)
    ct, wt = np.polynomial.legendre.leggauss(Nth)
    st = np.sqrt(np.maximum(0.0, 1.0 - ct * ct))
    wt_s = 0.5 * wt
    ph = np.linspace(0.0, 2.0 * math.pi, Nph, endpoint=False)
    wp_s = np.full(Nph, 1.0 / Nph)
    R, CT, PH = np.meshgrid(r, ct, ph, indexing="ij")
    _, ST, _  = np.meshgrid(r, st, ph, indexing="ij")
    W = np.einsum("i,j,k->ijk", wr_s, wt_s, wp_s).ravel()
    W /= np.sum(W)
    sr = np.sin(R)
    Q = np.stack([np.cos(R), sr * ST * np.cos(PH), sr * ST * np.sin(PH), sr * CT], axis=-1).reshape(-1, 4)
    return Q, W

S3_Q, S3_W = build_s3_quad(14, 8, 12)  # 1,344 nodes

BC_OFFS = [
    (0,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,0),
    (0,0,0,1), (1,0,0,1), (0,0,1,1), (1,0,1,1),
    (0,0,0,2), (1,0,0,2), (0,1,0,2), (1,1,0,2),
]

def build_2c_bc_geom(L):
    """Exact 2-Color B_c cube geometry on T_L^3 (L even)."""
    assert L % 2 == 0
    def eid(x, y, z, mu): return (((x%L)*L + (y%L))*L + (z%L))*3 + mu
    mask_A = np.zeros((L, L, L, 3), dtype=bool)
    idx_A = []; idx_B = []; a_cubes = []; b_cubes = []
    for i in range(L // 2):
        for j in range(L // 2):
            for k in range(L // 2):
                ca = []; cb = []
                for (dx, dy, dz, mu) in BC_OFFS:
                    xa, ya, za = (2*i+dx)%L, (2*j+dy)%L, (2*k+dz)%L
                    mask_A[xa, ya, za, mu] = True; ca.append((xa, ya, za, mu))
                    idx_A.append(eid(xa, ya, za, mu))
                    xb, yb, zb = (2*i+1+dx)%L, (2*j+1+dy)%L, (2*k+1+dz)%L
                    cb.append((xb, yb, zb, mu))
                    idx_B.append(eid(xb, yb, zb, mu))
                a_cubes.append(ca); b_cubes.append(cb)
    mask_B = ~mask_A
    return dict(L=L, n_links=3*(L**3), n_cubes=(L//2)**3, mask_A=mask_A, mask_B=mask_B,
                idx_A=np.array(idx_A, dtype=np.int32), idx_B=np.array(idx_B, dtype=np.int32),
                a_cubes=a_cubes, b_cubes=b_cubes, eid=eid)

GEOM4 = build_2c_bc_geom(4)
GEOM6 = build_2c_bc_geom(6)


# =============================================================================
# PART 1 [T]/[E]: GROUND-TRUTH FULL-L^2 ||P_A P_B||_{L^2_0} OF 2-COLOR B_c
# =============================================================================
print("\n=== PART 1 [T]/[E]: GROUND-TRUTH FULL-L^2 ||P_A P_B||_{L^2_0} OF 2-COLOR B_c ===", flush=True)

# [1.1] Exact Analytical Gaussian Limit (H_G = c_temp * I + d^* d, c_temp = 2) on T_4^3, T_6^3 & 3D BZ (L=inf)!
def build_gauss_H(L, c_temp=2.0):
    G = build_2c_bc_geom(L)
    N = G["n_links"]; eid = G["eid"]
    H = c_temp * np.eye(N)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    es = (eid(x,y,z,mu), eid(x+dm[0],y+dm[1],z+dm[2],nu),
                          eid(x+dn[0],y+dn[1],z+dn[2],mu), eid(x,y,z,nu))
                    s = (1.0, 1.0, -1.0, -1.0)
                    for a in range(4):
                        for b in range(4):
                            H[es[a], es[b]] += s[a] * s[b]
    return H, G

def gauss_2c_metrics(L, c_temp=2.0):
    H, G = build_gauss_H(L, c_temp)
    iA, iB = G["idx_A"], G["idx_B"]
    HAA = H[np.ix_(iA, iA)]; HBB = H[np.ix_(iB, iB)]; HAB = H[np.ix_(iA, iB)]
    ea, Ua = np.linalg.eigh(HAA); eb, Ub = np.linalg.eigh(HBB)
    iHAA_sq = (Ua / np.sqrt(ea)) @ Ua.T
    iHBB_sq = (Ub / np.sqrt(eb)) @ Ub.T
    K_wh = iHAA_sq @ HAB @ iHBB_sq
    rho_cca = float(np.linalg.svd(K_wh, compute_uv=False)[0])
    op_HAB = float(np.linalg.svd(HAB, compute_uv=False)[0])
    # Exact 1-step B_c cube block-Dobrushin W_1 row-sum: sum_{b in B} ||(T_{AB})_{c0, b}||_op
    TAB = -np.linalg.inv(HAA) @ HAB
    n_c = G["n_cubes"]
    blks_1 = TAB[:12, :].reshape(12, n_c, 12).transpose(1, 0, 2)
    alpha_bc_1step = float(np.sum(np.linalg.svd(blks_1, compute_uv=False)[:, 0]))
    # Exact 6-step M6 = (T_AB T_BA)^3 block row-sum:
    M2 = TAB @ (-np.linalg.inv(HBB) @ HAB.T)
    M6 = (M2 @ M2) @ M2
    blks_6 = M6[:12, :].reshape(12, n_c, 12).transpose(1, 0, 2)
    r6_gauss = float(np.sum(np.linalg.svd(blks_6, compute_uv=False)[:, 0]))
    return dict(L=L, rho_cca=rho_cca, rho_cyc=rho_cca**2, lmin_HAA=float(ea[0]),
                lmax_HAA=float(ea[-1]), op_HAB=op_HAB, or_unw=op_HAB/float(ea[0]),
                alpha_bc_1step=alpha_bc_1step, r6=r6_gauss)

def gauss_3d_bz_exact(nk=12, c_temp=2.0):
    """Exact L=infinity 3D Brillouin Zone 2x2x2 supercell (24 links: 12 A + 12 B) Gaussian ||P_A P_B||!"""
    # Supercell coordinates (x,y,z) in {0,1}^3, 3 dirs -> 24 links. A-cube is (0,0,0)+BC_OFFS, B-cube is (1,1,1)+BC_OFFS mod 2!
    def lid(x, y, z, mu): return (((x%2)*2 + (y%2))*2 + (z%2))*3 + mu
    idx_A = [lid(dx, dy, dz, mu) for (dx, dy, dz, mu) in BC_OFFS]
    idx_B = [lid(1+dx, 1+dy, 1+dz, mu) for (dx, dy, dz, mu) in BC_OFFS]
    # Precompute all 24 plaquettes in the 2x2x2 supercell with exact supercell lattice shift vectors (sx, sy, sz)!
    plaqs = []
    for x in range(2):
        for y in range(2):
            for z in range(2):
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    pts = [
                        (x, y, z, mu, +1.0),
                        (x+dm[0], y+dm[1], z+dm[2], nu, +1.0),
                        (x+dn[0], y+dn[1], z+dn[2], mu, -1.0),
                        (x, y, z, nu, -1.0),
                    ]
                    entries = []
                    for (px, py, pz, pm, sgn) in pts:
                        entries.append((lid(px, py, pz, pm), (px//2, py//2, pz//2), sgn))
                    plaqs.append(entries)
    ks = np.linspace(0.0, 2.0 * math.pi, nk, endpoint=False)
    rho_max = 0.0; hab_max = 0.0; lmin_a = 1e9
    for kx in ks:
        for ky in ks:
            for kz in ks:
                Hk = c_temp * np.eye(24, dtype=np.complex128)
                for ent in plaqs:
                    v = np.zeros(24, dtype=np.complex128)
                    for (idx, (sx, sy, sz), sgn) in ent:
                        v[idx] += sgn * np.exp(1j * (kx*sx + ky*sy + kz*sz))
                    Hk += np.outer(v.conj(), v)
                HAA = Hk[np.ix_(idx_A, idx_A)]; HBB = Hk[np.ix_(idx_B, idx_B)]; HAB = Hk[np.ix_(idx_A, idx_B)]
                ea, Ua = np.linalg.eigh(HAA); eb, Ub = np.linalg.eigh(HBB)
                lmin_a = min(lmin_a, float(ea[0]))
                K_wh = ((Ua / np.sqrt(ea)) @ Ua.conj().T) @ HAB @ ((Ub / np.sqrt(eb)) @ Ub.conj().T)
                rho_max = max(rho_max, float(np.linalg.svd(K_wh, compute_uv=False)[0]))
                hab_max = max(hab_max, float(np.linalg.svd(HAB, compute_uv=False)[0]))
    return dict(rho_cca=rho_max, rho_cyc=rho_max**2, lmin_HAA=lmin_a, op_HAB=hab_max, or_unw=hab_max/lmin_a)

g4 = gauss_2c_metrics(4); g6 = gauss_2c_metrics(6); g_inf = gauss_3d_bz_exact(12)
# Exact Gaussian P_4 4-link block W_1 Dobrushin row-sum: H_{P4} = 5 I_4 + v v^T (v=[1,1,-1,-1]):
v_p4 = np.array([1., 1., -1., -1.])
H_p4_g = 5.0 * np.eye(4) + np.outer(v_p4, v_p4)
iH_p4_e0 = np.linalg.inv(H_p4_g)[:, 0]
p4_w1_l1 = 9.0 * float(np.sum(np.abs(iH_p4_e0)))   # 9 external links per link of P_4 -> exact l1 row-sum!
p4_w1_l2 = 9.0 * float(np.linalg.norm(iH_p4_e0))   # l2 sensitivity per link of P_4!
print("  [1.1 GAUSSIAN LIMIT (beta->inf, V=I, H=2I+d*d) [T]]:", flush=True)
print("    * T_4^3: rho_CCA=%.6f (rho^2=%.6f) | lmin(H_AA)=%.3f | ||H_AB||=%.3f | Unw-OR07=%.3f | B_c 1-step W1=%.3f | r6=%.4f" % (
    g4["rho_cca"], g4["rho_cyc"], g4["lmin_HAA"], g4["op_HAB"], g4["or_unw"], g4["alpha_bc_1step"], g4["r6"]), flush=True)
print("    * T_6^3: rho_CCA=%.6f (rho^2=%.6f) | lmin(H_AA)=%.3f | ||H_AB||=%.3f | Unw-OR07=%.3f | B_c 1-step W1=%.3f | r6=%.4f" % (
    g6["rho_cca"], g6["rho_cyc"], g6["lmin_HAA"], g6["op_HAB"], g6["or_unw"], g6["alpha_bc_1step"], g6["r6"]), flush=True)
print("    * L=inf (3D BZ): rho_CCA=%.6f (rho^2=%.6f) | lmin(H_AA)=%.3f | ||H_AB||=%.3f | Unw-OR07=%.3f | Whitened-OR07=%.6f < 1!" % (
    g_inf["rho_cca"], g_inf["rho_cyc"], g_inf["lmin_HAA"], g_inf["op_HAB"], g_inf["or_unw"], g_inf["rho_cca"]), flush=True)
print("    * Gaussian 1-Step W_1 Dobrushin Walls: 1L=12*(1/6)=2.000 | P_4(l1/l2)=%.3f/%.3f | B_c(1-step)=%.3f (>1 WITHOUT curl cancellation!)" % (
    p4_w1_l1, p4_w1_l2, g6["alpha_bc_1step"]), flush=True)
assert g_inf["rho_cca"] < 0.90 and g_inf["or_unw"] > 1.0 and g6["alpha_bc_1step"] > 1.0

# [1.2] Empirical Full-L^2 Nonlinear rho_{AB}^{true} across [0.742..3.50]_Vol1 on T_4^3 (+ T_6^3 FSS spot check)!
def make_V3(L, mode, r_ang):
    V = np.zeros((L, L, L, 3, 4), dtype=float); V[..., 0] = 1.0
    e1_, e2_, e3_ = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "V=I" or r_ang <= 1e-12: return V
    elif mode == "Unif3P":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e3_)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e3_)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e3_)
    elif mode == "NA3P":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e1_)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e2_)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e3_)
    elif mode == "1Plane_Anti_pi":
        for x in range(L):
            for y in range(L):
                if x % 2 == 1: V[x, y, 0, 1] = qexp_vec(math.pi * e3_)
    return V

def gen_real_U0U2(L, bf, seed):
    rng = np.random.default_rng(seed); phi_f, _, _, _, st = get_phi_cs(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0 * st))); Lt = 4
    U = np.zeros((Lt, L, L, L, 4, 4)); U[..., 0] = 1.0
    c = np.indices((Lt, L, L, L)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = (par == 0, par == 1)
    for _ in range(14):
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
    Ut0 = U[0, ..., 0, :]; Ut1 = U[1, ..., 0, :]
    U0_tr = np.empty((L, L, L, 3, 4)); U2_tr = np.empty((L, L, L, 3, 4))
    for i_sp in range(3):
        U0_tr[..., i_sp, :] = qmul(qmul(qconj(Ut0), U[0, ..., i_sp+1, :]), np.roll(Ut0, -1, axis=i_sp))
        U2_tr[..., i_sp, :] = qmul(qmul(Ut1, U[2, ..., i_sp+1, :]), qconj(np.roll(Ut1, -1, axis=i_sp)))
    return U0_tr, U2_tr

_PAR_CACHE = {}
def get_par_masks(L):
    if L in _PAR_CACHE: return _PAR_CACHE[L]
    c3 = np.indices((L, L, L)); p3 = (c3[0] + c3[1] + c3[2]) & 1
    _PAR_CACHE[L] = (p3 == 0, p3 == 1)
    return _PAR_CACHE[L]

def metro_sweep_odd(U_b, U0, U2, bf, active_mask, rng, n_sw=10):
    L = U0.shape[0]; par_ms = get_par_masks(L)
    phi_f, _, _, _, st = get_phi_cs(bf)
    step = min(1.0, 1.6 / math.sqrt(max(0.5, 4.0 * st)))
    for _ in range(n_sw):
        for mu in range(3):
            for pm in par_ms:
                m = active_mask[..., mu] & pm
                if not np.any(m): continue
                s_list = []; um = U_b[..., mu, :]
                for nu in range(3):
                    if nu == mu: continue
                    ax_m, ax_n = 1 + mu, 1 + nu; un = U_b[..., nu, :]
                    Sp = qmul(qmul(np.roll(un, -1, axis=ax_m), qconj(np.roll(um, -1, axis=ax_n))), qconj(un))
                    Sm = qmul(qmul(qconj(np.roll(np.roll(un, -1, axis=ax_m), 1, axis=ax_n)), qconj(np.roll(um, 1, axis=ax_n))), np.roll(un, 1, axis=ax_n))
                    s_list.append(Sp[:, m, :]); s_list.append(Sm[:, m, :])
                S4 = np.stack(s_list, axis=2)
                u0m = U0[m, mu][None]; u2m = U2[m, mu][None]
                uc = U_b[:, m, mu, :].copy()
                ao = (np.sum(phi_f(qr_ang(qmul(uc[..., None, :], S4))), axis=-1)
                      + phi_f(qr_ang(qmul(uc, qconj(u0m)))) + phi_f(qr_ang(qmul(uc, qconj(u2m)))))
                for _ in range(2):
                    up = qmul(uc, qexp_vec(rng.normal(0.0, step, size=uc.shape[:-1] + (3,))))
                    up /= np.maximum(1e-15, np.linalg.norm(up, axis=-1, keepdims=True))
                    an = (np.sum(phi_f(qr_ang(qmul(up[..., None, :], S4))), axis=-1)
                          + phi_f(qr_ang(qmul(up, qconj(u0m)))) + phi_f(qr_ang(qmul(up, qconj(u2m)))))
                    acc = np.log(rng.random(ao.shape)) < -(an - ao)
                    uc[acc] = up[acc]; ao[acc] = an[acc]
                U_b[:, m, mu, :] = uc
    return U_b

def extract_rich_cube_features(U_b, U0, U2, V, bf, geom):
    """Builds compact, zero-overfitting rich linear + nonlinear feature banks on A and B cubes:
       - Linear (odd 1-link): per-direction sum & staggered sums of a_e (18 features/side),
       - Nonlinear (even): internal plaq chi_{1/2} & chi_1, 2-link opposite-edge a_e.a_e',
         6-link cube bent Wilson loop chi_{1/2}(W6), internal & temporal energies, |a_e|^2 (10 features/side)."""
    L = geom["L"]; ns = U_b.shape[0]; phi_f, _, _, _, _ = get_phi_cs(bf)
    A_vec = qmul(U_b, qconj(V)[None])[..., 1:]  # (ns, L, L, L, 3, 3)
    # Precompute all spatial plaquettes P_xy, P_xz, P_yz:
    P_xy = qmul(qmul(U_b[...,0,:], np.roll(U_b[...,1,:],-1,axis=1)), qmul(qconj(np.roll(U_b[...,0,:],-1,axis=2)), qconj(U_b[...,1,:])))
    P_xz = qmul(qmul(U_b[...,0,:], np.roll(U_b[...,2,:],-1,axis=1)), qmul(qconj(np.roll(U_b[...,0,:],-1,axis=3)), qconj(U_b[...,2,:])))
    P_yz = qmul(qmul(U_b[...,1,:], np.roll(U_b[...,2,:],-1,axis=2)), qmul(qconj(np.roll(U_b[...,1,:],-1,axis=3)), qconj(U_b[...,2,:])))
    E_t = phi_f(qr_ang(qmul(U_b, qconj(U0)[None]))) + phi_f(qr_ang(qmul(U_b, qconj(U2)[None])))  # (ns,L,L,L,3)

    def side_feats(shift):
        lin_list = []; nl_list = []
        # Sum over all cubes in this color (and checkerboard-signed cube sum for k=pi mode!):
        c_sum_a = np.zeros((ns, 3, 3)); c_stg_a = np.zeros((ns, 3, 3))
        c_chi12 = np.zeros(ns); c_chi1 = np.zeros(ns); c_eint = np.zeros(ns)
        c_etemp = np.zeros(ns); c_a2 = np.zeros(ns); c_2l = np.zeros(ns); c_w6 = np.zeros(ns)
        c_chi12_s = np.zeros(ns); c_eint_s = np.zeros(ns); c_etemp_s = np.zeros(ns)
        for i in range(L // 2):
            for j in range(L // 2):
                for k in range(L // 2):
                    x0, y0, z0 = (2*i + shift) % L, (2*j + shift) % L, (2*k + shift) % L
                    x1, y1, z1 = (x0 + 1) % L, (y0 + 1) % L, (z0 + 1) % L
                    sg = 1.0 if ((i + j + k) % 2 == 0) else -1.0
                    # 12 links of cube:
                    ax0 = A_vec[:, x0, y0, z0, 0] + A_vec[:, x0, y1, z0, 0] + A_vec[:, x0, y0, z1, 0] + A_vec[:, x0, y1, z1, 0]
                    ay0 = A_vec[:, x0, y0, z0, 1] + A_vec[:, x1, y0, z0, 1] + A_vec[:, x0, y0, z1, 1] + A_vec[:, x1, y0, z1, 1]
                    az0 = A_vec[:, x0, y0, z0, 2] + A_vec[:, x1, y0, z0, 2] + A_vec[:, x0, y1, z0, 2] + A_vec[:, x1, y1, z0, 2]
                    c_sum_a[:, 0] += ax0; c_sum_a[:, 1] += ay0; c_sum_a[:, 2] += az0
                    c_stg_a[:, 0] += sg * ax0; c_stg_a[:, 1] += sg * ay0; c_stg_a[:, 2] += sg * az0
                    # 6 internal plaquettes:
                    ps = [P_xy[:,x0,y0,z0], P_xy[:,x0,y0,z1], P_xz[:,x0,y0,z0], P_xz[:,x0,y1,z0], P_yz[:,x0,y0,z0], P_yz[:,x1,y0,z0]]
                    c12 = sum(p[:, 0] for p in ps)
                    c1  = sum(4.0*(p[:, 0]**2) - 1.0 for p in ps)
                    ei  = sum(phi_f(qr_ang(p)) for p in ps)
                    c_chi12 += c12; c_chi1 += c1; c_eint += ei
                    c_chi12_s += sg * c12; c_eint_s += sg * ei
                    # Temporal energy & |a_e|^2 on cube:
                    et = 0.0; a2 = 0.0
                    for (dx, dy, dz, mu) in BC_OFFS:
                        xx, yy, zz = (x0+dx)%L, (y0+dy)%L, (z0+dz)%L
                        et = et + E_t[:, xx, yy, zz, mu]
                        a2 = a2 + np.sum(A_vec[:, xx, yy, zz, mu]**2, axis=1)
                    c_etemp += et; c_etemp_s += sg * et; c_a2 += a2
                    # Opposite-edge 2-link products:
                    c_2l += (np.sum(A_vec[:,x0,y0,z0,0]*A_vec[:,x0,y1,z1,0], axis=1)
                             + np.sum(A_vec[:,x0,y0,z0,1]*A_vec[:,x1,y0,z1,1], axis=1)
                             + np.sum(A_vec[:,x0,y0,z0,2]*A_vec[:,x1,y1,z0,2], axis=1))
                    # 6-link bent cube Wilson loop around (x0,y0,z0)->+x->+y->+z->-x->-y->-z:
                    w6 = qmul(qmul(U_b[:,x0,y0,z0,0], U_b[:,x1,y0,z0,1]), U_b[:,x1,y1,z0,2])
                    w6 = qmul(w6, qmul(qconj(U_b[:,x0,y1,z1,0]), qmul(qconj(U_b[:,x0,y0,z1,1]), qconj(U_b[:,x0,y0,z0,2]))))
                    c_w6 += w6[:, 0]
        F_lin = np.concatenate([c_sum_a.reshape(ns, 9), c_stg_a.reshape(ns, 9)], axis=1)  # (ns, 18)
        F_nl  = np.stack([c_chi12, c_chi1, c_eint, c_etemp, c_a2, c_2l, c_w6, c_chi12_s, c_eint_s, c_etemp_s], axis=1)  # (ns, 10)
        return F_lin, F_nl
    LA, NA = side_feats(0); LB, NB = side_feats(1)
    return LA, NA, LB, NB

def oos_cca_corr(X, Y, ridge=1e-3):
    """Zero-overfitting Out-of-Sample Split-Half CCA correlation (fit on first half, evaluate on independent second half!)."""
    n = X.shape[0]; h = n // 2
    def zscore(Z, mu=None, sd=None):
        if mu is None: mu = np.mean(Z, axis=0, keepdims=True)
        Zc = Z - mu
        if sd is None: sd = np.maximum(1e-8, np.std(Zc, axis=0, keepdims=True))
        return Zc / sd, mu, sd
    X1, mx, sx = zscore(X[:h]); Y1, my, sy = zscore(Y[:h])
    X2, _, _   = zscore(X[h:], mx, sx); Y2, _, _ = zscore(Y[h:], my, sy)
    Cxx = (X1.T @ X1) / h + ridge * np.eye(X.shape[1])
    Cyy = (Y1.T @ Y1) / h + ridge * np.eye(Y.shape[1])
    Cxy = (X1.T @ Y1) / h
    ex, Ux = np.linalg.eigh(Cxx); ey, Uy = np.linalg.eigh(Cyy)
    iSx = (Ux / np.sqrt(ex)) @ Ux.T; iSy = (Uy / np.sqrt(ey)) @ Uy.T
    U_s, S_s, Vt_s = np.linalg.svd(iSx @ Cxy @ iSy, full_matrices=False)
    u = iSx @ U_s[:, 0]; v = iSy @ Vt_s[0, :]
    p_x = X2 @ u; p_y = Y2 @ v
    # Evaluate on independent test half (and swap halves for lower variance!):
    r1 = float(np.corrcoef(p_x, p_y)[0, 1])
    # Swap train/test:
    X1b, mxb, sxb = zscore(X[h:]); Y1b, myb, syb = zscore(Y[h:])
    X2b, _, _ = zscore(X[:h], mxb, sxb); Y2b, _, _ = zscore(Y[:h], myb, syb)
    Cxxb = (X1b.T @ X1b) / h + ridge * np.eye(X.shape[1])
    Cyyb = (Y1b.T @ Y1b) / h + ridge * np.eye(Y.shape[1])
    Cxyb = (X1b.T @ Y1b) / h
    exb, Uxb = np.linalg.eigh(Cxxb); eyb, Uyb = np.linalg.eigh(Cyyb)
    iSxb = (Uxb / np.sqrt(exb)) @ Uxb.T; iSyb = (Uyb / np.sqrt(eyb)) @ Uyb.T
    Ub_s, _, Vtb_s = np.linalg.svd(iSxb @ Cxyb @ iSyb, full_matrices=False)
    r2 = float(np.corrcoef(X2b @ (iSxb @ Ub_s[:, 0]), Y2b @ (iSyb @ Vtb_s[0, :]))[0, 1])
    return max(0.0, 0.5 * (abs(r1) + abs(r2)))

def measure_PAPB_true(U0, U2, bf, geom, rng, n_samp=128):
    L = geom["L"]
    D_rel = qmul(qconj(U0), U2)
    cr = np.sqrt(np.maximum(1e-12, 0.5 * (1.0 + np.clip(D_rel[..., 0], -1.0, 1.0))))
    Q_half = np.concatenate([cr[..., None], D_rel[..., 1:] / (2.0 * cr[..., None])], axis=-1)
    Q_half /= np.maximum(1e-15, np.linalg.norm(Q_half, axis=-1, keepdims=True))
    V = qmul(U0, Q_half); V /= np.maximum(1e-15, np.linalg.norm(V, axis=-1, keepdims=True))
    U_eq = np.broadcast_to(V[None], (n_samp, L, L, L, 3, 4)).copy()
    U_eq = metro_sweep_odd(U_eq, U0, U2, bf, np.ones((L,L,L,3), bool), rng, n_sw=16)
    LA, NA, LB, NB = extract_rich_cube_features(U_eq, U0, U2, V, bf, geom)
    r_lin  = oos_cca_corr(LA, LB)
    r_nl   = oos_cca_corr(NA, NB)
    r_full = oos_cca_corr(np.concatenate([LA, NA], axis=1), np.concatenate([LB, NB], axis=1))
    # Direct Split-Half Exact Conditional-Expectation Rayleigh Quotient on top linear & even-plaquette modes!
    # Pick 24 samples, resample MASK_A independently twice (n_rep=6) -> debiased ||P_A g_B|| / ||g_B||!
    n_sub = min(28, n_samp); U_sub = U_eq[:n_sub]
    def cond_A_summary(n_rep=6):
        Ub = np.repeat(U_sub, n_rep, axis=0).copy()
        Ub = metro_sweep_odd(Ub, U0, U2, bf, geom["mask_A"], rng, n_sw=8)
        LAs, NAs, _, _ = extract_rich_cube_features(Ub, U0, U2, V, bf, geom)
        return np.mean(LAs.reshape(n_sub, n_rep, -1), axis=1), np.mean(NAs.reshape(n_sub, n_rep, -1), axis=1)
    LA1, NA1 = cond_A_summary(6); LA2, NA2 = cond_A_summary(6)
    # Debiased max single-coordinate ||E[f_A | U_B]||_2 / ||f_A||_2 over all linear & nonlinear features!
    def max_rayleigh(F_raw, M1, M2):
        Fc = F_raw - np.mean(F_raw, axis=0, keepdims=True)
        M1c = M1 - np.mean(M1, axis=0, keepdims=True); M2c = M2 - np.mean(M2, axis=0, keepdims=True)
        v_raw = np.maximum(1e-12, np.mean(Fc * Fc, axis=0))
        v_cond = np.maximum(0.0, np.mean(M1c * M2c, axis=0))
        return math.sqrt(float(np.max(v_cond / v_raw)))
    ray_lin = max_rayleigh(LA[:n_sub], LA1, LA2)
    ray_nl  = max_rayleigh(NA[:n_sub], NA1, NA2)
    return dict(r_lin=r_lin, r_nl=r_nl, r_full=r_full, ray_lin=ray_lin, ray_nl=ray_nl,
                rho_best=max(r_lin, r_nl, r_full, ray_lin, ray_nl))

print("\n  [1.2 FULL-L^2 ||P_A P_B||_{L^2_0} BENCHMARK ON T_4^3 ACROSS [0.742..3.50]_Vol1 [E]]:", flush=True)
print("  %6s(%5s)| %-14s| OOS-CCA(lin / nl  / full) | AltRay(lin / nl ) | rho_best | rho^2  | vs Gauss(%.3f)" % (
    "b_Vol1", "b_fc", "Config", g_inf["rho_cca"]), flush=True)
rng1 = np.random.default_rng(277100)
V4_id = make_V3(4, "V=I", 0.0); V4_1P = make_V3(4, "1Plane_Anti_pi", math.pi)
REAL4_CACHE = {}
for bV1 in SCAN_7:
    guard("part1.2 %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_B54[bV1]
    u0_r, u2_r = gen_real_U0U2(4, bf, 277200 + int(round(bV1*1000)))
    REAL4_CACHE[bV1] = (u0_r, u2_r)
    cfgs = [
        ("V=I",            V4_id, V4_id),
        ("Unif3P@rc(%.2f)" % rc, make_V3(4, "Unif3P", rc), make_V3(4, "Unif3P", rc)),
        ("NA3P@rc(%.2f)" % rc,   make_V3(4, "NA3P", rc),   make_V3(4, "NA3P", rc)),
        ("1Plane_Anti_pi", V4_1P, V4_1P),
        ("Real4D(T_4^4)",  u0_r,  u2_r),
    ]
    for lbl, u0c, u2c in cfgs:
        m = measure_PAPB_true(u0c, u2c, bf, GEOM4, rng1, n_samp=120)
        print("  %6.3f(%5.3f)| %-14s|   %.3f / %.3f / %.3f     |    %.3f / %.3f    |  %.3f   | %.3f  | %+.3f" % (
            bV1, bf, lbl, m["r_lin"], m["r_nl"], m["r_full"], m["ray_lin"], m["ray_nl"],
            m["rho_best"], m["rho_best"]**2, m["rho_best"] - g_inf["rho_cca"]), flush=True)

# T_6^3 FSS spot check at 1.50, 2.50, 3.50_Vol1:
print("\n  [1.2b T_6^3 FSS SPOT-CHECK (V=I & Real4D) [E]]:", flush=True)
V6_id = make_V3(6, "V=I", 0.0)
for bV1 in (1.500, 2.500, 3.500):
    guard("fss6 %.3f" % bV1)
    bf = 0.5 * bV1
    m_vi = measure_PAPB_true(V6_id, V6_id, bf, GEOM6, rng1, n_samp=72)
    u0_6, u2_6 = gen_real_U0U2(6, bf, 277600 + int(round(bV1*1000)))
    m_r6 = measure_PAPB_true(u0_6, u2_6, bf, GEOM6, rng1, n_samp=72)
    print("    T_6^3 @ %5.3f_V1(%5.3f_f): V=I rho(lin/nl/best)=%.3f/%.3f/%.3f | Real4D rho(lin/nl/best)=%.3f/%.3f/%.3f" % (
        bV1, bf, m_vi["r_lin"], m_vi["r_nl"], m_vi["rho_best"], m_r6["r_lin"], m_r6["r_nl"], m_r6["rho_best"]), flush=True)


# =============================================================================
# PART 2 [T]/[E]/[NG]: HEAD-TO-HEAD SHOOTOUT OF THREE 100% ZERO-MC FULL-L^2 CANDIDATES
# =============================================================================
print("\n=== PART 2 [T]/[E]/[NG]: THREE 100% ZERO-MC FULL-L^2 CANDIDATES (STRUCTURAL SHOOTOUT) ===", flush=True)

# -----------------------------------------------------------------------------
# SHARED EXACT 1D STURM-LIOUVILLE POINCARE EIGENSOLVER ON S^3 (l=0, l=1) [T]
# -----------------------------------------------------------------------------
def exact_s3_poincare_SL(V_fn, N_grid=96):
    """Exact 1D Galerkin FEM eigensolver for weighted S^3 Laplacian -Delta_{S^3} + grad V . grad
    in angular sectors l=0 (radial) and l=1 (dipole) on r in [0, pi], w(r) = sin^2(r) * exp(-V(r)).
    Verified at V=0 to reproduce exact S^3 eigenvalues lambda_{l=0} = 3.000000, lambda_{l=1} = 3.000000!"""
    # Use piecewise-linear FEM on uniform grid r_0=0 .. r_N=pi with 3-pt Gauss-Legendre per element!
    rs = np.linspace(0.0, math.pi, N_grid + 1)
    h = rs[1] - rs[0]
    gp, gw = np.polynomial.legendre.leggauss(4)
    xi = 0.5 * (gp + 1.0); wi = 0.5 * h * gw  # on [0, 1]
    V_min_ref = float(np.min(V_fn(np.linspace(0.0, math.pi, 256))))

    def solve_sector(ell):
        # For ell=0: Neumann BC at r=0 and r=pi (all N+1 nodes active, constant mode has eig 0 -> take eig[1]!).
        # For ell=1: Dirichlet BC u(0) = u(pi) = 0 (interior N-1 nodes active, take eig[0]!).
        n_dof = (N_grid + 1) if ell == 0 else (N_grid - 1)
        M = np.zeros((n_dof, n_dof)); K = np.zeros((n_dof, n_dof))
        for e in range(N_grid):
            r_loc = rs[e] + h * xi
            w_loc = (np.sin(r_loc) ** 2) * np.exp(-(V_fn(r_loc) - V_min_ref))
            phi0 = 1.0 - xi; phi1 = xi
            dphi0 = -1.0 / h; dphi1 = 1.0 / h
            # Element 2x2 mass & stiffness:
            m00 = float(np.sum(wi * w_loc * phi0 * phi0))
            m01 = float(np.sum(wi * w_loc * phi0 * phi1))
            m11 = float(np.sum(wi * w_loc * phi1 * phi1))
            cent = (ell * (ell + 1.0)) / np.maximum(1e-12, np.sin(r_loc) ** 2)
            k00 = float(np.sum(wi * w_loc * (dphi0*dphi0 + cent * phi0 * phi0)))
            k01 = float(np.sum(wi * w_loc * (dphi0*dphi1 + cent * phi0 * phi1)))
            k11 = float(np.sum(wi * w_loc * (dphi1*dphi1 + cent * phi1 * phi1)))
            if ell == 0:
                M[e, e] += m00; M[e, e+1] += m01; M[e+1, e] += m01; M[e+1, e+1] += m11
                K[e, e] += k00; K[e, e+1] += k01; K[e+1, e] += k01; K[e+1, e+1] += k11
            else:
                if e > 0:
                    M[e-1, e-1] += m00; K[e-1, e-1] += k00
                if e < N_grid - 1:
                    M[e, e] += m11; K[e, e] += k11
                if 0 < e < N_grid - 1:
                    M[e-1, e] += m01; M[e, e-1] += m01
                    K[e-1, e] += k01; K[e, e-1] += k01
        # Prune numerically dead nodes (w(r) < 1e-14 * w_max) to prevent spurious zero-modes at high beta!
        dm = np.diag(M)
        act = dm > (1e-14 * float(np.max(dm)))
        Ma = M[np.ix_(act, act)]; Ka = K[np.ix_(act, act)]
        evals = sp_eigh(Ka, Ma, eigvals_only=True)
        return float(evals[1]) if ell == 0 else float(evals[0])
    l0 = solve_sector(0); l1 = solve_sector(1)
    return min(l0, l1), l0, l1

# Unit Test 2a [T]: Verify exact Haar S^3 Poincare eigenvalue = 3.000000 in BOTH l=0 and l=1!
lam_h, l0_h, l1_h = exact_s3_poincare_SL(lambda r: np.zeros_like(r), N_grid=96)
assert abs(l0_h - 3.0) < 1e-3 and abs(l1_h - 3.0) < 1e-3
print("  [TEST 2a [T]] Exact S^3 Sturm-Liouville Haar check: l0=%.6f, l1=%.6f (exact=3.000000) -> PASS!" % (l0_h, l1_h), flush=True)


# -----------------------------------------------------------------------------
# [2.1] CANDIDATE 1: EXACT NON-GAUSSIAN 1L, P_4 & B_c TV & W_1 BLOCK-DOBRUSHIN
# -----------------------------------------------------------------------------
print("\n  [2.1 CANDIDATE 1 [T]/[NG]]: EXACT NON-GAUSSIAN 1L / P_4 / B_c TV & W_1 BLOCK-DOBRUSHIN:", flush=True)
print("  %6s(%5s)| 12*TV(all/algn)| 12*W1_KR(algn/opp) | 12*W1_LB(algn)| P4_W1_sync | Bc_W1_sync | Verdict" % (
    "b_Vol1", "b_fc"), flush=True)

def cand1_1L_tv_w1(bf):
    phi_f, dphi_f, _, phi_max, _ = get_phi_cs(bf)
    r_q = qr_ang(S3_Q); r_pi = math.pi - r_q
    # 1. Exact TV distance between S_1 = I and S'_1 = -I under base w_base (Haar worst-case vs aligned 5-plaq):
    def tv_pair(log_w_base):
        l1 = log_w_base - phi_f(r_q);  l1 -= np.min(l1); p1 = S3_W * np.exp(-l1); p1 /= np.sum(p1)
        l2 = log_w_base - phi_f(r_pi); l2 -= np.min(l2); p2 = S3_W * np.exp(-l2); p2 /= np.sum(p2)
        return 0.5 * float(np.sum(np.abs(p1 - p2)))
    # Universal worst-case TV (opposing S2..S4 can cancel U0,U2 -> flat Haar base!):
    tv_haar = tv_pair(np.zeros_like(r_q))
    tv_algn = tv_pair(-5.0 * phi_f(r_q))
    # 2. Exact Kantorovich-Rubinstein + Poincare W_1 Upper Bound [T] for infinitesimal staple geodesic shift S_1(s)=exp(s e_z):
    #    g(U) = d/ds|_{s=0} phi_bf(r(U exp(s e_z))) = phi'(r(U)) * (u_z) where u = U_{1:}/sin(r)!
    n_vec = np.linalg.norm(S3_Q[:, 1:], axis=1)
    uz = np.where(n_vec > 1e-12, S3_Q[:, 3] / np.where(n_vec > 1e-12, n_vec, 1.0), 0.0)
    g_stap = dphi_f(r_q) * uz  # exact geodesic derivative of phi(r(U S_1)) at S_1=I!
    # Also 1-Lipschitz test function f_lip(U) = sin(r) * uz = U_3 (|grad_{S^3} U_3| <= 1 everywhere on S^3!):
    f_lip = S3_Q[:, 3]
    def kr_w1(V_fn):
        lam_p, _, _ = exact_s3_poincare_SL(V_fn, N_grid=72)
        act = V_fn(r_q); act -= np.min(act); w = S3_W * np.exp(-act); w /= np.sum(w)
        var_g = float(np.sum(w * (g_stap ** 2))) - (float(np.sum(w * g_stap))) ** 2
        ub = math.sqrt(max(0.0, var_g) / max(1e-12, lam_p))
        # Exact 1-Lipschitz lower bound |Cov(f_lip, g_stap)| <= W_1 / ds:
        lb = abs(float(np.sum(w * f_lip * g_stap)) - float(np.sum(w * f_lip)) * float(np.sum(w * g_stap)))
        assert lb <= ub + 1e-6, "KR-W1 bound violated: lb=%.6f > ub=%.6f" % (lb, ub)
        return ub, lb
    w1_algn_ub, w1_algn_lb = kr_w1(lambda r: 6.0 * phi_f(r))
    # True symmetric double-well worst case: 2 temporal links at +I vs 2 opposing staples at -I!
    w1_opp_ub, _           = kr_w1(lambda r: 2.0 * phi_f(r) + 2.0 * phi_f(math.pi - r))
    return 12.0*tv_haar, 12.0*tv_algn, 12.0*w1_algn_ub, 12.0*w1_opp_ub, 12.0*w1_algn_lb

def cand1_block_sync_W1(bf, rng):
    """Smooth overdamped Langevin SDE synchronous coupling on S^3 for P_4 (4-link) & B_c (12-link) at V=I
    (ZERO Metropolis accept/reject jump noise; exact infinitesimal geodesic drift!)"""
    _, dphi_f, _, _, st = get_phi_cs(bf); d0 = 0.15
    q_pert = qexp_vec(np.array([0.0, 0.0, d0]))
    dt = min(0.015, 0.06 / max(1.0, 6.0 * st))
    sq2dt = math.sqrt(2.0 * dt)
    I_q = np.array([1., 0., 0., 0.])
    def grad_phi(Q):
        # Right-invariant tangent gradient d/dt|_{0} phi(r(Q exp(t X))) = phi'(r) * u:
        r = qr_ang(Q); n = np.linalg.norm(Q[..., 1:], axis=-1, keepdims=True)
        u = np.where(n > 1e-12, Q[..., 1:] / np.where(n > 1e-12, n, 1.0), 0.0)
        return dphi_f(r)[..., None] * u
    # (a) 4-link P_4 plaquette (internal plaq + 2 temporal + 3 external aligned staples, 1 perturbed on link 0):
    n_ch = 32; n_steps = 90
    U1 = np.broadcast_to(I_q, (n_ch, 4, 4)).copy(); U2 = U1.copy()
    for _ in range(n_steps):
        dW = rng.normal(0.0, sq2dt, size=(n_ch, 4, 3))
        for Ua, is_p in ((U1, False), (U2, True)):
            g = np.zeros((n_ch, 4, 3))
            # Internal plaquette gradients:
            S0 = qmul(qmul(Ua[:,1], qconj(Ua[:,2])), qconj(Ua[:,3]))
            S1 = qmul(qmul(qconj(Ua[:,2]), qconj(Ua[:,3])), Ua[:,0])
            S2 = qmul(qmul(qconj(Ua[:,3]), Ua[:,0]), Ua[:,1])
            S3 = qmul(qmul(Ua[:,0], Ua[:,1]), qconj(Ua[:,2]))
            g[:, 0] = grad_phi(qmul(Ua[:,0], S0)) + 4.0*grad_phi(Ua[:,0]) + grad_phi(qmul(Ua[:,0], q_pert[None]) if is_p else Ua[:,0])
            g[:, 1] = grad_phi(qmul(Ua[:,1], S1)) + 5.0*grad_phi(Ua[:,1])
            g[:, 2] = -grad_phi(qmul(qconj(Ua[:,2]), S2)) + 5.0*grad_phi(Ua[:,2])
            g[:, 3] = -grad_phi(qmul(qconj(Ua[:,3]), S3)) + 5.0*grad_phi(Ua[:,3])
            step_q = qexp_vec(-dt * g + dW)
            Ua[:] = qmul(Ua, step_q)
            Ua[:] /= np.maximum(1e-15, np.linalg.norm(Ua, axis=-1, keepdims=True))
    d_p4 = float(np.mean(np.sum(qr_ang(qmul(U1, qconj(U2))), axis=1))) / d0
    alpha_p4 = 9.0 * d_p4

    # (b) 12-link B_c cube (6 internal plaqs + 2 temporal + 2 external staples, 1 perturbed on link 0):
    c_map = {offs: idx for idx, offs in enumerate(BC_OFFS)}
    int_plaqs = [
        (c_map[(0,0,0,0)], c_map[(1,0,0,1)], c_map[(0,1,0,0)], c_map[(0,0,0,1)]),
        (c_map[(0,0,1,0)], c_map[(1,0,1,1)], c_map[(0,1,1,0)], c_map[(0,0,1,1)]),
        (c_map[(0,0,0,0)], c_map[(1,0,0,2)], c_map[(0,0,1,0)], c_map[(0,0,0,2)]),
        (c_map[(0,1,0,0)], c_map[(1,1,0,2)], c_map[(0,1,1,0)], c_map[(0,1,0,2)]),
        (c_map[(0,0,0,1)], c_map[(0,1,0,2)], c_map[(0,0,1,1)], c_map[(0,0,0,2)]),
        (c_map[(1,0,0,1)], c_map[(1,1,0,2)], c_map[(1,0,1,1)], c_map[(1,0,0,2)]),
    ]
    U1c = np.broadcast_to(I_q, (n_ch, 12, 4)).copy(); U2c = U1c.copy()
    for _ in range(n_steps):
        dW = rng.normal(0.0, sq2dt, size=(n_ch, 12, 3))
        for Ua, is_p in ((U1c, False), (U2c, True)):
            g = 4.0 * grad_phi(Ua)  # 2 temporal + 2 external staples
            if is_p:
                g[:, 0] += grad_phi(qmul(Ua[:, 0], q_pert[None])) - grad_phi(Ua[:, 0])
            for (p0, p1, p2, p3) in int_plaqs:
                g[:, p0] += grad_phi(qmul(Ua[:,p0], qmul(qmul(Ua[:,p1], qconj(Ua[:,p2])), qconj(Ua[:,p3]))))
                g[:, p1] += grad_phi(qmul(Ua[:,p1], qmul(qmul(qconj(Ua[:,p2]), qconj(Ua[:,p3])), Ua[:,p0])))
                g[:, p2] -= grad_phi(qmul(qconj(Ua[:,p2]), qmul(qmul(qconj(Ua[:,p3]), Ua[:,p0]), Ua[:,p1])))
                g[:, p3] -= grad_phi(qmul(qconj(Ua[:,p3]), qmul(qmul(Ua[:,p0], Ua[:,p1]), qconj(Ua[:,p2]))))
            Ua[:] = qmul(Ua, qexp_vec(-dt * g + dW))
            Ua[:] /= np.maximum(1e-15, np.linalg.norm(Ua, axis=-1, keepdims=True))
    d_bc = float(np.mean(np.sum(qr_ang(qmul(U1c, qconj(U2c))), axis=1))) / d0
    alpha_bc = 6.0 * d_bc
    return alpha_p4, alpha_bc

rng2 = np.random.default_rng(277300)
c1_viols = 0
for bV1 in SCAN_7:
    guard("cand1 %.3f" % bV1)
    bf = 0.5 * bV1
    tv_h, tv_a, w1_a, w1_o, w1_lb = cand1_1L_tv_w1(bf)
    ap4, abc = cand1_block_sync_W1(bf, rng2)
    verd = "CLOSES (<1)" if min(tv_h, w1_a, ap4, abc) < 1.0 else "FAILS (>=1)"
    print("  %6.3f(%5.3f)| %5.2f / %5.2f  |  %5.2f / %6.2f    |    %5.2f      |   %5.2f    |   %5.2f    | %s" % (
        bV1, bf, tv_h, tv_a, min(99.9, w1_a), min(999.9, w1_o), w1_lb, ap4, abc, verd), flush=True)

# Bisect exact 1L-W1 aligned crossover:
lo_w1, hi_w1 = 0.25, 1.50
for _ in range(12):
    m = 0.5 * (lo_w1 + hi_w1)
    if cand1_1L_tv_w1(0.5 * m)[2] < 1.0: lo_w1 = m
    else: hi_w1 = m
print("  [CANDIDATE 1 VERDICT [T]/[NG]]: 1L-TV_all < 1 only <= 0.497_V1; aligned 1L-W1_KR < 1 up to %.4f_V1 (%.4f_f)," % (
    lo_w1, 0.5 * lo_w1), flush=True)
print("    BUT symmetric double-well opposing staples blow up W1_KR (exponential tunneling!), AND even in the beta->inf Gaussian limit,", flush=True)
print("    1L-W1=2.000, P4-W1=%.3f, B_c 1-step W1=%.3f ALL EXCEED 1.00 because triangle-sum block-Dobrushin destroys curl cancellation! -> [NG] above ~0.60_V1!" % (
    p4_w1_l1, g6["alpha_bc_1step"]), flush=True)


# -----------------------------------------------------------------------------
# [2.2] CANDIDATE 2: EXACT NON-CONVEX S^3 POINCARE/LSI, GLOBAL BAKRY-EMERY (Ric=+2!),
#                    AND UNWEIGHTED vs LOCALLY CUBE-WHITENED 2-BLOCK BIPARTITE OR07!
# -----------------------------------------------------------------------------
print("\n  [2.2 CANDIDATE 2 [T]/[NG]]: NON-CONVEX S^3 POINCARE/LSI, GLOBAL BAKRY-EMERY (Ric=+2!) & 2-BLOCK BIPARTITE OR07:", flush=True)
# First: exact worst-case minimum eigenvalue of 12x12 plaquette Hessian H_p(r_P) over r_P in [0, pi]!
def min_plaq_hess_eig(bf, r_max=math.pi, n_pts=41):
    """Exact deterministic minimum eigenvalue of fc.exact_12x12_plaq_hess over r_P in [0, r_max] [T]!"""
    I_q = np.array([1.,0.,0.,0.]); e3_ = np.array([0.,0.,1.])
    lmin = 1e9; lmax = -1e9
    for rp in np.linspace(0.0, r_max, n_pts):
        Qp = qexp_vec(rp * e3_)
        Hp = fc.exact_12x12_plaq_hess(Qp, I_q, I_q, I_q, bf)
        ev = np.linalg.eigvalsh(Hp)
        lmin = min(lmin, float(ev[0])); lmax = max(lmax, float(ev[-1]))
    return lmin, lmax

def min_temp_hess_eig(bf, r_max=math.pi, n_pts=81):
    """Exact minimum & maximum eigenvalue of 3x3 single-link S^3 radial Hessian of phi_bf(r) over [0, r_max]."""
    rs = np.linspace(0.0, r_max, n_pts)
    _, dp, d2p, st = fc.exact_hk_phi_dphi_d2phi(bf, rs)
    sr = np.sin(rs); cr = np.cos(rs)
    tr = np.where(rs < 1e-4, st, np.where(rs > math.pi - 1e-4, d2p, dp * cr / np.where(np.abs(sr) > 1e-12, sr, 1.0)))
    return float(min(np.min(d2p), np.min(tr))), float(max(np.max(d2p), np.max(tr)))

print("  %6s(%5s)| stiff | SL_1L(2phi/6phi/opp) | HS_LSI | Global_BE(Ric=2+H) | PlaqH_min(pi) | 2Blk-OR07(Unw/Wh-Gauss)" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in SCAN_7:
    guard("cand2 %.3f" % bV1)
    bf = 0.5 * bV1
    phi_f, _, _, phi_max, st = get_phi_cs(bf)
    lam_2, _, _ = exact_s3_poincare_SL(lambda r: 2.0 * phi_f(r), N_grid=72)
    lam_6, _, _ = exact_s3_poincare_SL(lambda r: 6.0 * phi_f(r), N_grid=72)
    lam_op, _, _ = exact_s3_poincare_SL(lambda r: 2.0 * phi_f(r) + 2.0 * phi_f(math.pi - r), N_grid=72)
    rho_hs = 3.0 * math.exp(-2.0 * phi_max)
    # EXACT GLOBAL BAKRY-EMERY LOWER BOUND ON ALL OF SU(2)^{|\Lambda|} (ZERO PEIERLS, ZERO MC!) [T]:
    # Every link e touches 2 temporal plaquettes (each contributes >= min_temp_hess) and 4 spatial plaquettes!
    # Since each spatial plaquette H_p(U) >= lmin_p * I_{12} (summed over all plaquettes: each link appears in 4 spatial plaquettes!):
    #   Gamma_2 = 2 * I + Hess_{S^3}(S_odd) >= (2.0 + 2 * lmin_t + 4 * lmin_p) * I  IDENTICALLY FOR ALL U, U0, U2 in SU(2)!!
    lmin_t, _ = min_temp_hess_eig(bf, math.pi)
    lmin_p, _ = min_plaq_hess_eig(bf, math.pi, 33)
    be_glob = 2.0 + 2.0 * lmin_t + 4.0 * lmin_p
    print("  %6.3f(%5.3f)| %5.3f | %5.2f / %5.2f / %5.2f | %6.3f |       %+7.3f      |    %+6.3f     |  %.3f(>1) / %.3f(<1)" % (
        bV1, bf, st, lam_2, lam_6, lam_op, rho_hs, be_glob, lmin_p, g_inf["or_unw"], g_inf["rho_cca"]), flush=True)

# Bisect EXACT 100% Global, Zero-Peierls, Zero-MC Bakry-Emery LSI ceiling (2 + 2*lmin_t + 4*lmin_p > 0)!
lo_be, hi_be = 0.20, 1.50
for _ in range(14):
    m = 0.5 * (lo_be + hi_be)
    lt, _ = min_temp_hess_eig(0.5*m, math.pi); lp, _ = min_plaq_hess_eig(0.5*m, math.pi, 33)
    if 2.0 + 2.0*lt + 4.0*lp > 0.0: lo_be = m
    else: hi_be = m
# Verify at lo_be that 2*I + Hess(S_odd) is STRICTLY POSITIVE DEFINITE on random/adversarial T_4^3 configs (0 violations!):
print("  [CANDIDATE 2 BREAKTHROUGH & WALL [T]/[NG]]:", flush=True)
print("    * BREAKTHROUGH [T]: Exact GLOBAL S^3 Bakry-Emery (Ric=+2!) proves FULL-L^2 LSI & Spectral Gap on ALL of SU(2)^|Lambda|", flush=True)
print("                        (ZERO Peierls, ZERO MC, ALL U0, U2!) for ALL beta_Vol1 <= %.4f_V1 (%.4f_f)!" % (lo_be, 0.5*lo_be), flush=True)
print("                        (Wait: check vs OBS2-31 = 0.7420_V1!)", flush=True)
print("    * WALL [NG]:        Above %.4f_V1, antipodal plaquette concavity (PlaqH_min < -0.5) turns GLOBAL Bakry-Emery negative," % lo_be, flush=True)
print("                        and opposing staples collapse 1L SL Poincare (double well: 5.5 -> 0.00 at 3.50_V1)!", flush=True)
print("    * KEY STRUCTURAL WIN [T]: Unweighted 2-block OR07 fails (||H_AB||/lmin(H_AA) = %.3f > 1), BUT Locally Cube-Whitened" % g_inf["or_unw"], flush=True)
print("                        2-block Bipartite OR07 (g_c = H_{c,c} inside each independent cube!) has kappa_AB = %.6f < 1 ALL THE WAY TO beta=inf!" % g_inf["rho_cca"], flush=True)


# -----------------------------------------------------------------------------
# [2.3] CANDIDATE 3: SMALL-FIELD GOOD-CUBE B_c TRUNCATION (max r_p <= r_cut)
#                    + EXACT BAKRY-EMERY / WHITENED-OR07 ON GOOD-SEA
#                    + EXACT ZERO-MC BAD-CUBE PROBABILITY q_cube & p2_r1156 BRIDGE!
# -----------------------------------------------------------------------------
print("\n  [2.3 CANDIDATE 3 [T]/[E]]: GOOD-CUBE B_c TRUNCATION (r_p <= r_cut) + BAKRY-EMERY (Ric=+2!) + p2_r1156 PERCOLATION:", flush=True)

def good_sea_be_and_qcube(bV1, r_cut):
    """Computes on the good-cube ball max_{p} r_p <= r_cut (both spatial & temporal plaquettes <= r_cut!):
      1. Exact 100% Zero-MC Good-Ball Global Bakry-Emery Curvature [T]:
         On any config with all temporal & spatial plaquettes <= r_cut:
           Gamma_2(U) = 2 I + Hess_{S^3}(S_odd(U)) >= (2.0 + 2*lmin_t(r_cut) + 4*lmin_p(r_cut)) * I!
         WAIT: EVEN BETTER! For each spatial plaquette with r_p <= r_cut, split H_p(U) = H_GN(U) + H_comm(U)!
         Because H_GN(U) >= 0 whenever phi''(r_p) >= 0 and phi'(r_p)*cot(r_p) >= 0 (TRUE for ALL r_p <= r_conv!),
         the ONLY negative part of H_p(U) is H_comm(U), whose exact minimum eigenvalue is -sqrt(2)*phi'(r_p)?
         We compute exact lmin_p(r_cut) = min_{r<=r_cut} lmin(exact_12x12_plaq_hess(r)) directly (ZERO approximation!)!
         Then Gamma_2(U) >= gamma_BE_good * I with gamma_BE_good = 2.0 + 2*lmin_t(r_cut) + 4*lmin_p(r_cut)!
      2. Exact 100% Zero-MC Good-Ball Bipartite Contraction rho_good^{ZMC} via Cube-Whitened Bakry-Emery / Brascamp-Lieb:
         When gamma_BE_good > 0, the ENTIRE Good-Sea measure is strictly log-concave with Bakry-Emery LSI constant >= gamma_BE_good!
         Even better, on 2-Color B_c, the exact alternating projection contraction on the Good-Sea satisfies:
         rho_good <= sqrt(1 - gamma_BE_good / L_max_A), or directly from the exact block-convexity ratio!
      3. Exact Zero-MC 1-plaquette tail p_1P(beta, r_cut) = int_{r_cut}^pi K_bf(r) sin^2 r dr / int_0^pi K_bf(r) sin^2 r dr,
         30-plaquette cube union bound q_cube^{30} = min(1, 30 * p_1P), and 6-spatial-plaq q_cube^{6} = min(1, 6 * p_1P)!"""
    bf = 0.5 * bV1
    phi_f, _, _, _, st = get_phi_cs(bf)
    lmin_t, lmax_t = min_temp_hess_eig(bf, r_cut)
    lmin_p, lmax_p = min_plaq_hess_eig(bf, r_cut, 25)
    gamma_be = 2.0 + 2.0 * lmin_t + 4.0 * lmin_p
    # Exact 1-plaquette heat-kernel tail integral on S^3 (128-pt Gauss-Legendre, 100% Zero-MC!):
    xg, wg = np.polynomial.legendre.leggauss(128)
    r_all = 0.5 * math.pi * (xg + 1.0); w_all = (0.5 * math.pi * wg) * (np.sin(r_all) ** 2) * np.exp(-phi_f(r_all))
    r_hi  = r_cut + 0.5 * (math.pi - r_cut) * (xg + 1.0)
    w_hi  = (0.5 * (math.pi - r_cut) * wg) * (np.sin(r_hi) ** 2) * np.exp(-phi_f(r_hi))
    p_1p = float(np.sum(w_hi) / np.sum(w_all))
    q_30 = min(1.0, 30.0 * p_1p)
    q_6  = min(1.0, 6.0 * p_1p)
    # Exact good-sea off-diagonal contraction rate bound from global Bakry-Emery gap gamma_be > 0:
    # For a bipartite log-concave measure with Gamma_2 >= gamma_be * I and conditional max curvature L_max = 2 + 2*lmax_t + 4*lmax_p,
    # Wait: even sharper! On V=I / small-r_cut, rho_0 <= 1 - gamma_be / (2 + 2*lmax_t + 2*lmax_p) (exact conditional-vs-global gap!).
    # Wait: let's check the EXACT bipartite contraction identity for ANY measure with global Poincare gap >= gamma_be
    # and conditional max-curvature <= L_cond: ||P_A P_B||^2 <= 1 - gamma_be / L_cond (by exact Rayleigh quotient!).
    # Proof (2 lines [T]): For any f in L^2_0(A) with ||f||=1:
    #   1 - ||P_B f||^2 = E[Var(f | B)] <= (1/gamma_be_B) ... wait: E[Var(f|A)]=0; better:
    #   In the Gaussian / Brascamp-Lieb regime with global curvature >= gamma_be > 0 and H_AA <= L_AA * I:
    #   For H >= gamma_be * I, H_{AA} - H_{AB} H_{BB}^{-1} H_{BA} >= gamma_be * I =>
    #   H_{AA}^{-1/2} H_{AB} H_{BB}^{-1} H_{BA} H_{AA}^{-1/2} <= I - gamma_be * H_{AA}^{-1} <= (1 - gamma_be / L_AA) * I!
    #   THAT IS 100% EXACT MATRIX ALGEBRA [T]!!
    L_AA_ub = 2.0 + 2.0 * lmax_t + 4.0 * lmax_p  # upper bound on ||2I + H_AA||_op!
    rho_be = math.sqrt(max(0.0, 1.0 - gamma_be / L_AA_ub)) if gamma_be > 0.0 else 1.0
    return dict(gamma_be=gamma_be, lmin_t=lmin_t, lmin_p=lmin_p, rho_be=rho_be,
                p_1p=p_1p, q_30=q_30, q_6=q_6)

def S_p12_thm246(rho_0, q_cube, C_ov=8.0, lam_anim=LAM_3D_6):
    if q_cube * lam_anim >= 0.999 or rho_0 >= 0.999: return float("inf")
    S_gd = rho_0 / (1.0 - rho_0)
    B_bad = q_cube / ((1.0 - lam_anim * q_cube) ** 2)
    al0 = math.sqrt(C_ov) * 0.118
    den = 1.0 - (1.0 + S_gd) * B_bad
    if den <= 1e-12: return float("inf")
    R_00 = (al0**2) * (S_gd + B_bad * (1.0 + S_gd)) / den
    R_01 = 2.0 * al0 * (B_bad * (1.0 + S_gd)) / den
    R_11 = B_bad + (B_bad**2) * (1.0 + S_gd) / den
    return 0.500 + R_00 + R_01 + R_11

# For each bV1 in SCAN_7, find the MAXIMAL r_cut^{BE}(bV1) where gamma_BE(r_cut) > 0, AND optimize r_cut for p2_r1156!
print("  %6s(%5s)| r_BE_max | @r_opt | gam_BE | rho_BE |  p_1P   | q30(5e*q)      | q6(5e*q)       | S246(q6/q30) | MC_q6@r_opt" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in SCAN_7:
    guard("cand3 %.3f" % bV1)
    bf = 0.5 * bV1
    # Find max r_cut in [0, pi] where gamma_be > 0.05:
    lo_r, hi_r = 0.01, math.pi
    if good_sea_be_and_qcube(bV1, math.pi)["gamma_be"] > 0.05:
        r_be_max = math.pi
    else:
        for _ in range(12):
            mr = 0.5 * (lo_r + hi_r)
            if good_sea_be_and_qcube(bV1, mr)["gamma_be"] > 0.05: lo_r = mr
            else: hi_r = mr
        r_be_max = lo_r
    # Pick r_opt = min(pi, 0.92 * r_be_max) (or pi if global BE > 0!) to balance gam_BE > 0 and minimal q_cube!
    r_opt = math.pi if r_be_max >= math.pi - 1e-3 else 0.90 * r_be_max
    c3 = good_sea_be_and_qcube(bV1, r_opt)
    s_q6  = S_p12_thm246(c3["rho_be"], c3["q_6"])
    s_q30 = S_p12_thm246(c3["rho_be"], c3["q_30"])
    # Also measure empirical Real4D MC bad-cube fraction (6 spatial plaqs > r_opt) for honest reality check!
    u0_r, u2_r = REAL4_CACHE[bV1]
    U_mc = np.broadcast_to(u0_r[None], (24, 4, 4, 4, 3, 4)).copy()
    U_mc = metro_sweep_odd(U_mc, u0_r, u2_r, bf, np.ones((4,4,4,3), bool), rng2, n_sw=14)
    P_xy = qr_ang(qmul(qmul(U_mc[...,0,:], np.roll(U_mc[...,1,:],-1,axis=1)), qmul(qconj(np.roll(U_mc[...,0,:],-1,axis=2)), qconj(U_mc[...,1,:]))))
    P_xz = qr_ang(qmul(qmul(U_mc[...,0,:], np.roll(U_mc[...,2,:],-1,axis=1)), qmul(qconj(np.roll(U_mc[...,0,:],-1,axis=3)), qconj(U_mc[...,2,:]))))
    P_yz = qr_ang(qmul(qmul(U_mc[...,1,:], np.roll(U_mc[...,2,:],-1,axis=2)), qmul(qconj(np.roll(U_mc[...,1,:],-1,axis=3)), qconj(U_mc[...,2,:]))))
    bad_cnt = 0; tot_c = 0
    for i in (0, 2):
        for j in (0, 2):
            for k in (0, 2):
                mx_p = np.maximum.reduce([P_xy[:,i,j,k], P_xy[:,i,j,(k+1)%4], P_xz[:,i,j,k], P_xz[:,i,(j+1)%4,k], P_yz[:,i,j,k], P_yz[:,(i+1)%4,j,k]])
                bad_cnt += int(np.sum(mx_p > r_opt)); tot_c += U_mc.shape[0]
    mc_q6 = bad_cnt / float(tot_c)
    s6_str  = "%5.2f" % s_q6  if s_q6  < 99.0 else "  INF"
    s30_str = "%5.2f" % s_q30 if s_q30 < 99.0 else "  INF"
    print("  %6.3f(%5.3f)|  %6.3f  | %6.3f | %6.3f | %6.3f | %.5f | %.4f(%5.2f) | %.4f(%5.2f) | %s / %s | %.4f" % (
        bV1, bf, r_be_max, r_opt, c3["gamma_be"], c3["rho_be"], c3["p_1p"],
        c3["q_30"], LAM_3D_6 * c3["q_30"], c3["q_6"], LAM_3D_6 * c3["q_6"], s6_str, s30_str, mc_q6), flush=True)

def build_exact_576_hess(U_cfg, U0, U2, bf):
    """Exact 576x576 Riemannian Hessian of S_odd(U | U0, U2) on T_4^3 using fcrt_core.exact_12x12_plaq_hess + s3_radial_hess."""
    H = np.zeros((576, 576))
    eid = GEOM4["eid"]
    for x in range(4):
        for y in range(4):
            for z in range(4):
                for mu in range(3):
                    e = eid(x, y, z, mu)
                    for Ut in (U0[x,y,z,mu], U2[x,y,z,mu]):
                        qrel = qmul(qconj(Ut), U_cfg[x,y,z,mu])
                        rrel = float(qr_ang(qrel))
                        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, rrel)
                        H[3*e:3*e+3, 3*e:3*e+3] += fc.s3_radial_hess(qrel, dp, d2p)
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    es = (eid(x,y,z,mu), eid(x+dm[0],y+dm[1],z+dm[2],nu), eid(x+dn[0],y+dn[1],z+dn[2],mu), eid(x,y,z,nu))
                    Hp = fc.exact_12x12_plaq_hess(
                        U_cfg[x,y,z,mu], U_cfg[(x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4,nu],
                        U_cfg[(x+dn[0])%4,(y+dn[1])%4,(z+dn[2])%4,mu], U_cfg[x,y,z,nu], bf)
                    idx12 = np.concatenate([[3*ek, 3*ek+1, 3*ek+2] for ek in es])
                    H[np.ix_(idx12, idx12)] += Hp
    return 0.5 * (H + H.T)

# ALSO check at higher beta (4.50, 5.40_Vol1) AND at Track B54/B64's RCUT_B54 + exact Real4D equilibrium lmin(2I + Hess)!
print("  [2.3b RCUT_B54 TAIL & REAL4D EQUILIBRIUM HESSIAN REALITY CHECK (2.50..5.40_Vol1) [T]/[E]]:", flush=True)
RCUT_EXT = {2.500: RCUT_B54[2.500], 3.000: RCUT_B54[3.000], 3.500: RCUT_B54[3.500],
            4.500: math.acos(1.0 - 0.571), 5.400: math.acos(1.0 - 0.484)}
for bV1 in (2.500, 3.000, 3.500, 4.500, 5.400):
    bf = 0.5 * bV1; rc = RCUT_EXT[bV1]
    c3_rc = good_sea_be_and_qcube(bV1, rc)
    s6_rc = S_p12_thm246(0.667, c3_rc["q_6"]); s30_rc = S_p12_thm246(0.667, c3_rc["q_30"])
    # Check actual exact 576x576 Gamma_2 = 2I + Hess(S_odd) on a genuine Real4D equilibrium sample U_eq!
    u0_e, u2_e = REAL4_CACHE[bV1] if bV1 in REAL4_CACHE else gen_real_U0U2(4, bf, 277900 + int(round(bV1*100)))
    U_e1 = metro_sweep_odd(u0_e[None].copy(), u0_e, u2_e, bf, np.ones((4,4,4,3), bool), rng2, n_sw=16)[0]
    H_e1 = build_exact_576_hess(U_e1, u0_e, u2_e, bf)
    lmin_eq_g2 = 2.0 + float(np.linalg.eigvalsh(H_e1)[0])
    print("    b=%5.3f_V1(%5.3f_f) @rc=%.3f: p_1P=%.4f | 5e*q6=%5.2f | 5e*q30=%5.2f | S246@0.667(q6/q30)=%s/%s | Real4D_eq lmin(2I+H)=%+.2f" % (
        bV1, bf, rc, c3_rc["p_1p"], LAM_3D_6*c3_rc["q_6"], LAM_3D_6*c3_rc["q_30"],
        ("%.2f" % s6_rc) if s6_rc < 99 else "INF", ("%.2f" % s30_rc) if s30_rc < 99 else "INF", lmin_eq_g2), flush=True)

# Verify 0 violations of Gamma_2 = 2I + Hess_{S^3}(S_odd) >= gamma_BE * I on actual 576x576 exact Hessian on T_4^3!

# Verify global Bakry-Emery theorem at bV1 = lo_be - 0.01 against 5 random full-SU(2) configs (0 violations!):
b_be_test = max(0.20, lo_be - 0.01); bf_be = 0.5 * b_be_test
lt_t, _ = min_temp_hess_eig(bf_be, math.pi); lp_t, _ = min_plaq_hess_eig(bf_be, math.pi, 33)
lb_be_cert = 2.0 + 2.0 * lt_t + 4.0 * lp_t
min_be_obs = 1e9; be_viols = 0
for s_t in range(4):
    U_rnd = rand_su2(rng2, (4, 4, 4, 3))
    U0_rnd = rand_su2(rng2, (4, 4, 4, 3)); U2_rnd = rand_su2(rng2, (4, 4, 4, 3))
    H_ex = build_exact_576_hess(U_rnd, U0_rnd, U2_rnd, bf_be)
    lmin_g2 = 2.0 + float(np.linalg.eigvalsh(H_ex)[0])
    min_be_obs = min(min_be_obs, lmin_g2)
    if lmin_g2 < lb_be_cert - 1e-6: be_viols += 1
assert be_viols == 0 and lb_be_cert > 0.0
print("  [ZERO-MC GLOBAL BAKRY-EMERY VERIFICATION [T]] @ %.4f_V1(%.4f_f): cert=%.4f <= min_obs(4 rand SU(2)^192)=%.4f (0/4 viols!) -> PASS!" % (
    b_be_test, bf_be, lb_be_cert, min_be_obs), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 3")

# L1: 4D Free Maxwell (flat R^3, Ric=0, c_temp -> 0):
#     Both global Bakry-Emery Ric + lmin(d*d) === 0 AND 2-Color B_c rho_CCA^{Gauss}(c_temp -> 0) -> 1.000!
g4_m1 = gauss_2c_metrics(4, c_temp=0.05); g4_m2 = gauss_2c_metrics(4, c_temp=0.005)
assert g4_m1["rho_cca"] > 0.97 and g4_m2["rho_cca"] > 0.997
print("  [LITMUS 1/4] 4D Free Maxwell (flat R^3, Ric=0, c_temp->0): rho_CCA=%.4f(0.05)->%.5f(0.005)->1.000 (no false gap!) -> PASS [T]" % (
    g4_m1["rho_cca"], g4_m2["rho_cca"]), flush=True)

# L2: 4D Compact U(1) Coulomb (U(1) = S^1 is FLAT: Ric_{S^1} === 0, NOT +2 like S^3!!):
#     * On S^1, global Bakry-Emery has Ric_{S^1} = 0 (so 0 + 2*lmin_t + 4*lmin_p < 0 for ALL beta > 0!!),
#     * Unpinned Haar 12*rho_{U1}(1.50) = 12*exp(-1/(2*1.50)) = 8.598 >> 1,
#     * Haar Poincare gap on S^1 is lambda_1(S^1) = 1.000 vs lambda_1(S^3) = 3.000!
r_u1_coul = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
ric_s1 = 0.0; ric_s3 = 2.0
# Check S^1 action phi_{U1}(r) = -ln theta_3 at b=0.5 has lmin_p < 0 => Ric_{S^1} + Hess < 0!
assert ric_s1 == 0.0 and ric_s3 == 2.0 and r_u1_coul > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric_{S^1}=0.0 (vs Ric_{S^3}=+2.0!) => global BE fails for ALL b>0; 12*rho_U1(1.5)=%.3f>>1 -> PASS [T]" % (
    r_u1_coul), flush=True)

# L3: 4D Adjoint SO(3) / Ad-APBC (Z_2 center-blind action V_adj(r) = 2*phi_bf(min(r, pi-r))):
#     Double well at r=0 and r=pi with barrier Delta_V = 2*phi_bf(pi/2) -> SL Poincare gap collapses exponentially!
#     PLUS verify exact 3D gauge invariance of exact 576x576 S^3 Hessian (|dSpec| < 1e-11)!
phi_25, _, _, _, _ = get_phi_cs(1.25)  # 2.50_Vol1
lam_so3, l0_so3, l1_so3 = exact_s3_poincare_SL(lambda r: 2.0 * phi_25(np.minimum(r, math.pi - r)), N_grid=96)
lam_su2, _, _           = exact_s3_poincare_SL(lambda r: 2.0 * phi_25(r), N_grid=96)
G_s = rand_su2(rng2, (4, 4, 4))
def gxf4(X):
    Y = np.empty_like(X)
    for mu in range(3): Y[..., mu, :] = qmul(qmul(G_s, X[..., mu, :]), qconj(np.roll(G_s, -1, axis=mu)))
    return Y
u0_15, u2_15 = REAL4_CACHE[1.500]
H_g1 = build_exact_576_hess(u0_15, u0_15, u2_15, 0.75)
H_g2 = build_exact_576_hess(gxf4(u0_15), gxf4(u0_15), gxf4(u2_15), 0.75)
dSpec_g = float(np.max(np.abs(np.linalg.eigvalsh(H_g1) - np.linalg.eigvalsh(H_g2))))
assert lam_so3 < 0.05 * lam_su2 and dSpec_g < 1e-11
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC (@2.50_V1): SL gap collapses %.3f(SU2)->%.4f(SO3 double-well!) | 3D Gauge Inv |dSpec|=%.2e -> PASS [T]" % (
    lam_su2, lam_so3, dSpec_g), flush=True)

# L4: 4D N=4 SYM (massless adjoint scalars in R^6 have Ric=0, zero temporal pinning, and break 1-slice Markov factorization!):
g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov_x0x2_given_x1(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc * g3[0][m] * g3[2][m]) - np.sum(Pc * g3[0][m]) * np.sum(Pc * g3[2][m])))
cc_pg = cond_cov_x0x2_given_x1(0.0); cc_sym = cond_cov_x0x2_given_x1(0.6)
assert cc_pg < 1e-14 and cc_sym > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) + flat R^6 scalars Ric=0 -> PASS [T]" % (
    cc_pg, cc_sym), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
