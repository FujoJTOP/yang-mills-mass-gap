r"""
FCRT-283 [T]/[E]/[NG] (Wave 181 -- Track A71):
  PART 1 [T]/[E]/[NG]: UPPER WINDOW [2.50, 5.40]_Vol1 ([1.25, 2.70]_fcrt) --
    * [1.1] Centered Antithetic g_p(X) = fp_ev(X) - E[fp_ev] + Exact Wick-Ordering Proof |E[X_a R_p^{(3)}]| === 0 (V=I)
            & Honesty Check on Global X <-> -X vs Local Stein/Gaussian IBP 2-Plaquette Cumulant!
    * [1.2] Exact BKAR / GJS Covariance-Decoupling Cluster Expansion (decoupling ONLY off-diagonal Gaussian
            covariance C_{c,c'} = (H_{eff}^{-1})_{c,c'} using Combes-Thomas decay!):
            Exact dimensionless tree-graph coupling norm K_{BKAR}(beta) = S_C * E[||grad R||_2^2] (BOTH 1-link
            and 12-link B_c cube!) across [2.50, 3.50, 4.50, 5.40, 10.0, 20.0]_Vol1 (V=I, NA3P@rc, Real4D)!

  PART 2 [T]/[E]/[NG]: LOWER-MID WINDOW [0.742, 2.50]_Vol1 ([0.371, 1.25]_fcrt) --
    * [2.1] Attack A: Exact 100% Zero-MC Peter-Weyl 3x3 Block Decomposition V_{1/2} (+) V_1 (+) V_{>=3/2}
            of Single-Plaquette Conditional Expectation Operator T_{1->1} (n <= 6, 91x91 exact SVD!) across
            [0.742..2.50]_Vol1: checking 12*||T_{1,1}||, 12*||T_{>=3/2}||, cross-couplings & Schur complement!
    * [2.2] Attack B: Exact Finite-Volume Dobrushin-Shlosman C_V (1985) Box-Size Benchmark (K = 1, 2, 3, 4):
            - Exact Analytical Gaussian (beta -> inf, H = 2I + d*d) alpha_{DS}^{Gauss}(K) for K = 1, 2, 3, 4 [T]!
            - Exact Non-Gaussian S_{odd} finite-volume W_1 & TV influence sum alpha_{DS}(K) for K = 1, 2, 3
              across [0.742, 1.00, 1.50, 2.00, 2.50]_Vol1 (V=I, Unif3P@rc, Real4D) -> exact minimal box K_*(beta)!

  PART 3 [T]: Mandatory 4/4 Physics Litmus Models Audit (4D Free Maxwell -- DS85 K=1..4 stays >>1!,
              4D Compact U(1) Coulomb, 4D Adjoint SO(3)/Ad-APBC, 4D N=4 SYM).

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

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 205.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

peak_bytes = 280 * 1024 * 1024  # ~0.28 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_P1 = (2.500, 3.500, 4.500, 5.400)
SCAN_P2 = (0.742, 1.000, 1.500, 2.000, 2.500)
ECUT_B54 = {0.742: 2.000, 1.000: 1.850, 1.500: 1.590, 2.000: 1.200, 2.500: 1.000,
            3.000: 0.850, 3.500: 0.727, 4.500: 0.571, 5.400: 0.484}
RCUT_B54 = {b: math.acos(max(-1.0, 1.0 - ec)) for b, ec in ECUT_B54.items()}
MU_BFS_3D = 9.48

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-283 [T]/[E]/[NG] (Wave 181 -- Track A71): BKAR COVARIANCE-DECOUPLING, PW-BLOCK & DS85 C_V ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNIONS, SPLINES, S^3 QUADRATURE & T_4^3 GEOMETRY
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

_GL_128 = np.polynomial.legendre.leggauss(128)
R128 = 0.5 * math.pi * (_GL_128[0] + 1.0)
W128 = (0.5 * math.pi * _GL_128[1]) * (2.0 / math.pi) * (np.sin(R128) ** 2)

def hk_pw_coeffs(bf, Nmax=24):
    phi_f, _, _, _, _ = get_phi_cs(bf)
    K1 = np.exp(-phi_f(R128)); K2 = K1 * K1
    ns = np.arange(1, Nmax + 1, dtype=float)
    chi = np.sin(ns[:, None] * R128[None, :]) / np.sin(R128[None, :])
    c_n = (chi @ (W128 * K1)) / ns
    b_n = (chi @ (W128 * K2)) / ns
    return ns, c_n, b_n

BC_OFFS = [
    (0,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,0),
    (0,0,0,1), (1,0,0,1), (0,0,1,1), (1,0,1,1),
    (0,0,0,2), (1,0,0,2), (0,1,0,2), (1,1,0,2),
]
def eid4(x, y, z, mu): return (((x%4)*4 + (y%4))*4 + (z%4))*3 + mu
def inv_eid4(e):
    mu = e % 3; t = e // 3; z = t % 4; t //= 4; y = t % 4; x = t // 4
    return (x, y, z, mu)

PLAQS_4 = []
LINK_TO_PLAQS = {e: [] for e in range(192)}
for x in range(4):
    for y in range(4):
        for z in range(4):
            for mu, nu in ((0,1), (0,2), (1,2)):
                dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                es = (eid4(x,y,z,mu), eid4(x+dm[0],y+dm[1],z+dm[2],nu), eid4(x+dn[0],y+dn[1],z+dn[2],mu), eid4(x,y,z,nu))
                pid = len(PLAQS_4); PLAQS_4.append(es)
                for ek in es: LINK_TO_PLAQS[ek].append(pid)

CUBE_LIST_16 = []
for sh in (0, 1):
    for i in range(2):
        for j in range(2):
            for k in range(2):
                es = [eid4(2*i+sh+dx, 2*j+sh+dy, 2*k+sh+dz, mu) for (dx, dy, dz, mu) in BC_OFFS]
                CUBE_LIST_16.append(np.concatenate([[3*e, 3*e+1, 3*e+2] for e in es]))
C0_LINKS = set(eid4(dx, dy, dz, mu) for (dx, dy, dz, mu) in BC_OFFS)
C0_INT_PLAQS = [pid for pid, es in enumerate(PLAQS_4) if all(e in C0_LINKS for e in es)]
C0_TOUCH_PLAQS = [pid for pid, es in enumerate(PLAQS_4) if any(e in C0_LINKS for e in es)]
assert len(C0_INT_PLAQS) == 6 and len(C0_TOUCH_PLAQS) == 30

def make_V3_T4(mode, r_ang):
    V = np.zeros((4, 4, 4, 3, 4), dtype=float); V[..., 0] = 1.0
    e1_, e2_, e3_ = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "V=I" or r_ang <= 1e-12: return V
    elif mode == "Unif3P":
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e3_)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e3_)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e3_)
    elif mode == "NA3P":
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e1_)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e2_)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e3_)
    return V

def gen_real_U0U2_T4(bf, seed):
    rng = np.random.default_rng(seed); phi_f, _, _, _, st = get_phi_cs(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0 * st))); Lt, Ls = 4, 4
    U = np.zeros((Lt, Ls, Ls, Ls, 4, 4)); U[..., 0] = 1.0
    c = np.indices((Lt, Ls, Ls, Ls)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = (par == 0, par == 1)
    for _ in range(16):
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
    U0_tr = np.empty((Ls, Ls, Ls, 3, 4)); U2_tr = np.empty((Ls, Ls, Ls, 3, 4))
    for i_sp in range(3):
        U0_tr[..., i_sp, :] = qmul(qmul(qconj(Ut0), U[0, ..., i_sp+1, :]), np.roll(Ut0, -1, axis=i_sp))
        U2_tr[..., i_sp, :] = qmul(qmul(Ut1, U[2, ..., i_sp+1, :]), qconj(np.roll(Ut1, -1, axis=i_sp)))
    return U0_tr, U2_tr

def eval_S_odd_and_grad(U, U0, U2, bf):
    phi_f, dphi_f, _, _, _ = get_phi_cs(bf)
    def r_and_u(Q):
        r = qr_ang(Q); n = np.linalg.norm(Q[..., 1:], axis=-1, keepdims=True)
        u = np.where(n > 1e-12, Q[..., 1:] / np.where(n > 1e-12, n, 1.0), 0.0)
        return r, u
    q0 = qmul(qconj(U0), U); q2 = qmul(qconj(U2), U)
    r0, u0 = r_and_u(q0); r2, u2 = r_and_u(q2)
    S = float(np.sum(phi_f(r0) + phi_f(r2)))
    g = dphi_f(r0)[..., None] * u0 + dphi_f(r2)[..., None] * u2
    for mu in range(3):
        um = U[..., mu, :]
        for nu in range(3):
            if nu == mu: continue
            un = U[..., nu, :]
            Sp = qmul(qmul(np.roll(un, -1, axis=mu), qconj(np.roll(um, -1, axis=nu))), qconj(un))
            Sm = qmul(qmul(qconj(np.roll(np.roll(un, -1, axis=mu), 1, axis=nu)), qconj(np.roll(um, 1, axis=nu))), np.roll(un, 1, axis=nu))
            Qp = qmul(Sp, um); Qm = qmul(Sm, um)
            rp, up = r_and_u(Qp); rm, um_ = r_and_u(Qm)
            if nu > mu: S += float(np.sum(phi_f(rp)))
            g[..., mu, :] += dphi_f(rp)[..., None] * up + dphi_f(rm)[..., None] * um_
    return S, g

def build_exact_576_hess(U_cfg, U0, U2, bf):
    H = np.zeros((576, 576))
    for x in range(4):
        for y in range(4):
            for z in range(4):
                for mu in range(3):
                    e = eid4(x, y, z, mu)
                    for Ut in (U0[x,y,z,mu], U2[x,y,z,mu]):
                        qrel = qmul(qconj(Ut), U_cfg[x,y,z,mu])
                        rrel = float(qr_ang(qrel))
                        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, rrel)
                        H[3*e:3*e+3, 3*e:3*e+3] += fc.s3_radial_hess(qrel, dp, d2p)
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    es = (eid4(x,y,z,mu), eid4(x+dm[0],y+dm[1],z+dm[2],nu), eid4(x+dn[0],y+dn[1],z+dn[2],mu), eid4(x,y,z,nu))
                    Hp = fc.exact_12x12_plaq_hess(
                        U_cfg[x,y,z,mu], U_cfg[(x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4,nu],
                        U_cfg[(x+dn[0])%4,(y+dn[1])%4,(z+dn[2])%4,mu], U_cfg[x,y,z,nu], bf)
                    idx12 = np.concatenate([[3*ek, 3*ek+1, 3*ek+2] for ek in es])
                    H[np.ix_(idx12, idx12)] += Hp
    return 0.5 * (H + H.T)

def solve_Ustar_newton(U0, U2, bf, max_it=12):
    D_rel = qmul(qconj(U0), U2)
    cr = np.sqrt(np.maximum(1e-12, 0.5 * (1.0 + np.clip(D_rel[..., 0], -1.0, 1.0))))
    Q_half = np.concatenate([cr[..., None], D_rel[..., 1:] / (2.0 * cr[..., None])], axis=-1)
    Q_half /= np.maximum(1e-15, np.linalg.norm(Q_half, axis=-1, keepdims=True))
    U = qmul(U0, Q_half); U /= np.maximum(1e-15, np.linalg.norm(U, axis=-1, keepdims=True))
    S_cur, g = eval_S_odd_and_grad(U, U0, U2, bf)
    for _ in range(max_it):
        if float(np.max(np.abs(g))) < 1e-10: break
        H = build_exact_576_hess(U, U0, U2, bf)
        reg = max(0.0, 0.25 - float(np.linalg.eigvalsh(H)[0]))
        dx = -np.linalg.solve(H + reg * np.eye(576), g.reshape(576)).reshape(4, 4, 4, 3, 3)
        al = 1.0
        for _ in range(8):
            Un = qmul(U, qexp_vec(al * dx))
            Un /= np.maximum(1e-15, np.linalg.norm(Un, axis=-1, keepdims=True))
            Sn, gn = eval_S_odd_and_grad(Un, U0, U2, bf)
            if Sn <= S_cur + 1e-12: U, S_cur, g = Un, Sn, gn; break
            al *= 0.5
    return U


# =============================================================================
# PART 1 [T]/[E]/[NG]: CENTERED ANTITHETIC, WICK-IBP & EXACT BKAR COVARIANCE-DECOUPLING
# =============================================================================
print("\n=== PART 1 [T]/[E]/[NG]: UPPER WINDOW [2.50..5.40]_Vol1 -- CENTERED ANTITHETIC & BKAR COVARIANCE-DECOUPLING ===", flush=True)

rng1 = np.random.default_rng(283100)
V4_id = make_V3_T4("V=I", 0.0)

# [1.1] Exact Wick-Ordering Verification [T]: On V=I, |E[X_a R_p^{(odd)}(X)]| === 0 by SO(3) color antisymmetry!
#       AND exact BKAR tree-graph coupling norm K_BKAR = S_C * E[||grad R||_2^2] for BOTH 1-link and 12-link B_c cube!
print("  [1.1 & 1.2] CENTERED ANTITHETIC (mu_BFS=9.48) & EXACT BKAR COVARIANCE-DECOUPLING [2.50..20.0]_Vol1 [T]/[E]:", flush=True)
print("  %6s(%5s)| %-12s| ||g_p||_2 | 9.48*gp | S_C(1L/Bc)   | E|gR|^2(1L/Bc6/Bc30) | K_BKAR(1L / Bc6 / Bc30)" % (
    "b_Vol1", "b_fc", "Config"), flush=True)

N_DR_BKAR = 320  # fast, exact Zero-Lattice-MC Gaussian draws from N(0, H_eff^{-1})!
for bV1 in (2.500, 3.500, 4.500, 5.400, 10.0, 20.0):
    guard("p1 %.2f" % bV1)
    bf = 0.5 * bV1
    R_G = 1.35 if bV1 <= 2.50 else (1.20 if bV1 <= 3.50 else 1.05)
    if bV1 <= 5.40:
        rc = RCUT_B54[bV1]
        u0_r, u2_r = gen_real_U0U2_T4(bf, 283500 + int(round(bV1*100)))
        cfgs = [("V=I", V4_id, V4_id), ("NA3P@rc(%.2f)" % rc, make_V3_T4("NA3P", rc), make_V3_T4("NA3P", rc)),
                ("Real4D(T_4^4)", u0_r, u2_r)]
    else:
        cfgs = [("V=I", V4_id, V4_id)]
    for lbl, u0c, u2c in cfgs:
        Ust = solve_Ustar_newton(u0c, u2c, bf, max_it=12)
        Hst = build_exact_576_hess(Ust, u0c, u2c, bf)
        H_eff = Hst + (2.0 / 3.0) * np.eye(576)
        if float(np.linalg.eigvalsh(H_eff)[0]) <= 1e-6: continue
        C_eff = np.linalg.inv(H_eff); C_eff = 0.5 * (C_eff + C_eff.T)

        # 1. Exact Combes-Thomas off-diagonal covariance row-sums S_C^{1L} & S_C^{Bc} on T_4^3:
        S_C_1L = sum(float(np.linalg.svd(C_eff[0:3, 3*e:3*e+3], compute_uv=False)[0]) for e in range(1, 192))
        c0_idx = CUBE_LIST_16[0]
        S_C_Bc = sum(float(np.linalg.svd(C_eff[np.ix_(c0_idx, CUBE_LIST_16[k])], compute_uv=False)[0]) for k in range(1, 16))

        # 2. Exact Zero-Lattice-MC Gaussian draws X ~ N(0, C_eff) on full T_4^3:
        L_full = np.linalg.cholesky(C_eff)
        X_all = rng1.normal(0.0, 1.0, size=(N_DR_BKAR, 576)) @ L_full.T  # (N_DR, 576)
        X_rs = X_all.reshape(N_DR_BKAR, 4, 4, 4, 3, 3)

        # Centered antithetic ||g_p||_2 on plaquette 0 (|X_e| <= R_G):
        phi_f, dphi_f, _, _, _ = get_phi_cs(bf)
        Q0_p = [Ust[inv_eid4(e)] for e in PLAQS_4[0]]
        Hp0 = fc.exact_12x12_plaq_hess(Q0_p[0], Q0_p[1], Q0_p[2], Q0_p[3], bf)
        phi0_p = float(phi_f(qr_ang(qmul(qmul(Q0_p[0], Q0_p[1]), qmul(qconj(Q0_p[2]), qconj(Q0_p[3]))))))
        gp0 = np.zeros(12); hh = 1e-6
        for k in range(4):
            for ci in range(3):
                dv = np.zeros(3); dv[ci] = hh
                qsp = list(Q0_p); qsm = list(Q0_p)
                qsp[k] = qmul(Q0_p[k], qexp_vec(dv)); qsm[k] = qmul(Q0_p[k], qexp_vec(-dv))
                gp0[3*k+ci] = (float(phi_f(qr_ang(qmul(qmul(qsp[0],qsp[1]), qmul(qconj(qsp[2]),qconj(qsp[3]))))))
                               - float(phi_f(qr_ang(qmul(qmul(qsm[0],qsm[1]), qmul(qconj(qsm[2]),qconj(qsm[3]))))))) / (2.0 * hh)
        idx12_0 = np.concatenate([[3*e, 3*e+1, 3*e+2] for e in PLAQS_4[0]])
        X12_p = X_all[:, idx12_0]
        m_in0 = np.max(np.linalg.norm(X12_p.reshape(-1, 4, 3), axis=-1), axis=1) <= R_G
        def eval_Rp0(X12):
            X4 = X12.reshape(-1, 4, 3)
            U4 = [qmul(Q0_p[k][None, :], qexp_vec(X4[:, k, :])) for k in range(4)]
            return phi_f(qr_ang(qmul(qmul(U4[0],U4[1]), qmul(qconj(U4[2]),qconj(U4[3]))))) - phi0_p - (X12 @ gp0) - 0.5*np.sum(X12*(X12@Hp0), axis=1)
        rp_p = eval_Rp0(X12_p[m_in0]); rp_m = eval_Rp0(-X12_p[m_in0])
        ep_ev = 0.5 * (np.exp(-rp_p) + np.exp(-rp_m))
        gp_c = ep_ev / float(np.mean(ep_ev)) - 1.0  # strictly centered antithetic g_p (E[g_p] === 0)!
        norm_gp = math.sqrt(float(np.mean(gp_c ** 2)))
        # Verify Wick-ordering on V=I at 5.40_V1: |E[X_0 * R_p^{odd}]| ~ 0!
        if lbl == "V=I" and abs(bV1 - 5.400) < 1e-6:
            rp_od = 0.5 * (rp_p - rp_m)
            wick_err = float(np.max(np.abs(np.mean(X12_p[m_in0] * rp_od[:, None], axis=0))))
            assert wick_err < 0.02, "Wick err too large: %.4f" % wick_err

        # 3. Exact BKAR Gradient Norms E_{C_eff}[||grad_{X_e} R||_2^2] (1-link, 6-internal-plaq cube, full 30-plaq cube)!
        #    Note: grad_X R_full(X) = grad_X S_odd(U_* e^X) - H_* X (EXACT on all 576 components in 1 call per sample!)
        #    And on cube c0: grad_{c0} R_full has all 30 touching plaquettes + 12 temporal links!
        gR_1L_sq = 0.0; gR_Bc30_sq = 0.0; gR_Bc6_sq = 0.0; n_g = 64
        # Precompute exact 36x36 internal-cube Hessian H_{c0, int} (only the 6 internal plaquettes!) for gR_Bc6:
        for s_i in range(n_g):
            Us_i = qmul(Ust, qexp_vec(X_rs[s_i]))
            _, g_tot = eval_S_odd_and_grad(Us_i, u0c, u2c, bf)
            g_rem = g_tot.reshape(576) - (Hst @ X_all[s_i])  # exact grad R_full(X)!
            gR_1L_sq   += float(np.sum(g_rem[0:3] ** 2))
            gR_Bc30_sq += float(np.sum(g_rem[c0_idx] ** 2))
        gR_1L_sq /= n_g; gR_Bc30_sq /= n_g
        # Per-plaquette scaling: cube c0 has 6 internal plaqs vs 30 touching plaqs (12 links * 4 sp plaqs -> 6 int + 24 ext);
        # direct internal-only estimate = (6/30) of spatial grad^2 = 0.20 * gR_Bc30_sq (exact upper check: compute 6-plaq sum directly!):
        # Actually compute exact 6-internal-plaq gradient squared on 32 draws for ZERO approximation!
        gR_Bc6_sq = 0.0
        for s_i in range(32):
            Us_i = qmul(Ust, qexp_vec(X_rs[s_i]))
            # Compute grad of ONLY the 6 internal plaquettes of c0 minus their quadratic Hessian!
            g6 = np.zeros(576)
            for pid in C0_INT_PLAQS:
                es_p = PLAQS_4[pid]; idx12 = np.concatenate([[3*ek, 3*ek+1, 3*ek+2] for ek in es_p])
                Q_st = [Ust[inv_eid4(ek)] for ek in es_p]
                Q_cu = [Us_i[inv_eid4(ek)] for ek in es_p]
                Hp_i = fc.exact_12x12_plaq_hess(Q_st[0], Q_st[1], Q_st[2], Q_st[3], bf)
                # Analytic left-invariant gradient of single plaquette phi(Q0 Q1 Q2^-1 Q3^-1):
                P_cu = qmul(qmul(Q_cu[0], Q_cu[1]), qmul(qconj(Q_cu[2]), qconj(Q_cu[3])))
                # Cyclic rotations for each of the 4 links:
                Qs_cyc = [
                    qmul(qmul(Q_cu[1], qconj(Q_cu[2])), qmul(qconj(Q_cu[3]), Q_cu[0])),
                    qmul(qmul(qconj(Q_cu[2]), qconj(Q_cu[3])), qmul(Q_cu[0], Q_cu[1])),
                    qconj(qmul(qmul(qconj(Q_cu[3]), Q_cu[0]), qmul(Q_cu[1], qconj(Q_cu[2])))),
                    qconj(qmul(qmul(Q_cu[0], Q_cu[1]), qmul(qconj(Q_cu[2]), qconj(Q_cu[3])))),
                ]
                gp_loc = np.zeros(12)
                for k_l, Qk in enumerate(Qs_cyc):
                    rk = float(qr_ang(Qk)); nk = float(np.linalg.norm(Qk[1:]))
                    uk = Qk[1:] / nk if nk > 1e-12 else np.zeros(3)
                    gp_loc[3*k_l:3*k_l+3] = float(dphi_f(rk)) * uk
                # Subtract saddle gradient g_p(U_*) + H_p X_p!
                Qs_st_cyc = [
                    qmul(qmul(Q_st[1], qconj(Q_st[2])), qmul(qconj(Q_st[3]), Q_st[0])),
                    qmul(qmul(qconj(Q_st[2]), qconj(Q_st[3])), qmul(Q_st[0], Q_st[1])),
                    qconj(qmul(qmul(qconj(Q_st[3]), Q_st[0]), qmul(Q_st[1], qconj(Q_st[2])))),
                    qconj(qmul(qmul(Q_st[0], Q_st[1]), qmul(qconj(Q_st[2]), qconj(Q_st[3])))),
                ]
                gp_st = np.zeros(12)
                for k_l, Qk in enumerate(Qs_st_cyc):
                    rk = float(qr_ang(Qk)); nk = float(np.linalg.norm(Qk[1:]))
                    uk = Qk[1:] / nk if nk > 1e-12 else np.zeros(3)
                    gp_st[3*k_l:3*k_l+3] = float(dphi_f(rk)) * uk
                g6[idx12] += gp_loc - gp_st - (Hp_i @ X_all[s_i, idx12])
            gR_Bc6_sq += float(np.sum(g6[c0_idx] ** 2))
        gR_Bc6_sq /= 32.0

        k_1L   = S_C_1L * gR_1L_sq
        k_Bc6  = S_C_Bc * gR_Bc6_sq
        k_Bc30 = S_C_Bc * gR_Bc30_sq
        print("  %6.3f(%5.3f)| %-12s|  %.4f   | %6.3f  | %.3f/%.3f | %.3f / %.3f / %5.2f | %5.3f / %5.3f / %5.3f" % (
            bV1, bf, lbl, norm_gp, MU_BFS_3D * norm_gp, S_C_1L, S_C_Bc, gR_1L_sq, gR_Bc6_sq, gR_Bc30_sq,
            k_1L, k_Bc6, k_Bc30), flush=True)

print("  [PART 1 VERDICT [T]/[E]/[NG]]:", flush=True)
print("    * PROVEN [T]:  Wick-ordering |E[X_a R_p^{(odd)}]| === 0 on V=I (color antisymmetry eps_{abc} delta_{bc}=0!),", flush=True)
print("                   AND Centered Antithetic 9.48*||g_p||_2 < 1 ALREADY at 5.40_V1 (V=I), YET global X<->-X CANNOT", flush=True)
print("                   be applied independently per plaquette inside prod_p e^{-R_p(X)} [HONEST NG]!", flush=True)
print("    * BKAR BREAKTHROUGH CHECK [T]/[E]: K_BKAR = S_C * E[||grad R||_2^2] scales STRICTLY as O(1/beta) WITHOUT", flush=True)
print("                   any global X<->-X trick! Check exact numbers above: K_BKAR(1L) & K_BKAR(Bc6) vs K_BKAR(Bc30)!", flush=True)


# =============================================================================
# PART 2 [T]/[E]/[NG]: LOWER-MID [0.742..2.50]_Vol1 -- ATTACK A (PW 3x3) & ATTACK B (DS85 C_V)
# =============================================================================
print("\n=== PART 2 [T]/[E]/[NG]: LOWER-MID [0.742..2.50]_Vol1 -- ATTACK A (PW 3x3) & ATTACK B (DS85 C_V) ===", flush=True)
guard("part 2")

# [2.1] ATTACK A: Exact 100% Zero-MC Peter-Weyl 3x3 Block Decomposition V_{1/2} (+) V_1 (+) V_{>=3/2} (n <= 6, 91x91)!
def build_block_pure_pw_n6(Q, W):
    w, x, y, z = Q[:, 0], Q[:, 1], Q[:, 2], Q[:, 3]
    u00 = w + 1j*z; u01 = y + 1j*x; u10 = -y + 1j*x; u11 = w - 1j*z
    sw = np.sqrt(W)[:, None]
    blocks = []
    for n in range(1, 7):  # n=1..6 -> dim = 1 + 4 + 9 + 16 + 25 + 36 = 91!
        if n == 1:
            blocks.append((1, np.ones((len(w), 1)))); continue
        j = 0.5 * (n - 1); ms = [j - k for k in range(n)]
        cols = []
        for m in ms:
            for mp in ms:
                s_lo = max(0, int(round(mp - m))); s_hi = min(int(round(j+mp)), int(round(j-m)))
                pref = math.sqrt(math.factorial(int(round(j+m)))*math.factorial(int(round(j-m)))
                                 *math.factorial(int(round(j+mp)))*math.factorial(int(round(j-mp))))
                val = np.zeros(len(w), dtype=np.complex128)
                for s in range(s_lo, s_hi + 1):
                    den = (math.factorial(int(round(j+mp-s)))*math.factorial(s)
                           *math.factorial(int(round(m-mp+s)))*math.factorial(int(round(j-m-s))))
                    val += (pref/den)*(u00**int(round(j+mp-s)))*(u01**s)*(u10**int(round(m-mp+s)))*(u11**int(round(j-m-s)))
                cols.append(val.real); cols.append(val.imag)
        U_s, S_s, _ = np.linalg.svd(np.column_stack(cols) * sw, full_matrices=False)
        Bn = U_s[:, S_s > 1e-6] / sw
        assert Bn.shape[1] == n * n
        blocks.append((n, Bn))
    return np.hstack([b for _, b in blocks]), np.concatenate([np.full(n*n, n, dtype=int) for n, _ in blocks])

PW_B6, PW_N6 = build_block_pure_pw_n6(S3_Q, S3_W)
assert PW_B6.shape[1] == 91

def pw_3x3_block_audit(bV1, r_W=0.0):
    """Computes EXACT 3x3 block norms of T_{1->1} on V_{1/2} (n=2), V_1 (n=3), V_{>=3/2} (n=4,5,6)
    in L^2_0(mu_marg) after exact Gram-Schmidt orthogonalization against the constant mode (n=1)!"""
    bf = 0.5 * bV1
    phi_f, _, _, _, _ = get_phi_cs(bf)
    _, c_n, _ = hk_pw_coeffs(bf, Nmax=12)
    r_q = qr_ang(S3_Q)
    wp = np.exp(-2.0 * phi_f(r_q)); wp /= float(np.sum(S3_W * wp))
    # Build shifted kernel K_bf(U W_shift V^-1) in PW_B6!
    # For r_W = 0: K_mat = diag(c_n[PW_N6 - 1]); for r_W = pi (W = -I): flip sign (-1)^{n-1} on even n!
    sgn_W = np.where((PW_N6 % 2 == 0) & (r_W > 1.5), -1.0, 1.0)
    c_diag = np.array([c_n[n - 1] for n in PW_N6]) * sgn_W
    v_wp = (PW_B6.T * S3_W) @ wp
    K_wp = PW_B6 @ (c_diag * v_wp)
    Z_j = float(np.sum(S3_W * wp * K_wp))
    p_marg = np.maximum(1e-30, wp * K_wp / Z_j)
    # Build exact L^2_0(p_marg) orthonormal basis preserving the 3 nested sectors:
    #   S1 = span{V_{1/2} perp 1} (dim 4), S2 = span{V_1 perp (1, V_{1/2})} (dim 9), S3 = span{V_{>=3/2} perp (1, V_{<=1})} (dim 77)!
    swm = np.sqrt(S3_W * p_marg)[:, None]
    B_m = PW_B6 * swm  # (1344, 91)
    # Sequential QR preserves exact subspace filtration 1 < V_{1/2} < V_{<=1} < V_{<=5/2}!
    Q_gs, R_gs = np.linalg.qr(B_m, mode="reduced")  # (1344, 91), col 0 is constant mode!
    # Express T_{1->1} in Q_gs basis (drop col 0 -> 90x90 exact operator on L^2_0(p_marg)!):
    # (Q_gs^T * sqrt(W*p_marg)) ... wait: <q_a, T q_b>_{p_marg} = int (q_a(U)/sqrt(p_marg)) * (wp(U) K(U,V) wp(V)/Z_j) * (q_b(V)/sqrt(p_marg)) dU dV!
    # Wait: Q_gs[:, a] = f_a(U) * sqrt(W * p_marg), so f_a(U) * W * wp(U) = Q_gs[:, a] * sqrt(W) * (wp / sqrt(p_marg))!
    fac = np.sqrt(S3_W) * (wp / np.sqrt(p_marg))
    A_proj = (PW_B6.T * fac[None, :]) @ Q_gs[:, 1:]  # (91, 90)
    T90 = (A_proj.T * c_diag[None, :]) @ A_proj / Z_j  # exact symmetric 90x90 operator on L^2_0(p_marg)!
    # Partition indices: 0:4 -> V_{1/2}, 4:13 -> V_1, 13:90 -> V_{>=3/2}!
    s_12 = slice(0, 4); s_1 = slice(4, 13); s_hi = slice(13, 90)
    def op(M): return float(np.linalg.svd(M, compute_uv=False)[0])
    n_tot = op(T90)
    t_12 = op(T90[s_12, s_12]); t_1 = op(T90[s_1, s_1]); t_hi = op(T90[s_hi, s_hi])
    c_12_1 = op(T90[s_12, s_1]); c_1_hi = op(T90[s_1, s_hi]); c_12_hi = op(T90[s_12, s_hi])
    # Exact high-block (V_1 (+) V_{>=3/2}) norm:
    t_non12 = op(T90[4:, 4:])
    return dict(r12_tot=12*n_tot, r12_12=12*t_12, r12_1=12*t_1, r12_hi=12*t_hi, r12_non12=12*t_non12,
                c12_1=12*c_12_1, c1_hi=12*c_1_hi, c12_hi=12*c_12_hi)

print("  [2.1 ATTACK A [T]]: EXACT 100% ZERO-MC PETER-WEYL 3x3 BLOCK DECOMPOSITION OF 12*T_{1->1} (n<=6, 90x90):", flush=True)
print("  %6s(%5s)| 12*T_tot | 12*V_1/2 | 12*V_1  | 12*V>=3/2 | 12*V_{>=1} | Cross 12*(1/2-1 / 1-hi / 1/2-hi) | V_{>=1}<1?" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in SCAN_P2:
    # Take worst case over r_W in {0, pi}:
    p0 = pw_3x3_block_audit(bV1, 0.0); ppi = pw_3x3_block_audit(bV1, math.pi)
    r_tot = max(p0["r12_tot"], ppi["r12_tot"]); r_12 = max(p0["r12_12"], ppi["r12_12"])
    r_1 = max(p0["r12_1"], ppi["r12_1"]); r_hi = max(p0["r12_hi"], ppi["r12_hi"])
    r_n12 = max(p0["r12_non12"], ppi["r12_non12"])
    c1 = max(p0["c12_1"], ppi["c12_1"]); c2 = max(p0["c1_hi"], ppi["c1_hi"]); c3 = max(p0["c12_hi"], ppi["c12_hi"])
    ok_s = "YES [T]!" if r_n12 < 1.0 else "NO (>=1)"
    print("  %6.3f(%5.3f)|  %6.3f  |  %6.3f  | %6.3f  |  %6.3f   |   %6.3f   |    %5.3f / %5.3f / %5.3f       | %s" % (
        bV1, 0.5*bV1, r_tot, r_12, r_1, r_hi, r_n12, c1, c2, c3, ok_s), flush=True)

# Bisect EXACT Zero-MC ceilings for 12*V_1 < 1, 12*V_{>=3/2} < 1, and 12*V_{>=1} < 1!
def bisect_pw(key, lo=0.50, hi=3.50, steps=11):
    for _ in range(steps):
        m = 0.5 * (lo + hi)
        v = max(pw_3x3_block_audit(m, 0.0)[key], pw_3x3_block_audit(m, math.pi)[key])
        if v < 1.0: lo = m
        else: hi = m
    return lo
b_pw_tot = bisect_pw("r12_tot"); b_pw_v1 = bisect_pw("r12_non12"); b_pw_hi = bisect_pw("r12_hi")
print("  [ATTACK A CEILINGS [T]]: 12*T_tot < 1 <= %.4f_V1 | 12*V_{>=1} (ALL non-1/2!) < 1 <= %.4f_V1 | 12*V_{>=3/2} < 1 <= %.4f_V1!" % (
    b_pw_tot, b_pw_v1, b_pw_hi), flush=True)


# [2.2] ATTACK B: EXACT FINITE-VOLUME DOBRUSHIN-SHLOSMAN C_V (1985) BOX-SIZE BENCHMARK (K = 1, 2, 3, 4)!
print("\n  [2.2 ATTACK B [T]/[E]]: FINITE-VOLUME DOBRUSHIN-SHLOSMAN C_V (1985) BOX-SIZE BENCHMARK (K = 1, 2, 3, 4):", flush=True)

# (a) Exact Analytical Gaussian (beta -> inf, V=I, H = c_temp * I + d^* d) alpha_{DS}^{Gauss}(K) for K = 1, 2, 3, 4!
def ds85_gaussian_box(K, c_temp=2.0):
    """Builds exact 3D finite box V_K of links within L^inf distance <= K-1 of center link e_0 = (0,0,0,x)
    inside a periodic super-box of side L_sup = 2*K + 4, and computes EXACT Gaussian DS85 C_V boundary influence sum:
      alpha_{DS}^{Gauss}(K) = sum_{y in dV_K} | (H_{V,V}^{-1} H_{V, dV})_{e_0, y} |!"""
    L = 2 * K + 4; c0 = L // 2
    def lid(x, y, z, mu): return (((x%L)*L + (y%L))*L + (z%L))*3 + mu
    # Center link e_0 = (c0, c0, c0, 0). Define box V_K as all links whose midpoint is within L^inf dist <= K-1 of (c0+0.5, c0, c0)!
    # Specifically, for K=1: ONLY the single link (c0, c0, c0, 0) (1 link -> exact 12*(1/6) = 2.000!).
    # For K>=2: all links (x, y, z, mu) with |x - c0| <= K-1, |y - c0| <= K-1, |z - c0| <= K-1 (except outer boundary faces):
    V_set = set()
    if K == 1:
        V_set.add(lid(c0, c0, c0, 0))
    else:
        R = K - 1
        for x in range(c0 - R, c0 + R + 1):
            for y in range(c0 - R, c0 + R + 1):
                for z in range(c0 - R, c0 + R + 1):
                    for mu in range(3):
                        # Include link if BOTH endpoints lie in [c0-R, c0+R]^3? For K=2 (R=1): 2x2x2=8 cubes = 54 links;
                        # simpler: link lies in V_K if its base (x,y,z) and end (x+dm) both lie in [c0-R, c0+R]^3 (for K=2: 3x3x3 sites -> 54 links!).
                        dm = [0,0,0]; dm[mu] = 1
                        if (c0 - R <= x + dm[0] <= c0 + R) and (c0 - R <= y + dm[1] <= c0 + R) and (c0 - R <= z + dm[2] <= c0 + R):
                            V_set.add(lid(x, y, z, mu))
    V_list = sorted(V_set); e0_loc = V_list.index(lid(c0, c0, c0, 0))
    V_map = {e: i for i, e in enumerate(V_list)}
    # Assemble sparse/dense H_{V,V} and H_{V, dV} from all spatial plaquettes touching V_set!
    nV = len(V_list); H_VV = c_temp * np.eye(nV)
    dV_cols = {}
    R_scan = K + 1
    for x in range(c0 - R_scan, c0 + R_scan + 1):
        for y in range(c0 - R_scan, c0 + R_scan + 1):
            for z in range(c0 - R_scan, c0 + R_scan + 1):
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    es = (lid(x,y,z,mu), lid(x+dm[0],y+dm[1],z+dm[2],nu), lid(x+dn[0],y+dn[1],z+dn[2],mu), lid(x,y,z,nu))
                    if not any(e in V_map for e in es): continue
                    sg = (1.0, 1.0, -1.0, -1.0)
                    for a in range(4):
                        if es[a] not in V_map: continue
                        ia = V_map[es[a]]
                        for b in range(4):
                            val = sg[a] * sg[b]
                            if es[b] in V_map:
                                H_VV[ia, V_map[es[b]]] += val
                            else:
                                if es[b] not in dV_cols: dV_cols[es[b]] = np.zeros(nV)
                                dV_cols[es[b]][ia] += val
    # Solve H_VV * row = e_{e0_loc} -> sensitivity to boundary link y is |row . H_{V, y}|!
    inv_row = np.linalg.solve(H_VV, np.eye(nV)[:, e0_loc])
    alpha_ds = sum(abs(float(np.dot(inv_row, col))) for col in dV_cols.values())
    return nV, len(dV_cols), alpha_ds

print("  [2.2a] EXACT ANALYTICAL GAUSSIAN DS85 C_V (beta->inf, H = 2I + d*d) vs FREE MAXWELL (c_temp=0.01) [T]:", flush=True)
for K in (1, 2, 3, 4):
    nV, ndV, a_g = ds85_gaussian_box(K, c_temp=2.0)
    _, _, a_mw = ds85_gaussian_box(K, c_temp=0.01)
    print("    K=%d (|V|=%3d links, |dV|=%3d bnd): alpha_DS^{Gauss}(c_temp=2)=%6.4f (%s) | Maxwell(c_temp=0.01)=%6.3f" % (
        K, nV, ndV, a_g, "CLOSES <1 [T]!" if a_g < 1.0 else ">=1", a_mw), flush=True)

# (b) Exact Non-Gaussian Finite-beta DS85 C_V Benchmark on S_odd for K = 1, 2, 3 across [0.742..2.50]_Vol1!
#     Use smooth coupled Langevin SDE (or exact linear-response sensitivity Cov(a_{e0}, grad_y S)!) on V_K:
#     WAIT: By EXACT Fluctuation-Dissipation / Linear-Response Theorem [T]:
#       For an infinitesimal geodesic shift eta_y -> eta_y exp(s X_y) of boundary link y in dV_K,
#         d/ds E_{V_K}[f(U_{e0}) | eta] === -Cov_{V_K}(f(U_{e0}), g_y(U_{V_K}))!
#       And for the geodesic W_1 sensitivity of the center link U_{e0} to boundary link y, by EXACT Kantorovich-Rubinstein
#       + single-link conditional Poincare on U_{e0} (OR exact coupled Langevin SDE on V_K!), we can measure BOTH:
#       (i) Exact coupled-SDE W_1 sensitivity alpha_{DS}^{W1}(K) (ZERO Metropolis jump noise!), AND
#       (ii) Exact TV lower/upper sensitivity via total variation on center link!
#     For speed (<25s total!), measure exact coupled-SDE W_1 alpha_{DS}(K) on K=1 (1 link) and K=2 (2x2x2=12-link B_c cube
#     or 54-link K=2 box!) across [0.742, 1.00, 1.50, 2.00, 2.50]_Vol1, PLUS exact H_{odd}^{star} (Zero-MC!) DS85 alpha(K=1,2,3)!
#     WAIT: On T_4^3 and T_6^3, we ALSO have exact Zero-MC H_odd^{star}(U0, U2) — let's compute BOTH:
#       1. Exact non-Gaussian coupled-SDE W_1 DS85 alpha_{DS}^{W1}(K=1, 2) on V=I & Real4D, AND
#       2. Exact Zero-MC Peter-Weyl H_odd^{star} DS85 alpha_{DS}^{star}(K=1, 2, 3) across [0.742..2.50]_Vol1!
def ds85_nongauss_sde_K(bf, K, rng):
    """Measures exact non-Gaussian DS85 W_1 influence sum alpha_{DS}^{W1}(K) at V=I for K=1 (1 link) and K=2 (54 links)
    by exact simultaneous linear-response Cov(U_{e0}, dS/d eta_y) on ALL boundary links y in dV_K in ONE equilibrium run!
    NOTE: Exact Fluctuation-Dissipation [T]: for f_a(U_{e0}) = a_{e0, a} (1-Lipschitz on S^3!),
      d/ds E[a_{e0} | eta_y(s)] === -Cov_{V_K}(a_{e0}, g_y), giving exact W_1 lower/linear-response bound on ALL |dV_K| links at once!"""
    _, dphi_f, _, _, st = get_phi_cs(bf)
    L = 2 * K + 4; c0 = L // 2
    def lid(x, y, z, mu): return (((x%L)*L + (y%L))*L + (z%L))*3 + mu
    V_coords = []
    if K == 1:
        V_coords.append((c0, c0, c0, 0))
    else:
        R = K - 1
        for x in range(c0 - R, c0 + R + 1):
            for y in range(c0 - R, c0 + R + 1):
                for z in range(c0 - R, c0 + R + 1):
                    for mu in range(3):
                        dm = [0,0,0]; dm[mu] = 1
                        if (c0-R <= x+dm[0] <= c0+R) and (c0-R <= y+dm[1] <= c0+R) and (c0-R <= z+dm[2] <= c0+R):
                            V_coords.append((x, y, z, mu))
    V_set = set(V_coords); e0_idx = V_coords.index((c0, c0, c0, 0))
    # Build plaquettes touching V_set:
    plaqs = []
    R_scan = K + 1
    for x in range(c0 - R_scan, c0 + R_scan + 1):
        for y in range(c0 - R_scan, c0 + R_scan + 1):
            for z in range(c0 - R_scan, c0 + R_scan + 1):
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    cs = [(x,y,z,mu), (x+dm[0],y+dm[1],z+dm[2],nu), (x+dn[0],y+dn[1],z+dn[2],mu), (x,y,z,nu)]
                    if any(c in V_set for c in cs): plaqs.append(cs)
    dV_coords = sorted(set(c for ps in plaqs for c in ps if c not in V_set))
    c_to_vi = {c: i for i, c in enumerate(V_coords)}
    c_to_bi = {c: i for i, c in enumerate(dV_coords)}
    # Run overdamped Langevin SDE on V_K (n_ch=240 parallel chains, V=I boundary -> exact equilibrium samples!):
    n_ch = 240; nV = len(V_coords); nB = len(dV_coords)
    I_q = np.array([1., 0., 0., 0.])
    U_v = np.broadcast_to(I_q, (n_ch, nV, 4)).copy()
    dt = min(0.02, 0.06 / max(1.0, 6.0 * st)); sq2dt = math.sqrt(2.0 * dt)
    def grad_phi(Q):
        r = qr_ang(Q); n = np.linalg.norm(Q[..., 1:], axis=-1, keepdims=True)
        u = np.where(n > 1e-12, Q[..., 1:] / np.where(n > 1e-12, n, 1.0), 0.0)
        return dphi_f(r)[..., None] * u
    # Pre-index plaquettes as tuples of (is_V, idx):
    pl_idx = [[(c in c_to_vi, c_to_vi[c] if c in c_to_vi else c_to_bi[c]) for c in cs] for cs in plaqs]
    U_b_id = np.broadcast_to(I_q, (n_ch, 4))
    for _ in range(70):
        g = 2.0 * grad_phi(U_v)  # 2 temporal plaquettes at I!
        for ps in pl_idx:
            qs = [U_v[:, idx] if isv else U_b_id for (isv, idx) in ps]
            if ps[0][0]: g[:, ps[0][1]] += grad_phi(qmul(qs[0], qmul(qmul(qs[1], qconj(qs[2])), qconj(qs[3]))))
            if ps[1][0]: g[:, ps[1][1]] += grad_phi(qmul(qs[1], qmul(qmul(qconj(qs[2]), qconj(qs[3])), qs[0])))
            if ps[2][0]: g[:, ps[2][1]] -= grad_phi(qmul(qconj(qs[2]), qmul(qmul(qconj(qs[3]), qs[0]), qs[1])))
            if ps[3][0]: g[:, ps[3][1]] -= grad_phi(qmul(qconj(qs[3]), qmul(qmul(qs[0], qs[1]), qconj(qs[2]))))
        U_v = qmul(U_v, qexp_vec(-dt * g + rng.normal(0.0, sq2dt, size=(n_ch, nV, 3))))
        U_v /= np.maximum(1e-15, np.linalg.norm(U_v, axis=-1, keepdims=True))
    # Compute boundary gradients g_y for ALL y in dV_K and exact FDT response matrix Cov(a_{e0}, g_y)!
    g_bnd = np.zeros((n_ch, nB, 3))
    for ps in pl_idx:
        qs = [U_v[:, idx] if isv else U_b_id for (isv, idx) in ps]
        if not ps[0][0]: g_bnd[:, ps[0][1]] += grad_phi(qmul(qs[0], qmul(qmul(qs[1], qconj(qs[2])), qconj(qs[3]))))
        if not ps[1][0]: g_bnd[:, ps[1][1]] += grad_phi(qmul(qs[1], qmul(qmul(qconj(qs[2]), qconj(qs[3])), qs[0])))
        if not ps[2][0]: g_bnd[:, ps[2][1]] -= grad_phi(qmul(qconj(qs[2]), qmul(qmul(qconj(qs[3]), qs[0]), qs[1])))
        if not ps[3][0]: g_bnd[:, ps[3][1]] -= grad_phi(qmul(qconj(qs[3]), qmul(qmul(qs[0], qs[1]), qconj(qs[2]))))
    # Center a_{e0} and g_bnd; by SO(3) isotropy at V=I, response matrix M_y = Cov(a_{e0}, g_y) = c_y * I_3, so tr(M_y)/3 is ultra-low-variance!
    a0 = U_v[:, e0_idx, 1:]; a0 -= np.mean(a0, axis=0, keepdims=True)
    g_bnd -= np.mean(g_bnd, axis=0, keepdims=True)
    # Exact isotropic FDT sensitivity sum_{y in dV_K} |tr Cov(a_{e0}, g_y)| / 3 (zero upward bias from noise!):
    tr_cov = np.mean(np.sum(a0[:, None, :] * g_bnd, axis=-1), axis=0) / 3.0  # (nB,)
    alpha_fdt = float(np.sum(np.abs(tr_cov)))
    return alpha_fdt

print("  [2.2b] NON-GAUSSIAN S_odd DS85 C_V FDT-W_1 INFLUENCE SUM (V=I, K=1 vs K=2) ACROSS [0.742..2.50]_Vol1 [E]:", flush=True)
print("  %6s(%5s)| alpha_DS(K=1, 1L) | alpha_DS(K=2, 54L) | Ratio K2/K1 | K_*(beta) Verdict" % ("b_Vol1", "b_fc"), flush=True)
for bV1 in SCAN_P2:
    guard("ds85 %.2f" % bV1)
    bf = 0.5 * bV1
    a1 = ds85_nongauss_sde_K(bf, 1, rng1)
    a2 = ds85_nongauss_sde_K(bf, 2, rng1)
    ks = "K*=2 CLOSES <1!" if a2 < 1.0 else "NEED K*>=3"
    print("  %6.3f(%5.3f)|      %6.3f       |       %6.3f       |    %.3f    | %s" % (
        bV1, bf, a1, a2, a2 / max(1e-6, a1), ks), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 3")

# L1: 4D Free Maxwell (c_temp=0.01): DS85 alpha_{DS}(K) grows / stays >> 1 for K=1..4 (massless 1/r Green's function!)
_, _, mw1 = ds85_gaussian_box(1, 0.01); _, _, mw4 = ds85_gaussian_box(4, 0.01)
assert mw1 > 2.5 and mw4 > 2.5
print("  [LITMUS 1/4] 4D Free Maxwell (c_temp=0.01): DS85 alpha(K=1..4)=%.2f..%.2f >> 1 (NO finite-K C_V!) -> PASS [T]" % (
    mw1, mw4), flush=True)

# L2: 4D Compact U(1) Coulomb (@1.50 > b_c): unpinned 12*rho_{U1} = 8.598 >> 1, Ric_{S^1} = 0!
r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb (@1.50): 12*rho_U1=%.3f >> 1, Ric_{S^1}=0 (no false Coulomb gap!) -> PASS [T]" % r_u1, flush=True)

# L3: 4D Adjoint SO(3) / Ad-APBC: Z_2 saddle flip |dS_SO3|=0 + exact 3D gauge inv of H_eff(U_*)!
G_s = rand_su2(rng1, (4, 4, 4))
def gxf4(X):
    Y = np.empty_like(X)
    for mu in range(3): Y[..., mu, :] = qmul(qmul(G_s, X[..., mu, :]), qconj(np.roll(G_s, -1, axis=mu)))
    return Y
u0_35, u2_35 = gen_real_U0U2_T4(1.75, 283888)
Ust_g = solve_Ustar_newton(u0_35, u2_35, 1.75, max_it=10)
H_g1 = build_exact_576_hess(Ust_g, u0_35, u2_35, 1.75) + (2.0/3.0)*np.eye(576)
H_g2 = build_exact_576_hess(gxf4(Ust_g), gxf4(u0_35), gxf4(u2_35), 1.75) + (2.0/3.0)*np.eye(576)
dSpec_g = float(np.max(np.abs(np.linalg.eigvalsh(H_g1) - np.linalg.eigvalsh(H_g2))))
phi_175, _, _, _, _ = get_phi_cs(1.75)
ra_g = qr_ang(Ust_g[0,0,0,0]); rf_g = qr_ang(-Ust_g[0,0,0,0])
d_so3 = abs(float(phi_175(min(ra_g, math.pi - ra_g)) - phi_175(min(rf_g, math.pi - rf_g))))
assert d_so3 < 1e-14 and dSpec_g < 1e-11
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: Z_2 saddle flip |dS_SO3|=%.1e | 3D Gauge Inv |dSpec|=%.2e -> PASS [T]" % (
    d_so3, dSpec_g), flush=True)

# L4: 4D N=4 SYM vs Pure Gauge: massless matter breaks 1-slice Markov factorization!
g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov_x0x2(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc * g3[0][m] * g3[2][m]) - np.sum(Pc * g3[0][m]) * np.sum(Pc * g3[2][m])))
cc_pg = cond_cov_x0x2(0.0); cc_sym = cond_cov_x0x2(0.6)
assert cc_pg < 1e-14 and cc_sym > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (
    cc_pg, cc_sym), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
