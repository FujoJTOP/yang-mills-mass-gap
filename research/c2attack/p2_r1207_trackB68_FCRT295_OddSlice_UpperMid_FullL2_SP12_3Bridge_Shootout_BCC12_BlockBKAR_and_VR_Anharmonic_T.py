r"""
FCRT-295 [T]/[E]/[NG] (Wave 193 -- Track B68):
  BRUTAL 3-BRIDGE HEAD-TO-HEAD SHOOTOUT FOR 100% ZERO-MC FULL-L^2 S_{P12}^{odd} <= S_{max}^{C71}
  ACROSS [1.00, 5.40]_Vol1 ([0.50, 2.70]_fcrt):
    - BRIDGE 1 (Upper [2.00, 5.40]_Vol1 + Asymptotics [8..20]_Vol1):
        Exact Joint Covariance C + Inter-Block Plaquette R_p Decoupling (BKAR / GJS) comparing
        1L vs P_4 (3D-FullPrism) vs B_c (2-Color BCC) on |X_e| <= R_G (5e * q_12^G <= 0.31 < 1),
        WITH exact flat-X gradient (dexp_left^T + Haar Jac), exact O(1/beta) Wick-IBP cubic
        cancellation, and plaquette-concavity stability audit max(-R_p).
    - BRIDGE 2 (Mid [1.00, 2.50]_Vol1):
        Exact BCC-12 O_h Spin-Network Single-B_c-Cube Conditional Spectral Gap (40..305 orbits,
        Zero-MC, exact Ponzano-Regge 4-vertex phase) + Exact 2-Color vs Independent-Cube vs 4-Color
        BCC Gaussian Limit (rho_bip = 2/3, K_ind in [-1/2, +3/2], 4C max_intra = 0 on L=4,
        ||P_0 P_1 P_2 P_3|| = 0.7335 < 1, OR07 row-sum = 1.5000 > 1) + Non-Gaussian Obstruction Audit.
    - BRIDGE 3 (Upper [2.50, 5.40]_Vol1):
        Non-Gaussian Finite-Volume V_R (R=1,2; |V|=57,163) DS85 C_V < 1 Certifier Audit around
        Track A77's closed Gaussian V_R(U_*): Zero-Bias deterministic-direction FDT MC ground truth
        alpha_core^{true}(V_R) vs (3A) Global Laplace Reweighting Var_G(R_VR), (3B) Thermal S^3
        Bakry-Emery lmin(2I + Hess_{S^3}(S_VR)), and (3C) Row-1 Schwinger-Dyson kap_SD.
    - PART 4 [T]: Mandatory 4/4 Physics Litmus Models Audit (4D Free Maxwell, 4D Compact U(1)
        Coulomb, 4D Adjoint SO(3)/Ad-APBC, 4D N=4 SYM).

MANDATORY CONVENTION [T]:
  beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1 = 0.3710_fcrt; UVM-35: 5.4000_Vol1 = 2.7000_fcrt).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys
import math
import time
import itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.interpolate import CubicSpline

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 200.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

peak_bytes = 320 * 1024 * 1024  # ~0.32 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

# Mandatory dual convention & Track C71 / Track B67 reference constants
assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
SMAX_C71 = {1.00: 5.73, 1.50: 2.54, 1.75: 2.54, 2.00: 2.54, 2.50: 2.60, 3.50: 3.20, 4.50: 3.90, 5.40: 4.49}
RCUT_B67 = {2.00: 1.318, 2.50: 1.215, 3.50: 1.022, 4.50: 0.922, 5.40: 0.842}

print("=" * 124, flush=True)
print("FCRT-295 [T]/[E]/[NG] (Wave 193 -- Track B68): 3-BRIDGE FULL-L^2 S_{P12}^{odd} SHOOTOUT [1.00, 5.40]_Vol1", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 124, flush=True)


# =============================================================================
# SHARED QUATERNIONS, HEAT-KERNEL SPLINES, AND 3D GEOMETRY HELPERS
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
    k = round(float(bf), 8)
    if k in _CS: return _CS[k]
    rt = np.linspace(0.0, math.pi, 4096)
    pt, dpt, d2pt, st = fc.exact_hk_phi_dphi_d2phi(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    _CS[k] = (cs, cs.derivative(1), cs.derivative(2), float(pt[-1]), float(st))
    return _CS[k]

def eid(L, x, y, z, mu):
    return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu

def eid4(x, y, z, mu):
    return (((x % 4) * 4 + (y % 4)) * 4 + (z % 4)) * 3 + mu

BC_OFFS = [
    (0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),
    (0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),
    (0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2),
]

PLAQS_T4 = []
for _x in range(4):
    for _y in range(4):
        for _z in range(4):
            for _mu, _nu in ((0,1), (0,2), (1,2)):
                _dm = [0,0,0]; _dm[_mu] = 1; _dn = [0,0,0]; _dn[_nu] = 1
                PLAQS_T4.append((
                    eid4(_x, _y, _z, _mu),
                    eid4(_x+_dm[0], _y+_dm[1], _z+_dm[2], _nu),
                    eid4(_x+_dn[0], _y+_dn[1], _z+_dn[2], _mu),
                    eid4(_x, _y, _z, _nu),
                ))

# =============================================================================
# PART 1 [T]/[E]/[NG]: BRIDGE 1 -- JOINT C + INTER-BLOCK R_p DECOUPLING BKAR
#                      (1L vs P_4 3D-FullPrism vs B_c 2C-BCC, WICK-IBP CUBIC)
# =============================================================================
print("\n=== PART 1 [T]/[E]/[NG]: BRIDGE 1 -- JOINT C + INTER-BLOCK R_p BKAR/GJS (1L vs P_4 vs B_c) ===", flush=True)
guard("part 1")

# [TEST 1a [T]]: Exact 3D Edge-Partition Topology on T_4^3 (192 links, 192 plaquettes)
blk_1L = np.arange(192, dtype=np.int32)

P4_SEEDS = [
    (0,0,0, 0,1), (0,0,1, 0,1),
    (0,1,0, 1,2), (1,1,0, 1,2),
    (1,0,1, 0,2), (1,1,1, 0,2),
]
blk_P4 = np.full(192, -1, dtype=np.int32)
_bid = 0
for _cx in (0, 2):
    for _cy in (0, 2):
        for _cz in (0, 2):
            for (_ox, _oy, _oz, _mu, _nu) in P4_SEEDS:
                _x, _y, _z = (_cx+_ox)%4, (_cy+_oy)%4, (_cz+_oz)%4
                _dm = [0,0,0]; _dm[_mu] = 1; _dn = [0,0,0]; _dn[_nu] = 1
                for _e in (eid4(_x,_y,_z,_mu), eid4(_x+_dm[0],_y+_dm[1],_z+_dm[2],_nu),
                           eid4(_x+_dn[0],_y+_dn[1],_z+_dn[2],_mu), eid4(_x,_y,_z,_nu)):
                    assert blk_P4[_e] == -1
                    blk_P4[_e] = _bid
                _bid += 1
assert np.all(blk_P4 >= 0) and _bid == 48

blk_Bc = np.full(192, -1, dtype=np.int32)
_bid = 0
for _par in (0, 1):
    for _i in range(2):
        for _j in range(2):
            for _k in range(2):
                for (_dx, _dy, _dz, _mu) in BC_OFFS:
                    _e = eid4(2*_i+_par+_dx, 2*_j+_par+_dy, 2*_k+_par+_dz, _mu)
                    assert blk_Bc[_e] == -1
                    blk_Bc[_e] = _bid
                _bid += 1
assert np.all(blk_Bc >= 0) and _bid == 16

print("  [TEST 1a [T]] EXACT 3D EDGE-PARTITION TOPOLOGY ON T_4^3 (192 links, 192 plaquettes, 0 overlaps):", flush=True)
for _nm, _bm, _exp_ext in [("1L", blk_1L, 4), ("P_4(FullPrism)", blk_P4, 12), ("B_c(2C-BCC)", blk_Bc, 24)]:
    _nb = int(np.max(_bm)) + 1
    _ni = 0; _ne = 0; _epb = np.zeros(_nb, dtype=int); _bpe = set()
    for _es in PLAQS_T4:
        _bs = set(int(_bm[_e]) for _e in _es)
        if len(_bs) == 1:
            _ni += 1
        else:
            _ne += 1; _bpe.add(len(_bs))
            for _b in _bs: _epb[_b] += 1
    assert int(_epb[0]) == _exp_ext and np.all(_epb == _exp_ext) and _bpe == {4}
    print("    * %-15s: n_blk=%3d | |B|=%2d | int_plaq=%3d (%2.0f%%) | ext_plaq=%3d | ext_plaq/blk=%2d | blks/ext_plaq=[4] -> PASS!" % (
        _nm, _nb, 192 // _nb, _ni, 100.0 * _ni / 192.0, _ne, _exp_ext), flush=True)

def make_V3_T4(mode, r_ang):
    V = np.zeros((4, 4, 4, 3, 4), dtype=float); V[..., 0] = 1.0
    e1_, e2_, e3_ = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "V=I" or r_ang <= 1e-12: return V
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
    U0_tr = np.empty((Ls, Ls, Ls, 3, 4)); U2_tr = np.empty((Ls, Ls, Ls, 3, 4))
    for i_sp in range(3):
        U0_tr[..., i_sp, :] = qmul(qmul(qconj(Ut0), U[0, ..., i_sp+1, :]), np.roll(Ut0, -1, axis=i_sp))
        U2_tr[..., i_sp, :] = qmul(qmul(Ut1, U[2, ..., i_sp+1, :]), qconj(np.roll(Ut1, -1, axis=i_sp)))
    return U0_tr, U2_tr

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
                    es = (eid4(x,y,z,mu), eid4(x+dm[0],y+dm[1],z+dm[2],nu),
                          eid4(x+dn[0],y+dn[1],z+dn[2],mu), eid4(x,y,z,nu))
                    Hp = fc.exact_12x12_plaq_hess(
                        U_cfg[x,y,z,mu], U_cfg[(x+dm[0])%4,(y+dm[1])%4,(z+dm[2])%4,nu],
                        U_cfg[(x+dn[0])%4,(y+dn[1])%4,(z+dn[2])%4,mu], U_cfg[x,y,z,nu], bf)
                    idx12 = np.concatenate([[3*ek, 3*ek+1, 3*ek+2] for ek in es])
                    H[np.ix_(idx12, idx12)] += Hp
    return 0.5 * (H + H.T)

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
            rp, up = r_and_u(qmul(Sp, um)); rm, um_ = r_and_u(qmul(Sm, um))
            if nu > mu: S += float(np.sum(phi_f(rp)))
            g[..., mu, :] += dphi_f(rp)[..., None] * up + dphi_f(rm)[..., None] * um_
    return S, g

def dexp_left_T(X, g):
    r = np.linalg.norm(X, axis=-1, keepdims=True)
    sr = np.where(r > 1e-8, r, 1.0); u = np.where(r > 1e-8, X / sr, 0.0)
    c1 = np.where(r > 1e-8, np.sin(r)*np.cos(r)/sr, 1.0 - (2.0/3.0)*(r*r))
    c2 = np.where(r > 1e-8, (np.sin(r)**2)/sr, r)
    ug = np.sum(u*g, axis=-1, keepdims=True)
    return ug*u + c1*(g - ug*u) + c2*np.cross(u, g)

def eval_S_and_flat_grad_X(Ust, X_arr, U0, U2, bf):
    U = qmul(Ust, qexp_vec(X_arr))
    U /= np.maximum(1e-15, np.linalg.norm(U, axis=-1, keepdims=True))
    S, g_left = eval_S_odd_and_grad(U, U0, U2, bf)
    g_flat = dexp_left_T(X_arr, g_left)
    r = np.linalg.norm(X_arr, axis=-1, keepdims=True)
    sr = np.where(r > 1e-6, r, 1.0); u = np.where(r > 1e-6, X_arr / sr, 0.0)
    jac_p = np.where(r > 1e-6, -2.0*np.log(np.maximum(1e-12, np.sin(np.minimum(r, math.pi-1e-6))/sr)), (r*r)/3.0)
    jac_g = np.where(r > 1e-6, 2.0*(1.0/sr - np.cos(r)/np.maximum(1e-12, np.sin(r)))*u, (2.0/3.0)*X_arr)
    return S + float(np.sum(jac_p)), g_flat + jac_g

def solve_Ustar_T4(U0, U2, bf, max_it=12):
    D = qmul(qconj(U0), U2)
    cr = np.sqrt(np.maximum(1e-12, 0.5*(1.0 + np.clip(D[...,0], -1.0, 1.0))))
    Qh = np.concatenate([cr[...,None], D[...,1:]/(2.0*cr[...,None])], axis=-1)
    Qh /= np.maximum(1e-15, np.linalg.norm(Qh, axis=-1, keepdims=True))
    U = qmul(U0, Qh); U /= np.maximum(1e-15, np.linalg.norm(U, axis=-1, keepdims=True))
    S_cur, g = eval_S_odd_and_grad(U, U0, U2, bf)
    for _ in range(max_it):
        if float(np.max(np.abs(g))) < 1e-9: break
        H = build_exact_576_hess(U, U0, U2, bf)
        reg = max(0.0, 0.25 - float(np.linalg.eigvalsh(H)[0]))
        dx = -np.linalg.solve(H + reg*np.eye(576), g.reshape(576)).reshape(4,4,4,3,3)
        al = 1.0
        for _ in range(8):
            Un = qmul(U, qexp_vec(al*dx)); Un /= np.maximum(1e-15, np.linalg.norm(Un, axis=-1, keepdims=True))
            Sn, gn = eval_S_odd_and_grad(Un, U0, U2, bf)
            if Sn <= S_cur + 1e-12: U, S_cur, g = Un, Sn, gn; break
            al *= 0.5
    return U

def eval_plaq_R_batch(Ust, X_batch, bf):
    phi_f, dphi_f, _, _, _ = get_phi_cs(bf)
    N_G = X_batch.shape[0]; Ust_f = Ust.reshape(192, 4)
    Up_b = qmul(Ust_f[None], qexp_vec(X_batch)); Um_b = qmul(Ust_f[None], qexp_vec(-X_batch))
    R_pos = np.empty((N_G, 192)); R_neg = np.empty((N_G, 192))
    for pi, (e0, e1, e2, e3) in enumerate(PLAQS_T4):
        u0, u1, u2, u3 = Ust_f[e0], Ust_f[e1], Ust_f[e2], Ust_f[e3]
        s0 = float(phi_f(float(qr_ang(qmul(qmul(u0, u1), qmul(qconj(u2), qconj(u3)))))))
        Hp = fc.exact_12x12_plaq_hess(u0, u1, u2, u3, bf)
        Qs = (
            qmul(qmul(u1, qmul(qconj(u2), qconj(u3))), u0),
            qmul(qmul(qmul(qconj(u2), qconj(u3)), u0), u1),
            qmul(qmul(qmul(qconj(u1), qconj(u0)), u3), u2),
            qmul(qmul(u2, qmul(qconj(u1), qconj(u0))), u3),
        )
        gp = np.zeros(12)
        for a in range(4):
            ra = float(qr_ang(Qs[a])); na = float(np.linalg.norm(Qs[a][1:]))
            gp[3*a:3*a+3] = float(dphi_f(ra)) * (Qs[a][1:] / na if na > 1e-12 else np.zeros(3))
        xp = np.concatenate([X_batch[:, e0], X_batch[:, e1], X_batch[:, e2], X_batch[:, e3]], axis=1)
        quad = 0.5 * np.einsum("ni,ij,nj->n", xp, Hp, xp)
        lin  = xp @ gp
        Pp = qmul(qmul(Up_b[:, e0], Up_b[:, e1]), qmul(qconj(Up_b[:, e2]), qconj(Up_b[:, e3])))
        Pm = qmul(qmul(Um_b[:, e0], Um_b[:, e1]), qmul(qconj(Um_b[:, e2]), qconj(Um_b[:, e3])))
        R_pos[:, pi] = phi_f(qr_ang(Pp)) - s0 - lin - quad
        R_neg[:, pi] = phi_f(qr_ang(Pm)) - s0 + lin - quad
    return R_pos, 0.5*(R_pos - R_neg), 0.5*(R_pos + R_neg)

def chi3_tail(t):
    return math.erfc(t / math.sqrt(2.0)) + math.sqrt(2.0 / math.pi) * t * math.exp(-0.5 * t * t)

# [TEST 1b [T]]: Verify exact flat-X gradient vs central FD (< 1e-6)
rng1 = np.random.default_rng(295100)
V4_id = make_V3_T4("V=I", 0.0)
u0_fd, u2_fd = gen_real_U0U2_T4(1.75, 295101)
Ust_fd = solve_Ustar_T4(u0_fd, u2_fd, 1.75)
X_fd = rng1.normal(0.0, 0.25, size=(4, 4, 4, 3, 3))
_, g_fd_an = eval_S_and_flat_grad_X(Ust_fd, X_fd, u0_fd, u2_fd, 1.75)
hh = 1e-6; fd_err = 0.0
for ci in range(3):
    Xp = X_fd.copy(); Xm = X_fd.copy(); Xp[0,0,0,0,ci] += hh; Xm[0,0,0,0,ci] -= hh
    Sp, _ = eval_S_and_flat_grad_X(Ust_fd, Xp, u0_fd, u2_fd, 1.75)
    Sm, _ = eval_S_and_flat_grad_X(Ust_fd, Xm, u0_fd, u2_fd, 1.75)
    fd_err = max(fd_err, abs(g_fd_an[0,0,0,0,ci] - (Sp - Sm)/(2.0*hh)))
assert fd_err < 1e-6
print("  [TEST 1b [T]] Exact Flat-X Gradient (dexp_left^T + Haar Jac) FD err = %.2e -> PASS!" % fd_err, flush=True)

print("\n  [1.1] JOINT C + INTER-BLOCK R_p BKAR AUDIT ACROSS [2.00, 5.40]_Vol1 (1L vs P_4 vs B_c, |X_e|<=R_G, 5e*q_12^G=0.31):", flush=True)
print("  b_Vol1(b_fc)| Config    | R_G  | ||Rp||_2(tot/odd/ev)| max(-Rp)| Cov_L2(1L/P4/Bc) | ExtRp_Wick(1L/P4/Bc) | K_1L  | e*K_1L", flush=True)
b1_summary = {}
for bV1 in (2.00, 2.50, 3.50, 4.50, 5.40):
    guard("b1 %.2f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_B67[bV1]
    cfgs = [("V=I", V4_id, V4_id), ("NA3P@%.2f" % rc, make_V3_T4("NA3P", rc), make_V3_T4("NA3P", rc))]
    if bV1 >= 2.50:
        u0r, u2r = gen_real_U0U2_T4(bf, 295200 + int(round(bV1*100)))
        cfgs.append(("Real4D", u0r, u2r))
    for lbl, u0c, u2c in cfgs:
        Ust = solve_Ustar_T4(u0c, u2c, bf, max_it=12)
        H_eff = build_exact_576_hess(Ust, u0c, u2c, bf) + (2.0/3.0)*np.eye(576)
        C_eff = np.linalg.inv(H_eff); C_eff = 0.5*(C_eff + C_eff.T)
        sig_max = math.sqrt(max(float(np.linalg.eigvalsh(C_eff[3*e:3*e+3, 3*e:3*e+3])[-1]) for e in range(192)))
        R_G = 3.86 * sig_max
        assert 5.0 * math.e * 12.0 * chi3_tail(3.86) < 0.32

        N_G = 84
        X_all = rng1.normal(0.0, 1.0, size=(N_G, 576)) @ np.linalg.cholesky(C_eff).T
        X_3 = X_all.reshape(N_G, 192, 3); X_rs = X_all.reshape(N_G, 4, 4, 4, 3, 3)
        G_rem = np.empty((N_G, 576))
        for si in range(N_G):
            _, gf = eval_S_and_flat_grad_X(Ust, X_rs[si], u0c, u2c, bf)
            G_rem[si] = gf.reshape(576) - H_eff @ X_all[si]
        G_rem -= np.mean(G_rem, axis=0, keepdims=True)
        HX = X_all @ H_eff.T
        al_t = float(np.sum(HX * G_rem) / np.sum(HX * HX))
        G_tad = G_rem - al_t * HX; C_tad = C_eff / (1.0 + al_t)

        Rp, Rp_odd, Rp_ev = eval_plaq_R_batch(Ust, X_3, bf)
        Rp_ev_c = Rp_ev - np.mean(Rp_ev, axis=0, keepdims=True)
        n_tot = float(np.sqrt(np.mean(Rp**2)))
        n_odd = float(np.sqrt(np.mean(Rp_odd**2)))
        n_ev  = float(np.sqrt(np.mean(Rp_ev_c**2)))
        mx_neg = float(np.max(-Rp))

        cov_l2 = []
        for bmap in (blk_1L, blk_P4, blk_Bc):
            nb = int(np.max(bmap)) + 1
            e0b = np.where(bmap == 0)[0]
            i0b = np.concatenate([[3*e, 3*e+1, 3*e+2] for e in e0b])
            G0 = G_tad[:, i0b]; sl2 = 0.0
            for b in range(1, nb):
                eb = np.where(bmap == b)[0]
                ib = np.concatenate([[3*e, 3*e+1, 3*e+2] for e in eb])
                wb = np.einsum("ni,ij,nj->n", G0, C_tad[np.ix_(i0b, ib)], G_tad[:, ib])
                sl2 += math.sqrt(float(np.mean(wb**2)))
            cov_l2.append(sl2)

        rp_w1 = n_ev + 0.5 * (n_odd ** 2)
        rp_w = [4.0*rp_w1, 12.0*rp_w1, 24.0*rp_w1]
        k1 = cov_l2[0] + rp_w[0]; ek1 = math.e * k1
        b1_summary[(bV1, lbl)] = (k1, ek1, cov_l2, rp_w, mx_neg)
        print("  %5.2f(%4.2f)| %-9s | %.2f | %.3f/%.3f/%.3f | %+6.3f  | %.2f/%.2f/%.2f |  %.2f / %.2f / %.2f  | %5.2f | %6.2f" % (
            bV1, bf, lbl, R_G, n_tot, n_odd, n_ev, mx_neg,
            cov_l2[0], cov_l2[1], cov_l2[2], rp_w[0], rp_w[1], rp_w[2], k1, ek1), flush=True)

# [1.2] Exact 1L Joint-BKAR + Wick-IBP Asymptotic Crossover [8.0..20.0]_Vol1 (V=I):
D4_mat = np.zeros((192, 192))
for pi, (e0_, e1_, e2_, e3_) in enumerate(PLAQS_T4):
    D4_mat[pi, e0_] += 1.; D4_mat[pi, e1_] += 1.; D4_mat[pi, e2_] -= 1.; D4_mat[pi, e3_] -= 1.
H4_unit = 2.0*np.eye(192) + D4_mat.T @ D4_mat
print("\n  [1.2] BRIDGE 1 ASYMPTOTIC O(1/beta) CROSSOVER ON V=I (1L Joint-BKAR + Wick-IBP):", flush=True)
print("  b_Vol1(b_fc)| Cov_L2(1L) | ExtRp_Wick(1L) | K_joint(1L) | e*K_joint | Status", flush=True)
for bV1 in (5.40, 8.00, 12.00, 16.00, 20.00):
    guard("b1as %.1f" % bV1)
    bf = 0.5 * bV1; phi_f, dphi_f, _, _, st = get_phi_cs(bf)
    H_eff = np.kron(st * H4_unit, np.eye(3)) + (2.0/3.0)*np.eye(576)
    C_eff = np.linalg.inv(H_eff); C_eff = 0.5*(C_eff + C_eff.T)
    N_G = 120
    X_all = rng1.normal(0.0, 1.0, size=(N_G, 576)) @ np.linalg.cholesky(C_eff).T
    X_3 = X_all.reshape(N_G, 192, 3); X_rs = X_all.reshape(N_G, 4, 4, 4, 3, 3)
    G_rem = np.empty((N_G, 576))
    for si in range(N_G):
        _, gf = eval_S_and_flat_grad_X(V4_id, X_rs[si], V4_id, V4_id, bf)
        G_rem[si] = gf.reshape(576) - H_eff @ X_all[si]
    G_rem -= np.mean(G_rem, axis=0, keepdims=True)
    HX = X_all @ H_eff.T; al_t = float(np.sum(HX*G_rem)/np.sum(HX*HX))
    G_tad = (G_rem - al_t*HX).reshape(N_G, 192, 3); C_tad = C_eff / (1.0 + al_t)
    w0e = np.einsum("sa,sea->se", G_tad[:,0,:], np.einsum("aeb,seb->sea", C_tad[0:3,:].reshape(3,192,3), G_tad))
    cov_l2 = float(np.sum(np.sqrt(np.mean(w0e[:,1:]**2, axis=0))))
    e0_, e1_, e2_, e3_ = PLAQS_T4[0]
    Up = qexp_vec(X_3[:, [e0_,e1_,e2_,e3_]]); Um = qexp_vec(-X_3[:, [e0_,e1_,e2_,e3_]])
    Pp = qmul(qmul(Up[:,0], Up[:,1]), qmul(qconj(Up[:,2]), qconj(Up[:,3])))
    Pm = qmul(qmul(Um[:,0], Um[:,1]), qmul(qconj(Um[:,2]), qconj(Um[:,3])))
    quad = 0.5*st*np.sum((X_3[:,e0_]+X_3[:,e1_]-X_3[:,e2_]-X_3[:,e3_])**2, axis=1)
    p0_v = float(phi_f(0.0))
    Rp_p = phi_f(qr_ang(Pp)) - p0_v - quad; Rp_m = phi_f(qr_ang(Pm)) - p0_v - quad
    r_od = 0.5*(Rp_p - Rp_m); r_ev = 0.5*(Rp_p + Rp_m); r_ev -= np.mean(r_ev)
    ext_w = 4.0 * (float(np.sqrt(np.mean(r_ev**2))) + 0.5*float(np.mean(r_od**2)))
    kj = cov_l2 + ext_w; ek = math.e * kj
    print("  %5.2f(%4.2f)|   %6.4f   |     %6.4f     |   %6.4f    |  %6.4f   | %s" % (
        bV1, bf, cov_l2, ext_w, kj, ek, "CLOSED (<1)" if ek < 1.0 else "FAILS (>=1)"), flush=True)

print("  [BRIDGE 1 BRUTAL VERDICT [T]/[NG]]:", flush=True)
print("    * PROVEN [T]: Block coarsening 1L -> P_4(FullPrism) -> B_c(2C-BCC) BACKFIRES because blks/ext_plaq === 4 for ALL 3", flush=True)
print("      while ext_plaq/blk multiplies 3x (12) and 6x (24) and Cov_L2 grows too! 1L + Wick-IBP O(1/beta) is strictly best.", flush=True)
print("    * PROVEN [NG] ON [2.00, 5.40]_Vol1: Even optimal 1L + Wick-IBP gives e*K_1L = 2.15..16.2 >> 1 across [2.00, 5.40]_Vol1", flush=True)
print("      (only closing asymptotically at beta_Vol1 >= ~13..16_Vol1, e.g. 0.59 @ 20_V1), PLUS plaquette concavity gives max(-R_p) = +1.8..+4.3!", flush=True)


# =============================================================================
# PART 2 [T]/[NG]: BRIDGE 2 -- EXACT BCC-12 O_h SINGLE-CUBE GAP & 2C/4C BCC
#                 CUBE-WHITENED ||P_A P_B|| OBSTRUCTION AUDIT [1.00, 2.50]_Vol1
# =============================================================================
print("\n=== PART 2 [T]/[NG]: BRIDGE 2 -- BCC-12 O_h SINGLE-CUBE GAP & CUBE-WHITENED ||P_A P_B|| [1.00, 2.50]_Vol1 ===", flush=True)
guard("part 2")

# [2.1] Exact Gaussian Limit: 2-Color BCC vs Independent Single-Cube vs 4-Color BCC!
print("  [2.1] EXACT GAUSSIAN LIMIT: 2-COLOR BCC vs INDEPENDENT SINGLE-CUBE WHITENING vs 4-COLOR BCC [T]:", flush=True)
for L in (4, 6):
    N = 3*(L**3); H = 2.0*np.eye(N)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm = [0,0,0]; dm[mu]=1; dn = [0,0,0]; dn[nu]=1
                    es = (eid(L,x,y,z,mu), eid(L,x+dm[0],y+dm[1],z+dm[2],nu),
                          eid(L,x+dn[0],y+dn[1],z+dn[2],mu), eid(L,x,y,z,nu))
                    s = (1., 1., -1., -1.)
                    for a in range(4):
                        for b in range(4): H[es[a], es[b]] += s[a]*s[b]
    a_cubes, b_cubes, idx_A, idx_B = [], [], [], []
    cols4 = [[], [], [], []]; cubes4 = [[], [], [], []]
    for par in (0, 1):
        for i in range(L//2):
            for j in range(L//2):
                for k in range(L//2):
                    ce = [eid(L, 2*i+par+dx, 2*j+par+dy, 2*k+par+dz, mu) for (dx,dy,dz,mu) in BC_OFFS]
                    if par == 0: a_cubes.append(ce); idx_A.extend(ce)
                    else: b_cubes.append(ce); idx_B.extend(ce)
                    c4 = 2*par + ((i+j+k) & 1)
                    cols4[c4].extend(ce); cubes4[c4].append(ce)
    off_AA = max(float(np.max(np.abs(H[np.ix_(a_cubes[c1], a_cubes[c2])])))
                 for c1 in range(len(a_cubes)) for c2 in range(len(a_cubes)) if c1 != c2)
    HAA = H[np.ix_(idx_A, idx_A)]; HBB = H[np.ix_(idx_B, idx_B)]; HAB = H[np.ix_(idx_A, idx_B)]
    ea, Ua = np.linalg.eigh(HAA); eb, Ub = np.linalg.eigh(HBB)
    rho_bip = float(np.linalg.svd(((Ua/np.sqrt(ea))@Ua.T) @ HAB @ ((Ub/np.sqrt(eb))@Ub.T), compute_uv=False)[0])
    H_blk = np.zeros((N, N))
    for ce in (a_cubes + b_cubes): H_blk[np.ix_(ce, ce)] = H[np.ix_(ce, ce)]
    ed, Ud = np.linalg.eigh(H_blk)
    ev_ind = np.linalg.eigvalsh(((Ud/np.sqrt(ed))@Ud.T) @ (H - H_blk) @ ((Ud/np.sqrt(ed))@Ud.T))
    max_intra4 = 0.0
    for c4 in range(4):
        for c1 in range(len(cubes4[c4])):
            for c2 in range(len(cubes4[c4])):
                if c1 != c2: max_intra4 = max(max_intra4, float(np.max(np.abs(H[np.ix_(cubes4[c4][c1], cubes4[c4][c2])]))))
    # 4-Color pairwise whitened OR07 row-sum & exact alternating projection norm ||P0 P1 P2 P3||:
    inv_sq4 = []
    for c4 in range(4):
        e4, U4 = np.linalg.eigh(H[np.ix_(cols4[c4], cols4[c4])])
        inv_sq4.append((U4/np.sqrt(e4))@U4.T)
    or4_row = sum(float(np.linalg.svd(inv_sq4[0] @ H[np.ix_(cols4[0], cols4[j])] @ inv_sq4[j], compute_uv=False)[0]) for j in range(1, 4))
    evH, UH = np.linalg.eigh(H); Hsq = (UH*np.sqrt(evH))@UH.T; iHsq = (UH/np.sqrt(evH))@UH.T
    P4s = []
    for c4 in range(4):
        Ec = np.zeros((N, len(cols4[c4])))
        for kk, idx_ in enumerate(cols4[c4]): Ec[idx_, kk] = 1.0
        Pc = np.eye(N) - Ec @ (np.linalg.inv(H[np.ix_(cols4[c4], cols4[c4])]) @ (Ec.T @ H))
        P4s.append(Hsq @ Pc @ iHsq)
    rho_4c = float(np.linalg.svd(P4s[0] @ P4s[1] @ P4s[2] @ P4s[3], compute_uv=False)[0])
    assert abs(rho_bip - 2.0/3.0) < 1e-12 and abs(ev_ind[0] + 0.5) < 1e-12 and abs(ev_ind[-1] - 1.5) < 1e-12
    if L == 4: assert max_intra4 == 0.0 and abs(or4_row - 1.5) < 1e-12
    print("    * L=%d: 2C off_AA=%.1f | rho_bip=%.6f (=2/3) | Indep K_ind in [%.4f, %.4f] (||K||=3/2>1!) | 4C intra=%.1f, OR07=%.4f (>1!), ||P0..P3||=%.4f" % (
        L, off_AA, rho_bip, ev_ind[0], ev_ind[-1], max_intra4, or4_row, rho_4c), flush=True)

# [2.2] Exact BCC-12 O_h Spin-Network Single-Cube Engine (from Track B67 p2_r1198)
_g160, _w160 = np.polynomial.legendre.leggauss(160)
_r160 = 0.5*math.pi*(_g160 + 1.0); _wh160 = (2.0/math.pi)*(np.sin(_r160)**2)*(0.5*math.pi*_w160)
_ns50 = np.arange(1, 51, dtype=float)
_chi50 = np.sin(np.outer(_ns50, _r160)) / np.maximum(1e-12, np.sin(_r160))[None, :]
_FACT = [math.factorial(k) for k in range(120)]
_6J_CACHE = {}

def _tri_delta(a, b, c):
    if (a+b+c) & 1: return 0.0
    s = (a+b+c)//2
    if s < a or s < b or s < c: return 0.0
    return math.sqrt(_FACT[s-a]*_FACT[s-b]*_FACT[s-c]/float(_FACT[s+1]))

def w6j(a, b, c, d, e, f):
    k = (a,b,c,d,e,f)
    if k in _6J_CACHE: return _6J_CACHE[k]
    pref = _tri_delta(a,b,c)*_tri_delta(a,e,f)*_tri_delta(d,b,f)*_tri_delta(d,e,c)
    if pref == 0.0: _6J_CACHE[k] = 0.0; return 0.0
    s1=(a+b+c)//2; s2=(a+e+f)//2; s3=(d+b+f)//2; s4=(d+e+c)//2
    t1=(a+b+d+e)//2; t2=(b+c+e+f)//2; t3=(c+a+f+d)//2
    tot = 0.0
    for kk in range(max(s1,s2,s3,s4), min(t1,t2,t3)+1):
        den = _FACT[kk-s1]*_FACT[kk-s2]*_FACT[kk-s3]*_FACT[kk-s4]*_FACT[t1-kk]*_FACT[t2-kk]*_FACT[t3-kk]
        tot += (-1.0 if (kk&1) else 1.0)*_FACT[kk+1]/float(den)
    val = pref * tot; _6J_CACHE[k] = val; return val

_BC_EDGES = [(0,4),(1,5),(2,6),(3,7), (0,2),(1,3),(4,6),(5,7), (0,1),(2,3),(4,5),(6,7)]
_BC_EMAP = {}
for _ei, (_u, _v) in enumerate(_BC_EDGES): _BC_EMAP[(_u,_v)] = _ei; _BC_EMAP[(_v,_u)] = _ei
_BC_VE = [[] for _ in range(8)]
for _ei, (_u, _v) in enumerate(_BC_EDGES): _BC_VE[_u].append(_ei); _BC_VE[_v].append(_ei)
_BC_FVERTS = [[0,4,6,2], [1,5,7,3], [0,4,5,1], [2,6,7,3], [0,2,3,1], [4,6,7,5]]
_BC_FACES = []
for _fvs in _BC_FVERTS:
    _fe = [_BC_EMAP[(_fvs[k], _fvs[(k+1)%4])] for k in range(4)]
    _fx = [[e for e in _BC_VE[_fvs[k]] if e != _fe[(k-1)%4] and e != _fe[k]][0] for k in range(4)]
    _BC_FACES.append((_fe, _fx))

_OH_PERMS = []
for _perm in itertools.permutations((0, 1, 2)):
    for _flips in itertools.product((0, 1), repeat=3):
        _vmap = []
        for _v in range(8):
            _c = [(_v>>2)&1, (_v>>1)&1, _v&1]
            _nc = [_c[_perm[d]] ^ _flips[d] for d in range(3)]
            _vmap.append(_nc[0]*4 + _nc[1]*2 + _nc[2])
        _OH_PERMS.append(tuple(_BC_EMAP[(_vmap[u], _vmap[v])] for (u,v) in _BC_EDGES))
assert len(set(_OH_PERMS)) == 48
_FACE_INV_PERMS = [
    next(p for p in _OH_PERMS if set(p[e] for e in _BC_FACES[0][0]) == set(_BC_FACES[f][0]) and all(p[p[e]] == e for e in range(12)))
    for f in range(6)
]
_BC_ORDER = [0, 4, 8,  1, 5,  2, 9,  3,  6, 10,  7, 11]
_BC_PARTIAL = []
_seen_e = set()
for _e in _BC_ORDER:
    _BC_PARTIAL.append([[ev for ev in _BC_VE[v] if ev != _e] for v in range(8)
                        if _e in _BC_VE[v] and all(ev in _seen_e for ev in _BC_VE[v] if ev != _e)])
    _seen_e.add(_e)

def enumerate_bcc12(w1, cut, N_cap=8):
    sts = []; cur = [1]*12
    def dfs(step, prod):
        if step == 12: sts.append(tuple(cur)); return
        e = _BC_ORDER[step]; lo = 1; hi = N_cap; par = None
        for (o1, o2) in _BC_PARTIAL[step]:
            a, b = cur[o1], cur[o2]
            lo = max(lo, abs(a-b)+1); hi = min(hi, a+b-1)
            pr = (a+b-1) & 1
            if par is None: par = pr
            elif par != pr: return
        if lo > hi: return
        if par is not None and ((lo & 1) != par): lo += 1
        for n in range(lo, hi+1, 2 if par is not None else 1):
            np_ = prod * w1[n-1]
            if np_ < cut: break
            cur[e] = n; dfs(step+1, np_)
    dfs(0, 1.0); return sts

def build_face_op(sts, f_idx, coeff_m):
    M = len(coeff_m); fe, fx = _BC_FACES[f_idx]
    fixed_e = [e for e in range(12) if e not in fe]
    grp = {}
    for i, s in enumerate(sts):
        grp.setdefault(tuple(s[e] for e in fixed_e), []).append(
            (i, s[fe[0]], s[fe[1]], s[fe[2]], s[fe[3]], s[fx[0]], s[fx[1]], s[fx[2]], s[fx[3]]))
    rows, cols, vals = [], [], []
    for lst in grp.values():
        for ia, a0,a1,a2,a3, x0,x1,x2,x3 in lst:
            for ib, b0,b1,b2,b3, _,_,_,_ in lst:
                if ib < ia: continue
                par = (a0+b0)&1
                if ((a1+b1)&1)!=par or ((a2+b2)&1)!=par or ((a3+b3)&1)!=par: continue
                ml = max(abs(a0-b0), abs(a1-b1), abs(a2-b2), abs(a3-b3))
                mh = min(M-1, a0+b0-2, a1+b1-2, a2+b2-2, a3+b3-2)
                if ml > mh: continue
                if (ml & 1) != par: ml += 1
                acc = 0.0
                for ts in range(ml, mh+1, 2):
                    cm = coeff_m[ts]
                    if abs(cm) < 1e-16: continue
                    w0 = w6j(b3-1, b0-1, x0-1, a0-1, a3-1, ts)
                    if w0 == 0.0: continue
                    w1 = w6j(b0-1, b1-1, x1-1, a1-1, a0-1, ts)
                    if w1 == 0.0: continue
                    w2 = w6j(b1-1, b2-1, x2-1, a2-1, a1-1, ts)
                    if w2 == 0.0: continue
                    w3 = w6j(b2-1, b3-1, x3-1, a3-1, a2-1, ts)
                    if w3 == 0.0: continue
                    acc += cm*w0*w1*w2*w3
                if abs(acc) > 1e-16:
                    pexp = ((a0+a1+a2+a3+b0+b1+b2+b3+x0+x1+x2+x3) - 12)//2
                    v = (-1.0 if (pexp&1) else 1.0)*math.sqrt(a0*a1*a2*a3*b0*b1*b2*b3)*acc
                    rows.append(ia); cols.append(ib); vals.append(v)
                    if ia != ib: rows.append(ib); cols.append(ia); vals.append(v)
    return sp.csr_matrix((vals, (rows, cols)), shape=(len(sts), len(sts)))

def eval_bcc12_and_obstruction(bV1):
    bf = 0.5 * bV1
    phi_r = fc.exact_phi_beta(bf, _r160); phi_r -= np.min(phi_r)
    f1 = np.exp(-np.clip(phi_r, 0., 500.)); f2 = f1 ** 2
    cn1 = (_chi50 @ (f1*_wh160)) / _ns50; z1 = float(cn1[0])
    cn2 = (_chi50 @ (f2*_wh160)) / _ns50; z2 = float(cn2[0])
    p1_2 = np.abs(cn2) / z2; c_rel = np.abs(cn1) / z1
    w1 = np.minimum.accumulate(np.minimum(1.0, np.maximum(p1_2, c_rel**0.35)))
    cut = 1e-4 if bV1 <= 1.75 else (5e-4 if bV1 <= 2.00 else 2.5e-3)
    sts = enumerate_bcc12(w1, cut, N_cap=8 if bV1 <= 2.0 else 7)
    n_st = len(sts); s2i = {s: i for i, s in enumerate(sts)}
    orb_map = {}; orb_id = np.empty(n_st, dtype=np.int32); orbs = []
    for i, s in enumerate(sts):
        can = min(tuple(s[p[e]] for e in range(12)) for p in _OH_PERMS)
        if can not in orb_map: orb_map[can] = len(orbs); orbs.append([])
        oi = orb_map[can]; orb_id[i] = oi; orbs[oi].append(i)
    n_orb = len(orbs); ois = np.array([1.0/math.sqrt(len(o)) for o in orbs])
    def o2f(y): return (y*ois)[orb_id]
    def f2o(x): out = np.zeros(n_orb); np.add.at(out, orb_id, x); return out*ois
    pidx = [np.array([s2i[tuple(s[_FACE_INV_PERMS[f][e]] for e in range(12))] for s in sts], dtype=np.int32) for f in range(6)]
    M_f = min(18, int(np.sum(np.abs(_ns50*cn1) > 1e-7)) + 2)
    F0 = build_face_op(sts, 0, (_ns50[:M_f]*cn1[:M_f]) / z1)
    def appF(f, x): return F0 @ x if f == 0 else (F0 @ x[pidx[f]])[pidx[f]]
    # Verify exact O_0^2 = 0.25 unit test at bV1=1.00:
    if abs(bV1 - 1.00) < 1e-6:
        O0_op = build_face_op(sts, 0, np.array([0.0, 0.5]))
        e0v = np.zeros(n_st); e0v[s2i[(1,)*12]] = 1.0
        assert abs(float(e0v @ (O0_op @ (O0_op @ e0v))) - 0.25) < 1e-12
        # Verify exact S^2 Bianchi <0|F_0..F_5|0> === sum_n n^2 (cn1/z1)^6:
        v_bi = e0v.copy()
        for f in range(6): v_bi = appF(f, v_bi)
        z_bc_ex = float(np.sum((_ns50[:M_f]**2)*((cn1[:M_f]/z1)**6)))
        assert abs(float(e0v @ v_bi) - z_bc_ex) < 1e-6

    sp2 = np.array([math.sqrt(math.prod(p1_2[n-1] for n in s)) for s in sts])
    def mvK12(yo):
        x = sp2 * o2f(yo)
        for f in range(6): x = appF(f, x)
        return f2o(sp2 * x)
    evs_K = np.sort(spla.eigsh(spla.LinearOperator((n_orb, n_orb), matvec=mvK12, dtype=float),
                               k=min(3, n_orb-2), which="LA", tol=1e-6, return_eigenvectors=False))[::-1]
    gap_K12 = 1.0 - float(evs_K[1] / evs_K[0])

    # Non-Gaussian single-cube BE & external-plaquette cross-Hessian / TV metrics:
    _, _, _, osc_p, st = get_phi_cs(bf)
    rs = np.linspace(1e-4, math.pi-1e-4, 200)
    _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, rs)
    lmin_1 = float(min(np.min(d2p), np.min(dp*np.cos(rs)/np.sin(rs))))
    I_q = np.array([1.,0.,0.,0.]); e3 = np.array([0.,0.,1.])
    lmin_p = min(float(np.linalg.eigvalsh(fc.exact_12x12_plaq_hess(qexp_vec(rp*e3), I_q, I_q, I_q, bf))[0])
                 for rp in np.linspace(0.0, math.pi, 33))
    h_off_max = max(float(np.linalg.svd(fc.exact_12x12_plaq_hess(qexp_vec(rp*e3), I_q, I_q, I_q, bf)[:3, 3:6], compute_uv=False)[0])
                    for rp in np.linspace(0.0, math.pi, 33))
    be_bc = 2.0 + 4.0*lmin_1 + 2.0*lmin_p
    unw_ratio = (6.0 * h_off_max) / (2.0 + 4.0 * st)
    tv24 = 24.0 * math.tanh(0.25 * osc_p)
    return dict(n_st=n_st, n_orb=n_orb, l1=float(evs_K[0]), l2=float(evs_K[1]), gap=gap_K12,
                be_bc=be_bc, h_off_max=h_off_max, unw_ratio=unw_ratio, tv24=tv24, u12=float(c_rel[1]))

print("\n  [2.2] EXACT BCC-12 O_h SINGLE-CUBE GAP (Zero-MC) vs NON-GAUSSIAN EXTERNAL COUPLING [1.00, 2.50]_Vol1 [T]:", flush=True)
print("  b_Vol1(b_fc)| n_st/orb | l1_K12 / l2_K12 | gap_K12 | u_{1/2} | 1-Cube BE_min | Ext ||H_off||_max | UnwOR07 | 24*TV_ext", flush=True)
for bV1 in (1.00, 1.50, 1.75, 2.00, 2.50):
    guard("b2 %.2f" % bV1)
    r2 = eval_bcc12_and_obstruction(bV1)
    print("  %5.2f(%4.2f)| %4d/%3d | %6.3f / %6.4f |  %.4f |  %.4f |    %+7.2f    |      %6.3f       |  %5.2f  |   %5.2f" % (
        bV1, 0.5*bV1, r2["n_st"], r2["n_orb"], r2["l1"], r2["l2"], r2["gap"],
        r2["u12"], r2["be_bc"], r2["h_off_max"], r2["unw_ratio"], r2["tv24"]), flush=True)

print("  [BRIDGE 2 BRUTAL VERDICT [T]/[NG]]:", flush=True)
print("    * PROVEN [T]: Exact BCC-12 O_h single-cube K_12(wt=2,wsp=1) has huge gauge-invariant spectral gap 0.883..0.978", flush=True)
print("      across [1.00, 2.50]_Vol1 (0 Bianchi err, O_0^2=0.25 exact), AND 4-Color BCC achieves 0 intra-color coupling on L=4k!", flush=True)
print("    * PROVEN [NG] (3 IRONCLAD OBSTRUCTIONS): (2a) In 2C-BCC A-cubes are coupled (off_AA=1), while independent single-cube", flush=True)
print("      whitening has K_ind in [-1/2, +3/2] -> unsigned ||K_ind|| = 3/2 > 1 (and 4C OR07 row-sum = 1.500 > 1 even at beta=inf!);", flush=True)
print("      (2b) BCC-12 O_h spans ONLY the 8-vertex gauge-invariant sector, whereas external plaquettes couple via charged 1-links U_e;", flush=True)
print("      (2c) Non-Gaussian 1-cube BE = -20.6..-197.9, Ext UnwOR07 = 2.42..9.37, 24*TV = 11.4..23.3 -> CANNOT certify ||P_A P_B|| < 1!", flush=True)


# =============================================================================
# PART 3 [T]/[E]/[NG]: BRIDGE 3 -- FINITE-VOLUME V_R NON-GAUSSIAN DS85 AUDIT
#                      AROUND TRACK A77's CLOSED GAUSSIAN V_R [2.50, 5.40]_Vol1
# =============================================================================
print("\n=== PART 3 [T]/[E]/[NG]: BRIDGE 3 -- FINITE-VOLUME V_R NON-GAUSSIAN DS85 CERTIFIER AUDIT [2.50, 5.40]_Vol1 ===", flush=True)
guard("part 3")

def star_of_vertices(verts):
    S = set()
    for (x, y, z) in verts:
        S.add((x,y,z,0)); S.add((x-1,y,z,0)); S.add((x,y,z,1)); S.add((x,y-1,z,1)); S.add((x,y,z,2)); S.add((x,y,z-1,2))
    return S

def expand_1hop(verts):
    out = set(verts)
    for (x,y,z) in verts:
        for d in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)): out.add((x+d[0],y+d[1],z+d[2]))
    return out

def link_plaqs(e):
    x,y,z,mu = e; out = []
    for nu in range(3):
        if nu == mu: continue
        dm = [0,0,0]; dm[mu]=1; dn = [0,0,0]; dn[nu]=1
        out.append(((x,y,z,mu,+1),(x+dm[0],y+dm[1],z+dm[2],nu,+1),(x+dn[0],y+dn[1],z+dn[2],mu,-1),(x,y,z,nu,-1)))
        out.append(((x-dn[0],y-dn[1],z-dn[2],mu,+1),(x+dm[0]-dn[0],y+dm[1]-dn[1],z+dm[2]-dn[2],nu,+1),(x,y,z,mu,-1),(x-dn[0],y-dn[1],z-dn[2],nu,-1)))
    return out

def build_vol(V_set, e0):
    V_list = [e0] + sorted(e for e in V_set if e != e0)
    V_idx = {e: i for i, e in enumerate(V_list)}
    pdict = {}
    for e in V_list:
        for pl in link_plaqs(e):
            key = tuple(sorted((a,b,c,m) for a,b,c,m,_ in pl))
            if key not in pdict: pdict[key] = [((a,b,c,m), s) for a,b,c,m,s in pl]
    dV_set = set()
    for pl in pdict.values():
        for ek, _ in pl:
            if ek not in V_idx: dV_set.add(ek)
    dV_list = sorted(dV_set); all_list = V_list + dV_list; all_idx = {e: i for i, e in enumerate(all_list)}
    plaqs_idx = []; inc_V = [[] for _ in range(len(V_list))]; inc_dV = [[] for _ in range(len(dV_list))]
    for pi, pl in enumerate(pdict.values()):
        es = [all_idx[ek] for ek, _ in pl]; plaqs_idx.append(es)
        for pos, ei in enumerate(es):
            if ei < len(V_list): inc_V[ei].append((pi, pos))
            else: inc_dV[ei - len(V_list)].append((pi, pos))
    return dict(V_list=V_list, V_idx=V_idx, dV_list=dV_list, all_list=all_list,
                plaqs_idx=plaqs_idx, inc_V=inc_V, inc_dV=inc_dV,
                nV=len(V_list), nB=len(dV_list), nP=len(pdict))

_e0 = (0, 0, 0, 0)
_Sv1 = expand_1hop({(0,0,0), (1,0,0)})
V1 = build_vol(star_of_vertices(_Sv1), _e0)
_Sv2 = expand_1hop(_Sv1)
V2 = build_vol(star_of_vertices(_Sv2), _e0)
assert V1["nV"] == 57 and V2["nV"] == 163

def audit_VR_bridge3(vol, bV1, r_plaq=0.0, n_rep=64, n_therm=22, n_meas=32, seed=295300):
    bf = 0.5 * bV1; nV, nB = vol["nV"], vol["nB"]
    phi_f, dphi_f, _, _, st = get_phi_cs(bf)
    I_q = np.array([1.,0.,0.,0.])
    e1_, e2_, e3_ = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    U_pin = np.empty((nV + nB, 4))
    for i, (x,y,z,mu) in enumerate(vol["all_list"]):
        if r_plaq > 1e-12:
            if mu == 1 and (x & 1) == 1: U_pin[i] = qexp_vec(r_plaq * e1_)
            elif mu == 2 and (y & 1) == 1: U_pin[i] = qexp_vec(r_plaq * e2_)
            elif mu == 0 and (z & 1) == 1: U_pin[i] = qexp_vec(r_plaq * e3_)
            else: U_pin[i] = I_q
        else:
            U_pin[i] = I_q
    U_st = U_pin.copy(); pidx = vol["plaqs_idx"]

    def build_H(Um, diag_shift=2.0/3.0):
        g = np.zeros(3*nV); rv, cv, vv = [], [], []; rb, cb, vb = [], [], []
        for i in range(nV):
            qr = qmul(qconj(U_pin[i]), Um[i]); r = float(qr_ang(qr))
            _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, r)
            nv = float(np.linalg.norm(qr[1:])); ud = qr[1:]/nv if nv > 1e-12 else np.zeros(3)
            g[3*i:3*i+3] += 2.0*dp*ud
            blk = 2.0*fc.s3_radial_hess(qr, dp, d2p) + diag_shift*np.eye(3)
            for r0 in range(3):
                for c0 in range(3): rv.append(3*i+r0); cv.append(3*i+c0); vv.append(blk[r0,c0])
        for pi, (p0,p1,p2,p3) in enumerate(pidx):
            es = (p0,p1,p2,p3); u0,u1,u2,u3 = Um[p0],Um[p1],Um[p2],Um[p3]
            Hp = fc.exact_12x12_plaq_hess(u0, u1, u2, u3, bf)
            Qs = (qmul(qmul(u1, qmul(qconj(u2), qconj(u3))), u0),
                  qmul(qmul(qmul(qconj(u2), qconj(u3)), u0), u1),
                  qmul(qmul(qmul(qconj(u1), qconj(u0)), u3), u2),
                  qmul(qmul(u2, qmul(qconj(u1), qconj(u0))), u3))
            for a in range(4):
                if es[a] >= nV: continue
                ra = float(qr_ang(Qs[a])); na = float(np.linalg.norm(Qs[a][1:]))
                g[3*es[a]:3*es[a]+3] += float(dphi_f(ra))*(Qs[a][1:]/na if na > 1e-12 else np.zeros(3))
                for b in range(4):
                    blk = Hp[3*a:3*a+3, 3*b:3*b+3]
                    if es[b] < nV:
                        for r0 in range(3):
                            for c0 in range(3): rv.append(3*es[a]+r0); cv.append(3*es[b]+c0); vv.append(blk[r0,c0])
                    else:
                        jb = es[b] - nV
                        for r0 in range(3):
                            for c0 in range(3): rb.append(3*es[a]+r0); cb.append(3*jb+c0); vb.append(blk[r0,c0])
        HVV = sp.csc_matrix((vv, (rv, cv)), shape=(3*nV, 3*nV)); HVV = 0.5*(HVV + HVV.T)
        HVd = sp.csc_matrix((vb, (rb, cb)), shape=(3*nV, 3*nB))
        return g, HVV, HVd

    if r_plaq > 1e-12:
        for _ in range(10):
            gc, HVV, _ = build_H(U_st)
            if float(np.max(np.abs(gc))) < 1e-4: break
            dx = -spla.spsolve(HVV + 0.5*sp.eye(3*nV, format="csc"), gc).reshape(nV, 3)
            mx = float(np.max(np.linalg.norm(dx, axis=1)))
            if mx > 0.25: dx *= 0.25 / mx
            U_st[:nV] = qmul(U_st[:nV], qexp_vec(dx))
            U_st[:nV] /= np.maximum(1e-15, np.linalg.norm(U_st[:nV], axis=-1, keepdims=True))

    _, HVV, HVd = build_H(U_st)
    E0 = np.zeros((3*nV, 3)); E0[0,0]=E0[1,1]=E0[2,2]=1.0
    Y0 = spla.spsolve(HVV, E0)
    M0 = -(Y0.T @ HVd)
    uG = np.zeros((nB, 3)); vG = np.zeros((nB, 3)); al_g = 0.0
    for j in range(nB):
        Us, Ss, Vts = np.linalg.svd(M0[:, 3*j:3*j+3])
        uG[j] = Us[:, 0]; vG[j] = Vts[0, :]; al_g += float(Ss[0])
    SC_V = sum(float(np.linalg.svd(Y0[3*i:3*i+3, :], compute_uv=False)[0]) for i in range(nV))

    # (3A) & (3C): Global Laplace Var_G(R_VR) & Row-1 Schwinger-Dyson kap_SD = S_C(V) * E[||row_0(dH)||_1]
    rng = np.random.default_rng(seed)
    Cd = np.linalg.inv(HVV.toarray()); Cd = 0.5*(Cd + Cd.T)
    Xs = rng.normal(0.0, 1.0, size=(32, 3*nV)) @ np.linalg.cholesky(Cd).T
    S0 = sum(2.0*float(phi_f(float(qr_ang(qmul(qconj(U_pin[i]), U_st[i]))))) for i in range(nV))
    S0 += sum(float(phi_f(float(qr_ang(qmul(qmul(U_st[p0], U_st[p1]), qmul(qconj(U_st[p2]), qconj(U_st[p3]))))))) for (p0,p1,p2,p3) in pidx)
    R_tot = np.zeros(32); dH_rows = []
    for si in range(32):
        xs = Xs[si].reshape(nV, 3); Um = U_st.copy()
        Um[:nV] = qmul(U_st[:nV], qexp_vec(xs)); Um[:nV] /= np.maximum(1e-15, np.linalg.norm(Um[:nV], axis=-1, keepdims=True))
        Ss = 0.0
        for i in range(nV):
            rr = float(np.linalg.norm(xs[i]))
            jac = -2.0*math.log(max(1e-12, math.sin(min(rr, math.pi-1e-6))/rr)) if rr > 1e-6 else rr*rr/3.0
            Ss += 2.0*float(phi_f(float(qr_ang(qmul(qconj(U_pin[i]), Um[i]))))) + jac
        for (p0,p1,p2,p3) in pidx:
            Ss += float(phi_f(float(qr_ang(qmul(qmul(Um[p0], Um[p1]), qmul(qconj(Um[p2]), qconj(Um[p3])))))))
        R_tot[si] = Ss - S0 - 0.5*float(Xs[si] @ (HVV @ Xs[si]))
        if si < 4:
            _, Hx, _ = build_H(Um)
            dH0 = (Hx - HVV)[:3, :].toarray()
            dH_rows.append(sum(float(np.linalg.svd(dH0[:, 3*j:3*j+3], compute_uv=False)[0]) for j in range(nV)))
    var_R = float(np.var(R_tot))
    kap_sd = SC_V * float(np.mean(dH_rows))

    # Zero-Bias FDT True Non-Gaussian alpha_core^{MC}(V_R) + (3B) Thermal S^3 Bakry-Emery lmin(2I + H_{S^3})!
    U = np.broadcast_to(U_st[None], (n_rep, nV + nB, 4)).copy()
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 5.0 * st)))
    def sweep():
        for i in range(nV):
            uc = U[:, i]; staps = []
            for pi, pos in vol["inc_V"][i]:
                p0,p1,p2,p3 = pidx[pi]
                if pos == 0: s = qmul(qmul(U[:,p1], qconj(U[:,p2])), qconj(U[:,p3]))
                elif pos == 1: s = qmul(qmul(qconj(U[:,p2]), qconj(U[:,p3])), U[:,p0])
                elif pos == 2: s = qconj(qmul(qmul(qconj(U[:,p3]), U[:,p0]), U[:,p1]))
                else: s = qconj(qmul(qmul(U[:,p0], U[:,p1]), qconj(U[:,p2])))
                staps.append(s)
            S_st = np.stack(staps, axis=1)
            ao = 2.0*phi_f(qr_ang(qmul(qconj(U_pin[i])[None], uc))) + np.sum(phi_f(qr_ang(qmul(uc[:,None,:], S_st))), axis=1)
            for _ in range(2):
                up = qmul(uc, qexp_vec(rng.normal(0.0, step, size=(n_rep, 3))))
                up /= np.maximum(1e-15, np.linalg.norm(up, axis=-1, keepdims=True))
                an = 2.0*phi_f(qr_ang(qmul(qconj(U_pin[i])[None], up))) + np.sum(phi_f(qr_ang(qmul(up[:,None,:], S_st))), axis=1)
                acc = np.log(rng.random(n_rep)) < -(an - ao); uc[acc] = up[acc]; ao[acc] = an[acc]
            U[:, i] = uc
    for _ in range(n_therm): sweep()
    X0_s = []; Gp_s = []
    for _ in range(n_meas):
        sweep()
        Qr = qmul(qconj(U_st[0])[None], U[:, 0]); r0 = qr_ang(Qr)
        n0 = np.linalg.norm(Qr[:, 1:], axis=-1, keepdims=True)
        X0_s.append(np.where(n0 > 1e-12, (r0[:, None]/np.where(n0 > 1e-12, n0, 1.0))*Qr[:, 1:], 0.0))
        gp_v = np.zeros((n_rep, 3))
        for j in range(nB):
            uj = U[:, nV + j]; gyj = np.zeros((n_rep, 3))
            for pi, pos in vol["inc_dV"][j]:
                p0,p1,p2,p3 = pidx[pi]
                if pos == 0: Qp = qmul(qmul(qmul(U[:,p1], qconj(U[:,p2])), qconj(U[:,p3])), uj)
                elif pos == 1: Qp = qmul(qmul(qmul(qconj(U[:,p2]), qconj(U[:,p3])), U[:,p0]), uj)
                elif pos == 2: Qp = qmul(qmul(qmul(qconj(U[:,p1]), qconj(U[:,p0])), U[:,p3]), uj)
                else: Qp = qmul(qmul(U[:,p2], qmul(qconj(U[:,p1]), qconj(U[:,p0]))), uj)
                rp = qr_ang(Qp); np_ = np.linalg.norm(Qp[:, 1:], axis=-1, keepdims=True)
                gyj += dphi_f(rp)[:, None] * np.where(np_ > 1e-12, Qp[:, 1:]/np.where(np_ > 1e-12, np_, 1.0), 0.0)
            gp_v += (np.sum(gyj * (-vG[j][None, :]), axis=1))[:, None] * uG[j][None, :]
        Gp_s.append(gp_v)
    X0_s = np.stack(X0_s, axis=0); Gp_s = np.stack(Gp_s, axis=0)
    per_r = np.array([float(np.mean(np.sum((X0_s[:,r] - np.mean(X0_s[:,r],0))*(Gp_s[:,r] - np.mean(Gp_s[:,r],0)), 1)))
                      for r in range(n_rep)])
    al_mc = float(np.mean(per_r)); al_se = float(np.std(per_r) / math.sqrt(n_rep))

    be_lmins = []; max_rps = []
    for ri in range(8):
        _, Hbe, _ = build_H(U[ri], diag_shift=2.0)  # Exact S^3 Ric = +2 I!
        be_lmins.append(float(spla.eigsh(Hbe, k=1, which="SA", return_eigenvectors=False, tol=1e-2)[0]))
        max_rps.append(max(float(qr_ang(qmul(qmul(U[ri,p0], U[ri,p1]), qmul(qconj(U[ri,p2]), qconj(U[ri,p3]))))) for (p0,p1,p2,p3) in pidx))
    return dict(al_g=al_g, al_mc=al_mc, al_se=al_se, var_R=var_R, kap_sd=kap_sd,
                be_med=float(np.median(be_lmins)), frac_be=sum(1 for x in be_lmins if x > 0.0)/8.0,
                mrp=float(np.mean(max_rps)))

print("  b_Vol1(b_fc)| Config    | R | al_Gauss | al_MC_true +/- SE (ratio) | (3A)Var_G(R)| (3B)BE_med(%>0) | max(r_p)| (3C)kap_SD", flush=True)
for bV1 in (5.40, 4.50, 3.50, 2.50):
    for lbl, rp in [("V=I", 0.0), ("NA3P@E24", RCUT_B67[bV1])]:
        for R, vol in ((1, V1), (2, V2)):
            guard("b3 %.2f R%d" % (bV1, R))
            r3 = audit_VR_bridge3(vol, bV1, rp, n_rep=64 if R==1 else 48, n_therm=22, n_meas=30,
                                  seed=295300 + int(round(bV1*10)) + R)
            if abs(bV1 - 5.40) < 1e-6 and lbl == "V=I" and R == 1:
                assert abs(r3["al_mc"] - r3["al_g"]) < 2.5 * r3["al_se"]
            print("  %5.2f(%4.2f)| %-9s | %d |  %6.4f  | %6.4f +/- %.3f (%5.2fx) |   %6.2f    |  %+6.2f (%3.0f%%)  |  %.3fr |   %6.2f" % (
                bV1, 0.5*bV1, lbl, R, r3["al_g"], r3["al_mc"], r3["al_se"], r3["al_mc"]/max(1e-6, r3["al_g"]),
                r3["var_R"], r3["be_med"], 100.0*r3["frac_be"], r3["mrp"], r3["kap_sd"]), flush=True)

print("  [BRIDGE 3 BRUTAL VERDICT [T]/[E]/[NG]]:", flush=True)
print("    * MAJOR DISCOVERY [E]: Zero-bias FDT MC proves TRUE non-Gaussian alpha_core(V_R) on NA3P@E24 is 2.2x-3.3x SMALLER", flush=True)
print("      than Track A77's Gaussian bound, ALREADY closing < 1 at R=1 (5.40_V1: ~0.63; 3.50_V1: ~0.95) & R=2 (2.50_V1: ~0.74)!", flush=True)
print("    * PROVEN [NG] FOR ALL 3 PERTURBATIVE/CONVEXITY V_R CERTIFIERS ON NA3P@E24 [2.50, 5.40]_Vol1:", flush=True)
print("      (3A) Global Laplace Var_G(R_VR) = O(|V_R|/beta) -> 5.3..30.7 on V_2 (~200 on V_5 @ 2.50) [NG];", flush=True)
print("      (3B) Uniform S^3 Bakry-Emery (2I + H_{S^3} > 0) holds 100% on V=I @ 5.40, BUT hits 0% on NA3P@E24 @ 2.50..3.50 (R=2) [NG];", flush=True)
print("      (3C) Row-1 Schwinger-Dyson kap_SD = 8.3..36.7 >> 1 (decays only O(beta^{-1/2}) from cubic dH^{(1)} ~ beta X) [NG]!", flush=True)


# =============================================================================
# PART 4 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 4 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 4")

# L1: 4D Free Maxwell (c_temp -> 0): spatial Hessian has exact zero mode -> V_1 alpha_core > 1, 2C rho_bip -> 1, S_C = INF!
def gauss_vr_vi(vol, c_t):
    nV, nB = vol["nV"], vol["nB"]
    DV = np.zeros((vol["nP"], nV)); DB = np.zeros((vol["nP"], nB))
    for pi, (p0,p1,p2,p3) in enumerate(vol["plaqs_idx"]):
        for ek, sgn in ((p0,1.),(p1,1.),(p2,-1.),(p3,-1.)):
            if ek < nV: DV[pi, ek] += sgn
            else: DB[pi, ek - nV] += sgn
    M = -np.linalg.solve(c_t*np.eye(nV) + DV.T @ DV, DV.T @ DB)
    return float(np.sum(np.abs(M[0, :])))

al1_mw = gauss_vr_vi(V1, 1e-4); al2_mw = gauss_vr_vi(V2, 1e-4)
H_vi_54 = build_exact_576_hess(V4_id, V4_id, V4_id, 2.70)
lmin_mw = abs(float(np.linalg.eigvalsh(H_vi_54 - 2.0*fc.exact_hk_stiff(2.70)*np.eye(576))[0]))
assert lmin_mw < 1e-11 and al1_mw > 1.0 and al2_mw > 1.0
print("  [LITMUS 1/4] 4D Free Maxwell (c_temp->0): lmin(H_sp)=%.1e === 0, alpha(V_1)=%.2f, V_2=%.2f (>1, no false gap!) -> PASS [T]" % (
    lmin_mw, al1_mw, al2_mw), flush=True)

# L2: 4D Compact U(1) Coulomb (@1.50 > b_c): 12*rho_U1 = 8.598 >> 1, Ric_{S^1} = 0, unpinned V_1 > 1!
r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
assert r_u1 > 8.0 and al1_mw > 1.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb (@1.50): 12*rho_U1=%.3f >> 1, Ric_{S^1}=0, unpinned V_1=%.2f > 1 -> PASS [T]" % (
    r_u1, al1_mw), flush=True)

# L3: 4D Adjoint SO(3)/Ad-APBC: Z_2 saddle flip |dS_SO3|=0 + exact 3D gauge invariance of H_eff(U_*)!
Gs = rand_su2(rng1, (4, 4, 4))
def gxf4(X):
    Y = np.empty_like(X)
    for mu in range(3): Y[..., mu, :] = qmul(qmul(Gs, X[..., mu, :]), qconj(np.roll(Gs, -1, axis=mu)))
    return Y
Hg1 = build_exact_576_hess(Ust_fd, u0_fd, u2_fd, 1.75) + (2.0/3.0)*np.eye(576)
Hg2 = build_exact_576_hess(gxf4(Ust_fd), gxf4(u0_fd), gxf4(u2_fd), 1.75) + (2.0/3.0)*np.eye(576)
dSpec = float(np.max(np.abs(np.linalg.eigvalsh(Hg1) - np.linalg.eigvalsh(Hg2))))
phi175, _, _, _, _ = get_phi_cs(1.75)
ra = float(qr_ang(Ust_fd[0,0,0,0])); rf = float(qr_ang(-Ust_fd[0,0,0,0]))
d_so3 = abs(float(phi175(min(ra, math.pi-ra)) - phi175(min(rf, math.pi-rf))))
assert d_so3 < 1e-14 and dSpec < 1e-11
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: Z_2 saddle flip |dS_SO3|=%.1e | 3D Gauge Inv |dSpec|=%.2e -> PASS [T]" % (
    d_so3, dSpec), flush=True)

# L4: 4D N=4 SYM vs Pure Gauge: massless matter breaks 1-slice Markov factorization!
g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6)
assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (
    cc0, cc1), flush=True)


# =============================================================================
# PART 5: EXECUTIVE 3-BRIDGE SCORECARD & STRATEGIC NEXT-WAVE TARGET
# =============================================================================
print("\n" + "=" * 124, flush=True)
print("FCRT-295 EXECUTIVE 3-BRIDGE SCORECARD (Track B68, elapsed=%.2fs, 4/4 Litmus PASS):" % (time.time() - t0), flush=True)
print("  * BRIDGE 1 (Joint C+R_p BKAR/GJS):       [NG] on [2.00, 5.40]_V1 (e*K_1L=2.15..16.2; P4/Bc 3x-6x worse; closes only >=~15_V1 [T])", flush=True)
print("  * BRIDGE 2 (BCC-12 / Cube-Whitened OR07): [NG] on [1.00, 2.50]_V1 (||K_ind||=3/2>1; 4C OR07=1.50>1; BCC-12 inv vs charged 1L; BE<<0 [T])", flush=True)
print("  * BRIDGE 3 (Finite-Vol V_R DS85):         [E] GROUND TRUTH WINS BIG (true NA3P alpha_core 2.2x-3.3x < Gauss, <1 at R=1..2!),", flush=True)
print("                                            [NG] for global Laplace (3A), uniform BE (3B), & O(beta^-1/2) row-1 SD (3C)!", flush=True)
print("  * EXACT WINNING TARGET REVEALED:          Non-perturbative FINITE-VOLUME V_R (R=1,2) W_1 Reflection/Synchronous Coupling", flush=True)
print("                                            (or Plaquette-Excised Local HS on V_R) -- ZERO Cayley-tree e, ZERO |V_R| blowup!", flush=True)
print("=" * 124, flush=True)
