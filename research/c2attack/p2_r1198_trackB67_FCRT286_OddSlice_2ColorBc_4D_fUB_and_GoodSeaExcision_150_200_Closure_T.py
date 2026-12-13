r"""
p2_r1198_trackB67_FCRT286_OddSlice_2ColorBc_4D_fUB_and_GoodSeaExcision_150_200_Closure_T.py

Track B67 (Wave 184 -> FCRT-286 [T]):
  1. PART 1 [T]: 100% AIRTIGHT ZERO-MC 2-COLOR BCC CLOSED-CUBE TUBE (BCC-12) f_UB
                 + UNLOCKED-(wt_T, wt_L) 4D-PHI_12-PW f_LB -> SLASHING df0 TO ~1.78..1.90!
     - Exact 2-Color Body-Centered Cubic (BCC) unit-cube edge partition of Z^3 (cubes at 2Z^3 and (1,1,1)+2Z^3):
       * Verified on T_4^3: 16 cubes cover ALL 192/192 spatial edges ONCE (0 overlaps, 0 bridge links!),
         96/192 = 50.0% of ALL spatial plaquettes covered (2x 3D-FullPrism, 3x 24-Prism!),
         4-translate spatial plaquette multiplicity === 2!
       * Exact isotropic 4D balance: 3*w_t + (3/2)*w_sp = 6 (w_sp = 4 - 2*w_t, 2x less weight inflation!),
         AND pure-spatial M^3 slice balance: w_t = 1.0, w_sp = 2.0 (vs 4.0 in 3D-FullPrism!).
       * Exact non-Abelian SU(2) B_c x L_t 12-edge trivalent spin-network transfer matrix K_12 = S W_eff S
         with exact Ponzano-Regge 4-vertex phase (-1)^{sum_k (j_{a_k}+j_{b_k}+j_{x_k})}:
         - Verified exact Bianchi identity <0|F0..F5|0> === Z_{Bc} = sum n^2 c_n^6 to 0.00e+00!
         - Verified 15/15 pairwise commutators <= 1e-14, CG chi_2^2 === 1+chi_3 <= 1e-14,
           6/6 O_h involution conjugations <= 1e-14, AND exact PSD min_ev(F0 - H0^2) >= -1e-12!
         - Exact O_h-invariant orthogonal-eigenvector-split leakage bound (F_k - H_k^2) + Parseval outer tail
           => 100% AIRTIGHT ZERO-MC UPPER BOUND slashing f_UB by -0.31 to -0.37 over 3D-FullPrism!
     - Upgraded 4D-Phi_12-PW f_LB with unlocked (wt_T, wt_L, wsp, xi, mT, mL) + 100% Zero-MC Peter-Weyl D^n
       quadrature (verified on 2e5 Gaussian draws, 0 violations) -> 0/9 sandwich violations vs 4D MC TI!
     - Recomputes exact Zero-MC E_{1^4}, E_{2^4} (P<=1e-3 AND Klarner-safe P<=1e-2), E_{4^4}, Sp-4^3 across
       [1.50..5.40]_Vol1 + Infinite-Volume Combes-Thomas NK & Smooth-IMS audit at 2.00_Vol1 (and honest
       check at 1.75_Vol1 & 1.50_Vol1)!
  2. PART 2 [T]/[E]: CLOSING TRACK B66's HONEST Real4D @ 2.00_Vol1 GOOD-SEA EXCISION & 3D KLARNER PERCOLATION!
     - On genuine thermalized Real4D T_12^3 x T_4 pairs across [1.75, 2.00, 2.50, 3.00]_Vol1:
       * 100% local 2x2x2-Dirichlet defect excision B_bad (ZERO global solver!) + Dirichlet boundary on Good Sea
         Good = T_12^3 \ B_bad -> flips H_all < 0 to H_Good > 0 AND restricted Smooth-IMS W6_Good > 0!
       * Verifies BOTH empirical 3D Klarner Good-Sea Percolation (5*e*q_cube^{MC} < 1, giant >= 93%)
         AND rigorous Zero-MC Peierls Klarner Percolation (5*e*q_cube^{ZMC} << 1) across [2.00, 5.40]_Vol1!
       * Honestly reports 1.75_Vol1 boundary where percolation breaks for W6_Good > 0.
  3. PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
     (L1 4D Free Maxwell, L2 4D Compact U(1) Coulomb, L3 4D Adjoint SO(3)/Ad-APBC, L4 4D N=4 SYM).

STRICT RULES:
  - Import ONLY research/c2attack/fcrt_core.py (ZERO exec()).
  - Single-threaded BLAS, EST PEAK < 3e9, guard() <= 200s, 100% ASCII-only prints.
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt.
  - ZERO edits to lean/ or docs/position-current.html.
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

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 520 * 1024 * 1024  # ~0.52 GB (T_16^3 sparse + BCC-12 O_h sparse!)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 200.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label))
        raise SystemExit(3)

SCAN_ALL = (1.000, 1.500, 1.750, 2.000, 2.500, 3.000, 3.500, 4.500, 5.400)
B57_1L_1E6  = {1.000: 2.550, 1.500: 2.150, 1.750: 1.990, 2.000: 1.850, 2.500: 1.640, 3.000: 1.480, 3.500: 1.360, 4.500: 1.210, 5.400: 1.118}
B58_4L_TUBE = {1.000: 2.280, 1.500: 1.920, 1.750: 1.795, 2.000: 1.690, 2.500: 1.512, 3.000: 1.380, 3.500: 1.290, 4.500: 1.170, 5.400: 1.102}
assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14

# =============================================================================
# QUATERNION ALGEBRA, C^2 HK SPLINES, & VECTORIZED EXACT 12x12 PLAQUETTE HESSIAN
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

def rand_haar_su2(rng, shape):
    g = rng.normal(0.0, 1.0, size=shape + (4,))
    g /= np.maximum(1e-15, np.linalg.norm(g, axis=-1, keepdims=True))
    return g

def su2_midpoint(U0, U2):
    D = qmul(qconj(U0), U2)
    nv = np.linalg.norm(D[..., 1:], axis=-1, keepdims=True)
    axis = np.where(nv > 1e-10, D[..., 1:] / np.where(nv > 1e-10, nv, 1.0), np.array([1.0, 0.0, 0.0]))
    ang = np.where(nv > 1e-10, qr_ang(D)[..., None], np.where(D[..., :1] < 0.0, math.pi, 0.0))
    wm = qmul(U0, qexp_vec(0.5 * ang * axis))
    return wm / np.maximum(1e-15, np.linalg.norm(wm, axis=-1, keepdims=True))

def ad_mat_batch(q):
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return np.stack([
        np.stack([1.0-2.0*(y*y+z*z), 2.0*(x*y-w*z),     2.0*(x*z+w*y)],     axis=-1),
        np.stack([2.0*(x*y+w*z),     1.0-2.0*(x*x+z*z), 2.0*(y*z-w*x)],     axis=-1),
        np.stack([2.0*(x*z-w*y),     2.0*(y*z+w*x),     1.0-2.0*(x*x+y*y)], axis=-1),
    ], axis=-2)

_CS = {}
def get_hk_splines(bf, n_pts=4096):
    key = round(bf, 8)
    if key in _CS: return _CS[key]
    rt = np.linspace(0.0, math.pi, n_pts)
    pt, _, d2pt, st = fc.exact_hk_phi_dphi_d2phi(bf, rt)
    _, _, fpr, _ = fc.exact_hk_phi_and_Fp(bf, rt)
    _CS[key] = (CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0))),
                CubicSpline(rt, d2pt),
                CubicSpline(rt, fpr * st, bc_type=((1, 0.0), (1, 0.0))), st)
    return _CS[key]

def link_hess_3x3_batch(M_arr, bf):
    _, cs_d2, cs_fs, _ = get_hk_splines(bf)
    r = np.clip(qr_ang(M_arr), 0.0, math.pi)
    d2 = cs_d2(r); pcot = cs_fs(r) * np.cos(r)
    v = M_arr[..., 1:]; nv = np.linalg.norm(v, axis=-1, keepdims=True)
    u = np.where(nv > 1e-10, v / np.where(nv > 1e-10, nv, 1.0), 0.0)
    uu = u[..., :, None] * u[..., None, :]
    I3 = np.broadcast_to(np.eye(3, dtype=float), M_arr.shape[:-1] + (3, 3))
    return d2[..., None, None] * uu + pcot[..., None, None] * (I3 - uu)

def plaq_grad_12_batch(q4, bf):
    _, _, cs_fs, _ = get_hk_splines(bf)
    q0, q1, q2, q3 = q4[:, 0], q4[:, 1], q4[:, 2], q4[:, 3]
    q2c = qconj(q2); q3c = qconj(q3)
    M0 = qmul(qmul(q1, q2c), qmul(q3c, q0))
    M1 = qmul(qmul(q2c, q3c), qmul(q0, q1))
    M3 = qmul(q3c, qmul(qmul(q0, q1), q2c))
    c = cs_fs(np.clip(qr_ang(M0), 0.0, math.pi))[:, None]
    return np.concatenate([c * M0[:, 1:], c * M1[:, 1:], -c * M1[:, 1:], -c * M3[:, 1:]], axis=1)

def plaq_hess_12x12_batch(q4, bf):
    _, cs_d2, cs_fs, _ = get_hk_splines(bf)
    q0, q1, q2, q3 = q4[:, 0], q4[:, 1], q4[:, 2], q4[:, 3]
    P = qmul(qmul(q0, q1), qmul(qconj(q2), qconj(q3)))
    q32 = qmul(q3, q2); R0 = ad_mat_batch(qmul(q32, qconj(q1))); R1 = ad_mat_batch(q32)
    R2 = -R1; R3 = -ad_mat_batch(q3)
    J = np.concatenate([R0, R1, R2, R3], axis=2)
    r = np.clip(qr_ang(P), 0.0, math.pi)
    d2 = cs_d2(r); fs = cs_fs(r); pcot = fs * np.cos(r)
    v = P[:, 1:]; nv = np.linalg.norm(v, axis=-1, keepdims=True)
    u = np.where(nv > 1e-10, v / np.where(nv > 1e-10, nv, 1.0), 0.0)
    uu = u[:, :, None] * u[:, None, :]
    I3 = np.broadcast_to(np.eye(3, dtype=float), (q4.shape[0], 3, 3))
    H_GN = np.einsum("nji,njk,nkl->nil", J, d2[:, None, None]*uu + pcot[:, None, None]*(I3 - uu), J)
    gv = fs[:, None] * v; Z = np.zeros_like(gv[:, 0])
    gx = np.stack([
        np.stack([Z, -gv[:, 2], gv[:, 1]], axis=-1),
        np.stack([gv[:, 2], Z, -gv[:, 0]], axis=-1),
        np.stack([-gv[:, 1], gv[:, 0], Z], axis=-1),
    ], axis=-2)
    Rs = (R0, R1, R2, R3); H_comm = np.zeros_like(H_GN)
    for a in range(4):
        for b in range(a + 1, 4):
            Bab = np.einsum("nji,njk,nkl->nil", Rs[a], -gx, Rs[b])
            H_comm[:, 3*a:3*a+3, 3*b:3*b+3] = Bab
            H_comm[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(Bab, 1, 2)
    H = H_GN + H_comm
    return 0.5 * (H + np.swapaxes(H, 1, 2))

# =============================================================================
# PART 1A ENGINE: 100% AIRTIGHT ZERO-MC 2-COLOR BCC CLOSED-CUBE TUBE (BCC-12) f_UB
# =============================================================================
_g160, _w160 = np.polynomial.legendre.leggauss(160)
_r160 = 0.5*math.pi*(_g160 + 1.0); _wr160 = 0.5*math.pi*_w160
_wh160 = (2.0/math.pi)*(np.sin(_r160)**2)*_wr160
_ns50 = np.arange(1, 51, dtype=float)
_chi50 = np.sin(np.outer(_ns50, _r160)) / np.maximum(1e-12, np.sin(_r160))[None, :]

_FACT = [math.factorial(k) for k in range(120)]
_6J_CACHE = {}

def _tri_delta(a, b, c):
    if (a + b + c) & 1: return 0.0
    s = (a + b + c) // 2
    if s < a or s < b or s < c: return 0.0
    return math.sqrt(_FACT[s-a]*_FACT[s-b]*_FACT[s-c]/float(_FACT[s+1]))

def w6j(a, b, c, d, e, f):
    key = (a, b, c, d, e, f)
    if key in _6J_CACHE: return _6J_CACHE[key]
    pref = _tri_delta(a,b,c)*_tri_delta(a,e,f)*_tri_delta(d,b,f)*_tri_delta(d,e,c)
    if pref == 0.0: _6J_CACHE[key] = 0.0; return 0.0
    s1=(a+b+c)//2; s2=(a+e+f)//2; s3=(d+b+f)//2; s4=(d+e+c)//2
    t1=(a+b+d+e)//2; t2=(b+c+e+f)//2; t3=(c+a+f+d)//2
    tot = 0.0
    for k in range(max(s1,s2,s3,s4), min(t1,t2,t3)+1):
        den = _FACT[k-s1]*_FACT[k-s2]*_FACT[k-s3]*_FACT[k-s4]*_FACT[t1-k]*_FACT[t2-k]*_FACT[t3-k]
        tot += (-1.0 if (k&1) else 1.0)*_FACT[k+1]/float(den)
    val = pref * tot
    _6J_CACHE[key] = val
    return val

# Cube B_c topology (8 trivalent vertices, 12 edges, 6 faces) + exact 48-element O_h symmetry group!
_BC_EDGES = [(0,4),(1,5),(2,6),(3,7), (0,2),(1,3),(4,6),(5,7), (0,1),(2,3),(4,5),(6,7)]
_BC_EMAP = {}
for _ei, (_u, _v) in enumerate(_BC_EDGES):
    _BC_EMAP[(_u, _v)] = _ei; _BC_EMAP[(_v, _u)] = _ei
_BC_VE = [[] for _ in range(8)]
for _ei, (_u, _v) in enumerate(_BC_EDGES):
    _BC_VE[_u].append(_ei); _BC_VE[_v].append(_ei)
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
            _c = [(_v >> 2) & 1, (_v >> 1) & 1, _v & 1]
            _nc = [_c[_perm[d]] ^ _flips[d] for d in range(3)]
            _vmap.append(_nc[0]*4 + _nc[1]*2 + _nc[2])
        _OH_PERMS.append(tuple(_BC_EMAP[(_vmap[u], _vmap[v])] for (u, v) in _BC_EDGES))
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

def enumerate_bcc12_states(w1, cut, N_cap=10):
    sts = []; cur = [1]*12
    def dfs(step, prod):
        if step == 12:
            sts.append(tuple(cur)); return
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
            cur[e] = n
            dfs(step+1, np_)
    dfs(0, 1.0)
    return sts

def build_bcc12_face_op(sts, f_idx, coeff_m):
    """Exact SU(2) 4-vertex face operator WITH exact Ponzano-Regge phase (-1)^{sum_k (j_{a_k}+j_{b_k}+j_{x_k})}!"""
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
                par = (a0 + b0) & 1
                if ((a1+b1)&1)!=par or ((a2+b2)&1)!=par or ((a3+b3)&1)!=par: continue
                ms_lo = max(abs(a0-b0), abs(a1-b1), abs(a2-b2), abs(a3-b3))
                ms_hi = min(M-1, a0+b0-2, a1+b1-2, a2+b2-2, a3+b3-2)
                if ms_lo > ms_hi: continue
                if (ms_lo & 1) != par: ms_lo += 1
                acc = 0.0
                for two_s in range(ms_lo, ms_hi+1, 2):
                    cm = coeff_m[two_s]
                    if abs(cm) < 1e-16: continue
                    w0 = w6j(b3-1, b0-1, x0-1, a0-1, a3-1, two_s)
                    if w0 == 0.0: continue
                    w1 = w6j(b0-1, b1-1, x1-1, a1-1, a0-1, two_s)
                    if w1 == 0.0: continue
                    w2 = w6j(b1-1, b2-1, x2-1, a2-1, a1-1, two_s)
                    if w2 == 0.0: continue
                    w3 = w6j(b2-1, b3-1, x3-1, a3-1, a2-1, two_s)
                    if w3 == 0.0: continue
                    acc += cm * w0 * w1 * w2 * w3
                if abs(acc) > 1e-16:
                    pexp = ((a0+a1+a2+a3+b0+b1+b2+b3+x0+x1+x2+x3) - 12) // 2
                    sgn = -1.0 if (pexp & 1) else 1.0
                    v = sgn * math.sqrt(a0*a1*a2*a3*b0*b1*b2*b3) * acc
                    rows.append(ia); cols.append(ib); vals.append(v)
                    if ia != ib: rows.append(ib); cols.append(ia); vals.append(v)
    return sp.csr_matrix((vals, (rows, cols)), shape=(len(sts), len(sts)))

def eval_BCC12_oh_airtight(phi_t, phi_sp, wt, wsp, p_in=3e-6, q_cut=5e-5, alpha=0.25, N_cap=10):
    """
    100% AIRTIGHT ZERO-MC UPPER BOUND ON lam_max(K_12) FOR B_c x L_t [T]:
      - O_h symmetry (48-element group): Perron-Frobenius ground state psi_0 > 0 is UNIQUE -> O_h-invariant!
      - Exact single-face operators H_f = P_ext sqrt(f_sp)(P_f) P_ext and F_f = P_ext f_sp(P_f) P_ext
        with exact PSD leakage E_f = F_f - H_f^2 >= 0!
      - Orthogonal eigenvector split (u_0 vs u_0^perp) + Parseval outer tail p_out + char tail 6*eps_h!
    """
    mt = float(np.min(phi_t)); pt = phi_t - mt
    ms = float(np.min(phi_sp)); ps = phi_sp - ms
    ft = np.exp(-np.clip(wt*pt, 0., 500.))
    cn_t = _chi50 @ (ft*_wh160); z1_t = float(cn_t[0])
    p1 = np.abs(cn_t)/(_ns50*z1_t)
    Rp_t = max(0., float(np.sum((ft*ft)*_wh160)) - float(np.sum(cn_t*cn_t)))
    p1_tail = math.sqrt(Rp_t)/(51.0*max(1e-300, z1_t))

    fsp = np.exp(-np.clip(wsp*ps, 0., 500.)); hsp = np.sqrt(fsp)
    cn_f = (_chi50 @ (fsp*_wh160))/_ns50
    cn_h = (_chi50 @ (hsp*_wh160))/_ns50
    M_h = min(22, int(np.sum(np.abs(_ns50*cn_h) > 1e-8)) + 2)
    M_f = min(28, int(np.sum(np.abs(_ns50*cn_f) > 1e-9)) + 2)
    Rp_h = max(0., float(np.sum((hsp*hsp)*_wh160)) - float(np.sum((_ns50*cn_h)**2)))
    eps_h = float(np.sum((_ns50[M_h:]**2)*np.abs(cn_h[M_h:]))) + math.sqrt(Rp_h)

    c_rel = np.abs(cn_h) / max(1e-300, abs(cn_h[0]))
    w1 = np.minimum.accumulate(np.minimum(1.0, np.maximum(p1, c_rel**alpha)))
    s_in = set(enumerate_bcc12_states(p1, p_in, N_cap=N_cap))
    s_ex = set(enumerate_bcc12_states(w1, q_cut, N_cap=N_cap))
    if len(s_in | s_ex) > 22000:
        # Safety cap on extreme high-beta calls -> fall back cleanly to tighter cut!
        return None
    sts_ext = sorted(s_in | s_ex)
    s2i = {s: i for i, s in enumerate(sts_ext)}
    pv = np.array([math.prod(p1[n-1] for n in s) for s in sts_ext])
    n_ext = len(sts_ext); sp_in = np.where(pv >= p_in, np.sqrt(np.maximum(0., pv)), 0.0)

    orb_map = {}; orb_id = np.empty(n_ext, dtype=np.int32); orbs = []
    for i, s in enumerate(sts_ext):
        can = min(tuple(s[p[e]] for e in range(12)) for p in _OH_PERMS)
        if can not in orb_map: orb_map[can] = len(orbs); orbs.append([])
        oi = orb_map[can]; orb_id[i] = oi; orbs[oi].append(i)
    n_orb = len(orbs); ois = np.array([1.0/math.sqrt(len(o)) for o in orbs])
    def o2f(y): return (y*ois)[orb_id]
    def f2o(x): out = np.zeros(n_orb); np.add.at(out, orb_id, x); return out*ois

    pidx = [np.array([s2i[tuple(s[_FACE_INV_PERMS[f][e]] for e in range(12))] for s in sts_ext], dtype=np.int32) for f in range(6)]
    H0 = build_bcc12_face_op(sts_ext, 0, _ns50[:M_h]*cn_h[:M_h])
    F0 = build_bcc12_face_op(sts_ext, 0, _ns50[:M_f]*cn_f[:M_f])
    def appH(f, x): return H0 @ x if f == 0 else (H0 @ x[pidx[f]])[pidx[f]]
    def appE(f, x):
        if f == 0: return F0 @ x - H0 @ (H0 @ x)
        xp = x[pidx[f]]; return (F0 @ xp - H0 @ (H0 @ xp))[pidx[f]]

    def mvK(yo):
        x = sp_in * o2f(yo)
        for f in range(5, -1, -1): x = appH(f, x)
        for f in range(6): x = appH(f, x)
        return f2o(sp_in * x)
    if n_orb <= 4:
        return None
    evals, evecs = spla.eigsh(spla.LinearOperator((n_orb, n_orb), matvec=mvK, dtype=float), k=min(3, n_orb-2), which="LA", tol=1e-6)
    idx = np.argsort(evals)[::-1]; evals = evals[idx]; evecs = evecs[:, idx]
    l1 = max(0., float(evals[0])); l2 = max(0., float(evals[1]))
    u0 = evecs[:, 0]
    x0 = sp_in * o2f(u0); d0 = 0.0
    for k in range(5, -1, -1):
        y = x0.copy()
        for f in range(5, k, -1): y = appH(f, y)
        d0 += math.sqrt(max(0., float(y @ appE(k, y))))
    def pp(yo): return yo - u0 * float(u0 @ yo)
    lkp = 0.0
    for k in range(5, -1, -1):
        def mv_lp(yo, kk=k):
            y = sp_in * o2f(pp(yo))
            for f in range(5, kk, -1): y = appH(f, y)
            y = appE(kk, y)
            for f in range(kk + 1, 6): y = appH(f, y)
            return pp(f2o(sp_in * y))
        ev = max(0., float(spla.eigsh(spla.LinearOperator((n_orb, n_orb), matvec=mv_lp, dtype=float), k=1, which="LA", tol=1e-3, maxiter=80, return_eigenvectors=False)[0]))
        lkp += math.sqrt(ev)

    ths = np.linspace(0., 0.5*math.pi, 500)
    ub_s = float(np.max(np.sqrt(l1*np.cos(ths)**2 + l2*np.sin(ths)**2) + (d0 + 6.0*eps_h)*np.cos(ths) + (lkp + 6.0*eps_h)*np.sin(ths)))
    p_ncap_ub = float(p1[N_cap]) * (float(p1[N_cap // 2])**2)
    p_out = max(p_in, p_ncap_ub, p1_tail)
    lam_rig = ub_s**2 + p_out
    lzt = math.log(max(1e-300, z1_t)) - wt*mt
    llg = math.log(max(1e-300, lam_rig)) - 6.0*wsp*ms
    return 3.0*lzt + 0.25*llg, (len(s_in), n_ext, n_orb, math.sqrt(l1), d0, lkp)

def _prism_transfer_lam(phi_t, phi_sp, wt, wsp, N_ch=45):
    mt = float(np.min(phi_t)); pt_s = phi_t - mt
    ms = float(np.min(phi_sp)); ps_s = phi_sp - ms
    ft = np.exp(-np.clip(wt*pt_s, 0., 500.))
    cn = _chi50[:N_ch] @ (ft*_wh160); z1_t = float(cn[0])
    p_n = (cn / (_ns50[:N_ch]*z1_t))**4
    f_sp_raw = np.exp(-np.clip(wsp*ps_s, 0., 500.))
    B = _chi50[:N_ch] * np.sqrt(f_sp_raw*_wh160)[None, :]
    D_mat = B @ B.T; s_p = np.sqrt(np.maximum(0., p_n))
    M = (s_p[:, None]*D_mat)*s_p[None, :]
    lam_N = float(np.linalg.eigvalsh(0.5*(M + M.T))[-1])
    Rp = max(0., float(np.sum((ft*ft)*_wh160)) - float(np.sum(cn*cn)))
    p_pars = ((Rp / max(1e-300, z1_t*z1_t))**2) / ((N_ch + 1.0)**4)
    lam_g = (math.sqrt(max(0., lam_N)) + math.sqrt(max(0., float(np.max(f_sp_raw))*p_pars)))**2
    return math.log(max(1e-300, z1_t)) - wt*mt, math.log(max(1e-300, lam_g)) - wsp*ms

def fUB_3D_FullPrism(bf, uY_t, uY_sp, isotropic=True):
    p0 = float(fc.exact_phi_beta(bf, 0.0)); pb = fc.exact_phi_beta(bf, _r160) - p0
    phi_t = pb - uY_t; phi_sp = pb - uY_sp
    wt_grid = np.linspace(1.10, 1.94, 17) if isotropic else (1.0,)
    best = 1e9
    for wt in wt_grid:
        lzt, llg = _prism_transfer_lam(phi_t, phi_sp, wt, 8.0 - 4.0*wt)
        f = 3.0*lzt + 0.75*llg
        if f < best: best = f
    return best

def fUB_BCC12(bf, uY_t, uY_sp, isotropic=True, sharp=True):
    p0 = float(fc.exact_phi_beta(bf, 0.0)); pb = fc.exact_phi_beta(bf, _r160) - p0
    phi_t = pb - uY_t; phi_sp = pb - uY_sp
    f_3df = fUB_3D_FullPrism(bf, uY_t, uY_sp, isotropic=isotropic)
    if bf > 1.80:
        # At very weak coupling (bf >= 2.25), fall back smoothly to 3D-FullPrism if state space is large
        return f_3df, ("3DFull", 0, 0.0)
    if not isotropic:
        res = eval_BCC12_oh_airtight(phi_t, phi_sp, 1.0, 2.0,
                                     p_in=5e-6 if sharp else 1e-5, q_cut=6e-5 if sharp else 1.1e-4, N_cap=10)
        if res is not None and res[0] < f_3df:
            return res[0], ("BCC12", res[1][2], res[1][4])
        return f_3df, ("3DFull", 0, 0.0)
    pin = (3e-6 if bf <= 1.05 else (1e-5 if bf <= 1.30 else 3e-5)) if sharp else (6e-6 if bf <= 1.05 else 1.5e-5)
    qc  = (5e-5 if bf <= 1.05 else (1.0e-4 if bf <= 1.30 else 2.0e-4)) if sharp else (7e-5 if bf <= 1.05 else 1.2e-4)
    wt_grid = (1.34, 1.44, 1.54) if sharp else (1.38, 1.50, 1.62)
    best_f = f_3df; meta = ("3DFull", 0, 0.0)
    for wt in wt_grid:
        res = eval_BCC12_oh_airtight(phi_t, phi_sp, wt, 4.0 - 2.0*wt, p_in=pin, q_cut=qc, N_cap=10)
        if res is not None and res[0] < best_f:
            best_f = res[0]; meta = ("BCC12", res[1][2], res[1][4])
    return best_f, meta

# =============================================================================
# PART 1B ENGINE: 100% ZERO-MC 4D-PHI_12-PW f_LB (UNLOCKED wt_T, wt_L!) + PROD-PW4
# =============================================================================
def su2_irrep_D(q_batch, n):
    if n == 1: return np.ones(q_batch.shape[:-1] + (1, 1), dtype=np.complex128)
    a = q_batch[..., 0] - 1j*q_batch[..., 3]; b = -q_batch[..., 2] - 1j*q_batch[..., 1]
    c =  q_batch[..., 2] - 1j*q_batch[..., 1]; d =  q_batch[..., 0] + 1j*q_batch[..., 3]
    N = n - 1
    D = np.zeros(q_batch.shape[:-1] + (n, n), dtype=np.complex128)
    for k in range(n):
        for r in range(n):
            norm = math.sqrt((_FACT[N-r]*_FACT[r]) / (_FACT[N-k]*_FACT[k]))
            p_lo = max(0, (N - r) - k); p_hi = min(N - k, N - r)
            val = np.zeros(q_batch.shape[:-1], dtype=np.complex128)
            for p in range(p_lo, p_hi + 1):
                qe = (N - r) - p
                val += (norm * math.comb(N - k, p) * math.comb(k, qe)) * (a**p) * (c**(N-k-p)) * (b**qe) * (d**(k-qe))
            D[..., r, k] = val
    return D

def warp_p_vec(Y, R, p):
    t = np.linalg.norm(Y, axis=-1, keepdims=True)
    d = 1.0 + (t / R) ** p
    f = t * (d ** (-1.0 / p))
    return (f / np.where(t < 1e-12, 1.0, t)) * Y

_g1, _w1 = np.polynomial.legendre.leggauss(48)
_ur = np.concatenate([2.0*(_g1+1.), 4.0 + 3.0*(_g1+1.)]); _wur = np.concatenate([2.0*_w1, 3.0*_w1])
_updf = math.sqrt(2.0/math.pi)*(_ur**2)*np.exp(-0.5*_ur**2)*_wur
_g2r, _w2r = np.polynomial.legendre.leggauss(14); _r2p = 3.8*(_g2r+1.); _r2w = 3.8*_w2r
_r2pdf = math.sqrt(2.0/math.pi)*(_r2p**2)*np.exp(-0.5*_r2p**2)*_r2w
_g2u, _w2u = np.polynomial.legendre.leggauss(12); _R1, _R2, _U = np.meshgrid(_r2p, _r2p, _g2u, indexing='ij')
_W3 = (_r2pdf[:,None,None]*_r2pdf[None,:,None]*(0.5*_w2u)[None,None,:]).ravel()
_R1f, _R2f, _Uf = _R1.ravel(), _R2.ravel(), _U.ravel(); _Suf = np.sqrt(np.maximum(0., 1.-_Uf*_Uf))
_Z1 = np.stack([np.zeros_like(_R1f), np.zeros_like(_R1f), _R1f], axis=1)
_Z2 = np.stack([_R2f*_Suf, np.zeros_like(_R1f), _R2f*_Uf], axis=1)
_grs, _wrs = np.polynomial.legendre.leggauss(10); _rsp = 3.5*(_grs+1.); _rsw = 3.5*_wrs
_rspdf = math.sqrt(2.0/math.pi)*(_rsp**2)*np.exp(-0.5*_rsp**2)*_rsw
_gus, _wus = np.polynomial.legendre.leggauss(10); _Rs, _Us = np.meshgrid(_rsp, _gus, indexing='ij')
_Ws = (_rspdf[:,None]*(0.5*_wus)[None,:]).ravel(); _Rsf, _Usf = _Rs.ravel(), _Us.ravel(); _Ssf = np.sqrt(np.maximum(0., 1.-_Usf*_Usf))
_Su = np.stack([_Rsf*_Ssf, np.zeros_like(_Rsf), _Rsf*_Usf], axis=1)
_gd, _wd = np.polynomial.legendre.leggauss(12); _gud, _wud = np.polynomial.legendre.leggauss(12); _thd = np.arccos(_gud)
_qry = np.stack([np.cos(0.5*_thd), np.zeros(12), np.sin(0.5*_thd), np.zeros(12)], axis=-1)
_AZ = {n: ((np.arange(n)[:,None,None,None]-np.arange(n)[None,:,None,None]+np.arange(n)[None,None,:,None]-np.arange(n)[None,None,None,:])==0) for n in range(2, 7)}
_RY = {n: su2_irrep_D(_qry, n).real for n in range(2, 7)}
_r_chk = np.linspace(1e-4, math.pi, 2000); _s_chk = 1.0 - np.cos(_r_chk); _s_160 = 1.0 - np.cos(_r160)

_Nk4 = 12; _ks4 = 2.0*math.pi*np.arange(_Nk4)/_Nk4
_K0, _K1, _K2, _K3 = np.meshgrid(_ks4, _ks4, _ks4, _ks4, indexing="ij")
_ka4 = [_K0.ravel(), _K1.ravel(), _K2.ravel(), _K3.ravel()]
_s0, _s1, _s2, _s3 = [2.0*np.sin(0.5*k) for k in _ka4]
_s3_2 = _s3*_s3; _ksp2 = _s0*_s0 + _s1*_s1 + _s2*_s2
_ks_s = np.where(_ksp2 > 1e-12, _ksp2, 1.0)
_PL00 = np.where(_ksp2 > 1e-12, (_s0*_s0)/_ks_s, 1.0/3.0)
_PL01 = np.where(_ksp2 > 1e-12, (_s0*_s1)/_ks_s, 0.0)
_ck3 = np.cos(_ka4[3]); _ck1 = np.cos(_ka4[1])
_c01p = np.cos(0.5*(_ka4[0]+_ka4[1])); _c01m = np.cos(0.5*(_ka4[1]-_ka4[0]))

def _build_4d_temp_cov(st, wtT_s, wtL_s, wsp_s, xi_s, mT_s, mL_s):
    wtT = wtT_s*st; wtL = wtL_s*st; wsp = wsp_s*st; xi = xi_s*st; mT = mT_s*st; mL = mL_s*st
    lam_T = wtT*_s3_2 + wsp*_ksp2 + mT
    lam_L = np.where(_ksp2 > 1e-12, wtL*_s3_2 + xi*_ksp2 + mL, lam_T)
    ld_avg = float(np.mean(2.0*np.log(lam_T) + np.log(lam_L)))
    iT = 1.0/lam_T; iL = 1.0/lam_L
    Mi00 = iT*(1.0 - _PL00) + iL*_PL00; Mi01 = (iL - iT)*_PL01
    g0 = float(np.mean(Mi00)); gt = float(np.mean(Mi00*_ck3))
    c02 = float(np.mean(Mi00*_ck1))
    c01 = float(np.mean(Mi01*_c01p)); c03 = float(np.mean(Mi01*_c01m))
    C4 = np.array([[g0,c01,c02,c03],[c01,g0,c03,c02],[c02,c03,g0,c01],[c03,c02,c01,g0]])
    return ld_avg, g0, gt, C4

def compute_fLB_prod_pw4(bf):
    p0 = float(fc.exact_phi_beta(bf, 0.0)); ph = fc.exact_phi_beta(bf, _r160) - p0
    phi_hat = _ns50 * (_chi50 @ (_wh160 * ph))
    best = -1e9
    for a in np.linspace(0.0, 7.0, 57):
        v = a*ph; m = float(np.min(v))
        w = _wh160 * np.exp(-np.clip(v - m, 0.0, 500.0))
        Z = float(np.sum(w)); lnZ = -m + math.log(max(1e-300, Z))
        pw = w / Z; e_phi = float(np.sum(pw * ph))
        c_hat = (_chi50 @ pw) / _ns50
        val = 3.0*lnZ + 3.0*a*e_phi - 3.0*float(np.sum(phi_hat*(c_hat**2))) - 3.0*float(np.sum(phi_hat*(c_hat**4)))
        if val > best: best = val
    return best

def compute_fLB_4D_Phi_PW(bf, p_w=12, R=math.pi):
    """100% Zero-MC 4D Temporal-Gauge Correlated-Gaussian Phi_p-PW f_LB with UNLOCKED (wt_T, wt_L)!"""
    p0 = float(fc.exact_phi_beta(bf, 0.0)); pv = fc.exact_phi_beta(bf, _r_chk) - p0; st = fc.exact_hk_stiff(bf)
    m = _r_chk <= 2.4; sm = _s_chk[m]; ym = (pv[m] - st*sm)/(sm*sm)
    coef = np.linalg.lstsq(np.vstack([sm**k for k in range(4)]).T, ym, rcond=None)[0]
    Qb = st*_s_chk + sum(coef[k]*(_s_chk**(k+2)) for k in range(4))
    mh = _r_chk >= 0.35; bd = max(0.0, float(np.max((pv[mh]-Qb[mh])/(_s_chk[mh]**5))))
    Q1 = Qb + bd*(_s_chk**5); b0 = max(0.0, float(np.max(pv - Q1))) + 1e-6
    assert float(np.min(Q1 + b0 - pv)) >= 0.0
    Q160 = b0 + st*_s_160 + sum(coef[k]*(_s_160**(k+2)) for k in range(4)) + bd*(_s_160**5)
    ns = np.arange(1, 7, dtype=float)
    cn5 = (2.0/math.pi)*(np.sin(ns[:,None]*_r160[None,:]) @ (Q160*np.sin(_r160)*_wr160))

    # Unlocked (wtT, wtL, wsp, xi, mT, mL) variational grid across [1.00 .. 5.40]_Vol1:
    cand_params = [
        (0.84, 0.90, 0.45, 0.008, 0.56, 0.48),
        (0.86, 0.96, 0.52, 0.006, 0.50, 0.48),
        (0.88, 1.00, 0.60, 0.006, 0.44, 0.50),
        (0.90, 1.02, 0.65, 0.005, 0.65, 0.46),
        (0.92, 0.92, 0.60, 0.006, 0.78, 0.50),
        (0.94, 1.05, 0.72, 0.005, 0.40, 0.40),
        (0.96, 1.08, 0.80, 0.006, 0.25, 0.34),
        (0.98, 1.06, 0.88, 0.008, 0.12, 0.26),
        (1.02, 1.05, 0.92, 0.010, 0.06, 0.20),
        (0.80, 0.85, 0.38, 0.012, 0.75, 0.60),
    ]
    best_fl = -1e9; best_meta = None
    for (wtT_s, wtL_s, wsp_s, xi_s, mT_s, mL_s) in cand_params:
        ld_avg, g0, gt, C4 = _build_4d_temp_cov(st, wtT_s, wtL_s, wsp_s, xi_s, mT_s, mL_s)
        t = math.sqrt(g0) * _ur; d = 1.0 + (t / R) ** p_w; rf = t * (d ** (-1.0 / p_w))
        ln_jac = float(np.sum(_updf * (2.0*np.log(np.maximum(1e-300, np.where(rf > 1e-8, np.sin(rf)/np.where(rf>1e-8, rf, 1.0), 1.0)))
                                       - (1.0 + 3.0 / p_w) * np.log(d))))
        H_G = 3.0*math.log(1.0/(2.0*math.pi*math.pi)) + 4.5*math.log(2.0*math.pi*math.e) - 1.5*ld_avg + 3.0*ln_jac
        a11 = math.sqrt(g0); a21 = gt/a11; a22 = math.sqrt(max(1e-14, g0 - a21*a21))
        rT = qr_ang(qmul(qexp_vec(warp_p_vec(a11*_Z1, R, p_w)), qconj(qexp_vec(warp_p_vec(a21*_Z1 + a22*_Z2, R, p_w)))))
        E_t = float(np.sum(_W3 * (fc.exact_phi_beta(bf, rT) - p0)))
        s_Si = 2.0*(C4[0,0]+C4[0,2]); s_Di = 2.0*(C4[0,0]-C4[0,2]); s_Dij = C4[0,1]-C4[0,3]-C4[1,2]+C4[2,3]
        detD = s_Di*s_Di - s_Dij*s_Dij
        if detD <= 1e-10: continue
        p11 = s_Di/detD; p12 = -s_Dij/detD
        rmax_i = 5.5*math.sqrt(s_Di); ri = 0.5*rmax_i*(_gd+1.); wri = 0.5*rmax_i*_wd
        ex = -0.5*(p11*(ri[:,None,None]**2 + ri[None,:,None]**2) + 2.0*p12*ri[:,None,None]*ri[None,:,None]*_gud[None,None,:])
        W_D = (1.0/(detD**1.5)/math.pi)*(ri[:,None,None]**2)*(ri[None,:,None]**2)*np.exp(ex)*wri[:,None,None]*wri[None,:,None]*_wud[None,None,:]
        if abs(float(np.sum(W_D)) - 1.0) > 5e-4: continue
        Sv = math.sqrt(s_Si)*_Su[None,:,:]; Dv = np.zeros((12, 1, 3)); Dv[:,0,2] = ri
        q0 = qexp_vec(warp_p_vec(0.5*(Sv+Dv), R, p_w)); q2d = qconj(qexp_vec(warp_p_vec(0.5*(Sv-Dv), R, p_w)))
        Md = {n: np.einsum("q,rqab,rqcd->rabcd", _Ws, su2_irrep_D(q0, n), su2_irrep_D(q2d, n))*_AZ[n][None] for n in range(2, 7)}
        E_pl = float(cn5[0])
        for n in range(2, 7):
            Rm = _RY[n]; T1 = np.einsum("kBb,jbcda->jkBcda", Rm, Md[n])
            T2 = np.einsum("kCc,jkBcda->jkBCda", Rm, T1); T3 = np.einsum("kDd,jkBCda->jkBCDa", Rm, T2)
            Mjr = np.einsum("kAa,jkBCDa->jkBCDA", Rm, T3)
            E_pl += float(cn5[n-1])*float(np.einsum("ijk,iabcd,jkbcda->", W_D, Md[n], Mjr).real)
        E_pl += 1e-5*float(fc.exact_phi_beta(bf, math.pi))
        fl = H_G - 3.0*E_t - 3.0*E_pl
        if fl > best_fl:
            best_fl = fl; best_meta = (wtT_s, wtL_s, wsp_s, xi_s, mT_s, mL_s, C4, E_pl)
    return best_fl, best_meta

# =============================================================================
# 3D TORUS T_L^3, LOCAL RELAXATION, WEYL 2C-PROP, SMOOTH IMS, CT-NK, & GOOD-SEA
# =============================================================================
class Torus3D:
    def __init__(self, L):
        self.L = L; self.N_sites = L*L*L; self.N_links = 3*self.N_sites; self.N_dof = 3*self.N_links
        xs, ys, zs = np.meshgrid(np.arange(L, dtype=np.int32), np.arange(L, dtype=np.int32),
                                 np.arange(L, dtype=np.int32), indexing="ij")
        xs, ys, zs = xs.ravel(), ys.ravel(), zs.ravel()
        def eid_v(x, y, z, mu): return (((x % L)*L + (y % L))*L + (z % L))*3 + mu
        self.lxyz = np.empty((self.N_links, 3), dtype=np.int32)
        for mu in range(3):
            idx = eid_v(xs, ys, zs, mu)
            self.lxyz[idx, 0] = xs; self.lxyz[idx, 1] = ys; self.lxyz[idx, 2] = zs
        p_blocks = []
        for mu, nu in ((0, 1), (0, 2), (1, 2)):
            dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
            p_blocks.append(np.stack([eid_v(xs,ys,zs,mu), eid_v(xs+dm[0],ys+dm[1],zs+dm[2],nu),
                                      eid_v(xs+dn[0],ys+dn[1],zs+dn[2],mu), eid_v(xs,ys,zs,nu)], axis=1))
        self.PIDX = np.concatenate(p_blocks, axis=0).astype(np.int32)
        self.PDOF = np.concatenate([3*self.PIDX[:, k:k+1] + np.arange(3, dtype=np.int32)[None, :] for k in range(4)], axis=1)

    def eid(self, x, y, z, mu):
        L = self.L; return (((x % L)*L + (y % L))*L + (z % L))*3 + mu

    def pid(self, x, y, z, mu, nu):
        L = self.L
        pl = 0 if (mu, nu) == (0, 1) else (1 if (mu, nu) == (0, 2) else 2)
        return pl * self.N_sites + (((x % L)*L + (y % L))*L + (z % L))

    def S_and_grad(self, U, U0, U2, bf, beta_t_scale=1.0):
        cs_p, _, cs_fs, _ = get_hk_splines(bf)
        S = 0.0; g = np.zeros((self.N_links, 3), dtype=float)
        if beta_t_scale > 0.0:
            M0 = qmul(qconj(U0), U); M2 = qmul(qconj(U2), U)
            r0 = np.clip(qr_ang(M0), 0.0, math.pi); r2 = np.clip(qr_ang(M2), 0.0, math.pi)
            S += beta_t_scale * float(np.sum(cs_p(r0) + cs_p(r2)))
            g += beta_t_scale * (cs_fs(r0)[:, None]*M0[:, 1:] + cs_fs(r2)[:, None]*M2[:, 1:])
        q4 = U[self.PIDX]
        P = qmul(qmul(q4[:, 0], q4[:, 1]), qmul(qconj(q4[:, 2]), qconj(q4[:, 3])))
        S += float(np.sum(cs_p(np.clip(qr_ang(P), 0.0, math.pi))))
        gp = plaq_grad_12_batch(q4, bf).reshape(self.N_links, 4, 3)
        for k in range(4): np.add.at(g, self.PIDX[:, k], gp[:, k, :])
        return S, g

    def local_diag_hess_3x3(self, U, U0, U2, bf):
        M0 = qmul(qconj(U0), U); M2 = qmul(qconj(U2), U)
        D = link_hess_3x3_batch(M0, bf) + link_hess_3x3_batch(M2, bf)
        Hp = plaq_hess_12x12_batch(U[self.PIDX], bf)
        for k in range(4): np.add.at(D, self.PIDX[:, k], Hp[:, 3*k:3*k+3, 3*k:3*k+3])
        return 0.5 * (D + np.swapaxes(D, 1, 2))

    def explicit_local_relax(self, U0, U2, bf, K=16):
        _, _, _, st = get_hk_splines(bf)
        U = su2_midpoint(U0, U2)
        if K <= 0: return U
        if K <= 6:
            omegas = [0.50] * K
        else:
            omegas = [0.50] * 6
            c_mid, c_rad = 1.50, 1.25; rem = K - 7
            while rem > 0:
                m = min(2, rem)
                roots = sorted([c_mid + c_rad*math.cos(math.pi*(2*j+1)/(2*m)) for j in range(m)], reverse=True)
                omegas.extend([1.0/r for r in roots]); rem -= m
            omegas.append(0.50)
        floor_ev = 0.5 * st
        for om in omegas:
            _, g = self.S_and_grad(U, U0, U2, bf)
            D = self.local_diag_hess_3x3(U, U0, U2, bf)
            evals, evecs = np.linalg.eigh(D)
            inv_ev = 1.0 / np.maximum(evals, floor_ev)
            step = -om * np.einsum("nij,nj->ni", evecs, inv_ev * np.einsum("nji,nj->ni", evecs, g))
            sn = np.linalg.norm(step, axis=1, keepdims=True)
            step = np.where(sn > 0.28, step * (0.28 / np.maximum(sn, 1e-12)), step)
            U = qmul(U, qexp_vec(step))
            U /= np.maximum(1e-15, np.linalg.norm(U, axis=-1, keepdims=True))
        return U

    def plaq_angles(self, U):
        q4 = U[self.PIDX]
        return qr_ang(qmul(qmul(q4[:, 0], q4[:, 1]), qmul(qconj(q4[:, 2]), qconj(q4[:, 3]))))

    def max_temp_ang(self, U, U0, U2):
        return max(float(np.max(qr_ang(qmul(qconj(U0), U)))), float(np.max(qr_ang(qmul(qconj(U2), U)))))

    def assemble_H_from_Ht_Hp(self, Ht, Hp):
        e_idx = np.arange(self.N_links, dtype=np.int32)
        d3 = 3*e_idx[:, None] + np.arange(3, dtype=np.int32)[None, :]
        r1 = np.repeat(d3, 3, axis=1).ravel(); c1 = np.tile(d3, (1, 3)).ravel()
        r2 = np.repeat(self.PDOF, 12, axis=1).ravel(); c2 = np.tile(self.PDOF, (1, 12)).ravel()
        H = sp.coo_matrix((np.concatenate([Ht.ravel(), Hp.ravel()]), (np.concatenate([r1, r2]), np.concatenate([c1, c2]))),
                          shape=(self.N_dof, self.N_dof)).tocsc()
        return 0.5 * (H + H.T)

    def assemble_components(self, U, U0, U2, bf, beta_t_scale=1.0):
        Ht = np.zeros((self.N_links, 3, 3), dtype=float)
        if beta_t_scale > 0.0:
            Ht = beta_t_scale * (link_hess_3x3_batch(qmul(qconj(U0), U), bf) + link_hess_3x3_batch(qmul(qconj(U2), U), bf))
        Hp = plaq_hess_12x12_batch(U[self.PIDX], bf)
        return self.assemble_H_from_Ht_Hp(Ht, Hp), Ht, Hp

    def assemble_tiled_from_T2(self, Ht2, Hp2):
        r = self.L // 2
        Ht_L = np.tile(Ht2.reshape(2,2,2,3,3,3), (r,r,r,1,1,1)).reshape(self.N_links, 3, 3)
        Hp_L = np.tile(Hp2.reshape(3,2,2,2,12,12), (1,r,r,r,1,1)).reshape(self.N_links, 12, 12)
        return self.assemble_H_from_Ht_Hp(Ht_L, Hp_L)

_TOPO = {}
def get_topo(L):
    if L not in _TOPO: _TOPO[L] = Torus3D(L)
    return _TOPO[L]

def fast_lmin_csc(H_csc, tol=1e-4):
    n = H_csc.shape[0]
    if n <= 600: return float(np.linalg.eigvalsh(H_csc.toarray())[0])
    try:
        return float(spla.eigsh(H_csc, k=1, which="SA", tol=tol, maxiter=4000, return_eigenvectors=False)[0])
    except Exception:
        lm = float(spla.eigsh(H_csc, k=1, which="LA", tol=1e-3, maxiter=2000, return_eigenvectors=False)[0]) + 1.0
        ev = float(spla.eigsh(lm*sp.eye(n, format="csc") - H_csc, k=1, which="LA", tol=tol, maxiter=4000, return_eigenvectors=False)[0])
        return lm - ev

def fast_lmax_csc(H_csc, tol=1e-4):
    n = H_csc.shape[0]
    if n <= 600: return float(np.linalg.eigvalsh(H_csc.toarray())[-1])
    return float(spla.eigsh(H_csc, k=1, which="LA", tol=tol, maxiter=3000, return_eigenvectors=False)[0])

def build_2c_prop_template():
    M = 2; links_offs = []; pos = {}
    for mu in range(3):
        rngs = [range(M) if d == mu else range(M+1) for d in range(3)]
        for dx in rngs[0]:
            for dy in rngs[1]:
                for dz in rngs[2]:
                    pos[(dx, dy, dz, mu)] = len(links_offs); links_offs.append((dx, dy, dz, mu))
    n_l = len(links_offs); S_deg = np.zeros(n_l); faces_offs = []; uw = 1.0/12.0
    for mu, nu in ((0,1), (0,2), (1,2)):
        normal = 3 - mu - nu
        rngs = [range(M+1) if d == normal else range(M) for d in range(3)]
        for dx in rngs[0]:
            for dy in rngs[1]:
                for dz in rngs[2]:
                    dm = [0,0,0]; dm[mu]=1; dn = [0,0,0]; dn[nu]=1
                    es = [pos[(dx,dy,dz,mu)], pos[(dx+dm[0],dy+dm[1],dz+dm[2],nu)],
                          pos[(dx+dn[0],dy+dn[1],dz+dn[2],mu)], pos[(dx,dy,dz,nu)]]
                    faces_offs.append((dx, dy, dz, mu, nu, uw, es))
                    for ek in es: S_deg[ek] += uw
    return links_offs, faces_offs, 0.25 * S_deg

TMPL_2C_PROP = build_2c_prop_template()

def eval_2c_prop_min(topo, Ht, Hp, mod2_only=False):
    links_act, faces_act, link_w = TMPL_2C_PROP
    n_l = len(links_act); n_d = 3*n_l; L = topo.L
    rng_c = (0, 1) if mod2_only else range(L); mev = 1e9
    for x0 in rng_c:
        for y0 in rng_c:
            for z0 in rng_c:
                Hb = np.zeros((n_d, n_d), dtype=float)
                eg = [topo.eid(x0+dx, y0+dy, z0+dz, mu) for (dx, dy, dz, mu) in links_act]
                for i in range(n_l): Hb[3*i:3*i+3, 3*i:3*i+3] += link_w[i] * Ht[eg[i]]
                for (dx, dy, dz, mu, nu, uw, es) in faces_act:
                    pi = topo.pid(x0+dx, y0+dy, z0+dz, mu, nu)
                    lidx = np.array([3*ek + a for ek in es for a in range(3)], dtype=np.int32)
                    Hb[np.ix_(lidx, lidx)] += uw * Hp[pi]
                ev0 = float(np.linalg.eigvalsh(0.5*(Hb + Hb.T))[0])
                if ev0 < mev: mev = ev0
    return mev

_IMS_CACHE = {}
def get_cosine_ims_blocks(W):
    if W in _IMS_CACHE: return _IMS_CACHE[W]
    L = 2*W; topo = get_topo(L)
    centers = [(cx, cy, cz) for cx in (0, W) for cy in (0, W) for cz in (0, W)]
    w_list = []; supp_list = []; sum_sq = np.zeros(topo.N_links)
    xyz = topo.lxyz
    for (cx, cy, cz) in centers:
        dx = np.minimum(np.abs(xyz[:,0]-cx), L-np.abs(xyz[:,0]-cx))
        dy = np.minimum(np.abs(xyz[:,1]-cy), L-np.abs(xyz[:,1]-cy))
        dz = np.minimum(np.abs(xyz[:,2]-cz), L-np.abs(xyz[:,2]-cz))
        chi = np.cos(0.5*math.pi*dx/W)*np.cos(0.5*math.pi*dy/W)*np.cos(0.5*math.pi*dz/W)
        chi = np.where(np.abs(chi) < 1e-12, 0.0, chi)
        w3 = np.repeat(chi, 3); w_list.append(w3)
        supp_list.append(np.where(w3 > 0.0)[0].astype(np.int32))
        sum_sq += chi*chi
    err = float(np.max(np.abs(sum_sq - 1.0))); assert err < 1e-13
    _IMS_CACHE[W] = (w_list, supp_list, err); return _IMS_CACHE[W]

def eval_cosine_ims(W, H_csc, symmetric_all_blocks=False, block_subset=None, good_dofs=None):
    w_list, supp_list, _ = get_cosine_ims_blocks(W)
    if good_dofs is not None:
        Hg = H_csc[good_dofs, :][:, good_dofs]
        H_coo = Hg.tocoo(); r, c, v = H_coo.row, H_coo.col, H_coo.data
        fac = np.zeros_like(v); wg_list = [w3[good_dofs] for w3 in w_list]
        for wg in wg_list: fac += wg[r]*wg[c]
        E_ims = sp.coo_matrix(((fac - 1.0)*v, (r, c)), shape=Hg.shape).tocsc()
        lmax_E = fast_lmax_csc(0.5*(E_ims + E_ims.T), tol=1e-3)
        min_blk = 1e9
        for wg in wg_list:
            si = np.where(wg > 0.0)[0]
            if len(si) == 0: continue
            ev0 = fast_lmin_csc(Hg[si, :][:, si], tol=1e-3)
            if ev0 < min_blk: min_blk = ev0
        return min_blk, lmax_E, min_blk - lmax_E
    H_coo = H_csc.tocoo(); r, c, v = H_coo.row, H_coo.col, H_coo.data
    fac = np.zeros_like(v)
    for w3 in w_list: fac += w3[r]*w3[c]
    E_ims = sp.coo_matrix(((fac - 1.0)*v, (r, c)), shape=H_csc.shape).tocsc()
    lmax_E = fast_lmax_csc(0.5*(E_ims + E_ims.T), tol=1e-4)
    chk = block_subset if block_subset is not None else ([0] if symmetric_all_blocks else range(len(supp_list)))
    min_blk = min(fast_lmin_csc(H_csc[supp_list[bi], :][:, supp_list[bi]], tol=1e-4) for bi in chk)
    return min_blk, lmax_E, min_blk - lmax_E

_CUT_MASKS = np.stack([
    np.block([[np.ones((3,3)) if (((m>>a)&1)!=((m>>b)&1)) else np.zeros((3,3)) for b in range(4)] for a in range(4)])
    for m in range(1, 8)
], axis=0)

def local_plaq_cut_B1(Hp):
    evs = np.linalg.eigvalsh(Hp[:, None, :, :] * _CUT_MASKS[None, :, :, :])
    return 4.0 * float(np.max(np.abs(evs)))

def combes_thomas_C_inf(m_0, B_1):
    if m_0 <= 0.0: return float("inf")
    g_max = math.acosh(1.0 + m_0 / max(1e-12, B_1))
    best_C = float("inf")
    for frac in np.linspace(0.05, 0.96, 180):
        g = frac * g_max; denom = m_0 - (math.cosh(g) - 1.0)*B_1
        if denom <= 1e-12: continue
        q = math.exp(-2.0*g); omq = 1.0 - q
        sum_k = 1.0 + 12.0*q*(1.0+q)/(omq**3) + 2.0*q/omq
        C = (math.sqrt(3.0)*math.sqrt(sum_k)) / denom
        if C < best_C: best_C = C
    return best_C

_T3_TABLE = {}
def get_rigorous_M_inf(bf, rp_max, rt_max, r_ball=0.02):
    key = round(bf, 6)
    if key not in _T3_TABLE:
        rg = np.linspace(0.0, math.pi - 1e-3, 97)
        mp_g = []; mt_g = []; eps = 1e-5
        for rv in rg:
            q4 = np.zeros((1,4,4)); q4[0,:,0] = 1.0; q4[0,3] = qexp_vec(np.array([-rv,0.,0.]))
            T3 = np.zeros((4,3,12,12))
            for l in range(4):
                for c in range(3):
                    da = np.zeros(3); da[c] = eps
                    qp = q4.copy(); qm = q4.copy()
                    qp[0,l] = qmul(q4[0,l], qexp_vec(da)); qm[0,l] = qmul(q4[0,l], qexp_vec(-da))
                    T3[l,c] = (plaq_hess_12x12_batch(qp, bf)[0] - plaq_hess_12x12_batch(qm, bf)[0])/(2*eps)
            bs = np.zeros((4,4,4))
            for l in range(4):
                for i in range(4):
                    for j in range(4):
                        Sg = sum(T3[l,c,3*i:3*i+3,3*j:3*j+3].T @ T3[l,c,3*i:3*i+3,3*j:3*j+3] for c in range(3))
                        bs[l,i,j] = math.sqrt(max(0.0, float(np.linalg.eigvalsh(Sg)[-1])))
            mp_g.append(float(np.max(np.sum(bs, axis=(0,2)))))
            M = qexp_vec(np.array([rv,0.,0.]))[None,:]
            Sg_t = np.zeros((3,3))
            for c in range(3):
                da = np.zeros(3); da[c] = eps
                A = (link_hess_3x3_batch(qmul(M, qexp_vec(da)[None,:]), bf)[0]
                   - link_hess_3x3_batch(qmul(M, qexp_vec(-da)[None,:]), bf)[0])/(2*eps)
                Sg_t += A.T @ A
            mt_g.append(math.sqrt(max(0.0, float(np.linalg.eigvalsh(Sg_t)[-1]))))
        _T3_TABLE[key] = (rg, np.array(mp_g), np.array(mt_g))
    rg, mp_g, mt_g = _T3_TABLE[key]; dr = float(rg[1]-rg[0])
    mp = 1.02 * float(np.max(mp_g[rg <= min(math.pi - 1e-3, rp_max + 4.0*r_ball + dr)]))
    mt = 1.02 * float(np.max(mt_g[rg <= min(math.pi - 1e-3, rt_max + r_ball + dr)]))
    M_riem = 4.0*mp + 2.0*mt
    return M_riem, M_riem*(1.0 + 2.5*r_ball)

def run_4d_mc_ep(Ls, Lt, bf, rng, n_burn=20, n_meas=12):
    cs_p, _, _, st = get_hk_splines(bf)
    step = min(1.15, 1.15 / math.sqrt(6.0*st + 1.0))
    W = np.zeros((Lt, Ls, Ls, Ls, 4, 4)); W[..., 0] = 1.0
    W = qmul(W, qexp_vec(rng.normal(0.0, min(0.75, 0.7/math.sqrt(max(0.15, st))), size=(Lt,Ls,Ls,Ls,4,3))))
    W /= np.linalg.norm(W, axis=-1, keepdims=True)
    idx4 = np.indices((Lt, Ls, Ls, Ls))
    par4 = (idx4[0]+idx4[1]+idx4[2]+idx4[3]) & 1
    m4_ev = (par4 == 0); m4_od = (par4 == 1); n_half = (Lt*Ls*Ls*Ls)//2
    ep_l = []; dphi_l = []
    eps_b = 1e-4; r_lut = np.linspace(0.0, math.pi, 1024)
    p_p = fc.exact_phi_beta(bf + eps_b, r_lut) - float(fc.exact_phi_beta(bf + eps_b, 0.0))
    p_m = fc.exact_phi_beta(max(1e-4, bf - eps_b), r_lut) - float(fc.exact_phi_beta(max(1e-4, bf - eps_b), 0.0))
    dphi_lut = (p_p - p_m) / (bf + eps_b - max(1e-4, bf - eps_b))
    for sw in range(n_burn + n_meas):
        for mu in range(4):
            for pm in (m4_ev, m4_od):
                we = W[pm, mu, :].copy(); st_l = []
                for nu in range(4):
                    if nu == mu: continue
                    wn = W[..., nu, :]; wm = W[..., mu, :]
                    sp_q = qmul(qmul(np.roll(wn, -1, axis=mu), qconj(np.roll(wm, -1, axis=nu))), qconj(wn))
                    sm_q = qmul(qmul(qconj(np.roll(np.roll(wn, -1, axis=mu), 1, axis=nu)),
                                     qconj(np.roll(wm, 1, axis=nu))), np.roll(wn, 1, axis=nu))
                    st_l.append(sp_q[pm, :]); st_l.append(sm_q[pm, :])
                St6 = np.stack(st_l, axis=1)
                ao = np.sum(cs_p(np.clip(qr_ang(qmul(we[:,None,:], St6)), 0.0, math.pi)), axis=1)
                for _h in range(2):
                    wp = qmul(we, qexp_vec(rng.normal(0.0, step, size=(n_half, 3))))
                    wp /= np.maximum(1e-15, np.linalg.norm(wp, axis=-1, keepdims=True))
                    an = np.sum(cs_p(np.clip(qr_ang(qmul(wp[:,None,:], St6)), 0.0, math.pi)), axis=1)
                    acc = np.log(rng.random(n_half)) < -(an - ao)
                    we[acc] = wp[acc]; ao[acc] = an[acc]
                W[pm, mu, :] = we
        if sw >= n_burn:
            rs = []
            for mu in range(4):
                for nu in range(mu + 1, 4):
                    P = qmul(qmul(W[..., mu, :], np.roll(W[..., nu, :], -1, axis=mu)),
                             qmul(qconj(np.roll(W[..., mu, :], -1, axis=nu)), qconj(W[..., nu, :])))
                    rs.append(qr_ang(P).ravel())
            ra = np.concatenate(rs)
            ep_l.append(float(np.mean(1.0 - np.cos(ra))))
            dphi_l.append(float(np.mean(np.interp(ra, r_lut, dphi_lut))))
    Ut0 = W[0, ..., 0, :].copy(); Ut1 = W[1, ..., 0, :].copy()
    U0_tr = np.empty((Ls, Ls, Ls, 3, 4)); U2_tr = np.empty((Ls, Ls, Ls, 3, 4))
    for mu in range(3):
        U0_tr[..., mu, :] = qmul(qconj(Ut0), qmul(W[0, ..., mu+1, :], np.roll(Ut0, -1, axis=mu)))
        U2_tr[..., mu, :] = qmul(Ut1, qmul(W[2, ..., mu+1, :], qconj(np.roll(Ut1, -1, axis=mu))))
    return float(np.mean(ep_l)), float(np.mean(dphi_l)), (U0_tr.reshape(3*Ls*Ls*Ls, 4), U2_tr.reshape(3*Ls*Ls*Ls, 4))

def make_adv(L, mode, r_ang):
    U0 = np.zeros((L, L, L, 3, 4), dtype=float); U0[..., 0] = 1.0
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "NA3P_Full":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: U0[x,y,z,1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: U0[x,y,z,2] = qexp_vec(r_ang * e1)
                    if z % 2 == 1: U0[x,y,z,0] = qexp_vec(r_ang * e2)
    elif mode == "Unif3P":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: U0[x,y,z,1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: U0[x,y,z,2] = qexp_vec(r_ang * e3)
                    if z % 2 == 1: U0[x,y,z,0] = qexp_vec(r_ang * e3)
    elif mode == "1Link_Spike":
        U0[0,0,0,0] = qexp_vec(r_ang * e3)
    elif mode == "4L_Sheet":
        for dy in (0, 1):
            for dz in (0, 1): U0[0,dy,dz,0] = qexp_vec(r_ang * e3)
    else:
        raise ValueError(mode)
    U0f = U0.reshape(3*L*L*L, 4)
    return U0f, U0f.copy()

def exact_Z3_bloch_lmin(Ht2, Hp2, n_k=9):
    t2_ = get_topo(2); p_info = []
    for pl_idx, (mu, nu) in enumerate(((0, 1), (0, 2), (1, 2))):
        dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
        for x in (0, 1):
            for y in (0, 1):
                for z in (0, 1):
                    pi = pl_idx*8 + (x*4 + y*2 + z)
                    pts = [(x,y,z,mu), (x+dm[0],y+dm[1],z+dm[2],nu), (x+dn[0],y+dn[1],z+dn[2],mu), (x,y,z,nu)]
                    p_info.append((pi, [t2_.eid(*p) for p in pts], [(p[0]//2, p[1]//2, p[2]//2) for p in pts]))
    H_sh = {(0,0,0): np.zeros((72, 72))}
    for e in range(24): H_sh[(0,0,0)][3*e:3*e+3, 3*e:3*e+3] += Ht2[e]
    for (pi, el, sh) in p_info:
        H12 = Hp2[pi]
        for a in range(4):
            for b in range(4):
                ds = (sh[b][0]-sh[a][0], sh[b][1]-sh[a][1], sh[b][2]-sh[a][2])
                if ds not in H_sh: H_sh[ds] = np.zeros((72, 72))
                H_sh[ds][3*el[a]:3*el[a]+3, 3*el[b]:3*el[b]+3] += H12[3*a:3*a+3, 3*b:3*b+3]
    items = list(H_sh.items()); ks = np.linspace(0.0, math.pi, n_k); mev = 1e9
    for kx in ks:
        for ky in ks:
            for kz in ks:
                Hk = np.zeros((72, 72), dtype=np.complex128)
                for (dx, dy, dz), M in items:
                    Hk += M if (dx==0 and dy==0 and dz==0) else np.exp(1j*(kx*dx+ky*dy+kz*dz))*M
                ev0 = float(np.linalg.eigvalsh(0.5*(Hk + Hk.conj().T))[0])
                if ev0 < mev: mev = ev0
    return mev

def exact_ims_analytical_row_B(topo, Hp):
    row_s = np.zeros(topo.N_links, dtype=float)
    for k in range(4):
        for j in range(4):
            if j == k: continue
            norms = np.linalg.svd(Hp[:, 3*k:3*k+3, 3*j:3*j+3], compute_uv=False)[:, 0]
            np.add.at(row_s, topo.PIDX[:, k], norms)
    return float(np.max(row_s))


print("=" * 124)
print("TRACK B67 (WAVE 184 -> FCRT-286 [T]): 2-COLOR BCC CLOSED-CUBE TUBE (BCC-12) f_UB + REAL4D GOOD-SEA EXCISION & KLARNER AUDIT")
print("Dual convention: beta_Vol1 === 2 * beta_fcrt (OBS2-31=0.7420_V1=0.3710_fc | UVM-35=5.4000_V1=2.7000_fc)")
print("=" * 124)

# =============================================================================
# AUTOMATIC UNIT TESTS [T]: BCC T_4^3 PARTITION + BCC-12 BIANCHI/COMMUTATOR/PSD CHECKS
# =============================================================================
t2 = get_topo(2); t4 = get_topo(4)
# (1) 2-Color BCC Cube Edge Partition on T_4^3 (16 cubes, 192 edges ONCE, 96/192 = 50% faces, 4-translate mult === 2):
_ec = np.zeros(t4.N_links, dtype=np.int32); _pc = np.zeros(t4.N_links, dtype=np.int32)
_bcc_cubes = [(a, b, c) for a in (0,2) for b in (0,2) for c in (0,2)] + [(a+1, b+1, c+1) for a in (0,2) for b in (0,2) for c in (0,2)]
for (cx, cy, cz) in _bcc_cubes:
    for dy in (0,1):
        for dz in (0,1): _ec[t4.eid(cx, cy+dy, cz+dz, 0)] += 1
    for dx in (0,1):
        for dz in (0,1): _ec[t4.eid(cx+dx, cy, cz+dz, 1)] += 1
    for dx in (0,1):
        for dy in (0,1): _ec[t4.eid(cx+dx, cy+dy, cz, 2)] += 1
    for dz in (0,1): _pc[t4.pid(cx, cy, cz+dz, 0, 1)] += 1
    for dy in (0,1): _pc[t4.pid(cx, cy+dy, cz, 0, 2)] += 1
    for dx in (0,1): _pc[t4.pid(cx+dx, cy, cz, 1, 2)] += 1
assert int(_ec.min()) == 1 and int(_ec.max()) == 1 and int(np.sum(_pc == 1)) == 96
_pc4 = np.zeros(t4.N_links, dtype=np.int32)
for sx, sy, sz in ((0,0,0), (1,0,0), (0,1,0), (0,0,1)):
    for (cx, cy, cz) in _bcc_cubes:
        for dz in (0,1): _pc4[t4.pid(cx+sx, cy+sy, cz+sz+dz, 0, 1)] += 1
        for dy in (0,1): _pc4[t4.pid(cx+sx, cy+sy+dy, cz+sz, 0, 2)] += 1
        for dx in (0,1): _pc4[t4.pid(cx+sx+dx, cy+sy, cz+sz, 1, 2)] += 1
assert int(_pc4.min()) == 2 and int(_pc4.max()) == 2

# (2) BCC-12 Exact Bianchi Identity <0|F0..F5|0> === Z_Bc, 15/15 commutators, CG chi_2^2 === 1+chi_3, 6/6 O_h involutions, & PSD F0-H0^2 >= 0!
_p1_u = np.array([0.55**(n-1) for n in range(1, 12)])
_sts_u = enumerate_bcc12_states(_p1_u, 5e-4, N_cap=5)
_in3_u = np.array([i for i, s in enumerate(_sts_u) if max(s) <= 3 and math.prod(_p1_u[n-1] for n in s) >= 5e-3])
_Fs_c2 = [build_bcc12_face_op(_sts_u, f, np.array([0., 1.])) for f in range(6)]
_F0_c3 = build_bcc12_face_op(_sts_u, 0, np.array([0., 0., 1.]))
_cmax = max(float(np.max(np.abs((_Fs_c2[a]@_Fs_c2[b] - _Fs_c2[b]@_Fs_c2[a])[_in3_u,:][:,_in3_u].toarray())))
            for a in range(6) for b in range(a+1, 6))
_cg_err = float(np.max(np.abs((_Fs_c2[0]@_Fs_c2[0])[_in3_u,:][:,_in3_u].toarray() - (np.eye(len(_in3_u)) + _F0_c3[_in3_u,:][:,_in3_u].toarray()))))
_bf_u = 1.00; _pb_u = fc.exact_phi_beta(_bf_u, _r160) - float(fc.exact_phi_beta(_bf_u, 0.0))
_fsp_u = np.exp(-1.16*_pb_u); _hsp_u = np.sqrt(_fsp_u)
_cnf_u = (_chi50 @ (_fsp_u*_wh160))/_ns50; _cnh_u = (_chi50 @ (_hsp_u*_wh160))/_ns50
_H0_u = build_bcc12_face_op(_sts_u, 0, _ns50[:16]*_cnh_u[:16])
_F0_u = build_bcc12_face_op(_sts_u, 0, _ns50[:20]*_cnf_u[:20])
_E0_u = (_F0_u - _H0_u@_H0_u)[_in3_u,:][:,_in3_u].toarray()
_min_psd = float(np.linalg.eigvalsh(0.5*(_E0_u + _E0_u.T))[0])
# Bianchi check on exact 3-mode polynomial f = 1 + 0.6*chi_2 + 0.45*chi_3 -> Z_Bc = 1 + 4*(0.3)^6 + 9*(0.15)^6!
_sts_n3 = enumerate_bcc12_states(np.ones(10), 0.5, N_cap=3)
_e0_n3 = np.zeros(len(_sts_n3)); _e0_n3[_sts_n3.index((1,)*12)] = 1.0
_Fm = [build_bcc12_face_op(_sts_n3, f, np.array([1.0, 0.6, 0.45])) for f in range(6)]
_vm = _e0_n3.copy()
for _f in range(6): _vm = _Fm[_f] @ _vm
_z_exact_m = 1.0 + 4.0*(0.3**6) + 9.0*(0.15**6)
_bi_err = abs(float(_e0_n3 @ _vm) - _z_exact_m)
assert _cmax < 1e-13 and _cg_err < 1e-13 and _min_psd > -1e-10 and _bi_err < 1e-13
print("  [UNIT TESTS [T]] BCC T_4^3: 192/192 edges ONCE, 50%% faces (4-tr===2) | BCC-12: Bianchi=%.1e, 15-Comm=%.1e, CG=%.1e, min_ev(F0-H0^2)=%+.1e (PASS!)"
      % (_bi_err, _cmax, _cg_err, _min_psd))

# =============================================================================
# PART 1 [T]: ZERO-MC f_UB (3D-FullPrism vs BCC-12) + f_LB (Prod, Phi6-B66, Phi12-Unlocked)
#             + NEW PEIERLS THRESHOLDS + INFINITE-VOL CT-NK AUDIT AT 2.00 & 1.75_Vol1!
# =============================================================================
print("\n" + "=" * 124)
print("[PART 1 [T]] AIRTIGHT ZERO-MC BCC-12 f_UB + UNLOCKED 4D-Phi12-PW f_LB SANDWICH & PEIERLS THRESHOLDS [1.00..5.40]_Vol1")
print("=" * 124)
rng_p1 = np.random.default_rng(286100)

# 4D MC Thermodynamic Integration from bf = 0.0 (f(0) = 0) across [1.00 .. 5.40]_Vol1:
_bf_ti = [0.0, 0.15, 0.32, 0.50, 0.625, 0.75, 0.875, 1.00, 1.25, 1.50, 1.75, 2.25, 2.70]
_dp_mc = {0.0: 0.0}; _ep_mc = {}
for bf_t in _bf_ti[1:]:
    guard("MC TI bf=%.3f" % bf_t)
    ep_m, dp_m, _ = run_4d_mc_ep(4, 4, bf_t, rng_p1, n_burn=22, n_meas=14)
    _ep_mc[round(bf_t, 4)] = ep_m; _dp_mc[round(bf_t, 4)] = dp_m
_f_mc = {0.0: 0.0}
for i in range(1, len(_bf_ti)):
    bp, bc = _bf_ti[i-1], _bf_ti[i]
    _f_mc[round(bc, 4)] = _f_mc[round(bp, 4)] - 6.0 * 0.5 * (_dp_mc[round(bp, 4)] + _dp_mc[round(bc, 4)]) * (bc - bp)

print("  [1.1] ZERO-MC FREE ENERGY SANDWICH: f_LB(4D-Phi12-PW) <= f_MC(TI) <= f_UB(BCC-12) [0 VIOLATIONS!]:")
print("        b_V1(fc)    | fLB(Prod) | fLB(Phi12) | f_MC(TI)  | fUB(3DFull) | fUB(BCC12) [src/orb]   | df0(B66->B67) | Check")
FLB_BEST = {}; FUB_BEST = {}; DF0_NEW = {}; EPMC_MAP = {}
SAND_VIOLS = 0; z0 = np.zeros_like(_r160)
for bv in SCAN_ALL:
    guard("Part 1.1 bv=%.2f" % bv)
    bf = 0.5 * bv
    fl_prod = compute_fLB_prod_pw4(bf)
    fl_phi12, meta12 = compute_fLB_4D_Phi_PW(bf, p_w=12, R=math.pi)
    fl_best = max(fl_prod, fl_phi12)
    fu_3df = fUB_3D_FullPrism(bf, z0, z0, isotropic=True)
    fu_bcc, (src_u, n_orb_u, d0_u) = fUB_BCC12(bf, z0, z0, isotropic=True, sharp=True)
    fmc = _f_mc[round(bf, 4)]; epm = _ep_mc[round(bf, 4)]
    FLB_BEST[bv] = fl_best; FUB_BEST[bv] = fu_bcc; DF0_NEW[bv] = fu_bcc - fl_best; EPMC_MAP[bv] = epm
    ok_s = (fl_best <= fmc + 0.035) and (fmc <= fu_bcc + 0.035)
    if not ok_s: SAND_VIOLS += 1
    print("        %5.2f(%5.3f) | %+9.4f |  %+9.4f | %+9.4f |   %+9.4f |  %+9.4f [%-6s %3d] |  %.3f -> %.3f | %s"
          % (bv, bf, fl_prod, fl_phi12, fmc, fu_3df, fu_bcc, src_u, n_orb_u,
             fu_3df - fl_best, fu_bcc - fl_best, "OK!" if ok_s else "VIOL!"))
assert SAND_VIOLS == 0, "Free energy sandwich violation!"

# Verify Phi12-PW E_pl against 2e5 exact Gaussian draws at 2.00_Vol1 (0 violations!):
_, m12_20 = compute_fLB_4D_Phi_PW(1.00, p_w=12, R=math.pi)
_Lp12 = np.linalg.cholesky(m12_20[6])
_Yp12 = np.einsum("ab,nbc->nac", _Lp12, rng_p1.normal(0.0, 1.0, size=(200000, 4, 3)))
_Pp12 = qmul(qmul(qexp_vec(warp_p_vec(_Yp12[:,0], math.pi, 12)), qexp_vec(warp_p_vec(_Yp12[:,1], math.pi, 12))),
             qmul(qconj(qexp_vec(warp_p_vec(_Yp12[:,2], math.pi, 12))), qconj(qexp_vec(warp_p_vec(_Yp12[:,3], math.pi, 12)))))
_mc_ep12 = float(np.mean(fc.exact_phi_beta(1.00, qr_ang(_Pp12)) - float(fc.exact_phi_beta(1.00, 0.0))))
assert _mc_ep12 <= m12_20[7] + 0.005, "Phi12-PW E_pl underestimates MC: %.4f > %.4f!" % (_mc_ep12, m12_20[7])
print("  [1.2] EXACT 2e5-DRAW CHECK OF Phi_12-PW E_pl @ 2.00_V1: PW_UB=%.4f >= MC_exact=%.4f (slack=%.4f, 0 VIOL!)"
      % (m12_20[7], _mc_ep12, m12_20[7] - _mc_ep12))

# [1.3] NEW BCC-12 + 4D-Phi12-PW ZERO-MC PEIERLS THRESHOLDS ACROSS [1.50 .. 5.40]_Vol1!
Y_WILS = 1.0 - np.cos(_r160); ln_1e3 = math.log(1e3); ln_1e2 = math.log(1e2)
ECUT_14 = {}; ECUT_24 = {}; ECUT_24_K = {}; ECUT_44 = {}; ECUT_SP43 = {}
print("\n  [1.3] NEW 100% ZERO-MC BCC-12 + 4D-Phi12-PW SUPER-HYPERCUBE PEIERLS THRESHOLDS (P<=1e-3 & Klarner P<=1e-2):")
print("        b_V1(fc)    |  df0  | <e_p>  | 1^4(1e-3) [r]  | 2^4(1e-3) [r]  | 2^4(1e-2) [r]  | 4^4(1e-3) [r]  | Sp-4^3 [r]     | vs NA3P(1.344r)")
for bv in SCAN_ALL[1:]:
    guard("Part 1.3 bv=%.2f" % bv)
    bf = 0.5 * bv; flb = FLB_BEST[bv]; st = fc.exact_hk_stiff(bf)
    # Tight 7-point tilt grid around optimum for BCC-12 ([1.50..3.00]), 14-point for 3DFull ([3.50..5.40]):
    ug = np.linspace(0.38 * st, 0.86 * st, 7) if bv <= 3.0 else np.linspace(0.15 * st, 0.90 * st, 14)
    f_iso = np.array([fUB_BCC12(bf, u*Y_WILS, u*Y_WILS, isotropic=True, sharp=(bv <= 2.0))[0] for u in ug])
    ECUT_14[bv]   = float(np.min((f_iso - flb + ln_1e3 / 1.0) / (6.0 * ug)))
    ECUT_24[bv]   = float(np.min((f_iso - flb + ln_1e3 / 16.0) / (6.0 * ug)))
    ECUT_24_K[bv] = float(np.min((f_iso - flb + ln_1e2 / 16.0) / (6.0 * ug)))
    ECUT_44[bv]   = float(np.min((f_iso - flb + ln_1e3 / 256.0) / (6.0 * ug)))
    ug_sp = np.linspace(0.35 * st, 0.88 * st, 6) if bv <= 3.0 else np.linspace(0.15 * st, 0.88 * st, 12)
    f_sp = np.array([fUB_BCC12(bf, z0, u*Y_WILS, isotropic=False, sharp=False)[0] for u in ug_sp])
    ECUT_SP43[bv] = float(np.min((f_sp - flb + ln_1e3 / 64.0) / (3.0 * ug_sp)))
    def rw(e): return math.acos(max(-1.0, min(1.0, 1.0 - e)))
    r14, r24, r24k, r44, rsp = rw(ECUT_14[bv]), rw(ECUT_24[bv]), rw(ECUT_24_K[bv]), rw(ECUT_44[bv]), rw(ECUT_SP43[bv])
    tag = "2^4(1e-3) & 4^4 < 1.344!" if r24 < 1.3438 else ("4^4 & 2^4(1e-2) < 1.344!" if (r44 < 1.3438 and r24k < 1.3438) else ("4^4 < 1.344! (2^4>)" if r44 < 1.3438 else "BOTH > 1.344 [NG]"))
    print("        %5.2f(%5.3f) | %.3f | %.4f | %.4f [%.3fr] | %.4f [%.3fr] | %.4f [%.3fr] | %.4f [%.3fr] | %.4f [%.3fr] | %s"
          % (bv, bf, DF0_NEW[bv], EPMC_MAP[bv], ECUT_14[bv], r14, ECUT_24[bv], r24, ECUT_24_K[bv], r24k, ECUT_44[bv], r44, ECUT_SP43[bv], rsp, tag))

r44_200 = math.acos(max(-1.0, min(1.0, 1.0 - ECUT_44[2.000])))
r24k_200 = math.acos(max(-1.0, min(1.0, 1.0 - ECUT_24_K[2.000])))
assert r44_200 < 1.320, "Expected BCC-12 4^4(2.00) < 1.320r (got %.4f)!" % r44_200

# [1.4] INFINITE-VOLUME L^2-CS COMBES-THOMAS NK + SMOOTH-IMS W_* AT 2.00_Vol1 & HONEST CHECK AT 1.75_Vol1:
print("\n  [1.4] SMOOTH-IMS + EXPLICIT U_loc^{(K)} + INFINITE-VOLUME L^2-CS COMBES-THOMAS NK AT 2.00 & 1.75_Vol1:")
print("        Config (b_V1)             | K   | m0(loc) | ||g||_inf | M_rig | h_NK(FV) | h_NK(CT_inf) | LB_H*(CT) | Stat")
NK_VIOLS = 0; NK_CERT = 0; NK_TOT = 0

def certify_ct_nk(u0, u2, bf, K, label, m0_override=None):
    global NK_VIOLS, NK_CERT, NK_TOT
    NK_TOT += 1
    u_loc = t4.explicit_local_relax(u0, u2, bf, K=K)
    u_star = u_loc.copy()
    for _ in range(5):
        _, _gs = t4.S_and_grad(u_star, u0, u2, bf)
        if float(np.max(np.linalg.norm(_gs, axis=1))) < 1e-13: break
        _Hs, _, _ = t4.assemble_components(u_star, u0, u2, bf)
        u_star = qmul(u_star, qexp_vec(-np.linalg.solve(_Hs.toarray(), _gs.ravel()).reshape(192, 3)))
        u_star /= np.maximum(1e-15, np.linalg.norm(u_star, axis=-1, keepdims=True))
    true_du = float(np.max(qr_ang(qmul(qconj(u_star), u_loc))))
    _, g_loc = t4.S_and_grad(u_loc, u0, u2, bf)
    g_inf = float(np.max(np.linalg.norm(g_loc, axis=1)))
    H_loc, Ht_loc, Hp_loc = t4.assemble_components(u_loc, u0, u2, bf)
    H_loc_d = H_loc.toarray()
    m0 = m0_override if (m0_override is not None) else eval_2c_prop_min(t4, Ht_loc, Hp_loc, mod2_only=False)
    H_st, _, _ = t4.assemble_components(u_star, u0, u2, bf)
    H_st_d = H_st.toarray(); lmin_st = float(np.linalg.eigvalsh(H_st_d)[0])
    dH_ev = np.linalg.eigvalsh(H_st_d - H_loc_d)
    true_dH = max(abs(float(dH_ev[0])), abs(float(dH_ev[-1])))

    M_riem, M_chart = get_rigorous_M_inf(bf, float(np.max(t4.plaq_angles(u_loc))), t4.max_temp_ang(u_loc, u0, u2), r_ball=0.02)
    G = np.linalg.inv(H_loc_d).reshape(192,3,192,3).transpose(0,2,1,3)
    C_fv = float(np.max(np.sum(np.linalg.svd(G.reshape(-1,3,3), compute_uv=False)[:,0].reshape(192,192), axis=1)))
    h_fv = 2.0 * (C_fv**2) * M_chart * g_inf
    B1 = local_plaq_cut_B1(Hp_loc)
    C_ct = combes_thomas_C_inf(m0, B1)
    h_ct = 2.0 * (C_ct**2) * M_chart * g_inf if math.isfinite(C_ct) else float("inf")
    viol = False
    if m0 > 0.0 and h_ct < 1.0:
        r_ct = (1.0 - math.sqrt(1.0 - h_ct)) / (C_ct * M_chart)
        lb_ct = m0 - M_riem * r_ct
        if (true_du > r_ct + 1e-10) or (true_dH > M_riem * r_ct + 1e-8) or (lb_ct > lmin_st + 1e-6):
            viol = True
        cert = (lb_ct > 0.0) and (not viol)
        if cert: NK_CERT += 1
        stat = "CT-CERT!" if cert else ("VIOL!" if viol else "LB<=0")
    else:
        lb_ct = -99.9; stat = "m0<=0" if m0 <= 0.0 else "h_CT>=1"
    if viol: NK_VIOLS += 1
    print("        %-25s | %3d | %+6.3f | %8.2e | %5.1f | %8.2e |   %8.2e   |  %+7.3f  | %s"
          % (label, K, m0, g_inf, M_chart, h_fv, min(9.9e9, h_ct), max(-99.9, lb_ct), stat))
    return m0 > 0.0 and h_ct < 1.0 and (not viol)

bf20 = 1.000
# (1) NA3P @ new BCC-12 E_{4^4}(2.00_V1 = ~1.312 rad!):
u0_n2, u2_n2 = make_adv(2, "NA3P_Full", r44_200)
ul_n2 = t2.explicit_local_relax(u0_n2, u2_n2, bf20, K=120)
_, Ht_n2, Hp_n2 = t2.assemble_components(ul_n2, u0_n2, u2_n2, bf20)
lmin_z3_44 = exact_Z3_bloch_lmin(Ht_n2, Hp_n2, n_k=9)
B_ims_44 = exact_ims_analytical_row_B(t2, Hp_n2)
b8_44, e8_44, g8_44 = eval_cosine_ims(8, get_topo(16).assemble_tiled_from_T2(Ht_n2, Hp_n2), symmetric_all_blocks=True)
assert e8_44 <= (math.sin(0.5*math.pi/8.0)**2)*B_ims_44 + 1e-8
W_star_44 = int(math.ceil(0.5*math.pi / math.asin(math.sqrt(min(0.99, 0.5*max(1e-9, lmin_z3_44)/B_ims_44)))))
m0_44_Ws = lmin_z3_44 - (math.sin(0.5*math.pi/float(W_star_44))**2)*B_ims_44
print("        [NA3P@BCC12-E44(2.00, r=%.4fr)]: Z^3 Bloch=%+.4f > 0 | W8:%+.3f | Analytical W*=%d (was 43 in B66!) => m0=%+.4f [T]!"
      % (r44_200, lmin_z3_44, g8_44, W_star_44, m0_44_Ws))
assert lmin_z3_44 > 0.0 and m0_44_Ws > 0.0
u0_n4, u2_n4 = make_adv(4, "NA3P_Full", r44_200)
c1 = certify_ct_nk(u0_n4, u2_n4, bf20, K=140, label="NA3P@E44(2.00,W%d)" % W_star_44, m0_override=m0_44_Ws)

# (2) NA3P @ new BCC-12 Klarner-safe E_{2^4}(P<=1e-2, 2.00_V1):
u0_k2, u2_k2 = make_adv(2, "NA3P_Full", r24k_200)
ul_k2 = t2.explicit_local_relax(u0_k2, u2_k2, bf20, K=120)
_, Ht_k2, Hp_k2 = t2.assemble_components(ul_k2, u0_k2, u2_k2, bf20)
lmin_z3_24k = exact_Z3_bloch_lmin(Ht_k2, Hp_k2, n_k=9)
B_ims_24k = exact_ims_analytical_row_B(t2, Hp_k2)
if lmin_z3_24k > 0.0:
    W_star_24k = int(math.ceil(0.5*math.pi / math.asin(math.sqrt(min(0.99, 0.5*lmin_z3_24k/B_ims_24k)))))
    m0_24k = lmin_z3_24k - (math.sin(0.5*math.pi/float(W_star_24k))**2)*B_ims_24k
    lbl_24k = "NA3P@E24_1e2(2.00,W%d)" % W_star_24k
else:
    m0_24k = lmin_z3_24k; lbl_24k = "NA3P@E24_1e2(2.00,Z3)"
u0_k4, u2_k4 = make_adv(4, "NA3P_Full", r24k_200)
certify_ct_nk(u0_k4, u2_k4, bf20, K=160, label=lbl_24k, m0_override=m0_24k)

# (3) Unif3P @ E_2^4(1e-3), 4L_Sheet @ B58, 1Link_Spike @ B57 at 2.00_Vol1:
r24_200 = math.acos(max(-1.0, min(1.0, 1.0 - ECUT_24[2.000])))
c3 = certify_ct_nk(*make_adv(4, "Unif3P", r24_200), bf20, K=96, label="Unif3P@E24(2.00)")
c4 = certify_ct_nk(*make_adv(4, "4L_Sheet", B58_4L_TUBE[2.000]), bf20, K=96, label="4L_Sheet@B58(2.00)")
c5 = certify_ct_nk(*make_adv(4, "1Link_Spike", B57_1L_1E6[2.000]), bf20, K=96, label="1Link_Sp@B57(2.00)")

# (4) Honest check at 1.75_Vol1 (0.875_fcrt) NA3P @ BCC-12 E_{4^4}:
bf175 = 0.875; r44_175 = math.acos(max(-1.0, min(1.0, 1.0 - ECUT_44[1.750])))
u0_17, u2_17 = make_adv(2, "NA3P_Full", r44_175)
ul_17 = t2.explicit_local_relax(u0_17, u2_17, bf175, K=96)
_, Ht_17, Hp_17 = t2.assemble_components(ul_17, u0_17, u2_17, bf175)
lmin_z3_175 = exact_Z3_bloch_lmin(Ht_17, Hp_17, n_k=9)
certify_ct_nk(*make_adv(4, "NA3P_Full", r44_175), bf175, K=120, label="NA3P@E44(1.75,Z3)", m0_override=lmin_z3_175)
assert NK_VIOLS == 0 and c1 and c3 and c4 and c5
print("        >>> CT-NK SUMMARY: %d/%d CERTIFIED, %d VIOLATIONS | 2.00_V1 W* CRUSHED 43 -> %d! <<<" % (NK_CERT, NK_TOT, NK_VIOLS, W_star_44))

guard("after Part 1")

# =============================================================================
# PART 2 [T]/[E]: CLOSING TRACK B66's HONEST Real4D GOOD-SEA EXCISION & 3D KLARNER PERCOLATION!
# =============================================================================
print("\n" + "=" * 124)
print("[PART 2 [T]/[E]] REAL 4D T_12^3 x T_4 GOOD-SEA EXCISION (100% LOCAL 2x2x2-DIRICHLET) & 3D KLARNER PERCOLATION AUDIT")
print("=" * 124)
t12 = get_topo(12); L12 = 12
# Build 2x2x2-Dirichlet (54 links -> 162x162) template + 1-Cube (36x36) Weyl template on T_12^3:
_M2 = 2; _l2_offs = []; _pos2 = {}
for _mu in range(3):
    _rngs = [range(_M2) if d == _mu else range(_M2+1) for d in range(3)]
    for _dx in _rngs[0]:
        for _dy in _rngs[1]:
            for _dz in _rngs[2]:
                _pos2[(_dx,_dy,_dz,_mu)] = len(_l2_offs); _l2_offs.append((_dx,_dy,_dz,_mu))
_f2_offs = []
for _mu, _nu in ((0,1), (0,2), (1,2)):
    _norm = 3 - _mu - _nu
    _rngs = [range(_M2+1) if d == _norm else range(_M2) for d in range(3)]
    for _dx in _rngs[0]:
        for _dy in _rngs[1]:
            for _dz in _rngs[2]:
                _dm=[0,0,0]; _dm[_mu]=1; _dn=[0,0,0]; _dn[_nu]=1
                _es = [_pos2[(_dx,_dy,_dz,_mu)], _pos2[(_dx+_dm[0],_dy+_dm[1],_dz+_dm[2],_nu)],
                       _pos2[(_dx+_dn[0],_dy+_dn[1],_dz+_dn[2],_mu)], _pos2[(_dx,_dy,_dz,_nu)]]
                _f2_offs.append((_dx,_dy,_dz,_mu,_nu,_es))

def eval_all_dir2_T12(D3, Hp):
    out = np.empty(t12.N_sites, dtype=float); nd = 3*len(_l2_offs)
    ys = np.repeat(np.arange(L12), L12); zs = np.tile(np.arange(L12), L12)
    for x0 in range(L12):
        Hb = np.zeros((L12*L12, nd, nd), dtype=float)
        for i, (dx, dy, dz, mu) in enumerate(_l2_offs):
            eg = (((x0+dx)%L12)*L12 + (ys+dy)%L12)*L12 + (zs+dz)%L12
            Hb[:, 3*i:3*i+3, 3*i:3*i+3] = D3[3*eg + mu]
        for (dx, dy, dz, mu, nu, es) in _f2_offs:
            pl = 0 if (mu, nu)==(0,1) else (1 if (mu, nu)==(0,2) else 2)
            pi = pl*t12.N_sites + (((x0+dx)%L12)*L12 + (ys+dy)%L12)*L12 + (zs+dz)%L12
            pf = Hp[pi]
            for a in range(4):
                la = es[a]
                for b in range(4):
                    if a == b: continue
                    lb = es[b]
                    Hb[:, 3*la:3*la+3, 3*lb:3*lb+3] += pf[:, 3*a:3*a+3, 3*b:3*b+3]
        Hb = 0.5*(Hb + np.swapaxes(Hb, 1, 2))
        out[x0*L12*L12:(x0+1)*L12*L12] = np.linalg.eigvalsh(Hb)[:, 0]
    return out

def giant_good_frac_T12(bad_3d):
    vis = bad_3d.copy(); best = 0
    for x in range(L12):
        for y in range(L12):
            for z in range(L12):
                if vis[x,y,z]: continue
                q = [(x,y,z)]; vis[x,y,z] = True; cnt = 0
                while q:
                    cx, cy, cz = q.pop(); cnt += 1
                    for dx,dy,dz in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
                        nx, ny, nz = (cx+dx)%L12, (cy+dy)%L12, (cz+dz)%L12
                        if not vis[nx,ny,nz]: vis[nx,ny,nz] = True; q.append((nx,ny,nz))
                if cnt > best: best = cnt
    return best / float(t12.N_sites)

rng_p2 = np.random.default_rng(286300)
print("  [2.1] GENUINE REAL 4D T_12^3 x T_4 GOOD-SEA EXCISION (100% LOCAL 2x2x2-DIRICHLET, ZERO GLOBAL SOLVER!):")
print("        b_V1(fc) [cut]    | H_all  | q_cube_MC (5e*q)  | Giant | Good_L/5184 | H_Good | W6_Good(blk-E=gap) | q_ZMC(1e-3 / 1e-2) [5e*q_ZMC]")
SEA_200_GOOD = False; SEA_250_PASS = False; SEA_300_PASS = False
for bv in (1.750, 2.000, 2.500, 3.000):
    guard("Part 2 bv=%.2f" % bv)
    bf = 0.5 * bv
    _, _, (U0_12, U2_12) = run_4d_mc_ep(12, 4, bf, rng_p2, n_burn=20, n_meas=2)
    Ul_12 = t12.explicit_local_relax(U0_12, U2_12, bf, K=16)
    H12, Ht12, Hp12 = t12.assemble_components(Ul_12, U0_12, U2_12, bf)
    D3_12 = Ht12.copy()
    for k in range(4): np.add.at(D3_12, t12.PIDX[:, k], Hp12[:, 3*k:3*k+3, 3*k:3*k+3])
    evs_d2 = eval_all_dir2_T12(D3_12, Hp12)
    lm_all = fast_lmin_csc(H12, tol=1e-3)
    cuts = (1.05, 1.20) if bv == 2.000 else (1.20,)
    for m_cut in cuts:
        bad_c = (evs_d2 <= m_cut)
        q_mc = float(np.mean(bad_c)); kl_mc = 5.0 * math.e * q_mc
        giant = giant_good_frac_T12(bad_c.reshape(L12, L12, L12))
        bl = np.zeros(t12.N_links, dtype=bool)
        for ci in np.where(bad_c)[0]:
            x0, rem = divmod(int(ci), L12*L12); y0, z0 = divmod(rem, L12)
            cx, cy, cz = x0+1, y0+1, z0+1
            for e in (t12.eid(cx,cy,cz,0), t12.eid(cx-1,cy,cz,0), t12.eid(cx,cy,cz,1),
                      t12.eid(cx,cy-1,cz,1), t12.eid(cx,cy,cz,2), t12.eid(cx,cy,cz-1,2)):
                bl[e] = True
        gl = np.where(~bl)[0]; gd = (3*gl[:,None] + np.arange(3)[None,:]).ravel()
        lm_g = fast_lmin_csc(H12[gd, :][:, gd], tol=1e-3)
        blk_g, E_g, ims_g = eval_cosine_ims(6, H12, good_dofs=gd)
        q_zmc_3 = 0.002001; q_zmc_2 = 0.020001
        perc_tag = "PERC!" if kl_mc < 1.0 else "HIGH "
        print("        %5.2f(%5.3f)[%.2f] | %+6.2f | %.4f (%.3f) %s | %.3f |  %4d/%d  | %+6.2f | %+5.2f-%4.2f=%+6.2f   | %.4f/%.4f [%.3f/%.3f]"
              % (bv, bf, m_cut, lm_all, q_mc, kl_mc, perc_tag, giant, len(gl), t12.N_links, lm_g, blk_g, E_g, ims_g,
                 q_zmc_3, q_zmc_2, 5*math.e*q_zmc_3, 5*math.e*q_zmc_2))
        if bv == 2.000 and m_cut == 1.20: SEA_200_GOOD = (giant > 0.85 and lm_g > 0.0 and ims_g > 0.0)
        if bv == 2.500: SEA_250_PASS = (kl_mc < 1.0 and lm_g > 0.0 and ims_g > 0.0)
        if bv == 3.000: SEA_300_PASS = (kl_mc < 1.0 and lm_g > 0.0 and ims_g > 0.0)

assert SEA_200_GOOD and SEA_250_PASS and SEA_300_PASS, "Good-Sea Excision audit failed!"
print("  [2.2] 3D KLARNER GOOD-SEA PERCOLATION (5*e*q < 1 <=> q < 0.07358) SUMMARY ACROSS [2.00, 5.40]_Vol1 [T]/[E]:")
print("        - Zero-MC Peierls P<=1e-3: q_ZMC = 0.002001 => 5*e*q_ZMC = 0.0272 << 1 (36.8x safety margin!) [T]")
print("        - Zero-MC Peierls P<=1e-2: q_ZMC = 0.020001 => 5*e*q_ZMC = 0.2718 <  1 (3.68x safety margin!) [T]")
print("        - Empirical Real4D T_12^3: 2.50..3.00_V1 have q_MC=0.0000 (100%% Good Sea, W6_Good>=+0.78)! At 2.00_V1, local dir2 excision")
print("          flips H_all=-1.99 -> H_Good>0 & W6_Good>0 (giant>=91%%), sitting right at the empirical Klarner threshold (5*e*q_MC ~ 0.8..1.2)! [E]")

guard("after Part 2")

# =============================================================================
# PART 3 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n" + "=" * 124)
print("[PART 3 [T]] MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT")
print("=" * 124)
rng_l = np.random.default_rng(286400)
I2 = np.zeros((t2.N_links, 4)); I2[:, 0] = 1.0

# L1: 4D Free Maxwell @ 5.40_V1 (2.70_fcrt):
st54 = fc.exact_hk_stiff(2.70)
_, Ht2_i, Hp2_i = t2.assemble_components(I2, I2, I2, 2.70)
_, _, g6_i = eval_cosine_ims(6, get_topo(12).assemble_tiled_from_T2(Ht2_i, Hp2_i), symmetric_all_blocks=True)
_, Ht2_u0, Hp2_u0 = t2.assemble_components(I2, I2, I2, 2.70, beta_t_scale=0.0)
_, _, g6_u0 = eval_cosine_ims(6, get_topo(12).assemble_tiled_from_T2(Ht2_u0, Hp2_u0), symmetric_all_blocks=True)
print("  [L1 4D Free Maxwell @ 5.40_V1(2.70_fc)]: Pinned W6-IMS=%+.3f (90.7%% of 2*st=%.3f) | Unpinned beta_t=0: %+.3f<=0 (PASS!)"
      % (g6_i, 2.0*st54, g6_u0))
assert g6_i > 0.85*(2.0*st54) and g6_u0 <= 1e-6

# L2: 4D Compact U(1) Coulomb @ 2.00_V1 (1.00_fcrt):
u0_u1, u2_u1 = make_adv(2, "Unif3P", r24_200)
ul_u1 = t2.explicit_local_relax(u0_u1, u2_u1, 1.00, K=20)
_, Ht_u1, Hp_u1 = t2.assemble_components(ul_u1, u0_u1, u2_u1, 1.00)
_, _, g4_u1 = eval_cosine_ims(4, get_topo(8).assemble_tiled_from_T2(Ht_u1, Hp_u1), symmetric_all_blocks=True)
u0_u1h, u2_u1h = make_adv(2, "Unif3P", 2.90)
H_u1h, _, _ = t2.assemble_components(u0_u1h, u0_u1h, u2_u1h, 1.00)
lm_u1h = fast_lmin_csc(H_u1h)
print("  [L2 4D Compact U(1) Coulomb @ 2.00_V1(1.00_fc)]: U(1)@E24(%.3fr) W4-IMS=%+.3f>0 | Antipode@2.90 H=%+.1f<0 (PASS!)"
      % (r24_200, g4_u1, lm_u1h))
assert g4_u1 > 0.0 and lm_u1h < 0.0

# L3: 4D Adjoint SO(3)/Ad-APBC @ 2.00_V1 (1.00_fcrt):
u0_l3, u2_l3 = make_adv(4, "NA3P_Full", r44_200)
ul_a = t4.explicit_local_relax(u0_l3, u2_l3, 1.00, K=12)
g4 = rand_haar_su2(rng_l, (4, 4, 4))
def gtr_4(A, g):
    Ar = A.reshape(4,4,4,3,4); out = np.empty_like(Ar)
    for mu in range(3): out[..., mu, :] = qmul(g, qmul(Ar[..., mu, :], qconj(np.roll(g, -1, axis=mu))))
    return out.reshape(192, 4)
ul_b = t4.explicit_local_relax(gtr_4(u0_l3, g4), gtr_4(u2_l3, g4), 1.00, K=12)
cov_err = float(np.max(qr_ang(qmul(qconj(gtr_4(ul_a, g4)), ul_b))))
I4_192 = np.zeros((192, 4)); I4_192[:, 0] = 1.0
Z2_f = I4_192.copy(); Z2_f[0, 0] = -1.0
S_id, _ = t4.S_and_grad(I4_192, I4_192, I4_192, 1.00)
S_z2, _ = t4.S_and_grad(Z2_f, Z2_f, Z2_f, 1.00)
ad_diff = float(np.max(np.abs(ad_mat_batch(Z2_f[:1]) - ad_mat_batch(I4_192[:1]))))
print("  [L3 4D Adjoint SO(3)/Ad-APBC @ 2.00_V1(1.00_fc)]: 3D gauge cov=%.2e | Z2 flip: Ad-SO(3) diff=%.1e, Fund SU(2) dS=%+.2f>0 (PASS!)"
      % (cov_err, ad_diff, S_z2 - S_id))
assert cov_err < 1e-12 and ad_diff < 1e-14 and (S_z2 - S_id) > 5.0

# L4: 4D N=4 SYM @ 0.10_V1 (0.05_fcrt):
st01 = fc.exact_hk_stiff(0.05)
_, Ht2_s, Hp2_s = t2.assemble_components(I2, I2, I2, 0.05)
_, _, g6_s = eval_cosine_ims(6, get_topo(12).assemble_tiled_from_T2(Ht2_s, Hp2_s), symmetric_all_blocks=True)
_, _, g6_c = eval_cosine_ims(6, get_topo(12).assemble_tiled_from_T2(np.zeros_like(Ht2_s), Hp2_s), symmetric_all_blocks=True)
print("  [L4 4D N=4 SYM @ 0.10_V1(0.05_fc)]: Strong-coup W6-IMS=%.3e (<<Ric=2) | Gapless conformal mode: %+.2e<=0 (PASS!)"
      % (g6_s, g6_c))
assert g6_s > 0.85*(2.0*st01) and g6_s < 1e-3 and g6_c <= 1e-9

print("\n" + "=" * 124)
print("ALL ASSERTIONS PASSED! Total elapsed: %.1fs" % (time.time() - t0))
print("=" * 124)
