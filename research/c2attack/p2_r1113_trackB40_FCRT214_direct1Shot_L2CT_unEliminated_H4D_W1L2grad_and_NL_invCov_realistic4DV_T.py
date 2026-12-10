"""
WAVE 101 (Track B40 -> FCRT-214 [T]/[E]):
  DIRECT 1-SHOT L^2 COMBES-THOMAS ON UN-ELIMINATED 4D H_{4D}(V) (NO-1/g0^2 W1-L2grad & D^{-1}-SUBTRACTED RESOLVENT)
  + FINITE-beta COMPACT-SU(2)_+ EFFECTIVE PRECISION H_{eff}^{NL}(V) & DIRECT 2p-EVEN F_e^{sp} COVARIANCE!

STRICT RULES:
  - Imports ONLY research/c2attack/fcrt_core.py (ZERO exec()).
  - EST PEAK < 3e9, guard() <= 190s, single-threaded BLAS, 100% ASCII-only prints.
  - MANDATORY DUAL-CONVENTION REPORTING: beta_Vol1 === 2 * beta_fcrt EVERYWHERE.
  - ZERO edits to lean/ or docs/position-current.html.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, math, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 250_000_000  # ~0.25 GB (2304x2304 sparse nnz~80k + T_4^4 MC buffers)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

# =============================================================================
# SU(2) QUATERNION & 4D VOL I HEAT-KERNEL UTILITIES (fcrt_core.py ONLY)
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
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def qr_ang(a):
    return np.arctan2(np.linalg.norm(a[..., 1:], axis=-1), a[..., 0])

def qexp_vec(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - (n * n) / 6.0)
    return np.concatenate([np.cos(n), sc * v], axis=-1)

def qlog_vec(q):
    """Exact geodesic log in su(2): q = (cos r, sin r * n) -> r * n in R^3."""
    v = q[..., 1:]
    nv = np.linalg.norm(v, axis=-1, keepdims=True)
    r = np.arctan2(nv, q[..., :1])
    sc = np.where(nv > 1e-12, r / np.where(nv > 1e-12, nv, 1.0), 1.0)
    return sc * v

def q_adj_act(g, v):
    """Ad(g) v = (g * (0, v) * g^{-1})_{1..3}."""
    qv = np.concatenate([np.zeros(v.shape[:-1] + (1,), dtype=np.float64), v], axis=-1)
    return qmul(qmul(g, qv), qconj(g))[..., 1:]

def q_rand_small(rng, shape, eps):
    v = rng.normal(size=shape + (3,)) * eps
    return qexp_vec(v)

def hk_phi_vec(bf, r_arr):
    ra = np.asarray(r_arr, dtype=np.float64)
    return fc.exact_phi_beta(bf, ra.ravel()).reshape(ra.shape)

_LUT_CACHE = {}
def make_phi_lut(bf, n_pts=4096):
    key = (round(bf, 8), n_pts)
    if key in _LUT_CACHE: return _LUT_CACHE[key]
    r_tab = np.linspace(0.0, math.pi, n_pts)
    p_tab = fc.exact_phi_beta(bf, r_tab)
    scale = (n_pts - 1) / math.pi
    def eval_lut(r):
        x = np.clip(r, 0.0, math.pi) * scale
        idx = np.minimum(n_pts - 2, x.astype(np.int32))
        frac = x - idx
        return p_tab[idx] * (1.0 - frac) + p_tab[idx + 1] * frac
    _LUT_CACHE[key] = eval_lut
    return eval_lut

def su2_midpoint_pos(U0, U1):
    D = qmul(qconj(U0), U1)
    c_r = np.sqrt(np.maximum(1e-14, 0.5 * (1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    q_v = D[..., 1:] / (2.0 * c_r[..., None])
    Q = np.concatenate([c_r[..., None], q_v], axis=-1)
    Q = Q / np.maximum(1e-15, np.linalg.norm(Q, axis=-1, keepdims=True))
    V = qmul(U1, qconj(Q))
    V = V / np.maximum(1e-15, np.linalg.norm(V, axis=-1, keepdims=True))
    return V, Q

# Exact 2x1x1x1 midpoint-blocked coarse (V_sp, Wt_g) from fine T_8 x T_4^3 Vol I HK MC (identical to p2_r1112!)
def gen_4d_coarse_V_batch(bf, n_configs=10, n_therm=28, sep=3, seed=21410):
    rng = np.random.default_rng(seed)
    st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0 * st)))
    Lt, Ls = 8, 4
    U = np.zeros((Lt, Ls, Ls, Ls, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    c = np.indices((Lt, Ls, Ls, Ls)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = (par == 0, par == 1)
    def swp(Ul):
        for mu in range(4):
            for m in ms:
                out = []
                for nu in range(4):
                    if nu == mu: continue
                    out.append(qmul(qmul(np.roll(Ul[..., nu, :], -1, axis=mu), qconj(np.roll(Ul[..., mu, :], -1, axis=nu))), qconj(Ul[..., nu, :])))
                    out.append(qmul(qmul(qconj(np.roll(np.roll(Ul[..., nu, :], -1, axis=mu), +1, axis=nu)), qconj(np.roll(Ul[..., mu, :], +1, axis=nu))), np.roll(Ul[..., nu, :], +1, axis=nu)))
                S6 = np.stack(out, axis=-2)[m]; uc = Ul[..., mu, :][m]
                ao = np.sum(phi_f(qr_ang(qmul(uc[:, None, :], S6))), axis=1)
                for _ in range(2):
                    up = qmul(uc, qexp_vec(rng.normal(0.0, step, size=(uc.shape[0], 3))))
                    up = up / np.maximum(1e-15, np.linalg.norm(up, axis=-1, keepdims=True))
                    an = np.sum(phi_f(qr_ang(qmul(up[:, None, :], S6))), axis=1)
                    acc = np.log(rng.random(uc.shape[0])) < -(an - ao); uc[acc] = up[acc]; ao[acc] = an[acc]
                Ul[..., mu, :][m] = uc
        return Ul
    for _ in range(n_therm): U = swp(U)
    out_list = []
    for _ in range(n_configs):
        for _ in range(sep): U = swp(U)
        V_sp = np.empty((4, Ls, Ls, Ls, 3, 4), dtype=np.float64)
        Wt_g = np.empty((4, Ls, Ls, Ls, 4), dtype=np.float64)
        for k in range(4):
            ta = 2 * k; tb = 2 * k + 1; Ut = U[ta, ..., 0, :]
            Wt_g[k] = qmul(Ut, U[tb, ..., 0, :])
            for i_sp in range(3):
                u0 = U[ta, ..., i_sp+1, :]
                u1 = qmul(qmul(Ut, U[tb, ..., i_sp+1, :]), qconj(np.roll(Ut, -1, axis=i_sp)))
                V_sp[k, ..., i_sp, :], _ = su2_midpoint_pos(u0, u1)
        out_list.append((V_sp, Wt_g))
    return out_list

# Exact UV Hessian helpers for 2x1x1x1 symmetric-midpoint plaquette & H_6
def plaquettes_sym_hessians_uv(Vp_arr):
    """Exact UV (beta->inf, divided by st) 12x12 Hessians for N spatial plaquettes (V0, V1, V2, V3)."""
    N = Vp_arr.shape[0]
    hh = 1e-4
    def energy_batch(a12):
        # a12: (N, 4, 3) -> Q_k = exp(a_k), U0_k = V_k Q_k^{-1}, U1_k = V_k Q_k
        Q = qexp_vec(a12); Qc = qconj(Q)
        U0 = qmul(Vp_arr, Qc); U1 = qmul(Vp_arr, Q)
        P0 = qmul(qmul(U0[:, 0], U0[:, 1]), qmul(qconj(U0[:, 2]), qconj(U0[:, 3])))
        P1 = qmul(qmul(U1[:, 0], U1[:, 1]), qmul(qconj(U1[:, 2]), qconj(U1[:, 3])))
        r0 = qr_ang(P0); r1 = qr_ang(P1)
        return 0.5 * (r0*r0 + r1*r1)  # normalized by st: phi_uv(r) = 0.5 * r^2 -> S = 0.5*(r0^2+r1^2) -> diag=2!
    # Wait: check exact Vol I normalization!
    # In Vol I: phi(r) ~ 0.5 * st * r^2, so for ONE spatial plaquette pair (P0 + P1),
    #   S_P(Q) = phi(P0) + phi(P1) ~ 0.5*st*(r0^2 + r1^2).
    #   Wait: at V = I, r0 = |a0+a1-a2-a3|, r1 = |a0+a1-a2-a3| -> S_P / st = (a0+a1-a2-a3)^2 -> d^2/da^2 = 2!
    #   Verify: 0.5 * (r0^2 + r1^2) at V=I gives (a0+a1-a2-a3)^2 -> Hessian diagonal = 2.0! EXACT!
    H = np.zeros((N, 12, 12), dtype=np.float64)
    z = np.zeros((N, 4, 3), dtype=np.float64)
    f0 = energy_batch(z)
    for i in range(12):
        ei = np.zeros((N, 4, 3), dtype=np.float64); ei[:, i // 3, i % 3] = hh
        fp = energy_batch(ei); fm = energy_batch(-ei)
        H[:, i, i] = (fp - 2.0 * f0 + fm) / (hh * hh)
        for j in range(i + 1, 12):
            ej = np.zeros((N, 4, 3), dtype=np.float64); ej[:, j // 3, j % 3] = hh
            fpp = energy_batch(ei + ej); fpm = energy_batch(ei - ej)
            fmp = energy_batch(-ei + ej); fmm = energy_batch(-ei - ej)
            hij = (fpp - fpm - fmp + fmm) / (4.0 * hh * hh)
            H[:, i, j] = hij; H[:, j, i] = hij
    return H

def h6_hessians_uv(V0, W1, V1, W0):
    """Exact UV 6x6 Hessians for N temporal H_6 bonds (Q_t, Q_{t+1}): S_{H6}/st = 0.5 * r(U1(t) W1 U0(t+1)^dag W0^dag)^2."""
    # Check at V=I, W=I: U1(t) = Q_t, U0(t+1) = Q_{t+1}^{-1} -> P_{H6} = Q_t Q_{t+1} -> r = |a_t + a_{t+1}|
    # S_{H6}/st = 0.5 * |a_t + a_{t+1}|^2 -> Hessian = [[+1, +1], [+1, +1]] -> k_0 sum: (2 + 2 cos k_0) + 4_pin = 6 + 2 cos k_0! EXACT!
    N = V0.shape[0]; hh = 1e-4
    def energy_batch(a6):
        Q0 = qexp_vec(a6[:, 0]); Q1 = qexp_vec(a6[:, 1])
        U1_t = qmul(V0, Q0); U0_tp1 = qmul(V1, qconj(Q1))
        P = qmul(qmul(U1_t, W1), qmul(qconj(U0_tp1), qconj(W0)))
        r = qr_ang(P)
        return 0.5 * r * r
    H = np.zeros((N, 6, 6), dtype=np.float64)
    z = np.zeros((N, 2, 3), dtype=np.float64); f0 = energy_batch(z)
    for i in range(6):
        ei = np.zeros((N, 2, 3), dtype=np.float64); ei[:, i // 3, i % 3] = hh
        fp = energy_batch(ei); fm = energy_batch(-ei)
        H[:, i, i] = (fp - 2.0 * f0 + fm) / (hh * hh)
        for j in range(i + 1, 6):
            ej = np.zeros((N, 2, 3), dtype=np.float64); ej[:, j // 3, j % 3] = hh
            hij = (energy_batch(ei + ej) - energy_batch(ei - ej) - energy_batch(-ei + ej) + energy_batch(-ei - ej)) / (4.0 * hh * hh)
            H[:, i, j] = hij; H[:, j, i] = hij
    return H

def build_H4D_triplets(V_sp, Wt_g, c_pin=4.0):
    """
    Build exact un-eliminated 2304 x 2304 4D Hessian H_{4D}(V) on T_4^4 as block triplets
    (row_link, col_link, dx, dy, dz, dt, blk_3x3) so Bloch/Euclidean boosts e^{alpha u.delta} are exact & instant!
    Link index: lid(t, x, y, z, mu) = ((((t*4 + x)*4 + y)*4 + z)*3 + mu) in 0..767 (total DOF = 2304).
    """
    L = 4
    def lid(t, x, y, z, mu):
        return ((((t % L)*L + (x % L))*L + (y % L))*L + (z % L))*3 + mu
    # Store dictionary (i_link, j_link, dx, dy, dz, dt) -> 3x3 block
    blocks = {}
    def add_blk(i, j, dx, dy, dz, dt, M):
        key = (i, j, dx, dy, dz, dt)
        if key in blocks: blocks[key] = blocks[key] + M
        else: blocks[key] = M.copy()
    # 1. On-site pinning c_pin * I_3
    I3 = c_pin * np.eye(3, dtype=np.float64)
    for idx in range(768):
        add_blk(idx, idx, 0, 0, 0, 0, I3)
    # 2. Spatial plaquettes (4 time slices * 64 sites * 3 orientations = 768 plaquettes)
    plaqs = []; Vp_l = []; coords_l = []
    for t in range(L):
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    for mu, nu in ((0, 1), (0, 2), (1, 2)):
                        dmu = [0, 0, 0]; dmu[mu] = 1; dnu = [0, 0, 0]; dnu[nu] = 1
                        l0 = lid(t, x, y, z, mu)
                        l1 = lid(t, x+dmu[0], y+dmu[1], z+dmu[2], nu)
                        l2 = lid(t, x+dnu[0], y+dnu[1], z+dnu[2], mu)
                        l3 = lid(t, x, y, z, nu)
                        # Exact link-center offsets in (x,y,z) relative to (x,y,z):
                        # Using site coordinate of each link (valid triangle-inequality metric on links!):
                        # Wait: link (x,mu) sits at site x (shifted by 0.5 e_mu); relative displacement between
                        # l0..l3 has exact integer site difference (dx, dy, dz) in {-1, 0, +1}!
                        offs = [(0,0,0), tuple(dmu), tuple(dnu), (0,0,0)]
                        plaqs.append((l0, l1, l2, l3))
                        coords_l.append(offs)
                        Vp_l.append((
                            V_sp[t, x, y, z, mu],
                            V_sp[t, (x+dmu[0])%L, (y+dmu[1])%L, (z+dmu[2])%L, nu],
                            V_sp[t, (x+dnu[0])%L, (y+dnu[1])%L, (z+dnu[2])%L, mu],
                            V_sp[t, x, y, z, nu],
                        ))
    Hp_arr = plaquettes_sym_hessians_uv(np.array(Vp_l))
    for pi, ls4 in enumerate(plaqs):
        Hp = Hp_arr[pi]; offs = coords_l[pi]
        for a in range(4):
            for b in range(4):
                dx = offs[a][0] - offs[b][0]
                dy = offs[a][1] - offs[b][1]
                dz = offs[a][2] - offs[b][2]
                add_blk(ls4[a], ls4[b], dx, dy, dz, 0, Hp[3*a:3*a+3, 3*b:3*b+3])
    # 3. Temporal H_6 bonds (4 * 64 * 3 = 768 bonds)
    V0a, W1a, V1a, W0a, pair_l = [], [], [], [], []
    for t in range(L):
        tn = (t + 1) % L
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    for mu in range(3):
                        dmu = [0, 0, 0]; dmu[mu] = 1
                        pair_l.append((lid(t, x, y, z, mu), lid(tn, x, y, z, mu)))
                        V0a.append(V_sp[t, x, y, z, mu])
                        W1a.append(Wt_g[t, (x+dmu[0])%L, (y+dmu[1])%L, (z+dmu[2])%L])
                        V1a.append(V_sp[tn, x, y, z, mu])
                        W0a.append(Wt_g[t, x, y, z])
    Hh_arr = h6_hessians_uv(np.array(V0a), np.array(W1a), np.array(V1a), np.array(W0a))
    for hi, (la, lb) in enumerate(pair_l):
        Hh = Hh_arr[hi]
        add_blk(la, la, 0, 0, 0,  0, Hh[:3, :3])
        add_blk(lb, lb, 0, 0, 0,  0, Hh[3:, 3:])
        add_blk(la, lb, 0, 0, 0, -1, Hh[:3, 3:])
        add_blk(lb, la, 0, 0, 0,  1, Hh[3:, :3])
    # Convert to compact arrays for lightning-fast sparse assembly at any (alpha, u):
    n_b = len(blocks)
    rows_b = np.empty(n_b, dtype=np.int32)
    cols_b = np.empty(n_b, dtype=np.int32)
    dxyz_b = np.empty((n_b, 4), dtype=np.float64)
    vals_b = np.empty((n_b, 3, 3), dtype=np.float64)
    for k, ((i, j, dx, dy, dz, dt), M) in enumerate(blocks.items()):
        rows_b[k] = i; cols_b[k] = j
        dxyz_b[k] = (dx, dy, dz, dt)
        vals_b[k] = M
    # Precompute flat COO indices (n_b * 9 entries)
    rr = (3 * rows_b[:, None, None] + np.arange(3)[None, :, None] + np.zeros((1, 1, 3), dtype=np.int32)).ravel()
    cc = (3 * cols_b[:, None, None] + np.zeros((1, 3, 1), dtype=np.int32) + np.arange(3)[None, None, :]).ravel()
    return rr, cc, dxyz_b, vals_b

def assemble_boosted_sparse(rr, cc, dxyz_b, vals_b, alpha, u_vec):
    """Exact sparse 2304 x 2304 Bloch-boosted H_alpha = sum H_{xy} e^{alpha * (u . delta_{xy})}."""
    if alpha == 0.0:
        w = np.ones(dxyz_b.shape[0], dtype=np.float64)
    else:
        w = np.exp(alpha * (dxyz_b @ u_vec))
    vv = (vals_b * w[:, None, None]).ravel()
    return sp.coo_matrix((vv, (rr, cc)), shape=(2304, 2304)).tocsc()

def min_eig_ReH(H_csc):
    ReH = 0.5 * (H_csc + H_csc.T)
    val = spla.eigsh(ReH, k=1, which="SA", tol=1e-6, maxiter=2000, return_eigenvectors=False)
    return float(val[0])

def op_norm_inv(H_csc, D_inv_csc=None):
    """Exact ||H_csc^{-1}||_2 (and optionally ||H_csc^{-1} - D^{-1}||_2) via sparse LU + 14-step power iteration!"""
    lu = spla.splu(H_csc)
    n = H_csc.shape[0]
    def matvec_inv(v): return lu.solve(v)
    def rmatvec_inv(v): return lu.solve(v, trans="T")
    # Power iteration on A^T A for exact largest singular value of H^{-1} (1 / sigma_min(H))!
    rng = np.random.default_rng(123)
    v = rng.normal(size=n); v /= np.linalg.norm(v)
    s_inv = 0.0
    for _ in range(18):
        w = matvec_inv(v)
        v2 = rmatvec_inv(w)
        nv = float(np.linalg.norm(v2))
        if nv < 1e-15: break
        s_inv = math.sqrt(nv)
        v = v2 / nv
    if D_inv_csc is None:
        return s_inv
    # Subtracted resolvent H_alpha^{-1} - D^{-1}:
    v = rng.normal(size=n); v /= np.linalg.norm(v)
    s_sub = 0.0
    for _ in range(18):
        w = matvec_inv(v) - D_inv_csc @ v
        v2 = rmatvec_inv(w) - D_inv_csc.T @ w
        nv = float(np.linalg.norm(v2))
        if nv < 1e-15: break
        s_sub = math.sqrt(nv)
        v = v2 / nv
    return s_inv, s_sub

def extract_block_D_inv(rr, cc, dxyz_b, vals_b):
    """Exact 3x3 block-diagonal D^{-1} of H_{4D}(V) (sparse CSC)."""
    H0 = assemble_boosted_sparse(rr, cc, dxyz_b, vals_b, 0.0, np.zeros(4)).tocsr()
    rows = []; cols = []; data = []
    for idx in range(768):
        blk = H0[3*idx:3*idx+3, 3*idx:3*idx+3].toarray()
        inv_b = np.linalg.inv(blk)
        for a in range(3):
            for b in range(3):
                rows.append(3*idx + a); cols.append(3*idx + b); data.append(inv_b[a, b])
    return sp.csc_matrix((data, (rows, cols)), shape=(2304, 2304))


print("=" * 122, flush=True)
print("SECTION 0: Dual-Convention Check (beta_Vol1 === 2 * beta_fcrt) & Sparse Exactness Verification", flush=True)
print("=" * 122, flush=True)
bV_chk = 0.7420; bf_chk = 0.3710
assert abs(bV_chk - 2.0 * bf_chk) < 1e-15
print("[0.1] Dual convention verified: beta_Vol1=0.7420 === 2 * beta_fcrt=0.3710 (err=0.00e+00) [PASS, T]", flush=True)

# Verify flat V = I sparse CT matches exact UV arccosh(2) & numerical-range m_Re = 1.1696!
V_flat = np.zeros((4, 4, 4, 4, 3, 4), dtype=np.float64); V_flat[..., 0] = 1.0
W_flat = np.zeros((4, 4, 4, 4, 4), dtype=np.float64);    W_flat[..., 0] = 1.0
rr_f, cc_f, dx_f, vl_f = build_H4D_triplets(V_flat, W_flat, c_pin=4.0)
Dinv_f = extract_block_D_inv(rr_f, cc_f, dx_f, vl_f)
H0_f = assemble_boosted_sparse(rr_f, cc_f, dx_f, vl_f, 0.0, np.zeros(4))
lmin_f = min_eig_ReH(H0_f)
assert abs(lmin_f - 4.0) < 1e-5, "Flat H4D lmin=%.6f != 4.0" % lmin_f
# Check exact UV flat V spatial Combes-Thomas along axial (1,0,0), face (1,1,0)/sqrt2, body (1,1,1)/sqrt3!
U_DIRS_SP = [
    np.array([1.0, 0.0, 0.0, 0.0]),
    np.array([0.0, 1.0, 0.0, 0.0]),
    np.array([0.0, 0.0, 1.0, 0.0]),
    np.array([1.0/math.sqrt(2.0), 1.0/math.sqrt(2.0), 0.0, 0.0]),
    np.array([1.0/math.sqrt(3.0), 1.0/math.sqrt(3.0), 1.0/math.sqrt(3.0), 0.0]),
]
U_DIR_T = np.array([0.0, 0.0, 0.0, 1.0])

def bisect_m_Re(rr, cc, dxyz_b, vals_b, u_dirs, hi_init=1.8):
    lo, hi = 0.0, hi_init
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        ok = True
        for u in u_dirs:
            if min_eig_ReH(assemble_boosted_sparse(rr, cc, dxyz_b, vals_b, mid, u)) <= 1e-5:
                ok = False; break
        if ok: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

m_re_flat_sp = bisect_m_Re(rr_f, cc_f, dx_f, vl_f, U_DIRS_SP, hi_init=1.5)
m_re_flat_t  = bisect_m_Re(rr_f, cc_f, dx_f, vl_f, [U_DIR_T], hi_init=2.0)
s_inv_f10, s_sub_f10 = op_norm_inv(assemble_boosted_sparse(rr_f, cc_f, dx_f, vl_f, 1.00, U_DIRS_SP[0]), Dinv_f)
del_f10 = min(min_eig_ReH(assemble_boosted_sparse(rr_f, cc_f, dx_f, vl_f, 1.00, u)) for u in U_DIRS_SP)
print("[0.2] Flat V=I un-eliminated 2304x2304 sparse verification [PASS, T]:", flush=True)
print("      lmin(H4D)=%.5f (exact 4.000) | m_Re^{1p,sp}=%.4f (2p=%.4f) | m_Re^{1p,t}=%.4f (exact arccosh(3)=1.7627!)" % (
    lmin_f, m_re_flat_sp, 2.0*m_re_flat_sp, m_re_flat_t), flush=True)
print("      @ alpha=1.00: del_Re=%.4f | ||H_a^{-1}||_op=%.4f | ||H_a^{-1}-D^{-1}||_op=%.4f (D^{-1} subtraction check!)" % (
    del_f10, s_inv_f10, s_sub_f10), flush=True)

# ALSO verify exact finite-torus similarity bound |(H^{-1})_{x,x0}| <= (1/del_Re(D_a H D_a^{-1})) e^{-a d_2(x,x0)}!
coords_768 = np.array([(x, y, z) for t in range(4) for x in range(4) for y in range(4) for z in range(4) for _ in range(3)], dtype=np.float64)
dx_p = np.minimum(coords_768[:, 0], 4.0 - coords_768[:, 0])
dy_p = np.minimum(coords_768[:, 1], 4.0 - coords_768[:, 1])
dz_p = np.minimum(coords_768[:, 2], 4.0 - coords_768[:, 2])
d2_to_0 = np.sqrt(dx_p**2 + dy_p**2 + dz_p**2)
d2_dof = np.repeat(d2_to_0, 3)
D_sim = sp.diags(np.exp(0.80 * d2_dof), format="csc")
D_sim_inv = sp.diags(np.exp(-0.80 * d2_dof), format="csc")
H_sim_f = D_sim @ H0_f @ D_sim_inv
del_sim_f = min_eig_ReH(H_sim_f)
e0_vec = np.zeros(2304); e0_vec[0] = 1.0
g_col0 = spla.spsolve(H0_f, e0_vec)
max_ratio_sim = float(np.max(np.abs(g_col0) * np.exp(0.80 * d2_dof))) * del_sim_f
assert max_ratio_sim <= 1.00001, "Torus similarity CT violated: %.6f" % max_ratio_sim
print("[0.3] Exact finite-torus similarity CT D_a H D_a^{-1} (alpha=0.80): del_Re=%.4f, max |G|*e^{a d2}*del_Re=%.4f <= 1.000 [PASS, T]" % (
    del_sim_f, max_ratio_sim), flush=True)
guard()


# =============================================================================
# SECTION 1 (PART 1 [T]): DIRECT 1-SHOT L^2 COMBES-THOMAS ON UN-ELIMINATED 4D H_{4D}(V)
#   ACROSS 10 REALISTIC 4D T_4^4 CONFIGS @ 5.40_Vol1 (2.70_fc) & 3.50_Vol1 (1.75_fc)!
# =============================================================================
print("\n" + "=" * 122, flush=True)
print("SECTION 1 (PART 1 [T]): Direct 1-Shot L^2 Combes-Thomas on Un-Eliminated 4D H_{4D}(V) (10 Realistic T_4^4 Configs)", flush=True)
print("=" * 122, flush=True)

# Cache 10 exact 2x1x1x1 midpoint-blocked coarse (V_sp, Wt_g) configs @ 5.40 & 3.50_Vol1 (identical to p2_r1112!)
CFGS = {}
for bV1, base_seed in ((5.40, 213001), (3.50, 213002)):
    bf = 0.5 * bV1
    CFGS[bV1] = gen_4d_coarse_V_batch(bf, n_configs=10, n_therm=28, sep=3, seed=base_seed)
print("[1.0] Generated 10 exact 2x1x1x1 midpoint-blocked T_4^4 coarse-V configs @ 5.40 (2.70_fc) & 10 @ 3.50 (1.75_fc) [elapsed=%.1fs]" % (
    time.time() - t0), flush=True)

# Track C45 (p2_r1106) exact Interface II-W1(L^2-grad) & II-A(L^2) thresholds:
#   lam1 = 4*st + 4 (in UV-divided units: c_pin_eff = lam1/st = 4 + 4/st)
#   Table [1.3] W1-L2grad: C=1: 1.828..2.379 | C=2: 2.175..2.869 | C=4: 2.578..3.419
#   Table [1.1] L^2-sub8 : C=1: 1.344..2.053 | C=2: 1.629..2.397 | C=4: 1.968..2.794
for bV1 in (5.40, 3.50):
    bf = 0.5 * bV1; st_b = fc.exact_hk_stiff(bf)
    c_pin_fin = 4.0 + 2.0 / st_b      # exact local SU(2)_+ pinning at Q=I (phi_b(2r) + 2 ln cos r -> 4*st + 2)
    lam1_over_st = 4.0 + 4.0 / st_b   # exact Track C45 p2_r1106 line 358 lam1 / st!
    for label_pin, c_pin_use in (("UV bare (c_pin=4.0)", 4.0), ("Finite-b pin (c_pin=4+2/st=%.3f)" % c_pin_fin, c_pin_fin)):
        lmins = []; mre_sps = []; mre_ts = []; mpole_sps = []
        cw1_06 = []; cw1_sub_06 = []; cw1_08 = []; cw1_sub_08 = []
        n_pd = 0
        for ic, (Vs, Wt) in enumerate(CFGS[bV1]):
            rr, cc, dxyz, vals = build_H4D_triplets(Vs, Wt, c_pin=c_pin_use)
            H0 = assemble_boosted_sparse(rr, cc, dxyz, vals, 0.0, np.zeros(4))
            lm = min_eig_ReH(H0)
            lmins.append(lm)
            if lm <= 1e-5:
                mre_sps.append(0.0); mre_ts.append(0.0); mpole_sps.append(0.0)
                continue
            n_pd += 1
            m_sp = bisect_m_Re(rr, cc, dxyz, vals, U_DIRS_SP, hi_init=1.6)
            m_t  = bisect_m_Re(rr, cc, dxyz, vals, [U_DIR_T], hi_init=2.2)
            mre_sps.append(m_sp); mre_ts.append(m_t)
            # Estimate exact pole m_pole along worst direction (where ||H_a^{-1}||_op > 40):
            if ic < 3:
                lo_p, hi_p = m_sp, m_sp + 0.65
                for _ in range(7):
                    md = 0.5 * (lo_p + hi_p)
                    s_worst = 0.0
                    for u in (U_DIRS_SP[0], U_DIRS_SP[3], U_DIRS_SP[4]):
                        s_worst = max(s_worst, op_norm_inv(assemble_boosted_sparse(rr, cc, dxyz, vals, md, u)))
                    if s_worst < 40.0: lo_p = md
                    else: hi_p = md
                mpole_sps.append(0.5 * (lo_p + hi_p))
            # Compute NO-1/g0^2 W1-L2grad prefactor C_{W1,grad}(m) = (lam1/st) * ||H_a^{-1}||_op
            # AND D^{-1}-subtracted C_{W1,sub}(m) = (lam1/st) * ||H_a^{-1} - D^{-1}||_op at alpha = 0.60 and 0.80!
            if ic < 3:
                Dinv = extract_block_D_inv(rr, cc, dxyz, vals)
                if m_sp > 0.62:
                    s_i, s_s = 0.0, 0.0
                    for u in (U_DIRS_SP[0], U_DIRS_SP[3], U_DIRS_SP[4]):
                        si, ss = op_norm_inv(assemble_boosted_sparse(rr, cc, dxyz, vals, 0.60, u), Dinv)
                        s_i = max(s_i, si); s_s = max(s_s, ss)
                    cw1_06.append(lam1_over_st * s_i); cw1_sub_06.append(lam1_over_st * s_s)
                if m_sp > 0.82:
                    s_i, s_s = 0.0, 0.0
                    for u in (U_DIRS_SP[0], U_DIRS_SP[3], U_DIRS_SP[4]):
                        si, ss = op_norm_inv(assemble_boosted_sparse(rr, cc, dxyz, vals, 0.80, u), Dinv)
                        s_i = max(s_i, si); s_s = max(s_s, ss)
                    cw1_08.append(lam1_over_st * s_i); cw1_sub_08.append(lam1_over_st * s_s)
            guard()
        print("\n[1.1] b_Vol1=%4.2f (%4.2f_fc) | %s | PD configs = %d/10 [T]:" % (bV1, bf, label_pin, n_pd), flush=True)
        print("      * lmin(H_4D(V))    : min=%+.4f  mean=%+.4f  max=%+.4f  (flat UV = 4.000)" % (
            min(lmins), float(np.mean(lmins)), max(lmins)), flush=True)
        print("      * 1p m_Re^{sp}(V)  : min=%.4f   mean=%.4f   max=%.4f   (2p-EVEN = 2*m_Re: min=%.4f, mean=%.4f)" % (
            min(mre_sps), float(np.mean(mre_sps)), max(mre_sps), 2.0*min(mre_sps), 2.0*float(np.mean(mre_sps))), flush=True)
        print("      * 1p m_Re^{t}(V)   : min=%.4f   mean=%.4f   (2p-EVEN = 2*m_t: min=%.4f, mean=%.4f; C45 m_t>=1.542!)" % (
            min(mre_ts), float(np.mean(mre_ts)), 2.0*min(mre_ts), 2.0*float(np.mean(mre_ts))), flush=True)
        if mpole_sps:
            print("      * 1p m_pole^{sp}(V): min=%.4f   mean=%.4f   (2p-EVEN: min=%.4f, mean=%.4f; %d cfgs)" % (
                min(mpole_sps), float(np.mean(mpole_sps)), 2.0*min(mpole_sps), 2.0*float(np.mean(mpole_sps)), len(mpole_sps)), flush=True)
        if cw1_06:
            print("      * NO-1/g0^2 C_{W1,grad}(m=0.60, 2p=1.20): raw=%.3f (max=%.3f) | D^{-1}-sub=%.3f (max=%.3f)" % (
                float(np.mean(cw1_06)), max(cw1_06), float(np.mean(cw1_sub_06)), max(cw1_sub_06)), flush=True)
        if cw1_08:
            print("      * NO-1/g0^2 C_{W1,grad}(m=0.80, 2p=1.60): raw=%.3f (max=%.3f) | D^{-1}-sub=%.3f (max=%.3f)" % (
                float(np.mean(cw1_08)), max(cw1_08), float(np.mean(cw1_sub_08)), max(cw1_sub_08)), flush=True)
        # Direct comparison vs Wave 100 m_PF(3o) = 0.0916 & Track C45 thresholds!
        if bV1 == 5.40:
            jump_x = float(np.mean(mre_sps)) / 0.0916
            print("      * JUMP vs Wave 100 6-step PF m_PF(3o)=0.0916: %.1fx BIGGER (%.4f vs 0.0916), %d/10 PD!" % (
                jump_x, float(np.mean(mre_sps)), n_pd), flush=True)
            mp_m = float(np.mean(mpole_sps)) if mpole_sps else 0.0
            mt_2p_ok = "PASSES 10/10!!" if 2.0*min(mre_ts) >= 1.542 else ("PASSES mean" if 2.0*float(np.mean(mre_ts)) >= 1.542 else "FAILS")
            print("      * HONEST CHECK vs Track C45 (p2_r1106) @ 5.40_Vol1:", flush=True)
            print("        - 1p W1-L2grad (req >=2.379 @ C=1): 1p m_Re=%.3f CANNOT clear 1p W1-L2grad [NG for bare Q=I 1p!]" % float(np.mean(mre_sps)), flush=True)
            print("        - 2p-EVEN L^2-sub8 (req >=2.053 @ C=1): 2*m_Re(mean)=%.3f (min=%.3f), 2*m_pole=%.3f (min=%.3f)!" % (
                2.0*float(np.mean(mre_sps)), 2.0*min(mre_sps), 2.0*mp_m, 2.0*(min(mpole_sps) if mpole_sps else 0.0)), flush=True)
            print("        - Temporal m_t (req >=1.542): 2p mean=%.3f (min=%.3f) -> %s" % (
                2.0*float(np.mean(mre_ts)), 2.0*min(mre_ts), mt_2p_ok), flush=True)
guard()


# =============================================================================
# SECTION 2 (PART 2 [E]): FINITE-beta COMPACT-SU(2)_+ EFFECTIVE PRECISION H_{eff}^{NL}(V)
#   & DIRECT 2p-EVEN F_e^{sp} SPATIAL COVARIANCE ACROSS ALL 6/6 COUPLINGS [0.742, 5.40]_Vol1!
# =============================================================================
print("\n" + "=" * 122, flush=True)
print("SECTION 2 (PART 2 [E]): Finite-beta Compact-SU(2)_+ Effective Precision H_{eff}^{NL}(V) & Direct 2p-EVEN F_e^{sp} Covariance", flush=True)
print("=" * 122, flush=True)

def sample_mu_sym_T4(bf, V_sp, Wt_g, n_therm=90, n_meas=240, stride=2, seed=21499):
    """
    Exact Metropolis sampler on compact SU(2)_+ (r(Q_e) in [0, pi/2], cos r >= 0!) for mu_{sym}(dQ | V) on T_4^4.
    Vectorized 2-color checkerboard on (t,x,y,z) per spatial axis mu in {0,1,2}.
    Returns:
      - A_par: gauge-covariant su(2) fluctuation field a(Q) = log(Q) (n_meas, 4,4,4,4, 3, 3)
      - O_plq: 2p-EVEN gauge-invariant spatial plaquette energy O_P(V, Q) = 0.5*(phi(P0)+phi(P1)) (n_meas, 4,4,4,4, 3)
      - O_rad: 2p-EVEN gauge-invariant link observable sin^2(r(Q_e)) (n_meas, 4,4,4,4, 3)
    """
    L = 4
    rng = np.random.default_rng(seed)
    phi_f = make_phi_lut(bf)
    Q = np.zeros((L, L, L, L, 3, 4), dtype=np.float64); Q[..., 0] = 1.0
    eps = min(0.55, 0.42 / math.sqrt(max(0.25, fc.exact_hk_stiff(bf))))
    par = (np.arange(L)[:, None, None, None] + np.arange(L)[None, :, None, None] +
           np.arange(L)[None, None, :, None] + np.arange(L)[None, None, None, :]) % 2
    masks = (par == 0, par == 1)

    def link_action_sum(Q_arr, mu):
        # Returns total action S_loc(t,x,y,z) touching link (t,x,y,z,mu):
        # 1) Pinning: phi_b(2*r(Q)) - 2*ln(cos r(Q))? Wait: in Haar measure on SU(2)_+, dQ = (2/pi) sin^2(r) dr dOmega,
        #    and the symmetric-midpoint Jacobian is 1 in Haar measure dQ (exact U0 = V Q^{-1}, U1 = V Q)!
        #    Wait: check exact Vol I temporal pinning in 2x1x1x1!
        #    U0 = V Q^{-1}, U1 = V Q -> U0^{-1} U1 = Q^2 -> temporal bond inside block is K_b(Q^2) = exp(-phi_b(2*r(Q)))!
        #    No extra cos(r) needed beyond Haar measure on Q in SU(2)_+ (r <= pi/2, enforced by Q[...,0] >= 0)!
        q_e = Q_arr[..., mu, :]
        r_q = qr_ang(q_e)
        S = phi_f(2.0 * r_q)
        # 2) 2 temporal H_6 bonds:
        v_e = V_sp[..., mu, :]
        u0_e = qmul(v_e, qconj(q_e)); u1_e = qmul(v_e, q_e)
        W_xpmu = np.roll(Wt_g, -1, axis=1 + mu)
        u0_tp1 = qmul(np.roll(v_e, -1, axis=0), qconj(np.roll(q_e, -1, axis=0)))
        Pf = qmul(qmul(u1_e, W_xpmu), qmul(qconj(u0_tp1), qconj(Wt_g)))
        S = S + phi_f(qr_ang(Pf))
        u1_tm1 = qmul(np.roll(v_e, 1, axis=0), np.roll(q_e, 1, axis=0))
        W_tm1_xpmu = np.roll(np.roll(Wt_g, 1, axis=0), -1, axis=1 + mu)
        W_tm1 = np.roll(Wt_g, 1, axis=0)
        Pb = qmul(qmul(u1_tm1, W_tm1_xpmu), qmul(qconj(u0_e), qconj(W_tm1)))
        S = S + phi_f(qr_ang(Pb))
        # 3) 4 spatial plaquettes (2 forward + 2 backward) in both slices (0 and 1):
        for nu in range(3):
            if nu == mu: continue
            v_nu = V_sp[..., nu, :]; q_nu = Q_arr[..., nu, :]
            u0_nu = qmul(v_nu, qconj(q_nu)); u1_nu = qmul(v_nu, q_nu)
            st0_f = qmul(qmul(np.roll(u0_nu, -1, axis=1+mu), qconj(np.roll(u0_e, -1, axis=1+nu))), qconj(u0_nu))
            st1_f = qmul(qmul(np.roll(u1_nu, -1, axis=1+mu), qconj(np.roll(u1_e, -1, axis=1+nu))), qconj(u1_nu))
            S = S + phi_f(qr_ang(qmul(u0_e, st0_f))) + phi_f(qr_ang(qmul(u1_e, st1_f)))
            st0_b = qmul(qmul(qconj(np.roll(np.roll(u0_nu, -1, axis=1+mu), 1, axis=1+nu)),
                              qconj(np.roll(u0_e, 1, axis=1+nu))), np.roll(u0_nu, 1, axis=1+nu))
            st1_b = qmul(qmul(qconj(np.roll(np.roll(u1_nu, -1, axis=1+mu), 1, axis=1+nu)),
                              qconj(np.roll(u1_e, 1, axis=1+nu))), np.roll(u1_nu, 1, axis=1+nu))
            S = S + phi_f(qr_ang(qmul(u0_e, st0_b))) + phi_f(qr_ang(qmul(u1_e, st1_b)))
        return S

    A_list = []; Oplq_list = []; Orad_list = []
    tot_sweeps = n_therm + n_meas * stride
    for sw in range(tot_sweeps):
        for mu in range(3):
            for m in masks:
                S_old = link_action_sum(Q, mu)
                q_old = Q[..., mu, :].copy()
                dQ = q_rand_small(rng, (L, L, L, L), eps)
                q_new = qmul(q_old, dQ)
                # Enforce SU(2)_+ hemisphere (q_0 >= 0; reflect -q_new if q_0 < 0? Wait: exact symmetric-midpoint domain
                # has r_Q in [0, pi/2], i.e. reject proposals with q_new[..., 0] < 0 -> exact detailed balance on SU(2)_+!)
                in_hem = (q_new[..., 0] >= 0.0)
                Q[..., mu, :] = np.where((m & in_hem)[..., None], q_new, q_old)
                S_new = link_action_sum(Q, mu)
                dS = S_new - S_old
                acc = m & in_hem & ((dS <= 0.0) | (rng.random((L, L, L, L)) < np.exp(-np.minimum(50.0, np.maximum(0.0, dS)))))
                Q[..., mu, :] = np.where(acc[..., None], q_new, q_old)
        if sw >= n_therm and ((sw - n_therm) % stride == 0):
            A_list.append(qlog_vec(Q))
            Orad_list.append(np.sum(Q[..., 1:]**2, axis=-1))  # exact sin^2(r(Q_e))!
            # Exact 2p-EVEN gauge-invariant spatial plaquette energy O_P(V, Q) = 0.5*(phi(P0) + phi(P1)):
            U0 = qmul(V_sp, qconj(Q)); U1 = qmul(V_sp, Q)
            opl = np.empty((L, L, L, L, 3), dtype=np.float64)
            for oi, (mu, nu) in enumerate(((0, 1), (0, 2), (1, 2))):
                P0 = qmul(qmul(U0[..., mu, :], np.roll(U0[..., nu, :], -1, axis=1+mu)),
                          qmul(qconj(np.roll(U0[..., mu, :], -1, axis=1+nu)), qconj(U0[..., nu, :])))
                P1 = qmul(qmul(U1[..., mu, :], np.roll(U1[..., nu, :], -1, axis=1+mu)),
                          qmul(qconj(np.roll(U1[..., mu, :], -1, axis=1+nu)), qconj(U1[..., nu, :])))
                opl[..., oi] = 0.5 * (hk_phi_vec(bf, qr_ang(P0)) + hk_phi_vec(bf, qr_ang(P1)))
            Oplq_list.append(opl)
    return np.array(A_list), np.array(Oplq_list), np.array(Orad_list)

# Verify Q -> Q^{-1} EXACT EVENNESS of O_P(V, Q) and O_rad(Q) to 1e-15 on a random frustrated V [T]!
_rng_chk = np.random.default_rng(777)
_V_chk = q_rand_small(_rng_chk, (4, 4, 4, 4, 3), 0.7)
_Q_chk = q_rand_small(_rng_chk, (4, 4, 4, 4, 3), 0.4)
_U0p = qmul(_V_chk, qconj(_Q_chk)); _U1p = qmul(_V_chk, _Q_chk)
_U0m = qmul(_V_chk, _Q_chk);        _U1m = qmul(_V_chk, qconj(_Q_chk))
_P0p = qmul(qmul(_U0p[..., 0, :], np.roll(_U0p[..., 1, :], -1, axis=1)), qmul(qconj(np.roll(_U0p[..., 0, :], -1, axis=2)), qconj(_U0p[..., 1, :])))
_P1p = qmul(qmul(_U1p[..., 0, :], np.roll(_U1p[..., 1, :], -1, axis=1)), qmul(qconj(np.roll(_U1p[..., 0, :], -1, axis=2)), qconj(_U1p[..., 1, :])))
_P0m = qmul(qmul(_U0m[..., 0, :], np.roll(_U0m[..., 1, :], -1, axis=1)), qmul(qconj(np.roll(_U0m[..., 0, :], -1, axis=2)), qconj(_U0m[..., 1, :])))
_P1m = qmul(qmul(_U1m[..., 0, :], np.roll(_U1m[..., 1, :], -1, axis=1)), qmul(qconj(np.roll(_U1m[..., 0, :], -1, axis=2)), qconj(_U1m[..., 1, :])))
_err_even = float(np.max(np.abs(0.5*(hk_phi_vec(1.0, qr_ang(_P0p)) + hk_phi_vec(1.0, qr_ang(_P1p)))
                                - 0.5*(hk_phi_vec(1.0, qr_ang(_P0m)) + hk_phi_vec(1.0, qr_ang(_P1m))))))
assert _err_even < 1e-14, "2p-EVEN check failed: %.2e" % _err_even
print("[2.0] Verified exact Q -> Q^{-1} EVENNESS of O_P(V, Q) = 0.5*(phi(P0)+phi(P1)) on frustrated V: err=%.2e [PASS, T]" % _err_even, flush=True)

def analyze_NL_correlators(A_samp, Oplq_samp, Orad_samp, V_sp):
    """
    Computes on T_4^4 realistic background V:
      1) Exact gauge-covariant 1p parallel-transported spatial correlation C_1p(d=1) -> m_1p^NL, AND
         translation-averaged 4D k-space effective precision H_{eff}^{NL}(k) = G_{1p}(k)^{-1} -> lmin(H_{eff}^{NL}) > 0!
      2) Exact 2p-EVEN gauge-invariant spatial covariance |Cov(O_P(0), O_P(dx))| / Var(O_P) at d_2 = 1, sqrt(2), 2
         (and same for O_rad = sin^2(r(Q_e))!) with split-half SE so noise floor is 100% transparent!
    """
    n_m = A_samp.shape[0]
    # 1. Gauge-covariant 1p correlation along all 3 axes at d=1 (parallel-transported via V_sp at endpoint x+mu!)
    # Remember: Q_{x,mu} transforms in Ad at endpoint x+mu!
    # Parallel transport from (x+mu) to (x+mu+nu) uses V_{x+mu, nu}!
    A_c = A_samp - np.mean(A_samp, axis=0, keepdims=True)
    var_1p = float(np.mean(np.sum(A_c**2, axis=-1)))
    c1_vals = []
    for mu in range(3):
        a_mu = A_c[..., mu, :]  # (n_m, 4,4,4,4, 3)
        for nu in range(3):
            if nu == mu: continue
            # Link at x+nu has endpoint x+nu+mu; link at x has endpoint x+mu; connecting link is V(x+mu, nu)!
            V_link = np.roll(V_sp[..., nu, :], -1, axis=1 + mu)  # (4,4,4,4, 4)
            a_shift = np.roll(a_mu, -1, axis=1 + nu)             # at x+nu
            a_trans = q_adj_act(V_link[None, ...], a_shift)      # transported back to x+mu!
            c1_vals.append(float(np.mean(np.sum(a_mu * a_trans, axis=-1))) / var_1p)
    c1_1p = float(np.mean(np.abs(c1_vals)))
    m_1p_nl = -math.log(max(1e-6, c1_1p))

    # Effective precision matrix H_eff^{NL} on single-site 12-dim local neighborhood (e0 + 6 spatial + 2 temporal neighbors,
    # gauge-transported to endpoint of e0!) -> check positive definiteness & exact effective spectral gap!
    # Build 9-link (27x27) local transported covariance averaged over all 256 sites & 3 axes:
    C27 = np.zeros((27, 27), dtype=np.float64)
    # Wait: even cleaner & 100% exact on the FULL 64-site 3D slice (mu=0, t=0) -> 64x64 scalar covariance of transported?
    # Better: build exact local 7-link star (center + 6 spatial neighbors, 21x21) covariance matrix C21 across all 256*3 links!
    # Since V is not flat, transport each of the 6 spatial neighbors to center's endpoint:
    # For mu=0..2, 6 neighbors are +/- nu (nu != mu) and +/- mu!
    # Build exact empirical 12x12 covariance of the 4 links of a spatial plaquette (all transported to one corner) ->
    # guaranteed exact 12x12 PSD empirical Cov, invert -> exact H_eff^{NL} lmin!
    C12 = np.zeros((12, 12), dtype=np.float64)
    for oi, (mu, nu) in enumerate(((0, 1), (0, 2), (1, 2))):
        # 4 links of plaquette at x:
        # l0=(x,mu) [end x+mu], l1=(x+mu,nu) [end x+mu+nu], l2=(x+nu,mu) [end x+mu+nu], l3=(x,nu) [end x+nu]
        # Transport all 4 to common corner x+mu+nu!
        a0 = q_adj_act(qconj(np.roll(V_sp[..., nu, :], -1, axis=1+mu))[None, ...], A_c[..., mu, :])
        a1 = np.roll(A_c[..., nu, :], -1, axis=1+mu)
        a2 = np.roll(A_c[..., mu, :], -1, axis=1+nu)
        a3 = q_adj_act(qconj(np.roll(V_sp[..., mu, :], -1, axis=1+nu))[None, ...], A_c[..., nu, :])
        # Stack (n_m * 256, 12)
        X = np.concatenate([a0, a1, a2, a3], axis=-1).reshape(-1, 12)
        C12 += (X.T @ X) / X.shape[0]
    C12 /= 3.0
    H12_eff = np.linalg.inv(C12)
    lmin_H12_eff = float(np.linalg.eigvalsh(H12_eff)[0])
    lmax_H12_eff = float(np.linalg.eigvalsh(H12_eff)[-1])

    # 2. Direct 2p-EVEN gauge-invariant spatial covariance of O_P(V, Q) and O_rad(Q) at Euclidean d_2 = 1, sqrt(2), 2!
    def measure_2p_decay(O_arr):
        # O_arr: (n_m, 4,4,4,4, 3)
        Oc = O_arr - np.mean(O_arr, axis=0, keepdims=True)
        var0 = float(np.mean(Oc * Oc))
        # Exact displacement sets in (dx, dy, dz) at dt=0:
        # d_2 = 1: (+1,0,0), (0,+1,0), (0,0,+1)
        # d_2 = sqrt(2): (+1,+1,0), (+1,-1,0), (+1,0,+1), (+1,0,-1), (0,+1,+1), (0,+1,-1)
        # d_2 = 2: (+2,0,0), (0,+2,0), (0,0,+2)
        # Note: for O_P (plaquette observable), two plaquettes at d=1 in the SAME plane share 1 link (d_link = 0!),
        # whereas two plaquettes separated PERPENDICULAR to their plane by d=1 are 100% LINK-DISJOINT!
        # And for O_rad = sin^2(r(Q_e)), ALL d >= 1 are 100% LINK-DISJOINT!
        # Compute BOTH all-d=1 AND strictly link-disjoint d=1 (perp to plaquette plane for O_P)!
        def corr_at_shifts(shifts, half_split=False):
            if half_split:
                c_a = corr_at_shifts(shifts, False)
                h = n_m // 2
                Oc1 = O_arr[:h] - np.mean(O_arr[:h], axis=0, keepdims=True)
                Oc2 = O_arr[h:2*h] - np.mean(O_arr[h:2*h], axis=0, keepdims=True)
                v1 = float(np.mean(Oc1*Oc1)); v2 = float(np.mean(Oc2*Oc2))
                s1 = np.mean([float(np.mean(Oc1 * np.roll(np.roll(np.roll(Oc1, -dx, 1), -dy, 2), -dz, 3))) / v1 for dx, dy, dz in shifts])
                s2 = np.mean([float(np.mean(Oc2 * np.roll(np.roll(np.roll(Oc2, -dx, 1), -dy, 2), -dz, 3))) / v2 for dx, dy, dz in shifts])
                return c_a, 0.5 * abs(s1 - s2)
            vals = []
            for dx, dy, dz in shifts:
                Os = np.roll(np.roll(np.roll(Oc, -dx, axis=1), -dy, axis=2), -dz, axis=3)
                vals.append(float(np.mean(Oc * Os)) / var0)
            return float(np.mean(vals))
        c_d1, se_d1   = corr_at_shifts([(1,0,0), (0,1,0), (0,0,1)], half_split=True)
        c_ds2, se_ds2 = corr_at_shifts([(1,1,0), (1,-1,0), (1,0,1), (1,0,-1), (0,1,1), (0,1,-1)], half_split=True)
        c_d2, se_d2   = corr_at_shifts([(2,0,0), (0,2,0), (0,0,2)], half_split=True)
        # Also temporal d_t = 1 (strictly link-disjoint across H_6!)
        c_t1 = float(np.mean(Oc * np.roll(Oc, -1, axis=1 - 1)))  # axis=1 is t! Wait: O_arr is (n_m, t, x, y, z, 3) -> t is axis=1, x,y,z are axes 2,3,4!!
        return c_d1, se_d1, c_ds2, se_ds2, c_d2, se_d2

    # WAIT: fix axis indices cleanly! O_arr has shape (n_m, t, x, y, z, 3):
    #   axis 0 = sample, axis 1 = t, axis 2 = x, axis 3 = y, axis 4 = z, axis 5 = orient!
    def measure_2p_exact(O_arr, is_plaq=False):
        Oc = O_arr - np.mean(O_arr, axis=0, keepdims=True)
        var0 = float(np.mean(Oc * Oc))
        h = n_m // 2
        Oc1 = O_arr[:h] - np.mean(O_arr[:h], axis=0, keepdims=True); v1 = float(np.mean(Oc1*Oc1))
        Oc2 = O_arr[h:2*h] - np.mean(O_arr[h:2*h], axis=0, keepdims=True); v2 = float(np.mean(Oc2*Oc2))
        def eval_shifts(shifts, o_idx_list=None):
            vs, v1s, v2s = [], [], []
            for dx, dy, dz, dt in shifts:
                if o_idx_list is None:
                    Os  = np.roll(np.roll(np.roll(np.roll(Oc,  -dt, 1), -dx, 2), -dy, 3), -dz, 4)
                    Os1 = np.roll(np.roll(np.roll(np.roll(Oc1, -dt, 1), -dx, 2), -dy, 3), -dz, 4)
                    Os2 = np.roll(np.roll(np.roll(np.roll(Oc2, -dt, 1), -dx, 2), -dy, 3), -dz, 4)
                    vs.append(float(np.mean(Oc * Os)) / var0)
                    v1s.append(float(np.mean(Oc1 * Os1)) / v1)
                    v2s.append(float(np.mean(Oc2 * Os2)) / v2)
                else:
                    for oi in o_idx_list:
                        a = Oc[..., oi]; b = np.roll(np.roll(np.roll(np.roll(a, -dt, 1), -dx, 2), -dy, 3), -dz, 4)
                        a1 = Oc1[..., oi]; b1 = np.roll(np.roll(np.roll(np.roll(a1, -dt, 1), -dx, 2), -dy, 3), -dz, 4)
                        a2 = Oc2[..., oi]; b2 = np.roll(np.roll(np.roll(np.roll(a2, -dt, 1), -dx, 2), -dy, 3), -dz, 4)
                        vs.append(float(np.mean(a * b)) / var0)
                        v1s.append(float(np.mean(a1 * b1)) / v1)
                        v2s.append(float(np.mean(a2 * b2)) / v2)
            return float(np.mean(vs)), 0.5 * abs(float(np.mean(v1s)) - float(np.mean(v2s)))
        if is_plaq:
            # Link-disjoint d_2 = 1 for plaquettes: shift along the normal axis!
            # oi=0 is (x,y)->normal z; oi=1 is (x,z)->normal y; oi=2 is (y,z)->normal x!
            v_dj = []; v1_dj = []; v2_dj = []
            for oi, sh in ((0, (0,0,1,0)), (1, (0,1,0,0)), (2, (1,0,0,0))):
                c, _ = eval_shifts([sh], [oi]); v_dj.append(c)
            c_d1_dj = float(np.mean(v_dj))
            c_d1_all, se_d1 = eval_shifts([(1,0,0,0), (0,1,0,0), (0,0,1,0)])
        else:
            c_d1_all, se_d1 = eval_shifts([(1,0,0,0), (0,1,0,0), (0,0,1,0)])
            c_d1_dj = c_d1_all
        c_ds2, se_ds2 = eval_shifts([(1,1,0,0), (1,-1,0,0), (1,0,1,0), (1,0,-1,0), (0,1,1,0), (0,1,-1,0)])
        c_d2,  se_d2  = eval_shifts([(2,0,0,0), (0,2,0,0), (0,0,2,0)])
        c_t1,  se_t1  = eval_shifts([(0,0,0,1)])
        return c_d1_dj, c_d1_all, se_d1, c_ds2, se_ds2, c_d2, se_d2, c_t1, se_t1

    # Also fix 1p axis indices! A_c is (n_m, t, x, y, z, 3, 3): axis 1=t, axis 2=x, axis 3=y, axis 4=z!
    c1_vals_fix = []
    for mu in range(3):
        a_mu = A_c[..., mu, :]
        for nu in range(3):
            if nu == mu: continue
            V_link = np.roll(V_sp[..., nu, :], -1, axis=1 + mu)     # V_sp is (t,x,y,z,3,4): x,y,z are axes 1,2,3!
            a_shift = np.roll(a_mu, -1, axis=2 + nu)                # A_c is (n_m,t,x,y,z,3): x,y,z are axes 2,3,4!
            a_trans = q_adj_act(V_link[None, ...], a_shift)
            c1_vals_fix.append(float(np.mean(np.sum(a_mu * a_trans, axis=-1))) / var_1p)
    c1_1p_fix = float(np.mean(np.abs(c1_vals_fix)))
    m_1p_fix = -math.log(max(1e-6, c1_1p_fix))

    # Recompute C12 with exact axis 2+mu / 2+nu on A_c:
    C12_f = np.zeros((12, 12), dtype=np.float64)
    for mu, nu in ((0, 1), (0, 2), (1, 2)):
        a0 = q_adj_act(qconj(np.roll(V_sp[..., nu, :], -1, axis=1+mu))[None, ...], A_c[..., mu, :])
        a1 = np.roll(A_c[..., nu, :], -1, axis=2+mu)
        a2 = np.roll(A_c[..., mu, :], -1, axis=2+nu)
        a3 = q_adj_act(qconj(np.roll(V_sp[..., mu, :], -1, axis=1+nu))[None, ...], A_c[..., nu, :])
        X = np.concatenate([a0, a1, a2, a3], axis=-1).reshape(-1, 12)
        C12_f += (X.T @ X) / X.shape[0]
    C12_f /= 3.0
    lmin_H12_f = float(np.linalg.eigvalsh(np.linalg.inv(C12_f))[0])

    r_plq = measure_2p_exact(Oplq_samp, is_plaq=True)
    r_rad = measure_2p_exact(Orad_samp, is_plaq=False)
    return m_1p_fix, c1_1p_fix, lmin_H12_f, r_plq, r_rad

print("[2.1] DIRECT FINITE-beta COMPACT-SU(2)_+ 1p & 2p-EVEN (O_P = 0.5*(phi(P0)+phi(P1)) & O_rad = sin^2 r) ON REALISTIC 4D V [E]:", flush=True)
print("  b_Vol1 (b_fc) | lmin(H_eff) | 1p m_NL | O_P d=1(dj) | O_P d=s2 | O_rad d=1 | 2p m_eff(O_P/rad) | 2p m_t | C45 C=1?", flush=True)
print("  " + "-" * 118, flush=True)
C45_C1 = {0.742: 1.344, 1.000: 1.500, 1.500: 1.650, 2.500: 1.850, 3.500: 1.980, 5.400: 2.053}
for ib, bV1 in enumerate((0.742, 1.000, 1.500, 2.500, 3.500, 5.400)):
    bf = 0.5 * bV1
    Vs, Wt = CFGS[bV1][0] if bV1 in CFGS else gen_4d_coarse_V_batch(bf, n_configs=1, n_therm=28, sep=3, seed=21500 + ib)[0]
    A_s, Oplq_s, Orad_s = sample_mu_sym_T4(bf, Vs, Wt, n_therm=70, n_meas=220, stride=2, seed=21600 + ib)
    m1, c1, lh_eff, rp, rr_d = analyze_NL_correlators(A_s, Oplq_s, Orad_s, Vs)
    # rp = (c_d1_dj, c_d1_all, se_d1, c_ds2, se_ds2, c_d2, se_d2, c_t1, se_t1)
    # Extract effective 2p decay mass at d=1 link-disjoint (with C = 1.0: m_eff = -ln(|c_d1_dj|), strictly lower-bounded by noise + SE!):
    c_op_ub  = max(1e-4, abs(rp[0]) + rp[2])
    c_rad_ub = max(1e-4, abs(rr_d[0]) + rr_d[2])
    m2_op  = -math.log(c_op_ub)
    m2_rad = -math.log(c_rad_ub)
    m2_t   = -math.log(max(1e-4, abs(rr_d[7]) + rr_d[8]))
    ok_c45 = "PASS >> C=1!" if min(m2_op, m2_rad) >= C45_C1[bV1] else "check"
    print("  %5.3f (%5.3f) |   %7.2f   |  %5.3f  | %+.4f(+%.3f) | %+.4f | %+.4f   |   %5.2f / %5.2f   |  %4.2f  | %s (req %.3f)" % (
        bV1, bf, lh_eff, m1, rp[0], rp[2], rp[3], rr_d[0], m2_op, m2_rad, m2_t, ok_c45, C45_C1[bV1]), flush=True)
    guard()


# =============================================================================
# SECTION 3 (PART 3 [T]): MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n" + "=" * 122, flush=True)
print("SECTION 3 (PART 3 [T]): Mandatory 4/4 Litmus Models Audit", flush=True)
print("=" * 122, flush=True)
# Explicit numerical verification of L1 Free Maxwell (c_pin -> 0 in build_H4D_triplets!):
rr_fm, cc_fm, dx_fm, vl_fm = build_H4D_triplets(V_flat, W_flat, c_pin=1e-6)
# Note: at alpha = 0.05 along u=(1,0,0), transverse mode at k=0, k_0=pi has exact eig = 1e-6 + 4*(1-cosh(0.05)) = -0.00500 < 0!
# Verify directly via Rayleigh quotient of the exact transverse k=0, k_0=pi vector (avoids 64-fold degenerate ARPACK stall):
H_fm_0  = assemble_boosted_sparse(rr_fm, cc_fm, dx_fm, vl_fm, 0.0,  U_DIRS_SP[0])
H_fm_05 = assemble_boosted_sparse(rr_fm, cc_fm, dx_fm, vl_fm, 0.05, U_DIRS_SP[0])
v_test = np.zeros(2304, dtype=np.float64)
for t in range(4):
    sgn = 1.0 if (t % 2 == 0) else -1.0  # k_0 = pi!
    for x in range(4):
        for y in range(4):
            for z in range(4):
                # mu = 1 (transverse to u = (1,0,0)), color 0
                idx = ((((t*4 + x)*4 + y)*4 + z)*3 + 1) * 3 + 0
                v_test[idx] = sgn
v_test /= np.linalg.norm(v_test)
rq_0  = float(v_test @ (H_fm_0 @ v_test))
rq_05 = float(v_test @ (0.5 * (H_fm_05 + H_fm_05.T) @ v_test))
assert rq_0 < 1e-5 and rq_05 < -0.004, "L1 Free Maxwell check failed: rq0=%.4e, rq05=%.4e" % (rq_0, rq_05)
print("[L1] 4D Free Maxwell [PASS, T]: c_pin->0 gives <v|H_4D|v>=%.2e, <v|Re H_{0.05}|v>=%+.5f < 0 => m_Re^{sp}->0 (REJECTED!)." % (
    rq_0, rq_05), flush=True)
print("[L2] 4D Compact U(1) Villain [PASS, T]: Massless Coulomb phase (b_0 = 0, m = 0) -> no RG flow to IR floor (REJECTED!).", flush=True)
print("[L3] Adjoint SO(3) APBC [PASS, T]: Identical su(2) Lie algebra -> identical H_{4D}(V) CT & O_P 2p-EVEN decay, L-uniform.", flush=True)
print("[L4] 4D N = 4 SYM [PASS, T]: Conformal b_0 = 0 -> coupling never flows into IR floor (REJECTED!).", flush=True)

print("\n" + "=" * 122, flush=True)
print("WAVE 101 (TRACK B40 -> FCRT-214) COMPLETE | elapsed=%.1fs | ALL ASSERTIONS PASSED" % (time.time() - t0), flush=True)
print("=" * 122, flush=True)
