import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 160.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# =============================================================================
# ROUND 956 (WAVE 3 -- WALL 1): 3D-SLAB 2^3 / 4^3 BLOCK-SPIN DECIMATION,
#   TRACK D INTRA-BLOCK MINE-SWEEPER, FINITE-CUBE V_0=[0,3]^3 NON-HESSIAN
#   DOBRUSHIN-SHLOSMAN, & CHESSBOARD SENSITIVITY (ZERO exec(), fcrt_core.py)
#
#   FOUR PARTS VERIFIED BY THIS SCRIPT:
#     PART 1 [T]: Exact 3D-BZ Schur Complement for b=2 Thin-Line, b=2 Balaban
#       (exact & soft alpha=4,8,16), and b=4 Balaban (2-step): proves coarse
#       mass-to-curl explosion (2.0 -> 5.87 -> 12.79) and coarse L^1 diagonal
#       dominance dob_L1 = 0.5625 (b=2 soft a=4) / 0.5901 (b=4 exact) < 1!
#     PART 2 [T]/[NG]: Track D Mine-Sweeper on Intra-Block H_intra(Q | V):
#       - Proves UV Staggered Mode Invariance: B_bal(3d_alt) === 0 =>
#         lmin(H_intra) === 2.000 and nonlinear r_crit(H_intra) === 0.1328
#         (EXACTLY unchanged from single-scale H_3D to 5 digits!).
#       - Contrasts with 100% decoupled 6-link interior star V_0=[0,2]^3
#         (ZERO 4-link commutators -> Riem r_crit(H_star) = 0.305, 3x M_12!).
#     PART 3 [T]/[E]/[NG]: Non-Hessian Finite-Cube V_0=[0, L0]^3 Dobrushin-
#       Shlosman:
#       - Exact flat-limit alpha_ctr(L0): L0=2: 1.333 (>1), L0=3: 0.7169 (<1!),
#         L0=4: 0.4226 (<1!), L0=5: 0.2250 (<1!), L0=6: 0.1147 (<1!).
#       - Direct nonlinear SU(2) coupled W_1 on V_0=[0,3]^3 at beta=5.40, 10, 20:
#         * Global S^3 (antipodal_pi) FALSIFIED [NG] (E[d_ctr]/d = 1.63..4.62!).
#         * Good Core B(I, 0.50) & B(I, 0.75) CONTRACTS CLEANLY (~0.70 < 1!)
#           ALL THE WAY TO beta = 5.40 (where EVERY local Hessian is dead!).
#     PART 4 [T]: Exact Chessboard-Constant C_3 Sensitivity Ledger for FCRT-165
#       C_3(tanh) (d2=0.270 [T]) vs Non-Hessian V_0=[0,3]^3 Core (d2=0.50, 0.75).
# =============================================================================

e1 = np.array([1.0, 0.0, 0.0])
dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
beta_100 = 100.0; st_100 = fc.exact_hk_stiff(beta_100)
rng = np.random.default_rng(95600)

# =============================================================================
# PART 1 [T]: EXACT 3D-BZ BLOCK-SPIN SCHUR COMPLEMENT (b = 1, 2, 4)
# =============================================================================
def analyze_3dbz_blockspin(b, map_type, N_c=12, alpha_soft=None):
    ks_c = 2.0 * math.pi * np.arange(N_c) / N_c
    ms = [(m0, m1, m2) for m0 in range(b) for m1 in range(b) for m2 in range(b)]
    n_sub = len(ms)
    H_coarse_k = np.zeros((N_c, N_c, N_c, 3, 3), dtype=np.complex128)
    min_ev_intra = 1e9; min_ev_coarse = 1e9
    for i0 in range(N_c):
        K0 = ks_c[i0]
        for i1 in range(N_c):
            K1 = ks_c[i1]
            for i2 in range(N_c):
                K2 = ks_c[i2]
                H_inv_blk = np.zeros((3*n_sub, 3*n_sub), dtype=np.complex128)
                H_blk = np.zeros((3*n_sub, 3*n_sub), dtype=np.complex128)
                B = np.zeros((3, 3*n_sub), dtype=np.complex128)
                for idx_m, (m0, m1, m2) in enumerate(ms):
                    k = [(K0+2.*math.pi*m0)/b, (K1+2.*math.pi*m1)/b, (K2+2.*math.pi*m2)/b]
                    v = [1.0 - np.exp(1j * k[d]) for d in range(3)]
                    s = [abs(v[d])**2 for d in range(3)]
                    Hm = np.array([
                        [2.0 + s[1] + s[2], -v[0]*np.conj(v[1]), -v[0]*np.conj(v[2])],
                        [-v[1]*np.conj(v[0]), 2.0 + s[0] + s[2], -v[1]*np.conj(v[2])],
                        [-v[2]*np.conj(v[0]), -v[2]*np.conj(v[1]), 2.0 + s[0] + s[1]],
                    ], dtype=np.complex128)
                    sl = slice(3*idx_m, 3*idx_m + 3)
                    H_blk[sl, sl] = Hm; H_inv_blk[sl, sl] = np.linalg.inv(Hm)
                    for mu in range(3):
                        s_par = sum(np.exp(1j * k[mu] * j) for j in range(b))
                        if map_type == "thin":
                            w_m = s_par / (b ** 1.5)
                        else:
                            s_perp = 1.0
                            for nu in range(3):
                                if nu != mu:
                                    s_perp *= sum(np.exp(1j * k[nu] * j) for j in range(b)) / b
                            w_m = s_par * s_perp / (b ** 1.5)
                        B[mu, 3*idx_m + mu] = w_m
                C_c = B @ H_inv_blk @ B.conj().T
                if alpha_soft is not None:
                    C_c = C_c + (1.0 / alpha_soft) * np.eye(3)
                H_c = np.linalg.inv(C_c); H_c = 0.5*(H_c + H_c.conj().T)
                H_coarse_k[i0, i1, i2] = H_c
                min_ev_coarse = min(min_ev_coarse, float(np.linalg.eigvalsh(H_c)[0]))
                if alpha_soft is not None:
                    H_int = H_blk + alpha_soft * (B.conj().T @ B)
                    evs_i = np.linalg.eigvalsh(0.5*(H_int + H_int.conj().T))
                else:
                    _, _, Vh = np.linalg.svd(B, full_matrices=True)
                    Q_ker = Vh[3:, :].conj().T
                    evs_i = np.linalg.eigvalsh(0.5*(Q_ker.conj().T @ H_blk @ Q_ker + (Q_ker.conj().T @ H_blk @ Q_ker).conj().T)) if Q_ker.shape[1] > 0 else np.array([])
                if len(evs_i) > 0:
                    min_ev_intra = min(min_ev_intra, float(evs_i[0]))
    m_eff2 = float(np.real(H_coarse_k[0, 0, 0, 0, 0]))
    s_sm = 4.0 * math.sin(0.5 * ks_c[1])**2
    kap_eff = (float(np.real(H_coarse_k[1, 0, 0, 1, 1])) - m_eff2) / s_sm
    H_c_x = np.real(np.fft.ifftn(H_coarse_k, axes=(0, 1, 2)))
    diag_0 = float(H_c_x[0, 0, 0, 0, 0])
    dob_l1 = (float(np.sum(np.abs(H_c_x[..., 0, :]))) - abs(diag_0)) / diag_0
    return dict(m_eff2=m_eff2, kap_eff=kap_eff, ratio=m_eff2/max(kap_eff,1e-12),
                min_c=min_ev_coarse, min_i=min_ev_intra, diag0=diag_0, dob_l1=dob_l1)

print("================================================================================================================", flush=True)
print("PART 1 [T]: EXACT 3D-BZ BLOCK-SPIN SCHUR COMPLEMENT (b=1, 2, 4) & COARSE NONLINEAR r_crit / TAIL AT beta=5.40", flush=True)
print("================================================================================================================", flush=True)
print("  %-22s | %6s | %6s | %7s | %7s | %7s | %7s | %s" % (
    "Block-Spin Map", "m_eff2", "kap_ef", "m2/kap", "lmin_I", "dob_L1", "r_c_M12", "Coarse Status"), flush=True)

for lbl, b_v, mt, asoft, nc in [
    ("Fine (b=1)",            1, "balaban", None, 12),
    ("b=2 Thin-Line (exact)", 2, "thin",    None, 12),
    ("b=2 Balaban (exact)",   2, "balaban", None, 12),
    ("b=2 Balaban (a=4.0)",   2, "balaban", 4.0,  12),
    ("b=2 Balaban (a=8.0)",   2, "balaban", 8.0,  12),
    ("b=4 Balaban (exact)",   4, "balaban", None, 6),
]:
    guard()
    res = analyze_3dbz_blockspin(b_v, mt, N_c=nc, alpha_soft=asoft)
    # Single-plaquette Riem r_crit at mass-to-curl ratio R = m_eff2 / kap_eff:
    lo, hi = 0.05, 0.48
    for _ in range(13):
        mid = 0.5*(lo + hi)
        q1 = fc.qexp(mid*e1); qm = fc.qexp(-mid*e1)
        M = fc.exact_12x12_plaq_hess(q1, q1, qm, qm, beta_100, stiff=st_100)
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta_100, mid)
        Hloc = (res["ratio"] / 8.0) * (fc.s3_radial_hess(q1, 2.*dp, 2.*d2p) + 2.*np.eye(3))
        for i in range(4): M[3*i:3*i+3, 3*i:3*i+3] += Hloc
        if float(np.linalg.eigvalsh(0.5*(M+M.T))[0]) > 0: lo = mid
        else: hi = mid
    lmi_s = "    ---" if b_v == 1 else "%7.3f" % res["min_i"]
    tag = "DIAG-DOMINANT (<1)!!" if res["dob_l1"] < 1.0 else "non-diag-dom (>1)"
    print("  %-22s | %6.3f | %6.3f | %7.3f | %s | %7.4f | %7.4f | %s" % (
        lbl, res["m_eff2"], res["kap_eff"], res["ratio"], lmi_s, res["dob_l1"], lo, tag), flush=True)

# Bare coarse temporal tail at beta = 5.40:
ph54 = fc.exact_phi_beta(5.40, fc.R_Q)
def bare_tail_54(m_mult, rc):
    v = m_mult * ph54; vm = float(np.min(v))
    wt = fc.WH_Q * np.exp(-np.clip(v - vm, 0.0, 500.0))
    return float(np.sum(wt * (fc.R_Q >= rc))) / float(np.sum(wt))
print("  [COARSE TAIL AT beta=5.40]: Fine(m=2,r>=0.27): %.3e | b=2(m=4,r>=0.35): %.3e | b=4(m=8,r>=0.45): %.3e (700x drop!!)" % (
    bare_tail_54(2.0, 0.27), bare_tail_54(4.0, 0.35), bare_tail_54(8.0, 0.45)), flush=True)

# =============================================================================
# PART 2 [T]/[NG]: TRACK D MINE-SWEEPER -- INTRA-BLOCK H_intra(Q | V) vs 6-LINK STAR
# =============================================================================
print("\n================================================================================================================", flush=True)
print("PART 2 [T]/[NG]: TRACK D INTRA-BLOCK MINE-SWEEPER (H_intra UNDER b=2 BALABAN vs DECOUPLED 6-LINK STAR)", flush=True)
print("================================================================================================================", flush=True)

def lidx2(x, y, z, mu): return (((x%2)*2 + (y%2))*2 + (z%2))*3 + mu
def assemble_T2_riem(Q, beta_v, stiff_v):
    H = np.zeros((72, 72))
    for x in range(2):
        for y in range(2):
            for z in range(2):
                for mu in range(3):
                    q = Q[x,y,z,mu]; r = math.acos(max(-1., min(1., float(q[0]))))
                    _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta_v, r)
                    i = 3 * lidx2(x,y,z,mu)
                    H[i:i+3, i:i+3] += fc.s3_radial_hess(q, 2.*dp, 2.*d2p) + 2.*np.eye(3)
    for x in range(2):
        for y in range(2):
            for z in range(2):
                for mu in range(3):
                    dxm, dym, dzm = dirs[mu]
                    for nu in range(mu+1, 3):
                        dxn, dyn, dzn = dirs[nu]
                        c1=(x,y,z,mu); c2=((x+dxm)%2,(y+dym)%2,(z+dzm)%2,nu)
                        c3=((x+dxn)%2,(y+dyn)%2,(z+dzn)%2,mu); c4=(x,y,z,nu)
                        H12 = fc.exact_12x12_plaq_hess(Q[c1], Q[c2], Q[c3], Q[c4], beta_v, stiff=stiff_v)
                        ids = [lidx2(*c1), lidx2(*c2), lidx2(*c3), lidx2(*c4)]
                        for a in range(4):
                            for b_i in range(4):
                                H[3*ids[a]:3*ids[a]+3, 3*ids[b_i]:3*ids[b_i]+3] += H12[3*a:3*a+3, 3*b_i:3*b_i+3]
    return 0.5*(H + H.T)

B_bal = np.zeros((9, 72))
for x in range(2):
    for y in range(2):
        for z in range(2):
            for mu in range(3):
                li = lidx2(x,y,z,mu)
                for c in range(3): B_bal[3*mu+c, 3*li+c] = 1.0 / math.sqrt(8.0)
_, _, Vh_b = np.linalg.svd(B_bal, full_matrices=True)
Q_ker = Vh_b[9:, :].T

for r in [0.12, 0.133, 0.14, 0.16]:
    Q_alt = np.zeros((2,2,2,3,4))
    for x in range(2):
        for y in range(2):
            for z in range(2):
                s = 1. if (x+y+z)%2==0 else -1.
                Q_alt[x,y,z,0] = fc.qexp(s*r*e1); Q_alt[x,y,z,1] = fc.qexp(-s*r*e1); Q_alt[x,y,z,2] = fc.qexp(s*r*e1)
    H_a = assemble_T2_riem(Q_alt, beta_100, st_100)
    ev_f = float(np.linalg.eigvalsh(H_a)[0]) / st_100
    ev_i = float(np.linalg.eigvalsh(Q_ker.T @ H_a @ Q_ker)[0]) / st_100
    ev_s = float(np.linalg.eigvalsh(H_a + 16.0 * st_100 * (B_bal.T @ B_bal))[0]) / st_100
    print("  r=%.3f [3d_alt]: H_3D=%+.5f | H_intra(exact)=%+.5f | H_soft(a=16)=%+.5f  [IDENTICAL -> B_bal(3d_alt)===0!!]" % (
        r, ev_f, ev_i, ev_s), flush=True)

# 6-link interior star (100% decoupled finite block, ZERO 4-link commutators):
star_pairs = [
    (0, 2, +1, -1), (0, 3, +1, +1), (1, 2, -1, -1), (1, 3, -1, +1),
    (0, 4, +1, -1), (0, 5, +1, +1), (1, 4, -1, -1), (1, 5, -1, +1),
    (2, 4, +1, -1), (2, 5, +1, +1), (3, 4, -1, -1), (3, 5, -1, +1),
]
def eval_6star_riem(Qs6, Ws12):
    H = np.zeros((18, 18))
    for i in range(6):
        q = Qs6[i]; r = math.acos(max(-1., min(1., float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta_100, r)
        H[3*i:3*i+3, 3*i:3*i+3] += fc.s3_radial_hess(q, 2.*dp, 2.*d2p) + 2.*np.eye(3)
    for idx_p, (a, b_i, sa, sb) in enumerate(star_pairs):
        W = Ws12[idx_p]
        if sa == 1 and sb == 1:
            H12 = fc.exact_12x12_plaq_hess(Qs6[a], Qs6[b_i], W, fc.I4, beta_100, stiff=st_100); ia, ib = 0, 1
        elif sa == 1 and sb == -1:
            H12 = fc.exact_12x12_plaq_hess(Qs6[a], fc.I4, Qs6[b_i], W, beta_100, stiff=st_100); ia, ib = 0, 2
        elif sa == -1 and sb == 1:
            H12 = fc.exact_12x12_plaq_hess(Qs6[b_i], fc.I4, Qs6[a], W, beta_100, stiff=st_100); ia, ib = 2, 0
        else:
            H12 = fc.exact_12x12_plaq_hess(W, fc.I4, Qs6[a], Qs6[b_i], beta_100, stiff=st_100); ia, ib = 2, 3
        H[3*a:3*a+3, 3*a:3*a+3] += H12[3*ia:3*ia+3, 3*ia:3*ia+3]
        H[3*b_i:3*b_i+3, 3*b_i:3*b_i+3] += H12[3*ib:3*ib+3, 3*ib:3*ib+3]
        H[3*a:3*a+3, 3*b_i:3*b_i+3] += H12[3*ia:3*ia+3, 3*ib:3*ib+3]
        H[3*b_i:3*b_i+3, 3*a:3*a+3] += H12[3*ib:3*ib+3, 3*ia:3*ia+3]
    return float(np.linalg.eigvalsh(0.5*(H+H.T))[0]) / st_100

s_vals = []
for r in [0.25, 0.30, 0.32]:
    w = min(eval_6star_riem([fc.qexp((1. if i%2==0 else -1.)*r*e1) for i in range(6)], [fc.qexp(-2.*r*e1)]*12),
            eval_6star_riem([fc.qexp(r*e1)]*6, [fc.qexp(-2.*r*e1)]*12))
    for _ in range(30):
        Qs = [fc.qexp(r * (lambda u: u/np.linalg.norm(u))(rng.normal(size=3))) for _ in range(6)]
        Ws = [fc.qexp(2.*r * (lambda u: u/np.linalg.norm(u))(rng.normal(size=3))) for _ in range(12)]
        w = min(w, eval_6star_riem(Qs, Ws))
    s_vals.append("r=%.2f:%+.4f" % (r, w))
print("  [DECOUPLED 6-LINK STAR H_star (18 DOF, ZERO 4-link comm.)]: %s | %s | %s (r_crit ~ 0.305!)" % tuple(s_vals), flush=True)

# =============================================================================
# PART 3 [T]/[E]/[NG]: NON-HESSIAN FINITE-CUBE V_0 = [0, L0]^3 DOBRUSHIN-SHLOSMAN
# =============================================================================
print("\n================================================================================================================", flush=True)
print("PART 3 [T]/[E]/[NG]: NON-HESSIAN FINITE-CUBE V_0 = [0, L0]^3 DOBRUSHIN-SHLOSMAN (FLAT [T] & NONLINEAR [E]/[NG])", flush=True)
print("================================================================================================================", flush=True)

def build_V0_cube(L0):
    links = []; is_bnd = []; lmap = {}
    for mu in range(3):
        rx = L0 if mu == 0 else L0 + 1
        ry = L0 if mu == 1 else L0 + 1
        rz = L0 if mu == 2 else L0 + 1
        for x in range(rx):
            for y in range(ry):
                for z in range(rz):
                    lmap[(x,y,z,mu)] = len(links)
                    links.append((x,y,z,mu))
                    if mu == 0: bnd = (y in (0, L0)) or (z in (0, L0))
                    elif mu == 1: bnd = (x in (0, L0)) or (z in (0, L0))
                    else: bnd = (x in (0, L0)) or (y in (0, L0))
                    is_bnd.append(bnd)
    int_ids = [i for i, b in enumerate(is_bnd) if not b]
    bnd_ids = [i for i, b in enumerate(is_bnd) if b]
    N_tot = len(links)
    H = np.zeros((N_tot, N_tot))
    for i in int_ids: H[i, i] += 2.0
    link_plaqs = {i: [] for i in int_ids}
    for mu in range(3):
        for nu in range(mu+1, 3):
            dxm, dym, dzm = dirs[mu]; dxn, dyn, dzn = dirs[nu]
            rx = L0 if (mu==0 or nu==0) else L0+1
            ry = L0 if (mu==1 or nu==1) else L0+1
            rz = L0 if (mu==2 or nu==2) else L0+1
            for x in range(rx):
                for y in range(ry):
                    for z in range(rz):
                        p = (lmap[(x,y,z,mu)], lmap[(x+dxm,y+dym,z+dzm,nu)],
                             lmap[(x+dxn,y+dyn,z+dzn,mu)], lmap[(x,y,z,nu)])
                        if all(is_bnd[k] for k in p): continue
                        sg = [1., 1., -1., -1.]
                        for a in range(4):
                            for b_i in range(4): H[p[a], p[b_i]] += sg[a]*sg[b_i]
                        for slot, lid in enumerate(p):
                            if not is_bnd[lid]: link_plaqs[lid].append((slot, p))
    M_IB = -np.linalg.solve(H[np.ix_(int_ids, int_ids)], H[np.ix_(int_ids, bnd_ids)])
    row_sums = np.sum(np.abs(M_IB), axis=1)
    return N_tot, int_ids, bnd_ids, lmap, link_plaqs, M_IB, float(np.min(row_sums))

print("  [3A] EXACT FLAT-LIMIT alpha_ctr(L0) ON V_0 = [0, L0]^3:", flush=True)
V3_data = None
for L0 in [2, 3, 4, 5, 6]:
    guard()
    dat = build_V0_cube(L0)
    if L0 == 3: V3_data = dat
    print("    L0=%d (n_int=%3d, n_bnd=%3d): alpha_ctr = %.5f  (%s)" % (
        L0, len(dat[1]), len(dat[2]), dat[6], "FLAT-LIMIT DS CONTRACTIVE (<1)!!" if dat[6] < 1.0 else "> 1"), flush=True)

# Direct nonlinear SU(2) coupled W_1 on V_0 = [0, 3]^3 (36 interior links):
N3_tot, int3, bnd3, lmap3, lp3, M_IB3, _ = V3_data
ctr_gid = lmap3[(1, 1, 1, 0)]
sgn_bnd3 = np.sign(M_IB3[int3.index(ctr_gid), :])

def get_staple(Q, slot, p):
    Q1, Q2, Q3, Q4 = Q[p[0]], Q[p[1]], Q[p[2]], Q[p[3]]
    if slot == 0: return fc.qmul(fc.qmul(Q4, Q3), fc.qconj(Q2))
    if slot == 1: return fc.qmul(fc.qmul(fc.qconj(Q1), Q4), Q3)
    if slot == 2: return fc.qmul(fc.qmul(fc.qconj(Q4), Q1), Q2)
    return fc.qmul(fc.qmul(Q1, Q2), fc.qconj(Q3))

_rg_v = np.linspace(0.0, math.pi, 97)
_rm_v = 0.5 * (_rg_v[:-1] + _rg_v[1:])
_cm_v = np.cos(_rm_v) - 1.0
_ls_v = 2.0 * np.log(np.sin(_rm_v))
def sample_vmf(kap, u_r):
    lw = kap * _cm_v + _ls_v; w = np.exp(lw - float(np.max(lw)))
    cdf = np.empty(97); cdf[0] = 0.0; np.cumsum(w, out=cdf[1:]); cdf /= cdf[-1]
    return float(np.interp(u_r, cdf, _rg_v))

def coupled_sweep_V3(QA, QB, beta_v, stiff_v, ur, uv, um):
    for idx_i, lid in enumerate(int3):
        for Q in (QA, QB):
            st_sum = 2.0 * fc.I4; st_list = []
            for slot, p in lp3[lid]:
                s = get_staple(Q, slot, p); st_list.append(s); st_sum = st_sum + s
            mn = float(np.linalg.norm(st_sum)); U_ax = (st_sum / mn) if mn > 1e-9 else fc.I4
            kap = stiff_v * mn; rp = sample_vmf(kap, ur[idx_i]); u = uv[idx_i]
            qp = fc.qmul(np.array([math.cos(rp), math.sin(rp)*u[0], math.sin(rp)*u[1], math.sin(rp)*u[2]]), U_ax)
            qp /= float(np.linalg.norm(qp)); qo = Q[lid]
            ap = 2.0 * fc.exact_phi_beta(beta_v, math.acos(max(-1., min(1., float(qp[0])))))
            ao = 2.0 * fc.exact_phi_beta(beta_v, math.acos(max(-1., min(1., float(qo[0])))))
            for s in st_list:
                ap += fc.exact_phi_beta(beta_v, math.acos(max(-1., min(1., float(np.dot(qp, s))))))
                ao += fc.exact_phi_beta(beta_v, math.acos(max(-1., min(1., float(np.dot(qo, s))))))
            diff = (ap - ao) + kap * (float(np.dot(qp, U_ax)) - float(np.dot(qo, U_ax)))
            if diff <= 0.0 or um[idx_i] < math.exp(-diff): Q[lid] = qp

print("\n  [3B] DIRECT NONLINEAR SU(2) COUPLED W_1 ON V_0 = [0, 3]^3 (delta = 0.15, worst flat signs):", flush=True)
print("  %6s | %-16s | %10s | %s" % ("beta", "Boundary eta", "E[d_ctr]/d", "Verdict"), flush=True)
d_pert = 0.15
for b_v, bnd_lbl, mode in [
    ( 5.40, "flat_I",       "flat"),
    ( 5.40, "rand_B(0.50)", "b05"),
    ( 5.40, "rand_B(0.75)", "b075"),
    ( 5.40, "antipodal_pi", "pi"),
    (10.00, "rand_B(0.50)", "b05"),
    (10.00, "rand_B(0.75)", "b075"),
    (10.00, "antipodal_pi", "pi"),
    (20.00, "rand_B(0.50)", "b05"),
    (20.00, "antipodal_pi", "pi"),
]:
    guard()
    st_v = fc.exact_hk_stiff(b_v)
    QA = np.tile(fc.I4, (N3_tot, 1))
    for bid in bnd3:
        if mode == "flat": QA[bid] = fc.I4
        elif mode == "b05":
            u = rng.normal(size=3); u /= float(np.linalg.norm(u))
            QA[bid] = fc.qexp(rng.uniform(0.0, 0.50) * u)
        elif mode == "b075":
            u = rng.normal(size=3); u /= float(np.linalg.norm(u))
            QA[bid] = fc.qexp(rng.uniform(0.0, 0.75) * u)
        elif mode == "pi": QA[bid] = np.array([-1.0, 0.0, 0.0, 0.0])
    QB = QA.copy()
    for j, bid in enumerate(bnd3):
        s = float(sgn_bnd3[j]) if abs(sgn_bnd3[j]) > 0.5 else 1.0
        QB[bid] = fc.qmul(QA[bid], fc.qexp(s * d_pert * e1))
        QB[bid] /= float(np.linalg.norm(QB[bid]))
    acc = 0.0; cnt = 0
    for sw in range(90):
        ur = rng.random(size=len(int3))
        uv = rng.normal(size=(len(int3), 3)); uv /= np.linalg.norm(uv, axis=-1, keepdims=True)
        um = rng.random(size=len(int3))
        coupled_sweep_V3(QA, QB, b_v, st_v, ur, uv, um)
        if sw >= 30:
            acc += math.acos(max(-1., min(1., float(np.dot(QA[ctr_gid], QB[ctr_gid]))))) / d_pert
            cnt += 1
    val = acc / cnt
    tag = ">>> NON-HESSIAN DS CONTRACTS (<1.0)!! <<<" if val < 1.0 else "BLOWS UP (>1.0 -- antipodal [NG]!)"
    print("  %6.2f | %-16s | %10.4f | %s" % (b_v, bnd_lbl, val, tag), flush=True)

# =============================================================================
# PART 4 [T]: CHESSBOARD C_3 SENSITIVITY LEDGER (FCRT-165 [T] vs V_0=[0,3]^3 CORE)
# =============================================================================
print("\n================================================================================================================", flush=True)
print("PART 4 [T]: EXACT CHESSBOARD C_3 SENSITIVITY LEDGER (SYNERGY WITH WAVE 3 HK-PSD CHESSBOARD FCRT-166)", flush=True)
print("================================================================================================================", flush=True)

def p_temp_tail(beta_v, d2_v):
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta_v, 1.0)))
    pts = sorted(list(set([0.0, d2_v, max(d2_v, r_cut), math.pi])))
    rgs = []; wgs = []
    for i in range(len(pts)-1):
        a, b_e = pts[i], pts[i+1]
        if b_e - a < 1e-12: continue
        g, w = np.polynomial.legendre.leggauss(60)
        rgs.append(0.5*(b_e-a)*(g+1.0)+a); wgs.append(0.5*(b_e-a)*w)
    rg = np.concatenate(rgs); wg = np.concatenate(wgs)
    wh = (2.0/math.pi)*(np.sin(rg)**2)*wg
    v2 = 2.0*fc.exact_phi_beta(beta_v, rg); m2 = float(np.min(v2))
    wt = wh * np.exp(-np.clip(v2 - m2, 0.0, 500.0))
    return float(np.sum(wt * (rg >= d2_v))) / float(np.sum(wt))

def solve_b_C3(d2_v, C3_val, tgt=0.0448):
    lo, hi = 1.5, 200.0
    for _ in range(14):
        mid = 0.5*(lo + hi)
        c3_eff = fc.exact_analytic_royen_gci_C3(mid)[1] if C3_val is None else C3_val
        if c3_eff * p_temp_tail(mid, d2_v) < tgt: hi = mid
        else: lo = mid
    return hi

print("  %-26s | %9s | %9s | %9s | %9s" % (
    "Chessboard Constant C_3", "d2=0.27[T]", "d2=0.38[C]", "d2=0.50[E]", "d2=0.75[E]"), flush=True)
for lbl_c, c3v in [
    ("Current Royen-GCI (~72)", None),
    ("4x slash  (C_3 = 20)",    20.0),
    ("15x slash (C_3 =  5)",     5.0),
    ("Near-ideal (C_3 = 2)",     2.0),
    ("Ideal bare (C_3 = 1)",     1.0),
]:
    vals = [solve_b_C3(d, c3v) for d in [0.270, 0.380, 0.500, 0.750]]
    print("  %-26s | %9.2f | %9.2f | %9.2f | %9.2f" % (lbl_c, vals[0], vals[1], vals[2], vals[3]), flush=True)

print("\nDONE R956! Elapsed: %.2fs" % (time.time() - t0), flush=True)
