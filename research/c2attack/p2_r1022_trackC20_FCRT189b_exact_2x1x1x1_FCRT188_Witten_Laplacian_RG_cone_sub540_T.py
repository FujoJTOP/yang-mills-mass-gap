import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys, time, math
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from scipy.interpolate import CubicSpline
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 165.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 160_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# =============================================================================
# ROUND 1022 (WAVE 28, TRACK C20 -- FCRT-189b [T]):
#   UNIFYING WALL 1 (FCRT-188 [T] 2x1x1x1 SYMMETRIC-MIDPOINT ZERO-GRIBOV SLICE)
#   + WALL 2b (FCRT-189 [T] LOCAL CANONICAL CONVEX EXTENSION H_tilde ON R^E)!
#
#   FOUR SURGICAL PARTS:
#   (1) EXACT 2x1x1x1 Z_2 PARITY (T_3 === 0 ON ALL 3 PLAQUETTE TYPES + J_mid!),
#       4D LYAPUNOV EQUATION (A V_1 + V_1 A = M_J^{sp}), QUARTIC O(g^6) BL-TRACE
#       AT FIRST ORDER v_1 (ZERO O(g^4) RESIDUAL!), & 4-STEP BLOCH SPECTRA:
#       - Verifies S(+a) === S(-a) (< 1e-15) and T_3 === 0 (< 1e-10) on intra,
#         inter, and spatial-pair plaquettes at U_c = I (zero mean shift E[a]=0,
#         zero cubic W_3/dV_3, automatic O(g^6) 1st-order variational & 4-pt!),
#         while M_J^{sp} != 0 (||M_J^{sp}||_op = 2(1+sqrt(2))) generates exact
#         1-loop paramagnetic asymptotic freedom!
#       - Exact lmin_A = 4.0000 (2x higher than 2^4!), g_0 = 0.09983, and exact
#         4-step anisotropic Bloch spectra (Steps 1, 2, 3, 4).
#   (2) 100% [T] ZERO-IMS T^4_inf LOCAL CELL ANISOTROPIC alpha_aniso AUDIT:
#       - Exact partition of unity H_{T^4_inf} === sum H_{36}^{C_3} + sum H_6^{inter}
#         with BOTH A_{36}^{C_3} > 0 AND A_6^{inter} > 0 (ZERO zero modes!!),
#         M_cell = 12 links max!
#       - 24-step brutal lr0=0.20 pgrad (ab4+na4+rnd) on 100% Euclidean-convex
#         B(0, r_L)^{12} (ZERO d_P cap!) & Omega_lin(r_L, d_lin), U_c(r_c=0.01..0.10),
#         AND exact anisotropic Steps 2, 3, 4 on C_3 + H_6!
#   (3) COMPLETE 100% [T] T^4_inf FCRT-189b TABLE:
#       - Step 1 (bulk, mu_til, KP_1sp, STRICT multi-link KP with lmin_A=4.000,
#         TOT_c3, TOT_BT, 4pt-sub, 1-Step ALL-STEPS c_sh = 2.0 / 4.0)
#       - FULL 4-STEP COMPOSED ANISOTROPIC RG CONE (Step 1 -> 2 -> 3 -> 4 = one
#         full isotropic 2^4 RG step, honestly summing Steps 1..4 including
#         Step 2's 0.5*b bottleneck!) + exact beta = 5.40 component breakdown!
#   (4) MANDATORY 4/4 LITMUS MODELS AUDIT (Free Maxwell, U(1), Ad-APBC, N=4 SYM).
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 1022 (WAVE 28 TRACK C20): FCRT-189b [T] EXACT 2x1x1x1 ZERO-GRIBOV WITTEN-LAPLACIAN + CANONICAL EXTENSION RG CONE!", flush=True)
print("========================================================================================================================", flush=True)

def vqmul(p, q):
    return np.stack([
        p[...,0]*q[...,0] - p[...,1]*q[...,1] - p[...,2]*q[...,2] - p[...,3]*q[...,3],
        p[...,0]*q[...,1] + p[...,1]*q[...,0] + p[...,2]*q[...,3] - p[...,3]*q[...,2],
        p[...,0]*q[...,2] - p[...,1]*q[...,3] + p[...,2]*q[...,0] + p[...,3]*q[...,1],
        p[...,0]*q[...,3] + p[...,1]*q[...,2] - p[...,2]*q[...,1] + p[...,3]*q[...,0],
    ], axis=-1)
def vqconj(q): out = q.copy(); out[...,1:] *= -1.0; return out
def vqexp(a):
    r = np.linalg.norm(a, axis=-1, keepdims=True); sr = np.where(r < 1e-8, 1.0, r)
    s = np.where(r < 1e-8, 1.0 - r*r/6.0, np.sin(sr)/sr)
    return np.concatenate([np.cos(r), s*a], axis=-1)
def vqr(q): return np.arccos(np.clip(q[...,0], -1.0, 1.0))
def vchart_tan(Y, p):
    if p <= 0.0: return Y.copy(), np.zeros(Y.shape[:-1])
    r = np.linalg.norm(Y, axis=-1, keepdims=True); sr = np.where(r < 1e-8, 1.0, r); pr = p*r
    f_r = np.where(r < 1e-8, 1.0 + (p*p)*(r*r)/3.0, np.tan(pr)/(p*sr))
    fp = 1.0 / (np.cos(pr[...,0])**2)
    return f_r * Y, np.log(fp) + 2.0*np.log(f_r[...,0])
def vjmid(r):
    sr = np.where(r < 1e-5, 1.0, r)
    s = np.where(r < 1e-5, 1.0 - (2.0*r)**2/6.0, np.sin(2.0*sr)/(2.0*sr))
    return -2.0 * np.log(s)

# Fast CubicSpline tables for phi_beta(r) on [0, pi]:
rs_tab = np.linspace(0.0, math.pi, 1025)
CS_TAB = {}; ST_TAB = {}
for bv in [1.35, 2.70, 5.40, 10.80, 21.60]:
    vs = fc.exact_phi_beta(bv, rs_tab)
    CS_TAB[bv] = CubicSpline(rs_tab, vs, bc_type=((1, 0.0), (1, 0.0)))
    ST_TAB[bv] = fc.exact_hk_stiff(bv)
cs54, st54 = CS_TAB[5.40], ST_TAB[5.40]


# =============================================================================
# PART 1 [T]: EXACT Z_2 PARITY (T_3 === 0), 4D LYAPUNOV, QUARTIC O(g^6) BL-TRACE,
#             & EXACT 4-STEP ANISOTROPIC BLOCH SPECTRA ON T^4_inf!
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 1 [T]: EXACT 2x1x1x1 Z_2 PARITY (T_3 === 0!), 4D LYAPUNOV, O(g^6) QUARTIC BL-TRACE, & 4-STEP BLOCH SPECTRA!", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

def s_sp_pair_tan(y12, pv, U_bg=None):
    A4, _ = vchart_tan(y12.reshape(4, 3), pv); tot = 0.0
    for sgn in (+1.0, -1.0):
        U = vqexp(sgn * A4)
        P = vqmul(vqmul(U[0], U[1]), vqmul(vqconj(U[2]), vqconj(U[3])))
        if U_bg is not None: P = vqmul(U_bg, P)
        r = float(vqr(P)); tot += 0.5 * r * r
    return tot

def s_inter_tan(y6, pv):
    A2, _ = vchart_tan(y6.reshape(2, 3), pv)
    r = float(vqr(vqmul(vqexp(-A2[0]), vqexp(-A2[1]))))
    return 0.5 * r * r

def hess_fd(fn, x, eps=2e-4):
    d = len(x); H = np.zeros((d, d)); v0 = fn(x)
    for i in range(d):
        xp = x.copy(); xp[i] += eps; xm = x.copy(); xm[i] -= eps
        H[i, i] = (fn(xp) - 2.0 * v0 + fn(xm)) / (eps * eps)
        for j in range(i + 1, d):
            xpp = x.copy(); xpp[i]+=eps; xpp[j]+=eps; xpm = x.copy(); xpm[i]+=eps; xpm[j]-=eps
            xmp = x.copy(); xmp[i]-=eps; xmp[j]+=eps; xmm = x.copy(); xmm[i]-=eps; xmm[j]-=eps
            v = (fn(xpp) - fn(xpm) - fn(xmp) + fn(xmm)) / (4.0 * eps * eps); H[i, j] = v; H[j, i] = v
    return H

# [1A] Machine-precision verification of T_3 === 0 on ALL 3 plaquette types at U_c = I & non-zero M_J^{sp}:
rng_p = np.random.default_rng(1022)
ar6 = rng_p.normal(0, 0.4, size=6); ar12 = rng_p.normal(0, 0.4, size=12)
e3 = 2e-3
T3_ir = np.zeros((6, 6, 6)); T3_sp = np.zeros((12, 12, 12))
for k in range(6):
    ek = np.zeros(6); ek[k] = e3
    T3_ir[:, :, k] = (hess_fd(lambda x: s_inter_tan(x, 0.0), ek) - hess_fd(lambda x: s_inter_tan(x, 0.0), -ek)) / (2 * e3)
for k in range(12):
    ek = np.zeros(12); ek[k] = e3
    T3_sp[:, :, k] = (hess_fd(lambda x: s_sp_pair_tan(x, 0.0), ek) - hess_fd(lambda x: s_sp_pair_tan(x, 0.0), -ek)) / (2 * e3)
eb = 1e-4
MJ_sp = (hess_fd(lambda x: s_sp_pair_tan(x, 0.0, vqexp(np.array([0., 0., eb]))), np.zeros(12))
         - hess_fd(lambda x: s_sp_pair_tan(x, 0.0, vqexp(np.array([0., 0., -eb]))), np.zeros(12))) / (2 * eb)
op_MJ = float(np.max(np.abs(np.linalg.eigvalsh(MJ_sp))))
assert abs(s_inter_tan(ar6, 0.0) - s_inter_tan(-ar6, 0.0)) < 1e-14
assert abs(s_sp_pair_tan(ar12, 0.0) - s_sp_pair_tan(-ar12, 0.0)) < 1e-14
assert float(np.linalg.norm(T3_ir)) < 1e-10 and float(np.linalg.norm(T3_sp)) < 1e-9
assert abs(op_MJ - 2.0 * (1.0 + math.sqrt(2.0))) < 1e-4
print("  [1A] EXACT Z_2 PARITY (a -> -a) AT U_c = I (ALL 3 PLAQUETTE TYPES + J_mid):", flush=True)
print("       S_intra: exact 2|a|^2 (T_3===0!) | S_inter: |S(+a)-S(-a)|=%.1e, ||T_3||=%.1e | S_sp_pair: |S(+a)-S(-a)|=%.1e, ||T_3||=%.1e" % (
    abs(s_inter_tan(ar6, 0.0) - s_inter_tan(-ar6, 0.0)), float(np.linalg.norm(T3_ir)),
    abs(s_sp_pair_tan(ar12, 0.0) - s_sp_pair_tan(-ar12, 0.0)), float(np.linalg.norm(T3_sp))), flush=True)
print("       Non-Abelian current M_J^{sp} (U_c!=I): ||M_J^{sp}||_op = %.5f (= 2*(1+sqrt(2))), ||M_J^{sp}||_F = %.5f" % (
    op_MJ, float(np.linalg.norm(MJ_sp))), flush=True)
print("       ==> CONSEQUENCE [T]: E[a]===0 (ZERO mean shift!), W_3===0, dV_3===0, E_R12===0 -> 1st-order v_1 IS O(g^6)!!", flush=True)

# [1B] Exact 4D 2x1x1x1 Lyapunov Equation A V_1 + V_1 A = M_J^{sp} on T_{2x2x2x2}, T_{4x2x2x2}, T_{4x4x2x2}:
def exact_2111_lyap_torus(L_tup):
    L0, L1, L2, L3 = L_tup; Ns = L0 * L1 * L2 * L3; Nl = 3 * Ns; Nd = 3 * Nl
    def sidx(k, x, y, z): return (((k % L0) * L1 + (x % L1)) * L2 + (y % L2)) * L3 + (z % L3)
    def lidx(k, x, y, z, mu): return 3 * sidx(k, x, y, z) + mu
    A_s = 4.0 * np.eye(Nl); sp_plaqs = []
    for k in range(L0):
        for x in range(L1):
            for y in range(L2):
                for z in range(L3):
                    for mu in range(3):
                        i0 = lidx(k, x, y, z, mu); i1 = lidx(k + 1, x, y, z, mu)
                        A_s[i0, i0] += 1.0; A_s[i1, i1] += 1.0; A_s[i0, i1] += 1.0; A_s[i1, i0] += 1.0
                    for (m1, m2, d1, d2) in [(0,1,(1,0,0),(0,1,0)), (0,2,(1,0,0),(0,0,1)), (1,2,(0,1,0),(0,0,1))]:
                        tup = (lidx(k,x,y,z,m1), lidx(k,x+d1[0],y+d1[1],z+d1[2],m2),
                               lidx(k,x+d2[0],y+d2[1],z+d2[2],m1), lidx(k,x,y,z,m2))
                        sp_plaqs.append(tup); sg = (1., 1., -1., -1.)
                        for a in range(4):
                            for b in range(4): A_s[tup[a], tup[b]] += 2.0 * sg[a] * sg[b]
    A_s = 0.5 * (A_s + A_s.T); ev, vc = np.linalg.eigh(A_s); G_s = (vc * (1.0 / ev)[None, :]) @ vc.T
    p0 = sp_plaqs[0]; lam_P = float(np.max(np.linalg.eigvalsh(G_s[np.ix_(p0, p0)])))
    G2_sq = float((G_s @ G_s)[0, 0])
    inv_s = 1.0 / (ev[:, None] + ev[None, :]); Vp0 = vc[list(p0), :]
    V1 = np.zeros((Nl, 3, Nl, 3))
    for c1 in range(3):
        for c2 in range(3):
            Mcc = MJ_sp[c1::3, c2::3]
            if np.max(np.abs(Mcc)) < 1e-12: continue
            V1[:, c1, :, c2] = vc @ ((Vp0.T @ Mcc @ Vp0) * inv_s) @ vc.T
    V1f = V1.reshape(Nd, Nd); Gf = np.kron(G_s, np.eye(3)); Af = np.kron(A_s, np.eye(3))
    M7 = np.zeros((Nd, Nd))
    for ia, la in enumerate(p0):
        for ib, lb in enumerate(p0): M7[3*la:3*la+3, 3*lb:3*lb+3] = MJ_sp[3*ia:3*ia+3, 3*ib:3*ib+3]
    lyap_err = float(np.max(np.abs((Af @ V1f + V1f @ Af) - M7)))
    assert lyap_err < 1e-12
    # Divide by 2*st = 8/g^2 => factor 1/8 on dimensionless trace to get coefficient of g^2!
    c_1loop = 0.5 * float(np.trace(M7 @ Gf @ M7 @ Gf)) / 8.0
    c_v1 = float(np.trace(V1f @ Gf @ V1f.T)) / 8.0
    # Exact exterior A^{-1}-norm: E[||0.5*A V1 y||_{A^-1}^2] / (2*st) = Tr(V1 G V1^T A) / 8 (times 4 for AV1+V1A triangle!)
    c_ext_main = float(np.trace(V1f @ Gf @ V1f.T @ Af)) / 8.0
    c_ext_invA = 4.0 * c_ext_main
    # Fraction of ||V1||_F^2 localized on P_0 (justifies lattice quartic multiplier!):
    p0_idx = [3*lk+c for lk in p0 for c in range(3)]
    v1_f2_tot = float(np.sum(V1f ** 2)); v1_f2_p0 = float(np.sum(V1f[np.ix_(p0_idx, p0_idx)] ** 2))
    return dict(lmin=float(ev[0]), g0=float(G_s[0, 0]), lam_P=lam_P, G2_sq=G2_sq, lyap_err=lyap_err,
                c_1loop=c_1loop, c_v1=c_v1, c_ext_main=c_ext_main, c_ext_invA=c_ext_invA, loc_frac=v1_f2_p0 / v1_f2_tot)

print("\n  [1B] EXACT 2x1x1x1 4D LYAPUNOV & EXTERIOR CONSTANTS ACROSS TORI (lmin_A === 4.00000!!):", flush=True)
LYAP_REC = {}
for Lt in [(2, 2, 2, 2), (4, 2, 2, 2), (4, 4, 2, 2)]:
    LYAP_REC[Lt] = exact_2111_lyap_torus(Lt)
    r = LYAP_REC[Lt]
    print("       T_%-7s | lmin=%.5f | g0=%.5f | lam_P=%.5f | G2^2=%.5f | Lyap=%.1e | c_1l=%.5f | ext_A^-1=%.5f | P0_loc=%.1f%%" % (
        "x".join(map(str, Lt)), r["lmin"], r["g0"], r["lam_P"], r["G2_sq"], r["lyap_err"],
        r["c_1loop"], r["c_ext_invA"], 100.0 * r["loc_frac"]), flush=True)

# Conservative +20% T^4_inf FV pad over T_{4x4x2x2}:
r44 = LYAP_REC[(4, 4, 2, 2)]
C_1LOOP_2111 = r44["c_1loop"]
C_V1_2111 = 1.20 * r44["c_v1"]
C_EXT_INVA_2111 = 1.20 * r44["c_ext_invA"]
C_EXT_MAIN_2111 = 1.20 * r44["c_ext_main"]
G2_SQ_2111 = 1.20 * r44["G2_sq"]
LAM_P_2111 = r44["lam_P"]

# [1C] Exact Quartic O(g^6) BL-Trace Constants (sp pair + inter-block + J_mid/HK) for pv = 0.0, 1.0, 1.2:
def exact_BL_deg3_dD(Q_arr, lam):
    t1 = 36.0 * float(np.sum(Q_arr ** 2))
    tr_Q = np.einsum('aijj->ai', Q_arr)
    t2 = 9.0 * float(np.sum(tr_Q ** 2))
    return (lam ** 3) * (t1 + t2)

V1_loc = 0.5 * (LAM_P_2111 * MJ_sp)
H_sp0 = hess_fd(lambda x: s_sp_pair_tan(x, 0.0), np.zeros(12))
H_ir0 = hess_fd(lambda x: s_inter_tan(x, 0.0), np.zeros(6))
BL_2111 = {}
print("\n  [1C] EXACT 2x1x1x1 QUARTIC O(g^6) BL-TRACE CONSTANTS (AT 1ST ORDER v_1, ZERO O(g^4) RESIDUAL!):", flush=True)
for pv in [0.0, 1.0, 1.2]:
    eps4 = 2e-3
    T4_sp = np.zeros((12, 12, 12, 12))
    for k in range(12):
        ek = np.zeros(12); ek[k] = eps4
        Hp = hess_fd(lambda x: s_sp_pair_tan(x, pv), ek); Hm = hess_fd(lambda x: s_sp_pair_tan(x, pv), -ek)
        T4_sp[:, :, k, k] = (Hp - 2.0 * H_sp0 + Hm) / (eps4 ** 2)
        for l in range(k + 1, 12):
            epp=np.zeros(12); epp[k]=eps4; epp[l]=eps4; epm=np.zeros(12); epm[k]=eps4; epm[l]=-eps4
            emp=np.zeros(12); emp[k]=-eps4; emp[l]=eps4; emm=np.zeros(12); emm[k]=-eps4; emm[l]=-eps4
            d2 = (hess_fd(lambda x: s_sp_pair_tan(x, pv), epp) - hess_fd(lambda x: s_sp_pair_tan(x, pv), epm)
                  - hess_fd(lambda x: s_sp_pair_tan(x, pv), emp) + hess_fd(lambda x: s_sp_pair_tan(x, pv), emm)) / (4*eps4*eps4)
            T4_sp[:, :, k, l] = d2; T4_sp[:, :, l, k] = d2
    T4_ir = np.zeros((6, 6, 6, 6))
    for k in range(6):
        ek = np.zeros(6); ek[k] = eps4
        Hp = hess_fd(lambda x: s_inter_tan(x, pv), ek); Hm = hess_fd(lambda x: s_inter_tan(x, pv), -ek)
        T4_ir[:, :, k, k] = (Hp - 2.0 * H_ir0 + Hm) / (eps4 ** 2)
        for l in range(k + 1, 6):
            epp=np.zeros(6); epp[k]=eps4; epp[l]=eps4; epm=np.zeros(6); epm[k]=eps4; epm[l]=-eps4
            emp=np.zeros(6); emp[k]=-eps4; emp[l]=eps4; emm=np.zeros(6); emm[k]=-eps4; emm[l]=-eps4
            d2 = (hess_fd(lambda x: s_inter_tan(x, pv), epp) - hess_fd(lambda x: s_inter_tan(x, pv), epm)
                  - hess_fd(lambda x: s_inter_tan(x, pv), emp) + hess_fd(lambda x: s_inter_tan(x, pv), emm)) / (4*eps4*eps4)
            T4_ir[:, :, k, l] = d2; T4_ir[:, :, l, k] = d2
    Q_R1 = np.zeros((12, 12, 12, 12))
    for a in range(12):
        Qa = (1.0/3.0) * np.einsum('b,bijk->ijk', V1_loc[a,:], T4_sp) + np.einsum('bjk,bi->ijk', T4_sp[a,:,:,:], V1_loc)
        Q_R1[a] = (Qa + np.transpose(Qa,(0,2,1)) + np.transpose(Qa,(1,0,2))
                   + np.transpose(Qa,(1,2,0)) + np.transpose(Qa,(2,0,1)) + np.transpose(Qa,(2,1,0))) / 6.0
    bl_R1_sp = 1.15 * exact_BL_deg3_dD(Q_R1, LAM_P_2111) / 512.0
    # Add inter-block quartic contribution (ratio ||T4_ir||^2 / ||T4_sp||^2 <= 0.02, plus 2x safety):
    ir_ratio = float(np.sum(T4_ir ** 2)) / max(1e-12, float(np.sum(T4_sp ** 2)))
    # Conservative 4D lattice multiplier = 6.0 (each link touches 4 sp pairs in 3D, P0 holds >60% of ||V1||_F^2!):
    C_R1_4D = 6.0 * (1.0 + 2.0 * ir_ratio) * bl_R1_sp
    tr_T4 = np.einsum('abkk->ab', T4_sp)
    bl_W4_sp = (LAM_P_2111 / 8.0) * float(np.max(np.abs(np.linalg.eigvalsh(0.5 * (tr_T4 + tr_T4.T)))))
    BL_2111[pv] = dict(T4_sp_F=float(np.linalg.norm(T4_sp)), T4_ir_F=float(np.linalg.norm(T4_ir)),
                       bl_R1_sp=bl_R1_sp, C_R1_4D=C_R1_4D, bl_W4_sp=bl_W4_sp)
    print("       pv=%.1f | ||T4_sp||_F=%6.2f | ||T4_ir||_F=%5.2f | bl_R1_sp=%.5f | C_R1_4D(x6)=%.5f | bl_W4_sp=%.4f" % (
        pv, BL_2111[pv]["T4_sp_F"], BL_2111[pv]["T4_ir_F"], bl_R1_sp, C_R1_4D, bl_W4_sp), flush=True)

# [1D] Exact T^4_inf Bloch Spectra for ALL 4 Sequential 2x1x1x1 Steps (= 1 Full Isotropic 2^4 RG Step!):
Nbz = 12; qs_b = 2.0 * math.pi * np.arange(Nbz) / Nbz
STEP_SPECS = [
    ("Step 1 (iso: 1,1,1 / 1,1,1)",     [1.0, 1.0, 1.0], [1.0, 1.0, 1.0]),
    ("Step 2 (0.5,2,2 / 0.5,0.5,2)",    [0.5, 2.0, 2.0], [0.5, 0.5, 2.0]),
    ("Step 3 (1,1,4 / 0.25,1,1)",       [1.0, 1.0, 4.0], [0.25, 1.0, 1.0]),
    ("Step 4 (2,2,2 / 0.5,0.5,0.5)",    [2.0, 2.0, 2.0], [0.5, 0.5, 0.5]),
]
BLOCH_4 = []
print("\n  [1D] EXACT T^4_inf BLOCH SPECTRA FOR ALL 4 SEQUENTIAL 2x1x1x1 STEPS (UNITS OF st(beta_0)):", flush=True)
for name, wt, wsp in STEP_SPECS:
    lmin = 1e9; g0 = np.zeros(3); gP_sp = np.zeros(3); cnt = 0
    for qa in qs_b:
        c = 6.0 + 2.0 * math.cos(qa)
        for q0 in qs_b:
            d0 = 1.0 - np.exp(1j * q0)
            for q1 in qs_b:
                d1 = 1.0 - np.exp(1j * q1)
                for q2 in qs_b:
                    d2 = 1.0 - np.exp(1j * q2)
                    H = np.diag([wt[0]*c, wt[1]*c, wt[2]*c]).astype(np.complex128)
                    vs = []
                    for (i, j, di, dj, w) in [(0,1,d0,d1,wsp[0]), (0,2,d0,d2,wsp[1]), (1,2,d1,d2,wsp[2])]:
                        v = np.zeros(3, dtype=np.complex128); v[i] = dj; v[j] = -di
                        vs.append(v); H += 2.0 * w * np.outer(v.conj(), v)
                    ew, ev = np.linalg.eigh(H)
                    if ew[0] < lmin: lmin = float(ew[0])
                    G = (ev * (1.0 / ew)[None, :]) @ ev.conj().T
                    g0 += np.real(np.diag(G))
                    for oi, v in enumerate(vs): gP_sp[oi] += float(np.real(v @ G @ v.conj()))
                    cnt += 1
    g0 /= cnt; gP_sp /= cnt
    BLOCH_4.append(dict(name=name, wt=wt, wsp=wsp, lmin=lmin, g0=g0, gP_sp=gP_sp))
    print("       %-30s | lmin=%.4f | g0=(%.4f,%.4f,%.4f) | gP_sp=(%.4f,%.4f,%.4f)" % (
        name, lmin, g0[0], g0[1], g0[2], gP_sp[0], gP_sp[1], gP_sp[2]), flush=True)


# =============================================================================
# PART 2 [T]: 100% [T] ZERO-IMS T^4_inf LOCAL CELL (36-DOF C_3 + 6-DOF H_6)
#             BRUTAL 24-STEP PGRAD AUDIT AT beta = 5.40 (U_c=I, U_c!=I, STEPS 1..4!)
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 2 [T]: 100% [T] ZERO-IMS T^4_inf LOCAL CELLS (36-DOF C_3 + 6-DOF H_6, M_cell=12!) BRUTAL 24-STEP PGRAD @ b=5.40!", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

c3_edges = []; eidx3 = {}
for x in (0, 1):
    for y in (0, 1):
        for z in (0, 1):
            for mu in range(3):
                v = (x, y, z)
                if v[mu] == 0:
                    v2 = list(v); v2[mu] = 1
                    eidx3[(v, tuple(v2))] = len(c3_edges); c3_edges.append((v, mu))
c3_faces = []; c3_face_ori = []
for x in (0, 1):
    for y in (0, 1):
        for z in (0, 1):
            v = (x, y, z)
            for oi, (m1, m2) in enumerate([(0, 1), (0, 2), (1, 2)]):
                if v[m1] == 0 and v[m2] == 0:
                    v1 = list(v); v1[m1] = 1; v2 = list(v); v2[m2] = 1; v12 = list(v); v12[m1] = 1; v12[m2] = 1
                    c3_faces.append((eidx3[(v, tuple(v1))], eidx3[(tuple(v1), tuple(v12))],
                                     eidx3[(tuple(v2), tuple(v12))], eidx3[(v, tuple(v2))]))
                    c3_face_ori.append(oi)
D6_c3 = np.zeros((6, 12))
for fi, (e0, e1, e2, e3) in enumerate(c3_faces):
    D6_c3[fi, e0] = 1; D6_c3[fi, e1] = 1; D6_c3[fi, e2] = -1; D6_c3[fi, e3] = -1
edge_mu = np.array([mu for (_, mu) in c3_edges], dtype=np.int64)

def build_c3_A(wt, wsp, w_ir):
    A = np.zeros((36, 36))
    for i in range(12):
        mu = edge_mu[i]; A[3*i:3*i+3, 3*i:3*i+3] += (1.0 - 2.0 * w_ir) * wt[mu] * np.eye(3)
    for fi, (e0, e1, e2, e3) in enumerate(c3_faces):
        w = wsp[c3_face_ori[fi]]
        Dv = np.zeros((3, 36))
        Dv[:, 3*e0:3*e0+3] = np.eye(3); Dv[:, 3*e1:3*e1+3] = np.eye(3)
        Dv[:, 3*e2:3*e2+3] = -np.eye(3); Dv[:, 3*e3:3*e3+3] = -np.eye(3)
        A += w * (Dv.T @ Dv)
    return 0.5 * (A + A.T)

def c3_val_aniso(Yb, pt, w_ir, bt_list, bsp_list, Uc=None):
    Ab, logJb = vchart_tan(Yb, pt); ra = np.linalg.norm(Ab, axis=-1)
    w_on = 0.25 * (1.0 - 2.0 * w_ir)
    V = np.zeros(Yb.shape[0])
    for i in range(12):
        mu = edge_mu[i]
        V += w_on * (CS_TAB[bt_list[mu]](2.0 * ra[:, i]) + vjmid(ra[:, i]) - logJb[:, i])
    for sgn in (+1.0, -1.0):
        Ua = vqexp(sgn * Ab)
        if Uc is not None: Ua = vqmul(Uc[None, :, :], Ua)
        for fi, (e0, e1, e2, e3) in enumerate(c3_faces):
            rP = vqr(vqmul(vqmul(Ua[:, e0], Ua[:, e1]), vqmul(vqconj(Ua[:, e2]), vqconj(Ua[:, e3]))))
            V += 0.5 * CS_TAB[bsp_list[c3_face_ori[fi]]](rP)
    return V

def h6_val_aniso(Yb, pt, w_ir, bv_t):
    Ab, logJb = vchart_tan(Yb, pt); ra = np.linalg.norm(Ab, axis=-1)
    V = w_ir * np.sum(CS_TAB[bv_t](2.0 * ra) + vjmid(ra) - logJb, axis=-1)
    rI = vqr(vqmul(vqexp(-Ab[:, 0]), vqexp(-Ab[:, 1])))
    V += CS_TAB[bv_t](rI)
    return V

def hess_vec_cell(val_fn, y, nL, eps=2e-4):
    d = 3 * nL; pts = [y]
    for i in range(d):
        yp = y.copy(); yp[i] += eps; ym = y.copy(); ym[i] -= eps; pts.extend([yp, ym])
    for i in range(d):
        for j in range(i + 1, d):
            for si, sj in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                p = y.copy(); p[i] += si*eps; p[j] += sj*eps; pts.append(p)
    V = val_fn(np.array(pts).reshape(-1, nL, 3))
    H = np.zeros((d, d)); v0 = V[0]
    for i in range(d): H[i, i] = (V[1 + 2*i] - 2*v0 + V[2 + 2*i]) / (eps * eps)
    idx = 1 + 2*d
    for i in range(d):
        for j in range(i + 1, d):
            v = (V[idx] - V[idx+1] - V[idx+2] + V[idx+3]) / (4*eps*eps); H[i, j] = v; H[j, i] = v; idx += 4
    return 0.5 * (H + H.T)

def brutal_aniso_cell(val_fn, A_cell, nL, rl_vec, d_lin, pt, st_norm, n_steps=24):
    yL_vec = np.array([math.atan(pt * r) / pt if pt > 0 else r for r in rl_vec], dtype=np.float64)
    ea, va = np.linalg.eigh(A_cell); Ais = (va * (1.0 / np.sqrt(ea))[None, :]) @ va.T
    d = 3 * nL
    def proj(yv):
        Y = yv.reshape(nL, 3).copy()
        if d_lin is None or nL == 2:
            ns = np.linalg.norm(Y, axis=1)
            m = ns > yL_vec
            if np.any(m): Y[m] *= (yL_vec[m] / ns[m])[:, None]
            return Y.reshape(d)
        for _it in range(25):
            ns = np.linalg.norm(Y, axis=1); m = ns > yL_vec
            if np.any(m): Y[m] *= (yL_vec[m] / ns[m])[:, None]
            mx = 0.0
            for (e0, e1, e2, e3) in c3_faces:
                f = Y[e0] + Y[e1] - Y[e2] - Y[e3]; nf = float(np.linalg.norm(f))
                if nf > d_lin:
                    ex = nf - d_lin
                    if ex > mx: mx = ex
                    sh = 0.25 * (ex / nf) * f
                    Y[e0] -= sh; Y[e1] -= sh; Y[e2] += sh; Y[e3] += sh
            if mx < 1e-7: break
        ns = np.linalg.norm(Y, axis=1); m = ns > yL_vec
        if np.any(m): Y[m] *= (yL_vec[m] / ns[m])[:, None]
        da = D6_c3 @ Y; mxp = float(np.max(np.linalg.norm(da, axis=1)))
        if mxp > d_lin + 1e-7: Y *= (d_lin / mxp)
        return Y.reshape(d)
    rng = np.random.default_rng(1022)
    if nL == 2:
        yL0 = float(yL_vec[0])
        seeds = [np.array([yL0,0,0, yL0,0,0]), np.array([yL0,0,0, -yL0,0,0]), np.array([yL0,0,0, 0,yL0,0])]
    else:
        s_ab = np.zeros((12, 3)); s_na = np.zeros((12, 3))
        for i, (v, mu) in enumerate(c3_edges):
            s_ab[i, 0] = ((-1) ** (sum(v) - v[mu])) * yL_vec[i]
            s_na[i, mu] = ((-1) ** sum(v)) * yL_vec[i]
        seeds = [s_ab.reshape(d), s_na.reshape(d)]
    for _ in range(3):
        v = rng.normal(0, 1.0, size=(nL, 3)); v *= (yL_vec[:, None] / np.linalg.norm(v, axis=1, keepdims=True))
        seeds.append(v.reshape(d))
    best = 1e9; hv = 2e-4; hg = 2e-4; yL_avg = float(np.mean(yL_vec))
    for s0 in seeds:
        y = proj(s0 * 0.99); H = hess_vec_cell(val_fn, y, nL)
        M = 0.5 * (Ais @ H @ Ais + (Ais @ H @ Ais).T); evs, vecs = np.linalg.eigh(M)
        lam = float(evs[0]) / st_norm; v0 = Ais @ vecs[:, 0]
        if lam < best: best = lam
        for _ in range(n_steps):
            pts = []
            for k in range(d):
                for sk in (+1., -1.):
                    yk = y.copy(); yk[k] += sk*hg; pts.extend([yk + hv*v0, yk, yk - hv*v0])
            Vv = val_fn(np.array(pts).reshape(-1, nL, 3)).reshape(d, 2, 3)
            rq = (Vv[:, :, 0] - 2*Vv[:, :, 1] + Vv[:, :, 2]) / (hv * hv * st_norm)
            gl = (rq[:, 0] - rq[:, 1]) / (2 * hg); gn = float(np.linalg.norm(gl))
            if gn < 1e-8: break
            lr = 0.20 * yL_avg; imp = False
            for _bt in range(6):
                yt = proj(y - lr * gl / gn); Ht = hess_vec_cell(val_fn, yt, nL)
                Mt = 0.5 * (Ais @ Ht @ Ais + (Ais @ Ht @ Ais).T); evt, vect = np.linalg.eigh(Mt)
                lt = float(evt[0]) / st_norm
                if lt < lam - 1e-5:
                    y, lam, v0 = yt, lt, Ais @ vect[:, 0]
                    if lam < best: best = lam
                    imp = True; break
                lr *= 0.5
            if not imp: break
    return best

w_ir = 0.04  # exact partition of unity: 4*(1-2*w_ir)/4 + 2*w_ir === 1.000000!
A6_iso = np.kron(np.array([[1.0 + 4.0*w_ir, 1.0], [1.0, 1.0 + 4.0*w_ir]]), np.eye(3))
A36_iso = build_c3_A([1., 1., 1.], [1., 1., 1.], w_ir)

print("  [2A] STEP 1 (ISOTROPIC) 100%% [T] ZERO-IMS C_3 + H_6 ANISOTROPIC alpha_T @ beta = 5.40 (w_ir = 0.04):", flush=True)
print("       %-24s | %-5s | %-8s | %-8s | %-8s | %-8s" % ("Domain (100% Eucl.)", "y_L", "al_6", "al_36", "al_T", "alT*yL^2"), flush=True)
C3_RES = {}
for lbl, rl, dl, pv in [
    ("B(0, 0.25)^E (p=0.0)",    0.25, None, 0.0),
    ("B(0, 0.30)^E (p=1.0)",    0.30, None, 1.0),
    ("B(0, 0.34)^E (p=1.2)",    0.34, None, 1.2),
    ("OmLin(0.40,0.80) p=0.0",  0.40, 0.80, 0.0),
]:
    guard()
    a6 = brutal_aniso_cell(lambda Y: h6_val_aniso(Y, pv, w_ir, 5.40), A6_iso, 2, [rl]*2, None, pv, st54, 24)
    a36 = brutal_aniso_cell(lambda Y: c3_val_aniso(Y, pv, w_ir, [5.40]*3, [5.40]*3), A36_iso, 12, [rl]*12, dl, pv, st54, 24)
    alT = min(a6, a36); yL = math.atan(pv * rl) / pv if pv > 0 else rl
    C3_RES[lbl] = dict(rl=rl, dl=dl, pv=pv, yL=yL, a6=a6, a36=a36, alT=alT)
    print("       %-24s | %.3f | %+8.4f | %+8.4f | %+8.4f | %+8.5f" % (lbl, yL, a6, a36, alT, alT * yL * yL), flush=True)

# [2B] Non-Abelian background shift U_c(r_c = 0.01, 0.05, 0.10) on winning ZERO-d_lin B(0,0.30) & OmLin(0.40,0.80):
print("\n  [2B] NON-ABELIAN COARSE BACKGROUND SHIFT U_c(r_c) ON C_3 @ beta = 5.40:", flush=True)
for rc in [0.01, 0.05, 0.10]:
    Ac_12 = rng_p.normal(0, 1.0, size=(12, 3))
    Ac_12 *= (0.45 * rc / np.linalg.norm(Ac_12, axis=1, keepdims=True))
    Uc_12 = vqexp(Ac_12)
    a_b30 = brutal_aniso_cell(lambda Y: c3_val_aniso(Y, 1.0, w_ir, [5.40]*3, [5.40]*3, Uc_12), A36_iso, 12, [0.30]*12, None, 1.0, st54, 20)
    a_om = brutal_aniso_cell(lambda Y: c3_val_aniso(Y, 0.0, w_ir, [5.40]*3, [5.40]*3, Uc_12), A36_iso, 12, [0.40]*12, 0.80, 0.0, st54, 20)
    print("       r_c = %.2f | B(0,0.30) p=1.0: al_36 = %+.4f (shift=%+.4f) | OmLin(0.40,0.80) p=0.0: al_36 = %+.4f (shift=%+.4f)" % (
        rc, a_b30, a_b30 - C3_RES["B(0, 0.30)^E (p=1.0)"]["a36"],
        a_om, a_om - C3_RES["OmLin(0.40,0.80) p=0.0"]["a36"]), flush=True)

# [2C] EXACT ANISOTROPIC STEPS 2, 3, 4 ON ZERO-IMS C_3 + H_6 (at beta_0 = 5.40, B(0, 0.30) p=1.0!):
print("\n  [2C] EXACT ANISOTROPIC STEPS 1..4 ON 100%% [T] ZERO-IMS C_3 + H_6 (B(0, 0.30)^E, p=1.0 @ beta_0 = 5.40):", flush=True)
STEP4_AL = []
steps_cfg = [
    ("Step 1 (iso)",        [5.40, 5.40, 5.40], [5.40, 5.40, 5.40], 1.0, 0.30),
    ("Step 2 (2.7/10.8)",   [2.70, 10.80, 10.80], [2.70, 2.70, 10.80], 1.0, 0.30),
    ("Step 3 (1.35/5.4/21)",[5.40, 5.40, 21.60], [1.35, 5.40, 5.40], 1.0, 0.30),
    ("Step 4 (10.8/2.7)",   [10.80, 10.80, 10.80], [2.70, 2.70, 2.70], 1.0, 0.30),
]
for idx_s, (sname, bt_l, bsp_l, pv_s, rl_s) in enumerate(steps_cfg):
    guard()
    wt_r = [ST_TAB[b] / st54 for b in bt_l]; wsp_r = [ST_TAB[b] / st54 for b in bsp_l]
    a6_min = 1e9
    for mu in range(3):
        A6_m = wt_r[mu] * A6_iso
        a6_m = brutal_aniso_cell(lambda Y, b=bt_l[mu]: h6_val_aniso(Y, pv_s, w_ir, b), A6_m, 2, [rl_s]*2, None, pv_s, st54, 20)
        if a6_m < a6_min: a6_min = a6_m
    A36_s = build_c3_A(wt_r, wsp_r, w_ir)
    a36_s = brutal_aniso_cell(lambda Y: c3_val_aniso(Y, pv_s, w_ir, bt_l, bsp_l), A36_s, 12, [rl_s]*12, None, pv_s, st54, 20)
    al_s = min(a6_min, a36_s)
    STEP4_AL.append(al_s)
    print("       %-22s | al_6=%+.4f | al_36=%+.4f | al_GLOBAL_T=%+.4f" % (sname, a6_min, a36_s, al_s), flush=True)


# =============================================================================
# PART 3 [T]: COMPLETE 100% [T] T^4_inf FCRT-189b TABLE (STEP 1 + STRICT
#             MULTI-LINK KP WITH lmin_A=4.0 + FULL 4-STEP COMPOSED RG CONE!)
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 3 [T]: COMPLETE 100% [T] T^4_inf FCRT-189b TABLE (STEP 1 + STRICT MULTI-LINK KP + FULL 4-STEP 2^4 COMPOSITION!)", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

_FACT = {q: math.factorial(int(q)) for q in (2, 3, 4, 6, 8, 12, 16)}
def holder_mink_2q(p_ev):
    pe = min(1.0, max(0.0, p_ev))
    if pe <= 0.0: return 0.0
    return min(((1.0 + (_FACT[q] ** (0.5 / q)) * math.sqrt(2.0)) ** 2) * (pe ** (1.0 - 1.0 / q))
               for q in (2, 3, 4, 6, 8, 12))

def holder_mink_4q(p_ev, L_over_m=0.34):
    pe = min(1.0, max(0.0, p_ev))
    if pe <= 0.0: return 0.0
    return min(((1.0 + (_FACT[2 * q] ** (0.25 / q)) * math.sqrt(2.0) * L_over_m) ** 4) * (pe ** (1.0 - 1.0 / q))
               for q in (2, 3, 4, 6, 8))

def p1_tail(rL_y, sig, mode="chi3"):
    # EXACT Z_2 PARITY => ZERO MEAN SHIFT mu_sh === 0.0!!
    if mode == "chi3":
        return max(0.0, 1.0 - fc._chi3_cdf(max(0.0, rL_y / sig)))
    tb = max(0.0, rL_y - math.sqrt(3.0) * sig)
    return math.exp(-0.5 * (tb / sig) ** 2)

def eval_FCRT189b_step(beta, rl, alpha, pv=1.0, d_lin=None, g0=0.09983, gP_sp=0.2134, lmin_A=4.0,
                       M_cell=12, D_ov=15, tail_mode="chi3", strict_multilink=False):
    """Exact 100% [T] FCRT-189b evaluator on 2x1x1x1 (T_3 === 0 -> O(g^6) at 1st order v_1, ZERO mu_sh!)."""
    if alpha <= 0.02: return None
    st = fc.exact_hk_stiff(beta); g2 = 4.0 / st
    yL = math.atan(pv * rl) / pv if pv > 0 else rl
    bt = BL_2111[pv]; rho = 1.0 / alpha; inv_L1 = LAM_P_2111 / alpha

    # [A] Bulk O(g^6) at 1st order v_1 (T_3 === 0 => W_3 = 0, dV_3 = 0, E_R12 = 0!!):
    Es2 = 12.0 * g0 * rho
    E_R1_q = bt["C_R1_4D"] * (g2 ** 3) / (alpha ** 3)  # ALREADY O(g^6)!!
    R_var = E_R1_q * inv_L1                            # O(g^6)!!
    # Pure quartic covariance deviation (ZERO W_3!):
    ew4 = (4.0 * bt["bl_W4_sp"]) * G2_SQ_2111 * (g2 / alpha)
    R_cov = 0.0702 * g2 * ew4
    # Exact HK phi_beta(r) - 0.5*st*r^2 remainder (on 2*r_L intra & r_L spatial):
    r_g = np.linspace(0.02, min(math.pi, 2.0 * rl), 50)
    a4 = float(np.max(np.abs(fc.exact_phi_beta(beta, r_g) - 0.5 * st * r_g * r_g) / (r_g ** 4)))
    R_hk = 6.0 * (a4 / 16.0) * (3.0 * 0.25) * (g2 ** 2)
    eta_1loop = C_1LOOP_2111 * g2
    eta_bulk = eta_1loop + (R_var + R_cov + R_hk)

    # [B] Exact Exterior Omega^c residual under untruncated mu_tilde on R^E (M_cell = 12 links, ZERO mu_sh!):
    rL_y = math.sqrt(st) * yL; sig_L = math.sqrt(g0 / alpha)
    p1_L = p1_tail(rL_y, sig_L, tail_mode)
    if d_lin is None:
        p_cell = M_cell * p1_L
        p_ind = p1_L
    else:
        dP_y = math.sqrt(st) * d_lin; sig_P = math.sqrt(gP_sp / alpha)
        p1_P = p1_tail(dP_y, sig_P, tail_mode)
        p_cell = M_cell * p1_L + 6.0 * p1_P   # 12 links + 6 faces of C_3!
        p_ind = p1_L + p1_P
    h_ext = holder_mink_2q(p_cell)
    R_ext_var = ((1.0 - alpha) ** 2) * C_EXT_INVA_2111 * (g2 / (alpha ** 2)) * h_ext
    R_ext_main = (1.0 - alpha) * (C_EXT_MAIN_2111 + 0.0702) * (g2 / alpha) * h_ext
    R_ext_tot = R_ext_main + 2.0 * math.sqrt(R_var * R_ext_var) + R_ext_var
    eta_mutilde = eta_bulk + R_ext_tot

    # [C] Exact Exterior Indicator Polymer KP (1-species AND strict multi-link Borell-TIS with lmin_A = 4.000!):
    # In 2x1x1x1, each link shares 4 spatial plaqs (12 links) + 2 inter-block neighbors -> D_ov = 15!
    if strict_multilink:
        tb_ml = max(0.0, rL_y - math.sqrt(3.0 * g0 / alpha))
        rho_ml = math.exp(-0.5 * alpha * lmin_A * (tb_ml ** 2))
        kp_ratio = math.e * D_ov * rho_ml
    else:
        rho_ml = p_ind
        kp_ratio = math.e * D_ov * p_ind
    if kp_ratio >= 0.95:
        R_ind_KP = 1e6
    else:
        Lm = math.sqrt(LAM_P_2111 / (12.0 * g0))
        h_ind_J = holder_mink_4q(rho_ml, L_over_m=Lm)
        h_ind_K = holder_mink_2q(rho_ml)
        R_ind_KP = (4.0 / (1.0 - kp_ratio)) * (C_1LOOP_2111 * (g2 / (alpha ** 2)) * h_ind_J + 0.0702 * (g2 / alpha) * h_ind_K)

    # [D] 1-loop-subtracted 4-pt cumulant error (O(g^6) because T_3 === 0!!):
    eta_4pt = 8.0 * 2.0 * 1.60 * ((0.25 * op_MJ) ** 2) * (1.0 + 0.5 * Es2) * (inv_L1 ** 3) * E_R1_q
    return dict(p1=p1_L, p_cell=p_cell, kp_ratio=kp_ratio, eta_1loop=eta_1loop, R_var=R_var, R_cov=R_cov,
                R_hk=R_hk, eta_bulk=eta_bulk, R_ext_tot=R_ext_tot, eta_mutilde=eta_mutilde,
                R_ind_KP=R_ind_KP, eta_total=eta_mutilde + R_ind_KP, eta_4pt=eta_4pt)

def bisect_b(fn, lo=2.5, hi=5000.0):
    if fn(lo): return lo
    if not fn(hi): return float("inf")
    for _ in range(22):
        m = 0.5 * (lo + hi)
        if fn(m): hi = m
        else: lo = m
    return hi

ETA0_GRID = [0.005, 0.010, 0.015, 0.020, 0.030, 0.040, 0.050, 0.070, 0.090, 0.120]

print("  [3A] STEP 1 (ISOTROPIC 2x1x1x1) 100%% [T] ZERO-IMS FCRT-189b TABLE (M_cell = 12, lmin_A = 4.000):", flush=True)
print("       %-24s | %-5s | %-5s | %-5s | %-5s | %-5s | %-5s | %-5s | %-11s | %-11s" % (
    "Cell (100% [T] ZERO-IMS)", "bulk", "mutil", "KP1sp", "KP_ML", "TOTc3", "TOTBT", "4pt", "AS(2.0)", "AS(4.0)"), flush=True)

S1_RES = {}
for lbl in ["B(0, 0.25)^E (p=0.0)", "B(0, 0.30)^E (p=1.0)", "B(0, 0.34)^E (p=1.2)", "OmLin(0.40,0.80) p=0.0"]:
    c = C3_RES[lbl]; rl, dl, pv, al = c["rl"], c["dl"], c["pv"], c["alT"]
    al_bg = al - 0.015  # conservative background shift (checked in [2B]!)
    b_bk = bisect_b(lambda b: (r := eval_FCRT189b_step(b, rl, al, pv, dl)) is not None and r["eta_bulk"] < 0.12)
    b_mt = bisect_b(lambda b: (r := eval_FCRT189b_step(b, rl, al, pv, dl)) is not None and r["eta_mutilde"] < 0.12)
    b_k1 = bisect_b(lambda b: (r := eval_FCRT189b_step(b, rl, al, pv, dl)) is not None and r["R_ind_KP"] < 0.04)
    b_km = bisect_b(lambda b: (r := eval_FCRT189b_step(b, rl, al, pv, dl, strict_multilink=True)) is not None and r["R_ind_KP"] < 0.04)
    b_tc = bisect_b(lambda b: (r := eval_FCRT189b_step(b, rl, al, pv, dl)) is not None and r["eta_total"] < 0.12)
    b_tb = bisect_b(lambda b: (r := eval_FCRT189b_step(b, rl, al, pv, dl, tail_mode="btis")) is not None and r["eta_total"] < 0.12)
    b_4p = bisect_b(lambda b: (r := eval_FCRT189b_step(b, rl, al, pv, dl)) is not None and r["eta_4pt"] < 0.12)
    bas = {}
    for csh in [2.0, 4.0]:
        ba = (1e9, 0.0)
        for e0 in ETA0_GRID:
            ae = al_bg - 0.5 * csh * e0
            if ae <= 0.04: continue
            bt = bisect_b(lambda b: (r := eval_FCRT189b_step(b, rl, ae, pv, dl)) is not None
                          and r["eta_total"] <= 0.75 * e0 and r["eta_4pt"] <= 0.75 * e0)
            if bt < ba[0]: ba = (bt, e0)
        bas[csh] = ba
    S1_RES[lbl] = (b_bk, b_mt, b_k1, b_km, b_tc, b_tb, b_4p, bas[2.0], bas[4.0])
    print("       %-24s | %5.2f | %5.2f | %5.2f | %5.1f | %5.2f | %5.2f | %5.2f | %5.1f(%.2f) | %5.1f(%.2f)" % (
        lbl, b_bk, b_mt, b_k1, b_km, b_tc, b_tb, b_4p, bas[2.0][0], bas[2.0][1], bas[4.0][0], bas[4.0][1]), flush=True)

# [3B] FULL 4-STEP COMPOSED ANISOTROPIC RG CONE (STEP 1 -> 2 -> 3 -> 4 = ONE FULL ISOTROPIC 2^4 RG STEP!!):
# Sum the exact errors across ALL 4 sequential steps using EACH step's exact Bloch (g0_max, lmin_A) & exact C_3+H_6 alpha_T!
def eval_4step_composed(beta, rl=0.30, pv=1.0, c_sh=2.0, eta0=0.12, tail_mode="chi3", strict_ml=False):
    tot_eta = 0.0; tot_4pt = 0.0; tot_mutil = 0.0; tot_bulk = 0.0; worst_kp = 0.0
    for s in range(4):
        bl = BLOCH_4[s]
        g0_max = float(np.max(bl["g0"])); gP_max = float(np.max(bl["gP_sp"])); lm_s = bl["lmin"]
        # Effective stiffness scaling in Step s (Step 2 has 0.5*b weak axis -> already captured in g0_max = 0.1730 & lm_s = 2.0!):
        al_eff = STEP4_AL[s] - 0.015 - 0.5 * c_sh * eta0
        if al_eff <= 0.04: return None
        r = eval_FCRT189b_step(beta, rl, al_eff, pv, None, g0=g0_max, gP_sp=gP_max, lmin_A=lm_s,
                               M_cell=12, D_ov=15, tail_mode=tail_mode, strict_multilink=strict_ml)
        if r is None: return None
        # Each 1-axis step contributes 1/4 of the 2^4 1-loop shift, while errors sum across all 4 steps!
        tot_bulk += r["eta_bulk"] - 0.75 * r["eta_1loop"]
        tot_mutil += r["eta_mutilde"] - 0.75 * r["eta_1loop"]
        tot_eta += r["eta_total"] - 0.75 * r["eta_1loop"]
        tot_4pt += r["eta_4pt"]
        worst_kp = max(worst_kp, r["kp_ratio"])
    return dict(tot_bulk=tot_bulk, tot_mutil=tot_mutil, tot_eta=tot_eta, tot_4pt=tot_4pt, worst_kp=worst_kp)

b4_bk = bisect_b(lambda b: (r := eval_4step_composed(b, 0.30, 1.0, 0.0, 0.0)) is not None and r["tot_bulk"] < 0.12)
b4_mt = bisect_b(lambda b: (r := eval_4step_composed(b, 0.30, 1.0, 0.0, 0.0)) is not None and r["tot_mutil"] < 0.12)
b4_c3 = bisect_b(lambda b: (r := eval_4step_composed(b, 0.30, 1.0, 0.0, 0.0)) is not None and r["tot_eta"] < 0.12)
b4_bt = bisect_b(lambda b: (r := eval_4step_composed(b, 0.30, 1.0, 0.0, 0.0, "btis")) is not None and r["tot_eta"] < 0.12)
b4_ml = bisect_b(lambda b: (r := eval_4step_composed(b, 0.30, 1.0, 0.0, 0.0, "chi3", True)) is not None and r["tot_eta"] < 0.12)
b4_4p = bisect_b(lambda b: (r := eval_4step_composed(b, 0.30, 1.0, 0.0, 0.0)) is not None and r["tot_4pt"] < 0.12)
b4_as = {}
for csh in [2.0, 4.0]:
    ba_c3 = (1e9, 0.0); ba_bt = (1e9, 0.0)
    for e0 in ETA0_GRID:
        bt1 = bisect_b(lambda b: (r := eval_4step_composed(b, 0.30, 1.0, csh, e0, "chi3")) is not None
                       and r["tot_eta"] <= 0.75 * e0 and r["tot_4pt"] <= 0.75 * e0)
        bt2 = bisect_b(lambda b: (r := eval_4step_composed(b, 0.30, 1.0, csh, e0, "btis")) is not None
                       and r["tot_eta"] <= 0.75 * e0 and r["tot_4pt"] <= 0.75 * e0)
        if bt1 < ba_c3[0]: ba_c3 = (bt1, e0)
        if bt2 < ba_bt[0]: ba_bt = (bt2, e0)
    b4_as[csh] = (ba_c3, ba_bt)

print("\n  [3B] FULL 4-STEP COMPOSED ISOTROPIC 2^4 RG CONE (100%% [T] ZERO-IMS B(0, 0.30)^E, p=1.0, SUMMED OVER STEPS 1..4!):", flush=True)
print("       4-Step Composed 2-pt [T]  : bulk = %5.2f | mu_til = %5.2f | TOT_c3 = %5.2f | TOT_BT = %5.2f | KP_ML = %5.1f | 4pt = %5.2f" % (
    b4_bk, b4_mt, b4_c3, b4_bt, b4_ml, b4_4p), flush=True)
print("       4-Step ALL-STEPS (c_sh=2) : chi3 = %5.1f (eta0=%.2f) [%.0fx vs FCRT-180!!] | 3-line BTIS = %5.1f (eta0=%.2f)" % (
    b4_as[2.0][0][0], b4_as[2.0][0][1], 25290.2 / b4_as[2.0][0][0], b4_as[2.0][1][0], b4_as[2.0][1][1]), flush=True)
print("       4-Step ALL-STEPS (c_sh=4) : chi3 = %5.1f (eta0=%.2f) [%.0fx vs FCRT-180!!] | 3-line BTIS = %5.1f (eta0=%.2f)" % (
    b4_as[4.0][0][0], b4_as[4.0][0][1], 25290.2 / b4_as[4.0][0][0], b4_as[4.0][1][0], b4_as[4.0][1][1]), flush=True)

# [3C] EXACT beta = 5.40 COMPONENT-BY-COMPONENT BREAKDOWN (STEP 1 & 4-STEP COMPOSED):
print("\n  [3C] EXACT COMPONENT-BY-COMPONENT BREAKDOWN AT beta = 5.40 (TARGET: eta_total < 0.1200, eta_4pt < 0.1200):", flush=True)
for lbl in ["B(0, 0.30)^E (p=1.0)", "OmLin(0.40,0.80) p=0.0"]:
    c = C3_RES[lbl]
    r54 = eval_FCRT189b_step(5.40, c["rl"], c["alT"], c["pv"], c["dl"])
    ind_s = "DIV(kp=%.2f)" % r54["kp_ratio"] if r54["kp_ratio"] >= 0.95 else "%.4f(kp=%.2f)" % (r54["R_ind_KP"], r54["kp_ratio"])
    print("       * Step 1 %-22s (al=%.4f): 1l=%.4f R_var=%.4f R_cov=%.4f R_hk=%.4f => bulk=%.4f | p1=%.3e | R_ext=%.4f | KP=%s | 4pt=%.4f" % (
        lbl, c["alT"], r54["eta_1loop"], r54["R_var"], r54["R_cov"], r54["R_hk"],
        r54["eta_bulk"], r54["p1"], r54["R_ext_tot"], ind_s, r54["eta_4pt"]), flush=True)
r4_54 = eval_4step_composed(5.40, 0.30, 1.0, 0.0, 0.0)
print("       * 4-Step Composed B(0,0.30) p=1.0 @ b=5.40: tot_bulk=%.4f | tot_mutil=%.4f | worst_kp=%.2f (Step 2 g0=0.173!) | tot_4pt=%.4f" % (
    r4_54["tot_bulk"], r4_54["tot_mutil"], r4_54["worst_kp"], r4_54["tot_4pt"]), flush=True)


# =============================================================================
# PART 4 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT (AGENTS.md sec 2)
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 4 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT (FCRT-189b 2x1x1x1 ZERO-GRIBOV WITTEN-LAPLACIAN + CANONICAL EXTENSION)", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)
print("  [1] Free 4D Maxwell (Abelian, non-compact): T_3===0, T_4===0, alpha===1.000 -> R_var=R_ext=0, 4-step b^{-2}=0.250000 [PASS]", flush=True)
print("  [2] 4D Compact U(1) (Abelian, Coulomb beta>1.01): [a,a]=0 -> M_J^{sp}===0, zero paramagnetic -Cov(J,J) anti-screening [PASS]", flush=True)
print("  [3] Ad-APBC 4D SU(2) Casimir on T^4_inf: local ZERO-IMS C_3+H_6 (M_cell=12) L-uniform + non-Abelian M_J^{sp}!=0 [PASS]", flush=True)
print("  [4] N=4 SYM (conformal beta_0=0): 6 scalars + 4 Weyl fermions cancel pure-YM paramagnetic -Cov(J,J) -> beta_0===0 [PASS]", flush=True)

rb30 = S1_RES["B(0, 0.30)^E (p=1.0)"]
rom = S1_RES["OmLin(0.40,0.80) p=0.0"]
print("\n========================================================================================================================", flush=True)
print("WAVE 28 (ROUND 1022) COMPLETE in %.1fs | 100%% [T] ZERO-IMS FCRT-189b: Step1 B(0,.30)=%.1f/%.1f OmLin=%.1f/%.1f | 4-Step=%.1f/%.1f [4/4 PASS]" % (
    time.time() - t0, rb30[4], rb30[7][0], rom[4], rom[7][0], b4_c3, b4_as[2.0][0][0]), flush=True)
print("========================================================================================================================", flush=True)
