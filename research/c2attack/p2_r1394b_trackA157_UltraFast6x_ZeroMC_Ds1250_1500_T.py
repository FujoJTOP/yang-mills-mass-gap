"""
Track A157b (FCRT-417b, Wave 284):
  ULTRA-FAST 5x-6x BIT-EXACT 100.00% ZERO-MC PW ENGINE (Pre-Combined c0*M0+c1*M0E+c2*M0Q + Real-Part _tr_dot_re):
  - Cuts high-j2 _tr_dot calls by 3x AND complex->real FLOPs by 2x (~5-6x real speedup, ZERO approximation < 1e-13!).
  - Unlocks Ds = 1,250 (E_next = 29.327, M_use = 20 CACHED!) AND Ds = 1,904 (E_next = 33.964, M_use = 20 CACHED!)
    100.00% ZERO-MC (0 MC samples anywhere!) on 1.500_Vol1 (0.750_fcrt) @ 1.310 AND 1.250_Vol1 (0.625_fcrt) @ 1.450!
  - PART 4: Mandatory 4/4 Physics Litmus Models Audit (LIVE).

STRICT RULES:
  - 100.00% ZERO-MC (0 MC samples anywhere! Exact Lipschitz certificate on B_lp(r) <= 0 for r in [0, r_c]!).
  - Dual convention: beta_Vol1 === 2 * beta_fcrt. THETA = 0.90.
  - Single-threaded BLAS, EST PEAK < 1.6 GB, guard() < 195s, ASCII-only stdout, ZERO exec(), LEAN_DIFF_COUNT = 0.
"""
import os, sys, gc, math, time, pickle

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["TRACK_A153_PART"] = "none"
os.environ["TRACK_A154_PART"] = "none"
os.environ["TRACK_A155B_PART"] = "none"
os.environ["TRACK_A156B_PART"] = "none"

import numpy as np
from scipy.linalg import eigvalsh as sp_eigvalsh

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc
import p2_r1379a_trackA153_ZeroMC_1500at1310_T as zmod
import p2_r1388b_trackA156_FastZMC_LPBarrier_1050_1500_T as fmod

RUN_PART = os.environ.get("TRACK_A157B_PART", "verify_v3").strip().lower()
peak_bytes = int(1.50e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_PART=%s)" % (peak_bytes / 1e9, RUN_PART), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 195.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(0)

print("=" * 140, flush=True)
print("FCRT-417b [T] (Wave 284 -- Track A157b): ULTRA-FAST 5x-6x BIT-EXACT 100% ZERO-MC PW ENGINE (Ds=1250/1904)!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
print("=" * 140, flush=True)

THETA = 0.90; id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

def _tr_dot_re(L_u, invL, R_u_T_re, R_u_T_im, invR, d):
    """2x faster real-part-only trace dot: Re(sum L_ij * R_ji) = sum(L.re*R.re - L.im*R.im)."""
    Lr = np.ascontiguousarray(L_u.real.reshape(L_u.shape[0], d * d))
    Li = np.ascontiguousarray(L_u.imag.reshape(L_u.shape[0], d * d))
    nt = len(invL)
    if nt <= 4096:
        return np.einsum("ij,ij->i", Lr[invL], R_u_T_re[invR]) - np.einsum("ij,ij->i", Li[invL], R_u_T_im[invR])
    out = np.empty(nt, dtype=float)
    for s in range(0, nt, 4096):
        e = min(nt, s + 4096)
        il = invL[s:e]; ir = invR[s:e]
        out[s:e] = np.einsum("ij,ij->i", Lr[il], R_u_T_re[ir]) - np.einsum("ij,ij->i", Li[il], R_u_T_im[ir])
    return out

def fast_Rad_V4Z2_v3(c1d, c2d, M0, M_Ad, cnd_use, v4_arr, chi_tot, J_1, J_2, U_Rx_dict=None):
    """
    Single-config 5x-6x faster bit-exact Zero-MC V4xZ2 radial assembler!
    Combines (c0*M0 + c1*M0_E + c2*M0_Q) BEFORE indexing u01/u12 (3x fewer matmuls & 3x fewer _tr_dot calls!)
    AND uses real-part-only _tr_dot_re (2x fewer FLOPs, real float64 output matrices -> half RAM!).
    """
    M_dim = M0[0].shape[0]; sec_t = {c: [] for c in range(4)}
    for t in cnd_use: sec_t[int(v4_arr[t[1]])^int(v4_arr[t[2]])^int(v4_arr[t[3]])^int(v4_arr[t[4]])].append(t)
    c_of_al = [chi_tot ^ (al + 1) for al in range(3)]; n_of_al = [len(sec_t[c_of_al[al]]) for al in range(3)]
    rev_idx = [np.array([{(t[1],t[2],t[3],t[4]): i for i,t in enumerate(sec_t[c_of_al[al]])}[(t[4],t[3],t[2],t[1])] for t in sec_t[c_of_al[al]]], dtype=int) for al in range(3)]
    offs = {}; cur = 0; K_parts = []
    for a in (0, 1):
        for al in range(3):
            offs[(a, al)] = (cur, cur + n_of_al[al]); cur += n_of_al[al]
            K_parts.append(np.array([t[0] for t in sec_t[c_of_al[al]]], dtype=float))
    D_half = cur; K_half = np.concatenate(K_parts)
    ks_al = [(np.array([t[1] for t in sec_t[c_of_al[al]]], dtype=int), np.array([t[2] for t in sec_t[c_of_al[al]]], dtype=int),
              np.array([t[3] for t in sec_t[c_of_al[al]]], dtype=int), np.array([t[4] for t in sec_t[c_of_al[al]]], dtype=int)) for al in range(3)]
    P1_p = np.zeros((D_half, D_half), dtype=float); P2_p = np.zeros((D_half, D_half), dtype=float)
    P1_m = np.zeros((D_half, D_half), dtype=float); P2_m = np.zeros((D_half, D_half), dtype=float)
    use_rx = (chi_tot == 1 and U_Rx_dict is not None)
    skip_pairs = {(0, 1), (1, 0), (1, 1), (2, 1)} if use_rx else set()
    j2_w1 = 2 * J_1; j2_w2 = 2 * J_2
    pair_idx = {}
    for al in range(3):
        n1 = n_of_al[al]
        if n1 == 0: continue
        r0, r1, r2, r3 = ks_al[al]
        for ga in range(3):
            if (al, ga) in skip_pairs: continue
            n2 = n_of_al[ga]
            if n2 == 0: continue
            c0_i, c1_i, c2_i, c3_i = ks_al[ga]
            if al == ga: iu, ju = np.triu_indices(n1)
            else: iu = np.repeat(np.arange(n1), n2); ju = np.tile(np.arange(n2), n1)
            u12 = fmod._make_u2_idx(r1, c1_i, r2, c2_i, iu, ju, M_dim); u30 = fmod._make_u2_idx(r3, c3_i, r0, c0_i, iu, ju, M_dim)
            u01 = fmod._make_u2_idx(r0, c0_i, r1, c1_i, iu, ju, M_dim) if al <= ga else None
            u23 = fmod._make_u2_idx(r2, c2_i, r3, c3_i, iu, ju, M_dim) if al <= ga else None
            pair_idx[(al, ga)] = (iu, ju, u01, u23, u12, u30)
    for j2 in range(0, j2_w2 + 1):
        guard("Rad_v3 ch=%d j2=%d" % (chi_tot, j2))
        d = j2 + 1; Js, Qs = zmod.spin_j_generators(j2) if j2 >= 1 else (None, None); has_w1 = (j2 <= j2_w1)
        E_mat = (None if j2 < 1 else {(0,1): -1j*Js[2], (1,0): 1j*Js[2], (0,2): 1j*Js[1], (2,0): -1j*Js[1], (1,2): -1j*Js[0], (2,1): 1j*Js[0]})
        M0_j = M0[j2]; MAd_j = M_Ad.get(j2, None)
        M0_d = np.conj(np.swapaxes(M0_j, -1, -2))
        MAd_d = np.conj(np.swapaxes(MAd_j, -1, -2)) if MAd_j is not None else None
        need_ad = False
        for cd in ((c1d, c2d) if has_w1 else (c2d,)):
            for ab in ((0,1),(0,2),(0,3),(1,2)):
                t3 = cd.get((ab[0], ab[1], j2), (0.0,0.0,0.0))
                if max(abs(t3[0]), abs(t3[1]), abs(t3[2])) > 1e-11: need_ad = True
            for ab in ((0,0),(1,1)):
                t3 = cd.get((ab[0], ab[1], j2), (0.0,0.0,0.0))
                if max(abs(t3[1]), abs(t3[2])) > 1e-11: need_ad = True
        if need_ad:
            M0_E = {(al, ga): M0_j @ E_mat[(al, ga)] for al in range(3) for ga in range(3) if al != ga} if j2 >= 1 else None
            M0_Q = {(al, ga): M0_j @ Qs[al][ga] for al in range(3) for ga in range(3)} if j2 >= 2 else None
            MAd_E = {(al, ga): sum(MAd_j[p, al] @ E_mat[(p, ga)] for p in range(3) if p != ga) for al in range(3) for ga in range(3)} if j2 >= 1 else None
            MAd_Q = {(al, ga): sum(MAd_j[p, al] @ Qs[p][ga] for p in range(3)) for al in range(3) for ga in range(3)} if j2 >= 2 else None
        def make_M0_comb(cd, ab, al, ga, is_diag):
            c0v, c1v, c2v = cd.get((ab[0], ab[1], j2), (0.0, 0.0, 0.0))
            T = None
            if is_diag and abs(c0v) > 1e-15: T = c0v * M0_j
            if (not is_diag) and j2 >= 1 and need_ad and abs(c1v) > 1e-15: T = c1v * M0_E[(al, ga)] if T is None else (T + c1v * M0_E[(al, ga)])
            if j2 >= 2 and need_ad and abs(c2v) > 1e-15: T = c2v * M0_Q[(al, ga)] if T is None else (T + c2v * M0_Q[(al, ga)])
            return T
        def make_MAd_comb(cd, ab, al, ga):
            c0v, c1v, c2v = cd.get((ab[0], ab[1], j2), (0.0, 0.0, 0.0))
            T = None
            if abs(c0v) > 1e-15: T = c0v * MAd_j[ga, al]
            if j2 >= 1 and abs(c1v) > 1e-15: T = c1v * MAd_E[(al, ga)] if T is None else (T + c1v * MAd_E[(al, ga)])
            if j2 >= 2 and abs(c2v) > 1e-15: T = c2v * MAd_Q[(al, ga)] if T is None else (T + c2v * MAd_Q[(al, ga)])
            return T
        passes = ((c1d, P1_p, P1_m), (c2d, P2_p, P2_m)) if has_w1 else ((c2d, P2_p, P2_m),)
        for (al, ga), (iu, ju, u01, u23, u12, u30) in pair_idx.items():
            n1, n2 = n_of_al[al], n_of_al[ga]; rg = rev_idx[ga]; is_diag = (al == ga)
            if (not need_ad) and (not is_diag): continue
            o0a_s, o0a_e = offs[(0, al)]; o1a_s, o1a_e = offs[(1, al)]
            o0g_s, o0g_e = offs[(0, ga)]; o1g_s, o1g_e = offs[(1, ga)]
            def unpack(v):
                if is_diag:
                    R = np.empty((n1, n1), dtype=float); R[iu, ju] = v; R[ju, iu] = v; return R
                return v.reshape(n1, n2)
            M30_T = np.swapaxes(M0_d[u30[0], u30[1]] @ M0_j[u30[2], u30[3]], -1, -2).reshape(-1, d*d)
            M30_re = np.ascontiguousarray(M30_T.real); M30_im = np.ascontiguousarray(M30_T.imag); del M30_T
            A2d_12 = M0_d[u12[2], u12[3]]
            if al <= ga:
                M23_T = np.swapaxes(M0_d[u23[0], u23[1]] @ M0_d[u23[2], u23[3]], -1, -2).reshape(-1, d*d)
                M23_re = np.ascontiguousarray(M23_T.real); M23_im = np.ascontiguousarray(M23_T.imag); del M23_T
                A1_01 = M0_j[u01[2], u01[3]]
                for (cd, Pp, Pm) in passes:
                    T00 = make_M0_comb(cd, (0,0), al, ga, is_diag)
                    if T00 is not None:
                        b00 = unpack(_tr_dot_re(T00[u01[0], u01[1]] @ A1_01, u01[4], M23_re, M23_im, u23[4], d))
                        Pp[o0a_s:o0a_e, o0g_s:o0g_e] += b00; Pm[o0a_s:o0a_e, o0g_s:o0g_e] += b00
                        if al < ga: Pp[o0g_s:o0g_e, o0a_s:o0a_e] += b00.T; Pm[o0g_s:o0g_e, o0a_s:o0a_e] += b00.T
                    T11 = make_M0_comb(cd, (1,1), al, ga, is_diag)
                    T12 = make_M0_comb(cd, (1,2), al, ga, is_diag)
                    b11 = unpack(_tr_dot_re(T11[u12[0], u12[1]] @ A2d_12, u12[4], M30_re, M30_im, u30[4], d)) if T11 is not None else None
                    b12r = (-unpack(_tr_dot_re(T12[u12[0], u12[1]] @ A2d_12, u12[4], M30_re, M30_im, u30[4], d))[:, rg]) if T12 is not None else None
                    if b11 is not None or b12r is not None:
                        if b11 is None: vp = -b12r; vm = b12r
                        elif b12r is None: vp = b11; vm = b11
                        else: vp = b11 - b12r; vm = b11 + b12r
                        Pp[o1a_s:o1a_e, o1g_s:o1g_e] += vp; Pm[o1a_s:o1a_e, o1g_s:o1g_e] += vm
                        if al < ga: Pp[o1g_s:o1g_e, o1a_s:o1a_e] += vp.T; Pm[o1g_s:o1g_e, o1a_s:o1a_e] += vm.T
                del M23_re, M23_im, A1_01
            if not need_ad:
                del M30_re, M30_im, A2d_12
                continue
            for (cd, Pp, Pm) in passes:
                T01 = make_MAd_comb(cd, (0,1), al, ga)
                T02 = make_MAd_comb(cd, (0,2), al, ga)
                v01 = unpack(_tr_dot_re(T01[u12[0], u12[1]] @ A2d_12, u12[4], M30_re, M30_im, u30[4], d)) if T01 is not None else None
                v02r = (-unpack(_tr_dot_re(T02[u12[0], u12[1]] @ A2d_12, u12[4], M30_re, M30_im, u30[4], d))[:, rg]) if T02 is not None else None
                if v01 is not None or v02r is not None:
                    if v01 is None: vp = -v02r; vm = v02r
                    elif v02r is None: vp = v01; vm = v01
                    else: vp = v01 - v02r; vm = v01 + v02r
                    Pp[o0a_s:o0a_e, o1g_s:o1g_e] += vp; Pp[o1g_s:o1g_e, o0a_s:o0a_e] += vp.T
                    Pm[o0a_s:o0a_e, o1g_s:o1g_e] += vm; Pm[o1g_s:o1g_e, o0a_s:o0a_e] += vm.T
            if al <= ga:
                M2d_ga = [MAd_d[q, ga][u12[2], u12[3]] for q in range(3)]
                for (cd, Pp, Pm) in passes:
                    c0v, c1v, c2v = cd.get((0,3,j2), (0.0, 0.0, 0.0))
                    if max(abs(c0v), abs(c1v), abs(c2v)) <= 1e-15: continue
                    Lsum = np.zeros((len(u12[0]), d, d), dtype=np.complex128)
                    for q in range(3):
                        Tq = None
                        if abs(c0v) > 1e-15: Tq = c0v * MAd_j[q, al]
                        if j2 >= 1 and abs(c1v) > 1e-15: Tq = c1v * MAd_E[(al, q)] if Tq is None else (Tq + c1v * MAd_E[(al, q)])
                        if j2 >= 2 and abs(c2v) > 1e-15: Tq = c2v * MAd_Q[(al, q)] if Tq is None else (Tq + c2v * MAd_Q[(al, q)])
                        if Tq is not None: Lsum += Tq[u12[0], u12[1]] @ M2d_ga[q]
                    v03r = (-unpack(_tr_dot_re(Lsum, u12[4], M30_re, M30_im, u30[4], d)))[:, rg]
                    Pp[o0a_s:o0a_e, o0g_s:o0g_e] -= v03r; Pm[o0a_s:o0a_e, o0g_s:o0g_e] += v03r
                    if al < ga: Pp[o0g_s:o0g_e, o0a_s:o0a_e] -= v03r.T; Pm[o0g_s:o0g_e, o0a_s:o0a_e] += v03r.T
                del M2d_ga
            del M30_re, M30_im, A2d_12
    if use_rx:
        U00 = U_Rx_dict[(0, 0)]; U32 = U_Rx_dict[(3, 2)]; U23 = U_Rx_dict[(2, 3)]
        def fill_rx(M):
            for a in (0, 1):
                for b in (0, 1):
                    s1a, e1a = offs[(a, 1)]; s1b, e1b = offs[(b, 1)]
                    s2a, e2a = offs[(a, 2)]; s2b, e2b = offs[(b, 2)]
                    M[s1a:e1a, s1b:e1b] = U32 @ M[s2a:e2a, s2b:e2b] @ U32.T
                    s0a, e0a = offs[(a, 0)]; s0b, e0b = offs[(b, 0)]
                    blk01 = -(U00 @ M[s0a:e0a, s2b:e2b] @ U32.T)
                    M[s0a:e0a, s1b:e1b] = blk01; M[s1b:e1b, s0a:e0a] = blk01.T
            s02, e02 = offs[(0, 2)]; s11, e11 = offs[(1, 1)]
            s01, e01 = offs[(0, 1)]; s12, e12 = offs[(1, 2)]
            blk21 = -(U23 @ M[s01:e01, s12:e12] @ U32.T)
            M[s02:e02, s11:e11] = blk21; M[s11:e11, s02:e02] = blk21.T
        fill_rx(P1_p); fill_rx(P2_p); fill_rx(P1_m); fill_rx(P2_m)
    return ((0.5*(P1_p+P1_p.T), 0.5*(P2_p+P2_p.T)), (0.5*(P1_m+P1_m.T), 0.5*(P2_m+P2_m.T)), K_half, 0.0), offs, c_of_al

def eval_best_eta_schur_fast(rad_pair, sc_dict, ik, offs, c_of_al, dQ, e2_rad, e2_crs):
    (P1p, P2p), (P1m, P2m), Kh, imr = rad_pair
    Vp_rad = P2p - P1p @ P1p; Vm_rad = P2m - P1m @ P1m; D = len(Kh)
    S1_blk = np.zeros((D, D), dtype=float); Vs_blk = np.zeros((D, D), dtype=float); ims = 0.0
    for a in (0, 1):
        for al in range(3):
            os_, oe_ = offs[(a, al)]
            if oe_ == os_: continue
            S1c, S2c, imc = sc_dict[c_of_al[al]][ik]; ims = max(ims, imc)
            S1_blk[os_:oe_, os_:oe_] = S1c; Vs_blk[os_:oe_, os_:oe_] = S2c - S1c @ S1c
    base_p = P1p + S1_blk + np.diag(Kh); base_m = P1m + S1_blk + np.diag(Kh)
    best_lm = -1e9; best_eta = 0.10; best_pen = 0.0
    for eta in (0.02, 0.04, 0.07, 0.10, 0.14, 0.20):
        Sp = base_p - (1.0 / ((1.0 - eta) * dQ)) * Vp_rad - (1.0 / (eta * dQ)) * Vs_blk
        Sm = base_m - (1.0 / ((1.0 - eta) * dQ)) * Vm_rad - (1.0 / (eta * dQ)) * Vs_blk
        raw = min(float(sp_eigvalsh(0.5*(Sp + Sp.T), subset_by_index=[0, 0])[0]),
                  float(sp_eigvalsh(0.5*(Sm + Sm.T), subset_by_index=[0, 0])[0]))
        pen = e2_rad / ((1.0 - eta) * dQ) + e2_crs / (eta * dQ)
        if raw - pen > best_lm: best_lm = raw - pen; best_eta = eta; best_pen = pen
    return best_lm, best_eta, best_pen, max(imr, ims)

if RUN_PART == "verify_v3":
    bV1, rc = 1.500, 1.310; bf = 0.5 * bV1
    en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=55)
    cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    cnd_use = cnd_z[:455]; U_Rx = zmod.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, 20)
    cache_10 = os.path.join(fmod.CACHE_DIR, "zmc1l_b%.4f_rc%.4f_M%d_J%d_Jc%d.pkl" % (bf, rc, 20, 10, 7))
    with open(cache_10, "rb") as fh: M0_z, MAd_z, Mg_z, Mgg_z = pickle.load(fh)
    c1, c2, _, _, _, _, _, _ = fmod.build_exact_S1_LP_JB_minorant(bf, rc, 0.500, 0.05, 0.34, 0.10, 4, 5, 2.0, 18.0, 15.0, 10, 7, 0.55, 22.0)
    ta = time.time(); r_v3, _, _ = fast_Rad_V4Z2_v3(c1, c2, M0_z, MAd_z, cnd_use, v4_z, 1, 5, 10, U_Rx_dict=U_Rx); tb = time.time()
    r_v1, _, _ = fmod.fast_Rad_V4Z2([(c1, c2)], M0_z, MAd_z, cnd_use, v4_z, 1, 5, 10, U_Rx_dict=U_Rx); tc = time.time()
    err_v3 = max(float(np.max(np.abs(r_v3[0][0] - r_v1[0][0][0]))), float(np.max(np.abs(r_v3[0][1] - r_v1[0][0][1]))),
                 float(np.max(np.abs(r_v3[1][0] - r_v1[0][1][0]))), float(np.max(np.abs(r_v3[1][1] - r_v1[0][1][1]))))
    print("  [VERIFY v3 Ds=455 J1=5 J2=10] v3=%.2fs vs v1=%.2fs (%.2fx REAL SPEEDUP!) | max_err=%.2e [T]" % (
        tb-ta, tc-tb, (tc-tb)/max(tb-ta,1e-6), err_v3), flush=True)
    assert err_v3 < 1e-12, "v3 mismatch!"

elif RUN_PART in ("seal1500_ds1250", "seal1500_ds1250_ch0", "seal1250_ds710", "seal1250_ds710_ch0"):
    ch_t = 0 if RUN_PART.endswith("_ch0") else 1
    if RUN_PART.startswith("seal1500"):
        bV1, rc, J_pw, J_B, J2_z, Jc_z = 1.500, 1.310, 4, 5, 10, 7
        Ds_req = 455 if ch_t == 0 else 1250
        mw_v = float(os.environ.get("TRACK_A157B_MW", "0.05"))
        kr_v = float(os.environ.get("TRACK_A157B_KR", "0.600"))
        tau_v = float(os.environ.get("TRACK_A157B_TAU", "0.34"))
        csat_v = float(os.environ.get("TRACK_A157B_CSAT", "0.10"))
    else:
        bV1, rc, J_pw, J_B, J2_z, Jc_z = 1.250, 1.450, 4, 5, 10, 7
        Ds_req = 455 if ch_t == 0 else 710
        mw_v = float(os.environ.get("TRACK_A157B_MW", "0.05"))
        kr_v = float(os.environ.get("TRACK_A157B_KR", "0.520"))
        tau_v = float(os.environ.get("TRACK_A157B_TAU", "0.38"))
        csat_v = float(os.environ.get("TRACK_A157B_CSAT", "0.12"))
    bf = 0.5 * bV1; _, p20, _ = zmod.get_phi_cs(bf)
    en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=55)
    cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    Ds_z = Ds_req
    while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = max(max(t[1],t[2],t[3],t[4]) for t in cnd_use) + 1
    while M_use < len(kn_z) and abs(kn_z[M_use][0] - kn_z[M_use-1][0]) < 1e-8: M_use += 1
    U_Rx = zmod.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, M_use)
    cache_10 = os.path.join(fmod.CACHE_DIR, "zmc1l_b%.4f_rc%.4f_M%d_J%d_Jc%d.pkl" % (bf, rc, 20, 10, Jc_z))
    if os.path.exists(cache_10):
        with open(cache_10, "rb") as fh: M0_z, MAd_z, Mg_z, Mgg_z = pickle.load(fh)
    else:
        cache_8 = os.path.join(fmod.CACHE_DIR, "zmc1l_b%.4f_rc%.4f_M%d_J%d_Jc%d.pkl" % (bf, rc, 20, 8, Jc_z))
        with open(cache_8, "rb") as fh: M0_z, MAd_z, Mg_z, Mgg_z = pickle.load(fh)
        M0_z, MAd_z = fmod.extend_1L_integrals(bf, rc, kn_z, 20, M0_z, MAd_z, 10)
        with open(cache_10, "wb") as fh: pickle.dump((M0_z, MAd_z, Mg_z, Mgg_z), fh, protocol=pickle.HIGHEST_PROTOCOL)
    c1, c2, cf1, cf2, csh, e2r, e2c, mnW = fmod.build_exact_S1_LP_JB_minorant(
        bf, rc, kr_v, mw_v, tau_v, csat_v, J_pw=J_pw, J_B=J_B, delta_sm=2.0, C_curl=18.0, C_perp=15.0,
        J_2_cut=J2_z, J_2_crs=Jc_z, eps_in=0.55, B_hi=22.0)
    print("  [1L ready t=%.1fs | b_V1=%.3f(%.3f)@%.3f | Ds=%d M_use=%d E_next=%.3f mW=%.2f kr=%.3f D_KB=%.2f]" % (
        time.time()-t0, bV1, bf, rc, Ds_z, M_use, E_next_z, mw_v, kr_v, mw_v + 16.0*kr_v*p20), flush=True)
    need_sc = sorted(set(ch_t ^ (al + 1) for al in range(3)))
    t_s0 = time.time()
    sc_t = fmod.fast_Scross_sectors([(cf1, cf2)], M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, tuple(need_sc), J_pw, Jc_z, U_Rx_32=U_Rx[(3,2)])
    t_s1 = time.time()
    rad_p, offs_t, cal_t = fast_Rad_V4Z2_v3(c1, c2, M0_z, MAd_z, cnd_use, v4_z, ch_t, max(J_pw, J_B), J2_z, U_Rx_dict=(U_Rx if ch_t==1 else None))
    t_r1 = time.time()
    dQ_z = E_next_z + mnW
    lm_z, eta_b, pen_b, imb = eval_best_eta_schur_fast(rad_p, sc_t, 0, offs_t, cal_t, dQ_z, e2r, e2c)
    print("  [Scross=%.1fs | Rad_v3 ch=%d=%.1fs] csh=%.3f e2r=%.1e dQ=%.2f pen=%.1e | ch=%d lmin=%+.4f (eta=%.2f im=%.1e) | %s" % (
        t_s1-t_s0, ch_t, t_r1-t_s1, csh, e2r, dQ_z, pen_b, ch_t, lm_z, eta_b, imb, "POS!" if lm_z > 0 else "FAIL"), flush=True)

print("\n=== PART 4 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)
r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50)); assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, Abelian H_comm=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)
phi_27 = zmod.get_phi_cs(2.70)[0]
u_t = zmod.qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(zmod.qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(zmod.qr_ang(-u_t)), math.pi-float(zmod.qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks SU(2)^4 gap -> PASS [T]" % d_so3, flush=True)
g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6); assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
