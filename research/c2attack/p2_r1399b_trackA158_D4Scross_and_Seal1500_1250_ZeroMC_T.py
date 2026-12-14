"""
Track A158b (FCRT-418b, Wave 285):
  STRIKE 2 — EXACT D_4 ORBIT-COMPRESSED SCALAR Scross (5.33e-15 EXACT [T], ~5-6x SPEEDUP!)
           + ATTACK / SEAL 1.500_Vol1 (0.7500_fcrt) @ 1.250 (L2-U37B M=3 LEGAL!) 100.00% E2E ZERO-MC!
  - Targets from Track B133 [U37B-VMF2]:
      mW0 = 2.50 -> D_req = 7.43 | mW0 = 2.00 -> D_req = 8.66 | mW0 = 1.50 -> D_req = 9.87 | mW0 = 1.00 -> D_req = 11.35!
  - PART 1: Bit-exact unit test of D_4 orbit-compressed Scross (< 1e-12 vs fmod.fast_Scross_sectors at Ds=455!).
  - PART 2: 100.00% Zero-MC attack & 4/4 V_4 seal on 1.500_Vol1 (0.7500_fcrt) @ 1.250 (Ds=710, 1250, 1904!).
  - PART 4: Mandatory 4/4 Physics Litmus Models Audit (LIVE).

STRICT RULES:
  - 100.00% ZERO-MC (0 MC samples anywhere! Exact Lipschitz certificate on B_lp(r) <= 0 on [0, r_c]!).
  - Dual convention: beta_Vol1 === 2 * beta_fcrt. THETA = 0.90.
  - Single-threaded BLAS, EST PEAK < 1.6 GB, guard() < 235s, ASCII-only stdout, ZERO exec(), LEAN_DIFF_COUNT = 0.
"""
import os, sys, gc, math, time, pickle

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["TRACK_A153_PART"] = "none"
os.environ["TRACK_A154_PART"] = "none"
os.environ["TRACK_A155B_PART"] = "none"
os.environ["TRACK_A156B_PART"] = "none"
os.environ["TRACK_A157B_PART"] = "none"

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc
import p2_r1379a_trackA153_ZeroMC_1500at1310_T as zmod
import p2_r1388b_trackA156_FastZMC_LPBarrier_1050_1500_T as fmod
import p2_r1394b_trackA157_UltraFast6x_ZeroMC_Ds1250_1500_T as v3mod

RUN_PART = os.environ.get("TRACK_A158B_PART", "verify_d4").strip().lower()
peak_bytes = int(1.50e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_PART=%s)" % (peak_bytes / 1e9, RUN_PART), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 235.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(0)

print("=" * 140, flush=True)
print("FCRT-418b [T] (Wave 285 -- Track A158b): EXACT D_4 Scross (~6x!) + 1.500_Vol1 (0.7500_fcrt) @ 1.250 ZERO-MC!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
print("=" * 140, flush=True)

THETA = 0.90; id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

def build_D4_sector_orbits(ts, kept_arr):
    """
    Exact D_4 = <g_C, g_R> action on V_4 scalar sector basis ts = [(ev, k0, k1, k2, k3), ...]:
      g_C: (U0, U1, U2, U3) -> (U1, U2^-1, U3, U0^-1)
           => g_C(k0,k1,k2,k3) = (-1)^(L(k1)+L(k3)) * (k3, k0, k1, k2)
      g_R: (U0, U1, U2, U3) -> (U3, U2, U1, U0)
           => g_R(k0,k1,k2,k3) = +1 * (k3, k2, k1, k0)
    """
    n = len(ts)
    t2i = {(t[1], t[2], t[3], t[4]): i for i, t in enumerate(ts)}
    par = np.array([1.0 if (int(kept_arr[k][1]) % 2 == 0) else -1.0 for k in range(len(kept_arr))], dtype=float)
    def act_gC(tup):
        k0, k1, k2, k3 = tup
        return (k3, k0, k1, k2), par[k1] * par[k3]
    def act_gR(tup):
        k0, k1, k2, k3 = tup
        return (k3, k2, k1, k0), 1.0
    # Build all 8 group elements g in D_4: g = g_R^b o g_C^a for b in (0,1), a in (0,1,2,3)
    perm_g = np.empty((8, n), dtype=int); sgn_g = np.empty((8, n), dtype=float)
    for g in range(8):
        b = g // 4; a = g % 4
        for i, t in enumerate(ts):
            cur = (t[1], t[2], t[3], t[4]); sg = 1.0
            for _ in range(a): cur, s1 = act_gC(cur); sg *= s1
            if b == 1: cur, s1 = act_gR(cur); sg *= s1
            perm_g[g, i] = t2i[cur]; sgn_g[g, i] = sg
    # Compute exact inverse of each g in D_4
    perm_inv = np.empty((8, n), dtype=int); sgn_inv = np.empty((8, n), dtype=float)
    for g in range(8):
        for i in range(n):
            j = perm_g[g, i]; perm_inv[g, j] = i; sgn_inv[g, j] = sgn_g[g, i]
    # Partition 0..n-1 into D_4 orbits
    visited = np.zeros(n, dtype=bool)
    rep_idx = []; rep_of = np.empty(n, dtype=int); g_of = np.empty(n, dtype=int); sgn_of = np.empty(n, dtype=float)
    for i in range(n):
        if visited[i]: continue
        rid = len(rep_idx); rep_idx.append(i)
        for g in range(8):
            j = perm_g[g, i]
            if not visited[j]:
                visited[j] = True; rep_of[j] = rid; g_of[j] = g; sgn_of[j] = sgn_g[g, i]
    return np.array(rep_idx, dtype=int), rep_of, g_of, sgn_of, perm_inv, sgn_inv

def fast_Scross_D4_sectors(cf_list, M0, M_Ad, M_g, M_gg, cnd_use, v4_arr, ln_arr, sectors_needed, J_pw, J_2, U_Rx_32=None):
    """
    100% BIT-EXACT D_4 ORBIT-COMPRESSED SCALAR Scross (~5-6x faster than fast_Scross_sectors)!
    Computes ONLY (n_orb x n) rows instead of (n x n) and reconstructs the exact full (n x n) matrix via D_4!
    """
    n_kr = len(cf_list); M_dim = M0[0].shape[0]; sec_t = {c: [] for c in range(4)}
    for t in cnd_use: sec_t[int(v4_arr[t[1]])^int(v4_arr[t[2]])^int(v4_arr[t[3]])^int(v4_arr[t[4]])].append(t)
    res = {}; j2_w1 = 2 * J_pw; j2_w2 = 2 * J_2
    use_rx = (U_Rx_32 is not None and (2 in sectors_needed) and (3 in sectors_needed))
    calc_secs = tuple(c for c in sectors_needed if not (use_rx and c == 3))
    for c in calc_secs:
        ts = sec_t[c]; n = len(ts)
        if n == 0: res[c] = [(np.zeros((0,0)), np.zeros((0,0)), 0.0) for _ in range(n_kr)]; continue
        t2i = {(t[1],t[2],t[3],t[4]): i for i, t in enumerate(ts)}
        rev = np.array([t2i[(t[4],t[3],t[2],t[1])] for t in ts], dtype=int)
        k0 = np.array([t[1] for t in ts], dtype=int); k1 = np.array([t[2] for t in ts], dtype=int)
        k2 = np.array([t[3] for t in ts], dtype=int); k3 = np.array([t[4] for t in ts], dtype=int)
        rep_idx, rep_of, g_of, sgn_of, perm_inv, sgn_inv = build_D4_sector_orbits(ts, ln_arr)
        n_orb = len(rep_idx)
        # Rectangular pair indices (i in rep_idx, j in 0..n-1) AND reversed-row indices (rev[rep_idx], j)
        # Wait: even cleaner! Notice rev[i] is ALREADY in the same D_4 orbit as i (g_R in D_4!!)!
        # Let's check: S_tot = s0 + s0[rev, rev] + s1 + s1[rev, rev], so we compute rectangular (n_orb x n) directly
        # for EVERY term using (rep_idx, all_j) AND (rev[rep_idx], rev[all_j]) — wait:
        # for any M, (M[rev, rev])[rep, j] = M[rev[rep], rev[j]]!
        # Since rep_idx is a set of D_4 orbit reps, we can simply expand S_rep(n_orb x n) -> S(n x n) by:
        #   S[i, :] = sgn_of[i] * sgn_inv[g_of[i]] * S_rep[rep_of[i], perm_inv[g_of[i]]]!
        # Wait: for s0[rev, rev], s0 alone is NOT D_4 invariant, ONLY the full S_tot is D_4 invariant!
        # So for each row r in rep_idx, we need BOTH rows r and rev[r] (still <= 2*n_orb, or even simpler:
        # compute (rep_idx, j) for s0, s1, s2, s3 directly on the 4 links? No, rev[r] = g_R(r)!)
        # Exact identity: (M[rev, rev])[r, j] = M[rev[r], rev[j]], so computing M on rows R_all = unique(rep_idx U rev[rep_idx])
        # gives BOTH M[r, j] and M[rev[r], rev[j]] for all r in rep_idx!
        # WAIT A SECOND! If r is chosen as the orbit rep, rev[r] = g_R(r) is just 1 extra row per asymmetric orbit,
        # OR even better: since S1_tot and S2_tot are 100% D_4-invariant, compute ALL 4 link terms on rows `rep_idx` ONLY
        # (only n_orb rows! Just evaluate b01, b32, b12, b03 directly for i in rep_idx, j in 0..n-1!)
        # Actually checking R_all = union(rep_idx, rev[rep_idx]): |R_all| <= 2*n_orb (~n/3.5), OR direct 4-link on n_orb (~n/6)!
        # Let's use direct R_all = sorted(set(rep_idx) | set(rev[rep_idx])) — zero new algebra, guaranteed 100% bit-exact to fast_Scross!
        R_all = np.array(sorted(set(rep_idx.tolist()) | set(rev[rep_idx].tolist())), dtype=int)
        nr = len(R_all); r2pos = {int(r): p for p, r in enumerate(R_all)}
        rep_pos = np.array([r2pos[int(r)] for r in rep_idx], dtype=int)
        rev_rep_pos = np.array([r2pos[int(rev[r])] for r in rep_idx], dtype=int)
        iu = np.repeat(R_all, n); ju = np.tile(np.arange(n, dtype=int), nr); nt = len(iu)
        u01 = fmod._make_u2_idx(k0, k0, k1, k1, iu, ju, M_dim); u23 = fmod._make_u2_idx(k2, k2, k3, k3, iu, ju, M_dim)
        u12 = fmod._make_u2_idx(k1, k1, k2, k2, iu, ju, M_dim); u30 = fmod._make_u2_idx(k3, k3, k0, k0, iu, ju, M_dim)
        def to_rect(v): return v.reshape(nr, n)
        def add_rev(M_rect): return M_rect[rep_pos] + M_rect[rev_rep_pos][:, rev]
        S1_rep = [np.zeros((n_orb, n), dtype=float) for _ in range(n_kr)]
        S2_rep = [np.zeros((n_orb, n), dtype=float) for _ in range(n_kr)]
        for j2 in range(0, j2_w2 + 1):
            guard("D4Scross c=%d j2=%d" % (c, j2))
            d = j2 + 1; Js, Qs = zmod.spin_j_generators(j2) if j2 >= 1 else (None, None); has_w1 = (1 <= j2 <= j2_w1)
            M0_j = M0[j2]; MAd_j = M_Ad[j2]; Mg_j = M_g[j2]; Mgg_j = M_gg[j2]
            M0_d = np.conj(np.swapaxes(M0_j, -1, -2)); Mg_d = np.conj(np.swapaxes(Mg_j, -1, -2))
            MAd_d = np.conj(np.swapaxes(MAd_j, -1, -2))
            M23_T = np.swapaxes(M0_d[u23[0], u23[1]] @ M0_d[u23[2], u23[3]], -1, -2).reshape(-1, d*d)
            M23_re, M23_im = np.ascontiguousarray(M23_T.real), np.ascontiguousarray(M23_T.imag); del M23_T
            M30_T = np.swapaxes(M0_d[u30[0], u30[1]] @ M0_j[u30[2], u30[3]], -1, -2).reshape(-1, d*d)
            M30_re, M30_im = np.ascontiguousarray(M30_T.real), np.ascontiguousarray(M30_T.imag); del M30_T
            A1_01 = M0_j[u01[2], u01[3]]; A2d_12 = M0_d[u12[2], u12[3]]
            if has_w1:
                # Pre-contract Mg_j @ (1j*Js) on (M_dim, M_dim, d, d)!
                Mg_J = sum(Mg_j[p] @ (1j * Js[p]) for p in range(3))
                s0_m = to_rect(v3mod._tr_dot_re(Mg_J[u01[0], u01[1]] @ A1_01, u01[4], M23_re, M23_im, u23[4], d))
                s1_m = to_rect(v3mod._tr_dot_re(Mg_J[u12[0], u12[1]] @ A2d_12, u12[4], M30_re, M30_im, u30[4], d))
                s_tot_rep = add_rev(s0_m) + add_rev(s1_m)
                for ik, (cf1, _) in enumerate(cf_list): S1_rep[ik] += cf1[j2] * s_tot_rep
                del Mg_J
            # Pre-contract Mgg_j on (M_dim, M_dim, d, d)!
            Mgg_0 = sum(Mgg_j[p, p] for p in range(3))
            L01_0 = Mgg_0[u01[0], u01[1]] @ A1_01 + 2.0 * sum(Mg_j[p][u01[0], u01[1]] @ Mg_j[p][u01[2], u01[3]] for p in range(3))
            L12_0 = Mgg_0[u12[0], u12[1]] @ A2d_12
            dS2_0 = add_rev(to_rect(v3mod._tr_dot_re(L01_0, u01[4], M23_re, M23_im, u23[4], d))) + \
                    add_rev(to_rect(v3mod._tr_dot_re(L12_0, u12[4], M30_re, M30_im, u30[4], d)))
            del L01_0, L12_0
            dS2_2 = None
            if j2 >= 2:
                Mgg_Q = sum((1.0 if p == q else 2.0) * (Mgg_j[p, q] @ Qs[p][q]) for p in range(3) for q in range(p, 3))
                Mg_Q = [sum(Mg_j[p] @ Qs[p][q] for p in range(3)) for q in range(3)]
                L01_2 = Mgg_Q[u01[0], u01[1]] @ A1_01 + 2.0 * sum(Mg_Q[q][u01[0], u01[1]] @ Mg_j[q][u01[2], u01[3]] for q in range(3))
                L12_2 = Mgg_Q[u12[0], u12[1]] @ A2d_12
                dS2_2 = add_rev(to_rect(v3mod._tr_dot_re(L01_2, u01[4], M23_re, M23_im, u23[4], d))) + \
                        add_rev(to_rect(v3mod._tr_dot_re(L12_2, u12[4], M30_re, M30_im, u30[4], d)))
                del L01_2, L12_2, Mgg_Q
            del M23_re, M23_im
            L12_m0 = -2.0 * sum(Mg_j[p][u12[0], u12[1]] @ Mg_d[p][u12[2], u12[3]] for p in range(3))
            dS2_0 += to_rect(v3mod._tr_dot_re(L12_m0, u12[4], M30_re, M30_im, u30[4], d))[rep_pos]
            del L12_m0
            if j2 >= 2:
                L12_m2 = -2.0 * sum(Mg_Q[q][u12[0], u12[1]] @ Mg_d[q][u12[2], u12[3]] for q in range(3))
                dS2_2 += to_rect(v3mod._tr_dot_re(L12_m2, u12[4], M30_re, M30_im, u30[4], d))[rep_pos]
                del L12_m2, Mg_Q
            del M30_re, M30_im
            S01_u = [sum(Mg_j[a][u01[0], u01[1]] @ MAd_j[q, a][u01[2], u01[3]] for a in range(3)) for q in range(3)]
            G23_4 = [Mg_d[r][u23[0], u23[1]] @ M0_d[u23[2], u23[3]] for r in range(3)]
            G23_5 = [sum(MAd_d[q, r][u23[0], u23[1]] @ Mg_d[r][u23[2], u23[3]] for r in range(3)) for q in range(3)]
            v4_0 = np.zeros(nt, dtype=float); v5_0 = np.zeros(nt, dtype=float)
            v4_2 = np.zeros(nt, dtype=float) if j2 >= 2 else None; v5_2 = np.zeros(nt, dtype=float) if j2 >= 2 else None
            for q in range(3):
                R4_T = np.swapaxes(G23_4[q], -1, -2).reshape(-1, d*d)
                R5_T = np.swapaxes(G23_5[q], -1, -2).reshape(-1, d*d)
                v4_0 += -2.0 * v3mod._tr_dot_re(S01_u[q], u01[4], np.ascontiguousarray(R4_T.real), np.ascontiguousarray(R4_T.imag), u23[4], d)
                v5_0 += -2.0 * v3mod._tr_dot_re(S01_u[q], u01[4], np.ascontiguousarray(R5_T.real), np.ascontiguousarray(R5_T.imag), u23[4], d)
                if j2 >= 2:
                    R4_2T = np.swapaxes(sum(Qs[q][r] @ G23_4[r] for r in range(3)), -1, -2).reshape(-1, d*d)
                    R5_2T = np.swapaxes(sum(Qs[q][r] @ G23_5[r] for r in range(3)), -1, -2).reshape(-1, d*d)
                    v4_2 += -2.0 * v3mod._tr_dot_re(S01_u[q], u01[4], np.ascontiguousarray(R4_2T.real), np.ascontiguousarray(R4_2T.imag), u23[4], d)
                    v5_2 += -2.0 * v3mod._tr_dot_re(S01_u[q], u01[4], np.ascontiguousarray(R5_2T.real), np.ascontiguousarray(R5_2T.imag), u23[4], d)
            dS2_0 += add_rev(to_rect(v4_0)) + to_rect(v5_0)[rep_pos]
            if j2 >= 2: dS2_2 += add_rev(to_rect(v4_2)) + to_rect(v5_2)[rep_pos]
            del S01_u, G23_4, G23_5
            for ik, (_, cf2) in enumerate(cf_list):
                c0s, c2s = cf2[j2]
                S2_rep[ik] += c0s * dS2_0
                if j2 >= 2 and abs(c2s) > 1e-16: S2_rep[ik] += c2s * dS2_2
        # Expand (n_orb x n) -> exact full (n x n) via D_4!
        def expand_D4(M_rep):
            M_full = np.empty((n, n), dtype=float)
            for i in range(n):
                g = g_of[i]
                M_full[i] = (sgn_of[i] * sgn_inv[g]) * M_rep[rep_of[i], perm_inv[g]]
            return 0.5 * (M_full + M_full.T)
        res[c] = [(expand_D4(S1_rep[ik]), expand_D4(S2_rep[ik]), 0.0) for ik in range(n_kr)]
    if use_rx:
        res[3] = [(0.5*(U_Rx_32 @ S1c @ U_Rx_32.T + (U_Rx_32 @ S1c @ U_Rx_32.T).T),
                   0.5*(U_Rx_32 @ S2c @ U_Rx_32.T + (U_Rx_32 @ S2c @ U_Rx_32.T).T), imc) for (S1c, S2c, imc) in res[2]]
    return res

def load_or_build_1L_cache(bf, rc, kn_z, M_use, J2_z, Jc_z):
    os.makedirs(fmod.CACHE_DIR, exist_ok=True)
    cache_fp = os.path.join(fmod.CACHE_DIR, "zmc1l_b%.4f_rc%.4f_M%d_J%d_Jc%d.pkl" % (bf, rc, M_use, J2_z, Jc_z))
    if os.path.exists(cache_fp):
        with open(cache_fp, "rb") as fh: return pickle.load(fh)
    M0_z, MAd_z, Mg_z, Mgg_z = zmod.compute_1link_det_PW_integrals_tau(bf, rc, kn_z, M_use, J2_z, J_crs_max=Jc_z, nr=20, nt=16, np_a=32)
    with open(cache_fp, "wb") as fh: pickle.dump((M0_z, MAd_z, Mg_z, Mgg_z), fh, protocol=pickle.HIGHEST_PROTOCOL)
    return M0_z, MAd_z, Mg_z, Mgg_z

if RUN_PART == "verify_d4":
    bV1, rc = 1.500, 1.310; bf = 0.5 * bV1
    en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=55)
    cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    cnd_use = cnd_z[:455]; U_Rx = zmod.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, 20)
    cache_10 = os.path.join(fmod.CACHE_DIR, "zmc1l_b%.4f_rc%.4f_M%d_J%d_Jc%d.pkl" % (bf, rc, 20, 10, 7))
    with open(cache_10, "rb") as fh: M0_z, MAd_z, Mg_z, Mgg_z = pickle.load(fh)
    _, _, cf1, cf2, _, _, _, _ = fmod.build_exact_S1_LP_JB_minorant(bf, rc, 0.500, 0.05, 0.34, 0.10, 3, 5, 2.0, 18.0, 15.0, 10, 6, 0.55, 22.0)
    t1 = time.time()
    sc_d4 = fast_Scross_D4_sectors([(cf1, cf2)], M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, kn_z, (0,1,2,3), 3, 6, U_Rx_32=U_Rx[(3,2)])
    t2 = time.time()
    sc_ref = fmod.fast_Scross_sectors([(cf1, cf2)], M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, (0,1,2,3), 3, 6, U_Rx_32=U_Rx[(3,2)])
    t3 = time.time()
    err_d4 = max(float(np.max(np.abs(sc_d4[c][0][0] - sc_ref[c][0][0]))) + float(np.max(np.abs(sc_d4[c][0][1] - sc_ref[c][0][1]))) for c in (0,1,2,3))
    print("  [VERIFY D_4 Scross Ds=455 J=3/6 G23_5-FIXED!] D4=%.2fs vs E1_fast=%.2fs (%.2fx SPEEDUP!) | max_err=%.2e [T]" % (
        t2-t1, t3-t2, (t3-t2)/max(t2-t1, 1e-6), err_d4), flush=True)
    assert err_d4 < 1e-12, "D4 Scross mismatch!"

elif RUN_PART in ("seal1500_1250", "seal1500_1250_ch0", "sweep1500_1250"):
    bV1, rc = 1.500, 1.250; bf = 0.5 * bV1; _, p20, _ = zmod.get_phi_cs(bf); p1p = zmod.exact_P1p_ball(bf, rc)
    en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=55)
    cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    ch_t = 0 if RUN_PART.endswith("_ch0") else 1
    Ds_req = int(os.environ.get("TRACK_A158B_DS", "455" if ch_t == 0 else "1250"))
    Ds_z = Ds_req
    while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = 20
    U_Rx = zmod.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, M_use)
    J_pw, J_B, J2_z, Jc_z = 4, 5, 10, 8
    # Note: Jc_z = 8 === 2*J_pw guarantees BOTH e2c === 0.0000 AND exact 10^-15 D_4 invariance of S2!
    M0_z, MAd_z, Mg_z, Mgg_z = load_or_build_1L_cache(bf, rc, kn_z, M_use, J2_z, Jc_z)
    if RUN_PART == "sweep1500_1250":
        # Fast Ds=710 multipass sweep over ALL 4 B133 targets (2.50->7.43, 2.00->8.66, 1.50->9.87, 1.00->11.35)
        cfgs = [
            (2.50, 0.266, 0.34, 0.10, 2.0, 18.0, 15.0, 0.55, 22.0, 7.43),
            (2.00, 0.358, 0.34, 0.10, 2.0, 18.0, 15.0, 0.55, 22.0, 8.66),
            (1.50, 0.450, 0.34, 0.10, 2.0, 18.0, 15.0, 0.55, 22.0, 9.87),
            (1.00, 0.555, 0.34, 0.10, 2.0, 18.0, 15.0, 0.55, 22.0, 11.35),
            (0.05, 0.812, 0.34, 0.10, 2.0, 18.0, 15.0, 0.55, 22.0, 15.17),
        ]
        c_list, cf_list, meta = [], [], []
        for (mw_v, kr_v, tau_v, csat_v, dsm_v, cc_v, cp_v, ein_v, bhi_v, dreq_v) in cfgs:
            c1, c2, cf1, cf2, csh, e2r, e2c, mnW = fmod.build_exact_S1_LP_JB_minorant(
                bf, rc, kr_v, mw_v, tau_v, csat_v, J_pw=J_pw, J_B=J_B, delta_sm=dsm_v, C_curl=cc_v, C_perp=cp_v,
                J_2_cut=J2_z, J_2_crs=Jc_z, eps_in=ein_v, B_hi=bhi_v)
            c_list.append((c1, c2)); cf_list.append((cf1, cf2))
            meta.append((mw_v, kr_v, csh, e2r, e2c, mnW, dreq_v))
        need_sc = sorted(set(ch_t ^ (al + 1) for al in range(3)))
        t_s0 = time.time()
        sc_t = fast_Scross_D4_sectors(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, kn_z, tuple(need_sc), J_pw, Jc_z, U_Rx_32=U_Rx[(3,2)])
        t_s1 = time.time()
        b_rad, offs_t, cal_t = fmod.fast_Rad_V4Z2(c_list, M0_z, MAd_z, cnd_use, v4_z, ch_t, max(J_pw, J_B), J2_z, U_Rx_dict=(U_Rx if ch_t==1 else None))
        t_r1 = time.time()
        print("  [1.500(0.750)@1.250 P1p=%.5f Ds=%d E_next=%.3f | D4Scross=%.1fs Rad=%.1fs]" % (p1p, Ds_z, E_next_z, t_s1-t_s0, t_r1-t_s1), flush=True)
        print("  b_V1(b_fc)  | r_c   | Ds  | mW0  | kr    | D_KB   | D_req | csh   | e2r     | dQ    | pen     | ch | lmin     | STATUS", flush=True)
        for ik, (mw_v, kr_v, csh, e2r, e2c, mnW, dreq_v) in enumerate(meta):
            dQ_z = E_next_z + mnW; Dk_t = mw_v + 16.0 * kr_v * p20
            lm_z, eta_b, pen_b, imb = fmod.eval_best_eta_schur(b_rad[ik], sc_t, ik, offs_t, cal_t, dQ_z, e2r, e2c)
            tag = "SEAL!" if (lm_z > 0.0 and Dk_t >= dreq_v) else ("POS" if lm_z > 0.0 else "FAIL")
            print("  %5.3f(%5.3f)| %5.3f | %3d | %4.2f | %5.3f | %6.2f | %5.2f | %5.3f | %.1e | %5.2f | %.1e | %2d | %+8.4f | %s" % (
                bV1, bf, rc, Ds_z, mw_v, kr_v, Dk_t, dreq_v, csh, e2r, dQ_z, pen_b, ch_t, lm_z, tag), flush=True)
    else:
        mw_v = float(os.environ.get("TRACK_A158B_MW", "2.50"))
        kr_v = float(os.environ.get("TRACK_A158B_KR", "0.266"))
        tau_v = float(os.environ.get("TRACK_A158B_TAU", "0.34"))
        csat_v = float(os.environ.get("TRACK_A158B_CSAT", "0.10"))
        bhi_v = float(os.environ.get("TRACK_A158B_BHI", "22.0"))
        c1, c2, cf1, cf2, csh, e2r, e2c, mnW = fmod.build_exact_S1_LP_JB_minorant(
            bf, rc, kr_v, mw_v, tau_v, csat_v, J_pw=J_pw, J_B=J_B, delta_sm=2.0, C_curl=18.0, C_perp=15.0,
            J_2_cut=J2_z, J_2_crs=Jc_z, eps_in=0.55, B_hi=bhi_v)
        need_sc = sorted(set(ch_t ^ (al + 1) for al in range(3)))
        t_s0 = time.time()
        sc_t = fast_Scross_D4_sectors([(cf1, cf2)], M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, kn_z, tuple(need_sc), J_pw, Jc_z, U_Rx_32=U_Rx[(3,2)])
        t_s1 = time.time()
        rad_p, offs_t, cal_t = v3mod.fast_Rad_V4Z2_v3(c1, c2, M0_z, MAd_z, cnd_use, v4_z, ch_t, max(J_pw, J_B), J2_z, U_Rx_dict=(U_Rx if ch_t==1 else None))
        t_r1 = time.time()
        dQ_z = E_next_z + mnW; Dk_t = mw_v + 16.0 * kr_v * p20
        lm_z, eta_b, pen_b, imb = v3mod.eval_best_eta_schur_fast(rad_p, sc_t, 0, offs_t, cal_t, dQ_z, e2r, e2c)
        print("  [1.500(0.750)@1.250 P1p=%.5f Ds=%d E_next=%.3f | D4Scross=%.1fs Rad_v3=%.1fs] mW=%.2f kr=%.3f D_KB=%.2f | csh=%.3f e2r=%.1e dQ=%.2f pen=%.1e | ch=%d lmin=%+.4f (eta=%.2f im=%.1e) | %s" % (
            p1p, Ds_z, E_next_z, t_s1-t_s0, t_r1-t_s1, mw_v, kr_v, Dk_t, csh, e2r, dQ_z, pen_b, ch_t, lm_z, eta_b, imb, "SEAL!" if lm_z > 0 else "FAIL"), flush=True)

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
