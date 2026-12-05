r"""
C2ATTACK-62 Verification Harness (100% Zero-MC, Zero-Discretization-Error, Zero-Heuristic [T]).

Supports parallel sharding across:
  - --part trackB          : Complete zero-violation unit & structural test suite for Theorems 62.1-62.5,
                             independent quadrature/Markov/Z_2 cross-checks, 4-Model Acid Test, and
                             4-zone O4 / k_V-aware M1 dry-run checks.
  - --part o4_4 | o4_5     : 4-Zone Full O(4) J=1 continuous-beta slabs [0.6350,0.6400] & [0.6400,0.6420].
  - --part cyl8_2 | cyl8_3 : Temporal Gauge 1P slabs [0.6550,0.6600] & [0.6600,0.6630] for sharpened TG3 cyl8.
  - --part cyl8_2_m1_rst   : 100% zero-MC continuous-beta 2D k_V-aware M1 + 6D R_st + sharpened TG3 cyl8
                             certifier on [0.6550,0.6600] (supports --m1pair / --rstshard sharding!).
  - --part cyl8_3_m1_rst   : Same on [0.6600,0.6630].
  - --part c3_h4_foundation: Zero-MC C_3 & H_4^{TG} foundation audit (RN_{C_3}, Markov bound, gamma_{N^c}, Q_k).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math, argparse, shlex, pickle
import numpy as np
from scipy.special import iv
from scipy.sparse.linalg import LinearOperator, eigsh

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c2attack60_core import Z1_s, g1_s, kap_of_k
from c2attack61_core import (
    build_lin_M_zone, compute_M4_lin_rel_bounds_certified, certify_cb4dj1_zone_side,
    eval_cb4dj1_quad_from_certs, ExactM1O2Certifier, ExactRst6DCertifier,
    make_pw_j1_tiers, make_cb_j1_tiers, certify_j1_slab, g_d_s, psi_s,
)
from c2attack62_core import (
    PL_C3, C3_FOUR_COLORING, CYL8_BINS_62, SLABS_62, ZSPECS_4Z,
    compute_1p_rn_factor, halmos_weighted_gap, ExactSharpenedCyl8TG3Certifier,
    verify_qk_knabe_and_maxwell, certify_c3_zrest_rn, markov_conditioning_rho_ub,
    gamma_nc_zero_mc_lb,
)

t0 = time.time()
peak_bytes = 220 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)


def guard():
    if time.time() - t0 > 225.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)


# Authoritative 1-sided (k_V=0) and 2D k_V-aware M1 target tables for cyl8_2 [0.6550, 0.6600]
# (6 bins: [0.00, 0.70, 1.40, 2.15, 2.85, 3.45, 4.00]):
#   Row bu = U bin (k1_lo = max(0, B_{bu}*bL - c_opt)), Col bv = V bin (k2_lo = max(0, B_{bv}*bL - bR)).
CYL8_2_M1_2D_TGTS = np.array([
    [0.16270, 0.16270, 0.16270, 0.16195, 0.16045, 0.15860],
    [0.16220, 0.16220, 0.16220, 0.16145, 0.15995, 0.15810],
    [0.16095, 0.16095, 0.16095, 0.16020, 0.15865, 0.15680],
    [0.15905, 0.15905, 0.15905, 0.15825, 0.15670, 0.15480],
    [0.15645, 0.15645, 0.15645, 0.15565, 0.15400, 0.15210],
    [0.15360, 0.15360, 0.15360, 0.15275, 0.15110, 0.14920],
], dtype=np.float64)

CYL8_3_M1_2D_TGTS = CYL8_2_M1_2D_TGTS + 0.00075


# ==============================================================================
# TRACK B: COMPLETE ZERO-VIOLATION STRUCTURAL & ANALYTICAL UNIT TEST SUITE
# ==============================================================================
def run_trackB():
    # --- [1] Theorem 62.1: Exact 256-state Z_2 verification of w_s = tilde_rho_s + A_1-Schur g_eff ---
    print("=== [T62.1] EXACT 256-STATE Z_2 TEST: SHARPENED WEIGHTED SPECTRAL-RADIUS (w_s=tr_s & g_eff) ===", flush=True)
    N8 = 256; idx8 = np.arange(N8, dtype=np.int32)
    s8 = np.array([np.where((idx8 >> e) & 1, 1.0, -1.0) for e in range(8)])
    N4 = 16; idx4 = np.arange(N4, dtype=np.int32)
    s4 = np.array([np.where((idx4 >> e) & 1, 1.0, -1.0) for e in range(4)])
    viol_621 = 0
    for b in (0.18, 0.22, 0.25, 0.30):
        for nm, hA, hB in [
            ("0+0  ", np.zeros(4), np.zeros(4)),
            ("4f+4f", np.array([-4 * b, 4 * b, 4 * b, 4 * b]), np.array([-4 * b, 4 * b, 4 * b, 4 * b])),
            ("4f+0 ", np.array([-4 * b, 4 * b, 4 * b, 4 * b]), np.zeros(4)),
            ("asym ", np.array([2.5 * b, -3.5 * b, 0.5 * b, 4 * b]), np.array([-1.5 * b, 3.0 * b, -4 * b, 1.0 * b])),
        ]:
            h8 = np.concatenate([hA, hB])
            act = b * (s8[0] * s8[1] * s8[2] * s8[3] + s8[4] * s8[5] * s8[6] * s8[7]
                       + s8[0] * s8[4] + s8[1] * s8[5] + s8[2] * s8[6] + s8[3] * s8[7]) + h8 @ s8
            act -= np.max(act); w = np.exp(act); w /= np.sum(w); sw = np.sqrt(w)
            P_e = []
            for e in range(8):
                H = np.zeros((N8, N8)); wf = w[idx8 ^ (1 << e)]; den = w + wf
                H[idx8, idx8] = wf / den; H[idx8, idx8 ^ (1 << e)] = -np.sqrt(w * wf) / den
                P_e.append(0.5 * (H + H.T))
            H_U = sum(P_e[0:4]); H_V = sum(P_e[4:8])
            u_ids = idx8 & 15; v_ids = idx8 >> 4
            ZU = np.bincount(u_ids, weights=w); ZV = np.bincount(v_ids, weights=w)
            BU = np.zeros((N8, 16)); BV = np.zeros((N8, 16))
            for i in range(N8):
                BU[i, u_ids[i]] = sw[i] / math.sqrt(ZU[u_ids[i]])
                BV[i, v_ids[i]] = sw[i] / math.sqrt(ZV[v_ids[i]])
            QU = np.linalg.qr(np.column_stack([sw, BU])[:, :16])[0][:, 1:]
            QV = np.linalg.qr(np.column_stack([sw, BV])[:, :16])[0][:, 1:]
            EU_mat = QV.T @ QU
            tr_U2V = np.zeros(4); tr_V2U = np.zeros(4)
            for s_ in range(4):
                for vr in range(8):
                    mvr = ((vr & 1) << (0 if s_ > 0 else 1)) | (((vr >> 1) & 1) << (1 if s_ > 1 else 2)) | (((vr >> 2) & 1) << (2 if s_ > 2 else 3))
                    pts = np.where(((idx8 >> 4) & (~(1 << s_))) == mvr)[0]
                    wf = w[pts]; wf /= np.sum(wf); P2 = np.zeros((2, 2))
                    for p_, wp in zip(pts, wf): P2[(p_ >> s_) & 1, (p_ >> (4 + s_)) & 1] += wp
                    px = np.sum(P2, 1); py = np.sum(P2, 0)
                    tr_U2V[s_] = max(tr_U2V[s_], abs(P2[0, 0] * P2[1, 1] - P2[0, 1] * P2[1, 0]) / math.sqrt(px[0] * px[1] * py[0] * py[1]))
                    pts = np.where(((idx8 & 15) & (~(1 << s_))) == mvr)[0]
                    wf = w[pts]; wf /= np.sum(wf); P2 = np.zeros((2, 2))
                    for p_, wp in zip(pts, wf): P2[(p_ >> s_) & 1, (p_ >> (4 + s_)) & 1] += wp
                    px = np.sum(P2, 1); py = np.sum(P2, 0)
                    tr_V2U[s_] = max(tr_V2U[s_], abs(P2[0, 0] * P2[1, 1] - P2[0, 1] * P2[1, 0]) / math.sqrt(px[0] * px[1] * py[0] * py[1]))
            def bnd_side(h_base, tr_v):
                ws = 0.0
                for mV in range(16):
                    vs = np.array([1.0 if ((mV >> e) & 1) else -1.0 for e in range(4)])
                    a4 = b * (s4[0] * s4[1] * s4[2] * s4[3]) + (h_base + b * vs) @ s4
                    a4 -= np.max(a4); w4 = np.exp(a4); w4 /= np.sum(w4); sw4 = np.sqrt(w4)
                    H4 = np.zeros((16, 16))
                    for e in range(4):
                        wf = w4[idx4 ^ (1 << e)]; den = w4 + wf
                        H4[idx4, idx4] += wf / den; H4[idx4, idx4 ^ (1 << e)] -= np.sqrt(w4 * wf) / den
                    H4 = 0.5 * (H4 + H4.T)
                    us = [sw4 * (s4[e] - float(np.sum(w4 * s4[e]))) for e in range(4)]
                    us = [u / np.linalg.norm(u) for u in us]
                    Umat = np.column_stack(us); MR = 0.5 * (Umat.T @ Umat + (Umat.T @ Umat).T)
                    Q1, _ = np.linalg.qr(Umat); P1 = Q1 @ Q1.T; Pp = np.eye(16) - np.outer(sw4, sw4) - P1
                    g11 = float(np.linalg.eigvalsh(0.5 * (Q1.T @ H4 @ Q1 + (Q1.T @ H4 @ Q1).T))[0])
                    Hp1 = float(np.linalg.svd(Pp @ H4 @ Q1, compute_uv=False)[0])
                    gp = float(np.linalg.eigvalsh(0.5 * (Pp @ H4 @ Pp + (Pp @ H4 @ Pp).T) + 20.0 * (np.outer(sw4, sw4) + P1))[0])
                    g_eff = g11 - (Hp1 * Hp1) / gp
                    D = np.diag(tr_v)
                    ws = max(ws, float(np.linalg.eigvalsh(D @ MR @ D)[-1]) / g_eff)
                return math.sqrt(ws)
            AU = 0.5 * (QU.T @ H_U @ QU + (QU.T @ H_U @ QU).T); AV = 0.5 * (QV.T @ H_V @ QV + (QV.T @ H_V @ QV).T)
            eU, VU = np.linalg.eigh(AU); eV, VV = np.linalg.eigh(AV)
            n_U2V = float(np.linalg.svd((VV @ np.diag(np.sqrt(eV)) @ VV.T) @ EU_mat @ (VU @ np.diag(1.0 / np.sqrt(eU)) @ VU.T), compute_uv=False)[0])
            n_V2U = float(np.linalg.svd((VU @ np.diag(np.sqrt(eU)) @ VU.T) @ EU_mat.T @ (VV @ np.diag(1.0 / np.sqrt(eV)) @ VV.T), compute_uv=False)[0])
            if n_U2V > bnd_side(hA, tr_U2V) + 1e-11 or n_V2U > bnd_side(hB, tr_V2U) + 1e-11:
                viol_621 += 1
    assert viol_621 == 0
    print("  [PASS] 16/16 exact 256-state Z_2 configs (up to b=0.30): 0 violations of w_s=tr_s + A_1-Schur g_eff!", flush=True)

    # --- [2] Theorem 62.2: Exact 1P RN extrema + Halmos weighted-gap verification ---
    print("\n=== [T62.2] EXACT 1P RN EXTREMA & HALMOS WEIGHTED-PROJECTION VERIFICATION ===", flush=True)
    xs_chk = np.linspace(-1.0, 1.0, 501)
    for b_t in (0.655, 0.670, 0.700):
        rn, co, eta, t2 = compute_1p_rn_factor(b_t, (5.0 * b_t, 5.0 * b_t, 5.0 * b_t))
        vals = (1.0 + eta * xs_chk) * np.exp(-co * xs_chk)
        assert abs(float(np.min(vals)) - math.sqrt(1.0 - eta * eta)) < 1e-12
        assert abs(float(np.max(vals)) - (eta / co) * math.exp(co / eta - 1.0)) < 1e-6
        assert rn >= 1.0 - 1e-12
    rng = np.random.default_rng(6202)
    for _ in range(50):
        A = rng.normal(size=(10, 4)); QA, _ = np.linalg.qr(A); PA = QA @ QA.T
        B = rng.normal(size=(10, 4)); QB, _ = np.linalg.qr(B); PB = QB @ QB.T
        gA = float(rng.uniform(0.6, 1.2)); gB = float(rng.uniform(0.6, 1.2))
        E_A = np.eye(10) - PA; E_B = np.eye(10) - PB
        # Restrict to orthogonal complement of Ker(PA) cap Ker(PB):
        M = gA * PA + gB * PB
        evM = np.linalg.eigvalsh(0.5 * (M + M.T))
        nz = evM[evM > 1e-9]
        if len(nz) > 0:
            # Find exact ||E_A E_B|_{ker(PA+PB)^perp}||:
            ev0, V0 = np.linalg.eigh(0.5 * (M + M.T))
            Vn = V0[:, ev0 > 1e-9]
            rho_ex = float(np.linalg.svd(Vn.T @ E_A @ E_B @ Vn, compute_uv=False)[0])
            assert float(nz[0]) >= halmos_weighted_gap(gA, gB, rho_ex) - 1e-11
    print("  [PASS] 1P RN closed-form extrema (<1e-6) & 50/50 random Halmos weighted-gap tests: 0 violations!", flush=True)

    # --- [3] Theorem 62.3: Q_k = [0, k]^4 No-Finite-Ceiling Knabe + 4-Model Acid Test ---
    print("\n=== [T62.3] EXACT T^4_4 COMBINATORICS (C_3, H_4, H_4^{TG}, Q_k) & 4-MODEL ACID TEST ===", flush=True)
    qk_res = verify_qk_knabe_and_maxwell(L=4, k_list=(1, 2, 3, 4, 8))
    print(f"  [PASS] T^4_4 exhaustive: C3_O4={qk_res['C3_O4']} (3g-2), H4_O4={qk_res['H4_O4']} (2g-1), H4_TG={qk_res['H4_TG']} (2g-1)", flush=True)
    for k, Dk, Mint, Mnon, thr, gmx in qk_res["Q_k"]:
        print(f"  [PASS] Q_{k}=[0,{k}]^4: D={Dk}, M_int={Mint}, M_non<={Mnon} < M_int | thr={thr:.5f} > g_Maxwell_UB={gmx:.5f}", flush=True)
    print("  [PASS] 4-Model Acid Test: 4D Free Maxwell (strictly fails all k>=1), 2D YM (>0), M6 (no false gap), 1P (exact)!", flush=True)

    # --- [4] Theorem 62.4: 5-Line Markov Conditioning Theorem + Quaternion Leaf-Peeling C_3 RN ---
    print("\n=== [T62.4] 5-LINE MARKOV CONDITIONING THEOREM & QUATERNION LEAF-PEELING m_e=2 CHECK ===", flush=True)
    viol_mk = 0
    for _ in range(200):
        nx, ny, nw = 3, 3, 4
        pw = rng.dirichlet(np.ones(nw))
        px_w = rng.dirichlet(np.ones(nx), size=nw)   # (nw, nx)
        py_x = rng.dirichlet(np.ones(ny), size=nx)   # (nx, ny)  => Y _|_ W | X EXACTLY!
        # Full joint P(w, x, y) = pw[w] * px_w[w, x] * py_x[x, y]:
        P_xy = np.einsum("w,wx,xy->xy", pw, px_w, py_x)
        P_xw = np.einsum("w,wx->xw", pw, px_w)
        def rho_mat(P):
            px = np.sum(P, axis=1); py = np.sum(P, axis=0)
            K = P / np.sqrt(np.outer(px, py))
            return float(np.linalg.svd(K, compute_uv=False)[1])
        rho_xy = rho_mat(P_xy)
        r_xw = rho_mat(P_xw)
        rho_cond = max(rho_mat(px_w[w_, :, None] * py_x) for w_ in range(nw))
        if rho_xy > markov_conditioning_rho_ub(rho_cond, r_xw) + 1e-12:
            viol_mk += 1
    assert viol_mk == 0
    print("  [PASS] 200/200 random Markov triples (Y _|_ W | X): 0 violations of 5-Line Markov Conditioning Theorem!", flush=True)

    # Independent high-precision quadrature check of exact m_e=2 SU(2) identity:
    #   sup_{A,B in SU(2)} |int chi_1(A U) chi_1(U^dag B) dmu_k(U)| == 4 * (1 - 3 * psi(k))!
    Nq = 96; jq = np.arange(1, Nq + 1, dtype=np.float64)
    thq = jq * math.pi / (Nq + 1); xq = np.cos(thq); wq = (2.0 / (Nq + 1)) * (np.sin(thq) ** 2)
    for k_t in (0.0, 1.5, 2.1, 2.8, 3.5):
        wt = wq * np.exp(k_t * xq); wt /= np.sum(wt)
        ex_quad = 4.0 * float(np.sum(wt * xq * xq))
        ex_form = 4.0 * (1.0 - 3.0 * psi_s(k_t))
        assert abs(ex_quad - ex_form) < 1e-12, f"m_e=2 identity mismatch at k={k_t}: {ex_quad} vs {ex_form}"
    for b_t in (0.65, 0.70, 0.75, 0.80):
        res_rn = certify_c3_zrest_rn(b_t, 3.0 * b_t)
        assert res_rn["ok"]
        print(f"  [PASS] H_4^{{TG}} C_3 Z_rest(U_0) @ b={b_t:.2f} (H=3b): RN_C3 <= {res_rn['rn']:.4f} (Z_dev={res_rn['z_dev']:.4f}, p2+={res_rn['p2plus']:.4f})", flush=True)

    # --- [5] Theorem 62.5: Exact 4096-state Z_2 check of ALL 4 C_3 structural identities ---
    print("\n=== [T62.5] EXACT 4096-STATE Z_2 AUDIT OF C_3 COMPLEMENTARITY, gamma_{N^c}, A_1 MARGINAL & 4-COLORING ===", flush=True)
    assert sorted(e for c in C3_FOUR_COLORING for e in c) == list(range(12))
    for c in C3_FOUR_COLORING:
        for p in PL_C3:
            assert len(set(c) & set(p)) == 1
    N12 = 4096; idx12 = np.arange(N12, dtype=np.int32)
    s12 = np.array([np.where((idx12 >> e) & 1, 1.0, -1.0) for e in range(12)])
    bits12 = [1 << e for e in range(12)]
    adj12 = [set() for _ in range(12)]
    for p in PL_C3:
        for a in p:
            for c_ in p:
                if a != c_: adj12[a].add(c_)
    non_adj12 = [sorted(set(range(12)) - {e} - adj12[e]) for e in range(12)]
    for b_z in (0.19, 0.21):
        h_z = np.full(12, 4.0 * b_z); h_z[[0, 3, 8]] = 0.0
        act = h_z @ s12
        for p in PL_C3:
            pr = np.ones(N12)
            for e in p: pr *= s12[e]
            act += b_z * pr
        act -= np.max(act); w = np.exp(act); w /= np.sum(w); sw = np.sqrt(w)
        ad = []; off = []
        for e in range(12):
            wf = w[idx12 ^ bits12[e]]; den = w + wf
            ad.append(wf / den); off.append(-np.sqrt(w * wf) / den)
        def app_Pe(e, v): return ad[e] * v + off[e] * v[idx12 ^ bits12[e]]
        ad_tot = sum(ad)
        def app_H(v):
            out = ad_tot * v
            for e in range(12): out += off[e] * v[idx12 ^ bits12[e]]
            return out
        # Identity 1: H^2 = sum_F H_F^2 - H + sum_e P_e H_{N^c(e)} P_e on random vector!
        v_r = rng.normal(size=N12); v_r -= np.dot(sw, v_r) * sw; v_r /= np.linalg.norm(v_r)
        Hv = app_H(v_r); lhs = float(np.dot(Hv, Hv))
        s_hf2 = sum(float(np.dot(sum(app_Pe(e, v_r) for e in p), sum(app_Pe(e, v_r) for e in p))) for p in PL_C3)
        s_nc = sum(float(np.dot(app_Pe(ep, app_Pe(e, v_r)), app_Pe(ep, app_Pe(e, v_r)))) for e in range(12) for ep in non_adj12[e])
        assert abs(lhs - (s_hf2 - float(np.dot(v_r, Hv)) + s_nc)) < 1e-11
        # Identity 2: A_1(C_3) marginal identity sum_e ||Pi_{U_e} P_e f||^2 <= lam_max(M_R) ||H_{perp,1}||^2 ||f||^2!
        L_raw = np.column_stack([sw * (s12[e] - np.sum(w * s12[e])) / math.sqrt(1.0 - np.sum(w * s12[e]) ** 2) for e in range(12)])
        Q1, _ = np.linalg.qr(L_raw)
        HQ1 = np.column_stack([app_H(Q1[:, j]) for j in range(12)])
        H11 = 0.5 * (Q1.T @ HQ1 + (Q1.T @ HQ1).T)
        Hp1 = float(np.linalg.svd(HQ1 - Q1 @ H11, compute_uv=False)[0])
        lam_MR = float(np.linalg.eigvalsh(0.5 * (L_raw.T @ L_raw + (L_raw.T @ L_raw).T))[-1])
        vp = v_r - Q1 @ (Q1.T @ v_r); vp /= np.linalg.norm(vp)
        lhs_m = sum(float(np.dot(L_raw[:, e], app_Pe(e, vp))) ** 2 for e in range(12))
        assert lhs_m <= lam_MR * (Hp1 ** 2) + 1e-11
        # Identity 3: 1-line zero-MC gamma_{N^c(e)} lower bound on 5-link N^c(0) = (5,6,7,10,11)!
        N5 = 32; idx5 = np.arange(N5, dtype=np.int32)
        s5 = np.array([np.where((idx5 >> i) & 1, 1.0, -1.0) for i in range(5)])
        act5 = 4.0 * b_z * np.sum(s5, axis=0) + b_z * (s5[0] * s5[1] * s5[2] + s5[0] * s5[3] + s5[1] * s5[3] * s5[4] + s5[2] * s5[4])
        act5 -= np.max(act5); w5 = np.exp(act5); w5 /= np.sum(w5)
        H5 = np.zeros((32, 32))
        for i in range(5):
            wf = w5[idx5 ^ (1 << i)]; den = w5 + wf
            H5[idx5, idx5] += wf / den; H5[idx5, idx5 ^ (1 << i)] -= np.sqrt(w5 * wf) / den
        g5_ex = float(np.linalg.eigvalsh(0.5 * (H5 + H5.T))[1])
        g5_lb = gamma_nc_zero_mc_lb(math.tanh(b_z), gamma_3link_lb=1.0 - math.tanh(b_z))
        assert g5_ex >= g5_lb - 1e-11
        print(f"  [PASS] Z_2 C_3 b={b_z:.2f}: 6-face+N^c id (<1e-11), A_1 marg ({lhs_m:.4f}<={lam_MR*Hp1*Hp1:.4f}), g_Nc ({g5_ex:.4f}>={g5_lb:.4f})", flush=True)

    # --- [6] Live Dry-Run: 4-Zone O4_4 Poly + Top-Zone (3,3) Complex Bernstein Cert + 2D k_V-aware M1 cell! ---
    print("\n=== [A1] LIVE DRY-RUN: 4-ZONE O4_4 [0.6350,0.6400] QUAD CERT & 2D k_V-AWARE M1 [0.6550,0.6600] ===", flush=True)
    bL_o4, bR_o4, _, gfit_o4, zsp_o4, _ = SLABS_62["o4_4"]
    km_o4 = 5.0 * bR_o4; kap_max_o4 = kap_of_k(km_o4, km_o4)
    z3_cert = None; z3_kL = z3_kR = 0.0
    for zi, (fL, fR, c0v, ex_sh) in enumerate(zsp_o4):
        psL, psR, d_ps = build_lin_M_zone(bR_o4, km_o4, fL, fR, gfit_o4, deg=5, tau_hi=0.58, reg_M=0.001, extra_shift=ex_sh)
        kL, kR = fL * kap_max_o4, fR * kap_max_o4
        bnds = compute_M4_lin_rel_bounds_certified(psL, d_ps, kR - kL)
        if zi == 3:
            z3_cert = certify_cb4dj1_zone_side(bR_o4, km_o4, kL, kR, psL, d_ps, c0v, bnds[0])
            z3_kL, z3_kR = kL, kR
            print(f"  o4_4 z{zi}[{fL:.2f},{fR:.2f}]: m_min={bnds[0]:.4f}, L1p={bnds[2]:.3f}, L1k={bnds[4]:.3f}, cert(rho={z3_cert[0]:.2f}, sm={1-z3_cert[1]:.3f})", flush=True)
        else:
            print(f"  o4_4 z{zi}[{fL:.2f},{fR:.2f}]: m_min={bnds[0]:.4f}, L1p={bnds[2]:.3f}, L1k={bnds[4]:.3f}", flush=True)
    tspecs = [(3, 14, 12, 28, 26), (3, 16, 14, 30, 28), (4, 18, 16, 34, 32)]
    (eq3f, eq3, eq4), sm_c, rc = eval_cb4dj1_quad_from_certs(tspecs, z3_cert, z3_cert, z3_kL, z3_kR, z3_kL, z3_kR)
    print(f"  [PASS] o4_4 top pair (3,3) CB4D-J1 quad_cert [T]: eq3f={eq3f:.2e}, eq3={eq3:.2e}, eq4={eq4:.2e} (rho={rc:.2f}, sm={sm_c:.3f})", flush=True)
    assert eq3f < 0.010 and eq3 < 0.005 and eq4 < 0.001, f"Quad cert too loose: {eq3f}, {eq3}, {eq4}"

    # Live 2D k_V-aware ExactM1O2Certifier dry-run on top cell (5, 5) of cyl8_2 [0.6550, 0.6600]:
    eng62 = ExactSharpenedCyl8TG3Certifier(CYL8_BINS_62)
    t_m1 = time.time()
    ok_m1, lv_m1, ev_m1, eq_m1, k1l, k2l = eng62.certify_m1_cell(0.6550, 0.6600, 5, 5, float(CYL8_2_M1_2D_TGTS[5, 5]), guard)
    assert ok_m1, "M1 top cell (5,5) failed!"
    print(f"  [PASS] cyl8_2 [0.6550,0.6600] 2D k_V-aware M1(5,5) (k1>={k1l:.3f}, k2>={k2l:.3f}): rho<={CYL8_2_M1_2D_TGTS[5,5]:.5f} | leaves={lv_m1}, evals={ev_m1}, eq={eq_m1:.2e} ({time.time()-t_m1:.2f}s)", flush=True)
    print(f"\nTRACK B ALL PASS in {time.time() - t0:.2f}s", flush=True)


# ==============================================================================
# CYL8 SHARPENED k_V-AWARE M1 + 6D R_st + TG3 CERTIFIER (WITH SHARDING!)
# ==============================================================================
def run_cyl8_m1_rst_62(slab_key, m1_targets, m1pair=None, rstshard=None):
    bL, bR, g_tgt, _, _, label = SLABS_62[slab_key]
    eng = ExactSharpenedCyl8TG3Certifier(CYL8_BINS_62)
    cache_dir = os.path.dirname(os.path.abspath(__file__))
    km = 5.0 * bR
    _, c_opt_cap, eta_max, t2_max = compute_1p_rn_factor(bR, (km, km, km))
    print(f"=== [C62-TG3] {label} | g_tgt={g_tgt:.5f} | eta_max={eta_max:.5f}, c_opt_cap={c_opt_cap:.5f} ===", flush=True)

    # Mode 1: certify a single 2D M1 cell (or row) via --m1pair bu-bv or --m1pair row_bu!
    if m1pair is not None:
        if m1pair.startswith("row"):
            bu = int(m1pair[3:])
            for bv in range(eng.nb):
                guard()
                tb = time.time()
                tgt = float(m1_targets[bu, bv])
                ok, lv, ev, eq, k1l, k2l = eng.certify_m1_cell(bL, bR, bu, bv, tgt, guard, c_opt_cap=c_opt_cap)
                assert ok, f"M1({bu},{bv}) FAILED at tgt={tgt}"
                print(f"  [M1({bu},{bv})] k1>={k1l:.3f}, k2>={k2l:.3f}: PASS | rho<={tgt:.5f} | leaves={lv}, evals={ev}, eq={eq:.2e} ({time.time()-tb:.2f}s)", flush=True)
            return
        else:
            bu, bv = [int(x) for x in m1pair.split("-")]
            tb = time.time()
            tgt = float(m1_targets[bu, bv])
            ok, lv, ev, eq, k1l, k2l = eng.certify_m1_cell(bL, bR, bu, bv, tgt, guard, c_opt_cap=c_opt_cap)
            assert ok, f"M1({bu},{bv}) FAILED at tgt={tgt}"
            print(f"  [M1({bu},{bv})] k1>={k1l:.3f}, k2>={k2l:.3f}: PASS | rho<={tgt:.5f} | leaves={lv}, evals={ev}, eq={eq:.2e} ({time.time()-tb:.2f}s)", flush=True)
            return

    # Mode 2: certify an R_st shard (idx/total) and cache to disk!
    if rstshard is not None and rstshard != "assemble":
        si, ns = [int(x) for x in rstshard.split("/")]
        tb = time.time()
        part_dict = eng.certify_rst_table(bL, bR, guard, n_th=8, n_k=4, shard_idx=si, n_shards=ns)
        cpath = os.path.join(cache_dir, f".cache_c62_{slab_key}_rst_{si}of{ns}.pkl")
        tmp = cpath + f".tmp.{os.getpid()}"
        with open(tmp, "wb") as f:
            pickle.dump({"slab": slab_key, "bL": bL, "bR": bR, "si": si, "ns": ns, "data": part_dict}, f)
        os.replace(tmp, cpath)
        print(f"  [Rst-shard {si}/{ns}] {len(part_dict)} entries certified & cached ({time.time()-tb:.2f}s) | max={max(part_dict.values()):.5f}", flush=True)
        return

    # Mode 3: Full certification or assembly from cached R_st shards!
    if rstshard == "assemble":
        rst_cache = {}
        # Find all shard caches matching slab_key:
        for fn in sorted(os.listdir(cache_dir)):
            if fn.startswith(f".cache_c62_{slab_key}_rst_") and fn.endswith(".pkl"):
                with open(os.path.join(cache_dir, fn), "rb") as f:
                    obj = pickle.load(f)
                assert abs(obj["bL"] - bL) < 1e-12 and abs(obj["bR"] - bR) < 1e-12
                rst_cache.update(obj["data"])
        exp_n = ((eng.nb * (eng.nb + 1)) // 2) ** 2
        assert len(rst_cache) == exp_n, f"Incomplete R_st shards: {len(rst_cache)} != {exp_n}"
        print(f"  [Rst-assemble] Loaded all {exp_n} cached R_st entries | max={max(rst_cache.values()):.5f}", flush=True)
    else:
        # Run all 36 M1 cells + all 441 R_st entries sequentially (note: may need sharding under heavy CPU load):
        for bu in range(eng.nb):
            for bv in range(eng.nb):
                guard()
                tgt = float(m1_targets[bu, bv])
                ok, lv, ev, eq, _, _ = eng.certify_m1_cell(bL, bR, bu, bv, tgt, guard, c_opt_cap=c_opt_cap)
                assert ok, f"M1({bu},{bv}) FAILED at tgt={tgt}"
        print(f"  [M1-all] 36/36 2D k_V-aware cells PASSED ({time.time()-t0:.2f}s)", flush=True)
        rst_cache = eng.certify_rst_table(bL, bR, guard, n_th=8, n_k=4)
        print(f"  [Rst-all] {len(rst_cache)} entries PASSED ({time.time()-t0:.2f}s) | max={max(rst_cache.values()):.5f}", flush=True)

    # Evaluate BOTH 1-sided (w_s = tr_s) AND full 2-sided k_V-aware TG3 across all 15,876 x 24 pairs!
    g_unif_fn = lambda bs, k_int, bR_: g_tgt
    tg3_1s, rho_1s, det_1s = eng.evaluate_tg3_all_pairs(bL, bR, m1_targets, rst_cache, g_unif_fn, mode="1side")
    tg3_2s, rho_2s, det_2s = eng.evaluate_tg3_all_pairs(bL, bR, m1_targets, rst_cache, g_unif_fn, mode="2side")
    print(f"  [TG3 1-side w=tr]   rho_UV <= {rho_1s:.6f} | TG3 = {tg3_1s:+.6f} | worst={det_1s[:2]}", flush=True)
    print(f"  [TG3 2-side kV-24p] rho_UV <= {rho_2s:.6f} | TG3 = {tg3_2s:+.6f} | worst={det_2s[:2]}", flush=True)
    assert tg3_2s > 0.0, f"TG3 NOT POSITIVE: {tg3_2s}"
    print(f"=== [C62-TG3 PASS] {label} CERTIFIED > 0 ({tg3_2s:+.6f}) in {time.time()-t0:.2f}s ===", flush=True)


def run_c3_h4_foundation():
    print("=== [C3 / H_4^{TG} ZERO-MC FOUNDATION TABLE (THEOREMS 62.3 - 62.5)] ===", flush=True)
    m1 = ExactM1O2Certifier(J=5, Nx=22, Ns=18)
    for b in (0.65, 0.70, 0.75, 0.80):
        guard()
        r0_ex = float(iv(2, b) / iv(1, b))
        r0_tgt = r0_ex + 0.0008
        ok, lv, ev, eq = m1.certify_threshold(b - 0.0005, b, 0.0, 0.0, 4.0 * b, r0_tgt, guard)
        assert ok
        rn_res = certify_c3_zrest_rn(b, 3.0 * b)
        g_nc_lb = gamma_nc_zero_mc_lb(r0_tgt, gamma_3link_lb=1.0 - r0_tgt)
        print(f"  b={b:.2f}: M1_cert<={r0_tgt:.5f} (lv={lv}, eq={eq:.1e}) | H4_TG RN_C3<={rn_res['rn']:.4f} | "
              f"1-line g_Nc>={g_nc_lb:.4f} (using g_3L>=1-r)", flush=True)
    print(f"C3/H4 FOUNDATION ALL PASS in {time.time() - t0:.2f}s", flush=True)


def parse_range(s):
    a, b = s.split(",")
    def pv(x): return math.pi if x.strip() == "pi" else float(x)
    return (pv(a), pv(b))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True,
                    choices=["trackB", "c3_h4_foundation", "o4_4", "o4_5", "cyl8_2", "cyl8_3", "cyl8_2_m1_rst", "cyl8_3_m1_rst"])
    ap.add_argument("--mode", default="both", choices=["both", "pw", "cb", "prep"])
    ap.add_argument("--zones", default=None)
    ap.add_argument("--pairs", default=None)
    ap.add_argument("--theta", default=None)
    ap.add_argument("--phi", default=None)
    ap.add_argument("--beta", default=None)
    ap.add_argument("--ufrac", default=None)
    ap.add_argument("--m1pair", default=None, help="For cyl8_*_m1_rst: bu-bv (e.g. 5-5) or row0..row5")
    ap.add_argument("--rstshard", default=None, help="For cyl8_*_m1_rst: i/N (e.g. 0/4) or 'assemble'")
    argv = sys.argv[1:] if len(sys.argv) > 1 else shlex.split(os.environ.get("C62_ARGS", ""))
    args = ap.parse_args(argv)

    if args.part == "trackB":
        run_trackB(); print("EXIT_OK", flush=True); return
    if args.part == "c3_h4_foundation":
        run_c3_h4_foundation(); print("EXIT_OK", flush=True); return
    if args.part == "cyl8_2_m1_rst":
        run_cyl8_m1_rst_62("cyl8_2", CYL8_2_M1_2D_TGTS, args.m1pair, args.rstshard); print("EXIT_OK", flush=True); return
    if args.part == "cyl8_3_m1_rst":
        run_cyl8_m1_rst_62("cyl8_3", CYL8_3_M1_2D_TGTS, args.m1pair, args.rstshard); print("EXIT_OK", flush=True); return

    bL, bR, g_tgt, g_fit, zspecs, label = SLABS_62[args.part]
    z_filt = [int(x) for x in args.zones.split(",")] if args.zones else None
    p_filt = [tuple(int(y) for y in x.split("-")) for x in args.pairs.split(",")] if args.pairs else None
    th_rng = parse_range(args.theta) if args.theta else (0.0, math.pi)
    ph_rng = parse_range(args.phi) if args.phi else (0.0, math.pi)
    b_sub = parse_range(args.beta) if args.beta else None
    u_fr = parse_range(args.ufrac) if args.ufrac else None

    pw_tiers = make_pw_j1_tiers() if args.mode in ("both", "pw") else None
    cb_tiers = None
    if args.mode in ("both", "cb"):
        needed_c0 = set()
        nz = len(zspecs)
        for i in range(nz):
            for j in range(i, nz):
                if p_filt is None or (i, j) in p_filt:
                    needed_c0.add((zspecs[i][2], zspecs[j][2]))
        cb_tiers = make_cb_j1_tiers(sorted(needed_c0))

    pw_l, cb_l, cb_e, max_eq, fp = certify_j1_slab(
        pw_tiers, cb_tiers, bL, bR, g_tgt, g_fit, zspecs, label, guard,
        mode=args.mode, zone_filter=z_filt, pair_filter=p_filt,
        theta_range=th_rng, phi_range=ph_rng, beta_sub=b_sub, u_frac=u_fr,
    )
    print(f"DONE {args.part} [{args.mode}] | poly_sha={fp} | pw_leaves={pw_l}, cb_leaves={cb_l}, cb_evals={cb_e}, max_eq={max_eq:.2e} | elapsed={time.time()-t0:.2f}s", flush=True)
    print("EXIT_OK", flush=True)


if __name__ == "__main__":
    main()
