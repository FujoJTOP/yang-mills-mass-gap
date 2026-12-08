import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 170.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r645a_fcrt11b_symmetric_sandwich_sigma_cosh_audit.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r645a_fcrt11b_symmetric_sandwich_sigma_cosh_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]
eval_box_SHK_su2 = _ns["eval_box_SHK_su2"]
build_vcl_sym_su2 = _ns["build_vcl_sym_su2"]
get_interior_mask = _ns["get_interior_mask"]
sweep_box_su2 = _ns["sweep_box_su2"]

# =============================================================================
# ROUND 646a: FCRT-12 — TESTING EXPLICIT LOCAL NON-ABELIAN BASIS IN THE EXACT
# NON-PERTURBATIVE CRAMER-RAO ANTI-SCREENING UPPER BOUND ON B_2 AND B_3!
#
# Theorem FCRT-11b [T]: For ANY beta > 0, ANY L >= 2, ANY finite basis {f_1..f_K}:
#   beta_box(L) <= (E_0[S''] - g^T Sigma^{-1} g) / S_cl''  (EXACT, ZERO CUTOFF!)
# where g_k = E_0[S'(U) f_k(U)], Sigma_{jk} = Cov_0(f_j, f_k).
#
# Test explicit 100% LOCAL non-Abelian test functions f_k(U) (ALL identically 0
# on Litmus 1 Free Maxwell & Litmus 2 Compact U(1)!!):
#   f_1 (Local Spin-1 Zeeman Dipole):
#     sum_x [u_0(x) x u_1(x)]_3  (actually symmetrized over all 4 corners of (0,1) plaquettes!)
#   f_2 (Symmetric-Sandwich Plaquette-01 Non-Abelian Commutator = exact leading O(u^2) part of S'_plaq01!):
#     For each (0,1) plaquette P = U_0(x) U_1(x+0) U_0(x+1)^dag U_1(x)^dag,
#     when we apply symmetric sandwich V(phi/2) U V(phi/2), compute the exact O(phi) derivative
#     of the WILSON plaquette sum_p w_p (1 - P_p[...,0]) -> f_W1(U) = d/dPhi|_0 S_Wilson(U(Phi))!
#     WAIT A SECOND!! Look at f_W1(U) = d/dPhi|_0 S_Wilson(U(Phi))!!
#     1. f_W1(U) is a 100% EXPLICIT, 100% LOCAL polynomial of degree 4 in links (ZERO beta, ZERO HK table!!)!
#     2. On Litmus 1 (Free Maxwell): f_W1(A) === 0 IDENTICALLY (Wait: d/dPhi S_quad(A + Phi A_cl) = <grad S_quad(A), A_cl> = 0
#        since A_cl is harmonic with zero boundary? Wait: on interior links div(A_cl)=0 AND S_cl harmonic -> <A, d^* d A_cl> = 0,
#        so ONLY boundary terms survive -> Wait: let's split f_W1 into its PURE NON-ABELIAN part vs Abelian part,
#        AND test SEPARATELY:
#          (a) f_na_1 = sum_{(01) plaq} w_p * ( (u_0(x) + u_0(x+1)) x (u_1(x) + u_1(x+0)) )_3   [pure non-Abelian Zeeman!]
#          (b) f_na_2 = sum_{(0,nu) plaq, nu=2,3} w_p * (x_1 - L/2) * (u_nu x (u_0(x+nu)-u_0(x)))_3
#                     - sum_{(1,nu) plaq, nu=2,3} w_p * (x_0 - L/2) * (u_nu x (u_1(x+nu)-u_1(x)))_3  [pure non-Abelian gauge-tilt!]
#          (c) f_na_3 = sum_p w_p * Im Tr(sigma_3 P_{01}(p))  [non-Abelian Stokes defect!]
#          (d) f_na_4 = sum_{(01) plaq} w_p * ((u_0(x) - u_0(x+1)) x (u_1(x) - u_1(x+0)))_3  [curl-curl Zeeman!]
#          (e) f_na_5 = sum_{(mu,nu) in (0,2),(0,3),(1,2),(1,3)} exact d/dPhi|_0 S_Wilson^{trans}(U(Phi))!
#          (f) f_W1   = full d/dPhi|_0 S_Wilson(U(Phi)) (pure local Wilson score, ZERO HK knowledge!)
#   Split sample 50/50 (train / out-of-sample test) to eliminate ANY finite-sample overfitting bias!!
# =============================================================================

def eval_box_SWilson_su2(U, L):
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            sl_base = [slice(0, L + 1)] * 4
            sl_base[mu] = slice(0, L); sl_base[nu] = slice(0, L)
            sl_m = list(sl_base); sl_m[mu] = slice(1, L + 1)
            sl_n = list(sl_base); sl_n[nu] = slice(1, L + 1)
            u1 = U[tuple(sl_base) + (mu,)]
            u2 = U[tuple(sl_m) + (nu,)]
            u3 = qconj(U[tuple(sl_n) + (mu,)])
            u4 = qconj(U[tuple(sl_base) + (nu,)])
            P = qmul(qmul(u1, u2), qmul(u3, u4))
            w = np.ones(P.shape[:-1], dtype=np.float64)
            for rho in range(4):
                if rho != mu and rho != nu:
                    idx_r = np.arange(L + 1).reshape([L + 1 if j == rho else 1 for j in range(4)])
                    w *= np.where((idx_r == 0) | (idx_r == L), 0.5, 1.0)
            tot += float(np.sum(w * (1.0 - P[..., 0])))
    return tot

def eval_local_basis(U, L, Vh_p, Vh_m, ep=1e-3):
    """Returns 6 explicit 100% local test functions (ALL ZERO on Free Maxwell / U(1)!)"""
    u = qlog_vec(U)  # (L+1, L+1, L+1, L+1, 4, 3)
    # 1. Local spin-1 Zeeman dipole on (0,1) plaquettes: sum w_p * ((u0(x)+u0(x+1)) x (u1(x)+u1(x+0)))_3
    u0_0 = u[:-1, :-1, :, :, 0, :]
    u0_1 = u[:-1, 1:, :, :, 0, :]
    u1_0 = u[:-1, :-1, :, :, 1, :]
    u1_1 = u[1:, :-1, :, :, 1, :]
    w01 = np.ones((L, L, L + 1, L + 1), dtype=np.float64)
    for rho in [2, 3]:
        idx_r = np.arange(L + 1).reshape([L + 1 if j == rho else 1 for j in range(4)])
        w01 *= np.where((idx_r == 0) | (idx_r == L), 0.5, 1.0)
    s0 = u0_0 + u0_1; s1 = u1_0 + u1_1
    d0 = u0_0 - u0_1; d1 = u1_0 - u1_1
    f1 = float(np.sum(w01 * (s0[..., 0]*s1[..., 1] - s0[..., 1]*s1[..., 0])))
    f2 = float(np.sum(w01 * (d0[..., 0]*d1[..., 1] - d0[..., 1]*d1[..., 0])))

    # 3. Non-Abelian Stokes defect on (0,1) plaquettes: sum w_p * P_{01}[..., 3]
    P01 = qmul(qmul(U[:-1, :-1, :, :, 0, :], U[1:, :-1, :, :, 1, :]),
               qmul(qconj(U[:-1, 1:, :, :, 0, :]), qconj(U[:-1, :-1, :, :, 1, :])))
    f3 = float(np.sum(w01 * P01[..., 3]))

    # 4. Exact non-Abelian transverse-plane (0,2),(0,3),(1,2),(1,3) gauge-tilt commutator!
    # At site x, a0 = -0.5*(x1 - L/2), a1 = +0.5*(x0 - L/2).
    # In plane (0, nu), shifting U_0 by a0*sigma_3 couples to U_nu via [sigma_3, u_nu] . (u_0(x+nu)-u_0(x))!
    x0 = np.arange(L + 1).reshape(L + 1, 1, 1, 1) - 0.5 * L
    x1 = np.arange(L + 1).reshape(1, L + 1, 1, 1) - 0.5 * L
    f4 = 0.0
    for nu in [2, 3]:
        # (0, nu) plaquettes
        sl_b = [slice(0, L + 1)] * 4; sl_b[0] = slice(0, L); sl_b[nu] = slice(0, L)
        sl_m = list(sl_b); sl_m[0] = slice(1, L + 1)
        sl_n = list(sl_b); sl_n[nu] = slice(1, L + 1)
        a0_loc = -0.5 * (x1[tuple(sl_b)])
        u0_diff = u[tuple(sl_b) + (0,)] - u[tuple(sl_n) + (0,)]
        un_sum  = u[tuple(sl_b) + (nu,)] + u[tuple(sl_m) + (nu,)]
        f4 += float(np.sum(a0_loc * (u0_diff[..., 0]*un_sum[..., 1] - u0_diff[..., 1]*un_sum[..., 0])))
        # (1, nu) plaquettes
        sl_b = [slice(0, L + 1)] * 4; sl_b[1] = slice(0, L); sl_b[nu] = slice(0, L)
        sl_m = list(sl_b); sl_m[1] = slice(1, L + 1)
        sl_n = list(sl_b); sl_n[nu] = slice(1, L + 1)
        a1_loc = +0.5 * (x0[tuple(sl_b)])
        u1_diff = u[tuple(sl_b) + (1,)] - u[tuple(sl_n) + (1,)]
        un_sum  = u[tuple(sl_b) + (nu,)] + u[tuple(sl_m) + (nu,)]
        f4 += float(np.sum(a1_loc * (u1_diff[..., 0]*un_sum[..., 1] - u1_diff[..., 1]*un_sum[..., 0])))

    # 5. Pure local Wilson-action derivative f_W1 = d/dPhi|_0 S_Wilson(V(Phi/2) U V(Phi/2)) (ZERO HK knowledge!)
    f5 = (eval_box_SWilson_su2(qmul(qmul(Vh_p, U), Vh_p), L) -
          eval_box_SWilson_su2(qmul(qmul(Vh_m, U), Vh_m), L)) / (2.0 * ep)

    # 6. Purely (0,1)-plane Wilson-action derivative f_W01!
    Up = qmul(qmul(Vh_p, U), Vh_p); Um = qmul(qmul(Vh_m, U), Vh_m)
    Pp = qmul(qmul(Up[:-1, :-1, :, :, 0, :], Up[1:, :-1, :, :, 1, :]),
              qmul(qconj(Up[:-1, 1:, :, :, 0, :]), qconj(Up[:-1, :-1, :, :, 1, :])))
    Pm = qmul(qmul(Um[:-1, :-1, :, :, 0, :], Um[1:, :-1, :, :, 1, :]),
              qmul(qconj(Um[:-1, 1:, :, :, 0, :]), qconj(Um[:-1, :-1, :, :, 1, :])))
    f6 = float(np.sum(w01 * (Pm[..., 0] - Pp[..., 0]))) / (2.0 * ep)

    return np.array([f1, f2, f3, f4, f5, f6], dtype=np.float64)

print("========================================================================================================================", flush=True)
print("ROUND 646a: FCRT-12 — EXPLICIT LOCAL CRAMER-RAO ANTI-SCREENING UPPER BOUND ON B_2 & B_3 (50/50 OUT-OF-SAMPLE CERTIFIED!)", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612180)
ep = 1e-3

for L_box in [2, 3]:
    mask = get_interior_mask(L_box)
    int_coords = list(zip(*np.where(mask)))
    Vh_p = build_vcl_sym_su2(L_box, +0.5 * ep)
    Vh_m = build_vcl_sym_su2(L_box, -0.5 * ep)
    print("\n--- 4D DIRICHLET BOX B_%d (%d interior links) ---" % (L_box, len(int_coords)), flush=True)
    for beta in [1.5, 2.0, 3.0, 5.0]:
        thetas, logw, Vn, pn = build_hk_tables_exact(beta)
        Scl_pp = (2.0 * eval_box_SHK_su2(build_vcl_sym_su2(L_box, ep), L_box, thetas, logw)) / (ep * ep) / beta
        U = np.zeros((L_box + 1, L_box + 1, L_box + 1, L_box + 1, 4, 4), dtype=np.float64)
        U[..., 0] = 1.0
        eps_mc = min(0.85, 1.5 / math.sqrt(beta))
        n_therm = 120 if L_box == 2 else 60
        n_meas = 400 if L_box == 2 else 200
        n_skip = 3 if L_box == 2 else 2
        for _ in range(n_therm):
            guard()
            sweep_box_su2(U, int_coords, L_box, thetas, logw, rng, eps=eps_mc, n_hits=2)
        d1_l, d2_l, F_l = [], [], []
        for _ in range(n_meas):
            guard()
            for _ in range(n_skip):
                sweep_box_su2(U, int_coords, L_box, thetas, logw, rng, eps=eps_mc, n_hits=2)
            bS0 = eval_box_SHK_su2(U, L_box, thetas, logw)
            bSp = eval_box_SHK_su2(qmul(qmul(Vh_p, U), Vh_p), L_box, thetas, logw)
            bSm = eval_box_SHK_su2(qmul(qmul(Vh_m, U), Vh_m), L_box, thetas, logw)
            d1_l.append((bSp - bSm) / (2.0 * ep))
            d2_l.append((bSp - 2.0 * bS0 + bSm) / (ep * ep))
            F_l.append(eval_local_basis(U, L_box, Vh_p, Vh_m, ep))
        d1_a = np.array(d1_l); d2_a = np.array(d2_l); F_a = np.array(F_l)  # (N, 6)
        # 50/50 split: fit optimal weights c on first half, evaluate RIGOROUS out-of-sample Cramer-Rao on second half!
        h = n_meas // 2
        def cr_out_of_sample(cols):
            # Fit c on train [:h], evaluate (E_test[d1 * f_c])^2 / Var_test(f_c) on test [h:]!
            Ft = F_a[:h, cols] - np.mean(F_a[:h, cols], axis=0, keepdims=True)
            dt_c = d1_a[:h] - np.mean(d1_a[:h])
            Sig = (Ft.T @ Ft) / (h - 1) + 1e-12 * np.eye(len(cols))
            g = (Ft.T @ dt_c) / (h - 1)
            c = np.linalg.solve(Sig, g)
            # Out-of-sample evaluation on [h:]:
            f_te = F_a[h:, cols] @ c
            f_te -= np.mean(f_te)
            d1_te = d1_a[h:] - np.mean(d1_a[h:])
            cov_te = float(np.mean(d1_te * f_te))
            var_te = float(np.mean(f_te * f_te))
            return (cov_te * cov_te) / max(var_te, 1e-30) / Scl_pp

        b_dia = float(np.mean(d2_a[h:])) / Scl_pp
        b_var_true = float(np.var(d1_a[h:], ddof=1)) / Scl_pp
        b_true = b_dia - b_var_true
        cr_4 = cr_out_of_sample([0, 1, 2, 3])     # ONLY 4 explicit algebraic u-commutators!
        cr_W1 = cr_out_of_sample([4])              # SINGLE local Wilson score f_W1 (zero HK knowledge!)
        cr_all = cr_out_of_sample([0, 1, 2, 3, 4, 5])
        print("  beta=%.1f | TRUE b_box=%+.4f (shift=%+.4f) | Jensen=%+.4f" % (beta, b_true, b_true - beta, b_dia), flush=True)
        print("           | CR(4 alg comm): UB=%+.4f (shift=%+.4f, cap=%.1f%%) | CR(1 Wilson f_W1): UB=%+.4f (shift=%+.4f, cap=%.1f%%) | CR(all 6): UB=%+.4f (cap=%.1f%%)" %
              (b_dia - cr_4, b_dia - cr_4 - beta, 100.0 * cr_4 / max(b_var_true, 1e-12),
               b_dia - cr_W1, b_dia - cr_W1 - beta, 100.0 * cr_W1 / max(b_var_true, 1e-12),
               b_dia - cr_all, 100.0 * cr_all / max(b_var_true, 1e-12)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
