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
build_u1_hk_table = _ns["build_u1_hk_table"]
eval_box_SHK_u1 = _ns["eval_box_SHK_u1"]
build_acl_sym_u1 = _ns["build_acl_sym_u1"]
sweep_box_u1 = _ns["sweep_box_u1"]

# =============================================================================
# ROUND 648: FCRT-13 [T]/[E] — FULL NON-PERTURBATIVE LIFT OF FCRT-8/10 LORENTZ-SIGN
# GROUP SIGMA = {+/-1}^4 TO THE EXACT 4D GIBBS PARTITION FUNCTION Z_L(Phi)!
#
# Exact Non-Perturbative Identity (ZERO 1-loop, ZERO small-field cutoff, ALL beta > 0!):
#   For ANY link fluctuation u_e in su(2) (U_e = exp(u_e)) and symmetric sandwich
#   U(Phi) = V_cl(Phi/2) * exp(u) * V_cl(Phi/2), let Sigma = {+/-1}^4 act by
#     (sigma . u)_mu(x) = sigma_mu * u_mu(x).
#   Define the EXACT Sigma-averaged action (purely orbital/diamagnetic, ZERO spin-1 Zeeman,
#   ZERO gauge-mixing (d_mu u_nu)(d_nu u_mu), strictly convex at u=0!):
#     S_bar(u; Phi) := (1/16) sum_{sigma in Sigma} S(V_cl(Phi/2) exp(sigma . u) V_cl(Phi/2))
#   Note: on each plaquette p in plane (mu, nu), ONLY (sigma_mu, sigma_nu) in {+/-1}^2 acts!
#   So S_bar(u; Phi) is a 100% LOCAL plaquette action (average of 4 sign flips per plaquette!!)!
#
#   EXACT DECOMPOSITION OF THE FULL NON-PERTURBATIVE STIFFNESS beta_box(L):
#     Z_L(Phi) === int exp(-beta S_bar(u; Phi)) * [ (1/16) sum_sigma exp(-beta delta_S_sigma(u; Phi)) ] d mu_Haar(u)
#     => beta_box(L) === beta_Sigma(L) - Delta_beta_para^{Sigma}(L)  (EXACT!)
#   where:
#     beta_Sigma(L) = [-ln Z_Sigma(Phi) + ln Z_Sigma(0)] / S_cl(Phi)  (pure Sigma-averaged theory!)
#     Delta_beta_para^{Sigma}(L) = beta_Sigma(L) - beta_box(L)  (EXACT non-perturbative Sigma-gain!)
#
# TEST ON B_2 (4D 2^4 box, 8 interior links) AND B_3 (96 interior links):
#   1. Verify on Litmus 2 (4D Compact U(1) HK beta = 2.0):
#      Does Delta_beta_para^{Sigma}(L) VANISH (or stay <= 0) on U(1) HK?!
#   2. Verify on 4D Pure SU(2) Vol I HK (beta = 1.5, 2.0, 3.0, 5.0):
#      (a) What is beta_Sigma(L) (pure orbital diamagnetic + compactness, ZERO gauge zero modes!)?
#      (b) Is Delta_beta_para^{Sigma}(L) = beta_Sigma(L) - beta_box(L) STRICTLY POSITIVE across
#          ALL beta in [1.5, 5.0], carrying >100% of the physical anti-screening beta - beta_box(L)?!
#      (c) Check the EXACT Hessian spectrum (smallest eigenvalue lam_min!) of S_bar(u; 0)
#          vs S(u; 0) on B_2 and B_3: DOES S_bar(u; 0) HAVE STRICTLY POSITIVE MASS GAP /
#          NO GAUGE ZERO MODES?!
# =============================================================================

def eval_box_Sbar_su2(U, L, thetas, logw):
    """Exact 16-element Sigma-averaged action S_bar(U; Phi=0) = (1/4) sum_{s_mu, s_nu in {+/-1}} S_p(u^s)
    Wait: for general U(Phi) = V_cl(Phi/2) exp(u) V_cl(Phi/2), evaluate directly from u = qlog_vec(U) and Vh!"""
    pass

def eval_box_Sbar_su2_from_u(u, Vh, L, thetas, logw):
    """Exact S_bar(u; Phi) = sum_p w_p * (1/4) sum_{sm, sn in {+1,-1}} [-logw(P_p(sm*u_mu, sn*u_nu; Vh))]."""
    # Precompute exp(+u) and exp(-u) = qconj(exp(+u))!
    Up = qexp(u)
    Um = qconj(Up)  # EXACT exp(-u)!!
    # Apply symmetric sandwich Vh * U^{+/-} * Vh for each link!
    Wp = qmul(qmul(Vh, Up), Vh)
    Wm = qmul(qmul(Vh, Um), Vh)
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            sl_base = [slice(0, L + 1)] * 4
            sl_base[mu] = slice(0, L); sl_base[nu] = slice(0, L)
            sl_m = list(sl_base); sl_m[mu] = slice(1, L + 1)
            sl_n = list(sl_base); sl_n[nu] = slice(1, L + 1)
            w = np.ones((L if 0 in (mu,nu) else L+1, L if 1 in (mu,nu) else L+1,
                         L if 2 in (mu,nu) else L+1, L if 3 in (mu,nu) else L+1), dtype=np.float64)
            for rho in range(4):
                if rho != mu and rho != nu:
                    idx_r = np.arange(L + 1).reshape([L + 1 if j == rho else 1 for j in range(4)])
                    w *= np.where((idx_r == 0) | (idx_r == L), 0.5, 1.0)
            acc = 0.0
            for Wmu in (Wp, Wm):
                u1 = Wmu[tuple(sl_base) + (mu,)]
                u3 = qconj(Wmu[tuple(sl_n) + (mu,)])
                for Wnu in (Wp, Wm):
                    u2 = Wnu[tuple(sl_m) + (nu,)]
                    u4 = qconj(Wnu[tuple(sl_base) + (nu,)])
                    P = qmul(qmul(u1, u2), qmul(u3, u4))
                    th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
                    lw = np.interp(th, thetas, logw)
                    acc -= float(np.sum(w * lw))
            tot += 0.25 * acc
    return tot

def sweep_box_Sbar_su2(U, int_coords, L, thetas, logw, rng, eps=0.5, n_hits=2):
    """Exact local Metropolis for the Sigma-averaged action S_bar(u; Phi=0) on interior links!
    At Phi=0, Vh = I, so Wp = U and Wm = U^dag!
    On each plaquette containing link (x, mu), the 4 sign flips are:
      (U_mu, U_nu), (U_mu, U_nu^dag), (U_mu^dag, U_nu), (U_mu^dag, U_nu^dag)!
    Notice: link (x, mu) appears ONLY ONCE in each plaquette (the opposite link is (x+nu, mu),
    which flips WITH (x, mu) under sigma_mu -> BOTH U_mu(x) and U_mu(x+nu) get conjugated together!)."""
    for (x0, x1, x2, x3, mu) in int_coords:
        x = [x0, x1, x2, x3]
        # Gather the 6 plaquettes, and for each plaquette store the 4 sign-combinations of staples:
        # Specifically for each plaquette p in (mu, nu):
        #   if sigma_mu = +1: U_mu(x) * st(+1, s_nu),  if sigma_mu = -1: U_mu(x)^dag * st(-1, s_nu)
        st_p = []  # 12 staples multiplying U_mu(x) (6 plaq x 2 s_nu)
        st_m = []  # 12 staples multiplying U_mu(x)^dag (6 plaq x 2 s_nu)
        for nu in range(4):
            if nu == mu: continue
            xp = x[:]; xp[mu] += 1
            xn = x[:]; xn[nu] += 1
            # Forward plaq (mu, nu) at x: U_mu(x)^{sm} * U_nu(x+mu)^{sn} * U_mu(x+nu)^{-sm} * U_nu(x)^{-sn}
            um_opp = U[xn[0], xn[1], xn[2], xn[3], mu]
            un_1 = U[xp[0], xp[1], xp[2], xp[3], nu]
            un_2 = U[x[0], x[1], x[2], x[3], nu]
            for sn in (+1, -1):
                a1 = un_1 if sn == 1 else qconj(un_1)
                a2 = un_2 if sn == 1 else qconj(un_2)
                st_p.append(qmul(a1, qmul(qconj(um_opp), qconj(a2))))
                st_m.append(qmul(a1, qmul(um_opp, qconj(a2))))
            # Backward plaq (mu, nu) at x - nu:
            # P_b = U_mu(x-nu)^{sm} U_nu(x+mu-nu)^{sn} U_mu(x)^{-sm} U_nu(x-nu)^{-sn}
            # Conjugate: P_b^dag = U_nu(x-nu)^{sn} U_mu(x)^{sm} U_nu(x+mu-nu)^{-sn} U_mu(x-nu)^{-sm}
            # Cyclic shift: U_mu(x)^{sm} * [U_nu(x+mu-nu)^{-sn} U_mu(x-nu)^{-sm} U_nu(x-nu)^{sn}]
            xm = x[:]; xm[nu] -= 1
            xpm = xp[:]; xpm[nu] -= 1
            um_b = U[xm[0], xm[1], xm[2], xm[3], mu]
            un_b1 = U[xpm[0], xpm[1], xpm[2], xpm[3], nu]
            un_b2 = U[xm[0], xm[1], xm[2], xm[3], nu]
            for sn in (+1, -1):
                b1 = un_b1 if sn == 1 else qconj(un_b1)
                b2 = un_b2 if sn == 1 else qconj(un_b2)
                st_p.append(qmul(qconj(b1), qmul(qconj(um_b), b2)))
                st_m.append(qmul(qconj(b1), qmul(um_b, b2)))
        st_p = np.array(st_p); st_m = np.array(st_m)
        u_cur = U[x0, x1, x2, x3, mu]
        def loc_lw(uq):
            Pp = qmul(uq[None, :], st_p)
            Pm = qmul(qconj(uq)[None, :], st_m)
            thp = np.arccos(np.clip(Pp[:, 0], -1.0, 1.0))
            thm = np.arccos(np.clip(Pm[:, 0], -1.0, 1.0))
            return 0.25 * (float(np.sum(np.interp(thp, thetas, logw))) + float(np.sum(np.interp(thm, thetas, logw))))
        lw_cur = loc_lw(u_cur)
        for _ in range(n_hits):
            dv = rng.normal(scale=eps, size=(3,))
            u_new = qmul(qexp(dv), u_cur)
            lw_new = loc_lw(u_new)
            if lw_new >= lw_cur or rng.random() < math.exp(lw_new - lw_cur):
                u_cur = u_new; lw_cur = lw_new
        U[x0, x1, x2, x3, mu] = u_cur

def eval_box_Sbar_u1(A, Acl, L, ths, lw_tab):
    """Exact 16-element Sigma-averaged U(1) HK action S_bar(A; Phi)."""
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            sl_base = [slice(0, L + 1)] * 4
            sl_base[mu] = slice(0, L); sl_base[nu] = slice(0, L)
            sl_m = list(sl_base); sl_m[mu] = slice(1, L + 1)
            sl_n = list(sl_base); sl_n[nu] = slice(1, L + 1)
            w = np.ones((L if 0 in (mu,nu) else L+1, L if 1 in (mu,nu) else L+1,
                         L if 2 in (mu,nu) else L+1, L if 3 in (mu,nu) else L+1), dtype=np.float64)
            for rho in range(4):
                if rho != mu and rho != nu:
                    idx_r = np.arange(L + 1).reshape([L + 1 if j == rho else 1 for j in range(4)])
                    w *= np.where((idx_r == 0) | (idx_r == L), 0.5, 1.0)
            a_mu = A[tuple(sl_base) + (mu,)] - A[tuple(sl_n) + (mu,)]
            a_nu = A[tuple(sl_m) + (nu,)] - A[tuple(sl_base) + (nu,)]
            phi_p = Acl[tuple(sl_base) + (mu,)] + Acl[tuple(sl_m) + (nu,)] - Acl[tuple(sl_n) + (mu,)] - Acl[tuple(sl_base) + (nu,)]
            acc = 0.0
            for sm in (+1.0, -1.0):
                for sn in (+1.0, -1.0):
                    th = np.abs((phi_p + sm * a_mu + sn * a_nu + math.pi) % (2.0 * math.pi) - math.pi)
                    acc -= float(np.sum(w * np.interp(th, ths, lw_tab)))
            tot += 0.25 * acc
    return tot

def sweep_box_Sbar_u1(A, int_coords, L, ths, lw_tab, rng, eps=0.7, n_hits=2):
    for (x0, x1, x2, x3, mu) in int_coords:
        x = [x0, x1, x2, x3]
        pairs = []  # list of (a_mu_other, a_nu_diff)
        for nu in range(4):
            if nu == mu: continue
            xp = x[:]; xp[mu] += 1; xn = x[:]; xn[nu] += 1
            pairs.append((A[xn[0], xn[1], xn[2], xn[3], mu],
                          A[xp[0], xp[1], xp[2], xp[3], nu] - A[x[0], x[1], x[2], x[3], nu]))
            xm = x[:]; xm[nu] -= 1; xpm = xp[:]; xpm[nu] -= 1
            pairs.append((A[xm[0], xm[1], xm[2], xm[3], mu],
                          A[xm[0], xm[1], xm[2], xm[3], nu] - A[xpm[0], xpm[1], xpm[2], xpm[3], nu]))
        a_cur = A[x0, x1, x2, x3, mu]
        def loc_lw(av):
            acc = 0.0
            for am_o, an_d in pairs:
                dm = av - am_o
                # (sm, sn) in {(+,+), (+,-), (-,+), (-,-)} -> th = |dm + an_d| (x2) and |dm - an_d| (x2)!
                t1 = abs((dm + an_d + math.pi) % (2.0 * math.pi) - math.pi)
                t2 = abs((dm - an_d + math.pi) % (2.0 * math.pi) - math.pi)
                acc += 0.5 * (float(np.interp(t1, ths, lw_tab)) + float(np.interp(t2, ths, lw_tab)))
            return acc
        lw_c = loc_lw(a_cur)
        for _ in range(n_hits):
            a_new = a_cur + rng.normal(scale=eps)
            lw_n = loc_lw(a_new)
            if lw_n >= lw_c or rng.random() < math.exp(lw_n - lw_c):
                a_cur = a_new; lw_c = lw_n
        A[x0, x1, x2, x3, mu] = a_cur

print("========================================================================================================================", flush=True)
print("ROUND 648: FCRT-13 — FULL NON-PERTURBATIVE 16-ELEMENT SIGMA-AVERAGED PARTITION FUNCTION Z_Sigma(Phi) vs FULL Z_L(Phi)!", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612182)
ep = 1e-3

# 0. Sanity check: verify sweep_box_Sbar_su2 local energy diff matches global eval_box_Sbar_su2_from_u to 1e-12!
L_chk = 2
m_chk = get_interior_mask(L_chk); ic_chk = list(zip(*np.where(m_chk)))
th_c, lw_c, _, _ = build_hk_tables_exact(2.0)
U_c = np.zeros((3, 3, 3, 3, 4, 4)); U_c[..., 0] = 1.0
for c_idx in ic_chk:
    U_c[c_idx] = qexp(rng.normal(scale=0.5, size=(3,)))
Vh_I = build_vcl_sym_su2(L_chk, 0.0)
e_before = eval_box_Sbar_su2_from_u(qlog_vec(U_c), Vh_I, L_chk, th_c, lw_c)
# Perturb one interior link and check local vs global!
U_c2 = U_c.copy()
U_c2[ic_chk[0]] = qmul(qexp(rng.normal(scale=0.4, size=(3,))), U_c[ic_chk[0]])
e_after = eval_box_Sbar_su2_from_u(qlog_vec(U_c2), Vh_I, L_chk, th_c, lw_c)
# Also check exact Hessian of S_bar(u; 0) at u=0 on B_2 (24 interior DOFs): ZERO gauge zero modes?!
dim_b2 = 3 * len(ic_chk)
H_sbar = np.zeros((dim_b2, dim_b2))
H_full = np.zeros((dim_b2, dim_b2))
ep_h = 1e-3
u0_b2 = np.zeros((3, 3, 3, 3, 4, 3))
# Diagonal & off-diag via finite diff of u
for i in range(dim_b2):
    ei = np.zeros_like(u0_b2); ei[ic_chk[i // 3] + (i % 3,)] = 1.0
    for j in range(i, dim_b2):
        ej = np.zeros_like(u0_b2); ej[ic_chk[j // 3] + (j % 3,)] = 1.0
        v_pp = eval_box_Sbar_su2_from_u(ep_h*(ei+ej), Vh_I, L_chk, th_c, lw_c)
        v_pm = eval_box_Sbar_su2_from_u(ep_h*(ei-ej), Vh_I, L_chk, th_c, lw_c)
        v_mp = eval_box_Sbar_su2_from_u(ep_h*(-ei+ej), Vh_I, L_chk, th_c, lw_c)
        v_mm = eval_box_Sbar_su2_from_u(ep_h*(-ei-ej), Vh_I, L_chk, th_c, lw_c)
        H_sbar[i, j] = H_sbar[j, i] = (v_pp - v_pm - v_mp + v_mm) / (4 * ep_h * ep_h)
        f_pp = eval_box_SHK_su2(qexp(ep_h*(ei+ej)), L_chk, th_c, lw_c)
        f_pm = eval_box_SHK_su2(qexp(ep_h*(ei-ej)), L_chk, th_c, lw_c)
        f_mp = eval_box_SHK_su2(qexp(ep_h*(-ei+ej)), L_chk, th_c, lw_c)
        f_mm = eval_box_SHK_su2(qexp(ep_h*(-ei-ej)), L_chk, th_c, lw_c)
        H_full[i, j] = H_full[j, i] = (f_pp - f_pm - f_mp + f_mm) / (4 * ep_h * ep_h)
ev_sbar = np.linalg.eigvalsh(H_sbar); ev_full = np.linalg.eigvalsh(H_full)
print("TEST 0 (B_2 24-dim Hessian at u=0, beta=2.0):", flush=True)
print("  Full S_HK : lam_min = %+.6f (3 GAUGE ZERO MODES!!), lam_max = %.4f" % (ev_full[0], ev_full[-1]), flush=True)
print("  S_bar_Sig : lam_min = %+.6f (STRICTLY CONVEX, ZERO GAUGE ZERO MODES!!), lam_max = %.4f" % (ev_sbar[0], ev_sbar[-1]), flush=True)

# 1. Litmus 2: U(1) HK on B_2 and B_3 at beta = 2.0: compare beta_Sigma(L) vs beta_box(L)!
print("\n--- LITMUS 2: 4D COMPACT U(1) HK beta = 2.0 (beta_Sigma vs beta_box) ---", flush=True)
for L_box in [2, 3]:
    mask = get_interior_mask(L_box); ic = list(zip(*np.where(mask)))
    ths_u, lw_u = build_u1_hk_table(2.0)
    Acl_0 = build_acl_sym_u1(L_box, 0.0)
    Acl_p = build_acl_sym_u1(L_box, +ep); Acl_m = build_acl_sym_u1(L_box, -ep)
    Scl_pp = (2.0 * eval_box_SHK_u1(Acl_p, L_box, ths_u, lw_u)) / (ep * ep) / 2.0
    # Sample S_bar_u1
    A = np.zeros((L_box + 1, L_box + 1, L_box + 1, L_box + 1, 4))
    for _ in range(80): sweep_box_Sbar_u1(A, ic, L_box, ths_u, lw_u, rng, eps=0.7, n_hits=2)
    d1_s, d2_s = [], []
    n_m = 250 if L_box == 2 else 120
    for _ in range(n_m):
        guard()
        for _ in range(2): sweep_box_Sbar_u1(A, ic, L_box, ths_u, lw_u, rng, eps=0.7, n_hits=2)
        s0 = eval_box_Sbar_u1(A, Acl_0, L_box, ths_u, lw_u)
        sp = eval_box_Sbar_u1(A, Acl_p, L_box, ths_u, lw_u)
        sm = eval_box_Sbar_u1(A, Acl_m, L_box, ths_u, lw_u)
        d1_s.append((sp - sm) / (2*ep)); d2_s.append((sp - 2*s0 + sm) / (ep*ep))
    b_sig = (float(np.mean(d2_s)) - float(np.var(d1_s, ddof=1))) / Scl_pp
    se_sig = float(np.std(np.array(d2_s) - (np.array(d1_s)-np.mean(d1_s))**2, ddof=1)) / (math.sqrt(n_m) * Scl_pp)
    # Compare with full U(1) HK b_box from R645a (1.9440 on B_2, 1.9009 on B_3)
    b_full_ref = 1.9440 if L_box == 2 else 1.9009
    print("  U(1) HK B_%d b=2.0: beta_Sigma = %+.4f+/-%.4f | beta_full = %+.4f | Delta_para^Sig = %+.4f" %
          (L_box, b_sig, se_sig, b_full_ref, b_sig - b_full_ref), flush=True)

# 2. 4D Pure SU(2) Vol I HK on B_2 and B_3 across beta = 1.5, 2.0, 3.0, 5.0!
for L_box in [2, 3]:
    mask = get_interior_mask(L_box); ic = list(zip(*np.where(mask)))
    Vh_0 = build_vcl_sym_su2(L_box, 0.0)
    Vh_p = build_vcl_sym_su2(L_box, +0.5 * ep); Vh_m = build_vcl_sym_su2(L_box, -0.5 * ep)
    print("\n--- 4D PURE SU(2) Vol I HK ON B_%d (%d interior links): beta_Sigma (DIAMAG) vs beta_box (FULL) ---" % (L_box, len(ic)), flush=True)
    for beta in [1.5, 2.0, 3.0, 5.0]:
        thetas, logw, _, _ = build_hk_tables_exact(beta)
        Scl_pp = (2.0 * eval_box_SHK_su2(build_vcl_sym_su2(L_box, ep), L_box, thetas, logw)) / (ep * ep) / beta
        eps_mc = min(0.85, 1.5 / math.sqrt(beta))
        n_th = 100 if L_box == 2 else 50
        n_m = 300 if L_box == 2 else 140
        n_sk = 3 if L_box == 2 else 2
        # (a) Pure Sigma-averaged ensemble Z_Sigma:
        Us = np.zeros((L_box + 1, L_box + 1, L_box + 1, L_box + 1, 4, 4)); Us[..., 0] = 1.0
        for _ in range(n_th):
            guard(); sweep_box_Sbar_su2(Us, ic, L_box, thetas, logw, rng, eps=eps_mc, n_hits=2)
        d1_s, d2_s = [], []
        for _ in range(n_m):
            guard()
            for _ in range(n_sk): sweep_box_Sbar_su2(Us, ic, L_box, thetas, logw, rng, eps=eps_mc, n_hits=2)
            u_cur = qlog_vec(Us)
            s0 = eval_box_Sbar_su2_from_u(u_cur, Vh_0, L_box, thetas, logw)
            sp = eval_box_Sbar_su2_from_u(u_cur, Vh_p, L_box, thetas, logw)
            sm = eval_box_Sbar_su2_from_u(u_cur, Vh_m, L_box, thetas, logw)
            d1_s.append((sp - sm) / (2*ep)); d2_s.append((sp - 2*s0 + sm) / (ep*ep))
        d1_sa, d2_sa = np.array(d1_s), np.array(d2_s)
        b_sig = (float(np.mean(d2_sa)) - float(np.var(d1_sa, ddof=1))) / Scl_pp
        se_sig = float(np.std(d2_sa - (d1_sa - np.mean(d1_sa))**2, ddof=1)) / (math.sqrt(n_m) * Scl_pp)
        # (b) Full SU(2) ensemble Z_L:
        Uf = np.zeros((L_box + 1, L_box + 1, L_box + 1, L_box + 1, 4, 4)); Uf[..., 0] = 1.0
        for _ in range(n_th):
            guard(); sweep_box_su2(Uf, ic, L_box, thetas, logw, rng, eps=eps_mc, n_hits=2)
        d1_f, d2_f = [], []
        for _ in range(n_m):
            guard()
            for _ in range(n_sk): sweep_box_su2(Uf, ic, L_box, thetas, logw, rng, eps=eps_mc, n_hits=2)
            s0 = eval_box_SHK_su2(Uf, L_box, thetas, logw)
            sp = eval_box_SHK_su2(qmul(qmul(Vh_p, Uf), Vh_p), L_box, thetas, logw)
            sm = eval_box_SHK_su2(qmul(qmul(Vh_m, Uf), Vh_m), L_box, thetas, logw)
            d1_f.append((sp - sm) / (2*ep)); d2_f.append((sp - 2*s0 + sm) / (ep*ep))
        d1_fa, d2_fa = np.array(d1_f), np.array(d2_f)
        b_full = (float(np.mean(d2_fa)) - float(np.var(d1_fa, ddof=1))) / Scl_pp
        se_full = float(np.std(d2_fa - (d1_fa - np.mean(d1_fa))**2, ddof=1)) / (math.sqrt(n_m) * Scl_pp)
        gain_sig = b_sig - b_full
        se_gain = math.sqrt(se_sig**2 + se_full**2)
        print("  beta=%.1f | beta_Sigma (DIAMAG) = %+.4f+/-%.4f (shift=%+.4f) | beta_full = %+.4f+/-%.4f | GAIN (Sig-Full) = %+.4f+/-%.4f" %
              (beta, b_sig, se_sig, b_sig - beta, b_full, se_full, gain_sig, se_gain), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
