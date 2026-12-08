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

_src = pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py").read_text(encoding="utf-8")
_defs = _src.split("# =====")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]

# =============================================================================
# ROUND 645a: FCRT-11b [T]/[E] — SYMMETRIC-SANDWICH NON-PERTURBATIVE SIGMA-COSH
# SPLIT ON 4D MAGNETIC FLUX BOX B_L (SU(2) Vol I HK vs LITMUS 2: U(1) HK!)
#
# Fixing R644b's right-multiplication gauge-angle artifact by using the EXACT
# OS-HURT symmetric Haar-isometric sandwich transport:
#   U(Phi) = V_cl(Phi/2) * U * V_cl(Phi/2)  (exact Haar Jacobian === 1!)
# where V_cl(Phi) is the symmetric Landau-gauge classical constant-flux field:
#   V_0(x) = exp(-(Phi/2) * (x_1 - L/2) * sigma_3)
#   V_1(x) = exp(+(Phi/2) * (x_0 - L/2) * sigma_3)
#   V_2 = V_3 = I
# Check exact plaquette angle of V_cl(Phi):
#   In plane (0, 1):
#     P_{01}(x) = V_0(x) V_1(x+0) V_0(x+1)^dag V_1(x)^dag
#               = exp((Phi/2) [-(x1-L/2) + (x0+1-L/2) + (x1+1-L/2) - (x0-L/2)] sigma_3)
#               = exp(Phi * sigma_3)  -> exact constant angle |Phi| everywhere, AND
#     MINIMUM POSSIBLE ||A_cl||_2 (exact symmetric Coulomb/Landau gauge)!
#
# Now apply the EXACT Lorentz-sign involution sigma_0: u_0 -> -u_0 (u_1,u_2,u_3 fixed!)
# (Wait: under sigma_0, V_0(Phi) -> V_0(Phi) stays fixed while u_0 -> -u_0 flips the
#  fluctuation in dir 0, so S_odd(u; Phi) captures the spin-1 paramagnetic coupling
#  2*Phi*(u_0 x u_1)_3 + gauge-mixing, while on U(1) HK with symmetric sandwich,
#  V_cl(Phi) commutes with EVERYTHING so U(Phi) = U * V_cl(Phi) has ZERO S'_odd
#  dependence on u_0 except tiny O(e^{-2pi^2 beta}) compact winding!!)
# =============================================================================

def eval_box_SHK_su2(U, L, thetas, logw):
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
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            lw = np.interp(th, thetas, logw)
            w = np.ones(th.shape, dtype=np.float64)
            for rho in range(4):
                if rho != mu and rho != nu:
                    idx_r = np.arange(L + 1).reshape([L + 1 if j == rho else 1 for j in range(4)])
                    w *= np.where((idx_r == 0) | (idx_r == L), 0.5, 1.0)
            tot -= float(np.sum(w * lw))
    return tot

def build_vcl_sym_su2(L, phi):
    """Symmetric Landau-gauge constant-flux field V_cl(phi) in plane (0,1):
    V_0(x) = exp(-(phi/2)*(x1 - L/2) sigma_3), V_1(x) = exp(+(phi/2)*(x0 - L/2) sigma_3).
    For symmetric sandwich U(phi) = V_cl(phi/2) * U * V_cl(phi/2), pass phi/2 here!"""
    V = np.zeros((L + 1, L + 1, L + 1, L + 1, 4, 4), dtype=np.float64)
    V[..., 0] = 1.0
    x0 = np.arange(L + 1).reshape(L + 1, 1, 1, 1) - 0.5 * L
    x1 = np.arange(L + 1).reshape(1, L + 1, 1, 1) - 0.5 * L
    a0 = -0.5 * phi * x1
    a1 = +0.5 * phi * x0
    V[..., 0, 0] = np.cos(a0); V[..., 0, 3] = np.sin(a0)
    V[..., 1, 0] = np.cos(a1); V[..., 1, 3] = np.sin(a1)
    return V

def get_interior_mask(L):
    m = np.zeros((L + 1, L + 1, L + 1, L + 1, 4), dtype=bool)
    for mu in range(4):
        sl = [slice(1, L)] * 4
        sl[mu] = slice(0, L)
        m[tuple(sl) + (mu,)] = True
    return m

def sweep_box_su2(U, int_coords, L, thetas, logw, rng, eps=0.5, n_hits=2):
    for (x0, x1, x2, x3, mu) in int_coords:
        x = [x0, x1, x2, x3]
        staples = []
        for nu in range(4):
            if nu == mu: continue
            xp = x[:]; xp[mu] += 1
            xn = x[:]; xn[nu] += 1
            st_f = qmul(U[xp[0], xp[1], xp[2], xp[3], nu],
                        qmul(qconj(U[xn[0], xn[1], xn[2], xn[3], mu]),
                             qconj(U[x[0], x[1], x[2], x[3], nu])))
            staples.append(st_f)
            xm = x[:]; xm[nu] -= 1
            xpm = xp[:]; xpm[nu] -= 1
            st_b = qmul(qconj(U[xpm[0], xpm[1], xpm[2], xpm[3], nu]),
                        qmul(qconj(U[xm[0], xm[1], xm[2], xm[3], mu]),
                             U[xm[0], xm[1], xm[2], xm[3], nu]))
            staples.append(st_b)
        staples = np.array(staples)
        u_cur = U[x0, x1, x2, x3, mu]
        P_cur = qmul(u_cur[None, :], staples)
        th_cur = np.arccos(np.clip(P_cur[:, 0], -1.0, 1.0))
        lw_cur = float(np.sum(np.interp(th_cur, thetas, logw)))
        for _ in range(n_hits):
            dv = rng.normal(scale=eps, size=(3,))
            u_new = qmul(qexp(dv), u_cur)
            P_new = qmul(u_new[None, :], staples)
            th_new = np.arccos(np.clip(P_new[:, 0], -1.0, 1.0))
            lw_new = float(np.sum(np.interp(th_new, thetas, logw)))
            if lw_new >= lw_cur or rng.random() < math.exp(lw_new - lw_cur):
                u_cur = u_new; lw_cur = lw_new
        U[x0, x1, x2, x3, mu] = u_cur

def eval_derivs_sandwich_su2(U, L, thetas, logw, ep=1e-3):
    # Symmetric Haar-isometric sandwich: U(phi) = V_cl(phi/2) * U * V_cl(phi/2)
    Vh_p = build_vcl_sym_su2(L, +0.5 * ep)
    Vh_m = build_vcl_sym_su2(L, -0.5 * ep)
    bS0 = eval_box_SHK_su2(U, L, thetas, logw)
    bSp = eval_box_SHK_su2(qmul(qmul(Vh_p, U), Vh_p), L, thetas, logw)
    bSm = eval_box_SHK_su2(qmul(qmul(Vh_m, U), Vh_m), L, thetas, logw)
    d1 = (bSp - bSm) / (2.0 * ep)
    d2 = (bSp - 2.0 * bS0 + bSm) / (ep * ep)
    # Also compute sigma_0 split (u_0 -> -u_0) AND full 16-element Sigma average?
    # Wait: test BOTH sigma_0 (flip u_0) AND sigma_{01} (flip u_0 and u_1? no, flip u_0 only keeps (01) odd!)
    u = qlog_vec(U)
    u_s0 = u.copy(); u_s0[..., 0, :] = -u_s0[..., 0, :]
    Us0 = qexp(u_s0)
    bSps = eval_box_SHK_su2(qmul(qmul(Vh_p, Us0), Vh_p), L, thetas, logw)
    bSms = eval_box_SHK_su2(qmul(qmul(Vh_m, Us0), Vh_m), L, thetas, logw)
    d1_s0 = (bSps - bSms) / (2.0 * ep)
    d1_even = 0.5 * (d1 + d1_s0)
    d1_odd  = 0.5 * (d1 - d1_s0)
    # Also check exact gauge-invariant optimal shift! Remember at Phi=0, U(phi) is a valid transport
    # ONLY if boundary links = V_cl(phi)! Check: on boundary, U=I, so V_cl(phi/2)*I*V_cl(phi/2) = V_cl(phi) EXACTLY!
    return d1, d2, d1_even, d1_odd

# Build exact U(1) Heat-Kernel (Villain) table for Litmus 2!
def build_u1_hk_table(beta):
    ths = np.linspace(0.0, math.pi, 4097)
    ns = np.arange(-12, 13, dtype=np.float64)
    # K_beta(th) = sum_n exp(-0.5 * beta * (th + 2*pi*n)^2)
    ex = -0.5 * beta * (ths[:, None] + 2.0 * math.pi * ns[None, :]) ** 2
    mx = np.max(ex, axis=1, keepdims=True)
    lw = np.log(np.sum(np.exp(ex - mx), axis=1)) + mx[:, 0]
    lw -= lw[0]
    return ths, lw

def eval_box_SHK_u1(A, L, ths, lw_tab):
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            sl_base = [slice(0, L + 1)] * 4
            sl_base[mu] = slice(0, L); sl_base[nu] = slice(0, L)
            sl_m = list(sl_base); sl_m[mu] = slice(1, L + 1)
            sl_n = list(sl_base); sl_n[nu] = slice(1, L + 1)
            th = A[tuple(sl_base) + (mu,)] + A[tuple(sl_m) + (nu,)] - A[tuple(sl_n) + (mu,)] - A[tuple(sl_base) + (nu,)]
            th = np.abs((th + math.pi) % (2.0 * math.pi) - math.pi)
            lw = np.interp(th, ths, lw_tab)
            w = np.ones(th.shape, dtype=np.float64)
            for rho in range(4):
                if rho != mu and rho != nu:
                    idx_r = np.arange(L + 1).reshape([L + 1 if j == rho else 1 for j in range(4)])
                    w *= np.where((idx_r == 0) | (idx_r == L), 0.5, 1.0)
            tot -= float(np.sum(w * lw))
    return tot

def build_acl_sym_u1(L, phi):
    A = np.zeros((L + 1, L + 1, L + 1, L + 1, 4), dtype=np.float64)
    x0 = np.arange(L + 1).reshape(L + 1, 1, 1, 1) - 0.5 * L
    x1 = np.arange(L + 1).reshape(1, L + 1, 1, 1) - 0.5 * L
    A[..., 0] = -0.5 * phi * x1
    A[..., 1] = +0.5 * phi * x0
    return A

def sweep_box_u1(A, int_coords, L, ths, lw_tab, rng, eps=0.7, n_hits=2):
    for (x0, x1, x2, x3, mu) in int_coords:
        x = [x0, x1, x2, x3]
        st_angles = []
        for nu in range(4):
            if nu == mu: continue
            xp = x[:]; xp[mu] += 1; xn = x[:]; xn[nu] += 1
            st_angles.append(A[xp[0], xp[1], xp[2], xp[3], nu] - A[xn[0], xn[1], xn[2], xn[3], mu] - A[x[0], x[1], x[2], x[3], nu])
            xm = x[:]; xm[nu] -= 1; xpm = xp[:]; xpm[nu] -= 1
            st_angles.append(-A[xpm[0], xpm[1], xpm[2], xpm[3], nu] - A[xm[0], xm[1], xm[2], xm[3], mu] + A[xm[0], xm[1], xm[2], xm[3], nu])
        st_angles = np.array(st_angles)
        a_cur = A[x0, x1, x2, x3, mu]
        th_c = np.abs((a_cur + st_angles + math.pi) % (2.0 * math.pi) - math.pi)
        lw_c = float(np.sum(np.interp(th_c, ths, lw_tab)))
        for _ in range(n_hits):
            a_new = a_cur + rng.normal(scale=eps)
            th_n = np.abs((a_new + st_angles + math.pi) % (2.0 * math.pi) - math.pi)
            lw_n = float(np.sum(np.interp(th_n, ths, lw_tab)))
            if lw_n >= lw_c or rng.random() < math.exp(lw_n - lw_c):
                a_cur = a_new; lw_c = lw_n
        A[x0, x1, x2, x3, mu] = a_cur

print("================================================================================================================", flush=True)
print("ROUND 645a: FCRT-11b — EXACT SYMMETRIC-SANDWICH SIGMA_0-SPLIT ON 4D FLUX BOX B_L (SU(2) vs LITMUS 2 U(1) HK!)", flush=True)
print("================================================================================================================", flush=True)

rng = np.random.default_rng(202612178)

# 1. Litmus 2: U(1) HK on B_2 and B_3 at beta = 2.0!
for L_box in [2, 3]:
    mask = get_interior_mask(L_box)
    int_coords = list(zip(*np.where(mask)))
    ths_u, lw_u = build_u1_hk_table(2.0)
    ep = 1e-3
    Acl_p = build_acl_sym_u1(L_box, +ep); Acl_m = build_acl_sym_u1(L_box, -ep)
    Scl_pp = (2.0 * eval_box_SHK_u1(Acl_p, L_box, ths_u, lw_u)) / (ep * ep) / 2.0
    A = np.zeros((L_box + 1, L_box + 1, L_box + 1, L_box + 1, 4), dtype=np.float64)
    for _ in range(80): sweep_box_u1(A, int_coords, L_box, ths_u, lw_u, rng, eps=0.7, n_hits=2)
    d1_l, d2_l, de_l, do_l = [], [], [], []
    n_m = 250 if L_box == 2 else 120
    for _ in range(n_m):
        guard()
        for _ in range(2): sweep_box_u1(A, int_coords, L_box, ths_u, lw_u, rng, eps=0.7, n_hits=2)
        bS0 = eval_box_SHK_u1(A, L_box, ths_u, lw_u)
        bSp = eval_box_SHK_u1(A + Acl_p, L_box, ths_u, lw_u)
        bSm = eval_box_SHK_u1(A + Acl_m, L_box, ths_u, lw_u)
        d1 = (bSp - bSm) / (2.0 * ep); d2 = (bSp - 2.0*bS0 + bSm) / (ep*ep)
        As = A.copy(); As[..., 0] = -As[..., 0]
        d1s = (eval_box_SHK_u1(As + Acl_p, L_box, ths_u, lw_u) - eval_box_SHK_u1(As + Acl_m, L_box, ths_u, lw_u)) / (2.0 * ep)
        d1_l.append(d1); d2_l.append(d2); de_l.append(0.5*(d1+d1s)); do_l.append(0.5*(d1-d1s))
    d1_a, d2_a, de_a, do_a = map(np.array, (d1_l, d2_l, de_l, do_l))
    b_dia = float(np.mean(d2_a)) / Scl_pp; b_var = float(np.var(d1_a, ddof=1)) / Scl_pp
    b_box = b_dia - b_var
    se_box = float(np.std(d2_a - (d1_a - np.mean(d1_a))**2, ddof=1)) / (math.sqrt(n_m) * Scl_pp)
    print("LITMUS 2 U(1) HK B_%d b=2.0: b_box=%+.4f+/-%.4f (shift=%+.4f) | E[S'']=%+.4f | Var(S')=%+.4f [ODD=%+.4f, EVEN=%+.4f]" %
          (L_box, b_box, se_box, b_box - 2.0, b_dia, b_var, float(np.var(do_a, ddof=1))/Scl_pp, float(np.var(de_a, ddof=1))/Scl_pp), flush=True)

# 2. 4D Pure SU(2) Vol I HK on B_2 and B_3 with EXACT SYMMETRIC SANDWICH!
for L_box in [2, 3]:
    mask = get_interior_mask(L_box)
    int_coords = list(zip(*np.where(mask)))
    print("\n--- 4D PURE SU(2) Vol I HK SYMMETRIC SANDWICH ON B_%d (%d interior links) ---" % (L_box, len(int_coords)), flush=True)
    for beta in [1.5, 2.0, 3.0, 5.0]:
        thetas, logw, Vn, pn = build_hk_tables_exact(beta)
        ep_c = 1e-3
        bScl_p = eval_box_SHK_su2(build_vcl_sym_su2(L_box, ep_c), L_box, thetas, logw)
        Scl_pp = (2.0 * bScl_p) / (ep_c * ep_c) / beta
        U = np.zeros((L_box + 1, L_box + 1, L_box + 1, L_box + 1, 4, 4), dtype=np.float64)
        U[..., 0] = 1.0
        eps_mc = min(0.85, 1.5 / math.sqrt(beta))
        n_therm = 120 if L_box == 2 else 60
        n_meas = 350 if L_box == 2 else 150
        n_skip = 3 if L_box == 2 else 2
        for _ in range(n_therm):
            guard()
            sweep_box_su2(U, int_coords, L_box, thetas, logw, rng, eps=eps_mc, n_hits=2)
        d1_l, d2_l, de_l, do_l = [], [], [], []
        for _ in range(n_meas):
            guard()
            for _ in range(n_skip):
                sweep_box_su2(U, int_coords, L_box, thetas, logw, rng, eps=eps_mc, n_hits=2)
            d1, d2, de, do = eval_derivs_sandwich_su2(U, L_box, thetas, logw)
            d1_l.append(d1); d2_l.append(d2); de_l.append(de); do_l.append(do)
        d1_a, d2_a, de_a, do_a = map(np.array, (d1_l, d2_l, de_l, do_l))
        b_dia = float(np.mean(d2_a)) / Scl_pp
        b_var = float(np.var(d1_a, ddof=1)) / Scl_pp
        b_even_var = float(np.var(de_a, ddof=1)) / Scl_pp
        b_odd_var  = float(np.var(do_a, ddof=1)) / Scl_pp
        b_cov_eo   = 2.0 * float(np.cov(de_a, do_a, ddof=1)[0, 1]) / Scl_pp
        b_box = b_dia - b_var
        se_box = float(np.std(d2_a - (d1_a - np.mean(d1_a))**2, ddof=1)) / (math.sqrt(n_meas) * Scl_pp)
        print("  beta=%.1f: b_box=%+.4f+/-%.4f (shift=%+.4f) | E[S'']=%+.4f | Var(S')=%+.4f [ODD_para=%+.4f (%.1f%%), EVEN=%+.4f, 2Cov=%+.4f]" %
              (beta, b_box, se_box, b_box - beta, b_dia, b_var,
               b_odd_var, 100.0 * b_odd_var / max(b_var, 1e-12), b_even_var, b_cov_eo), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
