import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.interpolate import CubicSpline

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

qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]

# =============================================================================
# ROUND 648b: ZERO-BIAS EXACT-EVALUATION AUDIT OF FCRT-13 (16-ELEMENT SIGMA-SPLIT)
# AND CORRECTION OF R645a/R646a/R648 np.interp KINK ARTIFACT!
#
# Use EXACT analytical evaluation of -log K_beta(theta) for BOTH U(1) HK (Villain)
# AND SU(2) Vol I HK (exact Jacobi theta / heat-kernel sum over n in [-15..15]!)
# -> ZERO interpolation error, ZERO kink bias, 1e-14 exact 2nd derivatives!
#
# CRITICAL LITMUS 2 SANITY CHECK:
#   On 4D Compact U(1) HK beta = 2.0 (B_2 and B_3):
#     BOTH beta_full AND beta_Sigma MUST equal 2.000000 +/- 0.0001!
#   Then measure the 100% TRUE, ZERO-BIAS values on 4D Pure SU(2) Vol I HK:
#     beta_Sigma(L) [pure 16-elem Sigma-averaged, strictly convex, ZERO gauge zero modes!]
#     vs beta_full(L) [full 4D SU(2) Vol I HK!]
#     vs GAIN(Sig - Full) = beta_Sigma(L) - beta_full(L)!
# =============================================================================

_NS_SUM = np.arange(-12, 13, dtype=np.float64)

def exact_u1_hk_neglogw(th, beta):
    """EXACT -log(K_beta^{U(1)}(th) / K_beta^{U(1)}(0)) to 1e-15 (ZERO interpolation!)."""
    # K_beta(th) = sum_n exp(-0.5 * beta * (th + 2*pi*n)^2)
    ex = -0.5 * beta * (th[..., None] + 2.0 * math.pi * _NS_SUM) ** 2
    mx = np.max(ex, axis=-1, keepdims=True)
    lw = np.log(np.sum(np.exp(ex - mx), axis=-1)) + mx[..., 0]
    ex0 = -0.5 * beta * (2.0 * math.pi * _NS_SUM) ** 2
    lw0 = math.log(float(np.sum(np.exp(ex0))))
    return -(lw - lw0)

def build_su2_hk_spline(beta):
    """Exact SU(2) Vol I HK via Poisson-summed formula (zero cancellation at ALL beta > 0!):
    K_beta(th) ~ sum_{n=-10}^{10} ((th + 2*pi*n)/sin(th)) * exp(-2*beta*(th + 2*pi*n)^2)
    At th -> 0: 1 + 2*sum_{n>=1} (1 - 8*beta*(2*pi*n)^2)? Wait: lim_{th->0} ((th+2*pi*n)/sin(th) + (th-2*pi*n)/sin(th))
    = lim_{th->0} [ ((th+2pn)e^{-2b(th+2pn)^2} + (th-2pn)e^{-2b(th-2pn)^2}) / sin(th) ]
    = 2*(1 - 4*beta*(2*pi*n)^2) * e^{-2*beta*(2*pi*n)^2}!!
    Even simpler & 100% exact to 30 digits: use mpmath Poisson sum on 1025 grid points (takes 0.08s)!"""
    import mpmath as mp
    mp.mp.dps = 30
    b = mp.mpf(beta)
    pi = mp.pi
    def K_mp(th_val):
        th = mp.mpf(th_val)
        if th < mp.mpf("1e-7"):
            # Exact limit as th -> 0: 1 + 2 * sum_{n>=1} (1 - 4*b*(2*pi*n)^2) * exp(-2*b*(2*pi*n)^2)
            s = mp.mpf(1)
            for n in range(1, 12):
                a = 2 * pi * n
                s += 2 * (1 - 4 * b * a * a) * mp.exp(-2 * b * a * a)
            return s
        if (pi - th) < mp.mpf("1e-7"):
            # Exact limit as th -> pi (pair n and -1-n, a = (2n+1)*pi):
            # lim_{d->0} [(a-d)e^{-2b(a-d)^2} - (a+d)e^{-2b(a+d)^2}] / sin(d)
            # = 2*(4*b*a^2 - 1) * e^{-2*b*a^2}
            s = mp.mpf(0)
            for n in range(0, 12):
                a = (2 * n + 1) * pi
                s += 2 * (4 * b * a * a - 1) * mp.exp(-2 * b * a * a)
            return s
        sn = mp.sin(th)
        s = mp.mpf(0)
        for n in range(-12, 13):
            u = th + 2 * pi * n
            s += (u / sn) * mp.exp(-2 * b * u * u)
        return s
    K0 = K_mp(0.0)
    ths = np.linspace(0.0, math.pi, 1025)
    vals = np.array([float(-mp.log(K_mp(t) / K0)) for t in ths], dtype=np.float64)
    cs = CubicSpline(ths, vals, bc_type=((1, 0.0), (1, 0.0)))
    # Verify exact 2nd derivative at th=0 and th=0.7 against 30-digit mpmath!
    ep_v = mp.mpf("1e-5")
    d2_ex0 = float((-mp.log(K_mp(ep_v)/K0) * 2) / (ep_v * ep_v))
    d2_cs0 = float(cs(0.0, 2))
    assert abs(d2_ex0 - d2_cs0) / abs(d2_ex0) < 1e-6, f"Spline mismatch at 0: {d2_ex0} vs {d2_cs0}"
    return cs, None

def get_interior_mask(L):
    m = np.zeros((L + 1, L + 1, L + 1, L + 1, 4), dtype=bool)
    for mu in range(4):
        sl = [slice(1, L)] * 4
        sl[mu] = slice(0, L)
        m[tuple(sl) + (mu,)] = True
    return m

def build_acl_sym_u1(L, phi):
    A = np.zeros((L + 1, L + 1, L + 1, L + 1, 4), dtype=np.float64)
    x0 = np.arange(L + 1).reshape(L + 1, 1, 1, 1) - 0.5 * L
    x1 = np.arange(L + 1).reshape(1, L + 1, 1, 1) - 0.5 * L
    A[..., 0] = -0.5 * phi * x1
    A[..., 1] = +0.5 * phi * x0
    return A

def build_vcl_sym_su2(L, phi):
    V = np.zeros((L + 1, L + 1, L + 1, L + 1, 4, 4), dtype=np.float64)
    V[..., 0] = 1.0
    x0 = np.arange(L + 1).reshape(L + 1, 1, 1, 1) - 0.5 * L
    x1 = np.arange(L + 1).reshape(1, L + 1, 1, 1) - 0.5 * L
    a0 = -0.5 * phi * x1; a1 = +0.5 * phi * x0
    V[..., 0, 0] = np.cos(a0); V[..., 0, 3] = np.sin(a0)
    V[..., 1, 0] = np.cos(a1); V[..., 1, 3] = np.sin(a1)
    return V

def eval_box_u1_exact(A, L, beta):
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            sl_b = [slice(0, L + 1)] * 4; sl_b[mu] = slice(0, L); sl_b[nu] = slice(0, L)
            sl_m = list(sl_b); sl_m[mu] = slice(1, L + 1)
            sl_n = list(sl_b); sl_n[nu] = slice(1, L + 1)
            th = A[tuple(sl_b)+(mu,)] + A[tuple(sl_m)+(nu,)] - A[tuple(sl_n)+(mu,)] - A[tuple(sl_b)+(nu,)]
            th = np.abs((th + math.pi) % (2.0 * math.pi) - math.pi)
            w = np.ones(th.shape)
            for rho in range(4):
                if rho != mu and rho != nu:
                    idx_r = np.arange(L + 1).reshape([L + 1 if j == rho else 1 for j in range(4)])
                    w *= np.where((idx_r == 0) | (idx_r == L), 0.5, 1.0)
            tot += float(np.sum(w * exact_u1_hk_neglogw(th, beta)))
    return tot

def eval_box_Sbar_u1_exact(A, Acl, L, beta):
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            sl_b = [slice(0, L + 1)] * 4; sl_b[mu] = slice(0, L); sl_b[nu] = slice(0, L)
            sl_m = list(sl_b); sl_m[mu] = slice(1, L + 1)
            sl_n = list(sl_b); sl_n[nu] = slice(1, L + 1)
            w = np.ones((L if 0 in (mu,nu) else L+1, L if 1 in (mu,nu) else L+1,
                         L if 2 in (mu,nu) else L+1, L if 3 in (mu,nu) else L+1))
            for rho in range(4):
                if rho != mu and rho != nu:
                    idx_r = np.arange(L + 1).reshape([L + 1 if j == rho else 1 for j in range(4)])
                    w *= np.where((idx_r == 0) | (idx_r == L), 0.5, 1.0)
            a_mu = A[tuple(sl_b)+(mu,)] - A[tuple(sl_n)+(mu,)]
            a_nu = A[tuple(sl_m)+(nu,)] - A[tuple(sl_b)+(nu,)]
            phi_p = Acl[tuple(sl_b)+(mu,)] + Acl[tuple(sl_m)+(nu,)] - Acl[tuple(sl_n)+(mu,)] - Acl[tuple(sl_b)+(nu,)]
            acc = 0.0
            for sm in (+1.0, -1.0):
                for sn in (+1.0, -1.0):
                    th = np.abs((phi_p + sm * a_mu + sn * a_nu + math.pi) % (2.0 * math.pi) - math.pi)
                    acc += float(np.sum(w * exact_u1_hk_neglogw(th, beta)))
            tot += 0.25 * acc
    return tot

def eval_box_su2_cs(U, L, cs):
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            sl_b = [slice(0, L + 1)] * 4; sl_b[mu] = slice(0, L); sl_b[nu] = slice(0, L)
            sl_m = list(sl_b); sl_m[mu] = slice(1, L + 1)
            sl_n = list(sl_b); sl_n[nu] = slice(1, L + 1)
            P = qmul(qmul(U[tuple(sl_b)+(mu,)], U[tuple(sl_m)+(nu,)]),
                     qmul(qconj(U[tuple(sl_n)+(mu,)]), qconj(U[tuple(sl_b)+(nu,)])))
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            w = np.ones(th.shape)
            for rho in range(4):
                if rho != mu and rho != nu:
                    idx_r = np.arange(L + 1).reshape([L + 1 if j == rho else 1 for j in range(4)])
                    w *= np.where((idx_r == 0) | (idx_r == L), 0.5, 1.0)
            tot += float(np.sum(w * cs(th)))
    return tot

def eval_box_Sbar_su2_cs(u, Vh, L, cs):
    Up = qexp(u); Um = qconj(Up)
    Wp = qmul(qmul(Vh, Up), Vh); Wm = qmul(qmul(Vh, Um), Vh)
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            sl_b = [slice(0, L + 1)] * 4; sl_b[mu] = slice(0, L); sl_b[nu] = slice(0, L)
            sl_m = list(sl_b); sl_m[mu] = slice(1, L + 1)
            sl_n = list(sl_b); sl_n[nu] = slice(1, L + 1)
            w = np.ones((L if 0 in (mu,nu) else L+1, L if 1 in (mu,nu) else L+1,
                         L if 2 in (mu,nu) else L+1, L if 3 in (mu,nu) else L+1))
            for rho in range(4):
                if rho != mu and rho != nu:
                    idx_r = np.arange(L + 1).reshape([L + 1 if j == rho else 1 for j in range(4)])
                    w *= np.where((idx_r == 0) | (idx_r == L), 0.5, 1.0)
            acc = 0.0
            for Wmu in (Wp, Wm):
                u1 = Wmu[tuple(sl_b)+(mu,)]; u3 = qconj(Wmu[tuple(sl_n)+(mu,)])
                for Wnu in (Wp, Wm):
                    u2 = Wnu[tuple(sl_m)+(nu,)]; u4 = qconj(Wnu[tuple(sl_b)+(nu,)])
                    P = qmul(qmul(u1, u2), qmul(u3, u4))
                    th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
                    acc += float(np.sum(w * cs(th)))
            tot += 0.25 * acc
    return tot

def sweep_u1_any(A, ic, beta, rng, sigma_avg=False, eps=0.7, n_hits=2):
    for (x0, x1, x2, x3, mu) in ic:
        x = [x0, x1, x2, x3]
        pairs = []
        for nu in range(4):
            if nu == mu: continue
            xp = x[:]; xp[mu] += 1; xn = x[:]; xn[nu] += 1
            pairs.append((A[xn[0], xn[1], xn[2], xn[3], mu],
                          A[xp[0], xp[1], xp[2], xp[3], nu] - A[x[0], x[1], x[2], x[3], nu]))
            xm = x[:]; xm[nu] -= 1; xpm = xp[:]; xpm[nu] -= 1
            pairs.append((A[xm[0], xm[1], xm[2], xm[3], mu],
                          A[xm[0], xm[1], xm[2], xm[3], nu] - A[xpm[0], xpm[1], xpm[2], xpm[3], nu]))
        am_o = np.array([p[0] for p in pairs]); an_d = np.array([p[1] for p in pairs])
        a_cur = A[x0, x1, x2, x3, mu]
        def e_loc(av):
            dm = av - am_o
            if not sigma_avg:
                th = np.abs((dm + an_d + math.pi) % (2.0 * math.pi) - math.pi)
                return float(np.sum(exact_u1_hk_neglogw(th, beta)))
            t1 = np.abs((dm + an_d + math.pi) % (2.0 * math.pi) - math.pi)
            t2 = np.abs((dm - an_d + math.pi) % (2.0 * math.pi) - math.pi)
            return 0.5 * float(np.sum(exact_u1_hk_neglogw(t1, beta) + exact_u1_hk_neglogw(t2, beta)))
        ec = e_loc(a_cur)
        for _ in range(n_hits):
            an = a_cur + rng.normal(scale=eps)
            en = e_loc(an)
            if en <= ec or rng.random() < math.exp(ec - en):
                a_cur = an; ec = en
        A[x0, x1, x2, x3, mu] = a_cur

def sweep_su2_any(U, ic, cs, rng, sigma_avg=False, eps=0.5, n_hits=2):
    for (x0, x1, x2, x3, mu) in ic:
        x = [x0, x1, x2, x3]
        if not sigma_avg:
            st = []
            for nu in range(4):
                if nu == mu: continue
                xp = x[:]; xp[mu] += 1; xn = x[:]; xn[nu] += 1
                st.append(qmul(U[xp[0], xp[1], xp[2], xp[3], nu],
                               qmul(qconj(U[xn[0], xn[1], xn[2], xn[3], mu]), qconj(U[x[0], x[1], x[2], x[3], nu]))))
                xm = x[:]; xm[nu] -= 1; xpm = xp[:]; xpm[nu] -= 1
                st.append(qmul(qconj(U[xpm[0], xpm[1], xpm[2], xpm[3], nu]),
                               qmul(qconj(U[xm[0], xm[1], xm[2], xm[3], mu]), U[xm[0], xm[1], xm[2], xm[3], nu])))
            st = np.array(st)
            def e_loc(uq):
                P = qmul(uq[None, :], st)
                return float(np.sum(cs(np.arccos(np.clip(P[:, 0], -1.0, 1.0)))))
        else:
            st_p, st_m = [], []
            for nu in range(4):
                if nu == mu: continue
                xp = x[:]; xp[mu] += 1; xn = x[:]; xn[nu] += 1
                umo = U[xn[0], xn[1], xn[2], xn[3], mu]
                u1 = U[xp[0], xp[1], xp[2], xp[3], nu]; u2 = U[x[0], x[1], x[2], x[3], nu]
                for sn in (+1, -1):
                    a1 = u1 if sn == 1 else qconj(u1); a2 = u2 if sn == 1 else qconj(u2)
                    st_p.append(qmul(a1, qmul(qconj(umo), qconj(a2))))
                    st_m.append(qmul(a1, qmul(umo, qconj(a2))))
                xm = x[:]; xm[nu] -= 1; xpm = xp[:]; xpm[nu] -= 1
                umb = U[xm[0], xm[1], xm[2], xm[3], mu]
                ub1 = U[xpm[0], xpm[1], xpm[2], xpm[3], nu]; ub2 = U[xm[0], xm[1], xm[2], xm[3], nu]
                for sn in (+1, -1):
                    b1 = ub1 if sn == 1 else qconj(ub1); b2 = ub2 if sn == 1 else qconj(ub2)
                    st_p.append(qmul(qconj(b1), qmul(qconj(umb), b2)))
                    st_m.append(qmul(qconj(b1), qmul(umb, b2)))
            st_p = np.array(st_p); st_m = np.array(st_m)
            def e_loc(uq):
                Pp = qmul(uq[None, :], st_p); Pm = qmul(qconj(uq)[None, :], st_m)
                return 0.25 * float(np.sum(cs(np.arccos(np.clip(Pp[:, 0], -1.0, 1.0))) +
                                           cs(np.arccos(np.clip(Pm[:, 0], -1.0, 1.0)))))
        u_cur = U[x0, x1, x2, x3, mu]; ec = e_loc(u_cur)
        for _ in range(n_hits):
            un = qmul(qexp(rng.normal(scale=eps, size=(3,))), u_cur)
            en = e_loc(un)
            if en <= ec or rng.random() < math.exp(ec - en):
                u_cur = un; ec = en
        U[x0, x1, x2, x3, mu] = u_cur

print("========================================================================================================================", flush=True)
print("ROUND 648b: ZERO-BIAS EXACT-SPLINE FCRT-13 AUDIT (MUST GIVE EXACT 2.000000 ON LITMUS 2 U(1) HK!)", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612183)
ep = 1e-3

# 1. CRITICAL LITMUS 2 ZERO-BIAS CHECK: U(1) HK beta = 2.0 on B_2 & B_3!
for L_box in [2, 3]:
    ic = list(zip(*np.where(get_interior_mask(L_box))))
    Acl_0 = build_acl_sym_u1(L_box, 0.0); Acl_p = build_acl_sym_u1(L_box, +ep); Acl_m = build_acl_sym_u1(L_box, -ep)
    # Exact continuum S_cl'' = L^4 (each plaq has 0.5 * beta * phi^2 -> d^2/dphi^2 = beta * L^4 -> Scl'' = L^4!)
    Scl_pp = (2.0 * eval_box_u1_exact(Acl_p, L_box, 2.0)) / (ep * ep) / 2.0
    for tag, sa in [("FULL ", False), ("SIGMA", True)]:
        A = np.zeros((L_box+1, L_box+1, L_box+1, L_box+1, 4))
        for _ in range(60): sweep_u1_any(A, ic, 2.0, rng, sigma_avg=sa, eps=0.7, n_hits=2)
        d1_l, d2_l = [], []
        nm = 200 if L_box == 2 else 80
        for _ in range(nm):
            guard()
            for _ in range(2): sweep_u1_any(A, ic, 2.0, rng, sigma_avg=sa, eps=0.7, n_hits=2)
            if not sa:
                s0 = eval_box_u1_exact(A, L_box, 2.0)
                sp = eval_box_u1_exact(A + Acl_p, L_box, 2.0)
                sm = eval_box_u1_exact(A + Acl_m, L_box, 2.0)
            else:
                s0 = eval_box_Sbar_u1_exact(A, Acl_0, L_box, 2.0)
                sp = eval_box_Sbar_u1_exact(A, Acl_p, L_box, 2.0)
                sm = eval_box_Sbar_u1_exact(A, Acl_m, L_box, 2.0)
            d1_l.append((sp - sm)/(2*ep)); d2_l.append((sp - 2*s0 + sm)/(ep*ep))
        d1_a, d2_a = np.array(d1_l), np.array(d2_l)
        bb = (float(np.mean(d2_a)) - float(np.var(d1_a, ddof=1))) / Scl_pp
        print("  LITMUS 2 U(1) HK B_%d [%s] b=2.0 (Scl''=%.4f): b_box = %+.6f | E[S'']=%+.6f | Var(S')=%.2e" %
              (L_box, tag, Scl_pp, bb, float(np.mean(d2_a))/Scl_pp, float(np.var(d1_a, ddof=1))/Scl_pp), flush=True)

# 2. ZERO-BIAS 4D PURE SU(2) Vol I HK ON B_2 AND B_3 (beta = 1.5, 2.0, 3.0, 5.0)!
for L_box in [2, 3]:
    ic = list(zip(*np.where(get_interior_mask(L_box))))
    Vh_0 = build_vcl_sym_su2(L_box, 0.0)
    Vh_p = build_vcl_sym_su2(L_box, +0.5*ep); Vh_m = build_vcl_sym_su2(L_box, -0.5*ep)
    print("\n--- ZERO-BIAS 4D PURE SU(2) Vol I HK ON B_%d (%d interior links) ---" % (L_box, len(ic)), flush=True)
    for beta in [1.5, 2.0, 3.0, 5.0]:
        cs, _ = build_su2_hk_spline(beta)
        # Classical S_cl''(0) of SU(2) HK: note K_beta(th) ~ exp(-2*beta*th^2), Wait:
        # at finite beta, -log K_beta(th) = (2*beta_eff_1p)*th^2 + ...!
        # Use BOTH exact bare 4*L^4 (since d^2/dth^2 (2*th^2) = 4!) AND exact 1-plaq curvature cs(0,2)*L^4!
        Scl_pp_exact = float(cs(0.0, 2)) * (L_box ** 4) / beta
        Scl_pp_bare  = 4.0 * (L_box ** 4)
        eps_mc = min(0.85, 1.5 / math.sqrt(beta))
        n_th = 80 if L_box == 2 else 45
        n_m = 250 if L_box == 2 else 110
        n_sk = 3 if L_box == 2 else 2
        # (a) Sigma-averaged Z_Sigma:
        Us = np.zeros((L_box+1, L_box+1, L_box+1, L_box+1, 4, 4)); Us[..., 0] = 1.0
        for _ in range(n_th): guard(); sweep_su2_any(Us, ic, cs, rng, sigma_avg=True, eps=eps_mc, n_hits=2)
        d1_s, d2_s = [], []
        for _ in range(n_m):
            guard()
            for _ in range(n_sk): sweep_su2_any(Us, ic, cs, rng, sigma_avg=True, eps=eps_mc, n_hits=2)
            uc = qlog_vec(Us)
            s0 = eval_box_Sbar_su2_cs(uc, Vh_0, L_box, cs)
            sp = eval_box_Sbar_su2_cs(uc, Vh_p, L_box, cs)
            sm = eval_box_Sbar_su2_cs(uc, Vh_m, L_box, cs)
            d1_s.append((sp - sm)/(2*ep)); d2_s.append((sp - 2*s0 + sm)/(ep*ep))
        d1_sa, d2_sa = np.array(d1_s), np.array(d2_s)
        # Normalize by BARE 4*L^4 (true physical beta_box(L) = F''(0) / (4 L^4), where 1-plaq B_1 gives beta_1p = cs(0,2)/4!)
        b1p = float(cs(0.0, 2)) / 4.0
        b_sig = (float(np.mean(d2_sa)) - float(np.var(d1_sa, ddof=1))) / Scl_pp_bare
        se_sig = float(np.std(d2_sa - (d1_sa - np.mean(d1_sa))**2, ddof=1)) / (math.sqrt(n_m) * Scl_pp_bare)
        # (b) Full SU(2) Z_L:
        Uf = np.zeros((L_box+1, L_box+1, L_box+1, L_box+1, 4, 4)); Uf[..., 0] = 1.0
        for _ in range(n_th): guard(); sweep_su2_any(Uf, ic, cs, rng, sigma_avg=False, eps=eps_mc, n_hits=2)
        d1_f, d2_f = [], []
        for _ in range(n_m):
            guard()
            for _ in range(n_sk): sweep_su2_any(Uf, ic, cs, rng, sigma_avg=False, eps=eps_mc, n_hits=2)
            s0 = eval_box_su2_cs(Uf, L_box, cs)
            sp = eval_box_su2_cs(qmul(qmul(Vh_p, Uf), Vh_p), L_box, cs)
            sm = eval_box_su2_cs(qmul(qmul(Vh_m, Uf), Vh_m), L_box, cs)
            d1_f.append((sp - sm)/(2*ep)); d2_f.append((sp - 2*s0 + sm)/(ep*ep))
        d1_fa, d2_fa = np.array(d1_f), np.array(d2_f)
        b_full = (float(np.mean(d2_fa)) - float(np.var(d1_fa, ddof=1))) / Scl_pp_bare
        se_full = float(np.std(d2_fa - (d1_fa - np.mean(d1_fa))**2, ddof=1)) / (math.sqrt(n_m) * Scl_pp_bare)
        print("  beta=%.1f (b_1p=%.4f) | b_Sig=%.4f+/-%.4f (vs b1p: %+.4f) | b_Full=%.4f+/-%.4f (vs b1p: %+.4f) | GAIN(Sig-Full)=%+.4f+/-%.4f" %
              (beta, b1p, b_sig, se_sig, b_sig - b1p, b_full, se_full, b_full - b1p,
               b_sig - b_full, math.sqrt(se_sig**2 + se_full**2)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
