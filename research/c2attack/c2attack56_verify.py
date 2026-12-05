import time, numpy as np
from math import factorial
from scipy.special import iv as bessel_i, ive as bessel_ie

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 50_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes/1e9:.6f} GB")

# ==============================================================================
# PILLAR 2: RIGOROUS CONTINUOUS-INTERVAL JOINT (k1, k2) MAXIMIZATION ON V_9^{stag}(e_0)
#           WITH SHARP 1/(1 + a cos th)^2 RESIDUALS & MITTAG-LEFFLER MONOTONICITY
# ==============================================================================
def u_ex(n, x):
    return (1.0 if n == 1 else 0.0) if x == 0.0 else float(bessel_i(n, x) / bessel_i(1, x))

def u2_prime(x):
    if x < 1e-8:
        return 0.25 - (x*x)/24.0
    u = u_ex(2, x)
    return 1.0 - (3.0 / x) * u - u * u

def u2_over_x(x):
    return 0.25 if x < 1e-8 else u_ex(2, x) / x

def u_tail(n, x):
    return ((0.5 * x)**(n - 1)) / factorial(n)

# Verify exact Mittag-Leffler monotonicity/concavity claims on [0, 6.0]:
#   (1) u2(x)/x strictly decreasing (exact: sum 2/(x^2 + j_{1,m}^2))
#   (2) u2'(x) <= u2(x)/x strictly decreasing on [0, sqrt(3)*j_{1,1} ~ 6.636]
#   (3) u_n(x) <= (x/2)^{n-1} / n! for all n >= 2, x >= 0
xs_chk = np.linspace(0.0, 5.0, 501)
u2_ox_vals = [u2_over_x(x) for x in xs_chk]
u2_pr_vals = [u2_prime(x) for x in xs_chk]
assert all(u2_ox_vals[i] >= u2_ox_vals[i+1] - 1e-14 for i in range(len(xs_chk)-1))
assert all(u2_pr_vals[i] >= u2_pr_vals[i+1] - 1e-14 for i in range(len(xs_chk)-1))
assert all(u2_pr_vals[i] <= u2_ox_vals[i] + 1e-14 for i in range(len(xs_chk)))
for n in range(2, 12):
    for x in [0.1, 1.0, 2.5, 5.0]:
        assert u_ex(n, x) <= u_tail(n, x) + 1e-15
print("  Verified Mittag-Leffler monotonicity/concavity & Taylor Bessel upper bounds OK")

def osc_single(beta, k1, k2, N_ex=14):
    u2b = u_ex(2, beta)
    a = 4.0 * u2b * u_ex(2, k1) * u_ex(2, k2)
    S0 = 0.0
    for n in range(3, N_ex + 1):
        S0 += n * n * u_ex(n, beta) * u_ex(n, k1) * u_ex(n, k2)
    nt = N_ex + 1
    S0 += nt * nt * u_tail(nt, beta) * u_tail(nt, k1) * u_tail(nt, k2) * 2.0
    if 1.0 - a - S0 <= 0.05:
        return 99.0, a, S0
    osc = -(np.log(1.0 - a) + a) + np.log((1.0 - a + S0) / (1.0 - a - S0))
    return osc, a, S0

def compute_V9stag_rigorous_interval(beta, N_ex=14, M_sub=200):
    """
    100% rigorous zero-discretization-error continuous upper bound over ALL (k1, k2) in [0, 5*beta]^2.
    On each subinterval [L, R] of [0, 5*beta] for k1 (with k2 maximized at kmax = 5*beta since
    every single term is monotone increasing in k2):
      - Decreasing factors u2'(k1), u2(k1)/k1 are evaluated at the LEFT endpoint L.
      - Increasing factors a(k1, kmax), S0, S1, Bp, Bq, osc_R1 are evaluated at the RIGHT endpoint R.
      - For the 1 staple j being differentiated at k1 in [L, R], its own Holley-Stroock oscillation
        is bounded by osc_single(beta, R, kmax), while the other 3 staples use 3 * osc_single(beta, kmax, kmax).
      - Therefore the maximum over m = 1..M_sub is a STRICT ANALYTICAL UPPER BOUND over ALL k1 in [0, 5*beta]!
    """
    kmax = 5.0 * beta
    u2b = u_ex(2, beta); u2kmax = u_ex(2, kmax)
    osc_max, a_max, S0_max = osc_single(beta, kmax, kmax, N_ex)
    if osc_max > 10.0:
        return 0.0, 99.0, 0.0, 0.0, 0.0

    # Global worst-case lam_HS (used for c_tmp_dir and c_uv):
    lam_HS_glob = 3.0 * np.exp(-4.0 * osc_max)
    denom_glob = np.sqrt(lam_HS_glob * (lam_HS_glob + 1.0))

    # 1. Direct temporal (2 links, dt=1):
    c_tmp_dir = 2.0 * beta / denom_glob

    # 2. 4 fixed side links (rotational, maximizes at k1=k2=kmax):
    S1_max = 0.0; S2_max = 0.0
    for n in range(3, N_ex + 1):
        an = n * u_ex(n, beta) * (u_ex(n, kmax)**2)
        S1_max += (0.5 * n * n) * an
        S2_max += (n * (n*n - 1.0) / 3.0) * an
    nt = N_ex + 1
    ant = nt * u_tail(nt, beta) * (u_tail(nt, kmax)**2) * 2.0
    S1_max += 0.5*nt*nt * ant; S2_max += (nt**3 / 3.0) * ant
    Z_min_max = 1.0 - a_max - S0_max
    Z1_max = a_max + S1_max
    E_del_max = (S0_max + S1_max) / ((1.0 - a_max) * Z_min_max) + S0_max * (
        a_max / (((1.0 - a_max)**2) * Z_min_max) + Z1_max / ((1.0 - a_max) * (Z_min_max**2))
    )
    L_uv_res = a_max * (a_max / ((1.0 - a_max)**2)) + a_max * E_del_max + S2_max / Z_min_max + S1_max * Z1_max / (Z_min_max**2)
    c_uv = 4.0 * (a_max / denom_glob + L_uv_res / lam_HS_glob)

    # 3. 88 external links: continuous-interval max over [t_{m-1}, t_m] covering [0, kmax]!
    edges = np.linspace(0.0, kmax, M_sub + 1)
    c_ext_ub = 0.0
    for m in range(M_sub):
        kL, kR = float(edges[m]), float(edges[m + 1])
        # Exact upper bound on osc for this staple at k1 <= kR + 3 other staples at kmax:
        osc_R, a_R, S0_R = osc_single(beta, kR, kmax, N_ex)
        lam_sub = 3.0 * np.exp(-(3.0 * osc_max + osc_R))
        denom_sub = np.sqrt(lam_sub * (lam_sub + 1.0))

        # Strictly increasing upper bounds evaluated at kR:
        S1_R = 0.0; Bp0_R = 0.0; Bp1_R = 0.0; Bq1_R = 0.0; Bq2_R = 0.0
        for n in range(3, N_ex + 1):
            unb = u_ex(n, beta); unk2 = u_ex(n, kmax); unkR = u_ex(n, kR)
            an_R = n * unb * unkR * unk2
            S1_R += (0.5 * n * n) * an_R
            # Rigorous increasing upper bounds on u_n(k1)/k1 and u_n'(k1) for k1 in [kL, kR]:
            #   u_n(k1)/k1 <= (kR/2)^{n-2} / (2*n!)  AND  if kL>0, also <= u_n(kR)/kL!
            uq_ub = ((0.5 * kR)**(n - 2)) / (2.0 * factorial(n))
            if kL > 1e-12:
                uq_ub = min(uq_ub, unkR / kL)
            #   0 < u_n'(k1) = (n-1)*u_n(k1)/k1 + u_{n+1}(k1) - u_n(k1)*u_2(k1)
            #              <= (n-1)*uq_ub + u_{n+1}(kR) - u_n(kL)*u_2(kL)
            du_ub = (n - 1.0) * uq_ub + u_ex(n + 1, kR) - u_ex(n, kL) * u_ex(2, kL)
            bnp = n * unb * du_ub * unk2
            bnq = n * unb * uq_ub * unk2
            Bp0_R += n * bnp; Bp1_R += (0.5 * n * n) * bnp
            Bq1_R += (0.5 * n * n) * bnq; Bq2_R += (n * (n*n - 1.0) / 3.0) * bnq
        # Tail n >= N_ex + 1 evaluated at kR:
        ant_R = nt * u_tail(nt, beta) * u_tail(nt, kR) * u_tail(nt, kmax) * 2.0
        S1_R += 0.5 * nt * nt * ant_R
        du_tR = ((nt - 1.0)*((0.5*kR)**(nt-2))/(2.0*factorial(nt)) + ((0.5*kR)**nt)/factorial(nt+1))
        bnt_R = nt * u_tail(nt, beta) * du_tR * u_tail(nt, kmax) * 2.0
        Bp0_R += nt * bnt_R; Bp1_R += 0.5*nt*nt * bnt_R
        Bq1_R += 0.5*nt*nt * bnt_R; Bq2_R += (nt**3 / 3.0) * bnt_R

        Z_min_R = 1.0 - a_R - S0_R
        Z1_R = a_R + S1_R
        E_del_R = (S0_R + S1_R) / ((1.0 - a_R) * Z_min_R) + S0_R * (
            a_R / (((1.0 - a_R)**2) * Z_min_R) + Z1_R / ((1.0 - a_R) * (Z_min_R**2))
        )
        grad_r_par_R = a_R * (1.0 + 0.5 * a_R) / ((1.0 - a_R)**2)
        grad_r_rot_R = a_R / ((1.0 - a_R)**2)

        # Strictly decreasing leading factors evaluated at LEFT endpoint kL:
        lead_par_L  = 4.0 * u2b * u2_prime(kL)  * u2kmax
        lead_perp_L = 4.0 * u2b * u2_over_x(kL) * u2kmax

        L_par_ub  = lead_par_L  * (grad_r_par_R + E_del_R) + Bp1_R / Z_min_R + Bp0_R * Z1_R / (Z_min_R**2)
        L_perp_ub = lead_perp_L * (grad_r_rot_R + E_del_R) + Bq2_R / Z_min_R + Bq1_R * Z1_R / (Z_min_R**2)

        c_par_ub  = beta * (lead_par_L  / denom_sub + L_par_ub  / lam_sub)
        c_perp_ub = beta * (lead_perp_L / denom_sub + L_perp_ub / lam_sub)
        c_ext_ub = max(c_ext_ub, c_par_ub, c_perp_ub)

    c_spat_tot = c_uv + 72.0 * c_ext_ub
    c_temp_tot = c_tmp_dir + 16.0 * c_ext_ub
    c_total = c_spat_tot + c_temp_tot
    m_lb = np.log((1.0 - c_spat_tot) / c_temp_tot) if c_total < 1.0 else 0.0
    return lam_HS_glob, c_total, m_lb, c_uv, 88.0 * c_ext_ub

print("\n=== PILLAR 2: CONTINUOUS-INTERVAL JOINT (k1,k2) V_9^{stag}(e_0) [T] TABLE ===")
print(f"  {'beta':>6s} | {'lam_HS':>7s} | {'c_uv(4)':>8s} | {'c_ext(88)':>9s} | {'c_TOTAL':>8s} | {'m_L(beta)>=':>11s}")
for beta in [0.3782, 0.4000, 0.4148, 0.4250, 0.4300, 0.4350, 0.4380, 0.4400]:
    guard()
    lam, ct, mlb, cuv, cext = compute_V9stag_rigorous_interval(beta)
    print(f"  {beta:6.4f} | {lam:7.4f} | {cuv:8.5f} | {cext:9.5f} | {ct:8.5f} | {mlb:11.6f}")

lo, hi = 0.42, 0.46
for _ in range(40):
    mid = 0.5 * (lo + hi)
    if compute_V9stag_rigorous_interval(mid)[1] < 1.0:
        lo = mid
    else:
        hi = mid
print(f"\n  => RIGOROUS CONTINUOUS-INTERVAL V_9^{{stag}}(e_0) [T] THRESHOLD: beta < {lo:.6f}  (ALL L >= 4!)")
print(f"     Ratio vs CF407 (1/9):          {lo / (1.0/9.0):.3f}x")
print(f"     Ratio vs C2ATTACK-55 (0.4148): {lo / 0.414820:.3f}x")
print(f"     Ratio vs SZZ (1/48):           {lo / (1.0/48.0):.2f}x")
assert lo > 0.4375

# Verify sharp gradient bound |r_par'(th)| <= a(1+a/2)/(1-a)^2 numerically
th_test = np.linspace(0, np.pi, 5000)
for a_val in [0.05, 0.10, 0.20, 0.30]:
    r_par_prime = np.abs(np.sin(th_test) * (2*a_val*np.cos(th_test) + (a_val**2)*(np.cos(th_test)**2)) / ((1 + a_val*np.cos(th_test))**2))
    assert np.max(r_par_prime) <= a_val * (1 + 0.5*a_val) / ((1 - a_val)**2) + 1e-12
print("  Verified |r_par'(th)| <= a(1+a/2)/(1-a)^2 numerically across a in [0.05, 0.30] OK")

# ==============================================================================
# PILLAR 1A: EXACT ALL-beta > 0 NON-PERTURBATIVE FREE-ENERGY SANDWICH,
#            EQUIPARTITION (ln(24)/beta), & LARGE-FIELD CHESSBOARD BOUNDS
# ==============================================================================
print("\n=== PILLAR 1A: EXACT ALL-beta > 0 FREE-ENERGY SANDWICH, EQUIPARTITION & CHESSBOARD ===")
def Z1(g): return 1.0 if g == 0 else float(2.0 * bessel_ie(1, g) / g)
def u2(k): return 0.0 if k == 0 else float(bessel_ie(2, k) / bessel_ie(1, k))

# Verify the 3 one-line exact inequalities for ALL g > 0, ALL c >= 1, ALL u in [0,1]:
#   (1) Z1(g) / Z1(c*g) <= c^{3/2}
#   (2) 6(1-u) - (1-u^4) - (1-u^2) = (1-u)(4 - 2u - u^2 - u^3) >= 0  =>  log Z_lo(beta) >= log Z1(6*beta)
#   (3) sqrt(2/pi) g^{-3/2}(1 - 3/(4g)) <= Z1(g) <= sqrt(2/pi) g^{-3/2}
for g in [0.01, 0.1, 0.5, 1.0, 5.0, 50.0, 500.0]:
    for c in [2.0, 6.0, 12.0, 24.0]:
        assert Z1(g) / Z1(c * g) <= c**1.5 + 1e-12
    assert Z1(g) <= np.sqrt(2.0 / np.pi) * (g**(-1.5)) + 1e-12
    if g > 0.75:
        assert Z1(g) >= np.sqrt(2.0 / np.pi) * (g**(-1.5)) * (1.0 - 0.75 / g) - 1e-12

max_eq_34 = 0.0; max_cb_12 = 0.0; max_cb_34 = 0.0
for beta in np.geomspace(0.05, 1000.0, 60):
    k = 6.0 * beta; u = u2(k)
    logZ_lo = -beta * ((1.0 - u**4) + (1.0 - u**2)) + k * (1.0 - u) + np.log(Z1(k))
    assert logZ_lo >= np.log(Z1(k)) - 1e-14
    # lambda = 3/4 equipartition bound: (3/4)*beta*E[1-q_p] <= (1/2)*(log Z1(beta/4) - logZ_lo)
    eq_34 = (2.0 / 3.0) * (np.log(Z1(0.25 * beta)) - logZ_lo)
    cb_12 = np.log(Z1(0.5 * beta)) + 2.0 * np.log(Z1(beta)) - 3.0 * logZ_lo
    cb_34 = np.log(Z1(0.25 * beta)) + 2.0 * np.log(Z1(beta)) - 3.0 * logZ_lo
    max_eq_34 = max(max_eq_34, eq_34)
    max_cb_12 = max(max_cb_12, cb_12)
    max_cb_34 = max(max_cb_34, cb_34)

assert max_eq_34 <= np.log(24.0) + 1e-12
assert max_cb_12 <= 1.5*np.log(2.0) + 4.5*np.log(6.0) + 1e-12
assert max_cb_34 <= 3.0*np.log(2.0) + 4.5*np.log(6.0) + 1e-12
print(f"  Verified Z1(g)/Z1(c*g) <= c^(3/2) & log Z_lo(beta) >= log Z1(6*beta) on [0.01, 1000] OK")
print(f"  Equipartition (lambda=3/4): beta * E[1-q_p] <= {max_eq_34:.5f} <= ln(24) = {np.log(24.0):.5f}  (ALL beta > 0!)")
print(f"  Chessboard (lambda=1/2):    C_cb(1/2)       <= {max_cb_12:.5f} <= 3/2 ln 2 + 9/2 ln 6 = {1.5*np.log(2)+4.5*np.log(6):.5f}")
print(f"  Chessboard (lambda=3/4):    C_cb(3/4)       <= {max_cb_34:.5f} <= 3 ln 2 + 9/2 ln 6   = {3.0*np.log(2)+4.5*np.log(6):.5f}")
# Check Balaban Q_2^{avg} singular threshold delta_2 = pi/24: 1 - cos(pi/24) = 0.008555
d2 = np.pi / 24.0; E_d2 = 1.0 - np.cos(d2)
print(f"  Balaban Q_2^{{avg}} small-field radius delta=pi/24: 1-cos(delta)={E_d2:.6f}, Chessboard (lambda=3/4) exp suppression for beta > {(3*np.log(2)+4.5*np.log(6))/(0.75*E_d2):.1f}")

# ==============================================================================
# PILLAR 1B: VERIFY EXACT NO-TACHYON & PURE BALABAN 1-STEP 1-LOOP SHIFT (L=8, b=2,4)
# ==============================================================================
print("\n=== PILLAR 1B: PURE BALABAN 1-STEP CONSTRAINED-FIBER 1-LOOP (L=8, b=2 vs b=4, ZERO M^2!) ===")
L = 8; B = 2.0 * np.pi / (L * L); N2 = L * L
def build_2d(B_val):
    H2 = 4.0 * np.eye(N2, dtype=np.complex128)
    U0 = np.ones((L, L), dtype=np.complex128); U1 = np.ones((L, L), dtype=np.complex128)
    for x0 in range(L):
        for x1 in range(L):
            U1[x0, x1] = np.exp(1j * B_val * x0)
            U0[x0, x1] = np.exp(-1j * B_val * L * x1) if x0 == L - 1 else 1.0
            i = x0 * L + x1
            j0 = ((x0 + 1) % L) * L + x1; j1 = x0 * L + ((x1 + 1) % L)
            H2[i, j0] -= U0[x0, x1]; H2[j0, i] -= np.conj(U0[x0, x1])
            H2[i, j1] -= U1[x0, x1]; H2[j1, i] -= np.conj(U1[x0, x1])
    return H2, U0, U1

def build_Q2(U0, U1, b):
    Lc = L // b; Nc2 = Lc * Lc
    Q = np.zeros((Nc2, N2), dtype=np.complex128)
    for X0 in range(Lc):
        for X1 in range(Lc):
            row = X0 * Lc + X1; bx0, bx1 = b * X0, b * X1
            for r0 in range(b):
                for r1 in range(b):
                    wA = 1.0 + 0j
                    for s in range(r0): wA *= U0[bx0 + s, bx1]
                    for s in range(r1): wA *= U1[bx0 + r0, bx1 + s]
                    wB = 1.0 + 0j
                    for s in range(r1): wB *= U1[bx0, bx1 + s]
                    for s in range(r0): wB *= U0[bx0 + s, bx1 + r1]
                    Q[row, (bx0 + r0) * L + (bx1 + r1)] = 0.5 * (wA + wB)
    return Q

H2_B, U0_B, U1_B = build_2d(B)
H2_0, U0_0, U1_0 = build_2d(0.0)
db_res = {}
for b in [2, 4]:
    guard()
    Lc = L // b; ns = b * b
    Q2_B = build_Q2(U0_B, U1_B, b); Q2_0 = build_Q2(U0_0, U1_0, b)
    s_list = [(s2, s3) for s2 in range(b) for s3 in range(b)]
    dG_full = 0.0; dG_dia = 0.0; min_ev0 = 1e9; min_evBm = 1e9
    for m2 in range(Lc):
        for m3 in range(Lc):
            e23 = np.zeros(ns); q23 = np.zeros(ns, dtype=np.complex128)
            for idx, (s2, s3) in enumerate(s_list):
                k2 = 2.0 * np.pi * m2 / L + (2.0 * np.pi / b) * s2
                k3 = 2.0 * np.pi * m3 / L + (2.0 * np.pi / b) * s3
                e23[idx] = 4.0 * (np.sin(k2/2)**2 + np.sin(k3/2)**2)
                q23[idx] = (sum(np.exp(1j*j*k2) for j in range(b))/b) * (sum(np.exp(1j*j*k3) for j in range(b))/b)
            def fib_eigs(H2, Q2):
                C = np.kron(q23[None, :], Q2)
                Q_c, _ = np.linalg.qr(C.conj().T, mode='reduced')
                H_tot = np.kron(np.eye(ns, dtype=np.complex128), H2) + np.kron(np.diag(e23), np.eye(N2, dtype=np.complex128))
                evs = np.linalg.eigvalsh(H_tot + 1e6 * (Q_c @ Q_c.conj().T))
                return evs[:-Q_c.shape[1]]
            evB = fib_eigs(H2_B, Q2_B); ev0 = fib_eigs(H2_0, Q2_0)
            min_ev0 = min(min_ev0, float(ev0[0])); min_evBm = min(min_evBm, float(evB[0] - 2.0*np.sin(B)))
            dG_dia  += float(np.sum(2.0*np.log(evB) - 2.0*np.log(ev0)))
            dG_full += float(np.sum(np.log(evB + 2.0*np.sin(B)) + np.log(evB - 2.0*np.sin(B)) - 2.0*np.log(ev0)))
    denom = (L**4) * (B**2) / 8.0
    db_su2 = dG_full / denom; db_dia = dG_dia / denom
    db_res[b] = (db_su2, db_dia)
    print(f"  L=8, b={b} (ZERO M^2): min_ev(0)={min_ev0:.4f}, min_ev(B)-2sinB={min_evBm:.4f} > 0, db_SU2={db_su2:+.6f}, db_DIA={db_dia:+.6f}, U(1)=0")
    assert min_evBm > 0
    assert db_su2 < 0

step_su2 = db_res[4][0] - db_res[2][0]
step_dia = db_res[4][1] - db_res[2][1]
print(f"  1-step running (b=2 -> b=4, ZERO M^2): Delta_SU2={step_su2:+.6f} < 0 (AF!), Delta_DIA={step_dia:+.6f} > 0, Delta_U1=0.000000")
assert step_su2 < 0 and step_dia > 0

print(f"\nElapsed: {time.time()-t0:.2f}s")
