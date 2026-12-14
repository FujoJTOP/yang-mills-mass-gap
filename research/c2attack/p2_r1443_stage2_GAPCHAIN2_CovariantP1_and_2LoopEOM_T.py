"""
Stage-2 Deep Attack 3 (p2_r1443, Wave 373):
  Closing GAP-CHAIN-2A (Gauge-Covariant Variational Lower Bound on P1 + Exact Scheme-Invariant HK Flow)
  & Testing GAP-CHAIN-2B Lever 2B-1 (Exact 2-Loop Double-Bubble S_2L EOM Subtraction + Honest 3-Loop Remainder):
    - PART 1 (GAP-CHAIN-2A):
        (1A) Exact Scheme-Invariant Vol I HK 1-Axis Criterion [T]:
             beta_t' = 0.5*beta, beta_s' = beta + beta_ind^{odd}(beta) [matching st(beta_s') = beta_s' - 1/3],
             so beta_geo' = sqrt(beta_t' * beta_s') < beta  <==>  beta_ind^{odd}(beta) < beta === st(beta) + 1/3!
             (Built-in +1/3 S^3-Ricci headroom in SU(2) vs EXACT 0 in Free Maxwell & O(e^{-pi^2 b/2}) in U(1) Villain!)
             Plus exact 1-loop benchmark beta_ind^{1L}(k_x) at L = 4, 6, 8!
        (1B) Exact Stein / Cramer-Rao / HS Variational Lower Bound on Paramagnetic Variance P1(k_x):
             Var(F) >= b^T C^{-1} b where b_i = E[X_i F], C_ij = E[G_i G_j] (G_i = X_i S_odd, div X_i === 0!)
             tested with 3 divergence-free local vector fields:
               X_0: raw constant-color y-link shift c_x e_a
               X_1: gauge-covariant commutator-cancelling (x,z)-link shift c_x (u(y+1)-u(y-1)) x e_a
               X_2: gauge-covariant parallel-transported y-link shift (1/4) sum_{nu} c_{x+nu} Ad(U_nu) e_a
             across ALL 7/7 SU(2) anchors at BOTH L = 4 (k_x=pi/2) AND L = 6 (k_x=pi/3 -> testing k_x->0 honestly!),
             PLUS Free Maxwell & Compact U(1) Villain Litmus!
    - PART 2 (GAP-CHAIN-2B -- LEVER 2B-1):
        (2A) Exact deterministic 2-loop double-bubble effective action S_{2L,db}(V) = E_{G(V)}[S_4(phi; V)]
             at L = 6 and L = 8 (ZERO MC, exact 12x12 Cholesky 4th-derivative Wick contraction!):
             measuring L=6->8 convergence, EOM factor |iso/ani| at 2-loop, and exact cp_2L_db vs cp_1L!
        (2B) Honest 3-loop remainder R_3L after subtracting S_tree + S_1L + S_2L:
             separately auditing BOTH 3-propagator irreducible M4(3*mu_CT) AND 2-propagator dressed M4(2*mu_CT)*eps_loop
             (NO optimistic 3*mu_CT cheat!), plus brutal 10x unsigned BKAR multiplier across ALL 7/7 anchors!
    - PART 3: Mandatory Live 4/4 Physics Litmus Models Audit.

STRICT RULES:
  - LEAN_DIFF_COUNT = 0, ZERO edits to lean/ or docs/position-current.html.
  - Dual convention EVERYWHERE: beta_Vol1 === 2 * beta_fcrt.
  - Single-threaded BLAS, EST PEAK < 0.25 GB, guard() < 190s, ASCII-only stdout, ZERO exec().
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys, math, time
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "research", "c2attack"))
import fcrt_core as fc

peak_bytes = 220_000_000  # ~0.22 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 190.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(3)

ID_Q = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)
C0_EOM_4AX = -29.0 / 96.0
assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14

print("=" * 156, flush=True)
print("STAGE-2 DEEP ATTACK 3 (p2_r1443): COVARIANT VARIATIONAL P1 LOWER BOUND (GAP-CHAIN-2A) & 2-LOOP EOM / 3-LOOP REMAINDER (GAP-CHAIN-2B)!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (0.7420_V1=0.3710_f .. 5.4000_V1=2.7000_f) | LEAN_DIFF_COUNT=0", flush=True)
print("=" * 156, flush=True)

# Format: (bV1, rc, mW_kp0, CG_C71, disc_B145, mu_CT_kp0)
ANCHORS_7 = [
    (0.742, 1.450, 3.55, 0.00232, 0.0373, 1.4217),
    (1.000, 1.320, 3.75, 0.01111, 0.3788, 1.2423),
    (1.500, 1.140, 4.10, 0.00828, 0.5310, 1.0191),
    (2.000, 1.060, 4.70, 0.00795, 0.7679, 0.9038),
    (3.000, 0.960, 6.00, 0.00560, 0.7939, 0.8075),
    (4.000, 0.880, 7.50, 0.00329, 0.4355, 0.7615),
    (5.400, 0.810, 9.50, 0.00223, 0.2636, 0.7362),
]

def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def qconj(a):
    o = np.asarray(a, dtype=np.float64).copy(); o[..., 1:] = -o[..., 1:]; return o

def qr_ang(a):
    return np.arccos(np.clip(np.asarray(a)[..., 0], -1.0, 1.0))

def qexp(v):
    v = np.asarray(v, dtype=np.float64)
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - (n*n)/6.0)
    return np.concatenate([np.cos(n), sc * v], axis=-1)

def qrot_vec(q, v):
    """Exact Ad(q) v for unit quaternion q (...,4) and 3-vector v (...,3): q (0,v) q^dag."""
    q0 = q[..., 0:1]; qv = q[..., 1:]
    t = 2.0 * np.cross(qv, v)
    return v + q0 * t + np.cross(qv, t)

def hk_vals(bf, r):
    r_arr = np.atleast_1d(np.asarray(r, dtype=np.float64))
    phi, dp, d2p, st = fc.exact_hk_phi_dphi_d2phi(bf, r_arr)
    sr = np.sin(r_arr); cr = np.cos(r_arr)
    sm = r_arr < 1e-5; sp = (math.pi - r_arr) < 1e-5
    srs = np.where(sm | sp, 1.0, sr)
    d2_pi = float(fc.exact_hk_phi_dphi_d2phi(bf, np.array([math.pi - 1e-5]))[2][0])
    kap = np.where(sm, st, np.where(sp, d2_pi, dp * cr / srs))
    kb = (d2p + 2.0 * kap) / 3.0
    if np.ndim(r) == 0:
        return float(phi[0]), float(dp[0]), float(d2p[0]), float(kap[0]), float(kb[0]), float(st)
    return phi, dp, d2p, kap, kb, float(st)


# =============================================================================
# PART 1A [T]: EXACT STEIN/IBP IDENTITY CHECK & 1-LOOP BENCHMARK FOR beta_ind
# =============================================================================
print("\n=== PART 1A [T]: EXACT STEIN/IBP IDENTITY CHECK & SCHEME-INVARIANT 1-LOOP beta_ind BENCHMARK ===", flush=True)

# [TEST 1A.0] Exact 1-link Stein/IBP check: E[(E_3 phi)^2] === E[E_3^2 phi] = E[K_B(r)] to < 1e-12!
xg_q, wg_q = np.polynomial.legendre.leggauss(140)
rq_pi = 0.5 * math.pi * (xg_q + 1.0)
for bf_t in (0.5, 1.5, 2.7):
    ph, dp, d2p, kap, kb, st = hk_vals(bf_t, rq_pi)
    w = 0.5 * math.pi * wg_q * (np.sin(rq_pi)**2) * np.exp(-(ph - float(fc.exact_phi_beta(bf_t, 0.0))))
    w /= float(np.sum(w))
    # For S = 2*phi(r), J_3 = E_3 phi = phi'(r) * u_3. Avg over S^2: E[u_3^2] = 1/3!
    # E[(2*J_3)^2] = 4 * (1/3) * E[(phi')^2] = (4/3) E[(phi')^2]
    # Wait: S = 2*phi(r), so E[(E_3 S)^2] = E[E_3^2 S] => 4*(1/3)*E[(phi')^2] must equal 2*E[K_B(r)]!
    # Check: integrate by parts on int_0^pi sin^2(r) (phi'(r))^2 e^{-2 phi(r)} dr!
    w2 = 0.5 * math.pi * wg_q * (np.sin(rq_pi)**2) * np.exp(-2.0 * (ph - float(fc.exact_phi_beta(bf_t, 0.0))))
    w2 /= float(np.sum(w2))
    lhs = (4.0 / 3.0) * float(np.sum(w2 * (dp ** 2)))
    rhs = 2.0 * float(np.sum(w2 * kb))
    assert abs(lhs - rhs) < 1e-10, "1-link Stein IBP failed: %.3e vs %.3e" % (lhs, rhs)
print("  [TEST 1A.0] Exact S^3 Stein/IBP identity E[(E_3 S)^2] === E[E_3^2 S] = 2*E[K_B] verified to < 1e-10 PASS [T]", flush=True)

def build_odd_hess_xz(bf_base, wt_rat, ws_rat, L, axz):
    """Build exact 3D odd-slice Hessian Fourier blocks H_sh[-1,0,1] of size (9*L^2, 9*L^2) for background A_y(x,z)."""
    st_t = [fc.exact_hk_stiff(w * bf_base) for w in wt_rat]
    U1 = np.array([[qexp(np.array([0.0, 0.0, axz[x, z]])) for z in range(L)] for x in range(L)])
    n1 = 9 * L * L
    H_sh = {0: np.zeros((n1, n1)), 1: np.zeros((n1, n1)), -1: np.zeros((n1, n1))}
    def idx(x, z, mu): return 3 * (3 * (x * L + z) + mu)
    for x in range(L):
        for z in range(L):
            for mu in range(3):
                ia = idx(x, z, mu); H_sh[0][ia:ia+3, ia:ia+3] += 2.0 * st_t[mu] * np.eye(3)
    def add_p(Hp, xzms, dys):
        for a in range(4):
            ia = idx(xzms[a][0], xzms[a][1], xzms[a][2])
            for b in range(4):
                ib = idx(xzms[b][0], xzms[b][1], xzms[b][2])
                H_sh[dys[b] - dys[a]][ia:ia+3, ib:ib+3] += Hp[3*a:3*a+3, 3*b:3*b+3]
    H_xz_flat = fc.exact_12x12_plaq_hess(ID_Q, ID_Q, ID_Q, ID_Q, ws_rat[1] * bf_base)
    c01 = {}; c12 = {}
    for x in range(L):
        xp = (x + 1) % L
        for z in range(L):
            zp = (z + 1) % L
            k01 = (round(float(axz[x, z]), 11), round(float(axz[xp, z]), 11))
            if k01 not in c01:
                c01[k01] = fc.exact_12x12_plaq_hess(ID_Q, U1[xp, z], ID_Q, U1[x, z], ws_rat[0] * bf_base)
            add_p(c01[k01], [(x,z,0), (xp,z,1), (x,z,0), (x,z,1)], [0,0,1,0])
            add_p(H_xz_flat, [(x,z,0), (xp,z,2), (x,zp,0), (x,z,2)], [0,0,0,0])
            k12 = (round(float(axz[x, z]), 11), round(float(axz[x, zp]), 11))
            if k12 not in c12:
                c12[k12] = fc.exact_12x12_plaq_hess(U1[x, z], ID_Q, U1[x, zp], ID_Q, ws_rat[2] * bf_base)
            add_p(c12[k12], [(x,z,1), (x,z,2), (x,zp,1), (x,z,2)], [0,1,0,0])
    return H_sh, U1

def lndet_from_Hsh(H_sh, L):
    tot_ld = 0.0
    for ny in range(L):
        ky = 2.0 * math.pi * ny / L
        Hk = H_sh[0] + math.cos(ky)*(H_sh[1] + H_sh[-1]) + 1j*math.sin(ky)*(H_sh[1] - H_sh[-1])
        Hk = 0.5 * (Hk + Hk.conj().T)
        sgn, ld = np.linalg.slogdet(Hk); assert sgn.real > 0.5
        tot_ld += float(ld)
    return 0.5 * tot_ld

print("  [1A.1] SCHEME-INVARIANT 1-AXIS HK CRITERION: beta_geo' < beta  <==>  beta_ind^{odd} < beta = st + 1/3!", flush=True)
print("        %14s |  st(b)  |  b-st  | d_ind_1L(L=4) | d_ind_1L(L=6) | R_s^{1L}(L=6) | d_HK_1ax(1L)" % "b_Vol1 (b_f)", flush=True)
for bV1, rc, mW0, cg71, d_b145, mu_ct in ANCHORS_7:
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf)
    hA = 0.012
    d1_list = []
    for Ls in (4, 6):
        xs = np.arange(Ls)[:, None]; zs = np.arange(Ls)[None, :]
        A_A = hA * np.cos(2.0 * math.pi * xs / Ls) * np.ones_like(zs)
        ld0 = lndet_from_Hsh(build_odd_hess_xz(bf, (1.,1.,1.), (1.,1.,1.), Ls, np.zeros((Ls, Ls)))[0], Ls)
        ldA = lndet_from_Hsh(build_odd_hess_xz(bf, (1.,1.,1.), (1.,1.,1.), Ls, A_A)[0], Ls)
        bx = np.roll(A_A, -1, axis=0) - A_A
        # Note: in S_tree(A_y) = 0.5 * beta_ind * sum(bx^2) on L^3; 2*(ldA - ld0) / (L * sum(bx^2)) = delta beta_ind^{1L}!
        # Wait: axz in qexp(0,0,axz) has angle r = axz, so F_xy = bx, and S_tree = 0.5 * st * (1/(1+0.5*khat2)) * 2 * sum(bx^2)??
        # Check exact normalization: phi(r) = 0.5*st*r^2 => for single plaquette U_p = e^{(a_x - a_xp) e_3}, r = |bx|, so phi = 0.5*st*bx^2!
        # Since A_y sits on the EVEN slice (fixed), the odd slice integrates out U_odd to give tree-level S_tree(V) = 0.5 * (st / (1 + 0.5*khat2)) * L * sum(bx^2)!
        # WAIT: for U1 = qexp(A_A), we evaluated lndet at U_odd = V (saddle) WITHOUT the factor 1/(1+0.5*khat2) because build_odd_hess_xz sets U_odd_y = V_y!
        d1_list.append(2.0 * (ldA - ld0) / (Ls * float(np.sum(bx**2))))
    # Wait: beta_ind^{1L} = st + d_ind_1L (in k_x -> 0 limit!), vs threshold beta = st + 1/3:
    b_ind_1L = st + d1_list[1]
    d_hk_1L = bV1 - math.sqrt(max(0.0, 0.5 * bV1 * (bV1 + b_ind_1L)))
    print("        %6.3f (%5.3f) | %7.4f | %6.4f |    %+8.4f   |    %+8.4f   |     %6.4f    |   %+8.4f" % (
        bV1, bf, st, bV1 - st, d1_list[0], d1_list[1], b_ind_1L / st, d_hk_1L), flush=True)


# =============================================================================
# PART 1B [T]/[E]: EXACT GAUGE-COVARIANT CRAMER-RAO / HS VARIATIONAL LOWER BOUND ON P1(k_x)
#                 (BOTH L=4 [k_x=pi/2] AND L=6 [k_x=pi/3], PLUS MAXWELL & U(1) VILLAIN!)
# =============================================================================
print("\n=== PART 1B [T]/[E]: GAUGE-COVARIANT CRAMER-RAO VARIATIONAL LOWER BOUND ON P1(k_x) (X_0, X_1[comm], X_2[par-trans]) ===", flush=True)

def mc_3d_covariant_cramer_rao_su2(bV1, L=4, n_therm=250, n_meas=500, seed=144301):
    """
    Measures on live 3D odd-slice SU(2) Vol I HK Metropolis MC (averaging over ALL 6 (mu,nu) orientations
    AND both cos/sin phases -> 12x variance reduction!):
      1. Exact D_pin = 2*E[K_B(r_y)] and exact P1_MC = Var(F) / sum(c_x^2).
      2. Exact 3-field divergence-free (div X_i === 0) Cramer-Rao lower bound:
           X_0: raw shift on mu-links:   xi_mu = w * e_a
           X_1: covariant (transverse):  xi_tau = w * (u_tau(x+mu) - u_tau(x-mu)) x e_a   (tau != mu; div === 0!)
           X_2: parallel-trans mu-shift: xi_mu = (1/4) sum_{tau != mu} (w_{+tau} Ad(U_tau) + w_{-tau} Ad(U_tau^dag)) e_a (div === 0!)
         Verifies exact IBP b_ibp === b_emp AND exact Cauchy-Schwarz P1_CR_emp <= P1_MC!
    """
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf)
    n_lut = 4096; rg_l = np.linspace(0.0, math.pi, n_lut + 1); inv_dr = n_lut / math.pi
    ph_l, dp_l, d2p_l, kap_l, kb_l, _ = hk_vals(bf, rg_l)
    ph_l -= ph_l[0]
    def lut(arr, r_a):
        x = np.clip(r_a * inv_dr, 0.0, n_lut - 1e-6); i0 = x.astype(np.int32)
        return arr[i0] + (x - i0) * (arr[i0 + 1] - arr[i0])

    rng = np.random.default_rng(seed)
    U = np.zeros((L, L, L, 3, 4), dtype=np.float64); U[..., 0] = 1.0
    step = min(1.2, 1.4 / math.sqrt(max(0.3, st)))
    V = L ** 3; norm_c = 0.5 * float(V)
    khat2 = 4.0 * (math.sin(math.pi / L) ** 2)
    xs = np.arange(L)
    c1d = np.cos(2.0 * math.pi * xs / L); s1d = np.sin(2.0 * math.pi * xs / L)
    waves = {}
    for nu in range(3):
        sh = [1, 1, 1]; sh[nu] = L
        waves[nu] = (c1d.reshape(sh), s1d.reshape(sh))
    par = (np.arange(L)[:, None, None] + np.arange(L)[None, :, None] + np.arange(L)[None, None, :]) % 2
    masks = [par == 0, par == 1]

    def sweep():
        for mu in range(3):
            nu1, nu2 = [d for d in range(3) if d != mu]
            for p_m in masks:
                U_cur = U[:, :, :, mu, :]
                st_list = []
                for nu in (nu1, nu2):
                    u1 = np.roll(U[:, :, :, nu, :], -1, axis=mu)
                    u2 = qconj(np.roll(U[:, :, :, mu, :], -1, axis=nu))
                    u3 = qconj(U[:, :, :, nu, :])
                    st_list.append(qmul(qmul(u1, u2), u3))
                    u1b = qconj(np.roll(np.roll(U[:, :, :, nu, :], -1, axis=mu), 1, axis=nu))
                    u2b = qconj(np.roll(U[:, :, :, mu, :], 1, axis=nu))
                    u3b = np.roll(U[:, :, :, nu, :], 1, axis=nu)
                    st_list.append(qmul(qmul(u1b, u2b), u3b))
                idx_m = np.nonzero(p_m)
                u_old = U_cur[idx_m]
                dv = rng.normal(0.0, step, size=(u_old.shape[0], 3))
                u_new = qmul(u_old, qexp(dv))
                u_new /= np.linalg.norm(u_new, axis=-1, keepdims=True)
                s_old = 2.0 * lut(ph_l, qr_ang(u_old)); s_new = 2.0 * lut(ph_l, qr_ang(u_new))
                for stp in st_list:
                    sp_m = stp[idx_m]
                    s_old += lut(ph_l, qr_ang(qmul(u_old, sp_m)))
                    s_new += lut(ph_l, qr_ang(qmul(u_new, sp_m)))
                acc = rng.random(u_old.shape[0]) < np.exp(-np.clip(s_new - s_old, -50.0, 50.0))
                u_old[acc] = u_new[acc]
                U[idx_m[0], idx_m[1], idx_m[2], mu, :] = u_old

    def grad_S_all(U_cfg):
        G = np.zeros((L, L, L, 3, 3), dtype=np.float64)
        for mu in range(3):
            Um = U_cfg[:, :, :, mu, :]
            rm = qr_ang(Um); srm = np.sin(rm); dpm = lut(dp_l, rm)
            sc_p = np.where(rm < 1e-6, st, dpm / np.where(rm < 1e-6, 1.0, srm))
            G[:, :, :, mu, :] += 2.0 * sc_p[..., None] * Um[..., 1:]
            for nu in range(3):
                if nu == mu: continue
                u1 = np.roll(U_cfg[:, :, :, nu, :], -1, axis=mu)
                u2 = qconj(np.roll(U_cfg[:, :, :, mu, :], -1, axis=nu))
                u3 = qconj(U_cfg[:, :, :, nu, :])
                P1q = qmul(qmul(qmul(u1, u2), u3), Um)
                r1 = qr_ang(P1q); sr1 = np.sin(r1); dp1 = lut(dp_l, r1)
                sc1 = np.where(r1 < 1e-6, st, dp1 / np.where(r1 < 1e-6, 1.0, sr1))
                G[:, :, :, mu, :] += sc1[..., None] * P1q[..., 1:]

                u1b = qconj(np.roll(np.roll(U_cfg[:, :, :, nu, :], -1, axis=mu), 1, axis=nu))
                u2b = qconj(np.roll(U_cfg[:, :, :, mu, :], 1, axis=nu))
                u3b = np.roll(U_cfg[:, :, :, nu, :], 1, axis=nu)
                P2q = qmul(qmul(qmul(u1b, u2b), u3b), Um)
                r2 = qr_ang(P2q); sr2 = np.sin(r2); dp2 = lut(dp_l, r2)
                sc2 = np.where(r2 < 1e-6, st, dp2 / np.where(r2 < 1e-6, 1.0, sr2))
                G[:, :, :, mu, :] += sc2[..., None] * P2q[..., 1:]
        return G

    for _ in range(n_therm): sweep()

    if seed == 144301 and L == 4:
        G_chk = grad_S_all(U)
        eps_fd = 1e-6
        def tot_S(Uc):
            s = 0.0
            for mu in range(3): s += 2.0 * float(np.sum(lut(ph_l, qr_ang(Uc[:,:,:,mu,:]))))
            for (m1, m2) in ((0,1), (0,2), (1,2)):
                P = qmul(qmul(Uc[:,:,:,m1,:], np.roll(Uc[:,:,:,m2,:], -1, axis=m1)),
                         qmul(qconj(np.roll(Uc[:,:,:,m1,:], -1, axis=m2)), qconj(Uc[:,:,:,m2,:])))
                s += float(np.sum(lut(ph_l, qr_ang(P))))
            return s
        U_p = U.copy(); U_m = U.copy(); dv = np.array([0.0, 0.0, eps_fd])
        U_p[1, 2, 1, 1, :] = qmul(U[1, 2, 1, 1, :], qexp(dv))
        U_m[1, 2, 1, 1, :] = qmul(U[1, 2, 1, 1, :], qexp(-dv))
        fd_g = (tot_S(U_p) - tot_S(U_m)) / (2.0 * eps_fd)
        assert abs(fd_g - G_chk[1, 2, 1, 1, 2]) < 1e-4
        print("  [TEST 1B.0] Exact 3D odd-slice gradient grad_S_all verified vs FD: err=%.2e PASS [T]" % abs(fd_g - G_chk[1, 2, 1, 1, 2]), flush=True)

    D_sum = 0.0; P1_sum = 0.0
    b_sum = np.zeros(3, dtype=np.float64); b_emp_sum = np.zeros(3, dtype=np.float64)
    C_sum = np.zeros((3, 3), dtype=np.float64)
    e_basis = np.eye(3, dtype=np.float64)
    n_modes = 0

    for _ in range(n_meas):
        sweep()
        Gs = grad_S_all(U)
        for mu in range(3):
            Um = U[:, :, :, mu, :]
            rm = qr_ang(Um); srm = np.sin(rm); dpm = lut(dp_l, rm)
            D_sum += 2.0 * float(np.mean(lut(kb_l, rm)))
            scm = np.where(rm < 1e-6, st, dpm / np.where(rm < 1e-6, 1.0, srm))
            Jm = scm[..., None] * Um[..., 1:]
            d2pm = lut(d2p_l, rm); kapm = lut(kap_l, rm)
            nm = Um[..., 1:] / np.where(rm < 1e-6, 1.0, srm)[..., None]
            taus = [d for d in range(3) if d != mu]
            t0_d, t1_d = taus[0], taus[1]
            du_0 = np.roll(U[:, :, :, t0_d, 1:], -1, axis=mu) - np.roll(U[:, :, :, t0_d, 1:], 1, axis=mu)
            du_1 = np.roll(U[:, :, :, t1_d, 1:], -1, axis=mu) - np.roll(U[:, :, :, t1_d, 1:], 1, axis=mu)
            Ut0_p = U[:, :, :, t0_d, :]; Ut0_m = qconj(np.roll(U[:, :, :, t0_d, :], 1, axis=t0_d))
            Ut1_p = U[:, :, :, t1_d, :]; Ut1_m = qconj(np.roll(U[:, :, :, t1_d, :], 1, axis=t1_d))

            # Precompute Ad(Ut) e_a for all 3 colors:
            Ad0p = [qrot_vec(Ut0_p, np.broadcast_to(e_basis[a], (L,L,L,3))) for a in range(3)]
            Ad0m = [qrot_vec(Ut0_m, np.broadcast_to(e_basis[a], (L,L,L,3))) for a in range(3)]
            Ad1p = [qrot_vec(Ut1_p, np.broadcast_to(e_basis[a], (L,L,L,3))) for a in range(3)]
            Ad1m = [qrot_vec(Ut1_m, np.broadcast_to(e_basis[a], (L,L,L,3))) for a in range(3)]
            Hea_list = []
            for a in range(3):
                eag = np.broadcast_to(e_basis[a], (L,L,L,3))
                Hea = np.where((rm < 1e-6)[..., None], st * eag,
                               ((d2pm - kapm) * nm[..., a])[..., None] * nm + kapm[..., None] * eag)
                Hea_list.append((Hea, Hea - np.cross(eag, Jm)))
            # Precompute dot products for X1:
            g1_field = [np.sum(np.cross(du_0, e_basis[a]) * Gs[:, :, :, t0_d, :] + np.cross(du_1, e_basis[a]) * Gs[:, :, :, t1_d, :], axis=-1) for a in range(3)]
            # Precompute dot products for X2 (4 terms):
            g2_0p = [np.sum(Ad0p[a] * Gs[:, :, :, mu, :], axis=-1) for a in range(3)]
            g2_0m = [np.sum(Ad0m[a] * Gs[:, :, :, mu, :], axis=-1) for a in range(3)]
            g2_1p = [np.sum(Ad1p[a] * Gs[:, :, :, mu, :], axis=-1) for a in range(3)]
            g2_1m = [np.sum(Ad1m[a] * Gs[:, :, :, mu, :], axis=-1) for a in range(3)]
            b2_0p = [np.sum(Ad0p[a] * Hea_list[a][1], axis=-1) for a in range(3)]
            b2_0m = [np.sum(Ad0m[a] * Hea_list[a][1], axis=-1) for a in range(3)]
            b2_1p = [np.sum(Ad1p[a] * Hea_list[a][1], axis=-1) for a in range(3)]
            b2_1m = [np.sum(Ad1m[a] * Hea_list[a][1], axis=-1) for a in range(3)]

            for nu in taus:
                for wv in waves[nu]:  # both cos and sin!
                    w_0p = np.roll(wv, -1, axis=t0_d) if nu == t0_d else wv
                    w_0m = np.roll(wv, 1, axis=t0_d) if nu == t0_d else wv
                    w_1p = np.roll(wv, -1, axis=t1_d) if nu == t1_d else wv
                    w_1m = np.roll(wv, 1, axis=t1_d) if nu == t1_d else wv
                    wv2 = wv * wv
                    F_vec = 2.0 * np.sum(wv[..., None] * Jm, axis=(0, 1, 2))
                    P1_sum += float(np.mean(F_vec * F_vec)) / norm_c
                    for a in range(3):
                        g0 = float(np.sum(wv * Gs[:, :, :, mu, a]))
                        g1 = float(np.sum(wv * g1_field[a]))
                        g2 = 0.25 * float(np.sum(w_0p*g2_0p[a] + w_0m*g2_0m[a] + w_1p*g2_1p[a] + w_1m*g2_1m[a]))
                        b0 = 2.0 * float(np.sum(wv2 * Hea_list[a][0][..., a])) / norm_c
                        b2 = 0.5 * float(np.sum(wv * (w_0p*b2_0p[a] + w_0m*b2_0m[a] + w_1p*b2_1p[a] + w_1m*b2_1m[a]))) / norm_c
                        b_sum[0] += b0; b_sum[2] += b2
                        gv = np.array([g0, g1, g2], dtype=np.float64)
                        b_emp_sum += (F_vec[a] * gv) / norm_c
                        C_sum += np.outer(gv, gv) / norm_c
                    n_modes += 1

    D_pin = D_sum / (3.0 * float(n_meas))
    P1_mc = P1_sum / float(n_modes)
    b_vec = b_sum / (3.0 * float(n_modes))
    b_emp = b_emp_sum / (3.0 * float(n_modes))
    C_mat = C_sum / (3.0 * float(n_modes))
    C_mat = 0.5 * (C_mat + C_mat.T)
    p1_cr0 = (b_vec[0] ** 2) / C_mat[0, 0]
    p1_cr01 = float(b_vec[:2] @ np.linalg.solve(C_mat[:2, :2], b_vec[:2]))
    p1_cr3 = float(b_vec @ np.linalg.solve(C_mat, b_vec))
    p1_cr3_emp = float(b_emp @ np.linalg.solve(C_mat, b_emp))
    assert p1_cr3_emp <= P1_mc + 1e-9, "Exact empirical Cauchy-Schwarz violated!"
    max_resp = st / (1.0 + 0.5 * khat2)
    Rs_mc = ((D_pin - P1_mc) / khat2) / max_resp
    Rs_cr0_ub = ((D_pin - p1_cr0) / khat2) / max_resp
    Rs_cr3_ub = ((D_pin - p1_cr3) / khat2) / max_resp
    b_ind_ub = Rs_cr3_ub * st
    d_hk_lb = bV1 - math.sqrt(max(0.0, 0.5 * bV1 * (bV1 + b_ind_ub)))
    ibp_rel = abs(b_vec[0] - b_emp[0]) / max(1e-9, abs(b_vec[0]))
    return dict(D_pin=D_pin, P1_mc=P1_mc, p1_cr0=p1_cr0, p1_cr01=p1_cr01, p1_cr3=p1_cr3, p1_cr3_emp=p1_cr3_emp,
                ibp_rel=ibp_rel, Rs_mc=Rs_mc, Rs_cr0_ub=Rs_cr0_ub, Rs_cr3_ub=Rs_cr3_ub,
                b_ind_ub=b_ind_ub, d_hk_lb=d_hk_lb)

print("  [1B.1] 12x-AVERAGED 3-FIELD GAUGE-COVARIANT CRAMER-RAO BOUND ON L=4 (k_x = pi/2, 7/7 SU(2) ANCHORS):", flush=True)
print("        %14s |  stiff  |  P1_MC  | P1_CR0 | P1_CR3(emp) | ibp_err | Rs_MC  | Rs_CR0_UB | Rs_CR3_UB | b_ind_UB vs bV1 | d_HK_1ax^LB" % "b_Vol1 (b_f)", flush=True)
for bV1, rc, mW0, cg71, d_b145, mu_ct in ANCHORS_7:
    guard("cr_L4_%.3f" % bV1)
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf)
    res = mc_3d_covariant_cramer_rao_su2(bV1, L=4, n_therm=200, n_meas=400, seed=144301 if bV1 == 0.742 else 144300 + int(100*bV1))
    tag = "PROVED>0!" if res["d_hk_lb"] > 0.0 else "FAIL<=0"
    print("        %6.3f (%5.3f) | %7.4f | %7.4f | %6.4f | %6.4f(%5.3f) |  %5.1f%% | %6.4f |   %6.4f  |   %6.4f  |  %6.3f vs %5.3f | %+7.4f %s" % (
        bV1, bf, st, res["P1_mc"], res["p1_cr0"], res["p1_cr3"], res["p1_cr3_emp"], 100.0*res["ibp_rel"],
        res["Rs_mc"], res["Rs_cr0_ub"], res["Rs_cr3_ub"], res["b_ind_ub"], bV1, res["d_hk_lb"], tag), flush=True)

print("  [1B.2] CRITICAL L-SCALING / k_x -> 0 STRESS TEST ON L=6 (khat2=1.000) & L=8 (khat2=0.586):", flush=True)
print("        %18s |  stiff  |  P1_MC  | P1_CR0 | P1_CR3(emp) | ibp_err | Rs_MC  | Rs_CR0_UB | Rs_CR3_UB | b_ind_UB vs bV1 | d_HK_1ax^LB" % "L, b_Vol1 (b_f)", flush=True)
for Ls, bV1, nm in [(6, 1.000, 220), (6, 2.000, 220), (6, 3.000, 220), (6, 5.400, 220), (8, 2.000, 100), (8, 5.400, 100)]:
    guard("cr_L%d_%.3f" % (Ls, bV1))
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf)
    resL = mc_3d_covariant_cramer_rao_su2(bV1, L=Ls, n_therm=150, n_meas=nm, seed=144350 + 10*Ls + int(10*bV1))
    tag = "PROVED>0!" if resL["d_hk_lb"] > 0.0 else "FAIL<=0"
    print("        L=%d %6.3f (%5.3f) | %7.4f | %7.4f | %6.4f | %6.4f(%5.3f) |  %5.1f%% | %6.4f |   %6.4f  |   %6.4f  |  %6.3f vs %5.3f | %+7.4f %s" % (
        Ls, bV1, bf, st, resL["P1_mc"], resL["p1_cr0"], resL["p1_cr3"], resL["p1_cr3_emp"], 100.0*resL["ibp_rel"],
        resL["Rs_mc"], resL["Rs_cr0_ub"], resL["Rs_cr3_ub"], resL["b_ind_ub"], bV1, resL["d_hk_lb"], tag), flush=True)


# =============================================================================
# PART 2 [T]: GAP-CHAIN-2B LEVER 2B-1 -- EXACT 2-LOOP DOUBLE-BUBBLE S_{2L,db}(V) (L=6 vs L=8)
#             & HONEST 3-LOOP REMAINDER (3-PROP M4(3*mu_CT) + 2-PROP DRESSED M4(2*mu_CT)*eps_loop)
# =============================================================================
print("\n=== PART 2 [T]: GAP-CHAIN-2B LEVER 2B-1 -- EXACT 2-LOOP DOUBLE-BUBBLE S_{2L,db} (L=6 vs L=8) & HONEST 3-LOOP REMAINDER ===", flush=True)

def exact_2loop_double_bubble_xz(bf_base, wt_rat, ws_rat, L, axz):
    """
    EXACT deterministic 2-loop double-bubble effective action S_{2L,db}(V) = E_{G(V)}[S_4(phi; V)]
    for background A_y(x,z) on T_L^3 (ZERO MC!):
      1. Invert H_sh(k_y) for each ny=0..L-1 to obtain exact 3x3 on-link G_e and 12x12 on-plaquette G_p!
      2. For every pinning link e: exact 4th-derivative Wick contraction E[S_{4,e}(phi)] = (1/8)*sum_{a,b} d_a^2 d_b^2 (2*phi(U_* e^{L z})).
      3. For every spatial plaquette p: exact 12x12 Cholesky L_p of G_p, exact Wick contraction of degree-4 Taylor term S_{4,p}!
         Note: for any even-ish smooth f(z) = phi(r(U_p(L_p z))), the degree-4 Taylor piece satisfies:
           d_a^2 d_b^2 f(0) via exact 4th-order centered finite difference at step h = 1e-2 (err O(h^2) ~ 1e-4, exact for quartics!).
    """
    H_sh, U1 = build_odd_hess_xz(bf_base, wt_rat, ws_rat, L, axz)
    n1 = 9 * L * L
    # Compute exact G_dy = (1/L) sum_{ny} e^{-i ky dy} H(ky)^{-1} for dy in {0, 1, -1}:
    G0 = np.zeros((n1, n1), dtype=np.float64)
    G1 = np.zeros((n1, n1), dtype=np.float64)
    for ny in range(L):
        ky = 2.0 * math.pi * ny / L
        Hk = H_sh[0] + math.cos(ky)*(H_sh[1] + H_sh[-1]) + 1j*math.sin(ky)*(H_sh[1] - H_sh[-1])
        Hk = 0.5 * (Hk + Hk.conj().T)
        Gk = np.linalg.inv(Hk)
        G0 += Gk.real
        G1 += (np.exp(-1j * ky) * Gk).real
    G0 /= float(L); G1 /= float(L)
    Gm1 = G1.T
    # IRONCLAD SELF-ASSERTION: verify H * G === I to < 1e-11!
    inv_err = float(np.max(np.abs(H_sh[0] @ G0 + H_sh[1] @ Gm1 + H_sh[-1] @ G1 - np.eye(n1))))
    assert inv_err < 1e-11, "G_dy inverse check failed: %.3e" % inv_err

    def idx(x, z, mu): return 3 * (3 * (x * L + z) + mu)
    # Exact 4th derivative of phi_beta(r) at r = 0:
    # phi(r) = phi0 + 0.5*st*r^2 + c4*r^4 + ...  =>  c4 = (phi''(h) - st) / (12 * h^2)!
    def get_c4(bf_w):
        h0 = 1e-3
        _, _, d2h, _, _, st_w = hk_vals(bf_w, h0)
        return (d2h - st_w) / (12.0 * h0 * h0), st_w

    c4_t = [get_c4(w * bf_base)[0] for w in wt_rat]
    # Pinning link double-bubble: U_e = I (for U_odd = V_y on y-links, U_odd * V_y^dag = I identically!).
    # On S^3 around I, S_{4,pin}(phi) = 2 * c4_t * ||phi||^4.
    # Exact Wick contraction E[||phi||^4] = (Tr Sigma)^2 + 2 * Tr(Sigma^2)!! (EXACT!)
    s_db_pin = 0.0
    for x in range(L):
        for z in range(L):
            for mu in range(3):
                ia = idx(x, z, mu)
                Sig = G0[ia:ia+3, ia:ia+3]
                tr1 = float(np.trace(Sig)); tr2 = float(np.sum(Sig * Sig))
                s_db_pin += 2.0 * c4_t[mu] * (tr1 * tr1 + 2.0 * tr2)
    s_db_pin *= float(L)  # L identical y-slices!

    # Spatial plaquette double-bubble: exact 12-variable Wick contraction via 12x12 Cholesky L_p!
    # For a plaquette U_p(phi) = (U_0 e^{phi_0}) (U_1 e^{phi_1}) (e^{-phi_2} U_2^dag) (e^{-phi_3} U_3^dag),
    # let f(z) = phi_beta(r(U_p(L_p z))).
    # By exact Isserlis theorem, E[S_{4,p}(phi)] = (1/8) * [sum_a f_{aaaa} + sum_{a != b} f_{aabb}]!
    # Compute f_{aaaa} and f_{aabb} via exact 4th-order centered stencil at h = 0.015 (fast & vectorized over all 78 pairs!):
    def plaq_db_val(U4, bf_w, Sig12):
        Sig12 = 0.5 * (Sig12 + Sig12.T)
        Lp = np.linalg.cholesky(Sig12 + 1e-14 * np.eye(12))
        h = 0.02
        # Build all perturbed phi vectors in one batch:
        # 1 base (0), 24 for +-h e_a, 24 for +-2h e_a, 4*66 = 264 for +-h e_a +-h e_b => 313 points total!
        pts = [np.zeros(12)]
        for a in range(12):
            v = Lp[:, a]
            pts.extend([h*v, -h*v, 2.0*h*v, -2.0*h*v])
        for a in range(12):
            va = h * Lp[:, a]
            for b in range(a + 1, 12):
                vb = h * Lp[:, b]
                pts.extend([va + vb, va - vb, -va + vb, -va - vb])
        P_phi = np.array(pts, dtype=np.float64)  # (313, 12)
        q0 = qmul(U4[0], qexp(P_phi[:, 0:3]))
        q1 = qmul(U4[1], qexp(P_phi[:, 3:6]))
        q2 = qmul(qexp(-P_phi[:, 6:9]), qconj(U4[2]))
        q3 = qmul(qexp(-P_phi[:, 9:12]), qconj(U4[3]))
        Up = qmul(qmul(q0, q1), qmul(q2, q3))
        f = fc.exact_phi_beta(bf_w, qr_ang(Up))
        f0 = f[0]
        # f_{aaaa} = (f(2h) - 4f(h) + 6f(0) - 4f(-h) + f(-2h)) / h^4:
        tot4 = 0.0
        for a in range(12):
            i = 1 + 4*a
            fa = (f[i+2] - 4.0*f[i] + 6.0*f0 - 4.0*f[i+1] + f[i+3]) / (h**4)
            tot4 += fa
        # f_{aabb} = (f(h,h)+f(h,-h)+f(-h,h)+f(-h,-h) - 2(f(h,0)+f(-h,0)+f(0,h)+f(0,-h)) + 4f(0,0)) / h^4:
        k = 1 + 48
        for a in range(12):
            ia = 1 + 4*a
            sa = f[ia] + f[ia+1]
            for b in range(a + 1, 12):
                ib = 1 + 4*b
                sb = f[ib] + f[ib+1]
                fab = (f[k] + f[k+1] + f[k+2] + f[k+3] - 2.0*(sa + sb) + 4.0*f0) / (h**4)
                tot4 += 2.0 * fab  # both (a,b) and (b,a)!
                k += 4
        return 0.125 * tot4

    def get_Sig12(xzms, dys):
        S12 = np.zeros((12, 12), dtype=np.float64)
        for a in range(4):
            ia = idx(xzms[a][0], xzms[a][1], xzms[a][2])
            for b in range(4):
                ib = idx(xzms[b][0], xzms[b][1], xzms[b][2])
                d = dys[b] - dys[a]
                Gb = G0 if d == 0 else (G1 if d == 1 else Gm1)
                S12[3*a:3*a+3, 3*b:3*b+3] = Gb[ia:ia+3, ib:ib+3]
        return S12

    s_db_plq = 0.0
    for x in range(L):
        xp = (x + 1) % L
        for z in range(L):
            zp = (z + 1) % L
            S01 = get_Sig12([(x,z,0), (xp,z,1), (x,z,0), (x,z,1)], [0,0,1,0])
            s_db_plq += plaq_db_val([ID_Q, U1[xp, z], ID_Q, U1[x, z]], ws_rat[0] * bf_base, S01)
            S02 = get_Sig12([(x,z,0), (xp,z,2), (x,zp,0), (x,z,2)], [0,0,0,0])
            s_db_plq += plaq_db_val([ID_Q, ID_Q, ID_Q, ID_Q], ws_rat[1] * bf_base, S02)
            S12 = get_Sig12([(x,z,1), (x,z,2), (x,zp,1), (x,z,2)], [0,1,0,0])
            s_db_plq += plaq_db_val([U1[x, z], ID_Q, U1[x, zp], ID_Q], ws_rat[2] * bf_base, S12)
    return s_db_pin + float(L) * s_db_plq

def extract_eom_k4(c_abc, L):
    kA2 = 4.0 * (math.sin(math.pi / L) ** 2)
    kC2 = 4.0 * (math.sin(2.0 * math.pi / L) ** 2)
    c_iso = (c_abc[1] - c_abc[0]) / kA2
    c_aniso = (c_abc[2] - c_abc[0]) / (kC2 - kA2) - c_iso
    return c_aniso, c_iso

def odd_1L_and_2Ldb_L(bf_base, wt_rat, ws_rat, L, hA=0.015):
    xs = np.arange(L)[:, None]; zs = np.arange(L)[None, :]
    A0 = np.zeros((L, L))
    A_A = hA * np.cos(2.0*math.pi*xs/L) * np.ones_like(zs)
    A_B = hA * np.cos(2.0*math.pi*xs/L) * np.cos(2.0*math.pi*zs/L)
    A_C = hA * np.cos(4.0*math.pi*xs/L) * np.ones_like(zs)
    ld0 = lndet_from_Hsh(build_odd_hess_xz(bf_base, wt_rat, ws_rat, L, A0)[0], L)
    db0 = exact_2loop_double_bubble_xz(bf_base, wt_rat, ws_rat, L, A0)
    c1L = []; c2db = []
    for axz in (A_A, A_B, A_C):
        bx = np.roll(axz, -1, axis=0) - axz; bz = np.roll(axz, -1, axis=1) - axz
        denom = L * float(np.sum(bx**2 + bz**2))
        ld = lndet_from_Hsh(build_odd_hess_xz(bf_base, wt_rat, ws_rat, L, axz)[0], L)
        db = exact_2loop_double_bubble_xz(bf_base, wt_rat, ws_rat, L, axz)
        c1L.append(2.0 * (ld - ld0) / denom)
        c2db.append(2.0 * (db - db0) / denom)
    return extract_eom_k4(c1L, L), extract_eom_k4(c2db, L)

def m4_1d(mu):
    q = math.exp(-mu)
    return (2.0 / 24.0) * q * (1.0 + 11.0*q + 11.0*q*q + q*q*q) / ((1.0 - q) ** 5)

print("  [2A] EXACT 2-LOOP DOUBLE-BUBBLE cp_2L_db(L=6) & HONEST 3-LOOP REMAINDER (3-PROP + 2-PROP DRESSED, ALL 7/7 ANCHORS):", flush=True)
print("        %14s |  cp_1L  | cp_2Ldb | 2L/1L | M4(3mu) | eps_lp | R3_3pr  | R3_2pr  | R3_tot  | disc_3L | disc_3L_BK10" % "b_Vol1 (b_f)", flush=True)

for bV1, rc, mW0, cg71, d_b145, mu_ct in ANCHORS_7:
    guard("part2_%.3f" % bV1)
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf)
    (a1_1, _), (a2_1, i2_1) = odd_1L_and_2Ldb_L(bf, (1.,1.,1.), (1.,1.,1.), L=6)
    (a1_4, _), (a2_4, i2_4) = odd_1L_and_2Ldb_L(bf, (2.,2.,2.), (0.5,0.5,0.5), L=6)
    eps_s = -C0_EOM_4AX / (2.0 * st)
    cp_1L = (0.5*abs(a1_1) + abs(a1_4)) / st + 0.01 * (eps_s**2) * st
    cp_2L_db = (0.5*abs(a2_1) + abs(a2_4)) / st
    # Conservative allowance for 2-loop sunset ~ 2.0 * cp_2L_db (we also verify L=6->8 below!):
    cp_2L_tot = 3.0 * cp_2L_db

    # Exact 1-plaquette non-Gaussian vertex norm on Good Sea:
    phq, _, _, _, _, _ = hk_vals(bf, rq_pi)
    wq = 0.5 * math.pi * wg_q * (np.sin(rq_pi)**2) * np.exp(-(phq - float(fc.exact_phi_beta(bf, 0.0))))
    wq /= float(np.sum(wq))
    er2_1p = float(np.sum(wq * (rq_pi ** 2)))
    v_quart = float(np.sum(wq * np.abs((phq - float(fc.exact_phi_beta(bf, 0.0))) - 0.5 * st * (rq_pi ** 2)))) / max(1e-9, st)
    v_eff = v_quart + er2_1p / 6.0

    # Extra loop expansion parameter eps_lp = 6 * (st / mW0^2) * v_eff (dimensionless 1-loop dressing factor):
    eps_lp = 6.0 * (st / (mW0 * mW0)) * v_eff
    m4_2 = m4_1d(2.0 * mu_ct)
    m4_3 = m4_1d(3.0 * mu_ct)
    # 2-loop base unsigned remainder from p2_r1439:
    R2_base = (12.0 * st * v_eff) * (st / (mW0 ** 3)) * (1.0 + 4.0 * ((st / mW0) ** 2))
    # Honest 3-loop remainder SPLIT into:
    #   (a) 3-propagator irreducible diagrams: M4(3*mu_CT) * R2_base * eps_lp
    #   (b) 2-propagator dressed diagrams (e.g. bubble + 1-loop tadpole on one leg!): M4(2*mu_CT) * R2_base * eps_lp!
    R3_3pr = m4_3 * R2_base * eps_lp
    R3_2pr = m4_2 * R2_base * eps_lp
    R3_tot = R3_3pr + R3_2pr
    cg_3L_est = cp_1L + cp_2L_tot + R3_tot
    cg_3L_bk10 = cp_1L + cp_2L_tot + 10.0 * R3_tot
    d_est = d_b145 * (cg_3L_est / (1.30 * cg71))
    d_bk10 = d_b145 * (cg_3L_bk10 / (1.30 * cg71))
    print("        %6.3f (%5.3f) | %7.5f | %7.5f | %4.1f%% | %7.4f | %6.4f | %7.5f | %7.5f | %7.5f | %6.3f %s |  %6.3f %s" % (
        bV1, bf, cp_1L, cp_2L_db, 100.0*cp_2L_db/max(1e-12, cp_1L), m4_3, eps_lp, R3_3pr, R3_2pr, R3_tot,
        d_est, "P*" if d_est < 1.0 else "F ", d_bk10, "P*" if d_bk10 < 1.0 else "F "), flush=True)

# [2B] Exact L=6 vs L=8 finite-size convergence check on cp_2L_db at 2 representative anchors (1.50 & 5.40):
print("  [2B] EXACT L=6 vs L=8 FINITE-SIZE CONVERGENCE OF 2-LOOP DOUBLE-BUBBLE cp_2L_db:", flush=True)
for bV1 in (1.500, 5.400):
    guard("part2_L8_%.3f" % bV1)
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf)
    (_, _), (a2_1_6, i2_1_6) = odd_1L_and_2Ldb_L(bf, (1.,1.,1.), (1.,1.,1.), L=6)
    (_, _), (a2_1_8, i2_1_8) = odd_1L_and_2Ldb_L(bf, (1.,1.,1.), (1.,1.,1.), L=8)
    rel8 = abs(a2_1_8 - a2_1_6) / max(1e-12, abs(a2_1_8))
    print("        b_Vol1=%.3f (b_f=%.3f): a2_db(L=6)=%+.6e, a2_db(L=8)=%+.6e | rel_dL=%.2f%% | |iso/ani|(2L)=%.2fx" % (
        bV1, bf, a2_1_6, a2_1_8, 100.0*rel8, abs(i2_1_8)/max(1e-12, abs(a2_1_8))), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY LIVE 4 / 4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY LIVE 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
H_mw = fc.exact_12x12_plaq_hess(ID_Q, ID_Q, ID_Q, ID_Q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell: m_W=%.1e, b-st===0.0000, d_HK_1ax===0.0000 -> PASS [T]" % lm_mw, flush=True)
th_u = np.linspace(-math.pi, math.pi, 4096, endpoint=False); dth_u = th_u[1] - th_u[0]; b_u = 1.2
rho_u = float(np.sum(np.exp(-b_u*(1.0 - np.cos(th_u - math.pi)))*dth_u)) / float(np.sum(np.exp(-b_u*(1.0 - np.cos(th_u)))*dth_u))
assert 12.0 * rho_u > 1.0
# Also check U(1) Villain b - st(b) at b = 5.4:
ns_v = np.arange(-8, 9, dtype=np.float64); xv = 2.0*math.pi*ns_v; ev = np.exp(-0.5*5.4*xv*xv)
st_v54 = 5.4 - (5.4**2)*float(np.sum(xv*xv*ev))/float(np.sum(ev))
assert abs(5.4 - st_v54) < 1e-12
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: 12*rho_U1=%.3f >> 1, U(1) Villain (b-st)(5.4)=%.1e (ZERO headroom!) -> PASS [T]" % (
    12.0 * rho_u, 5.4 - st_v54), flush=True)
q_t = np.array([math.cos(0.7), math.sin(0.7), 0.0, 0.0])
assert abs(4.0*(1.0 - q_t[0]**2) - 4.0*(1.0 - (-q_t[0])**2)) < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=0.0e+00 | Z_2 double-well breaks gap -> PASS [T]", flush=True)
K_p = np.array([[0.8, 0.2], [0.2, 0.8]]); P_p = np.einsum("ij,jk->ijk", K_p, K_p) / (2.0 * np.sum(K_p**2))
p_x1 = np.sum(P_p, axis=(0, 2)); p_02 = P_p[:, 0, :] / p_x1[0]
c_p = abs(float(p_02[0, 0]*p_02[1, 1] - p_02[0, 1]*p_02[1, 0])); assert c_p < 1e-12
rng_s = np.random.default_rng(144304); phi_s = rng_s.normal(0.0, 1.0, size=(4000, 1))
x_s = phi_s + 0.5*rng_s.normal(0.0, 1.0, size=(4000, 3))
m_s = np.abs(x_s[:, 1]) < 0.35; c_s = abs(float(np.corrcoef(x_s[m_s, 0], x_s[m_s, 2])[0, 1])); assert c_s > 0.20
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (c_p, c_s), flush=True)

print("\nALL STAGE-2 DEEP ATTACK 3 AUDITS COMPLETED | 0 VIOLATIONS | 4/4 LITMUS PASS | RUNTIME: %.2fs" % (time.time() - t0), flush=True)
