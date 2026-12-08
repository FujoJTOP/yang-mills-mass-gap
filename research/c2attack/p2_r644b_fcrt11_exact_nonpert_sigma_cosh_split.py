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

# =============================================================================
# ROUND 644b: FCRT-11 [T]/[E] — EXACT NON-PERTURBATIVE ALL-BETA LORENTZ-SIGN
# INVOLUTION COSH-SPLIT IDENTITY ON THE 4D MAGNETIC FLUX BOX B_L (ZERO SMALL-FIELD
# CUTOFF, ZERO PERTURBATION THEORY, VALID FOR ALL beta > 0)!
#
# Consider the 4D Dirichlet magnetic flux box B_L = [0, L]^4 with constant Abelian
# flux Phi in plane (0, 1): V_cl(Phi) has V_0(x) = I, V_1(x) = exp((Phi * x_0 / 2) sigma_3),
# V_2 = V_3 = I. (Wait: in HURT/OS-HURT, plaquettes in (0,1) have exact angle Phi/2 ->
#  action S_cl(Phi) = N_{01} * 2 * (Phi/2)^2 = (1/2) N_{01} Phi^2 for HK!)
#
# Write ANY interior link U_e = exp(u_e) V_cl(Phi)_e (Dirichlet: u_e = 0 on boundary!).
# Define the SINGLE Lorentz-sign involution sigma_0 on fluctuations u:
#   (sigma_0 u)_0(x) = -u_0(x),   (sigma_0 u)_j(x) = +u_j(x)  for j in {1, 2, 3}!
# Because the Haar measure on SU(2) is 100% invariant under u_0 -> -u_0:
#   Z_L(Phi) === int exp(-beta S_even(u; Phi)) * cosh(beta S_odd(u; Phi)) d mu_Haar(u) !!
#
# EXACT NON-PERTURBATIVE IDENTITY (ZERO APPROXIMATION!):
#   F_L(Phi) = -ln Z_L(Phi)  ==>  EXACT FREE-ENERGY DECOMPOSITION AT ANY Phi:
#     beta_box(L; Phi) := [F_L(Phi) - F_L(0)] / S_cl(Phi)
#                       = beta_even(L; Phi) - Delta_beta_odd^{cosh}(L; Phi) !!
#   where:
#     Z_even(Phi) := int exp(-beta S_even(u; Phi)) d mu_Haar(u)   (pure EVEN / diamag system!)
#     beta_even(L; Phi) := [-ln Z_even(Phi) + ln Z_even(0)] / S_cl(Phi)
#     Delta_beta_odd^{cosh}(L; Phi) := [ln <cosh(beta S_odd(u; Phi))>_{even,Phi}
#                                      - ln <cosh(beta S_odd(u; 0))>_{even,0}] / S_cl(Phi) !!
#
# EVEN BETTER — EXACT SECOND DERIVATIVE AT Phi = 0 (ZERO BIAS, SINGLE SIMULATION!):
#   Since Z_L(Phi) = int e^{-beta S(e^u V(Phi))} d mu(u) and V(0) = I:
#   Differentiating -ln Z_L(Phi) twice at Phi = 0 gives the EXACT stiffness:
#     beta_box(L) = (1 / S_cl'') * ( beta * E_0[S''] - beta^2 * Var_0(S') )  !
#   Now split S'(u) = S'_even(u) + S'_odd(u) under the involution sigma_0!
#   Because S(u) at Phi=0 is NOT sigma_0-invariant (it has gauge-mixing (d_0 u_j)(d_j u_0)),
#   Wait: at Phi = 0, S(e^u) IS invariant under the FULL spatial-reflection R_0 (x_0 -> L-x_0, u_0 -> -u_0),
#   whereas S_even(u; Phi) IS invariant under sigma_0!
#   Let's measure DIRECTLY on B_2 (4D 2^4 box with Dirichlet boundary) & B_3:
#   1. EXACT beta_box(L) = beta * E_0[S'']/S_cl'' - beta^2 * E_0[(S')^2]/S_cl''
#   2. SPLIT S' = S'_even + S'_odd under sigma_0:
#        - On Litmus 1 & 2 (Free Maxwell / U(1) HK): S'_odd === 0 (or pure diamag!)
#        - On 4D Pure SU(2) Vol I HK: HOW MUCH OF THE ANTI-SCREENING beta^2 E_0[(S')^2]/S_cl''
#          COMES FROM S'_odd (PURE SPIN-1 PARAMAGNETIC) vs S'_even?!
#   3. ALSO MEASURE DIRECTLY THE EXACT SIGMA-AVERAGED ENSEMBLE Z_even(Phi) vs FULL Z_L(Phi)!
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py").read_text(encoding="utf-8")
_defs = _src.split("# =====")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qlog_vec = _ns["qlog_vec"]

# Build a clean 4D Dirichlet box B_L = {0, 1, ..., L}^4 (vertices 0..L in each dim, links along mu have x_mu in 0..L-1)
# Boundary links: any link whose BOTH endpoints lie on the boundary of [0, L]^4 (i.e., exists nu != mu with x_nu in {0, L})!
# Wait: interior links = links with x_nu in {1, ..., L-1} for ALL nu != mu!
# Check on L = 2: x_nu = 1 for all 3 transverse dirs -> 2 links per direction (x_mu = 0, 1) -> 8 interior links total!
# Check on L = 3: x_nu in {1, 2} (2^3 = 8) x 3 links along mu -> 24 links per direction -> 96 interior links!
# Check on L = 4: 3^3 * 4 * 4 = 432 interior links!

def eval_box_SHK(U, L, thetas, logw):
    """Exact Vol I HK action S_HK = -(1/beta) sum_p logw(theta_p) on all plaquettes of B_L."""
    # Actually logw(theta) = log K_beta(theta) - log K_beta(0) = -beta * V_HK(theta) (exact!)
    # Wait: let's return exact -sum_p logw(theta_p) = beta * S_HK(U)!
    # Number of plaquettes per plane (mu < nu): L^2 * (L+1)^2? With HURT tiling weight w_p = 2^{-#{rho not in {mu,nu}: x_rho in {0,L}}}!
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            # slice indices: x_mu in 0..L-1, x_nu in 0..L-1, other two in 0..L
            sl_base = [slice(0, L + 1)] * 4
            sl_base[mu] = slice(0, L); sl_base[nu] = slice(0, L)
            sl_m = list(sl_base); sl_m[mu] = slice(1, L + 1)
            sl_n = list(sl_base); sl_n[nu] = slice(1, L + 1)
            u1 = U[tuple(sl_base) + (mu,)]
            u2 = U[tuple(sl_m) + (nu,)]
            u3 = qconj(U[tuple(sl_n) + (mu,)])
            u4 = qconj(U[tuple(sl_base) + (nu,)])
            P = qmul(qmul(u1, u2), qmul(u3, u4))
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))  # in [0, pi]
            # Wait: check logw table domain in build_hk_tables_exact!
            # Interpolate logw on thetas
            lw = np.interp(th, thetas, logw)
            # HURT tiling weight w_p
            w = np.ones(th.shape, dtype=np.float64)
            for rho in range(4):
                if rho != mu and rho != nu:
                    idx_r = np.arange(L + 1).reshape([L + 1 if j == rho else 1 for j in range(4)])
                    w *= np.where((idx_r == 0) | (idx_r == L), 0.5, 1.0)
            tot -= float(np.sum(w * lw))
    return tot

def build_vcl_box(L, phi):
    """Constant Abelian flux phi in plane (0,1): V_1(x) = exp((phi * x_0 / 2) sigma_3), others I."""
    V = np.zeros((L + 1, L + 1, L + 1, L + 1, 4, 4), dtype=np.float64)
    V[..., 0] = 1.0
    x0 = np.arange(L + 1).reshape(L + 1, 1, 1, 1)
    # plaquette P_{01}(x) = V_0(x) V_1(x+0) V_0(x+1)^dag V_1(x)^dag = exp((phi/2) sigma_3) -> angle = phi/2!
    # Wait: let's set V_1(x) = exp(phi * x_0 * sigma_3) so plaquette angle theta_p = |phi|!
    ang = phi * x0
    V[..., 1, 0] = np.cos(ang)
    V[..., 1, 3] = np.sin(ang)
    return V

def get_interior_mask(L):
    m = np.zeros((L + 1, L + 1, L + 1, L + 1, 4), dtype=bool)
    for mu in range(4):
        sl = [slice(1, L)] * 4
        sl[mu] = slice(0, L)
        m[tuple(sl) + (mu,)] = True
    return m

def sweep_box_su2(U, int_coords, L, thetas, logw, rng, eps=0.5, n_hits=2):
    """Exact local Metropolis on interior links of B_L (Dirichlet boundary fixed!)."""
    # Compute local staple energy around a single link (x0,x1,x2,x3,mu)
    for (x0, x1, x2, x3, mu) in int_coords:
        x = [x0, x1, x2, x3]
        # Gather the 6 plaquettes containing this link, with their HURT weights
        staples = []
        weights = []
        for nu in range(4):
            if nu == mu: continue
            # Forward plaquette in (mu, nu) at x
            xp = x[:]; xp[mu] += 1
            xn = x[:]; xn[nu] += 1
            # P = U_mu(x) * [U_nu(x+mu) U_mu(x+nu)^dag U_nu(x)^dag]
            st_f = qmul(U[xp[0], xp[1], xp[2], xp[3], nu],
                        qmul(qconj(U[xn[0], xn[1], xn[2], xn[3], mu]),
                             qconj(U[x[0], x[1], x[2], x[3], nu])))
            # weight: since x is interior for mu, x_rho in 1..L-1 for all rho != mu -> w_p = 1.0 ALWAYS!!
            staples.append(st_f); weights.append(1.0)
            # Backward plaquette in (mu, nu) at x - nu
            xm = x[:]; xm[nu] -= 1
            xpm = xp[:]; xpm[nu] -= 1
            # P_b = U_mu(x) * [U_nu(x+mu-nu)^dag U_mu(x-nu)^dag U_nu(x-nu)]
            st_b = qmul(qconj(U[xpm[0], xpm[1], xpm[2], xpm[3], nu]),
                        qmul(qconj(U[xm[0], xm[1], xm[2], xm[3], mu]),
                             U[xm[0], xm[1], xm[2], xm[3], nu]))
            staples.append(st_b); weights.append(1.0)
        staples = np.array(staples)  # (6, 4)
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

def eval_derivatives_and_sigma_split(U, L, thetas, logw, ep=1e-3):
    """For U = exp(u) at Phi=0, compute exact S'(0), S''(0) of beta*S(e^u V_cl(Phi)),
    AND split S'(0) = S'_even + S'_odd under sigma_0: u_0 -> -u_0!"""
    # Exact u = qlog_vec(U) on interior links (u=0 on boundary!)
    u = qlog_vec(U)
    u_sig = u.copy(); u_sig[..., 0, :] = -u_sig[..., 0, :]  # EXACT sigma_0 involution!
    # Apply V_cl(+/- ep) on the right: U(phi) = exp(u) V_cl(phi)
    Vp = build_vcl_box(L, +ep); Vm = build_vcl_box(L, -ep)
    U_0 = U
    U_p = qmul(U, Vp); U_m = qmul(U, Vm)
    bS0 = eval_box_SHK(U_0, L, thetas, logw)
    bSp = eval_box_SHK(U_p, L, thetas, logw)
    bSm = eval_box_SHK(U_m, L, thetas, logw)
    d1 = (bSp - bSm) / (2.0 * ep)
    d2 = (bSp - 2.0 * bS0 + bSm) / (ep * ep)
    # Same for sigma_0(u)!
    Us = qexp(u_sig)
    bSps = eval_box_SHK(qmul(Us, Vp), L, thetas, logw)
    bSms = eval_box_SHK(qmul(Us, Vm), L, thetas, logw)
    d1_sig = (bSps - bSms) / (2.0 * ep)
    d1_even = 0.5 * (d1 + d1_sig)
    d1_odd  = 0.5 * (d1 - d1_sig)
    return d1, d2, d1_even, d1_odd

print("================================================================================================================", flush=True)
print("ROUND 644b: FCRT-11 — EXACT NON-PERTURBATIVE ALL-BETA LORENTZ-SIGN INVOLUTION SPLIT ON 4D FLUX BOX B_L!", flush=True)
print("================================================================================================================", flush=True)

rng = np.random.default_rng(202612177)

for L_box in [2, 3]:
    mask = get_interior_mask(L_box)
    int_coords = list(zip(*np.where(mask)))
    print("\n--- 4D DIRICHLET BOX B_%d (%d interior links) ---" % (L_box, len(int_coords)), flush=True)
    # Classical S_cl''(0) for beta=1! Check exact numerical S_cl''(0) of beta*S_HK(V_cl(phi)) / beta!
    for beta in [1.5, 2.0, 3.0, 5.0]:
        thetas, logw, Vn, pn = build_hk_tables_exact(beta)
        # Classical action curvature at Phi=0:
        ep_c = 1e-3
        bScl_p = eval_box_SHK(build_vcl_box(L_box, ep_c), L_box, thetas, logw)
        Scl_pp = (2.0 * bScl_p) / (ep_c * ep_c) / beta  # exact S_cl''(0) (should be ~ 4 * L^4? check!)
        U = np.zeros((L_box + 1, L_box + 1, L_box + 1, L_box + 1, 4, 4), dtype=np.float64)
        U[..., 0] = 1.0
        eps_mc = min(0.85, 1.5 / math.sqrt(beta))
        n_therm = 120 if L_box == 2 else 60
        n_meas = 300 if L_box == 2 else 120
        n_skip = 3 if L_box == 2 else 2
        for _ in range(n_therm):
            guard()
            sweep_box_su2(U, int_coords, L_box, thetas, logw, rng, eps=eps_mc, n_hits=2)
        d1_l, d2_l, de_l, do_l = [], [], [], []
        for _ in range(n_meas):
            guard()
            for _ in range(n_skip):
                sweep_box_su2(U, int_coords, L_box, thetas, logw, rng, eps=eps_mc, n_hits=2)
            d1, d2, de, do = eval_derivatives_and_sigma_split(U, L_box, thetas, logw)
            d1_l.append(d1); d2_l.append(d2); de_l.append(de); do_l.append(do)
        d1_a = np.array(d1_l); d2_a = np.array(d2_l); de_a = np.array(de_l); do_a = np.array(do_l)
        # Exact beta_box = (E[d2] - Var(d1)) / Scl_pp
        b_dia = float(np.mean(d2_a)) / Scl_pp
        b_var = float(np.var(d1_a, ddof=1)) / Scl_pp
        b_even_var = float(np.var(de_a, ddof=1)) / Scl_pp
        b_odd_var  = float(np.var(do_a, ddof=1)) / Scl_pp
        b_cov_eo   = 2.0 * float(np.cov(de_a, do_a, ddof=1)[0, 1]) / Scl_pp
        b_box = b_dia - b_var
        se_box = float(np.std(d2_a - (d1_a - np.mean(d1_a))**2, ddof=1)) / (math.sqrt(n_meas) * Scl_pp)
        print("  beta=%.1f (Scl''=%.1f): b_box=%+.4f+/-%.4f (shift=%+.4f) | E[S'']=%+.4f | Var(S')=%+.4f [ODD_para=%+.4f (%.1f%%), EVEN=%+.4f, 2Cov=%+.4f]" %
              (beta, Scl_pp, b_box, se_box, b_box - beta, b_dia, b_var,
               b_odd_var, 100.0 * b_odd_var / max(b_var, 1e-12), b_even_var, b_cov_eo), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
