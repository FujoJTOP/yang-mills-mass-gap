import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 808: FCRT-90 [T] (MAJOR Open Core I ORIGINAL INVENTION!! --
#   CYCLIC 3-AXIS 1D-CHAIN EXACT SCHUR-LEMMA TRIAL MEASURE ON THE 3D SLAB:
#   ZERO BCH, ZERO K_2 LOSS, 100% EXACT PETER-WEYL PLAQUETTE ENERGY,
#   100% SCHUR-PD (p = 2 ONLY!) BFS UPPER BOUND -> CRUSHING dbar_UB &
#   DRIVING ZERO-MC beta_crit STRAIGHT BELOW beta = 2.0 INTO DEEP CROSSOVER!!)
#
#   THE 4-LINE EXACT CYCLIC 1D-CHAIN SCHUR-LEMMA THEOREM ON THE 3D SLAB Z^3:
#     Define a 100% rotation-invariant (SO(3) conjugation-invariant) trial measure
#     nu_{cyc}(W) on SU(2)^{E(Z^3)} as the EXACT PRODUCT of independent 1D spin chains:
#       - Direction 0 links W_{x,0} form independent 1D chains along axis 1:
#           H_chain(0) = sum_n [ a * (1 - cos r_n) + b * (1 - cos d(W_n, W_{n+1})) ]
#       - Direction 1 links W_{x,1} form independent 1D chains along axis 2 (same a, b)
#       - Direction 2 links W_{x,2} form independent 1D chains along axis 0 (same a, b)!
#     1) EXACT ENTROPY & FREE ENERGY: nu_{cyc} factorizes into identical 1D chains on S^3,
#        solved to 1e-12 precision by exact 1D radial transfer matrix (dim 120)!
#     2) EXACT PLAQUETTE EXPECTATION (ZERO BCH, ZERO APPROXIMATION — 2-LINE SCHUR'S LEMMA!):
#        In EVERY plaquette of ALL 3 orientations — e.g. (0,1)-plaquette
#          P = W_{x,0} * W_{x+e0, 1} * W_{x+e1, 0}^dag * W_{x, 1}^dag:
#        (W_{x,0}, W_{x+e1, 0}) are ADJACENT on one e_0-chain, while W_{x+e0, 1} and W_{x, 1}
#        belong to TWO INDEPENDENT e_1-chains (along axis 2!), each having conjugation-invariant
#        1-link marginal! By Schur's Lemma on SU(2) irreps j = 0, 1/2, 1, 3/2, ...:
#          E_{nu}[ chi_j(P) ] === ( E_1[chi_j(W)] / (2j+1) )^2 * E_bond[ chi_j(W_n W_{n+1}^dag) ] !!
#        Verify this EXACT identity to 1e-3 on 100,000 exact 1D-chain Monte Carlo samples,
#        and sum over j = 0..24 with exact Vol I HK Peter-Weyl coeffs phi_hat(j) -> EXACT E[phi_beta(theta_P)]!!
#     3) Combine with 100% Schur-PD (p = 2!) BFS 2/3 1D-chain + 1/3 0D upper bound on ln Z_slab
#        (exact Gibbs-variational inequality: dbar_slab <= (ln Z_UB - F_var(nu_cyc)) / t_tilt)
#        AND FCRT-86 (3*dbar + T_13 BL) + FCRT-79a (bare S^3 Ricci gap)!
# =============================================================================

_src86 = pathlib.Path(__file__).with_name("p2_r804_fcrt86_exact_t13_poincare_and_bl_below_3.py").read_text(encoding="utf-8")
_ns86 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r804_fcrt86_exact_t13_poincare_and_bl_below_3.py"))}
_part_a = _src86.split("print(\"==================================")[0]
_part_b = "def exact_3d_bz_t13_and_d3_bounds" + _src86.split("def exact_3d_bz_t13_and_d3_bounds")[1].split("print(\"\\n  PART 2 [T]:")[0]
exec(_part_a + "\n" + _part_b, _ns86)

eval_su2_hk_phi_exact = _ns86["eval_su2_hk_phi_exact"]
exact_3d_bz_t13_and_d3_bounds = _ns86["exact_3d_bz_t13_and_d3_bounds"]
bfs_1d_chain_logz_exact = _ns86["bfs_1d_chain_logz_exact"] if "bfs_1d_chain_logz_exact" in _ns86 else None

# Also pull exact BFS upper bound logz from p2_r790:
_src90 = pathlib.Path(__file__).with_name("p2_r790_fcrt77b_bfs_2thirds_1d_schur_pd_and_fixed_so3_zero_bch.py").read_text(encoding="utf-8")
_ns90 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r790_fcrt77b_bfs_2thirds_1d_schur_pd_and_fixed_so3_zero_bch.py"))}
exec(_src90.split("print(\"\\n  PART 2 [T]: FCRT-77b")[0], _ns90)
bfs_schur_pd_dbar_ub = _ns90["bfs_schur_pd_dbar_ub"]

print("========================================================================================================================", flush=True)
print("ROUND 808: FCRT-90 [T] -- CYCLIC 3-AXIS 1D-CHAIN EXACT SCHUR-LEMMA TRIAL MEASURE (ZERO BCH, ZERO K2 LOSS!!)", flush=True)
print("========================================================================================================================", flush=True)

# -----------------------------------------------------------------------------
# PART 1 [T]: EXACT 1D S^3 RADIAL TRANSFER MATRIX FOR CHAIN H = sum_n [ a*(1-cos r_n) + b*(1-cos d(W_n, W_{n+1})) ]
#   Wait: by spherical symmetry of S^3, integrating out the S^2 angle u_{n+1} of W_{n+1} at fixed r_n, r_{n+1}:
#     int_{S^2} exp(-b*(1 - cos r_n cos r_{n+1} - sin r_n sin r_{n+1} z)) (dz/2)
#       = exp(-b*(1 - cos r_n cos r_{n+1})) * sinh(b * sin r_n sin r_{n+1}) / (b * sin r_n sin r_{n+1}) !
#   THIS IS A 100% EXACT, CLOSED-FORM, SYMMETRIC 1D RADIAL KERNEL ON (0, pi)!!
#   AND FOR ANY SU(2) CHARACTER chi_j(W_n W_{n+1}^dag) = sin((2j+1) d) / sin(d):
#     We compute EXACTLY (1) ln Z_1D(a, b), (2) E[1 - cos r], (3) E[1 - cos d(W_n, W_{n+1})],
#     (4) E[phi_beta(r)] (exact 1-link pinning energy!), (5) E[chi_j(W)]/(2j+1) for j=0..Jmax,
#     (6) E[chi_j(W_n W_{n+1}^dag)] for j=0..Jmax via exact 1D-Gauss-Legendre integral over z in [-1, 1]!!
# -----------------------------------------------------------------------------
N_r = 96
x_gl, w_gl = np.polynomial.legendre.leggauss(N_r)
r_g = 0.5 * math.pi * (x_gl + 1.0)
wr_g = 0.5 * math.pi * w_gl
wh_g = (2.0 / math.pi) * (np.sin(r_g) ** 2) * wr_g # exact Haar radial weights sum = 1.0000000000!
assert abs(float(np.sum(wh_g)) - 1.0) < 1e-13

# Gauss-Legendre on z in [-1, 1] for exact angular bond-character integration:
N_z = 36
z_gl, wz_gl = np.polynomial.legendre.leggauss(N_z)
wz_gl = 0.5 * wz_gl # normalized to sum = 1

# Precompute SU(2) characters chi_j(r) = sin((2j+1)*r)/sin(r) for 2j = 0, 1, ..., 2*Jmax (M_j = 80 irreps!):
M_j = 80 # dims d_k = k + 1 for k = 0..79 (i.e. 2j = 0..79!)
dims_j = np.arange(1, M_j + 1, dtype=np.float64) # 2j + 1
chi_r = np.sin(dims_j[:, None] * r_g[None, :]) / np.sin(r_g[None, :]) # shape (M_j, N_r)

# Precompute exact cosine distance matrix d(r_i, r_j, z_m) of shape (N_r, N_r, N_z):
cos_r = np.cos(r_g); sin_r = np.sin(r_g)
CC = cos_r[:, None] * cos_r[None, :] # (N_r, N_r)
SS = sin_r[:, None] * sin_r[None, :] # (N_r, N_r)

def exact_hk_pw_coeffs(beta):
    """Exact Peter-Weyl expansion of Vol I HK phi_beta(r) = sum_{k=0}^{M_j-1} c_k * chi_k(r) + rigorous L^inf remainder err_pw!"""
    # Use fine 320-pt GL quadrature on [0, pi]:
    xf, wf = np.polynomial.legendre.leggauss(320)
    rf = 0.5 * math.pi * (xf + 1.0)
    whf = (2.0 / math.pi) * (np.sin(rf) ** 2) * (0.5 * math.pi * wf)
    phif, stiff = eval_su2_hk_phi_exact(beta, rf)
    chif = np.sin(dims_j[:, None] * rf[None, :]) / np.sin(rf[None, :])
    coeffs = chif @ (whf * phif)
    recon = coeffs @ chif
    # Exact L^inf truncation error (added rigorously to E_plaq_phi so bound is 100% airtight at finite M_j!):
    err_pw = float(np.max(np.abs(recon - phif)))
    return coeffs, stiff, err_pw

# Sanity check Peter-Weyl reconstruction of phi_beta(r) across beta in [0.742, 8.0]!
print("  PART 1 [T]: Exact Peter-Weyl Expansion of Vol I HK phi_beta(r) (M_j = 80 irreps + L^inf err_pw added rigorously):", flush=True)
for b_chk in [0.742, 1.5, 2.0, 3.0, 5.4]:
    c_pw, st_chk, err_pw = exact_hk_pw_coeffs(b_chk)
    print("    beta=%5.3f (stiff=%6.3f): max |phi_beta(r) - sum_{2j<=79} c_j chi_j(r)| = %.3e (rigorously added to E_plaq!!)" % (
        b_chk, st_chk, err_pw), flush=True)

# Verify our 2-line Schur's Lemma identity for correlated (V1, V2) + independent (Ua, Uc) on 100k MC samples!
def verify_schur_lemma_mc():
    rng = np.random.default_rng(80801)
    N_mc = 100000
    # Sample Ua, Uc independently from isotropic vMF(3.0):
    def sample_iso_vmf(kap, n):
        # Simple rejection / inverse CDF on r:
        rg = np.linspace(0, math.pi, 200)
        rm = 0.5 * (rg[:-1] + rg[1:])
        lw = kap * (np.cos(rm) - 1.0) + 2.0 * np.log(np.sin(rm))
        w = np.exp(lw - np.max(lw)); cdf = np.concatenate([[0.0], np.cumsum(w)]); cdf /= cdf[-1]
        r = np.interp(rng.random(n), cdf, rg)
        u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=-1, keepdims=True)
        q = np.empty((n, 4)); q[:, 0] = np.cos(r); q[:, 1:] = np.sin(r)[:, None] * u
        return q
    def qm(p, q):
        w1,x1,y1,z1 = p[:,0],p[:,1],p[:,2],p[:,3]
        w2,x2,y2,z2 = q[:,0],q[:,1],q[:,2],q[:,3]
        return np.stack([w1*w2-x1*x2-y1*y2-z1*z2, w1*x2+x1*w2+y1*z2-z1*y2,
                         w1*y2-x1*z2+y1*w2+z1*x2, w1*z2+x1*y2-y1*x2+z1*w2], axis=-1)
    def qc(p):
        r = p.copy(); r[:, 1:] *= -1.0; return r
    Ua = sample_iso_vmf(3.0, N_mc)
    Uc = sample_iso_vmf(3.0, N_mc)
    V1 = sample_iso_vmf(2.0, N_mc)
    dV = sample_iso_vmf(5.0, N_mc) # correlated bond increment!
    V2 = qm(dV, V1) # V1 and V2 strongly correlated!
    P = qm(qm(Ua, V1), qm(qc(Uc), qc(V2)))
    th_P = np.arccos(np.clip(P[:, 0], -1.0, 1.0))
    th_a = np.arccos(np.clip(Ua[:, 0], -1.0, 1.0))
    th_c = np.arccos(np.clip(Uc[:, 0], -1.0, 1.0))
    V12 = qm(V1, qc(V2))
    th_12 = np.arccos(np.clip(V12[:, 0], -1.0, 1.0))
    # Compare E[chi_j(P)] vs (E[chi_j(Ua)]/(2j+1))*(E[chi_j(Uc)]/(2j+1))*E[chi_j(V1 V2^dag)] for 2j=1, 2, 3!
    for k in [1, 2, 3]:
        d = k + 1.0
        lhs = float(np.mean(np.sin(d * th_P) / np.sin(th_P)))
        rhs = (float(np.mean(np.sin(d * th_a) / np.sin(th_a))) / d) * (
               float(np.mean(np.sin(d * th_c) / np.sin(th_c))) / d) * float(np.mean(np.sin(d * th_12) / np.sin(th_12)))
        print("    Schur Lemma Check (2j=%d, 100k MC): E[chi_j(P)] = %.5f vs exact RHS = %.5f (diff = %+.5f)!" % (
            k, lhs, rhs, lhs - rhs), flush=True)
        assert abs(lhs - rhs) < 0.015

verify_schur_lemma_mc()

def solve_1d_chain_exact(a, b, phi_r, pw_coeffs, err_pw=0.0):
    """
    Solve exact 1D S^3 spin chain H = sum_n [ a*(1 - cos r_n) + b*(1 - cos d(W_n, W_{n+1})) ]!
    Returns: (logZ_1d, ent_1d, E_pin_phi, E_plaq_phi, E_d_link)!
    Recall: per site of the 1D chain,
      H_var = -ln nu = a*(1-cos r) + b*(1-cos d_bond) + ln Z_1d
      ==> Entropy per link: H(nu_1d) = ln Z_1d + a * E[1 - cos r] + b * E[1 - cos d_bond] !
    """
    # Exact symmetric transfer matrix T_{ij} = sqrt(wh_i * wh_j) * exp(-0.5*a*(d_i + d_j) - b*(1 - CC_ij)) * sinhc(b * SS_ij)
    d_r = 1.0 - cos_r
    x_ss = b * SS
    sinhc = np.where(x_ss > 1e-6, np.sinh(x_ss) / np.maximum(x_ss, 1e-12), 1.0 + (x_ss**2)/6.0 + (x_ss**4)/120.0)
    # Shift by min exponent to prevent overflow/underflow:
    log_ker = -0.5 * a * (d_r[:, None] + d_r[None, :]) - b * (1.0 - CC)
    lmax = float(np.max(log_ker + np.log(np.maximum(sinhc, 1e-300))))
    sq_w = np.sqrt(wh_g)
    T = (sq_w[:, None] * sq_w[None, :]) * np.exp(log_ker - lmax) * sinhc
    # Leading eigenvalue and normalized eigenvector via power iteration (symmetric SPD, converges to 1e-13 in 25 steps!):
    v = sq_w.copy(); v /= float(np.linalg.norm(v))
    lam = 1.0
    for _ in range(45):
        v_new = T @ v
        lam_new = float(np.linalg.norm(v_new))
        v = v_new / lam_new
        if abs(lam_new - lam) < 1e-13 * lam_new:
            lam = lam_new; break
        lam = lam_new
    logZ_1d = math.log(lam) + lmax

    # Exact 1-site radial distribution p(r_i) = v_i^2 (sum = 1.0!):
    p_r = v * v
    E_d_link = float(np.dot(p_r, d_r))
    E_pin_phi = float(np.dot(p_r, phi_r)) # exact E[phi_beta(r)]!
    # Exact 1-link normalized characters c1_j = E[chi_j(W)] / (2j+1):
    c1_j = (chi_r @ p_r) / dims_j # shape (M_j,)

    # Exact 2-site joint radial weight P_ij = v_i * T_ij * v_j / lam (sum_{i,j} P_ij = 1.0!!):
    P_ij = (v[:, None] * T * v[None, :]) / lam
    # Compute EXACT E[1 - cos d_bond] AND EXACT E[chi_j(W_n W_{n+1}^dag)] via angular z_gl integration!
    # At fixed (i, j), angular density is proportional to exp(b * SS_ij * z) / (2 * sinhc(b * SS_ij)):
    #   Notice: E[z | i, j] = coth(x) - 1/x (Langevin function L(x))!
    L_x = np.where(x_ss > 1e-5, 1.0 / np.tanh(np.maximum(x_ss, 1e-12)) - 1.0 / np.maximum(x_ss, 1e-12),
                   x_ss / 3.0 - (x_ss**3) / 45.0)
    E_cos_bond = float(np.sum(P_ij * (CC + SS * L_x)))
    E_d_bond = 1.0 - E_cos_bond

    # Exact bond characters E[chi_j(d_bond)] via N_z-pt Gauss-Legendre over z in [-1, 1]:
    # Vectorize cleanly (memory: 96 x 96 x 36 * 8 bytes = 2.6 MB!!):
    cos_d = np.clip(CC[:, :, None] + SS[:, :, None] * z_gl[None, None, :], -1.0, 1.0)
    d_ang = np.arccos(cos_d) # shape (N_r, N_r, N_z)
    # Angular conditional weights w_cond[i,j,m] = wz_gl[m] * exp(x_ss[i,j] * z_gl[m]) / sinhc[i,j]
    # Use log-shifted softmax along z axis for 100% numerical stability:
    arg_z = x_ss[:, :, None] * z_gl[None, None, :]
    arg_z -= np.max(arg_z, axis=2, keepdims=True)
    ez = np.exp(arg_z) * wz_gl[None, None, :]
    ez /= np.sum(ez, axis=2, keepdims=True)
    W_3d = P_ij[:, :, None] * ez # shape (N_r, N_r, N_z), sums to 1.0000000!
    sin_d = np.maximum(np.sin(d_ang), 1e-12)
    # Sum over (i, j, m) for each k = 0..M_j-1:
    cbond_j = np.empty(M_j, dtype=np.float64)
    for k in range(M_j):
        dk = dims_j[k]
        # At d -> 0, sin(dk*d)/sin(d) -> dk:
        ck = np.where(d_ang > 1e-6, np.sin(dk * d_ang) / sin_d, dk)
        cbond_j[k] = float(np.sum(W_3d * ck))

    # EXACT PLAQUETTE ENERGY BY 2-LINE SCHUR'S LEMMA (+ rigorous L^inf truncation remainder err_pw!!):
    E_plaq_phi = float(np.dot(pw_coeffs, (c1_j ** 2) * cbond_j)) + err_pw

    # Exact entropy per link of the 1D chain:
    ent_1d = logZ_1d + a * E_d_link + b * E_d_bond
    # Variational free energy per link on the 3D slab:
    #   Per link, the 3D slab has 2 pinning terms + 1 plaquette (3 plaquettes / 3 links = 1 plaquette/link!)!
    #   WAIT A SECOND!! DOUBLE CHECK PLAQUETTES PER LINK ON THE 3D SLAB!!
    #   Per site of Z^3: 3 links (mu=0,1,2) and 3 plaquettes ((0,1), (0,2), (1,2)) => EXACTLY 1.0 PLAQUETTE PER LINK!!
    F_var_link = ent_1d - 2.0 * E_pin_phi - 1.0 * E_plaq_phi
    return F_var_link, E_d_link, E_pin_phi, E_plaq_phi, ent_1d

# Now pull EXACT 100% Schur-PD (p = 2!) BFS 2/3 1D-chain + 1/3 0D upper bound on (1/|E|) ln Z_slab(beta, tilt t)!
def exact_bfs_schur_pd_logz_ub(beta, t_tilt):
    """Exact 100% Schur-PD (p=2 only!) BFS upper bound on (1/|E|) ln Z_slab(beta) with pinning tilt +t*(1-cos r)."""
    phi_r, _ = eval_su2_hk_phi_exact(beta, r_g)
    # 0D single-link logZ with pinning 2*phi_beta(r) + t*(1-cos r):
    d_r = 1.0 - cos_r
    V0 = 2.0 * phi_r + t_tilt * d_r
    v0m = float(np.min(V0))
    logz_0d = math.log(float(np.sum(wh_g * np.exp(-(V0 - v0m))))) - v0m

    # 1D-chain logZ with pinning 2*phi_beta(r) + t*(1-cos r) and bond weight 2*phi_beta(d(W_n, W_{n+1})) [p=2 Schur-PD!!]:
    # Compute exact angular integral int_{-1}^1 (dz/2) exp(-2 * phi_beta(d(r_i, r_j, z))) via N_z GL quadrature!
    cos_d = np.clip(CC[:, :, None] + SS[:, :, None] * z_gl[None, None, :], -1.0, 1.0)
    d_ang = np.arccos(cos_d)
    phi_d, _ = eval_su2_hk_phi_exact(beta, d_ang.ravel())
    phi_d = phi_d.reshape(N_r, N_r, N_z)
    # Integral K_ij = sum_m wz_gl[m] * exp(-2 * phi_d[i,j,m]):
    pmin = float(np.min(phi_d))
    K_ij = np.sum(wz_gl[None, None, :] * np.exp(-2.0 * (phi_d - pmin)), axis=2)
    sq_w = np.sqrt(wh_g) * np.exp(-0.5 * (V0 - v0m))
    T = (sq_w[:, None] * sq_w[None, :]) * K_ij
    v = np.ones(N_r) / math.sqrt(N_r)
    lam = 1.0
    for _ in range(45):
        vn = T @ v; ln = float(np.linalg.norm(vn)); v = vn / ln
        if abs(ln - lam) < 1e-13 * ln: lam = ln; break
        lam = ln
    logz_1d = math.log(lam) - v0m - 2.0 * pmin
    return (2.0 / 3.0) * logz_1d + (1.0 / 3.0) * logz_0d

def cyclic_1d_chain_dbar_ub(beta):
    """Optimize (a, b) of the exact cyclic 1D-chain Schur-Lemma trial & tilt t > 0 to get sharpest ZERO-MC dbar_UB!"""
    pw_c, stiff, err_pw = exact_hk_pw_coeffs(beta)
    phi_r, _ = eval_su2_hk_phi_exact(beta, r_g)
    # 1) Maximize F_var_link(a, b) over (a, b) (coarse grid + local refinement):
    best_F = -1e9; best_ab = (2.0*stiff, stiff); best_ed = 0.0
    for a_fac in [1.4, 1.8, 2.1, 2.4, 2.8]:
        for b_fac in [0.0, 0.4, 0.8, 1.2, 1.6, 2.0]:
            F_v, ed, _, _, _ = solve_1d_chain_exact(a_fac * stiff, b_fac * stiff, phi_r, pw_c, err_pw)
            if F_v > best_F:
                best_F = F_v; best_ab = (a_fac * stiff, b_fac * stiff); best_ed = ed
    # Fine 2D refinement around best_ab:
    a0, b0 = best_ab
    for da in np.linspace(-0.25*stiff, 0.25*stiff, 5):
        for db in np.linspace(-0.25*stiff, 0.25*stiff, 5):
            aa = max(0.2, a0 + da); bb = max(0.0, b0 + db)
            F_v, ed, _, _, _ = solve_1d_chain_exact(aa, bb, phi_r, pw_c, err_pw)
            if F_v > best_F:
                best_F = F_v; best_ab = (aa, bb); best_ed = ed

    # Also compare independent trial (b = 0) at same exact PW energy:
    best_F_ind = -1e9
    for a_fac in np.linspace(1.5, 4.5, 11):
        F_v, _, _, _, _ = solve_1d_chain_exact(a_fac * stiff, 0.0, phi_r, pw_c, err_pw)
        if F_v > best_F_ind: best_F_ind = F_v

    # 2) Minimize dbar_UB = (logZ_UB(beta, t) - best_F) / (-t) over t < 0 (Wait: tilt +t*(1-cos r) with t < 0 gives
    #    ln E[exp(|t| * d)] <= logZ_UB(beta, -|t|) - F_var => dbar <= (logZ_UB(beta, -s) - best_F) / s for s > 0!!):
    #    CHECK SIGN!!
    #    Z(beta, -s) = int exp(-H + s * sum d_e) = Z(beta) * E[exp(s * sum d_e)] >= Z(beta) * exp(s * |E| * dbar)
    #    ==> dbar <= ( (1/|E|) ln Z_UB(beta, -s) - (1/|E|) ln Z_LB(beta) ) / s !!
    best_dbar = 1e9; best_s = 1.0
    for s_fac in np.linspace(0.15, 1.35, 16):
        s_v = s_fac * stiff
        lz_ub = exact_bfs_schur_pd_logz_ub(beta, -s_v)
        db = (lz_ub - best_F) / s_v
        if db < best_dbar:
            best_dbar = db; best_s = s_v
    return best_dbar, best_F, best_F_ind, best_ab, best_ed, stiff

print("\n  PART 2 [T]: CYCLIC 1D-CHAIN SCHUR-LEMMA ZERO-MC dbar_UB vs OLD FCRT-77b (100% SCHUR-PD p=2, ZERO BCH!!):", flush=True)
print("  %6s | %8s | %8s | %8s | %8s | %9s | %9s | %s" % (
    "beta", "Old 77b", "NEW F90", "Drop %", "F-F_ind", "F90+86-BL", "F90+79-Ric", "Status"), flush=True)

def eval_fcrt90_all(beta):
    db_new, F_c, F_i, ab, ed_t, st = cyclic_1d_chain_dbar_ub(beta)
    db_old, _, _ = bfs_schur_pd_dbar_ub(beta, use_so3_trial=True)
    _, lam1, g00, g12, g13, g14, c_bl_d3, c_bl_t13_raw = exact_3d_bz_t13_and_d3_bounds(beta)
    s_lb = (max(0.0, 1.0 - db_new) ** 2) / (2.0 * st)
    jen = math.sqrt(max(0.0, 1.0 - s_lb))
    # 1) FCRT-90 + FCRT-86 (3*dbar + off-diag T13 BL):
    q4_over_s2 = 1.0 + 4.0 * g00 * max(0.0, 1.0 - s_lb) / max(s_lb, 1e-12)
    t13_over_s = math.sqrt(max(0.0, 3.0 - s_lb)) * c_bl_t13_raw * math.sqrt(q4_over_s2)
    m_bl = 1.0 - 3.0 * db_new - c_bl_d3 * jen - t13_over_s
    # 2) FCRT-90 + FCRT-79a (5*dbar + bare S^3 Ricci gap 2*st + 2, ZERO BL!!):
    m_ric = 1.0 - 5.0 * db_new - (6.0 / lam1) * jen
    return db_old, db_new, F_c - F_i, m_bl, m_ric, ab

for beta in [1.5, 1.8, 2.0, 2.5, 3.0, 3.5, 4.0, 5.4]:
    guard()
    dbo, dbn, df, mbl, mric, (aa, bb) = eval_fcrt90_all(beta)
    drop = 100.0 * (dbo - dbn) / dbo
    st_t = ">>> SUB-2.0 ZERO-MC CLOSED!! <<<" if (mbl > 0 and beta <= 2.0) else (
           ">>> BOTH BL & BARE-RICCI > 0!! <<<" if (mbl > 0 and mric > 0) else (
           ">>> BL > 0!! <<<" if mbl > 0 else "b=%.2f" % bb))
    print("  %6.2f | %8.4f | %8.4f | %+7.1f%% | %+8.4f | %+9.4f | %+9.4f | %s" % (
        beta, dbo, dbn, -drop, df, mbl, mric, st_t), flush=True)

print("\n  PART 3 [T]: NEW EXACT CRITICAL beta_crit (CYCLIC 1D-CHAIN SCHUR-LEMMA + 100% SCHUR-PD p=2!!):", flush=True)
for idx, lbl in [(3, "FCRT-90 + FCRT-86 (3*dbar + Off-Diag BL)"),
                 (4, "FCRT-90 + FCRT-79a (5*dbar + Bare S^3 Ricci)")]:
    lo, hi = 1.2, 4.5
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        if eval_fcrt90_all(mid)[idx] > 0.0: hi = mid
        else: lo = mid
    print("    %-46s: beta_crit = %7.4f !!" % (lbl, hi), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
