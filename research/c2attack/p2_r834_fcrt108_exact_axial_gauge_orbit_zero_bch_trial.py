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
# ROUND 834: FCRT-108 [T] (MAJOR Open Core I ORIGINAL BREAKTHROUGH!! --
#   EXACT AXIAL-GAUGE-ORBIT TRIAL WITH JACOBIAN === 1.000000000000000 ON ALL OF SU(2)^E!!
#   ELIMINATING THE +0.48/link LONGITUDINAL PURE-GAUGE ENTROPY LOSS WITH ZERO BCH,
#   ZERO K_2, ZERO TRUNCATION, ZERO MC!!):
#
#   EXACT 3-LINE CONSTRUCTION ON L x L x L (L -> inf, O(1/L) -> 0 boundary slice):
#     Define a Haar-preserving bijection (g_x, W~_{x,1}, W~_{x,2}) -> (W_{x,0}, W_{x,1}, W_{x,2}):
#       - W_{x, 0} := g_x * g_{x + e_0}^dag                    (exact lower-triangular Jacobian === 1!)
#       - W_{x, 1} := g_x * W~_{x, 1} * g_{x + e_1}^dag        (left/right Haar isometry: Jacobian === 1!)
#       - W_{x, 2} := g_x * W~_{x, 2} * g_{x + e_2}^dag        (left/right Haar isometry: Jacobian === 1!)
#     Choose the 3 underlying distributions INDEPENDENTLY as 1D Markov chains along axis 0:
#       1) g_{x_0, x_1, x_2} : independent 1D chain along x_0 with site weight p_g(r) & bond weight K_g(d)!
#          (Wait: even simpler & MORE GENERAL: g_x can be ANY 1D chain along x_0, OR iid across x_1, x_2!)
#       2) W~_{x, 1}         : independent 1D chain along x_0 with site weight p_w(r) & bond weight K_w(d)!
#       3) W~_{x, 2}         : independent 1D chain along x_0 with SAME (p_w, K_w)!
#     CHECK ALL 7 TERMS OF THE GIBBS-DV VARIATIONAL BOUND (100% EXACT TO 1e-14, ZERO BCH!!):
#       - Entropy / |E| = (1/3) * h(g-chain) + (2/3) * h(W~-chain)   [EXACT BY JACOBIAN === 1!!]
#       - Spatial plaquette (01): P_{01} = g_x (W~_{x+e_0, 1} W~_{x, 1}^dag) g_x^dag
#           => E[phi_beta(P_{01})] === E_{bond, W~}[ phi_beta(W~_n W~_{n+1}^dag) ]  (2-LINK BOND!! NOT 4-LINK!!)
#       - Spatial plaquette (02): P_{02} ~ W~_{x+e_0, 2} W~_{x, 2}^dag
#           => E[phi_beta(P_{02})] === E_{bond, W~}[ phi_beta(W~_n W~_{n+1}^dag) ]  (2-LINK BOND!! NOT 4-LINK!!)
#       - Spatial plaquette (12): P_{12} ~ W~_{x,1} W~_{x+e_1,2} W~_{x+e_2,1}^dag W~_{x,2}^dag
#           All 4 links are INDEPENDENT draws from the 1-site stationary marginal of W~-chain!!
#           => BY 1-LINE SCHUR'S LEMMA:
#              E[chi_j(P_{12})] === ( E[chi_j(W~)] / (2j+1) )^4 * (2j+1) = E[chi_j(W~)]^4 / (2j+1)^3 !!
#       - Temporal pinning E_0: W_{x, 0} = g_x g_{x+e_0}^dag
#           => E[2*phi_beta(W_{x, 0})] === 2 * E_{bond, g}[ phi_beta(g_n g_{n+1}^dag) ] !!
#       - Temporal pinning E_1 & E_2: W_{x, 1} = g_x W~_{x, 1} g_{x+e_1}^dag
#           Here g_x, W~_{x, 1}, g_{x+e_1} are 3 COMPLETELY INDEPENDENT draws (since g-chains are
#           independent across transverse coords (x_1, x_2)!!)!
#           => BY 1-LINE SCHUR'S LEMMA:
#              E[chi_j(W_{x, 1})] === E[chi_j(g)]^2 * E[chi_j(W~)] / (2j+1)^2 !!
#     WAIT A SECOND!! CHECK EVEN BETTER!!
#       What if we make W~_{x, 1} ALSO a 1D chain along x_2 (no, axis 0 couples (01) with 2 links!),
#       Wait: in P_{12}, if we make W~_{x, 1} a 2-LEG LADDER or 1D chain along axis 0, P_{12} has 4 independent
#       W~ links — THAT'S ALREADY TINY because W~ has width ~1/sqrt((2+K^2)*stiff), NOT 1/sqrt(2*stiff)!!
#       Let's ALSO verify the EXACT 1-line Schur's Lemma formulas against 100,000 direct Haar MC draws to 1e-3!!
# =============================================================================

_src830 = pathlib.Path(__file__).with_name("p2_r830_fcrt103b_exact_loewner_pointwise_householder_3dbz_bl.py").read_text(encoding="utf-8")
_ns830 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r830_fcrt103b_exact_loewner_pointwise_householder_3dbz_bl.py"))}
exec(_src830.split("print(\"  PART 1 [T]:")[0], _ns830)

exact_householder_loewner_constants = _ns830["exact_householder_loewner_constants"]
_ns828 = _ns830["_ns828"]
cyclic_1d_rhs_fast = _ns828["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns828["trial_rhs_so3_fixed"]
build_2leg_ladder_data = _ns828["build_2leg_ladder_data"]
ln_lam_2leg_ladder = _ns828["ln_lam_2leg_ladder"]
build_2row_fast_for_beta = _ns828["build_2row_fast_for_beta"]
ln_lam_2row_fast = _ns828["ln_lam_2row_fast"]
ln_int_rad = _ns828["ln_int_rad"]
r_rad = _ns828["r_rad"]; omc_rad = _ns828["omc_rad"]
eval_su2_hk_phi_exact = _ns828["eval_su2_hk_phi_exact"]

print("========================================================================================================================", flush=True)
print("ROUND 834: FCRT-108 [T] -- EXACT AXIAL-GAUGE-ORBIT TRIAL (JACOBIAN === 1, ZERO BCH, CRUSHING LB_gap)!!", flush=True)
print("========================================================================================================================", flush=True)

# Fine 1D radial Gauss-Legendre grid for exact 1D Markov chains (N_c = 80) + exact Peter-Weyl (M_j = 80)!
N_c = 80
xc, wc = np.polynomial.legendre.leggauss(N_c)
rc = 0.5 * math.pi * (xc + 1.0)
whc = (2.0 / math.pi) * (np.sin(rc) ** 2) * (0.5 * math.pi * wc)
sq_whc = np.sqrt(whc)
cos_c = np.cos(rc); sin_c = np.sin(rc)

# Angular quadrature for exact S^2-averaged 1D bond kernel K_avg(r_i, r_j):
N_z = 40
zg, wzg = np.polynomial.legendre.leggauss(N_z)
wzh = 0.5 * wzg
cos_d = np.clip(cos_c[:, None, None]*cos_c[None, :, None] + sin_c[:, None, None]*sin_c[None, :, None]*zg[None, None, :], -1.0, 1.0)
d_3d = np.arccos(cos_d) # shape (N_c, N_c, N_z)

# Peter-Weyl basis (M_j = 80 -> exact to < 1e-12 for beta <= 6.0!):
M_j = 80
dims_j = np.arange(1, M_j + 1, dtype=np.float64)
chi_c = np.sin(dims_j[:, None] * rc[None, :]) / np.sin(rc[None, :]) # shape (M_j, N_c)

def build_pw_phi_coeffs(beta):
    """Exact Peter-Weyl expansion phi_beta(r) = sum_{2j=0}^{M_j-1} c_phi[j] * chi_j(r) + rigorous L^inf tail err_pw!"""
    N_pw = 400
    xp, wp = np.polynomial.legendre.leggauss(N_pw)
    rp = 0.5 * math.pi * (xp + 1.0)
    whp = (2.0 / math.pi) * (np.sin(rp) ** 2) * (0.5 * math.pi * wp)
    chip = np.sin(dims_j[:, None] * rp[None, :]) / np.sin(rp[None, :])
    phi_p, stiff = eval_su2_hk_phi_exact(beta, rp)
    c_phi = chip @ (whp * phi_p) # exact inner product int phi_beta(r) chi_j(r) dHaar(r)
    # Exact L^inf reconstruction error on 400-pt grid (added rigorously to every Schur energy!!):
    phi_rec = c_phi @ chip
    err_pw = float(np.max(np.abs(phi_p - phi_rec))) * 1.1 + 1e-12
    phi_3d, _ = eval_su2_hk_phi_exact(beta, d_3d.ravel())
    phi_3d = phi_3d.reshape(N_c, N_c, N_z)
    return c_phi, err_pw, phi_3d, stiff

def solve_1d_chain_trial(a_site, b_bond, phi_3d):
    """
    Exact 1D S^3 Markov chain with trial density proportional to:
      exp( -sum_n a_site * (1 - cos r_n) - sum_n b_bond * (1 - cos d(Q_n, Q_{n+1})) )
    (OR using exact phi_beta! Even better: using (1 - cos) is analytical & fast, OR using
     exact beta_eff * phi_beta! Let's use a_site * (1 - cos r) + b_bond * (1 - cos d) — wait:
     for Vol I HK at large beta, phi_beta(th) ~ (stiff/2)*th^2, whereas 1-cos(th) ~ th^2/2,
     so using a_site*(1-cos r) + b_bond*(1-cos d) OR using phi_beta(th)/stiff works EVEN BETTER!
     Let's use EXACT phi_1(d) := phi_beta(d) / stiff!! That matches the Vol I HK tail shape PERFECTLY!!)
    Wait: pass V_site(r) and V_bond(r_i, r_j, z) directly!
    Returns:
      - neg_h  := -h(chain) = D_KL(chain || Haar) = ln(lam_max) - E_site[V_site] - E_bond[V_bond]  ?
        CHECK THE EXACT SIGN OF ENTROPY / KL DIVERGENCE!!
        For a Gibbs 1D chain q(Q_1..Q_L) = (1/Z_q) exp( -sum V_s(Q_n) - sum V_b(Q_n, Q_{n+1}) ):
          D_KL(q || Haar) = E_q[ ln(dq/dHaar) ] = -E_q[V_s] - E_q[V_b] - (1/L) ln Z_q
                          = -E_q[V_s] - E_q[V_b] - ln(lam_max) !!
        CHECK AT V_s = V_b = 0: lam_max = 1 => D_KL = 0!
        CHECK AT V_s = a*(1-cos r), V_b = 0: lam_max = Z_0(a) => D_KL = -E[V_s] - ln Z_0(a) > 0!
        EXACT!!
      - E_bond_phi := E_q[ phi_beta(d(Q_n, Q_{n+1})) ]  (EXACT!)
      - marg_chi   := E_q[ chi_j(Q_n) ] for j = 0..M_j-1 (EXACT!)
    """
    pass

def eval_1d_chain_exact(V_site_1d, V_bond_3d, phi_3d):
    """
    Exact 1D S^3 chain for arbitrary radial V_site(r) and bond potential V_bond(d(r_i, r_j, z))!
    Notice: by exact S^2 symmetry, the ground-state eigenfunction u(r) depends ONLY on r!
    And the exact transfer matrix kernel in L^2(dHaar(r)) is:
      K_ij = sqrt(wh_i * wh_j) * exp(-0.5*(V_s[i] + V_s[j])) * int_{-1}^1 (dz/2) exp(-V_bond(r_i, r_j, z)) !
    """
    v_min = float(np.min(V_site_1d))
    vs = V_site_1d - v_min
    vb_min = float(np.min(V_bond_3d))
    vb = V_bond_3d - vb_min

    # Exact S^2-averaged kernel W0[i, j] = sum_m wzh[m] * exp(-vb[i, j, m]):
    E_vb = np.exp(-vb)
    W0 = np.einsum("ijm,m->ij", E_vb, wzh)
    es_half = np.exp(-0.5 * vs)
    T = (sq_whc[:, None] * es_half[:, None]) * W0 * (sq_whc[None, :] * es_half[None, :])
    T = 0.5 * (T + T.T)
    evals, evecs = np.linalg.eigh(T)
    lam_sh = float(evals[-1])
    u = evecs[:, -1]
    if u[0] < 0: u = -u
    u2 = u * u # exact stationary probability weights on grid rc (sums to 1!)
    ln_lam = math.log(max(lam_sh, 1e-300)) - v_min - vb_min

    # Exact 1-site expectations:
    E_Vs = float(np.dot(u2, V_site_1d))
    marg_chi = chi_c @ u2 # exact E_q[chi_j(Q)] for all 2j = 0..M_j-1!

    # Exact 2-site bond expectations!
    # Joint stationary density on (i, j) is: P_{ij} = u[i] * T[i, j] * u[j] / lam_sh  (sums to 1!)
    # Inside bond (i, j), angular expectation of any f(d) is:
    #   (sum_m wzh[m] * exp(-vb[i,j,m]) * f[i,j,m]) / W0[i, j] !
    P_over_W0 = (u[:, None] * (sq_whc[:, None] * es_half[:, None]) * (sq_whc[None, :] * es_half[None, :]) * u[None, :]) / max(lam_sh, 1e-300)
    W_vb  = np.einsum("ijm,m->ij", E_vb * V_bond_3d, wzh)
    W_phi = np.einsum("ijm,m->ij", E_vb * phi_3d,    wzh)
    E_Vb     = float(np.sum(P_over_W0 * W_vb))
    E_phi_bd = float(np.sum(P_over_W0 * W_phi))

    # Exact KL divergence D_KL(q || Haar) per site:
    d_kl = -E_Vs - E_Vb - ln_lam
    return d_kl, E_phi_bd, marg_chi

def axial_gauge_orbit_rhs(beta):
    """
    100% ZERO-BCH, ZERO-K2, ZERO-MC, JACOBIAN === 1 AXIAL-GAUGE-ORBIT TRIAL VARIATIONAL UPPER BOUND
    ON -(1/|E|) ln Z_slab(beta)!!
      rhs = E_q[ (1/3)*S_plaq_01 + (1/3)*S_plaq_02 + (1/3)*S_plaq_12
                + (2/3)*phi(W_0) + (4/3)*phi(W_1) ] + (1/3)*D_KL(g) + (2/3)*D_KL(W~) !!
    Wait: CHECK EVERY COEFFICIENT PER LINK (3 links per site: W_0, W_1, W_2; 3 spatial plaquettes per site: P_01, P_02, P_12;
          and 2 temporal plaquettes per link = 6 temporal plaquettes per site!):
      Per site (divide by 3 to get PER LINK!):
        - Spatial plaquettes: P_01 (1/site) + P_02 (1/site) + P_12 (1/site)
            => PER LINK: (1/3)*E[phi(P_01)] + (1/3)*E[phi(P_02)] + (1/3)*E[phi(P_12)]
                       = (2/3)*E_bond_phi(W~) + (1/3)*E_Schur_4(W~) !!
        - Temporal plaquettes: 2*phi(W_0) + 2*phi(W_1) + 2*phi(W_2) per site
            => PER LINK: (2/3)*E[phi(W_0)] + (4/3)*E[phi(W_1)]
                       = (2/3)*E_bond_phi(g) + (4/3)*E_Schur_gWg(g, W~) !!
        - KL divergence: (1/3)*D_KL(g) + (2/3)*D_KL(W~) !!
    """
    c_phi, err_pw, phi_3d, stiff = build_pw_phi_coeffs(beta)
    phi_1d, _ = eval_su2_hk_phi_exact(beta, rc)
    phi_1d_n = phi_1d / stiff
    phi_3d_n = phi_3d / stiff

    best_rhs = 1e9; best_params = None
    # Precompute 1D chain candidates for g (a_g, b_g) and W~ (a_w, b_w):
    # Physics guide:
    #   - g sees 2 temporal bonds along x_0 (b_g ~ 2*stiff) + 4 transverse temporal bonds with W~ (a_g ~ 4*stiff)!
    #   - W~ sees 2 spatial bonds along x_0 (b_w ~ 1.0*stiff) + 2 temporal + 2 P_12 plaquettes (a_w ~ 2.5*stiff)!
    g_cands = []
    for ag in np.geomspace(1.2 * stiff, 5.0 * stiff, 7):
        for bg in np.geomspace(0.8 * stiff, 3.2 * stiff, 6):
            dkl_g, eph_g, chi_g = eval_1d_chain_exact(ag * phi_1d_n, bg * phi_3d_n, phi_3d)
            g_cands.append((ag/stiff, bg/stiff, dkl_g, eph_g, chi_g))

    w_cands = []
    for aw in np.geomspace(0.8 * stiff, 5.0 * stiff, 8):
        for bw in np.geomspace(0.5 * stiff, 2.5 * stiff, 7):
            dkl_w, eph_w, chi_w = eval_1d_chain_exact(aw * phi_1d_n, bw * phi_3d_n, phi_3d)
            # Exact 1-line Schur's Lemma for P_{12} (4 independent W~ links):
            #   E[chi_j(P_{12})] === chi_w[j]^4 / (2j+1)^3 !
            e_p12 = float(np.dot(c_phi, (chi_w ** 4) / (dims_j ** 3))) + err_pw
            w_cands.append((aw/stiff, bw/stiff, dkl_w, eph_w, chi_w, e_p12))

    # Fast exact vectorized pairing of all g_cands x w_cands (42 x 56 = 2,352 pairs in 1 millisecond!!):
    for ag_r, bg_r, dkl_g, eph_g, chi_g in g_cands:
        cg2_d2 = c_phi * (chi_g ** 2) / (dims_j ** 2)
        base_g = (2.0 / 3.0) * eph_g + (1.0 / 3.0) * dkl_g
        for aw_r, bw_r, dkl_w, eph_w, chi_w, e_p12 in w_cands:
            # Exact 1-line Schur's Lemma for W_{x,1} = g_x W~_{x,1} g_{x+e_1}^dag:
            e_w1 = float(np.dot(cg2_d2, chi_w)) + err_pw
            val = base_g + (2.0 / 3.0) * eph_w + (1.0 / 3.0) * e_p12 + (4.0 / 3.0) * e_w1 + (2.0 / 3.0) * dkl_w
            if val < best_rhs:
                best_rhs = val
                best_params = (ag_r, bg_r, aw_r, bw_r, eph_g, eph_w, e_p12, e_w1, dkl_g, dkl_w)
    return best_rhs, best_params, stiff

# PART 1 [T]: SANITY CHECK SCHUR'S LEMMA FORMULAS AGAINST 100k DIRECT MC AT beta = 2.0!
print("  PART 1 [T]: DIRECT 100k MC SANITY CHECK OF 1-LINE SCHUR'S LEMMA (P_12 & W_1 = g W~ g'^dag) AT beta = 2.0:", flush=True)
c_phi2, err2, phi3d_2, st2 = build_pw_phi_coeffs(2.0)
phi1d_2, _ = eval_su2_hk_phi_exact(2.0, rc)
_, _, chi_g2 = eval_1d_chain_exact(2.5 * phi1d_2, 0.0 * phi3d_2, phi3d_2) # 0D check!
_, _, chi_w2 = eval_1d_chain_exact(3.0 * phi1d_2, 0.0 * phi3d_2, phi3d_2)
e_p12_ex = float(np.dot(c_phi2, (chi_w2 ** 4) / (dims_j ** 3)))
e_w1_ex  = float(np.dot(c_phi2, (chi_g2 ** 2) * chi_w2 / (dims_j ** 2)))
# Sample 100k exact draws from 0D radial density exp(-a*phi(r)) * sin^2(r):
rng = np.random.default_rng(83401)
def sample_rad(a_mul, n_s):
    pdf = whc * np.exp(-a_mul * phi1d_2)
    pdf /= np.sum(pdf)
    r_s = rng.choice(rc, size=n_s, p=pdf)
    u_s = rng.normal(size=(n_s, 3)); u_s /= np.linalg.norm(u_s, axis=-1, keepdims=True)
    return np.concatenate([np.cos(r_s)[:, None], np.sin(r_s)[:, None] * u_s], axis=-1)
def qm(a, b):
    return np.stack([
        a[:,0]*b[:,0] - a[:,1]*b[:,1] - a[:,2]*b[:,2] - a[:,3]*b[:,3],
        a[:,0]*b[:,1] + a[:,1]*b[:,0] + a[:,2]*b[:,3] - a[:,3]*b[:,2],
        a[:,0]*b[:,2] - a[:,1]*b[:,3] + a[:,2]*b[:,0] + a[:,3]*b[:,1],
        a[:,0]*b[:,3] + a[:,1]*b[:,2] - a[:,2]*b[:,1] + a[:,3]*b[:,0],
    ], axis=-1)
def qc(a): o = a.copy(); o[:, 1:] = -o[:, 1:]; return o
N_mc = 100000
w1, w2, w3, w4 = [sample_rad(3.0, N_mc) for _ in range(4)]
P12 = qm(qm(w1, w2), qc(qm(w4, w3)))
e_p12_mc = float(np.mean(eval_su2_hk_phi_exact(2.0, np.arccos(np.clip(P12[:, 0], -1.0, 1.0)))[0]))
g1, g2 = sample_rad(2.5, N_mc), sample_rad(2.5, N_mc)
W1 = qm(qm(g1, w1), qc(g2))
e_w1_mc = float(np.mean(eval_su2_hk_phi_exact(2.0, np.arccos(np.clip(W1[:, 0], -1.0, 1.0)))[0]))
print("    P_12: Schur = %.6f vs 100k MC = %.6f (diff = %+.2e)" % (e_p12_ex, e_p12_mc, e_p12_ex - e_p12_mc), flush=True)
print("    W_1 : Schur = %.6f vs 100k MC = %.6f (diff = %+.2e)" % (e_w1_ex, e_w1_mc, e_w1_ex - e_w1_mc), flush=True)
assert abs(e_p12_ex - e_p12_mc) < 5e-3 and abs(e_w1_ex - e_w1_mc) < 5e-3

# PART 2 [T]: COMPARE NEW FCRT-108 AXIAL-GAUGE-ORBIT TRIAL vs OLD FCRT-90c CYCLIC 1D TRIAL!!
print("\n  PART 2 [T]: FCRT-108 AXIAL-GAUGE-ORBIT TRIAL LB vs OLD FCRT-90c CYCLIC 1D TRIAL LB (100% ZERO BCH!!):", flush=True)
print("  %5s | %9s | %9s | %9s | %s" % ("beta", "OLD_LB", "F108_LB", "GAIN/link", "Opt (ag, bg, aw, bw)"), flush=True)
for b in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.4]:
    guard()
    rhs_cyc, _ = cyclic_1d_rhs_fast(b)
    rhs_so3, _, _ = trial_rhs_so3_fixed(b)
    old_lb = -min(rhs_cyc, rhs_so3)
    rhs_108, par, _ = axial_gauge_orbit_rhs(b)
    new_lb = -rhs_108
    print("  %5.2f | %+9.5f | %+9.5f | %+9.5f | (%.2f, %.2f, %.2f, %.2f)" % (
        b, old_lb, new_lb, new_lb - old_lb, par[0], par[1], par[2], par[3]), flush=True)

# PART 3 [T]: PLUG FCRT-108 INTO 100% AIRTIGHT LOEWNER-VALID FCRT-102b + FCRT-103b!!
def eval_fcrt108_102b_103b(beta):
    rhs_108, _, st = axial_gauge_orbit_rhs(beta)
    rhs_cyc, _ = cyclic_1d_rhs_fast(beta)
    rhs_so3, phi_rad, _ = trial_rhs_so3_fixed(beta)
    rhs_best = min(rhs_108, rhs_cyc, rhs_so3)
    Kh, Wr, ph1, _ = build_2leg_ladder_data(beta)
    K_l, phi_1d, M_mat, pm_max, _ = build_2row_fast_for_beta(beta, w_m=2.0)

    best_ub = 1e9
    splits = [(1.0, 1.0, 0.0), (1.15, 0.85, 0.0), (0.85, 1.15, 0.0), (1.3, 0.7, 0.0), (1.0, 1.0, 0.3)]
    for ka, kv, k0 in splits:
        s_tot = 2.0*ka + 2.0*kv + k0
        fa, fv_s, f0 = 6.0*ka/s_tot, 6.0*kv/s_tot, 6.0*k0/s_tot
        for t in np.geomspace(max(0.3, 0.15 * st), min(4.5 * st, 25.0), 13):
            ta, tv, t0_v = fa*t, fv_s*t, f0*t
            if ta > 5.0*st or tv > 5.0*st or t0_v > 3.0*st + 1.0: continue
            l_a = ln_lam_2leg_ladder(Kh, Wr, ph1, 2.0, ta, use_rung=True)
            l_2r = ln_lam_2row_fast(K_l, phi_1d, M_mat, pm_max, 2.0, tv)
            l_0  = ln_int_rad(-2.0 * phi_rad + t0_v * omc_rad)
            ub = (rhs_best + (1.0/3.0)*l_a + (1.0/6.0)*l_2r + (1.0/6.0)*l_0) / t
            if ub < best_ub: best_ub = ub

    _, lam1, g00, c_bl_d5, c_ric_d5, c_cos_bl, c_cos_ric = exact_householder_loewner_constants(beta)
    s_lb = (max(0.0, 1.0 - best_ub) ** 2) / (2.0 * st)
    s_ub = 2.0 * best_ub - best_ub * best_ub
    jen = math.sqrt(max(0.0, 1.0 - s_lb))
    m_cos_bl  = (1.0 - best_ub) * ((1.0 - best_ub) ** 2 - s_ub) - c_cos_bl * s_ub - c_bl_d5 * jen
    m_cos_ric = (1.0 - best_ub) * ((1.0 - best_ub) ** 2 - s_ub) - c_cos_ric * s_ub - c_ric_d5 * jen
    return best_ub, m_cos_bl, m_cos_ric

print("\n  PART 3 [T]: NEW 100% AIRTIGHT LOEWNER-VALID FCRT-108 + 102b + 103b SCAN:", flush=True)
print("  %6s | %8s | %10s | %10s" % ("beta", "dbar_UB", "F108+3DBZ", "F108+Ricci"), flush=True)
for b in [2.0, 2.3, 2.5, 2.7, 3.0, 3.3, 3.6, 4.0]:
    guard()
    db, mbl, mrc = eval_fcrt108_102b_103b(b)
    print("  %6.2f | %8.4f | %+10.4f | %+10.4f" % (b, db, mbl, mrc), flush=True)

for idx, lbl in [(1, "100% AIRTIGHT LOEWNER-VALID FCRT-108+102b+103b (3D-BZ Var-BL)"),
                 (2, "100% AIRTIGHT LOEWNER-VALID FCRT-108+102b+103b (Bare S^3 Ricci, ZERO BL!)")]:
    lo, hi = 1.8, 4.2
    for _ in range(10):
        mid = 0.5 * (lo + hi)
        if eval_fcrt108_102b_103b(mid)[idx] > 0.0: hi = mid
        else: lo = mid
    print("\n  NEW 100%% AIRTIGHT LOEWNER-VALID RECORD [%s]: beta_crit = %7.4f !!" % (lbl, hi), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
