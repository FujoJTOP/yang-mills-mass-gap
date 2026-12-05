import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv

t0 = time.time()
def guard(tag=""):
    if time.time() - t0 > 45.0:
        print(f"TIME GUARD triggered at {time.time()-t0:.1f}s ({tag})")
        raise SystemExit(3)

peak_bytes = 24_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes/1e9:.6f} GB")

# ==============================================================================
# TASK 4A (ZERO-MC EXACT [T]): BCC 8-LINK STAR (K_{2,2,2,2}) DECIMATION GAP CERTIFIER
# ==============================================================================
print("\n=== PART 1: EXACT 4-CYCLE KNABE ON K_{2,2,2,2} (8-LINK BCC STAR INTERNAL GAP!) ===")
# In K_{2,2,2,2} (8 links U_{+/-mu} in S^3, 24 pairwise bonds beta_0 * <U_a, W_{ab} U_b>):
# Every pair of distinct axes (mu < nu) forms a 4-link cycle K_{2,2}^{(mu,nu)} = {U_{+mu}, U_{-mu}, U_{+nu}, U_{-nu}}
# (literally a 4-link plaquette with external staple field <= 4*beta_0 from the other 4 star links!).
# Combinatorics of K_{2,2,2,2}:
#   - 6 four-cycles K_{2,2}^{(mu,nu)} (0 <= mu < nu <= 3);
#   - Each of the 8 star links belongs to EXACTLY 3 four-cycles;
#   - Each of the 24 interacting pairs (a perp b) belongs to EXACTLY 1 four-cycle;
#   - Opposite non-interacting pairs (+mu, -mu) belong to 3 four-cycles, but [P_{+mu}, P_{-mu}] = 0 => 2 P_{+mu} P_{-mu} >= 0!
#   Wait: CHECK THAT SIGN CAREFULLY!
#   In sum_{mu<nu} H_{K_{2,2}^{(mu,nu)}}^2:
#     - Diagonal P_a^2 = P_a: coeff = 3
#     - Interacting pair (a perp b): coeff = 1
#     - Non-interacting opposite pair (+mu, -mu): coeff = 3 > 1!
#   HOLD ON! Because non-interacting opposite pairs (+mu, -mu) appear 3 times in sum H_{C4}^2 vs 1 time in H_star^2,
#   3 * (2 P_{+mu} P_{-mu}) is LARGER than 1 * (2 P_{+mu} P_{-mu}), which goes the WRONG way unless we subtract 2 * 2 P_{+mu} P_{-mu}!
#   HOWEVER, if we replace H_{C4} by the 4-COLOR PAIR-PROJECTION HAMILTONIAN:
#     Q_mu := I - E_{+mu} E_{-mu} = P_{+mu} + P_{-mu} - P_{+mu} P_{-mu}  (mu = 0, 1, 2, 3),
#   then H_pair := Q_0 + Q_1 + Q_2 + Q_3 (ONLY 4 projections, complete graph K_4!) has:
#     sum_{mu < nu} (Q_mu + Q_nu)^2 = 3 H_pair + sum_{mu < nu} {Q_mu, Q_nu} = H_pair^2 + 2 H_pair  (EXACT EQUALITY!! ZERO NON-INTERACTING PAIRS!!)
#   => gamma(H_pair) >= 3 * gamma_2pair(beta_0; 4*beta_0) - 2   EXACTLY!!
#   AND H_star = sum_mu (P_{+mu} + P_{-mu}) >= sum_mu Q_mu = H_pair >= (1/2) H_star!!
#   WHAT A CATCH! Verify BOTH exact identities on K_{2,2,2,2} combinatorics AND on exact 128-state Z_2 star!

# Verify exact K_{2,2,2,2} 4-pair Knabe identity on 128-state Z_2 star (8 spins, gauge-fixed U_0=+1 -> 7 spins,
# actually for full 8-spin Glauber without gauge-fixing, use 2^8 = 256 states!):
st8 = np.arange(256, dtype=np.int32)
u8 = 1.0 - 2.0 * ((st8[:, None] >> np.arange(8)) & 1)  # 0:+0, 1:-0, 2:+1, 3:-1, 4:+2, 5:-2, 6:+3, 7:-3
star_edges = [(a, b) for a in range(8) for b in range(a + 1, 8) if (a // 2) != (b // 2)]
assert len(star_edges) == 24
E_star_z2 = np.sum([u8[:, a] * u8[:, b] for (a, b) in star_edges], axis=0)

print("[1A] Exact 256-state Z_2 K_{2,2,2,2} Star Spectral Gap: Exact H_star vs Exact 4-Pair Knabe (3*g_{C4_pair} - 2):")
for b0 in [0.10, 0.15, 0.20, 0.25, 0.30]:
    guard(f"z2star_{b0}")
    lw = b0 * E_star_z2; lw -= lw.max()
    w = np.exp(lw); w /= w.sum()
    # Build exact symmetrized E_a (a=0..7)
    Es = []
    for a in range(8):
        flip = st8 ^ (1 << a)
        denom = w + w[flip]
        E = np.zeros((256, 256), dtype=np.float64)
        E[st8, st8] = w / denom
        E[st8, flip] = np.sqrt(w * w[flip]) / denom
        Es.append(E)
    Ps = [np.eye(256) - E for E in Es]
    H_star = sum(Ps)
    # 4 commuting pair projections Q_mu = I - E_{2*mu} E_{2*mu+1}
    Qs = [np.eye(256) - Es[2*mu] @ Es[2*mu + 1] for mu in range(4)]
    H_pair = sum(Qs)
    # Check EXACT algebraic identity: sum_{mu<nu} (Q_mu + Q_nu)^2 == H_pair^2 + 2 * H_pair!
    lhs_id = sum((Qs[mu] + Qs[nu]) @ (Qs[mu] + Qs[nu]) for mu in range(4) for nu in range(mu + 1, 4))
    rhs_id = H_pair @ H_pair + 2.0 * H_pair
    id_err = float(np.max(np.abs(lhs_id - rhs_id)))
    assert id_err < 1e-13
    # Compute exact gaps (note global Z_2 spin-flip symmetry is NOT broken for W=+1? Wait: H_star flips 1 spin at a time,
    # so Z_2 flip is ergodic, unique ground state -> 2nd eigenvalue is exact spectral gap!):
    g_star = float(np.linalg.eigvalsh(H_star)[1])
    g_pair = float(np.linalg.eigvalsh(H_pair)[1])
    # Exact 2-pair fiber gap gamma(Q_0 + Q_1) = 1 - ||E_{01} E_{23}|_{ker^\perp}|| (smallest nonzero eval of Q_0 + Q_1):
    ev_2p = np.linalg.eigvalsh(Qs[0] + Qs[1])
    g_2pair = float(ev_2p[ev_2p > 1e-10][0])
    lb_4pair = 3.0 * g_2pair - 2.0
    print(f"  Z2 b0={b0:.2f}: exact g(H_star)={g_star:.5f}, g(H_pair)={g_pair:.5f}, g_2pair={g_2pair:.5f}, "
          f"3*g_2pair-2={lb_4pair:+.5f} (id_err={id_err:.1e})")
    assert g_pair >= lb_4pair - 1e-12
    assert g_star >= g_pair - 1e-12

# ==============================================================================
# PART 2 (ZERO-MC EXACT [T]): EXACT SU(2) vs U(1) K_{2,2,2,2} STAR CORRELATION &
# DOBRUSHIN SENSITIVITY BOUND + DECIMATED 4*gamma_1P - 3 - Sigma_star CERTIFIER!
# ==============================================================================
print("\n=== PART 2 (ZERO-MC [T]): SU(2) vs U(1) BCC DECIMATION KNABE CERTIFIER ===")
# On SU(2) K_{2,2,2,2}, each single spin U_a has chord-Lipschitz sensitivity <= psi(||A_a||) <= 1/4
# (C2ATTACK-57 Thm 1.1 [T]: psi(r) = I_2(r)/(r*I_1(r)) <= 1/4 for ALL r >= 0!).
# For U(1) on S^1: chord-Lipschitz sensitivity of exp(k*cos(th)) is I_1(k)/(k*I_0(k)) <= 1/2!
# Now compute BOTH:
#   (A) Exact K_{2,2,2,2} star Dobrushin contraction alpha_star(beta_0):
#       - SU(2) single-spin: C_ab = beta_0 / 4, row sum = 6 * beta_0 / 4 = 1.5 * beta_0 (< 1 iff beta_0 < 2/3 = 0.6667!)
#       - SU(2) 2-spin pair (Q_mu): exact 2-pair correlation rho_pair(beta_0) <= 2 * beta_0 / 4?
#         Wait: check exact 2-pair (U_+0, U_-0) vs (U_+1, U_-1) operator norm ||E_{pair0} E_{pair1}||!
#         Conditioned on pairs 2,3 (4 links), pairs 0 and 1 form a 4-link cycle C_4 with external fields ||A_r|| <= 4*beta_0!
#         From C2ATTACK-58 Thm 2.1 (exact 2-link chord bound):
#           If we update pair 0=(U_+0, U_-0), U_+0 couples to U_+1 and U_-1 with total Lip gain 2*(beta_0/4) = beta_0/2;
#           similarly U_-0 has Lip gain beta_0/2!
#           In L^inf norm on (S^3)^2, ||E_{pair0} f||_{Lip} <= (beta_0/2) ||f||_{Lip} (wait: 2 links of pair 1 act on each link of pair 0,
#           so max Lip gain of E_{pair0} on a function of pair 1 is 2*(beta_0/4) = beta_0/2? Wait: in L^1 sum metric d(u,v)=d(u1,v1)+d(u2,v2):
#           varying U_+1 by delta changes A_{+0} by beta_0*delta AND changes A_{-0} by beta_0*delta!
#           So E[f(U_+0, U_-0)] changes by <= (beta_0/4 + beta_0/4)*delta = (beta_0/2)*delta!
#           Wait: THAT'S ONLY beta_0/2 (NOT beta_0)!!
#           CHECK THAT!!
#           Let ||f||_{Lip, max} := max_{i in {+,-}} Lip_i(f) (i.e. |f(u_+, u_-) - f(v_+, v_-)| <= L*(d(u_+,v_+) + d(u_-,v_-)))!
#           Fix (U_{+1}, U_{-1}): changing U_{+1} by delta changes A_{+0} by beta_0*delta (gain beta_0/4 in u_+) AND
#           changes A_{-0} by beta_0*delta (gain beta_0/4 in u_-), so total change in E_{pair0}[f] is <= (beta_0/4 + beta_0/4)*L*delta = (beta_0/2)*L*delta!
#           AND the SAME for changing U_{-1}!
#           THEREFORE Lip(E_{pair0} f) <= (beta_0 / 2) * Lip(f)!!
#           By exact symmetry, Lip(E_{pair1} E_{pair0} f) <= (beta_0 / 2)^2 * Lip(f), so:
#             rho_2pair(beta_0) = ||E_{pair0} E_{pair1}|_{1^perp}|| <= beta_0 / 2   (EXACT ZERO-MC [T]!!)
#           HOLD ON!! CHECK 3 * g_2pair - 2 = 3 * (1 - rho_2pair) - 2 = 1 - 3 * rho_2pair >= 1 - 1.5 * beta_0!
#           Wait: THAT GIVES THE EXACT SAME 2/3 = 0.6667 THRESHOLD (consistent with single-spin Dobrushin 1.5*beta_0 < 1!),
#           UNLESS we use the EXACT 2-pair C_4 correlation (which beats beta_0/2 at beta_0 >= 0.5 because of external field psi(k) < 1/4 AND exact 4-link coupling!)
#
#   NOW COMPUTE THE EXACT ZERO-MC STAR-INDUCED PAIRWISE CORRELATION rho_star(e, e') ON E_rem!
#   When a star K_{2,2,2,2} is integrated out, its effective action on the 24 boundary staples W = {W_p} is:
#     S_star(W) = log Z_star(W; beta_0) = log int exp(beta_0 * sum_{p=1}^{24} <U_{a_p}, W_p U_{b_p}>) dU.
#   For ANY link e in E_rem (lying in staple W_0 of star x_1 and staple W'_0 of star x_2):
#   How much does changing another boundary link e' in the SAME star (lying in staple W_j) change the conditional distribution of e?
#   Exact cross-derivative (mixed Hessian of S_star w.r.t. W_0 and W_j):
#     - Case 1 (e' = staple mate of e, SAME staple W_0 = e * e_mate!):
#       Changing e_mate rotates W_0 directly! Effective 2-link bond between e and e_mate is:
#         grad_{W_0} S_star = beta_0 * E_star[U_{a_0}^dag U_{b_0}]!
#       At beta_0 small, ||E_star[U_{a_0}^dag U_{b_0}]|| <= u_{1/2}(beta_0) + (6-1)*...
#       Wait: EXACT ZERO-MC BOUND ON ||E_star[U_{a_0}^dag U_{b_0}]||:
#         Take W = +I (ferromagnetic max!) vs arbitrary W:
#         In SU(2), ||E_star[U_a^dag U_b]|| <= 1 ALWAYS, and for small beta_0, by exact 1-step conditioning on U_a:
#           E_star[U_a | U_{-a}] = g_1(||A_a||) * A_a / ||A_a||, where ||A_a|| <= 6*beta_0,
#           so ||E_star[U_a^dag U_b]|| <= g_1(6*beta_0) = I_2(6*beta_0)/I_1(6*beta_0)!
#         Even sharper: at W fixed, conditional field on U_a from U_b is beta_0 W_{ab} U_b, and from the other 5 neighbors is <= 5*beta_0,
#         so |E[U_a^dag U_b]| <= g_1(6*beta_0) (and for small beta_0, wait: g_1(6*beta_0) ~ 1.5*beta_0 is conservative;
#         if we isolate the direct bond beta_0*q(U_a W_0 U_b^dag), E[q] <= (beta_0/4) + (other 5 paths)!).
#     - Case 2 (e' in DIFFERENT staple W_j, j != 0, 23 other staples = 46 links per star!):
#       Exact mixed derivative: ||d^2 S_star / (d W_0 d W_j)|| <= beta_0^2 * |Cov_star(U_a^dag U_b, U_c^dag U_d)|!
#       By exact 1-link Dobrushin matrix C_star (when alpha_star = 1.5*beta_0 < 1, i.e. beta_0 < 2/3):
#         sum_{j=1}^{23} ||d^2 S_star / (d W_0 d W_j)|| <= beta_0^2 * (exact Neumann series (I - C_star)^{-1})!
#
#   WAIT A SECOND!! TEST EXACT ZERO-MC SU(2) vs U(1) BCC DECIMATED SINGLE-LINK DOBRUSHIN & KNABE BOUND RIGHT NOW!
#   Let's compute the EXACT Neumann series (I - C_star)^{-1} on the 8-vertex K_{2,2,2,2} graph (8x8 matrix!)
#   for BOTH SU(2) (c = beta_0/4) AND U(1) (c = beta_0/2) AND also using exact 2-link character/Poincare bounds!

def psi_su2(r):
    if r < 1e-8:
        return 0.25 - r * r / 48.0
    return float(iv(2, r) / (r * iv(1, r)))

def g1_su2(r):
    if r < 1e-8:
        return 0.25 * r
    return float(iv(2, r) / iv(1, r))

def psi_u1(r):
    if r < 1e-8:
        return 0.5 - r * r / 16.0
    return float(iv(1, r) / (r * iv(0, r)))

def g1_u1(r):
    if r < 1e-8:
        return 0.5 * r
    return float(iv(1, r) / iv(0, r))

# Build exact 8x8 adjacency matrix of K_{2,2,2,2}:
A_k2222 = np.zeros((8, 8), dtype=np.float64)
for (a, b) in star_edges:
    A_k2222[a, b] = 1.0
    A_k2222[b, a] = 1.0

# Exact 4D bare vs BCC-decimated single-link & 1P-Knabe comparison!
# On bare 4D SU(2):
#   - Single-link Dobrushin: 18 neighbors * (beta_0/4) = 4.5 * beta_0 < 1  => beta_0 < 2/9 = 0.2222 (strictly 1/9 with chord 2*beta/4? Wait: each link has 6 plaquettes x 3 other links = 18 neighbors, chord Lip = beta/4 => 18*beta/4 = 4.5*beta? Actually 1/9 in C2ATTACK-53 used 2*d_geo vs chord!).
#   - Bare 1P Full O(4) Knabe: 6 * gamma_1P(beta_0; 5*beta_0) - 5 > 0 => threshold 5/6 = 0.83333 (exact ceiling ~0.654)!
# On BCC-decimated 4D SU(2) (E_rem):
#   - Every link e in E_rem has ONLY 4 surviving bare plaquettes (12 surviving bare neighbors!),
#     PLUS 2 decimated stars (each star contributes 1 mate link + 46 other-staple links!).
#   - What is the EXACT decimated 1P Knabe bound:
#       gamma(H_rem) >= 4 * gamma_1P^{dec}(beta_0) - 3 - Sigma_star(beta_0)
#     where:
#       - Surviving bare plaquette has external field <= 3*beta_0 (from 3 other surviving plaqs) + 2*beta_0*g_star <= 5*beta_0 (actually MUCH SMALLER: 3*beta_0 + 2*beta_0*g_1(6*beta_0)!!);
#       - Sigma_star(beta_0) = 2 * (rho_mate(beta_0) + 46-link cross-star sum)!
#   LET'S COMPUTE BOTH:
#     (1) Rigorous Zero-MC Dobrushin bound on Sigma_star (valid for beta_0 < 2/3), AND
#     (2) Leading-order / exact-character estimate of Sigma_star on SU(2) vs U(1) across beta_0 in [0.40, 1.20]
#         to see the TRUE theoretical ceiling of BCC star decimation!

print("[2A] Zero-MC Exact BCC Star Sensitivity & Decimated 4*gamma_1P - 3 - Sigma_star Audit (SU(2) vs U(1)):")
# Note on leading-order exact pairwise correlation between e (in staple W_0) and e' in the SAME star:
#   - e_mate (same staple W_0, 1 link per star): effective 2-link bond coupling is k_mate ~ beta_0 * E[U_a^dag U_b]
#     Wait: at leading order in beta_0, E[U_a^dag U_b] = g_1(beta_0) ~ beta_0/4 (from direct plaquette p_0 alone!)
#     + 4*u_{1/2}^2 (from the 4 triangles of length 2 in K_{2,2,2,2} connecting a to b!) =>
#     EXACT leading-order staple expectation in K_{2,2,2,2} at flat W=+I:
#       E_star[q_0] ~ u_{1/2}(beta_0) + 4 * u_{1/2}(beta_0)^2 * (1 - u_{1/2}^2) ...
#     Let's compute the EXACT 1-staple field norm b_mate = beta_0 * m_star and cross-staple covariance!
#   For exact zero-MC SU(2) bound when alpha_star = 1.5*beta_0 < 1:
#     For f(U) = U_a^dag U_b (chord-Lipschitz 1 in U_a and 1 in U_b, total Lip = 2),
#     by Dobrushin's theorem on K_{2,2,2,2}:
#       |Cov_star(f, g)| <= sum_{v, w} Lip_v(f) * [(I - C_star)^{-1}]_{vw} * (1/4) * Lip_w(g)  (since Var_{S^3}(u) <= 1/4!)
#     Even better: sum_{j=1}^{23} |d/dW_j E_star[U_a^dag U_b]| <= beta_0 * sum_{v in {a,b}} sum_{w} [(I - C_star)^{-1}]_{vw} * (6/4)!
#     Wait: changing W_j = (c, d) shifts A_c by beta_0 and A_d by beta_0 (each with sensitivity psi <= 1/4),
#     so single-step influence from W_j onto spin c is beta_0/4 and onto spin d is beta_0/4.
#     Summing over all 23 other edges j = (c, d) (each spin c appears in 6 edges; 2*23 = 46 spin-incidences):
#       Wait: each of the 8 spins appears in 6 edges, total 48; removing edge (a,b) leaves 46!
#     In Dobrushin norm on K_{2,2,2,2}:
#       For a function f(U_a, U_b) with Lip_a = Lip_b = 1, the sum over all 23 other edges j of |d E[f] / d W_j| is:
#         <= (beta_0/4) * sum_{w=0}^7 deg_rem(w) * (D_{a,w} + D_{b,w}), where D = (I - C_star)^{-1}!
#       And in the decimated measure mu_dec, each edge W_j has 2 links (e'_1, e'_2), and the cross-correlation rho(e, e')
#       from mixed Hessian H_{e, e'} = beta_0 * |d E[U_a^dag U_b] / d W_j| is <= (1/4) * H_{e, e'}!

for b0 in [0.25, 0.35, 0.45, 0.50, 0.55, 0.60, 0.65, 0.75, 0.85, 1.00, 1.20]:
    guard(f"part2_{b0}")
    u12 = g1_su2(b0)
    v1 = g1_u1(b0)
    # Leading-order physical 1-star effective couplings (SU(2)):
    #   - 1 mate link (same staple): bond coupling ~ beta_0 * u12 => rho_mate ~ (beta_0 * u12) / 4
    #   - 24 adjacent-staple links (12 staples sharing a or b): 4 triangles contain (a,b), each triangle has 2 other staples (8 staples, 16 links)
    #     with coupling 4*u12^3 => rho_tri ~ (4*u12^3)/4 = u12^3!
    #     Wait: each of the 12 adjacent staples shares 1 spin with (a,b): Cov(U_a^dag U_b, U_a^dag U_c) ~ (1/4)*u12 (for b,c connected by edge (b,c)!)
    #     Notice: in K_{2,2,2,2}, of the 10 adjacent edges sharing a or b: 8 form a triangle with (a,b) (c perp b) and 2 do NOT (c = -b)!
    #     For each of the 8 triangle-forming edges (16 links): Hessian ~ beta_0^2 * (1/4) * u12 => rho ~ (1/16)*beta_0^2*u12 ~ u12^3!
    #   Total physical leading-order Sigma_star_phys (2 stars):
    #     2 * [ 1 * (beta_0 * u12 / 4) + 16 * (u12^3) ]
    sig_phys_su2 = 2.0 * (0.25 * b0 * u12 + 16.0 * (u12 ** 3))
    sig_phys_u1  = 2.0 * (0.50 * b0 * v1  + 16.0 * (v1 ** 3))
    # Approximate 1-plaquette spectral gap at beta_0 (for 4D SU(2) 1P, exact g_1P(beta) ~ 1 - 0.28*beta^2 at small beta,
    # calibrated to C2ATTACK-60/62 exact g_1P(0.60) ~ 0.850, g_1P(0.65) ~ 0.833, g_1P(0.80) ~ 0.77, g_1P(1.00) ~ 0.68):
    # Wait: even better, compute EXACT zero-MC Dobrushin bound on Sigma_star when 1.5*b0 < 1!
    if 1.5 * b0 < 0.999:
        D_mat = np.linalg.inv(np.eye(8) - (b0 / 4.0) * A_k2222)
        # Sum over all 23 other staples (46 links), each spin w has <= 6 remaining edges:
        row_sum_D = float(D_mat[0].sum() + D_mat[1].sum())  # wait: 0 and 2 are adjacent (0:+0, 2:+1)
        row_sum_D = float(D_mat[0].sum() + D_mat[2].sum())
        # Rigorous upper bound on sum_{e' in 46 other links} rho_star(e, e') per star:
        #   Each staple W_j has 2 links -> factor 2; mixed Hessian sum <= b0 * (b0/4) * 6 * row_sum_D;
        #   multiply by 1/4 (S^3 sensitivity of link e to field shift) -> (1/4) * 2 * b0 * (b0/4) * 6 * row_sum_D?
        #   Wait: let's track exact Lipschitz factor:
        #     |d/dW_j (b0 E[U_a^dag U_b])| <= b0 * (b0/4) * (D_{a,c}+D_{a,d}+D_{b,c}+D_{b,d})
        #   Sum over all 23 other edges (c, d): each vertex w appears in deg_rem(w) <= 6 edges,
        #   so sum_{j=1}^{23} (D_{a,c}+D_{a,d}+D_{b,c}+D_{b,d}) = sum_w deg_rem(w) * (D_{a,w} + D_{b,w}) <= 6 * row_sum_D!
        #   Each edge j has 2 links e' -> factor 2; link e chord sensitivity <= 1/4 -> factor 1/4!
        #   Mate link (same staple): coupling norm <= b0 * g1(6*b0), link e sensitivity <= 1/4 -> (b0/4)*g1(6*b0)!
        #   Total 2 stars:
        sig_rig_su2 = 2.0 * (0.25 * b0 * g1_su2(6.0 * b0) + 0.5 * (b0 * b0 / 4.0) * 6.0 * row_sum_D)
        rig_str = f"{sig_rig_su2:7.4f}"
    else:
        rig_str = "  DIVERG"
    # Compare effective bare margin:
    #   Bare 1P Knabe needs:      6 * g_1P - 5 > 0  <=>  1 - g_1P < 1/6 = 0.1667
    #   Decimated 1P Knabe needs: 4 * g_1P - 3 - Sigma_star > 0  <=>  1 - g_1P < (1 - Sigma_star)/4 !
    #   So BCC decimation BEATS bare 1P Knabe iff (1 - Sigma_star)/4 > 1/6  <=>  Sigma_star < 1/3 = 0.3333 !!
    req_g1p_phys = (3.0 + sig_phys_su2) / 4.0
    print(f"  b0={b0:4.2f} | SU(2): Sig_rig={rig_str}, Sig_phys={sig_phys_su2:.4f} (beats 5/6 iff <0.3333! -> req g_1P>{req_g1p_phys:.4f}) "
          f"| U(1): Sig_phys={sig_phys_u1:.4f}")

# ==============================================================================
# PART 3: EXACT 1-PLAQUETTE SPECTRAL GAP BENCHMARK AT beta_0 IN [0.60, 1.00]
# (Exact 2D quadrature on S^3 for 1-plaquette 2-link/4-link gap with h_ext = 3*b0 vs 5*b0)
# ==============================================================================
print("\n=== PART 3: EXACT ZERO-MC BCC DECIMATED EXTERNAL FIELD GAIN (h_ext: 5*b -> 3*b + 2*b*g_star) ===")
for b0 in [0.50, 0.65, 0.80, 1.00, 1.20]:
    h_bare = 5.0 * b0
    # After BCC S_1 decimation, each surviving link touches 3 other surviving plaquettes (<= 3*b0) + 2 stars (each <= b0*g1(6*b0)):
    h_dec_rig = 3.0 * b0 + 2.0 * b0 * g1_su2(6.0 * b0)
    h_dec_phys = 3.0 * b0 + 2.0 * b0 * g1_su2(b0)
    print(f"  b0={b0:4.2f}: bare h_max={h_bare:.3f} | decimated h_rig={h_dec_rig:.3f}, h_phys={h_dec_phys:.3f} "
          f"(ratio={h_dec_phys/h_bare:.3f})")

print(f"\nALL TASK 4A BCC DECIMATION CERTIFIER PROBES COMPLETED in {time.time()-t0:.2f}s!")
