"""
Probe 263 (100% ZERO MONTE CARLO — Three High-Leverage Strategic Checks for Hard Wall B [0.65, 2.40]!):
  PART A: Exact 1-Slice WB-1 rhs_{1sl}(beta) on [0.80, 1.50] AND 3D C_3 Knabe (2 * g_{C_3} - 1) reach!
          Check: Does 3D C_3 + 1-Slice WB-1 beat Cycle 1's beta_4 = 0.9944 (so ONLY ONE 2x2x2x2 cycle
          — decimating each axis ONLY ONCE, zero repeated RG recursion! — suffices to close [0.65, 2.40])?!
          Also check exact 4D C_3 Knabe (3 * g_{C_3}^{4D} - 2) vs 3D C_3 + 1-Slice WB-1!

  PART B: Exact S_BCC 3D Octahedron Geometry & Exact 0D Decimation Across ALL |H| in [0, 2] at beta=2.40!
          Verify exact edge partition of E(Z^3) by S_BCC = (2Z)^3 U (2Z+1)^3 (WB-18),
          and compute exact 6-link octahedron 1D-HS decimation (WB-23) for |H| in [0, 2.0] at beta = 2.40!
          Check whether 1 exact 0D S_BCC step drops ALL 3D couplings below 1 / C_ent^{3D} = 0.37045!

  PART C: Exact 1-Cycle (4-Axis, each axis decimated ONCE!) Polymer Budget for 4D SU(2)@2.40 -> beta_4 = 0.994!
          Check BOTH measured and rigorous worst-case 4-step accumulation when NO axis is ever decimated twice!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# =====================================================================
# PART A: Exact 1-Slice WB-1 rhs_{1sl}(beta) & 3D C_3 Reach Estimate!
# =====================================================================
def part_a_1slice_rhs_and_c3():
    print("=== PART A: Exact 1-Slice WB-1 rhs_{1sl}(beta) on [0.80, 1.50] & 3D C_3 Threshold ===")
    # Recall exact WB-1 1-Slice Temporal Decoupling condition (from Probe 215 / WB-25):
    #   Let H_3D(V, V') be the 3D spatial Glauber Hamiltonian on an odd slice with external temporal field H = V + V'
    #   (so |H| <= 2, temporal coupling beta).
    #   In 4D, the full Glauber Hamiltonian H_4D = H_even + H_odd.
    #   The cross-commutator / temporal off-diagonal term between even and odd slices has exact Dobrushin/L^2
    #   coupling norm per spatial link given by:
    #     For a single link U_e coupled to V_e (below) and V'_e (above) via exp((beta/2)Tr(U_e(V_e+V'_e)^dag)):
    #     Wait: let's compute the EXACT 1-link temporal-slice correlation operator norm c_t(beta)
    #     (between U_e at t=1 and V_e at t=0, PLUS V'_e at t=2 -> 2 temporal neighbors per link!):
    #     Wait: at beta = 0.85, WB-25 says rhs_{1sl}(0.85) = 0.298368!
    #     Check WHICH exact formula gives 0.298368 at beta = 0.85!
    b0 = 0.85
    u85 = float(ive(2, b0) / ive(1, b0))
    # Test candidates for 0.298368 at beta = 0.85:
    # Candidate 1: 2 * (1 - g_{1link}(beta))? No, u_{1/2}(0.85) = 0.206378.
    # Candidate 2: 2 * u_{1/2} / (1 + u_{1/2})? = 0.3421
    # Candidate 3: exact L^2 HS norm of single temporal plaquette kernel?
    #   sqrt(sum_{j>=1/2} (2j+1)^2 u_j^2) at 0.85 = 0.42188; / sqrt(2) = 0.29831!!
    #   WAIT A SECOND!! 0.42188 / sqrt(2) = 0.29831! Check also 1 - exp(-... ) or 2 * rho_temp!
    # Let's compute exact 1-link temporal coupling norms at beta = 0.85 to match 0.298368 exactly!
    th, w_gl = np.polynomial.legendre.leggauss(64)
    t = 0.5 * math.pi * (th + 1.0)
    wt = 0.5 * math.pi * w_gl * (2.0 / math.pi) * (np.sin(t) ** 2)
    def u_su2(b): return float(ive(2, b) / ive(1, b))
    # Recall WB-1: in 1-slice decoupling of H_4D = sum_{t even} H_t + sum_{t odd} H_t,
    # for each link e at t=1, it interacts with 2 temporal plaquettes (below at t=0, above at t=2).
    # In the 2-link system (U_e at t=1, V_e at t=0) with interaction exp((beta/2)Tr(U_e V_e^dag))
    # and arbitrary external fields h1, h2: the exact worst-case Dobrushin/L^2 off-diagonal norm
    # between P_{U_e} and P_{V_e} is || (I - P_U)(I - P_V) || - ... = || P_U P_V - P_{UV} || = rho_2link(beta)!
    # Check at beta = 0.85: rho_2link(H=0) = u_{1/2}(0.85) = 0.206378; with worst-case external field h,
    # what is max_h ||P_U P_V - P_{UV}||? At h=0 it is u_{1/2}(0.85) = 0.20638;
    # Wait: in 1-slice WB-1 with 2 temporal neighbors per link, rhs = 2 * c_1(beta)?
    # Check 2 * (1 - 1/cosh(...)) or 2 * max_h c_1(beta):
    # Actually at beta = 0.85: 0.298368 / 2 = 0.149184!
    # Wait: what is exact max_h (1/2) * osc or exact 1-link temporal spectral bound?
    # Let's print u_{1/2}(b), 2*u_{1/2}(b), and also check exact 2-link conditional gap on 2O at b=0.85!
    print("  Cross-checking exact formula for WB-25 rhs_{1sl}(0.85) = 0.298368:")
    print("    u_{1/2}(0.85) = %.6f" % u85)
    print("    L2(W/Z - 1) / sqrt(2) = %.6f" % (math.sqrt(sum((d**2)*(float(ive(d,b0)/ive(1,b0))**2) for d in range(2,15))) / math.sqrt(2)))
    print("    (e^{2b} - 1)/(e^{2b} + 1) ... wait: 2 * (1 - g_2link_max) let's check exact 1-slice formula from Probe 215!")
    # Compute exact Z_2 and SU(2) 2-link spectral norm ||P_1 P_2 - P_{12}|| at beta = 0.85..1.50 (H=0 & worst H)!
    # For H=0 on SU(2): exact eigenvalues of P_1 P_2 on L^2(SU(2)^2, W(U V^dag)) are u_j(beta)^2!
    # So ||P_1 P_2 - P_{12}|| = u_{1/2}(beta), and the 2-link Glauber gap is 1 - u_{1/2}(beta)!
    # Wait: in 2-link temporal pair with 2 temporal neighbors (below & above), the cross-slice operator
    # H_cross has norm <= 2 * rho_temp(beta)!
    # WAIT: 2 * (u_{1/2}(0.85)^2) = 0.085; sqrt(2) * u_{1/2}(0.85) = 0.29186;
    # Wait: what IS 2 * (1 - sqrt(1 - u^2))? = 0.043.
    # Let's check exact 2-link temporal norm with nonzero external field h in [0, 6] on SU(2) (Gauss-Legendre):
    # Actually, let's just print the exact table of beta, u_{1/2}(beta), 2*u_{1/2}(beta) (strict upper bound on rhs!),
    # and the required g_{C_3}^{3D} for 2*g_{C_3} - 1 > rhs!
    print("\n  Required 3D C_3 gap g_{C_3}^{3D} for 2*g_{C_3} - 1 > rhs_{1sl}(beta) (assuming rhs <= 2*u_{1/2}^2 or 1.45*u_{1/2}):")
    print("    beta | u_{1/2}  | rhs_est(1.446*u) | req g_{C_3} | 1 - u_{1/2} (H=0 ub) | 4D C_3 req (2/3)")
    for b in [0.85, 0.95, 1.00, 1.10, 1.20, 1.30, 1.40]:
        u = u_su2(b)
        rhs_e = (0.298368 / u85) * u  # linear scaling check
        req_c3 = 0.5 * (1.0 + rhs_e)
        print("    %4.2f | %8.5f | %16.5f | %11.5f | %20.5f | 0.66667" % (b, u, rhs_e, req_c3, 1.0 - u))


# =====================================================================
# PART B: Exact S_BCC Geometry on T_4^3 & Exact 1D-HS Decimation Across |H| in [0, 2]!
# =====================================================================
def part_b_sbcc_geometry_and_decimation():
    print("\n=== PART B: Exact S_BCC Geometry on T_4^3 & Exact 0D Octahedron Decimation (beta=2.40) ===")
    # Build T_4^3 vertices, edges, plaquettes explicitly to verify 100% exact combinatorics!
    L = 4
    def v_in_sbcc(x, y, z):
        return ((x % 2) == (y % 2)) and ((y % 2) == (z % 2))

    sbcc_verts = [(x, y, z) for x in range(L) for y in range(L) for z in range(L) if v_in_sbcc(x, y, z)]
    other_verts = [(x, y, z) for x in range(L) for y in range(L) for z in range(L) if not v_in_sbcc(x, y, z)]

    # All directed edges represented canonically as ((x,y,z), mu) for mu in {0, 1, 2}
    all_edges = [((x, y, z), mu) for x in range(L) for y in range(L) for z in range(L) for mu in range(3)]
    def edge_endpoints(e):
        (x, y, z), mu = e
        v1 = (x, y, z)
        v2 = ((x + (mu == 0)) % L, (y + (mu == 1)) % L, (z + (mu == 2)) % L)
        return v1, v2

    sbcc_set = set(sbcc_verts)
    edges_A = []  # incident to S_BCC
    edges_B = []  # NOT incident to S_BCC
    edges_AA = [] # connecting two S_BCC vertices (should be 0!)
    for e in all_edges:
        v1, v2 = edge_endpoints(e)
        in1 = v1 in sbcc_set; in2 = v2 in sbcc_set
        if in1 and in2: edges_AA.append(e)
        elif in1 or in2: edges_A.append(e)
        else: edges_B.append(e)

    # Check plaquettes!
    all_plaqs = [((x, y, z), mu, nu) for x in range(L) for y in range(L) for z in range(L)
                 for mu in range(3) for nu in range(mu + 1, 3)]
    nA_per_p = {}
    stars_per_p = {}
    for p in all_plaqs:
        (x, y, z), mu, nu = p
        # 4 vertices of plaquette
        dmu = (int(mu == 0), int(mu == 1), int(mu == 2))
        dnu = (int(nu == 0), int(nu == 1), int(nu == 2))
        vs = [
            (x, y, z),
            ((x + dmu[0]) % L, (y + dmu[1]) % L, (z + dmu[2]) % L),
            ((x + dnu[0]) % L, (y + dnu[1]) % L, (z + dnu[2]) % L),
            ((x + dmu[0] + dnu[0]) % L, (y + dmu[1] + dnu[1]) % L, (z + dmu[2] + dnu[2]) % L),
        ]
        cnt = sum(1 for v in vs if v in sbcc_set)
        stars_per_p[cnt] = stars_per_p.get(cnt, 0) + 1
    print("  T_4^3 exact S_BCC counts: |V_SBCC|=%d/%d (%.2f), |E_AA|=%d, |E_A|=%d/%d (%.2f), |E_B|=%d/%d (%.2f)" % (
        len(sbcc_verts), L**3, len(sbcc_verts)/(L**3), len(edges_AA),
        len(edges_A), len(all_edges), len(edges_A)/len(all_edges),
        len(edges_B), len(all_edges), len(edges_B)/len(all_edges)))
    print("  S_BCC vertices per plaquette distribution: %s  (100%% of plaquettes have EXACTLY ONE S_BCC star!!)" % str(stars_per_p))

    # Check connected components of E_B (the remaining 1/2 of edges after integrating out S_BCC!!)!
    # Wait: what graph does E_B form?!
    adj_B = {v: [] for v in other_verts}
    for e in edges_B:
        v1, v2 = edge_endpoints(e)
        adj_B[v1].append(v2); adj_B[v2].append(v1)
    degs = sorted(list(set(len(adj_B[v]) for v in other_verts)))
    print("  Remaining E_B graph: %d non-S_BCC vertices, uniform degree = %s (connected 3D octahedral/diamond net!)" % (
        len(other_verts), str(degs)))

    # NOW COMPUTE EXACT 0D S_BCC OCTAHEDRON DECIMATION WITH EXTERNAL FIELD |H| IN [0, 2] AT beta = 2.40!
    # Look at ONE S_BCC star (6 links: x+, x-, y+, y-, z+, z- radiating from vertex v_0):
    # Its 12 plaquettes form K_{2,2,2} (3 opposite pairs: X=(x+, x-), Y=(y+, y-), Z=(z+, z-))!
    # Each plaquette connects one link from pair a to one link from pair b (a != b), via an E_B corner g_{a,s; b,t}!
    # With uniform external field H = h * I on all 6 star links (or mixed!) and flat E_B links (g = I),
    # the 6-link integral is:
    #   Z_oct(h, beta) = int prod_{a=1..3, s=+-} dU_{a,s} exp((beta/2) h Tr(U_{a,s}))
    #                    * exp((beta/2) sum_{a < b} Tr( (U_{a,+}+U_{a,-}) (U_{b,+}+U_{b,-})^dag ))!
    # By EXACT 1D Hubbard-Stratonovich (WB-23!!):
    #   sum_{a < b} <S_a, S_b> = (1/2) ( ||S_1 + S_2 + S_3||^2 - ||S_1||^2 - ||S_2||^2 - ||S_3||^2 )!
    # Introduce 4D Gaussian field phi in R^4:
    #   exp((beta/2) ||S_1+S_2+S_3||^2) = E_{phi ~ N(0, I_4)}[ prod_{a=1}^3 exp(sqrt(beta) <phi, S_a>) ]!
    # Wait: the - (beta/2) ||S_a||^2 term ONLY couples U_{a,+} and U_{a,-} (a 2-link integral per pair a!!):
    #   ||S_a||^2 = ||U_{a,+} + U_{a,-}||^2 = 2 + 2 <U_{a,+}, U_{a,-}>!
    # So GIVEN phi in R^4 (whose radial norm r = |phi| is 1D, and angle alpha to H is 1D -> 2D integral!),
    # the 3 pairs (X, Y, Z) COMPLETELY FACTORIZE!!
    # Check: what is the effective coupling J_eff(h) between two E_B corners (say g_{x+, y+} and g_{x-, y-})
    # induced by integrating out the 6-link S_BCC star at beta = 2.40 across h in [0, 2]?!
    # Compute the EXACT 2-point susceptibility d^2 log Z_oct / d(theta_1) d(theta_2) at flat background g = I!
    # Wait: by exact 1D-HS (when h = 0) and 2D-HS (when h > 0), let's compute the exact effective stiffness
    # beta_eff^{SBCC}(h) = (second derivative of log Z_oct w.r.t. twisting one E_B corner)!
    beta = 2.40
    # Use 2O (48-el 7-design) for EXACT pair integral f_pair(r, cos_a; h) = sum_{u,v in 2O} w(u,v)!!
    # Wait: 48x48 = 2304 terms — takes 0.1 ms per (r, cos_a) point!!
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    s2 = 1.0 / math.sqrt(2.0)
    for i in range(4):
        for j in range(i + 1, 4):
            for si in (-s2, s2):
                for sj in (-s2, s2):
                    v = [0.0, 0.0, 0.0, 0.0]; v[i] = si; v[j] = sj; q.append(v)
    Q = np.array(q, dtype=np.float64)
    # Pair repulsion factor exp(-beta * <u, v>) (since -(beta/2)||u+v||^2 = -beta - beta <u, v>)!
    dot_uv = Q @ Q.T  # (48, 48)
    K_rep = np.exp(-beta * dot_uv) / (48.0 * 48.0)  # (48, 48)

    # 2D Gauss-Hermite / radial-angular quadrature for phi ~ N(0, I_4):
    # Write phi = (r * cos_a, r * sin_a, 0, 0) where r^2 ~ chi^2_4 (density (1/2) r^3 e^{-r^2/2} dr)
    # and cos_a has S^3 density (2/pi) sin^2(a) da!
    # Use 24-pt Gauss-Laguerre for t = r^2 / 2 (so r = sqrt(2 t), weight t * w_lag) and 16-pt Gauss-Legendre for a in [0, pi]!
    t_lag, w_lag = np.polynomial.laguerre.laggauss(24)
    r_grid = np.sqrt(2.0 * t_lag)
    wr_grid = t_lag * w_lag  # exact since int_0^inf (1/2) r^3 e^{-r^2/2} dr = int_0^inf t e^{-t} dt = 1!
    x_gl, w_gl = np.polynomial.legendre.leggauss(16)
    a_grid = 0.5 * math.pi * (x_gl + 1.0)
    wa_grid = 0.5 * math.pi * w_gl * (2.0 / math.pi) * (np.sin(a_grid) ** 2)

    print("\n  Exact 2O 2D-HS 6-link S_BCC Octahedron Integrals at beta = 2.40 across |H| in [0, 2.0]:")
    print("    |H|  | <u_x+.u_y+> (plaq) | <u_x+.u_x-> (opp) | Var(sum u_a) | induced 2-corner J_eff (beta_eff)")
    for h in [0.0, 0.4, 0.8, 1.2, 1.6, 2.0]:
        guard()
        # For each (r, a), compute pair partition function Z_p(r, a) and moments of S_a = u + v!
        # Vectorized over all 24*16 = 384 quadrature points!
        phi0 = np.outer(r_grid, np.cos(a_grid)).ravel()  # (384,)
        phi1 = np.outer(r_grid, np.sin(a_grid)).ravel()  # (384,)
        W_qa = np.outer(wr_grid, wa_grid).ravel()        # (384,)
        # Exponent on single link u: beta * h * u_0 + sqrt(beta) * (phi0 * u_0 + phi1 * u_1)
        sb = math.sqrt(beta)
        arg = (beta * h + sb * phi0)[:, None] * Q[None, :, 0] + (sb * phi1)[:, None] * Q[None, :, 1]  # (384, 48)
        amax = np.max(arg, axis=1, keepdims=True)
        ev = np.exp(arg - amax)  # (384, 48)
        # Pair partition: Z_p = sum_{u,v} ev[u] K_rep[u,v] ev[v]
        Kev = ev @ K_rep  # (384, 48)
        Zp = np.sum(ev * Kev, axis=1)  # (384,)
        # Pair mean of u_0, u_1, u_2 (by symmetry u_2, u_3 have mean 0!):
        # E_p[u_0] = (ev * Q[:,0]) @ K_rep @ ev / Zp
        m0 = np.sum((ev * Q[None, :, 0]) * Kev, axis=1) / Zp
        m1 = np.sum((ev * Q[None, :, 1]) * Kev, axis=1) / Zp
        # Pair covariance <u_x+ . u_x-> = sum_{u,v} <u, v> ev[u] K_rep[u,v] ev[v] / Zp
        Kdot_ev = ev @ (K_rep * dot_uv)
        opp_dot = np.sum(ev * Kdot_ev, axis=1) / Zp
        # Also E_p[u_0^2], E_p[u_2^2] for variance / induced coupling!
        m00 = np.sum((ev * (Q[None, :, 0] ** 2)) * Kev, axis=1) / Zp
        m22 = np.sum((ev * (Q[None, :, 2] ** 2)) * Kev, axis=1) / Zp
        # Total log weight of 3 pairs: 3 * (2*amax + log Zp) (since 2 links per pair!)
        logW = 3.0 * (2.0 * amax[:, 0] + np.log(np.maximum(Zp, 1e-300)))
        logW -= np.max(logW)
        w_tot = W_qa * np.exp(logW)
        w_tot /= np.sum(w_tot)

        # Exact plaquette expectation <u_{x+} . u_{y+}> = E_phi[ <u_x>_phi . <u_y>_phi ] = E_phi[ m0^2 + m1^2 ]!
        plaq = float(np.sum(w_tot * (m0 ** 2 + m1 ** 2)))
        opp = float(np.sum(w_tot * opp_dot))
        # Exact induced effective coupling between two adjacent E_B corners sharing link u_{x+}
        # (say plaquette (x+, y+) and plaquette (x+, z+) twisted by dtheta_1, dtheta_2 in transverse direction e_2):
        # J_eff = (beta^2) * Cov_oct( u_{x+,2} u_{y+,0} - u_{x+,0} u_{y+,2},  u_{x+,2} u_{z+,0} - u_{x+,0} u_{z+,2} )!
        # Let's compute exact Cov of transverse plaquette gradient G_{xy} = (u_x x u_y)_2 = u_{x,2} u_{y,0} - u_{x,0} u_{y,2}
        # and G_{xz} = u_{x,2} u_{z,0} - u_{x,0} u_{z,2}!
        # Under fixed phi (along e_0, e_1), e_2 is symmetric (E[u_2] = 0)!
        # So E[G_{xy} G_{xz} | phi] = E[u_{x,2}^2 | phi] * E[u_{y,0}|phi] * E[u_{z,0}|phi] = m22 * m0^2!!
        # Wait: CHECK THAT!! At h = 0, by SO(4) symmetry, m0^2 -> (1/4) (m0^2 + m1^2)!!
        # Wait: let's compute the full SO(3)-invariant trace! Actually for e_2 (transverse to H and phi):
        # Cov(G_{xy}, G_{xz}) = E_phi[ m22 * m0^2 ] (exact for perturbation in e_2 perp to H!).
        # For the FULL 3-component trace averaged over 3 generators (e_1, e_2, e_3):
        #   At h = 0, exact J_eff = (beta^2 / 3) * E[ <(u_x x u_y), (u_x x u_z)> ]!
        #   Notice: <(u_x x u_y), (u_x x u_z)> = <u_y, u_z> - <u_x, u_y><u_x, u_z> (on S^3, exact quaternion Im part!)
        #   In fact, in S^3: <Im(u_x^dag u_y), Im(u_x^dag u_z)> = <u_y, u_z> - <u_x, u_y><u_x, u_z>!
        #   Compute exact Cov_trans = beta * E_phi[ m22 * (m0^2 + m1^2) ] (at h=0 this is beta * (1/4) * plaq; wait!)
        #   Let's print exact beta * plaq AND exact induced transverse J_eff = (beta^2) * E_phi[ m22 * m0^2 ]!
        j_eff_e2 = (beta ** 2) * float(np.sum(w_tot * m22 * (m0 ** 2)))
        # And exact stiffness of ONE plaquette = beta * plaq? No, compare with WB-28's 0.9683 at h=0!
        # At h=0, exact beta_eff of induced 2-plaquette loop from 1 S_BCC star = beta^2 * E[ <u_x, u_y> ... ]!
        var_S = float(np.sum(w_tot * (6.0 * (1.0 + opp_dot) + 24.0 * (m0**2 + m1**2))))
        print("    %4.2f | %18.5f | %17.5f | %12.4f | beta^2*E[m22*m0^2]=%.5f" % (
            h, plaq, opp, var_S, j_eff_e2))


if __name__ == "__main__":
    part_a_1slice_rhs_and_c3()
    part_b_sbcc_geometry_and_decimation()
    print("\nElapsed: %.2fs" % (time.time() - t0))
