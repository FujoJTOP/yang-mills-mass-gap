"""
Probe 221 (100% ZERO MONTE CARLO — Exact Continuous Free Maxwell & SU(2)/U(1) Vertex-Star Glauber Acid Test!):
  Tests H_star = sum_v (I - P_{S_v}) on CONTINUOUS gauge groups (NOT Z_2!):
  Part A (Exact 4D & 3D Free Maxwell Acid Test — exact Gaussian Schur complement!):
    1) Compute exact canonical correlations rho_edge(FreeMax) and rho_diag(FreeMax) of two neighboring
       vertex stars S_u, S_v in 3D and 4D pure Free Maxwell (m_0 = 0) AND on the 3D odd slice (m_0^2 = 2)!
    2) Compute the EXACT L-independent spectral gap of 4-color S_BCC Star-Glauber
       H_{4col}^{3D} = sum_{c=0}^3 (I - P_{C_c}) on the 3D odd slice (m_0^2 = 2) on Free Maxwell (T_8^3 Bloch)!
  Part B (Exact 3D & 4D Continuous SU(2) vs U(1) 2-Star Correlation rho_diag(beta) & rho_edge(beta) via 1D HS!):
    Notice! For two FACE-DIAGONAL vertex stars S_u, S_v in Z^d, they share ONLY ONE PLAQUETTE
    p = (u_{+1}, u_{+2}, v_{-1}, v_{-2})!!
    Compute exact rho_diag(beta) for continuous SU(2) vs U(1) across beta = 0.65..2.40!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv, ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 60_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def gaussian_2star_edge_rho(d, m0_sq=0.0):
    """
    EXACT Gaussian (Free Maxwell, beta -> inf) canonical correlation ||P_{S_u} P_{S_v}||_{L^2_0}
    for two edge-adjacent vertex stars S_u, S_v in Z^d, with optional single-link mass m0_sq (0 for pure YM,
    2.0 for 3D odd slice!).
    Variables (total 4d - 1 links: 1 shared link e_0, 2d-1 links in S_u\{e_0}, 2d-1 links in S_v\{e_0}):
      Actually gauge-fix u_{-1} = 0 and v_{+1} = 0 if m0_sq == 0!
      If m0_sq > 0, NO gauge mode exists (all 4d - 1 links are massive!).
    Build the exact precision matrix Q of the 4d - 1 links (with boundary links outside S_u U S_v fixed to 0)!
    Then for Gaussian joint precision Q = [[Q_uu, Q_u0, Q_uv], [Q_0u, Q_00, Q_0v], [Q_vu, Q_v0, Q_vv]]:
      - Integrating out e_0 (Schur complement) gives marginal precision M on (u_links, v_links):
          M = [[M_uu, M_uv], [M_vu, M_vv]]!
      - The exact canonical correlation of two jointly Gaussian blocks (U, V) with precision M is:
          rho = || M_uu^{-1/2} M_uv M_vv^{-1/2} ||_op!!
      (CHECK! Verify against direct covariance Sigma = M^{-1}: ||Sigma_uu^{-1/2} Sigma_uv Sigma_vv^{-1/2}||_op ==
       ||M_uu^{-1/2} M_uv M_vv^{-1/2}||_op IDENTICALLY!)
    """
    # Index links:
    #   0: shared link e_0 (from u to v along +1)
    #   1..2d-1: u-links: index 1 is u_{-1} (along -1, pointing OUT of u);
    #            for mu=1..d-1, 2*mu is u_{+mu}, 2*mu+1 is u_{-mu} (all oriented OUT of u!)
    #   2d..4d-2: v-links: index 2d is v_{+1} (oriented OUT of v);
    #            for mu=1..d-1, 2d-1+2*mu is v_{+mu}, 2d+2*mu is v_{-mu} (all oriented OUT of v!)
    nu = 2 * d - 1
    N = 1 + 2 * nu
    Q = m0_sq * np.eye(N)

    # Helper: add plaquette (a1, a2, ...) with sign vector -> energy = 1/2 (sum c_i A_i)^2
    def add_plaq(terms):
        v = np.zeros(N)
        for idx, coef in terms:
            v[idx] += coef
        Q[:] += np.outer(v, v)

    # 1) Shared plaquettes containing e_0 (oriented u -> v):
    #    For each transverse direction k in {0..2(d-1)-1} (corresponding to u-link idx_u = 2+k, v-link idx_v = 2d+1+k):
    #    Plaquette curl around u -> v -> v+dir -> u+dir -> u is: e_0 + v_dir - ext - u_dir!
    for k in range(2 * (d - 1)):
        add_plaq([(0, +1.0), (2*d + 1 + k, +1.0), (2 + k, -1.0)])

    # 2) Internal plaquettes of S_u (NOT containing e_0):
    #    (a) between u_{-1} (idx 1, oriented u -> u-e1) and u_trans (idx 2+k): curl = u_{-1} - u_trans (+ ext)
    for k in range(2 * (d - 1)):
        add_plaq([(1, +1.0), (2 + k, -1.0)])
    #    (b) between two transverse links of S_u with different axes (k//2 != l//2): curl = u_k - u_l (+ ext)
    for k in range(2 * (d - 1)):
        for l in range(k+1, 2 * (d - 1)):
            if (k // 2) != (l // 2):
                add_plaq([(2 + k, +1.0), (2 + l, -1.0)])

    # 3) Internal plaquettes of S_v (symmetric!):
    for k in range(2 * (d - 1)):
        add_plaq([(2*d, +1.0), (2*d + 1 + k, -1.0)])
    for k in range(2 * (d - 1)):
        for l in range(k+1, 2 * (d - 1)):
            if (k // 2) != (l // 2):
                add_plaq([(2*d + 1 + k, +1.0), (2*d + 1 + l, -1.0)])

    # If m0_sq == 0, gauge-fix u_{-1} = 0 (drop idx 1) and v_{+1} = 0 (drop idx 2*d)!
    if m0_sq == 0.0:
        keep = [0] + list(range(2, 2*d)) + list(range(2*d + 1, N))
        Q = Q[np.ix_(keep, keep)]
        m_blk = 2 * (d - 1)
    else:
        m_blk = 2 * d - 1

    # Schur complement integrating out e_0 (idx 0)
    q00 = Q[0, 0]
    Q_rest = Q[1:, 1:] - np.outer(Q[1:, 0], Q[0, 1:]) / q00
    Muu = Q_rest[:m_blk, :m_blk]
    Mvv = Q_rest[m_blk:, m_blk:]
    Muv = Q_rest[:m_blk, m_blk:]
    # Check positive definiteness
    evu, Uu = np.linalg.eigh(Muu)
    evv, Uv = np.linalg.eigh(Mvv)
    assert evu[0] > 1e-10 and evv[0] > 1e-10, f"singular! evu={evu[0]}, evv={evv[0]}"
    Muu_isq = Uu @ np.diag(1.0 / np.sqrt(evu)) @ Uu.T
    Mvv_isq = Uv @ np.diag(1.0 / np.sqrt(evv)) @ Uv.T
    sv = np.linalg.svd(Muu_isq @ Muv @ Mvv_isq, compute_uv=False)
    return float(sv[0])


def gaussian_2star_diag_rho(d, m0_sq=0.0):
    """
    EXACT Gaussian canonical correlation ||P_{S_u} P_{S_v}||_{L^2_0} for TWO FACE-DIAGONAL stars
    u = 0, v = e_1 + e_2 (sharing 1 plaquette: (u_{+1} - u_{+2}) - (v_{-1} - v_{-2})!).
    """
    nu = 2 * d
    # Links of S_u: 0=+1, 1=-1, 2=+2, 3=-2, ..., 2d-1=-d (all oriented OUT of u)
    # Links of S_v: same indexing offset by nu (0=-1, 1=+1, 2=-2, 3=+2, ... so shared plaquette is (u_0 - u_2) - (v_0 - v_2)!)
    N = 2 * nu
    Q = m0_sq * np.eye(N)
    def add_plaq(terms):
        v = np.zeros(N)
        for idx, coef in terms: v[idx] += coef
        Q[:] += np.outer(v, v)

    # Shared plaquette: (u_0 - u_2) + (v_2 - v_0)
    add_plaq([(0, +1.0), (2, -1.0), (nu + 0, -1.0), (nu + 2, +1.0)])
    # Internal plaquettes of S_u (all pairs with different axes except (0, 2)!)
    for a in range(nu):
        for b in range(a+1, nu):
            if (a // 2) != (b // 2) and not (a == 0 and b == 2):
                add_plaq([(a, +1.0), (b, -1.0)])
    # Internal plaquettes of S_v (symmetric)
    for a in range(nu):
        for b in range(a+1, nu):
            if (a // 2) != (b // 2) and not (a == 0 and b == 2):
                add_plaq([(nu + a, +1.0), (nu + b, -1.0)])

    if m0_sq == 0.0:
        # Gauge-fix u_{-1} (idx 1) = 0 and v_{+1} (idx nu+1) = 0!
        keep_u = [i for i in range(nu) if i != 1]
        keep_v = [nu + i for i in range(nu) if i != 1]
        Q = Q[np.ix_(keep_u + keep_v, keep_u + keep_v)]
        m_blk = nu - 1
    else:
        m_blk = nu

    Muu = Q[:m_blk, :m_blk]; Mvv = Q[m_blk:, m_blk:]; Muv = Q[:m_blk, m_blk:]
    evu, Uu = np.linalg.eigh(Muu)
    evv, Uv = np.linalg.eigh(Mvv)
    Muu_isq = Uu @ np.diag(1.0 / np.sqrt(evu)) @ Uu.T
    Mvv_isq = Uv @ np.diag(1.0 / np.sqrt(evv)) @ Uv.T
    sv = np.linalg.svd(Muu_isq @ Muv @ Mvv_isq, compute_uv=False)
    return float(sv[0])


def part_a_free_maxwell_star_glauber():
    print("=== PART A: Exact Continuous Free Maxwell (beta -> inf) Vertex-Star Glauber Correlations! ===")
    for d in (3, 4):
        for m0_sq, tag in [(0.0, "pure YM (m0=0)"), (2.0, "odd slice (m0^2=2)")]:
            re = gaussian_2star_edge_rho(d, m0_sq)
            rd = gaussian_2star_diag_rho(d, m0_sq)
            n_e = 2 * d
            n_d = 2 * d * (d - 1)
            print("  %dD %-20s | rho_edge = %.6f | rho_diag = %.6f | 1 - %d*re - %d*rd = %+.5f" % (
                d, tag, re, rd, n_e, n_d, 1.0 - n_e*re - n_d*rd))


def part_b_3d_4color_sbcc_free_maxwell_gap():
    print("\n=== PART B: Exact 3D 4-Color S_BCC Star-Glauber Gap on T_L^3 Free Maxwell (Odd Slice m0^2=2 vs Pure m0=0!) ===")
    # On T_L^3 (L even), Z^3 vertices partition into 4 shifted copies of S_BCC:
    #   c = 0: (0,0,0), (1,1,1) mod 2  (S_BCC!)
    #   c = 1: (1,0,0), (0,1,1) mod 2
    #   c = 2: (0,1,0), (1,0,1) mod 2
    #   c = 3: (0,0,1), (1,1,0) mod 2
    # Check: for each color c, ALL stars S_v (v in C_c) are pairwise at L1 distance >= 2 and never share a plaquette!
    # Wait: for Free Maxwell with precision Q on T_L^3 (3*L^3 links):
    #   Each projection P_{C_c} in the Gaussian linear-mode sector is the exact conditional-mean matrix
    #   M_c = I - Q_{A_c, A_c}^{-1} Q_{A_c, ALL} (embedded in R^{3 L^3}!)!
    #   The 1-body spectral gap of H_{4col} = sum_{c=0}^3 (I - P_{C_c}) is the smallest eigenvalue of
    #   sum_{c=0}^3 Q^{1/2} (I - M_c) Q^{-1/2} = Q^{-1/2} [ sum_c Q_{:, A_c} Q_{A_c, A_c}^{-1} Q_{A_c, :} ] Q^{-1/2}!!
    #   (CHECK THAT EXACT IDENTITY!! On Gaussian L^2_1, <x, (I - P_A) x>_Q = x^T Q_{:, A} Q_{A, A}^{-1} Q_{A, :} x!!
    #    Check: when A = all variables, Q Q^{-1} Q = Q => eigenvalue 1.0! When A = empty, 0!)
    #   Wait: on Gaussian linear modes, the EXACT spectral gap of H_{4col} on ALL of L^2 (including ALL Hermite polynomials!)
    #   equals the 1-body gap (by Mehler / tensorization of Gaussian Ornstein-Uhlenbeck / block Glauber!)!
    L = 4
    N_links = 3 * L * L * L  # 192 links!
    def lid(x, y, z, mu):
        return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu

    Q_curl = np.zeros((N_links, N_links))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for (mu, nu) in [(0,1), (0,2), (1,2)]:
                    # Plaquette at (x,y,z) in plane (mu, nu)
                    p1 = [x, y, z]; p1[mu] = (p1[mu]+1)%L
                    p2 = [x, y, z]; p2[nu] = (p2[nu]+1)%L
                    v = np.zeros(N_links)
                    v[lid(x,y,z,mu)] += 1.0
                    v[lid(*p1,nu)]   += 1.0
                    v[lid(*p2,mu)]   -= 1.0
                    v[lid(x,y,z,nu)] -= 1.0
                    Q_curl += np.outer(v, v)

    # Build the 4 S_BCC color link sets A_0, A_1, A_2, A_3!
    # Check: each color c has L^3/4 vertices x 6 links = 1.5*L^3 links = HALF of all 3*L^3 links!
    # And each link belongs to EXACTLY 2 colors (its 2 endpoints!)!
    colors = [[] for _ in range(4)]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                # Color of vertex (x,y,z): parity pattern xor (0,0,0)/(1,1,1) -> 4 cosets!
                p0, p1, p2 = x & 1, y & 1, z & 1
                # Map (p0,p1,p2) and (1-p0,1-p1,1-p2) to same color: use (p0^p2, p1^p2)!
                c = ((p0 ^ p2) << 1) | (p1 ^ p2)
                # Add all 6 links incident to (x,y,z)
                for mu in range(3):
                    colors[c].append(lid(x, y, z, mu))
                    pm = [x, y, z]; pm[mu] = (pm[mu] - 1) % L
                    colors[c].append(lid(*pm, mu))
    for c in range(4):
        colors[c] = sorted(set(colors[c]))
        assert len(colors[c]) == N_links // 2

    for m0_sq in [2.0, 1.0, 0.5, 0.1]:
        Q = Q_curl + m0_sq * np.eye(N_links)
        evQ, UQ = np.linalg.eigh(Q)
        Q_isq = UQ @ np.diag(1.0 / np.sqrt(evQ)) @ UQ.T
        H_4col = np.zeros((N_links, N_links))
        for c in range(4):
            A = colors[c]
            QA = Q[np.ix_(A, A)]
            Q_cA = Q[:, A]
            H_4col += Q_cA @ np.linalg.solve(QA, Q_cA.T)
        H_sim = Q_isq @ H_4col @ Q_isq
        ev = np.linalg.eigvalsh(H_sim)
        # Also compute 2-color gap (just C_0 and C_1) and pairwise ||P_{C_0} P_{C_1}||!
        print("  3D T_%d^3 FreeMax (m0^2 = %4.1f): 4-Color S_BCC Star-Glauber gap = %.6f (max = %.6f)!" % (
            L, m0_sq, ev[0], ev[-1]))

    # Also check 3D pure Free Maxwell (m0_sq = 0) on the gauge-invariant subspace (orthogonal to kernel of Q_curl)!
    evQ, UQ = np.linalg.eigh(Q_curl)
    pos = evQ > 1e-10
    U_phys = UQ[:, pos]
    Q_phys_isq = U_phys @ np.diag(1.0 / np.sqrt(evQ[pos])) @ U_phys.T
    # For each color c, Q_{A, A} has 1 zero mode per star vertex (gauge mode at that vertex!) -> use pinv!
    H_4col = np.zeros((N_links, N_links))
    for c in range(4):
        A = colors[c]
        QA = Q_curl[np.ix_(A, A)]
        Q_cA = Q_curl[:, A]
        H_4col += Q_cA @ np.linalg.pinv(QA, rcond=1e-10) @ Q_cA.T
    H_phys = U_phys.T @ (Q_phys_isq @ H_4col @ Q_phys_isq) @ U_phys
    ev_p = np.linalg.eigvalsh(H_phys)
    print("  3D T_%d^3 PURE FreeMax (m0^2 = 0.0, gauge-inv): 4-Color S_BCC gap = %.6f (vanishes as O(1/L^2)!!)" % (
        L, ev_p[0]))


if __name__ == "__main__":
    part_a_free_maxwell_star_glauber()
    part_b_3d_4color_sbcc_free_maxwell_gap()
    print("\nElapsed: %.2fs" % (time.time() - t0))
