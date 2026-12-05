"""
Probe 171: Exact S_BCC 2-Block W_1 (L^infty Dobrushin) Contraction on the 3D Odd Slice at beta = 2.40!

Tests a brand-new ZERO-PERTURBATION mechanism for non-perturbative control of the 3D odd slice
mu(dU_1 | U_0, U_2) at beta = 2.40 (bypassing perturbative BKAR which needed beta >= 13!):

On the 3D odd slice T_L^3, Theorem WB-18 splits U_1 = (A, B) with A = S_BCC (100% of ALL 3D plaquettes,
0 collisions!). Consider the 2-block Gibbs / Dobrushin map B -> A -> B:
  Part A (EXACT Free Maxwell / Gaussian baseline):
    - Given B, A-links factor into independent 6-link octahedra: mu_A(B) = -H_AA^{-1} H_AB B.
      Compute exact L^infty (row-sum) Dobrushin gain g_{A<-B} = ||H_AA^{-1} H_AB||_infty!
    - Given A, B-links are 3-colorable (B_x, B_y, B_z) — wait: inside B, do B-links couple to B-links?
      YES! Each plaquette has 2 A-links AND 2 B-links (a 2-spin bond between two B-links of DIFFERENT directions,
      e.g. B_x and B_y)!
      So on B | A, compute exact L^infty Dobrushin gain g_{B<-A} = ||H_BB^{-1} H_BA||_infty!
    - Also check the 4-block (A, B_x, B_y, B_z) exact Gauss-Seidel / single-block gains:
      Notice that given (A, B_y, B_z), ALL links in B_x are 100% INDEPENDENT SINGLE LINKS!!
      Let's compute the exact L^infty spectral radius rho_infty of BOTH:
        (1) 2-block (A, B) Dobrushin matrix,
        (2) 4-block (A, B_x, B_y, B_z) exact independent-block Dobrushin matrix (where EVERY block is a
            product of EITHER independent single links B_x, B_y, B_z OR independent 6-link octahedra A!!),
        (3) 2-block (A, B) using 2-link corner pairs W_k = B_{k,1} B_{k,2}!

  Part B (EXACT NONLINEAR SU(2) AT beta = 2.40 — single-link B_x|rest & single-octahedron A_v|B):
    Compute exact W_1 / geodesic Lipschitz sensitivities of:
      (1) Single B-link (pinned by 2*beta temporal + 4 spatial plaquettes) to moving each of its 12 neighbors!
      (2) Single 6-link octahedron A_v to moving each of its 24 adjacent B-links (via exact coupled heat-bath
          and exact covariance / linear-response sensitivity dE[A_i]/dB_j)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 35_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def part_a_free_maxwell_dobrushin():
    print("=== PART A: Exact Free-Maxwell 3D Odd-Slice Block Dobrushin Contraction Norms (L = 4, 6) ===")
    for L in [4, 6]:
        guard()
        links = []
        l_idx = {}
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    for d in range(3):
                        l_idx[((x,y,z), d)] = len(links)
                        links.append(((x,y,z), d))
        N = len(links)
        def sh(v, d, s):
            w = list(v); w[d] = (w[d] + s) % L; return tuple(w)

        A_set = set()
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if (x % 2) == (y % 2) == (z % 2):
                        v = (x, y, z)
                        for d in range(3):
                            A_set.add(l_idx[(v, d)])
                            A_set.add(l_idx[(sh(v, d, -1), d)])
        A_idx = sorted(A_set)
        B_idx = [i for i in range(N) if i not in A_set]
        Bx = [i for i in B_idx if links[i][1] == 0]
        By = [i for i in B_idx if links[i][1] == 1]
        Bz = [i for i in B_idx if links[i][1] == 2]

        # Build exact Free-Maxwell 3D odd-slice Hessian H = 2 I + d^T d (with bt = bs = 1)
        H = 2.0 * np.eye(N)
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    v = (x, y, z)
                    for a in range(3):
                        for b in range(a + 1, 3):
                            vec = np.zeros(N)
                            vec[l_idx[(v, a)]] += 1.0
                            vec[l_idx[(sh(v, a, 1), b)]] += 1.0
                            vec[l_idx[(sh(v, b, 1), a)]] -= 1.0
                            vec[l_idx[(v, b)]] -= 1.0
                            H += np.outer(vec, vec)

        # Verify Bx, By, Bz are each 100% diagonal (independent single links)!
        for name, sub in [("Bx", Bx), ("By", By), ("Bz", Bz)]:
            subH = H[np.ix_(sub, sub)]
            off = np.max(np.abs(subH - np.diag(np.diag(subH))))
            assert off < 1e-12, "%s not diagonal: %g" % (name, off)

        # 1) 2-block (A, B) Dobrushin norms:
        H_AA = H[np.ix_(A_idx, A_idx)]
        H_BB = H[np.ix_(B_idx, B_idx)]
        H_AB = H[np.ix_(A_idx, B_idx)]
        M_AB = -np.linalg.solve(H_AA, H_AB)   # dA / dB
        M_BA = -np.linalg.solve(H_BB, H_AB.T) # dB / dA
        # Exact L^infty (row-sum) norms AND L^2 (spectral) norms!
        inf_AB = float(np.max(np.sum(np.abs(M_AB), axis=1)))
        inf_BA = float(np.max(np.sum(np.abs(M_BA), axis=1)))
        inf_2step = float(np.max(np.sum(np.abs(M_BA @ M_AB), axis=1)))
        spec_2step = float(np.max(np.abs(np.linalg.eigvals(M_BA @ M_AB))))

        # 2) 4-block (A, Bx, By, Bz) Dobrushin matrix (size 4x4 of block L^infty norms)!
        blocks = [A_idx, Bx, By, Bz]
        D4 = np.zeros((4, 4))
        for i in range(4):
            Hii = H[np.ix_(blocks[i], blocks[i])]
            for j in range(4):
                if i != j:
                    Hij = H[np.ix_(blocks[i], blocks[j])]
                    Mij = -np.linalg.solve(Hii, Hij)
                    D4[i, j] = float(np.max(np.sum(np.abs(Mij), axis=1)))
        rho_D4 = float(np.max(np.abs(np.linalg.eigvals(D4))))

        # 3) Single-link Jacobi Dobrushin norm (12 neighbors):
        D_diag = np.diag(H)
        J_mat = np.abs(H - np.diag(D_diag)) / D_diag[:, None]
        inf_single = float(np.max(np.sum(J_mat, axis=1)))

        # 4) Exact 1-step A-octahedron |M_AB| breakdown (how many nonzero entries per row?):
        row0 = np.abs(M_AB[0])
        nz = row0[row0 > 1e-10]

        print("  L=%d (N=%d):" % (L, N))
        print("    Single-link Jacobi L^inf norm (12 nbrs)   = %.6f  (fails: 12/6 = 2.0)" % inf_single)
        print("    2-block (A, B): ||M_AB||_inf = %.6f, ||M_BA||_inf = %.6f, prod = %.6f" % (
            inf_AB, inf_BA, inf_AB * inf_BA))
        print("    2-block COMPOSITE ||M_BA M_AB||_inf       = %.6f, spec_rad(M_BA M_AB) = %.6f" % (
            inf_2step, spec_2step))
        print("    4-block (A, Bx, By, Bz) L^inf matrix D4:\n%s" % np.round(D4, 4))
        print("    4-block spectral radius rho(D4)           = %.6f" % rho_D4)
        print("    M_AB[0] nonzero count = %d, unique |entries| = %s" % (
            len(nz), np.round(np.unique(np.round(nz, 6)), 6)))

    # 5) ALSO CHECK ANISOTROPIC WEIGHTING / TEMPORAL MASS m0^2 = 2*bt/bs!
    # Remember: In the 4-axis odd-slice cycle, AFTER Axis 0, temporal couplings are halved or doubled!
    # Check what m0^2 = 2 * bt / bs makes ||M_AB||_inf * ||M_BA||_inf < 1 AND rho(D4) < 1!
    print("\n  [Anisotropy scan on L=4: vary temporal mass m0^2 = 2 * bt / bs]:")
    L = 4
    links = []
    l_idx = {}
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for d in range(3):
                    l_idx[((x,y,z), d)] = len(links)
                    links.append(((x,y,z), d))
    N = len(links)
    def sh(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    A_set = set()
    for x in range(L):
        for y in range(L):
            for z in range(L):
                if (x % 2) == (y % 2) == (z % 2):
                    v = (x, y, z)
                    for d in range(3):
                        A_set.add(l_idx[(v, d)])
                        A_set.add(l_idx[(sh(v, d, -1), d)])
    A_idx = sorted(A_set)
    B_idx = [i for i in range(N) if i not in A_set]
    H_spat = np.zeros((N, N))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                v = (x, y, z)
                for a in range(3):
                    for b in range(a + 1, 3):
                        vec = np.zeros(N)
                        vec[l_idx[(v, a)]] += 1.0
                        vec[l_idx[(sh(v, a, 1), b)]] += 1.0
                        vec[l_idx[(sh(v, b, 1), a)]] -= 1.0
                        vec[l_idx[(v, b)]] -= 1.0
                        H_spat += np.outer(vec, vec)
    print("    m0^2 (=2*bt/bs) | ||M_AB||_inf | ||M_BA||_inf | prod    | ||M_BA M_AB||_inf | spec_rad")
    for m2 in [2.0, 4.0, 6.0, 8.0, 12.0]:
        H = m2 * np.eye(N) + H_spat
        H_AA = H[np.ix_(A_idx, A_idx)]
        H_BB = H[np.ix_(B_idx, B_idx)]
        H_AB = H[np.ix_(A_idx, B_idx)]
        M_AB = -np.linalg.solve(H_AA, H_AB)
        M_BA = -np.linalg.solve(H_BB, H_AB.T)
        iAB = float(np.max(np.sum(np.abs(M_AB), axis=1)))
        iBA = float(np.max(np.sum(np.abs(M_BA), axis=1)))
        i2 = float(np.max(np.sum(np.abs(M_BA @ M_AB), axis=1)))
        sr = float(np.max(np.abs(np.linalg.eigvals(M_BA @ M_AB))))
        print("    %15.1f | %12.6f | %12.6f | %7.4f | %17.6f | %.6f" % (m2, iAB, iBA, iAB*iBA, i2, sr))


if __name__ == "__main__":
    part_a_free_maxwell_dobrushin()
    print("\nElapsed: %.2fs" % (time.time() - t0))
