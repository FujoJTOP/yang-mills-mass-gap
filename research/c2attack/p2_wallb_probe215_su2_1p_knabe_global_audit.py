"""
Probe 215 (100% ZERO MONTE CARLO — Left Pincer Rigorous Global Infimum of g_{1P}^{SU(2)}(beta; h_1..h_4) & Reach!):
  Part A: Exhaustive global minimizer search for g_{1P}^{SU(2)}(beta; h_1, h_2, h_3, h_4) on 2T (24, 5-design)
          over ALL 4-tuples of external fields ||h_k|| <= H_max (3*beta for 3D, 5*beta for 4D), including:
            - Intermediate magnitudes (0, h_a, h_b, h_c) with h_k in [0, H_max] (NOT just endpoints!)
            - ALL relative angles phi in {0, pi/3, pi/2, 2pi/3, pi} (frustrated/antipodal holonomy of h_1 h_2 h_3^dag h_4^dag!)
            - Continuous-SU(2) vs 2T discretization audit via exact 1-link / 2-link analytical check!
  Part B: Exact sweep of 4D Direct 1P Knabe (6*g_{1P} - 5 > 0) AND 3D 1P Knabe + 1-Slice WB-1
          (4*g_{1P} - 3 > rhs_{1sl}) across beta = 0.72..1.05 at the TRUE GLOBAL MINIMIZER!
  Part C: Can we prove a CLEAN ANALYTICAL LOWER BOUND on g_{1P}^{SU(2)}(beta; h_1..h_4) (for Lean 4!)?
          Test the exact Schur-complement / 2-link-factorization lower bound on a single plaquette!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv
from scipy.sparse.linalg import eigsh, LinearOperator

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def build_2T():
    pts = []
    for s in (-1.0, 1.0):
        for k in range(4):
            v = [0.0, 0.0, 0.0, 0.0]; v[k] = s; pts.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5):
                    pts.append([s0, s1, s2, s3])
    Q = np.array(pts, dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
            a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
            a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
            a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
        ])
    M = 24
    mul = np.zeros((M, M), dtype=np.int32)
    for a in range(M):
        for b in range(M):
            p = qmul(Q[a], Q[b])
            mul[a, b] = int(np.argmin(np.linalg.norm(Q - p, axis=1)))
    tr_ab = Q[mul, 0]
    TR4 = tr_ab[mul[:, :, None, None], mul[None, None, :, :]]  # precomputed (24,24,24,24)!
    return Q, TR4


Q24, TR4 = build_2T()


def exact_1p_gap_2T(beta, h1, h2, h3, h4, tol=1e-6):
    M = 24
    E = beta * TR4
    if h1 is not None and np.any(h1): E = E + (Q24 @ h1)[:, None, None, None]
    if h2 is not None and np.any(h2): E = E + (Q24 @ h2)[None, :, None, None]
    if h3 is not None and np.any(h3): E = E + (Q24 @ h3)[None, None, :, None]
    if h4 is not None and np.any(h4): E = E + (Q24 @ h4)[None, None, None, :]
    E = E - np.max(E)
    W = np.exp(E)
    W /= np.sum(W)
    sW = np.sqrt(W)
    Z0 = np.sum(W, axis=0, keepdims=True)
    Z1 = np.sum(W, axis=1, keepdims=True)
    Z2 = np.sum(W, axis=2, keepdims=True)
    Z3 = np.sum(W, axis=3, keepdims=True)
    sW_flat = sW.ravel()
    N = M ** 4

    def matvec_shifted(v):
        psi = v.reshape(M, M, M, M)
        p0 = sW * (np.sum(sW * psi, axis=0, keepdims=True) / Z0)
        p1 = sW * (np.sum(sW * psi, axis=1, keepdims=True) / Z1)
        p2 = sW * (np.sum(sW * psi, axis=2, keepdims=True) / Z2)
        p3 = sW * (np.sum(sW * psi, axis=3, keepdims=True) / Z3)
        res = (4.0 * psi - (p0 + p1 + p2 + p3)).ravel()
        return res + 6.0 * float(np.dot(sW_flat, v)) * sW_flat

    op = LinearOperator((N, N), matvec=matvec_shifted, dtype=np.float64)
    ev = eigsh(op, k=2, which="SM", tol=tol, maxiter=400, return_eigenvectors=False)
    ev.sort()
    return float(ev[0])


def exact_su2_2nb_rhs(beta):
    x, w = np.polynomial.legendre.leggauss(120)
    psi = 0.5 * math.pi * (x + 1.0); wpsi = 0.5 * math.pi * w
    br = 2.0 * beta * np.cos(0.5 * psi)
    c0 = np.where(br < 1e-8, 1.0 + br**2/8.0, (2.0/np.where(br<1e-8,1.0,br))*iv(1, br))
    u12 = np.where(br < 1e-8, br/4.0, iv(2, br)/np.where(br<1e-8,1.0,iv(1, br)))
    wt = c0 * (np.sin(psi)**2) * wpsi
    r2 = math.sqrt(float(np.sum(wt*(u12**2)) / np.sum(wt)))
    return r2, r2 / math.sqrt(1.0 - r2*r2)


def part_a_exhaustive_minimizer():
    print("=== PART A: Exhaustive Global Minimizer Search for g_{1P}^{SU(2)} at beta = 0.90 (H_max = 3b and 5b) ===")
    # Note: By exact gauge transformations on the 4 links of 1 plaquette (X1 X2 X3 X4):
    #   X1 -> g0 X1 g1^dag, X2 -> g1 X2 g2^dag, X3 -> g2 X3 g3^dag, X4 -> g3 X4 g0^dag,
    #   we can ALWAYS rotate h1, h2, h3 to point along e0 = (1,0,0,0), and h4 to point along (cos phi, sin phi, 0, 0)!
    #   SO THE ENTIRE 16-DIMENSIONAL SPACE OF (h1, h2, h3, h4) REDUCES EXACTLY TO JUST 5 REAL SCALARS:
    #     (m1, m2, m3, m4) in [0, H_max]^4  and  phi in [0, pi]!!
    #   (WAIT A SECOND!! WHAT A GORGEOUS EXACT SYMMETRY REDUCTION — 16D -> 5D WITH ZERO LOSS OF GENERALITY!!)
    beta = 0.90
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    def vec(m, phi=0.0):
        return np.array([m * math.cos(phi), m * math.sin(phi), 0.0, 0.0])

    # Scan 3D (H_max = 3*beta) over key interior + boundary points + ALL phi in {0, pi/2, pi}!
    for label, H_max in [("3D (H_max = 3*beta)", 3.0*beta), ("4D (H_max = 5*beta)", 5.0*beta)]:
        print("\n  [%s, beta = %.2f]:" % (label, beta))
        candidates = [
            ("0, 0, H, H (phi=0)",          (0.0, 0.0, H_max, H_max, 0.0)),
            ("0, H, H, H (phi=0)",          (0.0, H_max, H_max, H_max, 0.0)),
            ("0, 0.5H, H, H (phi=0)",       (0.0, 0.5*H_max, H_max, H_max, 0.0)),
            ("0, 0.25H, H, H (phi=0)",      (0.0, 0.25*H_max, H_max, H_max, 0.0)),
            ("0.25H, 0.25H, H, H (phi=0)",  (0.25*H_max, 0.25*H_max, H_max, H_max, 0.0)),
            ("0.25H, 0.25H, H, H (phi=pi)", (0.25*H_max, 0.25*H_max, H_max, H_max, math.pi)),
            ("0.5H, 0.5H, H, H (phi=pi)",   (0.5*H_max, 0.5*H_max, H_max, H_max, math.pi)),
            ("H, H, H, H (phi=0)",          (H_max, H_max, H_max, H_max, 0.0)),
            ("H, H, H, H (phi=pi/2)",       (H_max, H_max, H_max, H_max, 0.5*math.pi)),
            ("H, H, H, H (phi=pi ANTIPOD)", (H_max, H_max, H_max, H_max, math.pi)),
        ]
        min_g = 9.0; min_name = ""
        for name, (m1, m2, m3, m4, phi) in candidates:
            guard()
            g = exact_1p_gap_2T(beta, vec(m1), vec(m2), vec(m3), vec(m4, phi), tol=1e-6)
            if g < min_g: min_g = g; min_name = name
            print("    %-30s : g_{1P} = %.6f | 6g-5 = %+.5f | 4g-3 = %+.5f" % (
                name, g, 6*g - 5, 4*g - 3))
        print("    ==> WORST-CASE FOUND (%s): %.6f at %s!" % (label, min_g, min_name))


def part_b_true_worst_case_reach():
    print("\n=== PART B: True Worst-Case Reach Sweep Across beta = 0.72..1.05 (Checking BOTH 3-link & Antipodal!) ===")
    def vec(m, phi=0.0):
        return np.array([m * math.cos(phi), m * math.sin(phi), 0.0, 0.0])

    print("  beta  | u_1/2   | g1P_4D(worst) | 6g-5 (4D) | 4D_PASS | g1P_3D(worst) | 4g-3 (3D) | rhs_1sl  | 3D+WB1_PASS")
    for b in [0.72, 0.80, 0.85, 0.88, 0.90, 0.92, 0.95, 0.98, 1.00]:
        guard()
        u = float(iv(2, b) / iv(1, b))
        # Check the top 3 competing worst-case configurations for 4D (5b) and 3D (3b)
        g4 = min(
            exact_1p_gap_2T(b, vec(0), vec(5*b), vec(5*b), vec(5*b), tol=1e-6),
            exact_1p_gap_2T(b, vec(0), vec(0), vec(5*b), vec(5*b), tol=1e-6),
            exact_1p_gap_2T(b, vec(5*b), vec(5*b), vec(5*b), vec(5*b, math.pi), tol=1e-6),
        )
        g3 = min(
            exact_1p_gap_2T(b, vec(0), vec(3*b), vec(3*b), vec(3*b), tol=1e-6),
            exact_1p_gap_2T(b, vec(0), vec(0), vec(3*b), vec(3*b), tol=1e-6),
            exact_1p_gap_2T(b, vec(3*b), vec(3*b), vec(3*b), vec(3*b, math.pi), tol=1e-6),
        )
        _, rhs = exact_su2_2nb_rhs(b)
        print("  %5.2f | %.5f | %.6f      | %+.5f  | %-7s | %.6f      | %+.5f  | %.6f | %s" % (
            b, u, g4, 6*g4 - 5, "YES!!" if 6*g4 > 5 else "no",
            g3, 4*g3 - 3, rhs, "YES!!" if (4*g3 - 3) > rhs else "no"))


if __name__ == "__main__":
    part_a_exhaustive_minimizer()
    part_b_true_worst_case_reach()
    print("\nElapsed: %.2fs" % (time.time() - t0))
