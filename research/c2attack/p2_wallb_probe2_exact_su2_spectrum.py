import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive
from itertools import product

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 180.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 10
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 110)
print("HARD WALL B PROBE 2: EXACT REAL-AXIS SU(2) vs U(1) BLOCK TRANSFER & BLOCK-KNABE ACROSS beta in [0.65, 2.40]")
print("=" * 110)

# ==============================================================================
# PART 1: EXACT CHARACTER RATIOS & SINGLE-CUBE C_3 FACE-TO-FACE TRANSFER SPECTRUM
#   For SU(2): w_j(beta) = d_j * u_j(beta) where d_j = 2j+1, u_j(beta) = I_{2j+1}(beta)/I_1(beta).
#   For U(1):  u_n(beta) = I_n(beta)/I_0(beta) (n in Z, multiplicity 2 for n >= 1).
#   On a single 3-cube C_3 (6 plaquettes, Bianchi constraint U_1 U_2 U_3 U_4 U_5 U_6 = I):
#     Joint density of two faces (U_1, U_6) is:
#       p(U_1, U_6) propto exp(beta cos th_1) * exp(beta cos th_6) * K_4(U_1 U_6)
#     where K_4(W) = sum_j d_j u_j(beta)^4 chi_j(W) (for SU(2)) or sum_n u_n(beta)^4 cos(n th) (for U(1)).
#   By Peter-Weyl orthogonality, the exact face-to-face conditional expectation operator E(U_6 | U_1)
#   on class functions (gauge-invariant functions of U_1) is a 1D integral operator in theta in [0, pi]!
# ==============================================================================

def su2_u(beta, jmax=20):
    # j = 0, 0.5, 1, ..., jmax/2 -> index k = 2j = 0, 1, ..., jmax
    k = np.arange(jmax + 1)
    # I_{k+1}(beta) / I_1(beta) = ive(k+1, beta) / ive(1, beta)
    i1 = float(ive(1, beta))
    u = np.array([float(ive(int(kk) + 1, beta)) / i1 for kk in k])
    d = (k + 1).astype(np.float64)
    return u, d

def u1_u(beta, nmax=20):
    n = np.arange(nmax + 1)
    i0 = float(ive(0, beta))
    u = np.array([float(ive(int(nn), beta)) / i0 for nn in n])
    return u

def exact_c3_face_transfer_su2(beta, n_quad=80, jmax=24):
    """Exact singular values of the face-to-face Markov transfer operator on C_3 (SU(2) class functions)."""
    u, d = su2_u(beta, jmax)
    # Gauss-Legendre on theta in [0, pi]
    gx, gw = np.polynomial.legendre.leggauss(n_quad)
    th = 0.5 * math.pi * (gx + 1.0)
    w_th = 0.5 * math.pi * gw
    # Haar weight on class angle: (2/pi) sin^2(th)
    haar = (2.0 / math.pi) * (np.sin(th) ** 2) * w_th
    # Character matrix chi_k(th) = sin((k+1) th) / sin(th)  (shape: (jmax+1, n_quad))
    k = np.arange(jmax + 1)[:, None]
    chi = np.sin((k + 1) * th[None, :]) / np.sin(th[None, :])
    # Joint kernel in class angles:
    # By Peter-Weyl, int_{SU(2)} chi_j(U_1 g U_6 g^{-1}) dg = chi_j(U_1) chi_j(U_6) / d_j !
    # SO K_4 averaged over conjugacy class is EXACTLY sum_j u_j^4 chi_j(th_1) chi_j(th_6)!!
    w_boltz = np.exp(beta * (np.cos(th) - 1.0)) * haar  # positive weights
    # K_mat[a, b] = sqrt(w_a) * (sum_j u_j^4 chi_j(a) chi_j(b)) * sqrt(w_b)
    #Wait: normalize by marginals p(a) = sum_b J(a, b)!
    K4 = (chi.T * (u ** 4)[None, :]) @ chi  # (n_quad, n_quad)
    J = (w_boltz[:, None] * K4) * w_boltz[None, :]
    J /= np.sum(J)
    marg = np.sum(J, axis=1)
    M = J / np.sqrt(np.outer(marg, marg))
    evs = np.linalg.eigvalsh(M)
    evs = np.sort(evs)[::-1]
    return float(evs[1]), float(u[1]), float(4.0 * (u[1] ** 6))

def exact_c3_face_transfer_u1(beta, n_quad=80, nmax=24):
    """Exact singular values of face-to-face Markov transfer operator on C_3 (U(1))."""
    u = u1_u(beta, nmax)
    gx, gw = np.polynomial.legendre.leggauss(n_quad)
    th = 0.5 * math.pi * (gx + 1.0)
    w_th = 0.5 * math.pi * gw
    haar = (1.0 / math.pi) * w_th
    # cos(n th_1) cos(n th_2) with weight 2 for n >= 1 (even parity sector; odd sector uses sin)
    n = np.arange(nmax + 1)[:, None]
    cos_m = np.cos(n * th[None, :])
    mult = np.ones(nmax + 1); mult[1:] = 2.0
    K4_even = (cos_m.T * (mult * (u ** 4))[None, :]) @ cos_m
    w_boltz = np.exp(beta * (np.cos(th) - 1.0)) * haar
    J = (w_boltz[:, None] * K4_even) * w_boltz[None, :]
    J /= np.sum(J)
    marg = np.sum(J, axis=1)
    M = J / np.sqrt(np.outer(marg, marg))
    ev_even = np.sort(np.linalg.eigvalsh(M))[::-1]
    # Also check odd parity sector sin(n th_1) sin(n th_2) (n >= 1):
    sin_m = np.sin(np.arange(1, nmax + 1)[:, None] * th[None, :])
    K4_odd = (sin_m.T * (2.0 * (u[1:] ** 4))[None, :]) @ sin_m
    J_odd = (w_boltz[:, None] * K4_odd) * w_boltz[None, :]
    # Normalize by SAME marginal marg (since marginal is even!)
    Z_tot = np.sum((w_boltz[:, None] * K4_even) * w_boltz[None, :])
    M_odd = (J_odd / Z_tot) / np.sqrt(np.outer(marg, marg))
    ev_odd = np.sort(np.linalg.eigvalsh(M_odd))[::-1]
    return float(max(ev_even[1], ev_odd[0])), float(u[1]), float(2.0 * (u[1] ** 6))

print("\n[PART 1] EXACT C_3 FACE-TO-FACE MARKOV TRANSFER EIGENVALUE lambda_1(C_3) (SU(2) vs U(1)):")
print(f"  {'beta':6s} | {'SU2 u_1/2':9s} | {'SU2 4u^6':9s} | {'SU2 lam1(C3)':12s} | {'U1 u_1':9s} | {'U1 lam1(C3)':11s} | {'Ratio U1/SU2':12s}")
print("  " + "-" * 85)
for beta in (0.65, 0.85, 1.00, 1.25, 1.50, 1.80, 2.00, 2.25, 2.40, 3.00):
    l_su2, u_su2, c_su2 = exact_c3_face_transfer_su2(beta)
    l_u1, u_u1, c_u1 = exact_c3_face_transfer_u1(beta)
    print(f"  {beta:6.2f} | {u_su2:9.5f} | {c_su2:9.5f} | {l_su2:12.6f} | {u_u1:9.5f} | {l_u1:11.6f} | {l_u1/max(l_su2,1e-12):11.2f}x")

# ==============================================================================
# PART 2: EXACT 4D PROCA / MAXWELL CHECK OF 1P-BLK IN Q_3 AND OVERLAPPING B_b(y) KNABE!
#   In Probe 1, 1P-blk in Q_2 had only 4 uncovered pairs out of 160; in Q_3 ALL 160/160 are covered!
#   Even better: what is the EXACT spectral gap of OVERLAPPING BLOCK PROJECTIONS H_ov^{(b)} = sum_y P_{B_b(y)}
#   on a 2x2x2x2 coarse cube of B_b(y) blocks, and what is the EXACT weighted Knabe threshold on the coarse grid?
#   AND: check 1-link vs 1P-blk vs C3-blk on Q_3 and C_2^TG!
# ==============================================================================
def build_periodic_4d_proca_overlap_gap(L_coarse=4, b=2, mass=0.5):
    """Exact 1D/2D/4D overlapping-block spectral gap test (check 2D first for speed, then 4D T_4^4!)."""
    # On 4D T_4^4 (256 sites, 1024 links -> too big for dense inv; do 2D T_8^2 and 3D T_6^3 first,
    # and on 4D do Q_2 = 216 links with exact 1P-blk, C3-blk, and 16-color S(v) stars!)
    pass

# Let's check 4D T_4^4 block-Knabe for 1P-blk in Q_3 (only combinatorics, fast!) and
# exact 4D Q_2 with 2-zone / block-transfer matrix E_{C3_top} E_{C3_bot} on Q_1 (32 links) & Q_2 (216 links)!
def build_q_box(LB):
    links = []; lidx = {}
    for x in product(range(LB + 1), repeat=4):
        for mu in range(4):
            if x[mu] < LB:
                lidx[(x, mu)] = len(links); links.append((x, mu))
    nL = len(links)
    seen_p = set(); M0 = np.zeros((nL, nL))
    for (x, mu) in links:
        for nu in range(4):
            if nu == mu: continue
            for sh in (0, -1):
                base = list(x); base[nu] += sh; bt = tuple(base)
                a, b = (mu, nu) if mu < nu else (nu, mu)
                key = (bt, a, b)
                if key in seen_p: continue
                seen_p.add(key)
                p1 = list(bt); p1[a] += 1; p2 = list(bt); p2[b] += 1
                terms = [((bt, a), 1.0), ((tuple(p1), b), 1.0), ((tuple(p2), a), -1.0), ((bt, b), -1.0)]
                it = [(lidx[lk], s) for (lk, s) in terms if lk in lidx]
                for i1, s1 in it:
                    for i2, s2 in it:
                        M0[i1, i2] += s1 * s2
    return links, lidx, M0

print("\n[PART 2] EXACT 4D PROCA / MAXWELL HALF-SPACE BLOCK-TRANSFER OVERLAP rho(A, B) = ||E_A E_B|_{perp}|| ON Q_1 & Q_2:")
print("  (Split Q_{LB} into overlapping halves X = {x_0 <= LB-1} and Y = {x_0 >= 1}, or disjoint halves!)")
for LB in (1, 2):
    links, lidx, M0 = build_q_box(LB)
    nL = len(links)
    # Disjoint half-split along x_0:
    # A = links with max(x_0) <= LB/2 (bottom half), B = complement (top half)
    if LB == 1:
        # On Q_1 = [0,1]^4: A = C_3 at x_0=0 (12 links), B = C_3 at x_0=1 (12 links), middle = 8 time struts
        idxA = [i for i, (x, mu) in enumerate(links) if x[0] == 0 and mu != 0]
        idxB = [i for i, (x, mu) in enumerate(links) if x[0] == 1 and mu != 0]
        # Also overlapping: X = A union struts (20 links), Y = B union struts (20 links)
        idxX = [i for i, (x, mu) in enumerate(links) if not (x[0] == 1 and mu != 0)]
        idxY = [i for i, (x, mu) in enumerate(links) if not (x[0] == 0 and mu != 0)]
    else:
        # On Q_2 = [0,2]^4: A = links strictly in x_0 < 1 (or x_0 <= 1 without x_0=1 spatial),
        # Check X = {x_0 in [0,1]} (first Q_1-slab, 135 links), Y = {x_0 in [1,2]} (second Q_1-slab, 135 links)
        idxA = [i for i, (x, mu) in enumerate(links) if (x[0] == 0 and mu != 0)]  # bottom face C_2 (54 links)
        idxB = [i for i, (x, mu) in enumerate(links) if (x[0] == 2 and mu != 0)]  # top face C_2 (54 links)
        idxX = [i for i, (x, mu) in enumerate(links) if (x[0] < 2 and not (x[0] == 1 and mu == 0))]  # bottom slab
        idxY = [i for i, (x, mu) in enumerate(links) if (x[0] > 0 or (x[0] == 0 and mu == 0))]
        # Simpler symmetric overlap on Q_2: X = all links with x_0 < 2 (and if mu=0, x_0=0), Y = x_0 > 0 (and if mu=0, x_0=1)
        idxX = [i for i, (x, mu) in enumerate(links) if (x[0] == 0) or (x[0] == 1 and mu != 0)]  # slab [0,1] (135 links)
        idxY = [i for i, (x, mu) in enumerate(links) if (x[0] == 2) or (x[0] == 1)]              # slab [1,2] (135 links)

    print(f"\n  Q_{LB} (nL={nL}, |A|={len(idxA)}, |B|={len(idxB)}, |X|={len(idxX)}, |Y|={len(idxY)}):")
    print(f"    {'mass m':8s} | {'rho_disj(A,B)':14s} | {'rho_ov(X,Y)':12s} | {'1 - rho_ov^2 (2-blk gap)':24s}")
    print("    " + "-" * 66)
    for m in (0.01, 0.25, 0.50, 1.00, 1.50, 2.50):
        M = M0 + (m * m) * np.eye(nL)
        Minv = np.linalg.inv(M)
        # Maximal correlation between disjoint A and B in Gaussian measure = ||Cov_AA^{-1/2} Cov_AB Cov_BB^{-1/2}||_2 !
        CAA = Minv[np.ix_(idxA, idxA)]
        CBB = Minv[np.ix_(idxB, idxB)]
        CAB = Minv[np.ix_(idxA, idxB)]
        eA, UA = np.linalg.eigh(CAA); sA = (UA / np.sqrt(eA)[None, :]) @ UA.T
        eB, UB = np.linalg.eigh(CBB); sB = (UB / np.sqrt(eB)[None, :]) @ UB.T
        rho_AB = float(np.linalg.svd(sA @ CAB @ sB, compute_uv=False)[0])
        # For overlapping X, Y: P_X + P_Y gap on X union Y = 1 - ||E_X E_Y|_{perp}||
        # In precision coords, E_X = I - P_X, P_X = M^{1/2} I_X M_{XX}^{-1} I_X^T M^{1/2}.
        eM, UM = np.linalg.eigh(M)
        Wh = (UM * np.sqrt(eM)[None, :]) @ UM.T
        PX = Wh[:, idxX] @ np.linalg.inv(M[np.ix_(idxX, idxX)]) @ Wh[:, idxX].T
        PY = Wh[:, idxY] @ np.linalg.inv(M[np.ix_(idxY, idxY)]) @ Wh[:, idxY].T
        EX = np.eye(nL) - PX
        EY = np.eye(nL) - PY
        # Since X union Y = all links, ker(PX + PY) = 0, so ||EX EY|| = 1 - lambda_min(PX + PY)!
        # Check: lambda_min(PX + PY) = 1 - rho_ov!
        g_XY = float(np.linalg.eigvalsh(PX + PY)[0])
        rho_ov = 1.0 - g_XY
        print(f"    {m:8.2f} | {rho_AB:14.6f} | {rho_ov:12.6f} | {1.0 - rho_ov*rho_ov:24.6f}")

print(f"\nPROBE 2 DONE in {time.time()-t0:.2f}s")
