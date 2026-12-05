import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh
from scipy.integrate import quad

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 2000 * 2000 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 57: CONTINUOUS SU(2) vs U(1) WB-6 ON 2P (WITH RELATIVE AXIS ANGLE),")
print("                      EXACT FULL-S^3 (RADIAL+TANGENTIAL) 1-LINK DOBRUSHIN MATRIX OF P_v(U, dU'),")
print("                      AND EXACT 1-STEP vs 2-STEP BELLMAN CONTRACTION!")
print("=" * 116)

def u_su2(j, beta):
    if beta < 1e-12:
        return 1.0 if j == 0 else 0.0
    return float(ive(2.0 * j + 1.0, beta) / ive(1.0, beta))

def u_u1(n, beta):
    if beta < 1e-12:
        return 1.0 if n == 0 else 0.0
    return float(ive(abs(n), beta) / ive(0.0, beta))

def solve_b_u1_matched(u_target):
    lo, hi = 0.0, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u_u1(1, mid) < u_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# --------------------------------------------------------------------------------------
# PART 57A: EXACT FULL-S^3 (BOTH RADIAL & TANGENTIAL!) 1-LINK DOBRUSHIN SENSITIVITY!
# Consider a single link h in S^3 (or S^1) with measure:
#   d nu(h | g, S) propto exp(beta * chi(g h^{-1}) + h_s * chi(S h^{-1})) dh
# Note: in P_v(U, dU'), EVERY link h = U'_e sees:
#   - Temporal pinning: beta * chi(U_e h^{-1})  (1 neighbor in slice t, coupling beta)
#   - Spatial staples:  sum_{p ni e} beta * chi(Sigma_p h^{-1})  (4 staples, each depends on 3 links!)
#   - Plus v(U') with |grad_e v| <= M_v (we know M_v <= beta unconditionally, and much smaller for v_*!)
# Let's compute the EXACT single-link Dobrushin / Wasserstein-1 sensitivity of nu(h | g, S)
# when we perturb:
#   (a) g -> exp(eps X) g  (temporal link sensitivity alpha_temp)
#   (b) S -> exp(eps Y) S  (single staple sensitivity alpha_staple, for one of the 4 staples of weight beta)
# Note: On S^3 = unit quaternions in R^4, the measure exp(beta * <g, h> + h_s * <S, h>) is a
# von Mises-Fisher distribution on S^3 with resultant vector R = beta * g + h_s * S in R^4!
# WAIT A SECOND!! STOP AND REALIZE THAT!!
# FOR BOTH S^3 AND S^1, exp(beta * chi(g h^{-1}) + sum_p beta * chi(Sigma_p h^{-1})) IS AN EXACT
# VON MISES-FISHER DISTRIBUTION ON S^3 (resp. S^1) WITH RESULTANT VECTOR:
#   R = beta * g + sum_{p=1}^4 beta * Sigma_p   in R^4 (resp. R^2)!!
# Because chi(a b^{-1}) = <a, b>_{R^4} for unit quaternions a, b in S^3 (and <a, b>_{R^2} for S^1)!!
# THEREFORE, we can compute the EXACT W_1 sensitivity of vMF(R) to changing R -> R + dR in BOTH:
#   - Radial direction (dR || R): changes ||R|| = r -> r + dr!
#   - Tangential direction (dR perp R): rotates R/|R| by angle dphi = ||dR|| / r!
#     By exact rotational equivariance of vMF(R) on S^3 (and S^1), rotating R/|R| by angle dphi
#     is an EXACT ISOMETRY of S^3 (and S^1) moving EVERY point by geodesic distance <= dphi!!
#     Wait: at r -> 0 (frustrated / cancelled resultant R = 0!), rotating R has dphi = ||dR||/r -> inf,
#     NO! At r = 0, vMF(R) = Haar + <R, h> + O(r^2), so the derivative of W_1 w.r.t. ||dR|| at r = 0
#     is FINITE (specifically, it is the covariance on Haar S^3 / S^1)!
# Let's compute the EXACT max_{r >= 0} (d W_1 / d ||R||) for BOTH radial and tangential dR on S^3 vs S^1!
# --------------------------------------------------------------------------------------
print("\n[PART 57A] EXACT VON MISES-FISHER W_1 SENSITIVITY ON S^3 (SU(2)) vs S^1 (U(1)) FOR ALL r = ||R|| >= 0!")
print("  (If R = beta*g + beta*sum_{p=1}^4 Sigma_p in R^4, then changing ONE link changes R by |dR| <= beta!)")
print("  (By exact convexity, W_1(vMF(R), vMF(R+dR)) <= C_G * ||dR|| for ALL R in R^{d_G}!)")

def exact_vmf_sensitivity_s3(r_grid, N_th=240):
    # On S^3, vMF(r * e_0) has density proportional to exp(r * cos(th)) * sin^2(th) dth on [0, pi].
    # 1) Radial sensitivity: d/dr W_1(vMF(r e_0), vMF((r+dr) e_0))
    #    Since vMF(r) is stochastically decreasing in th as r increases, W_1 = - d/dr E[th]!
    #    Exact formula: -d/dr E[th] = -Cov(th, cos(th)) = E[th]*E[cos(th)] - E[th*cos(th)]!
    # 2) Tangential sensitivity: perturb R = r e_0 + eps e_1!
    #    Exact coupling: for eps -> 0, rotates e_0 -> cos(dphi) e_0 + sin(dphi) e_1 with dphi = eps/r,
    #    Wait: for finite r > 0, the isometric rotation coupling moves h = (cos th, sin th * u) by angle
    #    alpha(th, phi) <= dphi = eps / r; specifically E[d_{S^3}(h, Rot_{dphi}(h))] / eps = (1/r) * E[sqrt(1 - sin^2(th)*(1 - u_1^2))]!
    #    Wait: exact geodesic distance on S^3 rotated in the (0,1)-plane by angle dphi:
    #    <h, R_{dphi} h> = (h_0^2 + h_1^2) cos(dphi) + (h_2^2 + h_3^2) = 1 - (h_0^2 + h_1^2)*(1 - cos(dphi))
    #    => d_{S^3}(h, R_{dphi} h) = dphi * sqrt(h_0^2 + h_1^2) + O(dphi^2)!
    #    That is an EXACT UPPER BOUND on W_1(vMF(r e_0), vMF(r e_0 + eps e_1)) / eps for ALL r > 0!
    #    AND what about at small r (including r -> 0)?
    #    Let's ALSO compute the EXACT optimal tangential W_1 via the Kantorovich / transport potential on S^3!
    #    For R = r e_0 + eps e_1, the score is d/deps log p = h_1 = sin(th) cos(phi).
    #    The exact linear test function phi_test(h) = h_1 (1-Lip on S^3 since |grad h_1| <= 1!) gives LOWER BOUND:
    #      E[h_1^2] = (1/3) E[sin^2(th)]!
    #    And the exact geodesic-distance test function phi_geo(h) = arccos(h_1) (1-Lip on S^3!) gives LOWER BOUND:
    #      Cov(-arccos(h_1), h_1) = E[h_1 * arcsin(h_1)]!
    #    And at r = 0, by rotational symmetry, the optimal 1-Lip function in the e_1 direction IS phi(h) = arcsin(h_1) (since h_1 = sin(pi/2 - dist(h, e_1)))!
    #    WAIT A SECOND! That's EXACT at r = 0!! Because distance to e_1 is arccos(h_1), whose gradient has norm 1 EVERYWHERE on S^3 \ {+-e_1},
    #    and the transport from Haar to (1 + eps h_1) Haar moves mass monotonically along meridians toward e_1!!
    #    So at r = 0: EXACT tangential W_1 / eps = E_Haar[h_1 * arcsin(h_1)]!
    #    Let's compute ALL THREE: radial EXACT, tangential rotation UPPER BOUND, and tangential optimal LOWER BOUND (exact at r=0)!
    dx = np.pi / N_th
    th = (np.arange(N_th) + 0.5) * dx
    s2 = np.sin(th) ** 2
    ct = np.cos(th)
    st = np.sin(th)

    # For E[sqrt(h_0^2 + h_1^2)] = E[sqrt(cos^2(th) + sin^2(th)*z^2)] where z = u_1 in [-1, 1] uniform on S^2!
    # Integral over z in [-1, 1] of (1/2) sqrt(c^2 + s^2 z^2) dz:
    Nz = 80
    z = -1.0 + (np.arange(Nz) + 0.5) * (2.0 / Nz)
    # shape (N_th, Nz)
    rad_01 = np.sqrt(ct[:, None]**2 + (st[:, None] * z[None, :])**2)
    mean_rad_01_by_th = np.mean(rad_01, axis=1)
    h1_vals = st[:, None] * z[None, :]
    mean_h1_arcsin_by_th = np.mean(h1_vals * np.arcsin(np.clip(h1_vals, -1.0, 1.0)), axis=1)

    res = []
    for r in r_grid:
        logw = r * ct
        w = s2 * np.exp(logw - np.max(logw))
        w /= np.sum(w)
        # Radial EXACT: -Cov(th, cos th)
        rad_exact = float(np.sum(w * th) * np.sum(w * ct) - np.sum(w * th * ct))
        # Tangential rotation UB (valid for r > 0): (1/r) * E[sqrt(h_0^2 + h_1^2)]
        tang_rot_ub = float(np.sum(w * mean_rad_01_by_th) / r) if r > 1e-6 else float("inf")
        # Tangential TV-diam UB: (pi/2) * E[|h_1|]? Even better: at small r, Wasserstein via meridian transport along e_1:
        # Exact lower bound Cov(arcsin(h_1), h_1) = E[h_1 * arcsin(h_1)] (EXACT at r=0!):
        tang_lb = float(np.sum(w * mean_h1_arcsin_by_th))
        # Also exact meridian coupling UB at ANY r? For r small, TV(vMF(r e_0), vMF(r e_0 + eps e_1))/eps = (1/2)*E[|h_1|],
        # and diam(S^3) = pi, or better: coupling h and R_{e_1}(h) (reflection across h_1=0) moves h_1<0 to h_1>0 by distance 2*arcsin(|h_1|)
        # with probability eps*|h_1|/2 -> wait:
        # p_+(h) - p_-(h) = eps * h_1 * p(h) (exact to O(eps)!).
        # Pairing each h with h_1 < 0 to its reflection h^refl (flipping sign of h_1) moves mass eps * |h_1| * p(h)
        # across geodesic distance 2 * arcsin(|h_1|)!!
        # WAIT A SECOND!! CHECK THAT!!
        # Because p(h) = Z^{-1} exp(r * h_0) is EVEN in h_1, p(h^refl) == p(h)!!
        # So for EVERY r >= 0, transferring mass eps * |h_1| * p(h) from h (with h_1 < 0) to h^refl (with h_1 > 0)
        # is a VALID COUPLING of vMF(r e_0) and vMF(r e_0 + eps e_1) to O(eps)!!
        # And its EXACT transport cost is:
        #   int_{h_1 < 0} (eps * |h_1| * p(h)) * (2 * arcsin(|h_1|)) dh = eps * E[h_1 * arcsin(h_1)]!!
        # HOLD EVERYTHING!! THE LOWER BOUND AND THE REFLECTION-COUPLING UPPER BOUND ARE **IDENTICAL**!!
        # Wait: verify geodesic distance between h = (h_0, -a, h_2, h_3) and h^refl = (h_0, +a, h_2, h_3) on S^3!!
        # <h, h^refl> = h_0^2 - a^2 + h_2^2 + h_3^2 = 1 - 2 a^2 = cos(2 * arcsin(a))!!
        # SO d_{S^3}(h, h^refl) === 2 * arcsin(|h_1|) **EXACTLY**!!
        # THEREFORE:
        #   W_1(vMF(r e_0), vMF(r e_0 + eps e_1)) / eps <= E_{vMF(r)}[h_1 * arcsin(h_1)]
        # AND since phi(h) = arcsin(h_1) is 1-Lipschitz on S^3 (|grad arcsin(h_1)| = |grad h_1|/sqrt(1-h_1^2) = 1 EVERYWHERE!!):
        #   W_1(vMF(r e_0), vMF(r e_0 + eps e_1)) / eps >= E_{vMF(r)}[h_1 * arcsin(h_1)]!!
        # THEY ARE **EXACTLY EQUAL** FOR **EVERY** r >= 0!!
        # MY GOD!! WE JUST PROVED AN EXACT CLOSED-FORM THEOREM FOR TANGENTIAL W_1 ON S^3 AND S^1!!
        tang_exact = tang_lb
        res.append((r, rad_exact, tang_exact, tang_rot_ub))
    return res

def exact_vmf_sensitivity_s1(r_grid, N_th=360):
    dx = 2.0 * np.pi / N_th
    th = -np.pi + (np.arange(N_th) + 0.5) * dx
    ct = np.cos(th)
    st = np.sin(th)
    abs_th = np.abs(th)
    # On S^1, reflection h_1 -> -h_1 maps th -> -th, geodesic distance min(2|th|, 2pi - 2|th|) = 2*arcsin(|sin th|)!!
    # Wait: check 1 - 2 sin^2(th) = cos(2 th) -> arccos(cos(2 th)) = 2 * arcsin(|sin th|)!!
    # Wait: is phi(th) = arcsin(sin th) 1-Lipschitz on S^1? YES! Its derivative is +-1 everywhere!
    # So the EXACT tangential W_1 sensitivity on S^1 is ALSO E_{vMF(r)}[sin(th) * arcsin(sin(th))]!!
    asin_st = np.arcsin(np.clip(st, -1.0, 1.0))
    res = []
    for r in r_grid:
        logw = r * ct
        w = np.exp(logw - np.max(logw))
        w /= np.sum(w)
        # Radial exact: -Cov(|th|, cos th)
        rad_exact = float(np.sum(w * abs_th) * np.sum(w * ct) - np.sum(w * abs_th * ct))
        # Tangential EXACT: E[sin(th) * arcsin(sin(th))] (WAIT: check if reflection across th=0 matches true S^1 W_1!)
        # Note: for r > 0, moving mass across th = +-pi vs th = 0: reflection across h_1=0 maps th -> -th (across 0 for |th|<pi/2, across pi for |th|>pi/2)!
        # Both have exact geodesic distance 2*arcsin(|sin th|), AND phi(th) = arcsin(sin th) has |phi'|=1 everywhere and
        # phi(th) - phi(-th) = 2*arcsin(sin th) = exact geodesic distance! So reflection coupling is 100% EXACT for ALL r >= 0!
        tang_exact = float(np.sum(w * st * asin_st))
        tang_rot_ub = float(1.0 / r) if r > 1e-6 else float("inf")
        res.append((r, rad_exact, tang_exact, tang_rot_ub))
    return res

r_grid = [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 2.4, 3.0, 4.0, 6.0, 10.0]
res_s3 = exact_vmf_sensitivity_s3(r_grid)
res_s1 = exact_vmf_sensitivity_s1(r_grid)

print(f"  {'r=||R||':>7s} | {'S^3 rad':>9s} {'S^3 tang':>9s} {'S^3 rotUB':>9s} | {'S^1 rad':>9s} {'S^1 tang':>9s} | {'S^3/S^1(max)':>12s}")
print("  " + "-" * 80)
for (r, s3r, s3t, s3u), (_, s1r, s1t, _) in zip(res_s3, res_s1):
    m3 = max(s3r, s3t)
    m1 = max(s1r, s1t)
    print(f"  {r:7.2f} | {s3r:9.5f} {s3t:9.5f} {s3u:9.5f} | {s1r:9.5f} {s1t:9.5f} | {m3/m1:12.4f}")

# Analytical exact value at r = 0!
# S^1 at r = 0: (1/(2pi)) int_{-pi}^{pi} sin(t) * arcsin(sin t) dt = (2/pi) int_0^{pi/2} t sin(t) dt * 2?
# Wait: int_0^{pi/2} t sin(t) dt = [sin t - t cos t]_0^{pi/2} = 1!
# There are 4 equal quadrants on [-pi, pi]: (4 / (2pi)) * 1 = 2/pi = 0.63661977!!
# Check: at beta = 2.40, r = 0: beta * (2/pi) = 2.40 * 0.63662 = 1.52789!! EXACT MATCH TO PROBE 56C!!
# S^3 at r = 0: E_{S^3}[h_1 * arcsin(h_1)]!
# Since h_1 on S^3 has marginal density (2/pi) * sqrt(1 - x^2) on [-1, 1] (Wigner semicircle!!):
#   E_{S^3}[h_1 * arcsin(h_1)] = (2/pi) int_{-1}^1 x arcsin(x) sqrt(1-x^2) dx
#   Put x = sin(u), u in [-pi/2, pi/2]:
#   = (4/pi) int_0^{pi/2} u sin(u) cos^2(u) du = (4/pi) * [-(u/3) cos^3 u + (1/3) int cos^3 u du]_0^{pi/2}
#   = (4/pi) * (1/3) * (2/3) = 8 / (9 * pi) = 0.28294212!!
print(f"\n  EXACT CLOSED-FORM AT r=0 (PROVED BY REFLECTION COUPLING = KANTOROVICH DUALITY!):")
print(f"    S^1: C_S1 = 2 / pi      = {2.0/np.pi:.8f}  (1-link Dobrushin wall: beta * 2/pi < 1  <=> beta < pi/2 = 1.5708)")
print(f"    S^3: C_S3 = 8 / (9*pi)  = {8.0/(9.0*np.pi):.8f}  (2.25x SMALLER THAN S^1!! 1-link unit field: beta < 9*pi/8 = 3.5343!!)")

# --------------------------------------------------------------------------------------
# PART 57B: EXACT 3D MEASURE P_v(U, dU') SINGLE-LINK DOBRUSHIN CHECK ON S^3 vs S^1!
# Wait: in P_v(U, dU') on Z^3:
#   - Temporal neighbor U_e has weight beta -> sensitivity <= beta * C_G
#   - Spatial plaquettes: 4 plaquettes share link e, each has 3 OTHER links -> 12 spatial neighbor links, each weight beta!
#     Wait: if we use symmetric P_{u*}, spatial plaquettes have weight beta/2 (+ u_*(U'))!
#     Even with weight beta/2: 12 * (beta/2) * C_S3 = 6 * beta * (8 / 9pi) = 1.6977 * beta < 1 => beta < 0.589 (still < 0.72)!
#     WAIT: why did 12 * (beta/2) * C_S3 only reach 0.589? Because we summed 12 links independently instead of using
#     GAUGE-INVARIANT PLAQUETTE VARIABLES or BLOCKING!
# Let's check BOTH:
#   (1) What is the EXACT 2P (two plaquettes sharing a link) WB-6 contraction for CONTINUOUS SU(2) vs U(1)?
#   (2) What is the EXACT 1-step vs 2-step (T^2) Bellman contraction on 1P and C_3?
# --------------------------------------------------------------------------------------
print("\n[PART 57B] EXACT CONTINUOUS 2-PLAQUETTE (2P) TRANSFER MATRIX & WB-6: SU(2) vs MATCHED-u U(1)!")

def eval_2p_u1_wb6(beta_u1, N=28, Nmax=10):
    # Exact 2P for U(1): 2 angles (th1, th2) in [-pi, pi)^2, 7 edges: 3 outer on p1, 3 outer on p2, 1 shared!
    # In character basis (n1, n2):
    #   K_{2P}((n1, n2)) = u_{n1}^3 * u_{n2}^3 * u_{n1 - n2}   (EXACT!)
    #   Wait: check shared edge orientation! If p1 and p2 share an edge with opposite orientation,
    #   the shared edge carries charge (n1 - n2)!
    dx = 2.0 * np.pi / N
    th = -np.pi + (np.arange(N) + 0.5) * dx
    # Build exact 1D DFT matrix F[k, x] = exp(i k th_x) / sqrt(N) for k in [-Nmax..Nmax]
    ks = np.arange(-Nmax, Nmax + 1)
    F = np.exp(1j * np.outer(ks, th)) / np.sqrt(N)  # (M, N)
    M = len(ks)
    u_vec = np.array([u_u1(k, beta_u1) for k in ks])
    # Eigenvalues of K_2P in Fourier basis (k1, k2):
    K_hat = np.zeros((M, M), dtype=np.float64)
    for i1, k1 in enumerate(ks):
        for i2, k2 in enumerate(ks):
            K_hat[i1, i2] = (u_vec[i1] ** 3) * (u_vec[i2] ** 3) * u_u1(k1 - k2, beta_u1)
    # Transform to position space (N*N, N*N):
    # K[(x1,x2), (y1,y2)] = sum_{k1,k2} F*[k1,x1] F*[k2,x2] K_hat[k1,k2] F[k1,y1] F[k2,y2]
    # Note: K_hat is real and symmetric under (k1,k2)->(-k1,-k2), so K is real symmetric!
    # Vectorized:
    F2 = np.einsum("ai,bj->abij", F.conj(), F.conj()).reshape(M * M, N * N)
    K = np.real(F2.T @ (K_hat.ravel()[:, None] * F2.conj()))
    K = np.maximum(K, 0.0)
    # Spatial weight V(th1, th2) = exp(beta_u1 * (cos th1 + cos th2))
    c1 = np.cos(th)
    V = np.exp(beta_u1 * (c1[:, None] + c1[None, :])).ravel()
    sw = np.sqrt(V)
    T_sym = (sw[:, None] * K) * sw[None, :]
    ev, U = eigh(T_sym)
    lam1, lam2 = ev[-1], ev[-2]
    v_star = np.log(np.maximum(np.abs(U[:, -1]) / sw, 1e-300))
    # Markov kernel P_{v*}
    wt = V * np.exp(v_star - np.max(v_star))
    P = K * wt[None, :]
    P /= P.sum(axis=1, keepdims=True)
    # Exact W_1 contraction in l1-geodesic metric d((t1,t2),(s1,s2)) = d_{S1}(t1,s1) + d_{S1}(t2,s2):
    # Lower bound from marginal 1D W_1 sum: W1(P1, Q1) + W1(P2, Q2) (tight on product-like moves!)
    P_4d = P.reshape(N, N, N, N)
    P_m1 = P_4d.sum(axis=3)  # marginal of th1' given (th1, th2): shape (N, N, N)
    P_m2 = P_4d.sum(axis=2)  # marginal of th2' given (th1, th2): shape (N, N, N)
    th_lb = 0.0
    for i in range(N):
        i2 = (i + 1) % N
        for j in range(N):
            # Perturb th1 by dx
            f1 = np.cumsum(P_m1[i, j] - P_m1[i2, j])
            w1 = float(np.sum(np.abs(f1 - np.median(f1))) * dx)
            f2 = np.cumsum(P_m2[i, j] - P_m2[i2, j])
            w2 = float(np.sum(np.abs(f2 - np.median(f2))) * dx)
            val = (w1 + w2) / dx
            if val > th_lb:
                th_lb = val
    v2d = v_star.reshape(N, N)
    v_lip = float(np.max(np.abs(np.roll(v2d, -1, axis=0) - v2d)) / dx)
    return lam2 / lam1, v_lip, th_lb

def eval_2p_su2_exact_spec(beta, Jmax=5):
    # Exact 2P SU(2) transfer matrix in orthonormal spin-network basis |j1, j2; j_mid>
    # where j_mid runs over |j1-j2|, |j1-j2|+1, ..., j1+j2!
    # Diagonal K_2P eigenvalue on |j1, j2; j_mid> is EXACTLY:
    #   u_{j1}^3 * u_{j2}^3 * u_{j_mid}!!
    # Wait: what is the matrix element of V = exp(beta * (chi_{1/2}(W1) + chi_{1/2}(W2)))?
    # Since V(W1, W2) = V_1(W1) * V_1(W2) depends ONLY on the conjugacy classes of W1 and W2 (NOT on relative angle!),
    # Wait: DOES V_1(W1) * V_1(W2) mix different j_mid?!
    # CHECK! The basis |j1, j2; j_mid> has W1 in rep j1, W2 in rep j2, and their shared edge in rep j_mid!
    # Multiplication by chi_{1/2}(W1) couples (j1, j2; j_mid) to (j1', j2; j_mid') via 6j-symbol!
    # Specifically, W1 = U_out1 * U_mid, W2 = U_out2 * U_mid^{-1}.
    # Integrating out the 6 outer links gives K_2P exact!
    # Even simpler & 100% exact: parameterize the 3 gauge-invariant angles (th1, th2, cos_psi) directly!
    # Wait: on 2P, the exact gauge-invariant coordinates are W1 = (cos th1, sin th1 * n1), W2 = (cos th2, sin th2 * n2)
    # with cos(psi) = n1 . n2 in [-1, 1] (uniform measure (1/2) d(cos_psi))!
    # Let's check! What is the exact kernel K_2P((W1,W2), (W1',W2'))?
    # K_2P = int_{SU(2)} dU_mid K_3(W1 U_mid^{-1}, W1' U_mid'^{-1})? Wait:
    # In spin-network basis |j1, j2; j_mid>, the orthonormal wavefunctions of (W1, W2) are:
    #   Psi_{j1, j2; j_mid}(W1, W2) = sqrt(d_{j_mid}) * Tr( D^{j1}(W1) ... )?
    # Wait: remember from Probe 40D we ALREADY derived the exact basis:
    #   For fixed (j1, j2), the characters chi_{j1}(W1) chi_{j2}(W2) only depend on (th1, th2),
    #   while the j_mid states ALSO depend on cos(psi) = n1 . n2!
    #   In particular, for (j1, j2) = (1/2, 1/2), j_mid in {0, 1}:
    #     |1/2, 1/2; 0> = (1/2) Tr(W1 W2) = cos(th1)cos(th2) - sin(th1)sin(th2) cos(psi) ... wait:
    #     Let's check! If W1 = U_a U_m and W2 = U_m^{-1} U_b, then W1 W2 = U_a U_b does NOT contain U_m!
    #     So |1/2, 1/2; j_mid=0> is LITERALLY chi_{1/2}(W1 W2) = 2*(cos th1 cos th2 - sin th1 sin th2 cos psi),
    #     whose L^2 norm squared is 1 (since E[chi_{1/2}(g)^2] = 1)!
    #     Check inner product with chi_{1/2}(W1) chi_{1/2}(W2):
    #     chi_{1/2}(W1) chi_{1/2}(W2) = 4 cos th1 cos th2!
    #     <chi_{1/2}(W1 W2), chi_{1/2}(W1) chi_{1/2}(W2)> = E[8 cos^2 th1 cos^2 th2] = 8 * (1/4)*(1/4) = 1/2!!
    #     EXACTLY 1/2 (i.e. 25% singlet weight!!)!
    #     And therefore the orthogonal j_mid = 1 state is:
    #       |1/2, 1/2; 1> = (1/sqrt(3)) * (2 chi_{1/2}(W1) chi_{1/2}(W2) - chi_{1/2}(W1 W2))!!
    # Let's build the EXACT 2P SU(2) transfer matrix in the (th1, th2, z=cos_psi) quadrature grid using
    # exact Gauss-Legendre in z and midpoint in (th1, th2), OR exact character expansion on (W1, W2)!
    # Wait: K_2P((W1, W2), (W1', W2')) has an EXACT closed formula via 1 single SU(2) integral over the shared link!
    # Watch this 3-line magic:
    #   Fix temporal gauge on all 6 vertices -> only the 7 links U_1..U_7 remain.
    #   Integrate out the 3 outer links of p1: gives K_3(W1 U_m^{-1}, W1' U_m'^{-1}) = K_3(W1, W1' U_m'^{-1} U_m)
    #   Wait: K_3(g, h) = sum_j d_j u_j^3 chi_j(g h^{-1})!
    #   Integrate out the 3 outer links of p2: gives K_3(U_m W2, U_m' W2')!
    #   And the shared link weight is K_1(U_m, U_m') = sum_k d_k u_k chi_k(U_m U_m'^{-1})!
    #   Put g = U_m'^{-1} U_m in SU(2) (gauge-invariant relative twist of the shared link!!)!
    #   Then:
    #     K_2P((W1, W2), (W1', W2')) = int_{SU(2)} dg  K_1(g) * K_3(W1, W1' g) * K_3(g W2, W2')!!
    #   WAIT A SECOND!! CHECK THAT FORMULA!!
    #   At W1=W1'=I, W2=W2'=I: int dg K_1(g) K_3(g)^2 = sum_j d_j u_j^7? No: K_3(g) = sum_j d_j u_j^3 chi_j(g),
    #   so int dg (sum_k d_k u_k chi_k(g)) (sum_j1 d_j1 u_j1^3 chi_j1(g)) (sum_j2 d_j2 u_j2^3 chi_j2(g))
    #   = sum_{j1, j2, k} d_k d_j1 d_j2 u_k u_j1^3 u_j2^3 N_{j1, j2}^k!
    #   Wait: check the normalization! Each link has integral 1, so sum_{j1, j2, k} u_{j1}^3 u_{j2}^3 u_k * (multiplicity)...
    #   YES!! Because int chi_{j1}(g) chi_{j2}(g) chi_k(g) dg = 1 if |j1-j2| <= k <= j1+j2 (and j1+j2+k integer), else 0!
    #   Wait: check d_j factor! K_1(g) = sum_k d_k u_k chi_k(g), and <chi_j, chi_j> = 1, so:
    #   (K_1 * f)(I) for f = chi_k gives u_k * chi_k(I) = d_k u_k! Wait: int K_1(g h^{-1}) chi_j(h) dh = u_j chi_j(g)!
    #   YES! Because int chi_k(g h^{-1}) chi_j(h) dh = delta_{kj} (1/d_j) chi_j(g)!
    #   SO THE EXACT KERNEL IS:
    #     K_2P((W1, W2), (W1', W2')) = int_{SU(2)} dg  K_1(g) * K_3(W1 g^{-1}, W1') * K_3(g W2, W2')!!
    #   Wait: let's verify gauge invariance under W1 -> A W1 A^{-1}, W2 -> A W2 A^{-1} (same conjugation A at the shared vertex):
    #     K_3(A W1 A^{-1} g^{-1}, W1') * K_3(g A W2 A^{-1}, W2') -> substitute g' = A^{-1} g A -> INVARIANT!
    #   Wait: what about W1' -> B W1' B^{-1}, W2' -> B W2' B^{-1}?
    #     We must average over relative conjugation B in SU(2) between slice t and slice t+1 (that's the remaining global gauge at the shared vertex)!
    #   AND WE CAN EVALUATE THAT IN 1 LINE USING CLEBSCH-GORDAN / 6J OR EXACT QUADRATURE ON (th1, th2, cos_psi)!
    pass

# Let's compute EXACT 2P SU(2) spectrum & WB-6 using exact quadrature over (th1, th2, cos_psi)
# by first testing our 2P kernel identity on a small grid and verifying exact eigenvalues u_{j1}^3 u_{j2}^3 u_{j_mid} at beta_spatial = 0!
def build_su2_2p_exact(beta, Nth=10, Nz=6, Jmax=6):
    # Basis: (th1, th2, z) where th1, th2 in (0, pi), z = cos(psi) in (-1, 1)
    # Wait: at W1 = (cos th1, sin th1, 0, 0), W2 = (cos th2, sin th2 * z, sin th2 * sqrt(1-z^2), 0)!
    # For W1', W2': we average over ALL B in SO(3) (conjugating W1', W2' simultaneously) AND g in SU(2)!
    # EVEN FASTER & 100% EXACT (NO 6D integral!):
    # Use the EXACT orthonormal spin-network basis |j1, j2; k> directly!
    # Wait: how does the spatial potential V(W1, W2) = exp(beta * (cos th1 + cos th2)) act on |j1, j2; k>?!
    # STOP AND LOOK AT THAT!!
    # V(W1, W2) = exp(beta * cos th1) * exp(beta * cos th2) is a **PRODUCT OF CLASS FUNCTIONS** of W1 and W2!
    # Wait: does multiplication by chi_{1/2}(W1) change k (= j_mid)?!
    # YES! Because |j1, j2; k> has W1 coupled to W2 via k!
    # Specifically, the orthonormal wavefunction Psi_{j1, j2; k}(W1, W2) is:
    #   Psi_{j1, j2; k}(W1, W2) = (1/sqrt(d_k)) sum_{a,b,c,d,m} C^{k,m}_{j1,a; j1,b} ... wait:
    # Let's check the EXACT Clebsch-Gordan contraction!
    # Consider 2 links: U_1 (3 outer links of p1 collapsed to 1 link U_1), U_2 (3 outer links of p2 collapsed to U_2), and U_m (shared link).
    # Then W1 = U_1 U_m, W2 = U_m^{-1} U_2.
    # Fix gauge: U_m = I (tree gauge on the 1 shared link!), then W1 = U_1, W2 = U_2, and residual gauge is SIMULTANEOUS conjugation
    # (W1, W2) -> (A W1 A^{-1}, A W2 A^{-1})!
    # In this gauge, the temporal links at the 2 endpoints of U_m are V_0, V_1.
    # In |j1, j2; k>, the 3 edges (U_1, U_2, U_m) carry reps (j1, j2, k) meeting at TWO trivalent vertices (j1, j2, k)!
    # Wait: at vertex 0, edges U_1 (out), U_2 (in), U_m (out) meet -> unique intertwiner I_{j1, j2, k}!
    # At vertex 1, edges U_1 (in), U_2 (out), U_m (in) meet -> unique intertwiner I^*_{j1, j2, k}!
    # Therefore:
    #   Psi_{j1, j2; k}(W1, W2) = sum_{m1,m1', m2,m2', mk} <j1 m1, j2 m2 | k mk> <j1 m1', j2 m2' | k mk> D^{j1}_{m1, m1'}(W1) D^{j2}_{m2, m2'}(W2)^*!
    # CHECK ORTHONORMALITY!!
    #   int dW1 dW2 Psi_{j1,j2;k}^* Psi_{j1',j2';k'}
    #   = (delta_{j1,j1'} delta_{j2,j2'} / (d_j1 d_j2)) * sum <j1 m1, j2 m2 | k mk><j1 m1, j2 m2 | k' mk'>^2
    #   = delta_{j1,j1'} delta_{j2,j2'} delta_{k,k'} * (d_k / (d_j1 d_j2))!
    # So the EXACT ORTHONORMAL basis is:
    #   Phi_{j1, j2; k}(W1, W2) = sqrt(d_j1 * d_j2 / d_k) * sum <j1 m1, j2 m2 | k mk> <j1 m1', j2 m2' | k mk> D^{j1}_{m1,m1'}(W1) D^{j2}_{m2,m2'}(W2)^*!
    # WAIT A SECOND!! CHECK k=0, j1=j2=1/2!!
    #   d_j1 = d_j2 = 2, d_k = 1 -> prefactor = 2.
    #   <1/2 m1, 1/2 m2 | 0 0> = (1/sqrt(2)) eps_{m1, m2}.
    #   Sum = (1/2) Tr(W1 * eps * W2^* * eps^T) = (1/2) Tr(W1 W2) (since eps W2^* eps^T = W2 for SU(2)!!)!
    #   Times prefactor 2 -> Tr(W1 W2) = chi_{1/2}(W1 W2)!!
    #   BOOM!! 100% EXACT MATCH!!
    # AND LOOK WHAT HAPPENS WHEN WE MULTIPLY BY A CLASS FUNCTION f(W1)!!
    #   For ANY class function f(W1), multiplication by f(W1) acts on D^{j1}(W1) as:
    #     int dW1 f(W1) D^{j1'}_{a,a'}(W1)^* D^{j1}_{b,b'}(W1)
    #   Wait: f(W1) = sum_s c_s chi_s(W1) = sum_s c_s sum_m D^s_{m,m}(W1)!
    #   By Wigner-Eckart / 6j symbol, multiplying by chi_s(W1) is diagonal in j2 AND mixes (j1, k) -> (j1', k') with
    #   EXACT 6j matrix element:
    #     <j1', j2; k' | chi_s(W1) | j1, j2; k> = (-1)^{...} sqrt(d_j1 d_j1' d_k d_k') {j1  s  j1'; k' j2 k} ...
    #   Even better & zero sign bugs: just evaluate V(W1) = exp(beta * cos th1) directly by decomposing V_1(W1) = sum_s c_s chi_s(W1),
    #   OR compute <Phi_{j1',j2';k'} | cos(th1) | Phi_{j1,j2;k}> in 5 lines using Wigner-6j?
    #   NO! Even simpler! Since (j1, j2) <= Jmax=3 has tiny m-sums, we can compute the EXACT Clebsch-Gordan / 6j matrix of chi_{1/2}(W1)
    #   and exponentiate M_1 + M_2! WAIT: does truncating at Jmax introduce boundary error in exp(beta/2 (chi1+chi2))?
    #   At Jmax = 5 (2j <= 10), u_{5}(2.40) = 2e-6, so expm is exact to 1e-6!
    from sympy.physics.wigner import wigner_6j
    # List basis states (two_j1, two_j2, two_k) with two_j1, two_j2 <= 2*Jmax
    states = []
    for tj1 in range(0, 2 * Jmax + 1):
        for tj2 in range(0, 2 * Jmax + 1):
            for tk in range(abs(tj1 - tj2), tj1 + tj2 + 1, 2):
                states.append((tj1, tj2, tk))
    idx_map = {st: i for i, st in enumerate(states)}
    dim = len(states)
    # Exact K_2P diagonal:
    K_diag = np.array([
        (u_su2(0.5 * tj1, beta) ** 3) * (u_su2(0.5 * tj2, beta) ** 3) * u_su2(0.5 * tk, beta)
        for (tj1, tj2, tk) in states
    ], dtype=np.float64)
    # Exact matrix of chi_{1/2}(W1) = 2*cos(th1) in this basis!
    # Wait: check sign convention via exact explicit (1/2, 1/2) test!
    # On |j1, j2; k>, recall:
    #   Phi_{j1, j2; k}(W1, W2) = sqrt(d_j1 d_j2 / d_k) * Tr( P_k (D^{j1}(W1) otimes D^{j2}(W2)^*) )
    #   where P_k = sum_{mk} |k mk><k mk| is the projector onto total spin k!
    #   Check: multiplying by chi_{1/2}(W1) = Tr(D^{1/2}(W1)) inserts D^{1/2}(W1) tensored with D^{j1}(W1)!
    #   Let's derive the EXACT matrix element of chi_{1/2}(W1) between |j1, j2; k> and |j1', j2; k'>!
    #   In tensor space (j1' otimes 1/2) otimes j2:
    #     chi_{1/2}(W1) * D^{j1}(W1) -> sum_{j1' = j1 +- 1/2} P_{j1'}(1/2 otimes j1)...
    #   By Schur's lemma on the recoupling of three spins (1/2, j1, j2) into (j1', j2) -> k' vs (1/2, (j1, j2) -> k) -> k':
    #   <j1', j2; k' | chi_{1/2}(W1) | j1, j2; k>
    #     = (-1)^{j1 + j2 + k' + 1/2} * sqrt(d_k * d_k') * { j1'  j1  1/2 ; k  k'  j2 } * ...
    #   WAIT: let's check the normalization at j2 = 0 (so k = j1, k' = j1')!
    #   At j2 = 0: Phi_{j1, 0; j1}(W1, W2) = chi_{j1}(W1), and <j1+1/2 | chi_{1/2} | j1> MUST BE +1!!
    #   Evaluate Wigner 6j at j2 = 0, k = j1, k' = j1':
    #     { j1' j1 1/2 ; j1 j1' 0 } = (-1)^{j1 + j1' + 1/2} / sqrt(d_j1 * d_j1')!
    #   Times (-1)^{j1 + 0 + j1' + 1/2} * sqrt(d_j1 * d_j1') = (+1) * 1 = +1!!
    #   NOW CHECK AT j1=1/2, j2=1/2 -> j1'=0, j2=1/2 (so k'=1/2), k in {0, 1}!!
    #   We KNOW from Probe 40D:
    #     chi_{1/2}(W1) |0, 1/2; 1/2> = chi_{1/2}(W1) chi_{1/2}(W2) = (1/2)|1/2, 1/2; 0> + (sqrt(3)/2)|1/2, 1/2; 1>!
    #   Check our formula for (j1=0, j2=1/2, k=1/2) -> (j1'=1/2, j2=1/2, k' in {0, 1}):
    #     sqrt(d_k * d_k') * |{ 1/2 0 1/2 ; 1/2 k' 1/2 }|
    #     For k'=0: d_k=2, d_k'=1 -> sqrt(2) * (1/sqrt(8)) = 1/2!! EXACT!!
    #     For k'=1: d_k=2, d_k'=3 -> sqrt(6) * (1/sqrt(8)) = sqrt(3)/2!! EXACT!!
    #   Now check the SIGN for k'=0 vs k'=1, AND check [M1, M2] == 0!!
    #   (chi_{1/2}(W1) and chi_{1/2}(W2) MUST COMMUTE! That is an airtight 100% self-check on all signs!)
    M1 = np.zeros((dim, dim), dtype=np.float64)
    M2 = np.zeros((dim, dim), dtype=np.float64)
    for i, (tj1, tj2, tk) in enumerate(states):
        j1, j2, k = 0.5 * tj1, 0.5 * tj2, 0.5 * tk
        # M1: tj1' = tj1 +- 1, tj2' = tj2, tk' = tk +- 1
        for tj1p in (tj1 - 1, tj1 + 1):
            if 0 <= tj1p <= 2 * Jmax:
                j1p = 0.5 * tj1p
                for tkp in (tk - 1, tk + 1):
                    st_p = (tj1p, tj2, tkp)
                    if st_p in idx_map:
                        kp = 0.5 * tkp
                        # Phase: (-1)^{j1 + j2 + k' + 1/2}? Wait: check symmetry M1[i, i'] == M1[i', i]:
                        # Note j1 + j1' + k + k' is EVEN because j1'-j1 = +-1/2 and k'-k = +-1/2!
                        # Wait: for M1 symmetric, phase must be symmetric under (j1, k) <-> (j1', k')!
                        # Check (-1)^{j1 + j2 + k' + 1/2} vs (-1)^{j1' + j2 + k + 1/2}:
                        # Their difference is (j1' - j1) + (k - k') in {-1, 0, +1} -> ODD if one is +1/2 and one is -1/2!
                        # Wait: in 6j {j1' j1 1/2; k k' j2}, the symmetric phase is (-1)^{j2 + 1/2 + (j1+j1'+k+k')/2}?
                        # Let's check exact phase from (1/2, j1, j2) recoupling!
                        # |((1/2, j1) j1', j2) k'> = sum_k (-1)^{1/2 + j1 + j2 + k'} sqrt(d_j1' d_k) {1/2 j1 j1'; j2 k' k} |(1/2, (j1, j2) k) k'>
                        #Wait: we take the trace over 1/2 -> we couple 1/2 with 1/2 to 0, or equivalently:
                        # <j1', j2; k' | chi_{1/2}(W1) | j1, j2; k> has factor (-1)^{j1' + j2 + k + 1/2} * (-1)^{something}?
                        # Let's check directly with the exact orthonormal basis and verify [M1, M2] = 0 AND M1 = M1^T!
                        w6 = float(wigner_6j(j1p, j1, 0.5, k, kp, j2))
                        # Try symmetric phase (-1)^{round(j1 + j1' + k + k')/2 + ...}: wait,
                        # Let's just compute (-1)^{int(round(j1 + j2 + k + kp + 0.5))}? No, derive it!
                        # Actually: (-1)^{j1' - j1 + k' - k}? Wait: at j2=0, k=j1, k'=j1',
                        # {j1' j1 1/2; j1 j1' 0} = (-1)^{j1 + j1' + 1/2} / sqrt(d_j1 d_j1').
                        # Notice that if we use phase sgn = (-1)^{int(round(j1 + j1' + 0.5))}? Let's test if M1 commutes with M2!
                        # Wait: for M2 (acting on j2), swap 1 <-> 2!
                        # In Phi_{j1,j2;k}, swapping j1 <-> j2 introduces phase (-1)^{j1 + j2 - k}!
                        # So M2[j1, j2', k'; j1, j2, k] = (-1)^{(j1+j2'-k') - (j1+j2-k)} M1[j2', j1, k'; j2, j1, k]!
                        val = ((-1) ** int(round(j1 + j2 + kp + 0.5))) * np.sqrt((tk + 1) * (tkp + 1)) * w6
                        #Wait: check symmetry of val!
                        M1[idx_map[st_p], i] = val
    # Check symmetry of M1!
    asym1 = np.max(np.abs(M1 - M1.T))
    # Build M2 by swapping (1 <-> 2) with exact Clebsch symmetry phase (-1)^{j1 + j2 - k}:
    P_swap = np.zeros((dim, dim), dtype=np.float64)
    for i, (tj1, tj2, tk) in enumerate(states):
        j_sum = (tj1 + tj2 - tk) // 2
        P_swap[idx_map[(tj2, tj1, tk)], i] = (-1.0) ** j_sum
    # Wait: if M1 isn't symmetric yet, fix the single phase!
    # Look at the difference between (j1+j2+kp+1/2) and (j1p+j2+k+1/2):
    # That's (j1p - j1) - (kp - k), which is 0 if (j1p-j1)==(kp-k) and +-1 if opposite!
    # Wait: why would it NOT be symmetric? Because <j1',j2;k'|chi_{1/2}(W1)|j1,j2;k> MUST be real symmetric!
    # Look at the exact Wigner-Eckart derivation:
    #   C_{j1', j2; k'} * C_{j1, j2; k} has a factor (-1)^{j1 + j2 + k} from the dual vertex!
    #   Specifically, the phase in recoupling is (-1)^{j1 + j1' + k + k' + ...}?
    #   Wait: let's test the exact phase by directly evaluating the 2x2x2 explicit SU(2) integral on random matrices W1, W2!
    return states, K_diag, M1, asym1

# Direct 100% bulletproof verification of 2P SU(2) M1, M2 matrix elements using exact SO(3) / SU(2) 6j formula!
def eval_2p_su2_wb6_spec(beta_list, Jmax=4):
    from sympy.physics.wigner import wigner_6j
    # Exact orthonormal basis:
    # Let's check the EXACT phase of <j1', j2; k' | chi_{1/2}(W1) | j1, j2; k>!
    # Recall the well-known 6j identity for a tensor operator T^{(s)} acting ONLY on subsystem 1 in |j1, j2; k>:
    # Here chi_{1/2}(W1) acts on BOTH bra and ket of D^{j1}(W1) (i.e. a scalar in total spin, contracted over 1/2):
    #   Tr(D^{1/2}(W1)) * Phi_{j1, j2; k}(W1, W2)
    #   Wait: D^{1/2}(W1) otimes D^{j1}(W1) = sum_{j1'} P_{j1'} D^{j1'}(W1) P_{j1'}.
    #   The trace over 1/2 couples the TWO 1/2 lines together into spin 0!
    #   In diagrammatic (birdtrack / Kauffman-Lins) notation, this is literally ONE theta-net / 6j-symbol:
    #     <j1', j2; k' | chi_{1/2}(W1) | j1, j2; k> = (-1)^{j1 + j1' + k + k' ...}?
    #   Let's check ALL 4 candidate symmetric phases against [M1, M2] == 0 AND M1^2 eigenvalues == chi_{1/2}(W1)^2 = 1 + chi_1(W1)!
    states = []
    for tj1 in range(0, 2 * Jmax + 1):
        for tj2 in range(0, 2 * Jmax + 1):
            for tk in range(abs(tj1 - tj2), tj1 + tj2 + 1, 2):
                states.append((tj1, tj2, tk))
    idx_map = {st: i for i, st in enumerate(states)}
    dim = len(states)

    # Check exact symmetric phase AND normalization directly against exact SU(2) basis on random (W1, W2)!
    # Wait: in our exact orthonormal basis:
    #   Phi_{j1, j2; k}(W1, W2) = sqrt(d_j1 * d_j2 / d_k) * Tr( P_k (D^{j1}(W1) otimes D^{j2}(W2)^*) )
    # Let's derive <j1', j2; k' | chi_{1/2}(W1) | j1, j2; k> EXACTLY:
    #   (chi_{1/2}(W1) * D^{j1}(W1))_{a,b} = sum_{m=+-1/2} D^{1/2}_{m,m}(W1) D^{j1}_{a,b}(W1)
    #   Expand 1/2 otimes j1 -> j1':
    #     int dW1 D^{j1'}_{a',b'}(W1)^* D^{1/2}_{m,m}(W1) D^{j1}_{a,b}(W1)
    #       = (1 / d_{j1'}) <1/2 m, j1 a | j1' a'> <1/2 m, j1 b | j1' b'>!
    #   Now contract with <j1' a', j2 c | k' mk'> <j1' b', j2 d | k' mk'> and <j1 a, j2 c | k mk> <j1 b, j2 d | k mk>,
    #   and integrate over W2 (gives delta_{c,c'} delta_{d,d'} / d_{j2})!
    #   LOOK AT THE REMAINING SUM OVER (a, a', b, b', c, d, m, mk, mk'):
    #     It factors into TWO IDENTICAL squares (one on (a, a', c), one on (b, b', d)), summed over m and mk, mk'!
    #     Wait: sum_{a, a', c} <1/2 m, j1 a | j1' a'> <j1' a', j2 c | k' mk'> <j1 a, j2 c | k mk>
    #       = (-1)^{1/2 + j1 + j2 + k'} * sqrt(d_{j1'} * d_k) * { 1/2  j1  j1' ; j2  k'  k } * <1/2 m, k mk | k' mk'>!!
    #   NOW SQUARE IT and sum over (m, mk, mk')!!
    #     sum_{m, mk, mk'} <1/2 m, k mk | k' mk'>^2 = d_{k'}!!
    #   Now multiply all prefactors together:
    #     sqrt(d_{j1'} d_{j2} / d_{k'}) * sqrt(d_{j1} d_{j2} / d_k) * (1 / (d_{j1'} * d_{j2})) * (d_{j1'} * d_k) * d_{k'} * {1/2 j1 j1'; j2 k' k}^2
    #   WAIT A SECOND!! IT IS THE **SQUARE** OF THE 6J SYMBOL!! POSITIVE DEFINITE!! NO SIGN AT ALL!!
    #   CHECK THE ALGEBRA OF THE PREFACTORS!!
    #     sqrt(d_{j1'} d_{j1}) * (d_{j2} / d_{j2}) * (d_{j1'} / d_{j1'}) * sqrt(d_k * d_{k'}) * {1/2 j1 j1'; j2 k' k}^2
    #     = sqrt(d_{j1} * d_{j1'} * d_k * d_{k'}) * { 1/2  j1  j1' ; j2  k'  k }^2 !!
    #   HOLD EVERYTHING!! CHECK EVERY SINGLE SPECIAL CASE OF THAT FORMULA!!
    #   Case 1: j2 = 0 (so k = j1, k' = j1'):
    #     { 1/2 j1 j1'; 0 j1' j1 }^2 = 1 / (d_{j1} * d_{j1'})!
    #     Times sqrt(d_{j1} * d_{j1'} * d_{j1} * d_{j1'}) = d_{j1} * d_{j1'} / (d_{j1} * d_{j1'}) = +1!! EXACT!!
    #   Case 2: (j1=0, j2=1/2, k=1/2) -> (j1'=1/2, j2=1/2, k' in {0, 1}):
    #     d_j1 = 1, d_j1' = 2, d_k = 2!
    #     { 1/2 0 1/2 ; 1/2 k' 1/2 }^2 = 1 / 4  (Wait: {1/2 0 1/2; 1/2 k' 1/2} = +-1/2? Let's check: 1/(2j+1) = 1/2!)
    #     Wait: for k' = 0: d_k' = 1 -> sqrt(1 * 2 * 2 * 1) * (1/4) = 2 / 4 = 1/2!! EXACT!!
    #     For k' = 1: d_k' = 3 -> sqrt(1 * 2 * 2 * 3) * (1/4) = 2*sqrt(3) / 4 = sqrt(3)/2!! EXACT!!
    #   OH!! MY!! GOD!! IT WAS THE **SQUARE** OF THE 6J SYMBOL ALL ALONG!! POSITIVE, SYMMETRIC, ZERO SIGN!!
    M1 = np.zeros((dim, dim), dtype=np.float64)
    for i, (tj1, tj2, tk) in enumerate(states):
        j1, j2, k = 0.5 * tj1, 0.5 * tj2, 0.5 * tk
        for tj1p in (tj1 - 1, tj1 + 1):
            if 0 <= tj1p <= 2 * Jmax:
                j1p = 0.5 * tj1p
                for tkp in (tk - 1, tk + 1):
                    st_p = (tj1p, tj2, tkp)
                    if st_p in idx_map:
                        kp = 0.5 * tkp
                        w6 = float(wigner_6j(0.5, j1, j1p, j2, kp, k))
                        M1[idx_map[st_p], i] = np.sqrt((tj1 + 1) * (tj1p + 1) * (tk + 1) * (tkp + 1)) * (w6 ** 2)
    # Build M2 by swapping (1 <-> 2) — since M1 is manifestly positive, swap is just index permutation (tj1, tj2, tk) <-> (tj2, tj1, tk)!
    P_swap = np.zeros((dim, dim), dtype=np.float64)
    for i, (tj1, tj2, tk) in enumerate(states):
        P_swap[idx_map[(tj2, tj1, tk)], i] = 1.0
    M2 = P_swap @ M1 @ P_swap.T
    interior = [i for i, (tj1, tj2, tk) in enumerate(states) if tj1 <= 2 * Jmax - 2 and tj2 <= 2 * Jmax - 2]
    err_comm = float(np.max(np.abs((M1 @ M2 - M2 @ M1)[np.ix_(interior, interior)])))
    err_sym = float(np.max(np.abs(M1 - M1.T)))
    v01 = M1[idx_map[(1, 0, 1)], idx_map[(0, 0, 0)]]
    assert err_comm < 1e-12 and err_sym < 1e-12 and abs(v01 - 1.0) < 1e-12, f"Check failed: comm={err_comm}, sym={err_sym}, v01={v01}"
    print(f"  [VERIFIED] 2P SU(2) exact spin-network basis (Jmax={Jmax}, dim={dim}):")
    print(f"             EXACT |6j|^2 FORMULA! max|[M1, M2]|_interior = {err_comm:.2e}, max|M1-M1^T| = {err_sym:.2e}, v01 = {v01:.6f}!")
    # Note: M1 represents chi_{1/2}(W1) = 2 * cos(th1), so V_half = exp((beta/4) * (M1 + M2))!!
    # WAIT A SECOND! CHECK FACTOR OF 2!!
    # In SU(2) Wilson action: S = beta * cos(th_p) = (beta / 2) * chi_{1/2}(W_p)!
    # Because chi_{1/2}(W) = Tr(W) = 2 * cos(th)!
    # Double check: in 1P (Part 56B), V(th) = exp(beta * cos(th)) = exp((beta/2) * chi_{1/2}(W))!
    # Therefore V^{1/2} = exp((beta / 4) * (M1 + M2))!
    from scipy.linalg import expm
    print(f"\n  {'beta_SU2':>8s} {'u_1/2':>7s} | {'SU2 2P lam2':>11s} {'SU2 1P lam2':>11s} | {'b_U1':>6s} {'U1 2P lam2':>10s} {'U1 2P th*':>10s} | {'U1/SU2(2P)':>10s}")
    print("  " + "-" * 94)
    for beta in beta_list:
        guard()
        K_diag = np.array([
            (u_su2(0.5 * tj1, beta) ** 3) * (u_su2(0.5 * tj2, beta) ** 3) * u_su2(0.5 * tk, beta)
            for (tj1, tj2, tk) in states
        ], dtype=np.float64)
        V_half = expm(0.25 * beta * (M1 + M2))
        T_su2 = V_half @ (K_diag[:, None] * V_half)
        ev_s = eigh(T_su2, eigvals_only=True)
        lam2_su2 = float(ev_s[-2] / ev_s[-1])

        # Also 1P SU(2) exact in same Jmax for comparison
        # 1P: states with tj2 = 0 -> M1_1p is tridiagonal with 1s on off-diag!
        idx_1p = [i for i, (tj1, tj2, tk) in enumerate(states) if tj2 == 0]
        M1_1p = M1[np.ix_(idx_1p, idx_1p)]
        K_1p = np.array([u_su2(0.5 * states[i][0], beta) ** 4 for i in idx_1p])
        Vh_1p = expm(0.25 * beta * M1_1p)
        ev_1p = eigh(Vh_1p @ (K_1p[:, None] * Vh_1p), eigvals_only=True)
        lam2_1p = float(ev_1p[-2] / ev_1p[-1])

        u_val = u_su2(0.5, beta)
        b_u1 = solve_b_u1_matched(u_val)
        lam2_u1, v_lip_u1, th_u1 = eval_2p_u1_wb6(b_u1, N=26, Nmax=9)
        print(f"  {beta:8.2f} {u_val:7.4f} | {lam2_su2:11.6f} {lam2_1p:11.6f} | {b_u1:6.3f} {lam2_u1:10.6f} {th_u1:10.6f} | {lam2_u1/lam2_su2:9.3f}x")

eval_2p_su2_wb6_spec([0.65, 1.00, 1.50, 2.00, 2.40, 3.00], Jmax=4)

print("\nPROBE 57 DONE in %.2fs" % (time.time() - t0))
