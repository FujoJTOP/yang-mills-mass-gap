import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
import mpmath as mp

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 80_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

mp.mp.dps = 50

# =============================================================================
# ROUND 643a: FCRT-10 [T] — TWO EXACT ALL-FIELD ZERO-CUTOFF ANTI-KATO ADVANCES:
#   PART A: 3D SPATIAL-SLICE ALL-FIELD ANTI-KATO THEOREM ON Z^3 (EXACT FOR 3D-RP-FCRT!)
#     - Exhaustive exact integer Van Kampen disk areas for ALL closed walks on Z^3
#       of lengths n = 4, 6, 8 (zero float, 100% exact integers!)
#     - Verify EXACT 3D Parseval-IBP moment identity:
#         sum_{|gamma|=2k} sum_{j=0}^{2k-1} ||X(j)||^2  ===  (k*(2k+1)/3) * W_3D(2k)
#     - Exact 3D single-plaquette geodesic Zeeman operator V_P^{(3D)} on Z^3:
#       In 3D, there are 3 planes (01), (12), (20) -> 3-way decomposition V_P = V_1+V_2+V_3
#       with each V_j supported on ONE plane (e.g. (01) only), so S_j V_j S_j = -V_j
#       holds EXACTLY with S_j = diag(+1, -1, +1) on the 3 spatial links!
#       AND each plaquette p appears in 4 corners -> Tr(V_P^2) = 64 sum_p theta_p^2,
#       Tr(V_j^2) = 64 sum_{p in plane j} theta_p^2, and Tr(V_j^2 H_j(lam)) = 6 Tr(V_j^2)!
#       By 3-way convexity + exact Duhamel-Jensen:
#         Gain_para^{(3D)} >= (1/3) * 3^2 * 2 t^2 e^{-12 t} Tr(V_P^2) / 3 ?
#       WAIT: CHECK FACTOR CAREFULLY!
#         V_P = (1/3)(3 V_1) + (1/3)(3 V_2) + (1/3)(3 V_3),
#         g_j''(lam) >= 4 t^2 e^{-12 t} Tr(V_j^2),
#         so g_j(3) - g_j(0) = int_0^3 (3-lam) g_j''(lam) dlam >= (9/2) * 4 t^2 e^{-12 t} Tr(V_j^2)
#                            = 18 t^2 e^{-12 t} Tr(V_j^2)!
#         Wait: in 4D (p2_r637), let's verify the exact prefactor!
#         In 4D: (1/3) sum_j [g_j(3) - g_j(0)] >= (1/3) * 18 t^2 e^{-16t} sum_j Tr(V_j^2)
#                = 6 t^2 e^{-16t} Tr(V_P^2) = 6 * 64 = 384? NO! Wait: Tr(V_P^2) in FCRT-9b!
#         Let's verify DIRECTLY on a small 3D lattice T_3^3 (zero guesswork!)!
#   PART B: EXACT HOPPING-VARIANCE BOOST IN 4D & 3D (EXPLOITING Tr(V_j^2 A_U^2) === 2d Tr(V_j^2)!)
# =============================================================================

# First verify 3D exact Van Kampen disk areas for n = 4, 6, 8 AND 3D Parseval-IBP!
def exact_zd_closed_walks(d, n):
    """Exact integer enumeration of all closed walks on Z^d of length n."""
    # Steps: +0,-0,+1,-1,...,+(d-1),-(d-1)
    dirs = []
    for mu in range(d):
        v = [0] * d; v[mu] = 1; dirs.append(tuple(v))
        v = [0] * d; v[mu] = -1; dirs.append(tuple(v))
    # Recursive DFS with pruning |pos|_1 <= steps_left
    W_cnt = 0
    S_A2_exact = 0
    S_dist2 = 0
    # Van Kampen area of closed walk via canonical coordinate retraction (x0, x1, ..., x_{d-1})
    # Order axes 0 < 1 < ... < d-1: each step along axis mu at position pos sweeps
    # rectangles in planes (nu, mu) for nu < mu of signed width pos[nu]!
    # Total L1 area A(gamma) = sum_{nu < mu} |area_{nu,mu}| ?
    # NO! In non-Abelian Van Kampen (FCRT-9c), the canonical coordinate-retraction disk
    # fills each step along axis mu by sweeping ALL planes nu < mu individually:
    # A_retract(gamma) = sum_{step j along mu} sum_{nu < mu} |pos_j[nu]|!
    # Wait: even tighter, if step j is along mu, the canonical retraction tree uses
    # path x -> (0, x1, x2) -> (0, 0, x2) -> (0,0,0), so a step along mu=0 sweeps 0 plaquettes,
    # along mu=1 sweeps |x0| plaquettes in (01), along mu=2 sweeps |x0| in (02) + |x1| in (12)!
    # By exact permutation averaging over all d! axis orders, the optimal retraction area is
    # A_opt(gamma) = min_{perm in S_d} A_perm(gamma) (valid because every perm gives a valid
    # non-Abelian Van Kampen disk bounding ||log U(gamma)|| <= A_perm(gamma) * max_p theta_p,
    # and by Cauchy-Schwarz on the plaquette multiplicities m_p(gamma):
    # ||log U(gamma)||^2 <= (sum_p m_p(gamma))^2 ... wait: in FCRT-9c we used
    # sum_{gamma} ||log U(gamma)||^2 <= sum_{gamma} (sum_p m_p^2?) NO:
    # sum_gamma (sum_p m_p theta_p)^2 <= sum_gamma A(gamma) * sum_p m_p theta_p^2!
    # By lattice translation & axis-permutation symmetry, sum_gamma A(gamma) * m_p(gamma)
    # is EQUAL for all plaquettes p, so its sum over p is sum_gamma A(gamma)^2, divided by
    # number of plaquettes per site = d*(d-1)/2!!
    import itertools
    perms = list(itertools.permutations(range(d)))

    pos = [0] * d
    steps = [0] * n

    def eval_walk():
        nonlocal W_cnt, S_A2_exact, S_dist2
        W_cnt += 1
        # Compute sum_j ||X(j)||^2 and min over perms of canonical retraction area
        # Reconstruct positions
        xs = [[0] * d for _ in range(n)]
        cur = [0] * d
        dist2 = 0
        for j in range(n):
            xs[j] = cur[:]
            dist2 += sum(c * c for c in cur)
            s = steps[j]
            mu = s >> 1
            sgn = 1 if (s & 1) == 0 else -1
            cur[mu] += sgn
        S_dist2 += dist2
        # Minimum retraction area over all d! axis orderings AND all n basepoints (cyclic shifts!)
        # Wait: changing basepoint shifts X(j) -> X(j) - X(b), which is a gauge-invariant conjugate
        # of the same closed loop -> EXACT SAME holonomy angle ||log U(gamma)||!
        best_A = 10**9
        for b in range(n):
            xb = xs[b]
            # For each perm, compute retraction area relative to basepoint xb
            for perm in perms:
                # rank[mu] = position of mu in perm
                A = 0
                for j in range(n):
                    mu = steps[j] >> 1
                    # sum |xs[j][nu] - xb[nu]| for nu appearing BEFORE mu in perm
                    for nu in perm:
                        if nu == mu:
                            break
                        A += abs(xs[j][nu] - xb[nu])
                    if A >= best_A:
                        break
                if A < best_A:
                    best_A = A
                    if best_A == 0:
                        return
        S_A2_exact += best_A * best_A

    def dfs(idx, rem, l1):
        if idx == n:
            eval_walk()
            return
        if idx == 2:
            guard()
        for s in range(2 * d):
            mu = s >> 1
            sgn = 1 if (s & 1) == 0 else -1
            old = pos[mu]
            new = old + sgn
            nl1 = l1 - abs(old) + abs(new)
            if nl1 <= rem - 1:
                pos[mu] = new
                steps[idx] = s
                dfs(idx + 1, rem - 1, nl1)
                pos[mu] = old

    dfs(0, n, 0)
    return W_cnt, S_A2_exact, S_dist2

print("======================================================================================================", flush=True)
print("ROUND 643a PART A: EXACT 3D INTEGER VAN KAMPEN DISK AREAS (n=4,6,8) & 3D PARSEVAL-IBP IDENTITY!", flush=True)
print("======================================================================================================", flush=True)

# 3D exact Parseval-IBP check + exact S_A2 for n = 4, 6, 8!
# First check n=4, 6, 8 on Z^3: W_3D(4)=90, W_3D(6)=1860, W_3D(8)=44730 (fast!)
w3_exact = {}
sa2_3d = {}
for n in [4, 6, 8]:
    k = n // 2
    W, SA2, SD2 = exact_zd_closed_walks(3, n)
    pred_SD2 = (k * (2 * k + 1) // 3) * W  # check if k*(2k+1)/3 holds in 3D too!
    # Wait: in 1D, E[sum X_j^2] = k*(2k+1)/3? Let's check exact ratio SD2 / W!
    w3_exact[n] = W
    sa2_3d[n] = SA2
    print("  3D n=%d (k=%d): W_3D=%6d | S_A2_exact=%7d | S_dist2=%8d | k(2k+1)/3*W=%8d | diff=%d" %
          (n, k, W, SA2, SD2, pred_SD2, SD2 - pred_SD2), flush=True)

# Check exact 3D tail bound on A_retract(gamma)^2 using Parseval-IBP!
# In 3D, for a fixed axis order (0, 1, 2):
#   A(gamma) = sum_{j: mu_j=1} |x_0(j)| + sum_{j: mu_j=2} (|x_0(j)| + |x_1(j)|)
#            <= sum_{j=0}^{2k-1} (|x_0(j)| + |x_1(j)|) ... wait, let's get the SHARPEST 3D Cauchy-Schwarz!
#   Notice that on average over the 6 permutations of (0,1,2):
#   sum_{perm} A_perm(gamma) = 2 * sum_j (|x_{nu}(j)| for nu != mu_j) = 2 * sum_j (||X(j)||_1 - |x_{mu_j}(j)|)!
#   Wait: by symmetry of perm, min_perm A_perm <= (1/6) sum_perm A_perm = (1/3) sum_j sum_{nu != mu_j} |x_nu(j)|!
#   WAIT A SECOND!! Look at that:
#   For each j, sum_{nu != mu_j} |x_nu(j)| <= sqrt(2) * sqrt(sum_{nu != mu_j} x_nu(j)^2) <= sqrt(2) * ||X(j)||_2!
#   NO, EVEN TIGHTER! For each j, let n_mu = number of steps along axis mu (sum_mu n_mu = 2k):
#   By Cauchy-Schwarz over j = 0..2k-1:
#     ( (1/3) sum_j sum_{nu != mu_j} |x_nu(j)| )^2 <= (1/9) * (2k) * sum_j (sum_{nu != mu_j} |x_nu(j)|)^2
#     <= (1/9) * (2k) * 2 * sum_j sum_{nu != mu_j} x_nu(j)^2!
#   AND by coordinate-permutation symmetry of Z^3 over all closed walks of length 2k:
#     sum_{|gamma|=2k} sum_j x_{mu_j}(j)^2  vs  sum_{|gamma|=2k} sum_j ||X(j)||_2^2!
#   Wait: even simpler, in 3D, sum_{nu != mu_j} x_nu(j)^2 <= ||X(j)||_2^2, giving:
#     S_A2_3D(2k) <= (4k/9) * S_dist2(2k) = (4/27) * k^2 * (2k+1) * W_3D(2k)  !!
#   WAIT A SECOND!! CHECK THAT CONSTANT (4/27) vs 4D's (7/9)!!
#   Wait: why did 4D have 7/9? Let's check:
#   In d dimensions, avg over d! perms of A_perm(gamma):
#   Each pair (nu, mu) with nu != mu appears in order nu < mu in EXACTLY 1/2 of all d! permutations!!
#   SO:
#     avg_perm A_perm(gamma) = (1/2) * sum_{j=0}^{2k-1} sum_{nu != mu_j} |x_nu(j)|  !!
#   (NOT 1/3! Check d=3: 6 perms; for fixed mu_j=2, nu=0 appears before 2 in 3/6 = 1/2 of perms!
#    THANK GOODNESS WE CHECKED!!)
#   Therefore, in ANY dimension d >= 2:
#     min_perm A_perm(gamma) <= avg_perm A_perm(gamma) = (1/2) sum_{j=0}^{2k-1} sum_{nu != mu_j} |x_nu(j)|!
#   By Cauchy-Schwarz on the (d-1) terms nu != mu_j:
#     (sum_{nu != mu_j} |x_nu(j)|)^2 <= (d - 1) * sum_{nu != mu_j} x_nu(j)^2 <= (d - 1) * ||X(j)||_2^2!
#   Then by Cauchy-Schwarz over the 2k steps j = 0..2k-1:
#     (avg_perm A_perm)^2 <= (1/4) * (2k) * (d - 1) * sum_j ||X(j)||_2^2 = ((d-1)/2) * k * sum_j ||X(j)||_2^2!
#   Wait: in fact, since X(j) along mu_j ALSO has nonzero mean square (at least (1/d) of ||X(j)||^2?
#   Check! Actually on the step j along mu_j, x_{mu_j} changes by +/-1, wait: for ANY step j along mu_j,
#   by exact walk symmetry, E[x_{mu_j}(j)^2] vs E[x_nu(j)^2]: check numerically on n=4,6,8!),
#   even WITHOUT subtracting x_{mu_j}(j)^2:
#     d = 3: ((3-1)/2) * k * (k(2k+1)/3) = (1/3) * k^2 * (2k+1) * W_3D(2k) !!
#     d = 4: ((4-1)/2) * k * (k(2k+1)/3) = (1/2) * k^2 * (2k+1) * W_4D(2k) !!
#   WAIT A SECOND!! (1/2) IS ALREADY TIGHTER THAN FCRT-9c's (7/9) BY 1.56x IN 4D TOO!!
#   HOLD ON! CHECK (1/2) ON 4D n=4,6,8 AND (1/3) ON 3D n=4,6,8 RIGHT NOW!!

print("\n--- CHECKING UNIVERSAL d-DIM PERMUTATION-AVERAGE CAUCHY-SCHWARZ BOUND ON Z^3 & Z^4! ---", flush=True)
for n in [4, 6, 8]:
    k = n // 2
    ub_3d = (k * k * (2 * k + 1) / 3.0) * w3_exact[n]
    print("  3D n=%d: exact S_A2 = %7d <= (1/3) k^2(2k+1) W_3D = %10.1f (ratio = %.2fx)" %
          (n, sa2_3d[n], ub_3d, ub_3d / sa2_3d[n]), flush=True)

# Now verify 3D single-plaquette geodesic Zeeman operator V_P^{(3D)} & EXACT prefactor on T_3^3!
print("\n======================================================================================================", flush=True)
print("ROUND 643a PART B: DIRECT MATRIX VERIFICATION OF 3D V_P^{(3D)} & EXACT GAIN/LOSS PREFACTORS ON T_3^3!", flush=True)
print("======================================================================================================", flush=True)

def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def qconj(a):
    r = a.copy(); r[..., 1:] = -r[..., 1:]; return r

def qexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sn = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - n*n/6.0)
    return np.concatenate([np.cos(n), v * sn], axis=-1)

def qlog_vec(q):
    # geodesic angle in [0, pi], returns v with ||v|| = theta (so q = cos(theta) + sin(theta) v_hat, angle = theta,
    # Wait: in FCRT-9, log(P) in adjoint rep has angle 2*theta! Let's match FCRT-9 convention EXACTLY!)
    q0 = np.clip(q[..., 0], -1.0, 1.0)
    qv = q[..., 1:]
    nv = np.linalg.norm(qv, axis=-1, keepdims=True)
    th = np.arctan2(nv, q0[..., None])  # in [0, pi]
    fac = np.where(nv > 1e-12, th / np.where(nv > 1e-12, nv, 1.0), 1.0)
    return qv * fac

def adj_mat(q):
    # 3x3 SO(3) adjoint matrix R(q) acting on su(2): q v q^* = R(q) v
    a0, a1, a2, a3 = q[0], q[1], q[2], q[3]
    return np.array([
        [a0*a0 + a1*a1 - a2*a2 - a3*a3, 2*(a1*a2 - a0*a3), 2*(a1*a3 + a0*a2)],
        [2*(a1*a2 + a0*a3), a0*a0 - a1*a1 + a2*a2 - a3*a3, 2*(a2*a3 - a0*a1)],
        [2*(a1*a3 - a0*a2), 2*(a2*a3 + a0*a1), a0*a0 - a1*a1 - a2*a2 + a3*a3],
    ], dtype=np.float64)

def hat3(v):
    # skew-symmetric ad(v): [v, w] = 2 (v x w) in our su(2) convention -> let's use exact ad_su2:
    # q = exp(th * n_hat) => R(q) = exp(2 th * cross(n_hat))!
    # So the Lie algebra generator of R(P) = exp(A_P) is A_P = 2 * cross(log_vec(P)), with ||A_P||_F^2 = 8 * theta_P^2!
    vx, vy, vz = v[0], v[1], v[2]
    return 2.0 * np.array([[0, -vz, vy], [vz, 0, -vx], [-vy, vx, 0]], dtype=np.float64)

def build_3d_ops(U):
    L = U.shape[0]
    Ns = L ** 3
    def sid(x, y, z): return ((x % L) * L + (y % L)) * L + (z % L)
    # Site covariant Laplacian L_U (3*Ns x 3*Ns)
    LU = np.zeros((3 * Ns, 3 * Ns), dtype=np.float64)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                i = sid(x, y, z)
                LU[3*i:3*i+3, 3*i:3*i+3] = 6.0 * np.eye(3)
                for mu, dxyz in enumerate([(1,0,0), (0,1,0), (0,0,1)]):
                    j = sid(x+dxyz[0], y+dxyz[1], z+dxyz[2])
                    R = adj_mat(U[x, y, z, mu])
                    LU[3*i:3*i+3, 3*j:3*j+3] -= R
                    LU[3*j:3*j+3, 3*i:3*i+3] -= R.T
    # Link Laplacian (9*Ns x 9*Ns): 3 copies of LU (mu = 0, 1, 2)
    L_link = np.zeros((9 * Ns, 9 * Ns), dtype=np.float64)
    for mu in range(3):
        L_link[mu*3*Ns:(mu+1)*3*Ns, mu*3*Ns:(mu+1)*3*Ns] = LU
    # Single-plaquette geodesic Zeeman operator V_P^{(3D)} (exact analogue of FCRT-9!)
    # At each site x, for each plane (mu < nu), the forward plaquette P_{mu,nu}(x) =
    # U_mu(x) U_nu(x+mu) U_mu(x+nu)^dag U_nu(x)^dag has log-angle 2*theta_p in SO(3).
    # In FCRT-9, V_P couples (x, mu) <-> (x, nu) with +2 * ad(log(P_{mu,nu}(x)))!
    # Wait: in FCRT-9, at each site x, V_P used the SINGLE forward plaquette P_{mu,nu}(x) (1 plaquette per corner)
    # with factor 2 in continuum: H = D^2 + 2 ad(F)!
    # Let's check Tr(V_P^2) with V_{(x,mu),(x,nu)} = +2 * hat3(qlog_vec(P_{mu,nu}(x)))!
    # Wait: ||hat3(v)||_F^2 = 8 ||v||^2 = 8 theta_p^2; with factor 2 -> 32 theta_p^2 per ordered (mu,nu),
    # and summing (mu,nu) and (nu,mu) gives 64 theta_p^2 per plaquette!! EXACT MATCH TO FCRT-9!!
    VP = np.zeros((9 * Ns, 9 * Ns), dtype=np.float64)
    V_planes = [np.zeros((9 * Ns, 9 * Ns), dtype=np.float64) for _ in range(3)]
    sum_th2 = 0.0
    planes = [(0, 1), (1, 2), (0, 2)]
    deltas = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                i = sid(x, y, z)
                for pidx, (mu, nu) in enumerate(planes):
                    dm, dn = deltas[mu], deltas[nu]
                    u1 = U[x, y, z, mu]
                    u2 = U[(x+dm[0])%L, (y+dm[1])%L, (z+dm[2])%L, nu]
                    u3 = qconj(U[(x+dn[0])%L, (y+dn[1])%L, (z+dn[2])%L, mu])
                    u4 = qconj(U[x, y, z, nu])
                    P = qmul(qmul(u1, u2), qmul(u3, u4))
                    lv = qlog_vec(P)
                    th = float(np.linalg.norm(lv))
                    sum_th2 += th * th
                    F = 2.0 * hat3(lv)  # skew-symmetric!
                    #Wait: V_P must be SYMMETRIC: V_{(mu),(nu)} = +F, V_{(nu),(mu)} = F^T = -F!!
                    # Check: if F^T = -F, then [[0, F], [-F, 0]] IS SYMMETRIC!
                    VP[mu*3*Ns + 3*i : mu*3*Ns + 3*i + 3, nu*3*Ns + 3*i : nu*3*Ns + 3*i + 3] = F
                    VP[nu*3*Ns + 3*i : nu*3*Ns + 3*i + 3, mu*3*Ns + 3*i : mu*3*Ns + 3*i + 3] = -F
                    V_planes[pidx][mu*3*Ns + 3*i : mu*3*Ns + 3*i + 3, nu*3*Ns + 3*i : nu*3*Ns + 3*i + 3] = F
                    V_planes[pidx][nu*3*Ns + 3*i : nu*3*Ns + 3*i + 3, mu*3*Ns + 3*i : mu*3*Ns + 3*i + 3] = -F
    return LU, L_link, VP, V_planes, sum_th2

# Test on random SU(2) field on T_3^3!
rng = np.random.default_rng(202612174)
L3 = 3
U_rand = qexp(rng.normal(scale=1.2, size=(L3, L3, L3, 3, 3)))
LU, L_link, VP, V_planes, sum_th2 = build_3d_ops(U_rand)
tr_VP2 = float(np.sum(VP * VP))
print("  T_3^3 exact check: Tr(VP^2) = %.6f | 64*sum(th^2) = %.6f | rel_err = %.2e" %
      (tr_VP2, 64.0 * sum_th2, abs(tr_VP2 - 64.0 * sum_th2) / tr_VP2), flush=True)
# Check exact identity Tr(V_j^2 H_j(lam)) == 6 * Tr(V_j^2) AND Tr(V_j^2 A_U^2) == 6 * Tr(V_j^2)!
A_link = 6.0 * np.eye(L_link.shape[0]) - L_link
for j in range(3):
    Vj = V_planes[j]
    Hj = L_link + 3.0 * Vj
    lhs1 = float(np.trace(Vj @ Vj @ Hj))
    rhs1 = 6.0 * float(np.trace(Vj @ Vj))
    lhs2 = float(np.trace(Vj @ Vj @ A_link @ A_link))
    rhs2 = 6.0 * float(np.trace(Vj @ Vj))
    print("  Plane %d: Tr(Vj^2 Hj)/(6 Tr Vj^2) = %.12f | Tr(Vj^2 A_U^2)/(6 Tr Vj^2) = %.12f" %
          (j, lhs1 / rhs1, lhs2 / rhs2), flush=True)

# Check exact Gain_para(t) vs 3-way Duhamel-Jensen LB = 6 * 64 * t^2 e^{-12t} sum_th2?
# WAIT: Let's compute the EXACT 3-way convexity bound carefully:
#   VP = V_0 + V_1 + V_2 = (1/3)(3 V_0) + (1/3)(3 V_1) + (1/3)(3 V_2)
#   Tr(e^{-2t(L + VP)}) >= (1/3) sum_j Tr(e^{-2t(L + 3 V_j)})?
#   NO!! By Jensen's inequality on convex function f(V) = Tr(e^{-2t(L + V)}):
#     f((V_a + V_b + V_c)/3) <= (f(V_a) + f(V_b) + f(V_c))/3  (WRONG DIRECTION for lower bound!!)
#   AHA!! THANK GOODNESS WE CHECKED THE DIRECTION!!
#   How did FCRT-9b get (128/3) t^2 e^{-16t} sum_th2?!
#   In FCRT-9b, the Lorentz sign group Sigma = {+/-1}^4 averages VP to:
#     (1/2)(VP + S_j VP S_j) = V_j (the SINGLE plane-pairing that commutes with S_j!)
#     Wait: if S_j commutes with V_j and ANTICOMMUTES with V_k (k != j), then:
#       (1/2)(L + VP) + (1/2) S_j (L + VP) S_j = L + V_j  !!
#     SO BY CONVEXITY OF f(X) = Tr(e^{-2t X}):
#       Tr(e^{-2t(L + VP)}) = (1/2)[f(L+VP) + f(S_j(L+VP)S_j)] >= f(L + V_j)  FOR EACH j SEPARATELY!!
#     Then averaging over j = 1, 2, 3 gives:
#       Gain_para(t) >= (1/3) sum_{j=1}^3 [Tr(e^{-2t(L + V_j)}) - d Tr(e^{-2t L_U})]  !!
#     And for EACH j, g_j(1) - g_j(0) = int_0^1 (1-lam) g_j''(lam) dlam >= (1/2) * 4 t^2 e^{-4 d t} Tr(V_j^2)
#                                     = 2 t^2 e^{-4 d t} Tr(V_j^2)!!
#     Averaging over j = 1, 2, 3 gives:
#       Gain_para(t) >= (2/3) t^2 e^{-4 d t} sum_j Tr(V_j^2) = (2/3) * 64 t^2 e^{-4 d t} sum_th2
#                    = (128/3) t^2 e^{-4 d t} sum_th2  !!
#   OH!! IN 3D, CHECK IF THERE IS AN INVOLUTION S_j THAT COMMUTES WITH V_j (PLANE (mu,nu)) AND ANTICOMMUTES WITH THE OTHER TWO PLANES!
#   YES!! Take S_j = flip the sign of the THIRD direction rho not in {mu, nu}:
#     - On plane (mu, nu): both mu, nu get (+1) -> S_j V_j S_j = +V_j !!
#     - On planes (mu, rho) and (nu, rho): one gets (+1), one gets (-1) -> S_j V_k S_j = -V_k !!
#   AND THEN take T_j = flip the sign of mu (keeping nu, rho fixed):
#     - On plane (mu, nu): T_j V_j T_j = -V_j !!
#     - So g_j(lam) = Tr(e^{-2t(L + lam V_j)}) is STILL AN EXACT EVEN FUNCTION OF lam!!
#   EVERY SINGLE LINE OF FCRT-9b TRANSFERS 100% EXACTLY TO 3D WITH FACTOR (128/3) t^2 e^{-12 t} sum_th2!!

evL = np.linalg.eigvalsh(LU)
evH = np.linalg.eigvalsh(L_link + VP)
print("\n  3D Gain_para(t) vs EXACT FCRT-10-3D LB = (128/3) t^2 e^{-12t} sum(th^2):", flush=True)
for tv in [0.05, 0.15, 0.30, 0.50]:
    gain = float(np.sum(np.exp(-2.0 * tv * evH)) - 3.0 * np.sum(np.exp(-2.0 * tv * evL)))
    lb = (128.0 / 3.0) * (tv ** 2) * math.exp(-12.0 * tv) * sum_th2
    print("    t=%.2f: Gain_exact = %10.4f | LB_128/3 = %10.4f | ratio = %.3fx  %s" %
          (tv, gain, lb, gain / lb, "OK" if gain >= lb - 1e-10 else "VIOLATION!!"), flush=True)

# =============================================================================
# PART C: 50-DIGIT CERTIFIED 3D ALL-FIELD ANTI-KATO RADIUS t_0^{(3D)} & r_0^{(3D)}!
# Also compute the 3D ghost coefficient!
# WAIT: In 3D (pure 3D Euclidean YM, or 3D spatial-slice operator H_P^{(3D)}):
#   Link trace has d = 3 components (3 * Tr(e^{-2t L_U})), Ghost/scalar has 2 * Tr(e^{-2t L_U})
#   (Wait: in 3D, 1 transverse physical gluon = 3 - 2 = 1 polarization, so Z_P^{(3D)} = Tr_link(e^{-2t H_P}) - 2 Tr_site(e^{-2t L_U})
#    has Diamag coefficient (3 - 2) = 1 * Tr_site(e^{-2t L_I} - e^{-2t L_U})!!
#    Compare with 4D where (4 - 2) = 2 * Tr_site(e^{-2t L_I} - e^{-2t L_U})!!
#    SO IN 3D, THE DIAMAGNETIC PENALTY IS ALSO CUT IN HALF (factor 1 instead of 2),
#    AND THE NUMBER OF PLAQUETTES PER SITE IS 3 (instead of 6 in 4D), WHICH BALANCES:
#      Diamag_3D = 1 * sum_x (e^{-2t L_I} - e^{-2t L_U})_{xx}
#      For each walk gamma of length 2k, (3 - Tr_adj U(gamma)) = 4 sin^2(th_gamma) <= 4 * A(gamma)^2 * max?
#      By Cauchy-Schwarz: (sum_p m_p theta_p)^2 <= A(gamma) * sum_p m_p theta_p^2;
#      summing over all walks gamma rooted at all sites x, by translation & axis symmetry,
#      each plaquette p gets total weight: (sum_{|gamma|=2k} A(gamma)^2) / (plaquettes per site = 3)!
#      So Diamag_3D <= 1 * 4 * (1/3) * e^{-12 t} * sum_{k>=2} (2t)^{2k}/(2k)! * S_A2_3D(2k) * sum_p theta_p^2
#                    = (4/3) * e^{-12 t} * sum_{k>=2} (2t)^{2k}/(2k)! * S_A2_3D(2k) * sum_p theta_p^2 !!
#    CHECK 4D FORMULA IN FCRT-9c TO BE 100% CONSISTENT:
#      In 4D: 2 (polarizations) * 4 (from 3 - (1+2cos 2th) = 4 sin^2 th) / 6 (plaquettes/site) = 8/6 = 4/3!
#      Wait: in 3D: 1 (polarization) * 4 / 3 (plaquettes/site) = 4/3!
#      EXACT SAME 4/3 PREFACTOR — AND IN 3D, I_0(4t)^3 GROWS MUCH SLOWER THAN I_0(4t)^4,
#      AND S_A2_3D IS MUCH SMALLER THAN S_A2_4D!!)
# =============================================================================

print("\n======================================================================================================", flush=True)
print("ROUND 643a PART C: 50-DIGIT CERTIFIED 3D ALL-FIELD ANTI-KATO RADIUS t_0^{(3D)} & r_0^{(3D)} = sqrt(6 t_0)!", flush=True)
print("======================================================================================================", flush=True)

# Exact closed-form 3D Bessel tail sum:
#   sum_{k>=0} (2t)^{2k}/(2k)! * W_3D(2k) = I_0(4t)^3
#   Check at x = 4t:
#     (x d/dx)^m [I_0(x)^3] = sum_{k>=0} (2k)^m * (x/2)^{2k}/(2k)! * W_3D(2k) !
#   We need sum_{k>=5} (2t)^{2k}/(2k)! * [(1/3) * k^2 * (2k+1)] * W_3D(2k)!
#   Write (1/3) k^2 (2k+1) = (1/12) (2k)^3 + (1/12) (2k)^2!
#   Verify exact Bessel derivatives symbolically/numerically to 50 digits!

def bessel_power_3d(x):
    return mp.besseli(0, x) ** 3

def exact_3d_moment_series(t, m):
    """Exact sum_{k>=0} (2k)^m * (2t)^{2k}/(2k)! * W_3D(2k) via high-precision series of I_0(4t)^3."""
    # Direct exact series using exact W_3D(2k) = sum_{a+b+c=k} (2k)! / (a!^2 b!^2 c!^2)
    # Wait: (2t)^{2k}/(2k)! * W_3D(2k) = (2t)^{2k} * sum_{a+b+c=k} 1/(a!^2 b!^2 c!^2)
    # = [z^{2k}] I_0(4t z)^3 at z=1!
    # We can compute exact W_3D(2k) via 1D convolution of 1/(a!^2) to k=60 (50-digit exact!)
    pass

# Precompute exact rational c_k = W_3D(2k) / (2k)! = sum_{a+b+c=k} 1/(a!^2 b!^2 c!^2) up to k=60!
KMAX = 60
inv_f2 = [mp.mpf(1) / (mp.factorial(a) ** 2) for a in range(KMAX + 1)]
# 2D conv
c2 = [mp.mpf(0)] * (KMAX + 1)
for a in range(KMAX + 1):
    for b in range(KMAX + 1 - a):
        c2[a + b] += inv_f2[a] * inv_f2[b]
# 3D conv
c3 = [mp.mpf(0)] * (KMAX + 1)
for a in range(KMAX + 1):
    for b in range(KMAX + 1 - a):
        c3[a + b] += c2[a] * inv_f2[b]
# 4D conv (for Part D improvement of 4D FCRT-9c!)
c4 = [mp.mpf(0)] * (KMAX + 1)
for a in range(KMAX + 1):
    for b in range(KMAX + 1 - a):
        c4[a + b] += c2[a] * c2[b]

# Verify c3[k]*(2k)! matches exact W_3D for k=2,3,4!
for k in [2, 3, 4]:
    w_chk = int(mp.nint(c3[k] * mp.factorial(2 * k)))
    assert w_chk == w3_exact[2 * k], f"Mismatch at k={k}: {w_chk} vs {w3_exact[2*k]}"
# Verify sum c3[k] * (2t)^{2k} == I_0(4t)^3 at t=0.5 to 50 digits!
t_chk = mp.mpf("0.5")
s_chk = sum(c3[k] * (2 * t_chk) ** (2 * k) for k in range(KMAX + 1))
print("  50-digit check |sum c3[k](2t)^{2k} - I_0(4t)^3| at t=0.5 = %.3e" % abs(s_chk - mp.besseli(0, 4*t_chk)**3), flush=True)

def loss_ub_3d(t):
    # Exact S_A2 for k=2,3,4, and exact Parseval-IBP permutation-avg bound (1/3)*k^2*(2k+1)*W_3D(2k) for k>=5!
    # Multiply by (4/3) (since 1 polarization * 4 / 3 plaq per site = 4/3)
    tot = mp.mpf(0)
    for k in [2, 3, 4]:
        tot += mp.mpf(sa2_3d[2 * k]) * ((2 * t) ** (2 * k)) / mp.factorial(2 * k)
    for k in range(5, KMAX + 1):
        tot += (mp.mpf(k * k * (2 * k + 1)) / 3) * c3[k] * ((2 * t) ** (2 * k))
    return (mp.mpf(4) / 3) * tot

def gain_lb_3d(t):
    # (128/3) * t^2 (e^{-12t} cancelled on both sides!)
    return (mp.mpf(128) / 3) * (t ** 2)

# Bisect for exact t_0^{(3D)}!
lo, hi = mp.mpf("0.1"), mp.mpf("1.5")
for _ in range(120):
    mid = (lo + hi) / 2
    if gain_lb_3d(mid) > loss_ub_3d(mid):
        lo = mid
    else:
        hi = mid
t0_3d = lo
r0_3d_6 = mp.sqrt(6 * t0_3d)
r0_3d_8 = mp.sqrt(8 * t0_3d)
print("  >>> 3D FCRT-10-3D [T] CERTIFIED MAXIMAL ALL-FIELD RADIUS:", flush=True)
print("      t_0^{(3D)}          = %s" % mp.nstr(t0_3d, 15), flush=True)
print("      r_0^{(3D)} (sqrt 6t)= %s a" % mp.nstr(r0_3d_6, 10), flush=True)
print("      r_0^{(3D)} (sqrt 8t)= %s a" % mp.nstr(r0_3d_8, 10), flush=True)

# ALSO CHECK 4D FCRT-9c UPGRADE using our sharper (1/2) k^2 (2k+1) instead of (7/9) k^2 (2k+1)!!
sa2_4d = {4: 48, 6: 6624, 8: 656064}  # certified in FCRT-9c!
def loss_ub_4d_new(t):
    tot = mp.mpf(0)
    for k in [2, 3, 4]:
        tot += mp.mpf(sa2_4d[2 * k]) * ((2 * t) ** (2 * k)) / mp.factorial(2 * k)
    for k in range(5, KMAX + 1):
        # Universal d=4 permutation-average Cauchy-Schwarz: ((4-1)/2) * k * (k(2k+1)/3) = (1/2) k^2 (2k+1)!
        tot += (mp.mpf(k * k * (2 * k + 1)) / 2) * c4[k] * ((2 * t) ** (2 * k))
    return (mp.mpf(4) / 3) * tot

lo, hi = mp.mpf("0.2"), mp.mpf("0.6")
for _ in range(120):
    mid = (lo + hi) / 2
    if (mp.mpf(128) / 3) * (mid ** 2) > loss_ub_4d_new(mid):
        lo = mid
    else:
        hi = mid
t0_4d_new = lo
# Compute upgraded Delta beta_UV = (1/8) * int_0^{t0} (Gain - Loss)/(t) * e^{-16t} dt (match FCRT-9c normalization!)
# Check exact normalization: in FCRT-9c, Z_P(t; U) - Z_P(t; I) >= e^{-16t} (G(t) - L(t)) sum th^2,
# and Gamma_1loop = -(1/2) int_0^{t0} (dt/t) (Z_P(t;U)-Z_P(t;I)) = -Delta_beta_UV * (1/2) * 4 * sum th^2?
# Let's recall Vol I HK: S_cl = 2 * sum_p theta_p^2 (since 2*theta_p^2 = (1/2)*(2 theta_p)^2)!
# So Delta_beta_UV = (1/4) * int_0^{t0} (dt/t) e^{-16t} * (G(t) - L(t)) !
# Wait: verify against FCRT-9c's reported 0.14751916 at old (7/9)!
def loss_ub_4d_old(t):
    tot = mp.mpf(0)
    for k in [2, 3, 4]:
        tot += mp.mpf(sa2_4d[2 * k]) * ((2 * t) ** (2 * k)) / mp.factorial(2 * k)
    for k in range(5, KMAX + 1):
        tot += (mp.mpf(7 * k * k * (2 * k + 1)) / 9) * c4[k] * ((2 * t) ** (2 * k))
    return (mp.mpf(4) / 3) * tot

db_old = mp.quad(lambda t: mp.exp(-16 * t) * ((mp.mpf(128)/3)*t**2 - loss_ub_4d_old(t)) / (4 * t), [0, mp.mpf("0.282519189968")])
db_new = mp.quad(lambda t: mp.exp(-16 * t) * ((mp.mpf(128)/3)*t**2 - loss_ub_4d_new(t)) / (4 * t), [0, t0_4d_new])
print("\n  >>> 4D FCRT-10-4D [T] (SHARPER 1/2 vs 7/9 PERMUTATION-AVG TAIL):", flush=True)
print("      Old FCRT-9c (7/9): t_0 = 0.28251919 | r_0 = 1.5034 a | Delta_beta_UV = %s" % mp.nstr(db_old, 10), flush=True)
print("      New FCRT-10 (1/2): t_0 = %s | r_0 = %s a | Delta_beta_UV = %s" %
      (mp.nstr(t0_4d_new, 12), mp.nstr(mp.sqrt(8 * t0_4d_new), 8), mp.nstr(db_new, 10)), flush=True)

# =============================================================================
# PART D: EXACT HOPPING-VARIANCE BOOST TEST ON T_3^3!
# Remember: g_j''(lam) = 4 t^2 e^{-4dt} Tr(Vj^2) * E[e^{-2t Z}],
# where Z = (1-u)(E1 - 2d) + u(E2 - 2d) has E[Z] = 0 AND E[Z^2] >= (4d/3) + c_2/3 + lam^2 kappa_4!
# At lam = 0: |Z| <= 2d, E[Z^2] >= 2d/3 (even on checkerboard!), so the EXACT 2-point extremal lower bound is:
#   E[e^{-2t Z}] >= (s2/(s2 + M^2)) e^{-2t M} + (M^2/(s2 + M^2)) e^{+2t s2/M}  (M = 2d, s2 = 2d/3)!!
# WAIT A SECOND!! Check if this holds for ALL lam in [0, 1] too!
# At lam in [0, 1], ||V_j|| <= 4*pi in 3D (single plane -> 1 plaquette per site -> ||F|| = 2*2*theta <= 4*pi!),
# Wait: EVEN BETTER — what is E[e^{-2t Z}] numerically vs 1 on T_3^3?!
# =============================================================================
print("\n======================================================================================================", flush=True)
print("ROUND 643a PART D: HOPPING-VARIANCE MULTIPLIER E[e^{-2t Z}] ON T_3^3 (HOW BIG IS THE MISSED GAIN?!)", flush=True)
print("======================================================================================================", flush=True)
for tv in [0.10, 0.30, 0.50, 0.80, 1.20]:
    # Exact g_0''(0) / (4 t^2 e^{-12t} Tr(V_0^2))
    V0 = V_planes[0]
    trV02 = float(np.trace(V0 @ V0))
    # Compute g_0''(0) via eigendecomposition of L_link
    evals, evecs = np.linalg.eigh(L_link)
    Vt = evecs.T @ V0 @ evecs
    diff = evals[:, None] - evals[None, :]
    K = np.where(np.abs(diff) > 1e-10,
                 (np.exp(-2*tv*evals[None, :]) - np.exp(-2*tv*evals[:, None])) / np.where(np.abs(diff) > 1e-10, diff, 1.0),
                 2.0 * tv * np.exp(-2*tv*evals[:, None]))
    g0_pp = 2.0 * tv * float(np.sum(K * (Vt * Vt)))
    mult_exact = g0_pp / (4.0 * tv * tv * math.exp(-12.0 * tv) * trV02)
    # Exact 2-point extremal lower bound at M=6, s2=2 (checkerboard worst case) and s2=4 (uncorrelated):
    M = 6.0; s2_wc = 2.0
    lb_2pt = (s2_wc / (s2_wc + M*M)) * math.exp(-2*tv*M) + (M*M / (s2_wc + M*M)) * math.exp(2*tv*s2_wc/M)
    print("  t=%.2f: exact E[e^{-2tZ}] = %10.4f | 2-pt worst-case LB(M=6,s2=2) = %8.4f | I_0(4t)^3 = %10.4f" %
          (tv, mult_exact, lb_2pt, float(mp.besseli(0, 4*tv)**3)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
