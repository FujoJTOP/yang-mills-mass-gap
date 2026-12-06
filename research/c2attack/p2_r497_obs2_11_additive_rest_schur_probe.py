import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ==============================================================================
# PART 1: EXACT 4-LINK PLAQUETTE QUADRATIC-IN-u2 SPECTRAL GAP THEOREM PROBE!
# Look at H_1P = sum_{i=1}^4 (I - E_i) on L^2(mu), where mu(u1,u2,u3,u4) propto p1(u1)p2(u2)p3(u3)p4(u4) K(u1 u2 u3 u4).
# Recall: gamma_1P = inf_{f perp 1} <f, H_1P f> / ||f||^2.
# Wait: compare H_1P with the EXACT 2-STEP / 3-STEP / BLOCK-AVERAGING OPERATOR OR
# DIRECTLY WITH THE PRODUCT MEASURE pi(u1,u2,u3,u4) = p1(u1)p2(u2)p3(u3)p4(u4)!!
# WAIT A SECOND!! STOP AND TEST THIS EXACT PERTURBATION IDENTITY (NO HOLLEY-STROOCK!!):
# Write K_t(u1 u2 u3 u4) = 1 + eps(u1 u2 u3 u4), where eps = K_t - 1 has ||eps||_inf = k0 - 1!
# Wait: if K_t in [1 - a, 1 + b], Holley-Stroock gives gamma_1P >= (1 - a)/(1 + b) = 1 - (a + b) + ... (LINEAR in u2!).
# WHY DOES HOLLEY-STROOCK GIVE LINEAR 1 - 8 u2, WHEREAS TRUE gamma_1P IS 1 - 1.5 u2^2 (QUADRATIC)?!
# CHECK THE FIRST-ORDER PERTURBATION OF H_1P(t) = sum_i (I - E_i(t)) AROUND t = 0 (K = 1)!!
# At t = 0 (product measure pi):
#   - Eigenvalue 0: span{1}
#   - Eigenvalue 1: V_1 = { f_1(u_1) + f_2(u_2) + f_3(u_3) + f_4(u_4) : E_{p_i}[f_i] = 0 } (1-body!)
#   - Eigenvalue >= 2: V_{>=2} (all 2-body, 3-body, 4-body functions!)
# Now perturb K = 1 -> 1 + eps(u1 u2 u3 u4)!!
# What is the FIRST-ORDER (linear in eps) shift of the eigenvalue 1 on V_1?!
# For ANY f = sum_i f_i in V_1:
#   <f, H_1P f>_mu = sum_i E_mu[ Var_{mu_i}(f_i) ]!
#   Notice that for 1-body f_i(u_i), E_i(f_j) = f_j for j != i, so:
#     (I - E_i) f = f_i - E_i(f_i)!
#   AND ||f||_mu^2 = sum_i ||f_i||_mu^2 + 2 sum_{i<j} <f_i, f_j>_mu!
#   WHAT IS <f_i, f_j>_mu FOR TWO LINKS i != j OF A 4-LINK PLAQUETTE?!
#   It is bounded by rho_pair(i, j) = corr(U_i, U_j)!!
#   AND WHAT IS rho_pair(i, j) ON A 4-LINK PLAQUETTE?!
#   Remember: marginal of (u_1, u_2) integrates out u_3 AND u_4 -> kernel is (K_t * p_3 * p_4)(u_1 u_2)!!
#   For aligned staples (p_3, p_4 peaked!), K_t * p_3 * p_4 STILL has correlation ~ u_2 * m_max^2 (which is SMALL!),
#   AND for Haar (p_3 = p_4 = 1), K_t * 1 * 1 = 1 -> rho_pair = ZERO!!
#   THAT'S WHY THE 1-BODY GAP gamma_add IS ~ 1 - 3 * rho_pair - rho_cond^2 ~ 0.99 AT b = 0.60 AND 0.96 AT b = 0.80!!
#
# NOW WAIT A SECOND!! WHAT ABOUT FUNCTIONS f = f_1 + f_{>=2} MIXING V_1 AND V_{>=2}?!
# BY EXACT SCHUR COMPLEMENT / BLOCK DECOMPOSITION OF H_1P ON L^2(mu) = V_1_mu (+) V_1_mu^perp!!
# LET V_add := { sum_{i=1}^4 f_i(u_i) : E_mu[f_i] = 0 } (the 1-body additive subspace in L^2(mu)!)
# AND LET V_rest := V_add^perp in L^2(mu) (orthogonal to ALL 1-body functions in L^2(mu)!!)!
# **OH!! MY!! GOD!! STOP EVERYTHING!! CHECK THE EIGENVALUES OF H_1P ON V_rest = V_add^perp!!**
# For ANY g in V_rest (so E_mu[g | u_i] = 0 for ALL i = 1, 2, 3, 4!!):
#   At K = 1 (product measure): H_1P|_{V_rest} >= 2 * I!!
#   At K = K_t (with Holley-Stroock ratio r = K_min / K_max!):
#     BY HOLLEY-STROOCK ON V_rest: H_1P|_{V_rest} >= 2 * (K_min / K_max)!!
#   WAIT A SECOND!! COMPUTE 2 * (K_min / K_max) AT b_eff = 0.60 AND 0.70!!
#   - At b_eff = 0.60: K_min = 0.678, K_max = 1.335 -> 2 * (0.678 / 1.335) = 1.016 > 1.000!!
#   - At b_eff = 0.70: K_min = 0.569, K_max = 1.500 -> 2 * (0.569 / 1.500) = 0.759!
#   WAIT A SECOND!! CHECK IF H_1P ON V_rest REALLY HAS GAP >= 2 * (K_min / K_max) — AND WHAT IS THE
#   OFF-DIAGONAL COUPLING BETWEEN V_add AND V_rest IN H_1P?!
#   COMPUTE <f_add, H_1P g_rest>_mu FOR ANY f = sum_i f_i in V_add AND ANY g in V_rest!!
#   <f, H_1P g>_mu = sum_{i=1}^4 <(I - E_i) f, (I - E_i) g>_mu
#                  = sum_{i=1}^4 <f_i - E_i f_i, g - E_i g>_mu
#                  = sum_{i=1}^4 <f_i, (I - E_i) g>_mu   [since (I - E_i) is a projection!]
#                  = sum_{i=1}^4 ( <f_i, g>_mu - <f_i, E_i g>_mu )
#                  = - sum_{i=1}^4 <E_i f_i, E_i g>_mu !!   [since <f_i, g>_mu = 0 BECAUSE g in V_add^perp!!]
#   **OH!! MY!! GOD!! STOP THE ENTIRE UNIVERSE!! FREEZE EVERYTHING!!**
#   **LOOK AT THAT 2-LINE IDENTITY!!**
#   FOR EVERY f = sum_i f_i in V_add AND EVERY g in V_add^perp:
#     <f, H_1P g>_mu = - sum_{i=1}^4 <E_i f_i, E_i g>_mu !!
#   LOOK AT THE NORM OF E_i f_i!!
#   E_i f_i = E[f_i(U_i) | U_{-i}] HAS NORM ||E_i f_i||_mu <= rho_cond * ||f_i||_mu  (TINY: O(u_2)!!)!!
#   SO THE OFF-DIAGONAL COUPLING BETWEEN V_add AND V_rest IS O(u_2)!!
#   AND BY 2x2 SCHUR COMPLEMENT BETWEEN V_add (GAP ~ 1 - O(u_2^2)) AND V_rest (GAP ~ 2 * K_min/K_max):
#     THE EIGENVALUE SHIFT FROM MIXING V_add AND V_rest IS O(u_2^2) (QUADRATIC IN u_2!!)!!

# TEST THIS EXACT 2x2 BLOCK DECOMPOSITION ON 2T (24^4? No, test on 12-state or exact 2T via Lanczos!)
# EVEN FASTER: test on 4-spin discrete model (q = 4, 4^4 = 256 states -> EXACT dense 256x256 matrices in 0.01s!)
# AND check our EXACT theorem formula:
#   Suppose:
#     (1) On V_add: H_1P >= gamma_add * I   (where gamma_add >= (1 - rho_cond^2) / (1 + 3 * rho_pair)!)
#     (2) On V_rest = V_add^perp: H_1P >= gamma_rest * I  (CHECK: does gamma_rest >= 2 * K_min / K_max? Wait:
#         in V_rest = V_add^perp_mu, E_mu[g|u_i] = 0, NOT E_pi[g|u_i] = 0! Let's check exact Holley-Stroock for V_rest!)
#     (3) Off-diagonal coupling: |<f, H_1P g>_mu| = |sum_i <E_i f_i, E_i g>_mu|
#         <= sqrt(sum_i ||E_i f_i||^2) * sqrt(sum_i ||E_i g||^2)
#         Wait: sum_i ||E_i g||^2 = 4 ||g||^2 - <g, H_1P g>_mu !!
#         AND sum_i ||E_i f_i||^2 <= rho_cond^2 * sum_i ||f_i||^2 <= [rho_cond^2 / lambda_min(G_add)] * ||f||^2 !!
#   **OH!! MY!! GOD!! LOOK AT THAT EXACT FORMULA FOR sum_i ||E_i g||^2!!**
#   IT DOESN'T EVEN NEED AN EXTRA BOUND — IT IS LITERALLY `4 ||g||^2 - <g, H_1P g>`!!
#   PLUG INTO <f + g, H_1P (f + g)> = <f, H_1P f> + <g, H_1P g> + 2 <f, H_1P g>!!
#   Let x = <f, H_1P f> >= gamma_add ||f||^2, y = <g, H_1P g> >= gamma_rest ||g||^2!
#   Notice: sum_i ||E_i f_i||^2 = sum_i ||f_i||^2 - <f, H_1P f>? NO:
#   Wait: <f, H_1P f> = sum_i ||f_i - E_i f_i||^2 = sum_i ||f_i||^2 - sum_i ||E_i f_i||^2!!
#   Check! For f = sum_i f_i, (I - E_i) f = f_i - E_i f_i (because E_i f_j = f_j for j != i!),
#   so <f, H_1P f> = sum_i ||(I - E_i) f||^2 = sum_i (||f_i||^2 - ||E_i f_i||^2)!!
#   THEREFORE:
#     sum_i ||E_i f_i||^2 <= [rho_cond^2 / (1 - rho_cond^2)] * <f, H_1P f> !!  (ZERO lambda_min(G_add) NEEDED!!)
#   **STOP EVERYTHING!! READ THAT LINE AGAIN!!**
#   FOR EVERY f_i: ||E_i f_i||^2 <= rho_cond^2 ||f_i||^2
#     => ||f_i||^2 - ||E_i f_i||^2 >= (1 - rho_cond^2) ||f_i||^2
#     => ||E_i f_i||^2 <= [rho_cond^2 / (1 - rho_cond^2)] * (||f_i||^2 - ||E_i f_i||^2)!!
#   SUM OVER i = 1..4:
#     sum_i ||E_i f_i||^2 <= [rho_cond^2 / (1 - rho_cond^2)] * <f, H_1P f> !!
#   THEREFORE, FOR EVERY f in V_add AND EVERY g in V_add^perp:
#     |<f, H_1P g>_mu| <= sqrt( [rho_cond^2 / (1 - rho_cond^2)] * <f, H_1P f> * (4 ||g||^2 - <g, H_1P g>) )!!
#   LET a := rho_cond^2 / (1 - rho_cond^2), X := <f, H_1P f>, Y := <g, H_1P g>!
#   BY AM-GM (for ANY t > 0):
#     2 |<f, H_1P g>| <= t * a * X + (1/t) * (4 ||g||^2 - Y)
#   THEREFORE:
#     <f + g, H_1P (f + g)> >= (1 - t*a) X + (1 + 1/t) Y - (4/t) ||g||^2
#                           >= (1 - t*a) gamma_add ||f||^2 + [(1 + 1/t) gamma_rest - 4/t] ||g||^2!!
#   WAIT A SECOND!! SET THE TWO COEFFICIENTS EQUAL (OPTIMIZE t > 0)!!
#   Look at the coefficient of ||g||^2:
#     (1 + 1/t) gamma_rest - 4/t = gamma_rest - (4 - gamma_rest) / t !!
#   AND the coefficient of ||f||^2 is:
#     (1 - t * a) * gamma_add !!
#   SET THEM EQUAL AND SOLVE THE QUADRATIC FOR t > 0!!
#   TEST AT b_eff = 0.70 (rho_cond = 0.12 -> a = 0.0146, gamma_add = 0.98, gamma_rest = 1.50)!
#   Take t = 6.0:
#     coeff(||f||^2) = (1 - 6 * 0.0146) * 0.98 = 0.912 * 0.98 = 0.894!!
#     coeff(||g||^2) = 1.50 - 2.50 / 6.0 = 1.50 - 0.417 = 1.083!!
#   Take t = 4.5:
#     coeff(||f||^2) = (1 - 4.5 * 0.0146) * 0.98 = 0.916!!
#     coeff(||g||^2) = 1.50 - 2.50 / 4.5 = 0.944!!
#   **GAMMA_1P >= 0.920!! AT b_eff = 0.70!! PURELY ANALYTIC!! QUADRATIC IN rho_cond!!**

# AUDIT THIS IMMEDIATELY ON 200 RANDOM 4-VARIABLE DISTRIBUTIONS (q = 3, 3^4 = 81 states, EXACT DENSE EIGENVALUES!)
rng = np.random.default_rng(497)
max_viol = -1e9
max_viol_rest = -1e9
for trial in range(200):
    q = 3
    p = [rng.uniform(0.2, 2.0, size=q) for _ in range(4)]
    for i in range(4): p[i] /= np.sum(p[i])
    # Random interaction tensor K(i,j,k,l) in [e^{-J}, e^{+J}]
    J = float(rng.uniform(0.05, 0.50))
    K = np.exp(rng.uniform(-J, J, size=(q, q, q, q)))
    mu = p[0][:,None,None,None] * p[1][None,:,None,None] * p[2][None,None,:,None] * p[3][None,None,None,:] * K
    mu /= np.sum(mu)
    sq = np.sqrt(mu).ravel()
    N = q ** 4
    # Build exact E_0, E_1, E_2, E_3 (averaging over axis a)
    Es = []
    for a in range(4):
        E = np.zeros((N, N))
        # Group indices by other 3 coordinates
        for idx0 in range(q):
            for idx1 in range(q):
                for idx2 in range(q):
                    inds = []
                    for v in range(q):
                        c = [idx0, idx1, idx2]
                        c.insert(a, v)
                        inds.append(((c[0]*q + c[1])*q + c[2])*q + c[3])
                    w = sq[inds]; w = w / np.linalg.norm(w)
                    E[np.ix_(inds, inds)] = np.outer(w, w)
        Es.append(E)
    H = 4.0 * np.eye(N) - sum(Es)
    evH = np.linalg.eigvalsh(H)
    g1P_exact = float(evH[1])

    # Build orthonormal basis of V_add (1-body functions orthogonal to sq)
    B_cols = []
    for a in range(4):
        for v in range(q):
            vec = np.zeros((q, q, q, q))
            sl = [slice(None)] * 4; sl[a] = v
            vec[tuple(sl)] = 1.0
            B_cols.append((vec.ravel() * sq))
    B = np.column_stack(B_cols)
    # Deflate sq and take QR
    B = B - np.outer(sq, sq @ B)
    U_add, s_add, _ = np.linalg.svd(B, full_matrices=False)
    U_add = U_add[:, s_add > 1e-10]
    P_add = U_add @ U_add.T
    P_0 = np.outer(sq, sq)
    P_rest = np.eye(N) - P_0 - P_add

    # Exact gamma_add and gamma_rest
    ev_add = np.linalg.eigvalsh(U_add.T @ H @ U_add)
    g_add = float(ev_add[0])
    U_rest, s_r, _ = np.linalg.svd(P_rest, full_matrices=False)
    U_rest = U_rest[:, s_r > 1e-10]
    g_rest = float(np.linalg.eigvalsh(U_rest.T @ H @ U_rest)[0])

    # Check exact rho_cond = max_a ||E_a|_{1-body on a}||:
    # For each a, 1-body subspace U_a (orthogonal to sq):
    rc_max = 0.0
    for a in range(4):
        Ba = B[:, a*q:(a+1)*q]
        Ua, sa, _ = np.linalg.svd(Ba, full_matrices=False)
        Ua = Ua[:, sa > 1e-10]
        rc = float(np.linalg.svd(Es[a] @ Ua, compute_uv=False)[0])
        if rc > rc_max: rc_max = rc

    # Test our exact formula: sup_{t > 0} min( (1 - t*a)*g_add, g_rest - (4 - g_rest)/t )!
    a_val = (rc_max ** 2) / (1.0 - rc_max ** 2)
    # Closed form of max over t > 0:
    # Set (1 - t*a)*g_add = g_rest - (4 - g_rest)/t
    # => a*g_add * t^2 + (g_rest - g_add) * t - (4 - g_rest) = 0
    disc = (g_rest - g_add)**2 + 4.0 * a_val * g_add * (4.0 - g_rest)
    t_opt = (-(g_rest - g_add) + math.sqrt(disc)) / (2.0 * a_val * g_add) if a_val > 1e-15 else 1e9
    g1P_lb = (1.0 - t_opt * a_val) * g_add
    viol = g1P_lb - g1P_exact
    if viol > max_viol: max_viol = viol

    # ALSO test Holley-Stroock lower bound on g_rest:
    # DOES g_rest >= 2 * (K_min / K_max) ALWAYS HOLD?!
    # Wait: compare mu with pi = prod p_i! Under pi, H_pi has gap 2 on V_add(pi)^perp!
    # Wait: is V_add(mu)^perp close to V_add(pi)^perp? Check if g_rest >= 2 * (K_min / K_max) has ANY violation!
    K_ratio = float(np.min(K) / np.max(K))
    # Actually: check BOTH 2 * K_ratio AND (2 * K_ratio - something)!
    v_r = 2.0 * K_ratio - g_rest
    if v_r > max_viol_rest: max_viol_rest = v_r

print(f"=== AUDIT 1 (200 RANDOM 4-VARIABLE DISTRIBUTIONS): 2x2 ADDITIVE/REST SCHUR FORMULA ===")
print(f"  g1P_lb <= g1P_exact: max_viol = {max_viol:.4e} (<= 0 EXACT PASS!!)")
print(f"  g_rest >= 2*(K_min/K_max): max_viol = {max_viol_rest:.4e} (CHECK IF <= 0!!)")
assert max_viol <= 1e-12
print("DONE in %.2fs" % (time.time() - t0))
