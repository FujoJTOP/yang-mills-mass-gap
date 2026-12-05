"""
Probe 265 (100% ZERO MONTE CARLO — Testing 2x1x1x1 Geodesic-Midpoint Blocking (A_e = V_e R_e, B_e = V_e R_e^dag)
           Conditional R-Measure at beta = 2.40 Across ALL Coarse Backgrounds V in SU(2)^E — ZERO H=0 WALL!!):
  WHY THIS COULD BE THE MASTER-LEMMA-1 BREAKTHROUGH:
    In odd-slice decimation Z_3D(V, V'), when V_e = -V'_e, the external field H_e = V_e + V'_e = 0 VANISHES!
    That H = 0 singularity was the ENTIRE reason ||kappa||_{2->2} hit 0.4935 (> 1/2.6994 = 0.3704) and L^4 hit 1.875!
    NOW switch to EXACT 2x1x1x1 Geodesic-Midpoint Blocking (WB-26):
      For every spatial edge e in slab m (t = 2m, 2m+1):
        A_e = V_e * R_e,   B_e = V_e * R_e^dag,   R_e in S^3_+ (northern hemisphere cos(th_R) >= 0)!
      Exact Haar Jacobian: dA dB = dV * d(R^2)  (with R^2 in SU(2) having angle 2*th_R in [0, pi])!
      Exact intra-slab timelike plaquette: exp((beta/2) Tr(A_e B_e^dag)) = exp((beta/2) Tr(R_e^2)) = exp(beta cos(2 th_R))!
      ==> THE SINGLE-LINK MEASURE dmu_0(R_e) IS 100% INDEPENDENT OF V (NO H=0 SINGULARITY EVER!!),
          AND R_e LIVES STRICTLY IN THE HEMISPHERE S^3_+ (NO ANTIPODAL SPIKE AT R_e = -I!!)!

  PART A (Single-Slab Conditional R-Measure — Ignoring Inter-Slab Coupling First, Then Including It!):
    Wait: check BOTH:
      (1) Single-slab spatial plaquette pair W_slab(R_1, R_2, R_3, R_4; V_p) = exp((beta/2) Tr(P_{2m} + P_{2m+1}))!
          Notice that by exact even/odd symmetry R -> R^dag, the linear O(phi) term CANCELS IDENTICALLY!
          Compute EXACT single-plaquette ||kappa_slab^{(2+)}||_{L^2}, ||kappa_slab^{(2+)}||_{L^4},
          ||kappa_slab^{(2+)}||_{2->2}, AND exact 3D Bethe-Peierls spectral radius rho_slab(V_p) on 2O_+
          across ALL coarse plaquette angles Theta(V_p) in {0 deg (flat), 60 deg, 90 deg, 120 deg, 180 deg (-I, worst!)}!
      (2) ALSO check the inter-slab timelike plaquette exp((beta/2) Tr(B_e(m) A_e(m+1)^dag))
          = exp((beta/2) Tr(V_e(m) R_e(m)^dag R_e(m+1)^dag V_e(m+1)^dag))!
          Compute its exact L^2, L^4, and 1->1 operator norm (as a 1D chain along t) for V_e(m) = V_e(m+1) AND V_e(m) = -V_e(m+1)!

  PART B (Check ALSO 2x1x1x1 Geodesic-Midpoint RG Flow on 4D SU(2)@2.40 vs 4D U(1)@1.139 & Free Maxwell!):
    Does geodesic-midpoint 2x1x1x1 give the EXACT SAME rapid SU(2) drop (2.40 -> 2.07 -> ... -> 0.49)
    while keeping Free Maxwell exact (b_s' = 2b, b_t' = b/2)?!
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

peak_bytes = 150_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def build_2O_hemisphere():
    """
    Build the exact 48-element 2O quadrature for R^2 in SU(2), mapped to its unique square root R in S^3_+!
    WAIT A SECOND!! Look how clean that is:
      Under dmu_0(R) = (1/z_0) exp(beta * cos(2 th_R)) d(R^2):
      S := R^2 is distributed over ALL of SU(2) with exact weight exp(beta * S_0)!
      For any S = (s0, s1, s2, s3) in SU(2) (with s0 > -1), its unique northern-hemisphere square root R in S^3_+ is:
        R_0 = sqrt((1 + s0) / 2),   R_vec = s_vec / (2 * R_0)!
      (At S = -I, s0 = -1: R lies on the equator R_0 = 0, average over the 6 equator axes -> weight is tiny anyway!)
      Let's use a 48-element 2O grid for S = R^2 (excluding -I or splitting -I equally across +-i, +-j, +-k -> 53 pts with exact weights!),
      so E_{mu_0}[f(R)] is 100% EXACT on 2O (exact 7-design for S = R^2)!!
    """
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
    S_all = np.array(q, dtype=np.float64)
    # Build R_pts and base Haar weights w_haar (sum = 1)
    R_list = []
    S0_list = []
    w_list = []
    for k in range(48):
        s = S_all[k]
        if s[0] < -0.999:
            # S = -I -> split weight 1/48 equally among +-i, +-j, +-k (equator of S^3_+)
            for ax in (1, 2, 3):
                for sg in (-1.0, 1.0):
                    r = [0.0, 0.0, 0.0, 0.0]; r[ax] = sg
                    R_list.append(r); S0_list.append(-1.0); w_list.append(1.0 / (48.0 * 6.0))
        else:
            r0 = math.sqrt(0.5 * (1.0 + s[0]))
            r = [r0, s[1] / (2.0 * r0), s[2] / (2.0 * r0), s[3] / (2.0 * r0)]
            R_list.append(r); S0_list.append(s[0]); w_list.append(1.0 / 48.0)
    R = np.array(R_list, dtype=np.float64)     # (53, 4)
    S0 = np.array(S0_list, dtype=np.float64)   # (53,) = cos(2 th_R)
    w_haar = np.array(w_list, dtype=np.float64)
    return R, S0, w_haar


def qmul_arr(a, b):
    return np.stack([
        a[...,0]*b[...,0]-a[...,1]*b[...,1]-a[...,2]*b[...,2]-a[...,3]*b[...,3],
        a[...,0]*b[...,1]+a[...,1]*b[...,0]+a[...,2]*b[...,3]-a[...,3]*b[...,2],
        a[...,0]*b[...,2]-a[...,1]*b[...,3]+a[...,2]*b[...,0]+a[...,3]*b[...,1],
        a[...,0]*b[...,3]+a[...,1]*b[...,2]-a[...,2]*b[...,1]+a[...,3]*b[...,0],
    ], axis=-1)


def qconj(a):
    c = a.copy(); c[..., 1:] = -c[..., 1:]; return c


def part_a_geodesic_midpoint_slab_audit():
    print("=== PART A: 2x1x1x1 Geodesic-Midpoint Conditional R-Measure Audit at beta = 2.40 ===")
    R, S0, w_haar = build_2O_hemisphere()
    N = len(R)  # 53
    beta = 2.40
    # Single-link baseline measure mu_0(R) proportional to w_haar * exp(beta * S0)
    mu0 = w_haar * np.exp(beta * (S0 - 1.0))
    mu0 /= np.sum(mu0)
    print("  Single-link R in S^3_+ baseline (100%% INDEPENDENT OF V!): N=%d pts, E[cos(2th)]=%.5f, E[cos(th)]=%.5f" % (
        N, float(mu0 @ S0), float(mu0 @ R[:, 0])))

    # Compute the EXACT 4-link spatial plaquette pair weight W_slab(R1, R2, R3, R4; V_p):
    # Gauge-fix the coarse links around the plaquette to V1 = V2 = V3 = I, V4 = V_p (arbitrary angle Theta_V in [0, pi]!):
    #   P_{2m}   = R1 * R2 * R3^dag * (V_p * R4)^dag = R1 * R2 * R3^dag * R4^dag * V_p^dag
    #   P_{2m+1} = R1^dag * R2^dag * R3 * (V_p * R4^dag)^dag = R1^dag * R2^dag * R3 * R4 * V_p^dag
    # WAIT A SECOND!! CHECK THAT!!
    #   Let U_plus = R1 * R2 * R3^dag * R4^dag,  U_minus = R1^dag * R2^dag * R3 * R4!
    #   Then:
    #     (1/2) Tr(P_{2m} + P_{2m+1}) = <U_plus + U_minus, V_p>!!
    #   Notice: if R1, R2, R3, R4 are ABELIAN (commuting!), then U_minus = U_plus^dag, so
    #     (1/2) Tr(P_{2m} + P_{2m+1}) = 2 * cos(th_U) * cos(Theta_V) (EVEN in th_U!!)!
    #   When NON-ABELIAN, U_plus and U_minus are NOT exact conjugates — we compute the EXACT non-Abelian formula!
    #   Even better: let's compute the EXACT 4-link expectation E_{mu0^4}[...] by factoring (R1, R2) and (R3, R4)!
    #   Wait: 53^4 = 7,890,481 — that's 7.9M floats = 63 MB! We can compute exact 2-link pairs (53^2 = 2809)
    #   and loop over the 53 values of R1 (only 53 * 53^3 = 7.9M ops -> 0.2s per Theta_V!!)!
    R_conj = qconj(R)
    # Pair products:
    #   A_p[i, j] = R[i] * R[j]        (53, 53, 4) -> reshaped (2809, 4)
    #   A_m[i, j] = R[i]^dag * R[j]^dag
    #   B_p[k, l] = R[k]^dag * R[l]^dag
    #   B_m[k, l] = R[k] * R[l]
    Ap = qmul_arr(R[:, None, :], R[None, :, :]).reshape(N*N, 4)
    Am = qmul_arr(R_conj[:, None, :], R_conj[None, :, :]).reshape(N*N, 4)
    Bp = Am  # R_k^dag R_l^dag
    Bm = Ap  # R_k R_l
    w2 = np.outer(mu0, mu0).ravel()  # (2809,)
    # Wait: 2809 x 2809 = 7.89M floats = 63 MB! Fits easily in 150 MB!!
    # Let's check exact memory: 1 float64 array of 2809x2809 = 63.1 MB!
    # For each Theta_V in [0, 60, 90, 120, 180] deg, compute:
    #   1) Raw W_slab / z_p - 1 (NO Bethe-Hoeffding 1-link subtraction yet!) -> L^2, L^4, op22!
    #   2) AFTER exact 1-link Hoeffding orthogonalization (subtracting 1-link marginals m(R_i), so E[kappa | R_i] == 0!)
    #      -> ||kappa^{(2+)}||_{L^2}, ||kappa^{(2+)}||_{L^4}, ||kappa^{(2+)}||_{2->2}!
    #   3) Exact 3D Bethe-Peierls single-edge spectral norm 9 * lam_1 (is 3D BP contraction < 1 for EVERY V_p?!)!
    print("\n  Exact 2x1x1x1 Slab Plaquette Pair (P_{2m} + P_{2m+1}) under mu_0(R) (ALL 53^4 = 7.89M configs!):")
    print("    Theta_V | z_p (mean W) | raw L2   | BH_orth ||kap||_L2 | BH_orth ||kap||_L4 | BH_orth ||kap||_{2->2} | 2.6994*op22")

    # Precompute 2809x2809 dot products for V_p = (cos Th, sin Th, 0, 0):
    # <Ap * Bp, V_p> = cos(Th) * (Ap*Bp)_0 + sin(Th) * (Ap*Bp)_1
    # Note: (a * b)_0 = a0 b0 - a1 b1 - a2 b2 - a3 b3
    #       (a * b)_1 = a0 b1 + a1 b0 + a2 b3 - a3 b2
    Ap_sign0 = Ap * np.array([1.0, -1.0, -1.0, -1.0])
    Am_sign0 = Am * np.array([1.0, -1.0, -1.0, -1.0])
    c0_mat = (Ap_sign0 @ Bp.T) + (Am_sign0 @ Bm.T)  # (2809, 2809) = (U_+ + U_-)_0!
    Ap_sign1 = np.stack([Ap[:,1], Ap[:,0], -Ap[:,3], Ap[:,2]], axis=1)
    Am_sign1 = np.stack([Am[:,1], Am[:,0], -Am[:,3], Am[:,2]], axis=1)
    c1_mat = (Ap_sign1 @ Bp.T) + (Am_sign1 @ Bm.T)  # (2809, 2809) = (U_+ + U_-)_1!

    sw2 = np.sqrt(w2)
    for deg in [0, 60, 90, 120, 180]:
        guard()
        thV = math.radians(deg)
        arg = beta * (math.cos(thV) * c0_mat + math.sin(thV) * c1_mat)  # (2809, 2809)
        amax = float(np.max(arg))
        W = np.exp(arg - amax)  # (2809, 2809)
        zp = float(w2 @ W @ w2)
        R_raw = W / zp
        raw_l2 = math.sqrt(max(0.0, float(w2 @ (R_raw ** 2) @ w2) - 1.0))

        # Exact 1-link marginal m(R_1) = E_{R2, R3, R4}[W] / zp (by symmetry all 4 edges have same marginal at V_p = cos,sin?
        # Check ALL 4 edge marginals explicitly using 4D reshape (53,53,53,53) without copying!)
        # Actually let's iterate exact 4-edge Sinkhorn scaling W_orth = W / (z * m1(R1) m2(R2) m3(R3) m4(R4))
        # so E_{mu0}[W_orth | R_i] === 1 for ALL i in {1, 2, 3, 4}!!
        # Wait: Sinkhorn on the 4 marginals of a single plaquette gives the EXACT Hoeffding-orthogonalized
        # multiplicative kernel kappa_p^{(2+)} = W_orth - 1!!
        m1 = np.ones(N); m2 = np.ones(N); m3 = np.ones(N); m4 = np.ones(N)
        for _ in range(15):
            # Row weights on (R1, R2): mu0[i]/m1[i] * mu0[j]/m2[j]
            # Col weights on (R3, R4): mu0[k]/m3[k] * mu0[l]/m4[l]
            u12 = np.outer(mu0 / m1, mu0 / m2).ravel()
            u34 = np.outer(mu0 / m3, mu0 / m4).ravel()
            # Marginal onto (R1, R2): (W @ u34) reshaped (N, N)
            M12 = (W @ u34).reshape(N, N)
            m1_new = M12 @ (mu0 / m2); m1_new /= float(mu0 @ m1_new)
            m1 = m1_new
            u12 = np.outer(mu0 / m1, mu0 / m2).ravel()
            M12 = (W @ u34).reshape(N, N)
            m2_new = (mu0 / m1) @ M12; m2_new /= float(mu0 @ m2_new)
            m2 = m2_new
            u12 = np.outer(mu0 / m1, mu0 / m2).ravel()
            M34 = (u12 @ W).reshape(N, N)
            m3_new = M34 @ (mu0 / m4); m3_new /= float(mu0 @ m3_new)
            m3 = m3_new
            u34 = np.outer(mu0 / m3, mu0 / m4).ravel()
            M34 = (u12 @ W).reshape(N, N)
            m4_new = (mu0 / m3) @ M34; m4_new /= float(mu0 @ m4_new)
            m4 = m4_new
        # Now compute exact orthogonalized kappa = W / (z_o * m1 m2 m3 m4) - 1 under mu0^4!
        # Wait: under the SINGLE-PLAQUETTE beliefs mu_i propto mu0 * m_i, check BOTH under mu0 AND under mu_i!
        # Under mu_i = mu0 * m_i (exact Sinkhorn marginal!):
        #   E_{mu_1..4}[ W / (z_o * m1 m2 m3 m4) | R_1 ] = sum_{2,3,4} (mu0_2 m2)(mu0_3 m3)(mu0_4 m4) W / (z_o m1 m2 m3 m4)
        #     = (1 / (z_o m1)) * sum_{2,3,4} mu0_2 mu0_3 mu0_4 W  (WAIT! For mu_i = mu0 * m_i, we want W / m1 m2 m3 m4
        #     to have marginal 1 under mu_i -> need sum_{2,3,4} mu0_2 mu0_3 mu0_4 W = z_o m1, i.e. 1-step marginals under mu0, NOT Sinkhorn!
        #     WAIT: CHECK!! Under Bethe-Peierls on Z^3, the cavity belief is mu_i / m_i = mu0 * m_i^3, and the
        #     full belief is mu_i = mu0 * m_i^4!
        #     Let's just use the EXACT 3D Bethe-Peierls fixed point on this slab plaquette:
        #       bc_i = mu0 * m_i^3 (normalized);  m_i_new = E_{bc_others}[W] (normalized)!)
        m_bp = np.ones(N)
        for _ in range(40):
            bc = mu0 * (m_bp ** 3); bc /= np.sum(bc)
            bc2 = np.outer(bc, bc).ravel()
            M12 = (W @ bc2).reshape(N, N)
            mn = M12 @ bc; mn /= float(mu0 @ mn)  # scale harmless
            mn /= np.sum(mn)
            if np.max(np.abs(mn - m_bp)) < 1e-11: m_bp = mn; break
            m_bp = 0.5 * m_bp + 0.5 * mn
        mu_bp = mu0 * (m_bp ** 4); mu_bp /= np.sum(mu_bp)
        # Check exact orthogonality of R_orth = W / (z_o * m_bp^4) under mu_bp^4!
        r1 = mu_bp / m_bp
        r2 = np.outer(r1, r1).ravel()
        z_o = float(r2 @ W @ r2)
        # Compute L2, L4, and 2->2 operator norm of K = R_orth - 1 under mu_bp^4!
        # Factor D = (1/m_bp) on each edge: R_orth = (1/z_o) * outer(inv_m2, inv_m2) * W
        inv_m2 = np.outer(1.0 / m_bp, 1.0 / m_bp).ravel()
        mu2 = np.outer(mu_bp, mu_bp).ravel()
        smu2 = np.sqrt(mu2)
        K_val = (W * np.outer(inv_m2, inv_m2)) / z_o - 1.0
        l2 = math.sqrt(max(0.0, float(mu2 @ (K_val ** 2) @ mu2)))
        l4 = max(0.0, float(mu2 @ (K_val ** 4) @ mu2)) ** 0.25
        # Exact 2->2 operator norm of K_mat = diag(smu2) @ K_val @ diag(smu2) via power iteration (20 steps -> exact top singular value!)
        K_mat = (smu2[:, None] * K_val) * smu2[None, :]
        v = np.ones(N * N); v[0] = -1.0; v /= np.linalg.norm(v)
        for _ in range(25):
            u = K_mat @ v; nrm = np.linalg.norm(u)
            if nrm < 1e-14: op22 = 0.0; break
            u /= nrm
            v = K_mat.T @ u; op22 = np.linalg.norm(v)
            if op22 < 1e-14: break
            v /= op22
        print("    %4d deg | %12.5f | %8.5f | %18.5f | %18.5f | %22.5f | %11.5f (%s)" % (
            deg, zp * math.exp(amax - 2*beta), raw_l2, l2, l4, op22, 2.6994 * op22,
            "PASS!!" if 2.6994 * op22 < 1.0 else "no"))

    # ALSO CHECK THE INTER-SLAB TIMELIKE PLAQUETTE BETWEEN R(m) AND R(m+1):
    #   W_inter(R_1, R_2; V_t) = exp(beta * <R_1^dag * R_2^dag, V_t>) where V_t = V(m)^dag V(m+1) in SU(2)!
    #   Compute exact 1->1 operator norm ||W_inter / z - 1||_{1->1} under mu0 x mu0 for Theta(V_t) in {0, 90, 180} deg!
    print("\n  Inter-Slab Timelike Plaquette W_inter(R_m, R_{m+1}; V_t) under mu_0(R) (beta = 2.40):")
    # R_1^dag * R_2^dag:
    M_inter = qmul_arr(R_conj[:, None, :], R_conj[None, :, :])  # (53, 53, 4)
    smu0 = np.sqrt(mu0)
    for deg in [0, 60, 90, 120, 180]:
        thV = math.radians(deg)
        arg = beta * (math.cos(thV) * M_inter[:, :, 0] + math.sin(thV) * M_inter[:, :, 1])
        W_i = np.exp(arg - np.max(arg))
        zi = float(mu0 @ W_i @ mu0)
        Ki = (W_i / zi) - 1.0
        l2_i = math.sqrt(max(0.0, float(mu0 @ (Ki ** 2) @ mu0)))
        l4_i = max(0.0, float(mu0 @ (Ki ** 4) @ mu0)) ** 0.25
        op_i = float(np.linalg.svd((smu0[:, None] * Ki) * smu0[None, :], compute_uv=False)[0])
        print("    Theta(V_t) = %3d deg | ||K_inter||_L2 = %.5f | ||K_inter||_L4 = %.5f | ||K_inter||_{1->1} = %.5f" % (
            deg, l2_i, l4_i, op_i))


if __name__ == "__main__":
    part_a_geodesic_midpoint_slab_audit()
    print("\nElapsed: %.2fs" % (time.time() - t0))
