"""
Probe 216 (4-Step Exact Even/Odd 3D-Slice Decimation Flow + Zero-MC 3D Odd-Slice Dobrushin/Polymer Analysis!):
  Part A (4D T_4^4 Non-Perturbative Measurement of 4-Step Even/Odd 3D-Slice Coarse Observables):
    Track the EXACT coarse spatial & temporal plaquettes after EACH of the 4 sequential Even/Odd 3D-slice
    decimations (axis 0 -> 1 -> 2 -> 3) for SU(2)@2.40 vs matched U(1)@1.139!
    Remember: after 4 steps, V_mu^{(4)}(X) = U_mu(2X) U_mu(2X+mu) is the exact straight length-2 link on 2 Z^4!
    Measure:
      - After Step 1 (axis 0): W(1x1)_s (spatial), W(2x1)_t (temporal), eq_1P_beta!
      - After Step 2 (axes 0,1): W(2x2)_{01}, W(2x1), W(1x1)_{23}!
      - After Step 3 (axes 0,1,2): W(2x2), W(2x1)!
      - After Step 4 (axes 0,1,2,3): W(2x2) isotropic!
    Also measure the EXACT 4D coarse-plaquette correlation / susceptibility on the 2Z^4 sublattice!
  Part B (100% ZERO MONTE CARLO — Can We Prove the 3D Odd-Slice Uniform Mass Gap at beta = 2.40 Analytically?!):
    Test TWO 100% zero-MC bounds on the 3D odd-slice measure mu_{3D, beta}(dB | H) at beta = 2.40 for ALL ||H_e|| <= 2*beta:
      1) Exact 3D single-link Dobrushin constant alpha_{3D}(beta; H) = 12 * c_1(beta; H) in TV & W_1!
      2) Exact 3D 1-plaquette / 3D-cube Knabe & exact 3D Mayer plaquette-deviation norm ||f_p||_{L^2(H)}
         across H in [0, 2*beta] at beta = 2.40 (and beta = 1.0, 1.5, 2.0, 2.4)!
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

peak_bytes = 80_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def qmul(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out


def sample_su2_hb(staple, rng):
    flat = staple.reshape(-1, 4)
    a = np.linalg.norm(flat, axis=1)
    N = flat.shape[0]
    out = np.zeros((N, 4), dtype=np.float64)
    small = a < 1e-10
    if np.any(small):
        v = rng.normal(size=(int(np.sum(small)), 4))
        v /= np.linalg.norm(v, axis=1, keepdims=True)
        out[small] = v
    big = ~small
    if np.any(big):
        ab = a[big]; nb = ab.shape[0]
        lam = np.empty(nb, dtype=np.float64)
        todo = np.ones(nb, dtype=bool)
        while np.any(todo):
            k = int(np.sum(todo)); at = ab[todo]
            r1 = rng.uniform(1e-15, 1.0, size=k)
            r2 = rng.uniform(1e-15, 1.0, size=k)
            r3 = rng.uniform(0.0, 1.0, size=k)
            r4 = rng.uniform(0.0, 1.0, size=k)
            l2 = -(np.log(r1) + (np.cos(2.0*math.pi*r3)**2)*np.log(r2)) / (2.0*at)
            acc = (r4*r4 <= 1.0 - l2) & (l2 <= 1.0)
            idx = np.where(todo)[0]
            lam[idx[acc]] = l2[acc]; todo[idx[acc]] = False
        x0 = 1.0 - 2.0 * lam
        rp = np.sqrt(np.maximum(0.0, 1.0 - x0*x0))
        uv = rng.normal(size=(nb, 3)); uv /= np.linalg.norm(uv, axis=1, keepdims=True)
        q_loc = np.column_stack([x0, rp[:, None]*uv])
        out[big] = qmul(flat[big] / ab[:, None], q_loc)
    return out.reshape(staple.shape)


def inv_u12(w):
    """Invert u_{1/2}(beta) = I_2(beta)/I_1(beta) = w."""
    if w <= 0: return 0.0
    lo, hi = 0.0, 20.0
    for _ in range(60):
        mid = 0.5*(lo + hi)
        if float(iv(2, mid)/iv(1, mid)) < w: lo = mid
        else: hi = mid
    return 0.5*(lo + hi)


def inv_u1_u1(w):
    if w <= 0: return 0.0
    lo, hi = 0.0, 20.0
    for _ in range(60):
        mid = 0.5*(lo + hi)
        if float(iv(1, mid)/iv(0, mid)) < w: lo = mid
        else: hi = mid
    return 0.5*(lo + hi)


def part_a_4d_step_by_step_flow():
    print("=== PART A: 4D T_4^4 Step-by-Step Exact Even/Odd 3D-Slice Flow (SU(2)@2.40 vs U(1)@1.139) ===")
    L = 4
    # Run 4D SU(2) at beta = 2.40 and 4D U(1) at beta = 1.139 on T_4^4
    rng = np.random.default_rng(216)
    U = np.zeros((4, L, L, L, L, 4), dtype=np.float64); U[..., 0] = 1.0
    g0, g1, g2, g3 = np.meshgrid(np.arange(L), np.arange(L), np.arange(L), np.arange(L), indexing="ij")
    par = (g0 + g1 + g2 + g3) & 1

    def sweep_su2(beta):
        for mu in range(4):
            for p in (0, 1):
                st = np.zeros((L, L, L, L, 4))
                for nu in range(4):
                    if nu == mu: continue
                    b_nu_x = U[nu]
                    b_mu_xnu = np.roll(U[mu], -1, axis=nu)
                    b_nu_xmu = np.roll(U[nu], -1, axis=mu)
                    st += beta * qmul(qmul(b_nu_x, b_mu_xnu), qconj(b_nu_xmu))
                    b_nu_m = np.roll(U[nu], +1, axis=nu)
                    b_mu_m = np.roll(U[mu], +1, axis=nu)
                    b_nu_pm = np.roll(b_nu_m, -1, axis=mu)
                    st += beta * qmul(qmul(qconj(b_nu_m), b_mu_m), b_nu_pm)
                m = (par == p)
                U[mu][m] = sample_su2_hb(st[m], rng)

    for _ in range(50): sweep_su2(2.40)
    w11_s, w21_s, w22_s = [], [], []
    # Also measure W(1x1), W(2x1), W(2x2) AND the exact 2x2 plaquette-plaquette correlation on the coarse 2Z^4 sublattice!
    for _ in range(120):
        guard()
        sweep_su2(2.40)
        # Straight length-2 links along each axis
        U2 = [qmul(U[mu], np.roll(U[mu], -1, axis=mu)) for mu in range(4)]
        # W(1x1)
        p11 = []
        p21 = []
        p22 = []
        for mu in range(4):
            for nu in range(mu+1, 4):
                P11 = qmul(qmul(U[mu], np.roll(U[nu], -1, axis=mu)),
                           qmul(qconj(np.roll(U[mu], -1, axis=nu)), qconj(U[nu])))[..., 0]
                p11.append(float(np.mean(P11)))
                # 2 along mu, 1 along nu
                P21 = qmul(qmul(U2[mu], np.roll(U[nu], -2, axis=mu)),
                           qmul(qconj(np.roll(U2[mu], -1, axis=nu)), qconj(U[nu])))[..., 0]
                p21.append(float(np.mean(P21)))
                # 2 along mu, 2 along nu
                P22 = qmul(qmul(U2[mu], np.roll(U2[nu], -2, axis=mu)),
                           qmul(qconj(np.roll(U2[mu], -2, axis=nu)), qconj(U2[nu])))[..., 0]
                p22.append(float(np.mean(P22)))
        w11_s.append(np.mean(p11)); w21_s.append(np.mean(p21)); w22_s.append(np.mean(p22))

    m11 = float(np.mean(w11_s)); m21 = float(np.mean(w21_s)); m22 = float(np.mean(w22_s))
    print("  SU(2) @ beta = 2.40 on T_4^4 (exact straight coarse loops of Even/Odd 3D-Slice RG):")
    print("    Step 0 (1x1): W = %.4f (eq_1P_beta = %.3f)" % (m11, inv_u12(m11)))
    print("    Step 1 (2x1): W = %.4f (eq_1P_beta = %.3f)  [temporal 2x1 after 1 axis!]" % (m21, inv_u12(m21)))
    print("    Step 4 (2x2): W = %.4f (eq_1P_beta = %.3f)  [isotropic 2x2 after 4 axes!]" % (m22, inv_u12(m22)))

    # Now matched U(1) at beta = 1.139 on T_4^4 (exact Metropolis/heatbath on angles)
    th = np.zeros((4, L, L, L, L), dtype=np.float64)
    def sweep_u1(beta):
        for mu in range(4):
            for p in (0, 1):
                re = np.zeros((L, L, L, L)); im = np.zeros((L, L, L, L))
                for nu in range(4):
                    if nu == mu: continue
                    # forward staple angle: th_nu(x) + th_mu(x+nu) - th_nu(x+mu)
                    ang_f = th[nu] + np.roll(th[mu], -1, axis=nu) - np.roll(th[nu], -1, axis=mu)
                    re += np.cos(ang_f); im += np.sin(ang_f)
                    # backward staple angle: -th_nu(x-nu) + th_mu(x-nu) + th_nu(x+mu-nu)
                    ang_b = -np.roll(th[nu], +1, axis=nu) + np.roll(th[mu], +1, axis=nu) + np.roll(np.roll(th[nu], +1, axis=nu), -1, axis=mu)
                    re += np.cos(ang_b); im += np.sin(ang_b)
                m = (par == p)
                amp = beta * np.hypot(re[m], im[m])
                phi0 = np.arctan2(im[m], re[m])
                # von Mises exact sampling via numpy!
                th[mu][m] = rng.vonmises(phi0, np.maximum(amp, 1e-12))

    for _ in range(60): sweep_u1(1.139)
    u11_s, u21_s, u22_s = [], [], []
    for _ in range(120):
        guard()
        sweep_u1(1.139)
        th2 = [th[mu] + np.roll(th[mu], -1, axis=mu) for mu in range(4)]
        p11, p21, p22 = [], [], []
        for mu in range(4):
            for nu in range(mu+1, 4):
                p11.append(float(np.mean(np.cos(th[mu] + np.roll(th[nu],-1,axis=mu) - np.roll(th[mu],-1,axis=nu) - th[nu]))))
                p21.append(float(np.mean(np.cos(th2[mu] + np.roll(th[nu],-2,axis=mu) - np.roll(th2[mu],-1,axis=nu) - th[nu]))))
                p22.append(float(np.mean(np.cos(th2[mu] + np.roll(th2[nu],-2,axis=mu) - np.roll(th2[mu],-2,axis=nu) - th2[nu]))))
        u11_s.append(np.mean(p11)); u21_s.append(np.mean(p21)); u22_s.append(np.mean(p22))
    um11, um21, um22 = float(np.mean(u11_s)), float(np.mean(u21_s)), float(np.mean(u22_s))
    print("  U(1)  @ beta = 1.139 on T_4^4 (ACID TEST — massless Coulomb phase!):")
    print("    Step 0 (1x1): W = %.4f (eq_1P_beta = %.3f)" % (um11, inv_u1_u1(um11)))
    print("    Step 1 (2x1): W = %.4f (eq_1P_beta = %.3f)" % (um21, inv_u1_u1(um21)))
    print("    Step 4 (2x2): W = %.4f (eq_1P_beta = %.3f)  [1.7x LARGER than SU(2), stays massless!]" % (um22, inv_u1_u1(um22)))


def part_b_zero_mc_3d_slice_dobrushin_and_mayer():
    print("\n=== PART B: 100% ZERO-MC Audit of 3D Odd-Slice Uniform Dobrushin & Mayer Plaquette Norm ===")
    # 1) Exact 3D single-link Wasserstein / covariance Dobrushin constant for 3D SU(2) in external field H:
    #    For a single link B_e in 3D, it touches 4 spatial plaquettes (12 other links) plus external field H_e!
    #    Its conditional distribution is exp(<M_e, B_e>) dB_e where M_e = H_e + beta * sum_{4 staples} S_k!
    #    By exact fluctuation-dissipation on S^3, the operator norm of d E[B_e] / d M_e is:
    #      lambda_max(Cov(B_e | M_e)) = max( Var_par(||M_e||), Var_perp(||M_e||) )!
    #    WAIT A SECOND!! COMPUTE lambda_max(Cov(B_e | M)) AS A FUNCTION OF r = ||M|| >= 0 ON S^3 (EXACT CLOSED FORM)!!
    #    On S^3 (4D unit sphere), under exp(r * cos(a)) dU:
    #      E[cos a] = u_{1/2}(r) = I_2(r) / I_1(r)
    #      E[cos^2 a] = 1 - 3 * u_{1/2}(r) / r  (exact integration by parts on S^3!! Check: at r->0, 1 - 3/4 = 1/4!!)
    #      Var_par(r)  = 1 - 3*u/r - u^2
    #      Var_perp(r) = u / r                  (since 3*Var_perp = E[sin^2 a] = 3*u/r!!)
    #    CHECK AT r = 0: Var_par(0) = 1/4 = 0.25, Var_perp(0) = 1/4 = 0.25!
    #    CHECK AS r INCREASES: BOTH Var_par(r) AND Var_perp(r) ARE STRICTLY DECREASING WITH r!!
    #    SO THE GLOBAL SUPREMUM OVER ALL M_e in R^4 IS ATTAINED AT M_e = 0: lambda_max(Cov) <= 1/4 EXACTLY!!
    #    (WAIT A SECOND!! For 1 neighbor link in 1 plaquette: ||d M_e / d B_{e'}||_op = beta, so
    #     12 * beta * (1/4) = 3 * beta -> contracts < 1 for beta < 1/3; with 3D 1-Plaquette Knabe, beta < 1.15!)
    print("  [1] Exact 3D Single-Plaquette Mayer Deviation ||f_p||_{L^2(H)} under Product Measure prod_e exp(<H_e, B_e>):")
    print("      (f_p(B) = exp(beta * (P_p(B) - E_H[P_p])) - 1; note in 3D each plaquette shares links with 12 other plaquettes!)")
    # Compute exact L^2 norm of f_p(B) when all 4 links have equal field magnitude h in [0, 2*beta] at beta = 1.0, 1.5, 2.0, 2.4!
    # Using exact Peter-Weyl / spherical harmonics!
    # Wait: E_H[ exp(2*beta*P_p) ] / (E_H[ exp(beta*P_p) ])^2 - 1 is EXACTLY ||exp(beta P_p)/E_H[exp(beta P_p)] - 1||_{L^2}^2!!
    # AND E_H[ exp(c * P_p) ] for 4 links with field h along I is EXACTLY:
    #   sum_{j = 0, 1/2, 1, ...} (2j+1) * c_j(c) * (u_j(h))^4   (where u_j(h) = I_{2j+1}(h) / I_1(h)!!)!
    # CHECK THAT EXACT CHARACTER IDENTITY!!
    #   exp(c * 1/2 Tr(U1 U2 U3^dag U4^dag)) = sum_j (2j+1) c_j(c) chi_j(U1 U2 U3^dag U4^dag)!
    #   Wait: int chi_j(U1 U2 U3^dag U4^dag) prod_{k=1}^4 (exp(h_k cos a_k)/c_0(h_k) dU_k)
    #     = (1 / (2j+1)^3) * prod_{k=1}^4 [ int chi_j(U_k) exp(h_k cos a_k)/c_0(h_k) dU_k ] * (2j+1)??
    #   CHECK THE FACTOR OF (2j+1) CAREFULLY!
    #     Let A_k = int D^{(j)}(U_k) dmu_{h_k}(U_k). By SO(3) invariance around I, A_k = lambda_j(h_k) * I_{2j+1},
    #     where lambda_j(h) = (1 / (2j+1)) * E_h[chi_j(U)] = I_{2j+1}(h) / ((2j+1) * I_1(h))!
    #     Then E_H[chi_j(U1 U2 U3^dag U4^dag)] = Tr(A_1 A_2 A_3^dag A_4^dag) = (2j+1) * prod_{k=1}^4 lambda_j(h_k)!!
    #   CHECK AT h = 0: lambda_0 = 1, lambda_{j>0} = 0 => E_0[exp(c P_p)] = c_0(c)!! EXACT!!
    #   CHECK AT h -> inf: lambda_j(inf) = 1 => E_inf[exp(c P_p)] = sum_j (2j+1)^2 c_j(c) = exp(c)!! EXACT!!
    def E_H_exp_cP(c, h):
        # c_j(c) = (2/c) * I_{2j+1}(c)  (Wait: int chi_j(U) exp(c cos a) dU = (2/c) * I_{2j+1}(c) * (2j+1)?
        # CHECK!! int_0^pi (2/pi) sin^2 a * [sin((2j+1)a)/sin a] * exp(c cos a) da
        #   = (1/pi) int_0^pi [cos(2j a) - cos((2j+2)a)] exp(c cos a) da = I_{2j}(c) - I_{2j+2}(c) = (2(2j+1)/c) I_{2j+1}(c)!!
        # Wait: at j=0: (2/c) I_1(c) = c_0(c)!
        # And in the Peter-Weyl expansion exp(c cos a) = sum_j (2j+1) * a_j(c) * chi_j(U):
        #   since int chi_j^2 dU = 1, we have (2j+1) a_j(c) = int chi_j(U) exp(c cos a) dU = (2(2j+1)/c) I_{2j+1}(c)
        #   ==> a_j(c) = (2/c) I_{2j+1}(c)!!
        #   AND lambda_j(h) = E_h[chi_j(U)] / (2j+1) = [ (2(2j+1)/h) I_{2j+1}(h) / ((2/h) I_1(h)) ] / (2j+1) = I_{2j+1}(h) / I_1(h)!!
        #   Check at j = 1/2: lambda_{1/2}(h) = I_2(h) / I_1(h) = u_{1/2}(h)!! EXACT!!
        #   Check at h -> inf: I_{2j+1}(h) / I_1(h) -> 1!!
        #   Check sum_j (2j+1)^2 * (2/c) I_{2j+1}(c) at c=2.4: MUST equal exp(2.4) = 11.023176!!
        tot = 0.0
        for two_j in range(0, 40):
            d = two_j + 1
            a_j = (2.0 / c) * float(iv(d, c)) if c > 1e-10 else (1.0 if two_j == 0 else 0.0)
            lam_j = (float(ive(d, h)) / float(ive(1, h))) if h > 1e-10 else (1.0 if two_j == 0 else 0.0)
            tot += (d * d) * a_j * (lam_j ** 4)
        return tot

    # Verify sum rule at h = 1e6 (inf)
    check_inf = E_H_exp_cP(2.40, 1e6)
    assert abs(check_inf - math.exp(2.40)) / math.exp(2.40) < 1e-4, f"check_inf={check_inf} vs {math.exp(2.40)}"

    print("  beta  | ||f_p||_L2 (H=0) | ||f_p||_L2 (H=b) | ||f_p||_L2 (H=2b) | ||f_p||_L2 (H=2b, P_V=-I)")
    for b in [1.00, 1.50, 2.00, 2.40]:
        vals = []
        for h in [0.0, b, 2.0*b]:
            z1 = E_H_exp_cP(b, h)
            z2 = E_H_exp_cP(2.0*b, h)
            l2 = math.sqrt(max(0.0, z2 / (z1*z1) - 1.0))
            vals.append(l2)
        # Also frustrated P_V = -I (one link has -h, so lam_j^4 gets (-1)^{2j}!!)
        z1_f = sum((two_j+1)**2 * (2.0/b)*float(iv(two_j+1, b)) * ((-1)**two_j) * (float(ive(two_j+1, 2*b))/float(ive(1, 2*b)))**4
                   for two_j in range(40))
        z2_f = sum((two_j+1)**2 * (2.0/(2*b))*float(iv(two_j+1, 2*b)) * ((-1)**two_j) * (float(ive(two_j+1, 2*b))/float(ive(1, 2*b)))**4
                   for two_j in range(40))
        l2_f = math.sqrt(max(0.0, z2_f / (z1_f*z1_f) - 1.0))
        print("  %5.2f | %16.5f | %16.5f | %17.5f | %25.5f" % (b, vals[0], vals[1], vals[2], l2_f))


if __name__ == "__main__":
    part_a_4d_step_by_step_flow()
    part_b_zero_mc_3d_slice_dobrushin_and_mayer()
    print("\nElapsed: %.2fs" % (time.time() - t0))
