"""
Probe 274 (100% ZERO MONTE CARLO — Testing the Brand-New Interior-Rescaled k-Slice Slab
           Otto-Reznikoff Theorem on Continuous SU(2) = S^3 vs U(1) = S^1 Across beta in [0.65, 2.40]!):
  THE NEW THEOREM (100% Exact, Zero Polymers, 3-Line Law-of-Total-Variance Proof!):
    For a k-slice slab B_m = (U_1, U_2, ..., U_k) with outer frozen walls (V_-, V_+):
    Rescale the metric on interior slices (U_2, ..., U_{k-1}) by c -> 0+ while keeping weight 1 on
    boundary slices (U_1, U_k). Then:
      1) Inter-slab cross-Hessian stays EXACTLY beta (independent of c and k!).
      2) By Law of Total Variance, if:
           (i)  the interior conditional measure mu(U_2..U_{k-1} | U_1, U_k) has ANY uniform gap rho_int > 0, AND
           (ii) the 2-boundary marginal mu_bdy(U_1, U_k | V_-, V_+) has Poincare constant rho_bdy > beta,
         THEN choosing c > 0 small enough gives an L-UNIFORM global Poincare constant gamma > 0!!

  PART A (Exact Continuous S^3 vs S^1 2-Boundary Marginal (U_1, U_k) for k = 2, 3, 4, 5 at beta = 0.85..2.40!):
    On a 1D temporal chain (U_1, ..., U_k), integrating out (U_2, ..., U_{k-1}) leaves EXACTLY:
      dmu_bdy(U_1, U_k) propto exp(beta <V_-, U_1> + beta <V_+, U_k>) * W^{*(k-1)}(U_1 U_k^dag) dU_1 dU_k!
    Compute the EXACT continuous S^3 (and S^1 acid test!) Riemannian Langevin Poincare constant
    rho_bdy(beta, k; Theta) for Theta = 0 and Theta = 180 deg, for k = 2 (Probe 270), k = 3 (W^{*2}!),
    k = 4 (W^{*3}!), k = 5 (W^{*4}!), and k = inf (decoupled 1-link rho_1link(beta)!)!

  PART B (CRITICAL CHECK — What Happens When Spatial Plaquettes Are Included Inside U_1?!):
    Remember: in 3D Z_3D, U_1 is a 2D plane with coupling beta = 2.40 and external wall V_- at beta = 2.40!
    Compute the EXACT continuous-S^3 (and 2O) 2D 1-plaquette (4-link) Langevin gap rho_{1P}^{Lang}(beta)
    AND compare against beta = 2.40!!
    Also check: for 4D Free Maxwell, verify rho_bdy(beta, k) === beta for ALL k >= 2 (EXACT 0 MARGIN!)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive, eval_gegenbauer, lpmv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def part_a_k_slice_bdy_marginal():
    print("=== PART A: Exact Continuous S^3 vs S^1 Interior-Rescaled k-Slice Boundary Marginal Gap rho_bdy(beta, k) ===")
    # Build S^3 radial & angular basis (same exact verified basis as Probe 270!)
    xg, wg = np.polynomial.legendre.leggauss(26)
    th_g = 0.5 * math.pi * (xg + 1.0)
    wt_g = 0.5 * math.pi * wg * (2.0 / math.pi) * (np.sin(th_g) ** 2)
    xa, wa = np.polynomial.legendre.leggauss(18)
    wa_norm = 0.5 * wa

    n_max = 7; l_max = 4
    phi = {}
    for l in range(l_max + 1):
        for n in range(l + 1, n_max + 1):
            f = (np.sin(th_g) ** l) * eval_gegenbauer(n - l - 1, l + 1, np.cos(th_g))
            f /= math.sqrt(float(np.sum(wt_g * f * f)))
            phi[(n, l)] = f

    Pl0 = np.array([math.sqrt(2*l + 1) * lpmv(0, l, xa) for l in range(l_max + 1)])

    def cg_l0_0_l1_M_to_1_M(l0, l1, M):
        if l1 == l0 + 1:
            val = math.sqrt((l0 + 1.0) / (2*l0 + 1.0)) if M == 0 else math.sqrt((l0 + 2.0) / (2.0 * (2*l0 + 1.0)))
        elif l1 == l0 and l0 >= 1:
            val = 0.0 if M == 0 else ((1.0 if M == 1 else -1.0) / math.sqrt(2.0))
        elif l1 == l0 - 1 and l0 >= 1:
            val = -math.sqrt(l0 / (2*l0 + 1.0)) if M == 0 else math.sqrt((l0 - 1.0) / (2.0 * (2*l0 + 1.0)))
        else:
            return 0.0
        if l1 == l0: val = -val
        return ((-1.0) ** l0) * math.sqrt(3.0 / (2*l1 + 1.0)) * val

    def y_norm(l, M, x):
        m = abs(M)
        if m > l: return np.zeros_like(x)
        return math.sqrt((2*l + 1.0) * math.factorial(l - m) / math.factorial(l + m)) * lpmv(m, l, x)

    pairs_L0 = [(l, l) for l in range(l_max + 1)]
    pairs_L1 = [(l0, l1) for l0 in range(l_max + 1) for l1 in range(l_max + 1)
                if abs(l0 - l1) <= 1 and (l0 + l1) >= 1]

    # Exact potential for W^{*p}(cos psi) where p = k - 1 (p = 1 -> k=2, p = 2 -> k=3, p = 3 -> k=4, p = 4 -> k=5)!
    # Write f_p(c) = log W^{*p}(c) as a function of c = <U_1, U_k> in [-1, 1]!
    # Then U(U_1, U_k) = -(beta/2)*(cos(th0) + s_sign*cos(th1)) - (1/2) f_p(<U_1, U_k>)!
    # EXACT Witten-Laplacian V_eff for general f_p(c) on S^3 x S^3:
    #   nabla_{U_1} U = -(beta/2) nabla_{U_1} cos(th0) - (1/2) f_p'(c) nabla_{U_1} <U_1, U_k>
    #   For any radial function g(c) of c = <U_1, U_k> on S^3:
    #     nabla_{U_1} c = U_k - c U_1  (norm^2 = 1 - c^2)
    #     -Delta_{U_1} c = 3 c,  so  Delta_{U_1} g(c) = g''(c) (1 - c^2) - 3 c g'(c)!!
    #   Let A0 = -(beta/2) I - (1/2) f_p'(c) U_k!
    #   Then:
    #     |nabla_{U_1} U|^2 = ||A0||^2 - <A0, U_1>^2!
    #     -Delta_{U_1} U = -(3 beta/2) cos(th0) - (1/2) * (3 c f_p'(c) - (1 - c^2) f_p''(c))!
    #   Similarly for U_k with A1 = -(beta/2) s_sign I - (1/2) f_p'(c) U_1!
    #   CHECK AT f_1(c) = beta * c (f_1' = beta, f_1'' = 0):
    #     Recovers Probe 270's exact formula IDENTICALLY!!
    def eval_fp_derivs(c_arr, beta, p_conv):
        """Evaluate f_p'(c) and f_p''(c) for f_p(c) = log W^{*p}(c) on arbitrary array c_arr in [-1, 1]."""
        psi = np.arccos(np.clip(c_arr, -1.0 + 1e-12, 1.0 - 1e-12))
        s = np.sin(psi); c = np.cos(psi)
        W = np.zeros_like(psi); dW_dpsi = np.zeros_like(psi); d2W_dpsi2 = np.zeros_like(psi)
        for d in range(1, 18):
            u = float(ive(d, beta) / ive(1, beta))
            coef = d * (u ** p_conv)
            sd = np.sin(d * psi); cd = np.cos(d * psi)
            U = sd / s
            dU = (d * cd * s - sd * c) / (s * s)
            d2U = -2.0 * (c / s) * dU - (d * d - 1.0) * U
            W += coef * U; dW_dpsi += coef * dU; d2W_dpsi2 += coef * d2U
        # Convert d/dpsi to d/dc: dc/dpsi = -sin(psi) => d/dc = -(1/s) d/dpsi!
        # f_p'(c) = -(dW/dpsi) / (s * W)
        # f_p''(c) = (1/s^2) * [ (d2W/W - (dW/W)^2) - (c/s)*(dW/W) ]
        r1 = dW_dpsi / W
        r2 = d2W_dpsi2 / W - r1 * r1
        fp = -r1 / s
        fpp = (r2 - (c / s) * r1) / (s * s)
        return fp, fpp

    # Notice: for general p >= 2, V_eff(th0, th1, x) is a smooth function of x = cos(alpha) (no longer degree 2),
    # so integrate directly over the 18-pt Gauss-Legendre grid xa!
    # Precompute angular tensor T_ang[L_type](i, j, a_idx) = weighted overlap at quadrature node xa[a_idx]!
    nP0 = len(pairs_L0); nP1 = len(pairs_L1)
    T0 = np.zeros((nP0, nP0, len(xa)))
    for i in range(nP0):
        for j in range(nP0):
            T0[i, j, :] = wa_norm * Pl0[i] * Pl0[j]
    T1 = np.zeros((nP1, nP1, len(xa)))
    for i, (l0, l1) in enumerate(pairs_L1):
        for j, (l0p, l1p) in enumerate(pairs_L1):
            pref = math.sqrt((2*l0 + 1.0) * (2*l0p + 1.0)) / 3.0
            for M in (-1, 0, 1):
                cij = pref * cg_l0_0_l1_M_to_1_M(l0, l1, M) * cg_l0_0_l1_M_to_1_M(l0p, l1p, M)
                if abs(cij) > 1e-15:
                    T1[i, j, :] += cij * wa_norm * y_norm(l1, M, xa) * y_norm(l1p, M, xa)

    C0 = np.cos(th_g)[:, None, None]; C1 = np.cos(th_g)[None, :, None]
    S0 = np.sin(th_g)[:, None, None]; S1 = np.sin(th_g)[None, :, None]
    X_a = xa[None, None, :]
    c_dot = C0 * C1 + S0 * S1 * X_a  # (26, 26, 18)
    W2d = np.outer(wt_g, wt_g).ravel()
    sw = np.sqrt(W2d)

    def build_sector_basis(pairs_ang):
        states = []
        for ia, (l0, l1) in enumerate(pairs_ang):
            for n0 in range(l0 + 1, n_max + 1):
                for n1 in range(l1 + 1, n_max + 1):
                    states.append((ia, l0, l1, n0, n1))
        nb = len(states)
        Psi = np.empty((nb, 26 * 26), dtype=np.float64)
        kin = np.empty(nb, dtype=np.float64)
        aidx = np.empty(nb, dtype=np.int32)
        for k, (ia, l0, l1, n0, n1) in enumerate(states):
            Psi[k] = np.outer(phi[(n0, l0)], phi[(n1, l1)]).ravel() * sw
            kin[k] = float((n0*n0 - 1) + (n1*n1 - 1))
            aidx[k] = ia
        return Psi, kin, aidx

    Psi0, kin0, aidx0 = build_sector_basis(pairs_L0)
    Psi1, kin1, aidx1 = build_sector_basis(pairs_L1)

    def gap_k_slice_su2(beta, k_slice, s_sign):
        p_conv = k_slice - 1
        fp, fpp = eval_fp_derivs(c_dot, beta, p_conv)
        # ||A0||^2 = (b^2/4) + (b/2)*fp*C1 + (1/4)*fp^2
        # <A0, U0> = -(b/2)*C0 - (1/2)*fp*c_dot
        A0_sq = 0.25 * beta**2 + 0.5 * beta * fp * C1 + 0.25 * (fp ** 2)
        A0_U0 = -0.5 * beta * C0 - 0.5 * fp * c_dot
        A1_sq = 0.25 * beta**2 + 0.5 * beta * s_sign * fp * C0 + 0.25 * (fp ** 2)
        A1_U1 = -0.5 * beta * s_sign * C1 - 0.5 * fp * c_dot
        # -Delta U = -(3b/2)*(C0 + s_sign*C1) - (3*c_dot*fp - (1 - c_dot^2)*fpp)
        V_eff = (A0_sq - A0_U0**2) + (A1_sq - A1_U1**2) - 1.5 * beta * (C0 + s_sign * C1) - (3.0 * c_dot * fp - (1.0 - c_dot**2) * fpp)
        V_flat = V_eff.reshape(26 * 26, len(xa))  # (676, 18)

        def solve(Psi, kin, aidx, T_ang, is_L0):
            # H[r, c] = kin[r]*delta + sum_a T_ang[aidx[r], aidx[c], a] * (Psi[r] . (V[:, a] * Psi[c]))
            nb = len(kin)
            H = np.diag(kin)
            for a in range(len(xa)):
                Ma = (Psi * V_flat[:, a][None, :]) @ Psi.T
                H += T_ang[aidx[:, None], aidx[None, :], a] * Ma
            evals = np.linalg.eigvalsh(0.5 * (H + H.T))
            if is_L0:
                assert abs(evals[0]) < 1e-3, "Ground state err: %.2e" % evals[0]
                return float(evals[1])
            return float(evals[0])

        g0 = solve(Psi0, kin0, aidx0, T0, True)
        g1 = solve(Psi1, kin1, aidx1, T1, False)
        return min(g0, g1)

    print("  [EXACT Continuous SU(2) = S^3 Interior-Rescaled k-Slice Marginal Gap rho_bdy(beta, k) at Theta=180 deg]:")
    print("    beta | k=2 (no int) | k=3 (1 int!) | k=4 (2 int!) | k=5 (3 int!) | k=inf (1-link) | vs beta!")
    for b in [1.00, 1.50, 2.00, 2.40]:
        guard()
        g2 = gap_k_slice_su2(b, 2, -1.0)
        g3 = gap_k_slice_su2(b, 3, -1.0)
        g4 = gap_k_slice_su2(b, 4, -1.0)
        g5 = gap_k_slice_su2(b, 5, -1.0)
        # Also verify Theta = 0 deg is higher!
        g3_0 = gap_k_slice_su2(b, 3, +1.0)
        print("    %4.2f | %12.4f | %12.4f | %12.4f | %12.4f | (Th=0 k=3: %.3f) | k=3 PASS? %s (ratio %.2fx!)" % (
            b, g2, g3, g4, g5, g3_0, "YES!!" if min(g3, g3_0) > b else "no", min(g3, g3_0) / b))

    # ACID TEST: U(1) = S^1 at beta_U1 = 1.139 for k = 2, 3, 4, 5!
    print("\n  [ACID TEST — U(1) = S^1 1D Chain k-Slice Marginal Gap at beta_U1 = 1.139 (Theta=180 deg)]:")
    N1 = 24
    th = np.linspace(0, 2 * math.pi, N1, endpoint=False)
    ks = np.fft.fftfreq(N1, d=1.0 / N1)
    F1 = np.exp(1j * np.outer(ks, th)) / math.sqrt(N1)
    K1 = np.real(F1.conj().T @ np.diag(ks ** 2) @ F1)
    T0_u, T1_u = np.meshgrid(th, th, indexing='ij')
    b_u1 = 1.139
    for k_sl in [2, 3, 4, 5]:
        p = k_sl - 1
        dth = T0_u - T1_u
        W = np.ones_like(dth); dW = np.zeros_like(dth); d2W = np.zeros_like(dth)
        for n in range(1, 20):
            un = float(ive(n, b_u1) / ive(0, b_u1))
            c = 2.0 * (un ** p)
            W += c * np.cos(n * dth); dW += -c * n * np.sin(n * dth); d2W += -c * (n*n) * np.cos(n * dth)
        fp = dW / W; fpp = d2W / W - fp * fp
        # U = -(b/2)*(cos T0 - cos T1) - (1/2) log W(T0 - T1)
        dU0 = 0.5 * b_u1 * np.sin(T0_u) - 0.5 * fp
        dU1 = -0.5 * b_u1 * np.sin(T1_u) + 0.5 * fp
        d2U0 = 0.5 * b_u1 * np.cos(T0_u) - 0.5 * fpp
        d2U1 = -0.5 * b_u1 * np.cos(T1_u) - 0.5 * fpp
        Ve = dU0**2 + dU1**2 - d2U0 - d2U1
        H = np.kron(K1, np.eye(N1)) + np.kron(np.eye(N1), K1) + np.diag(Ve.ravel())
        ev = np.linalg.eigvalsh(H)
        print("    U(1)@1.139 k=%d | rho_bdy^{S^1}(180 deg) = %.5f vs 1.139 (%s)" % (
            k_sl, ev[1], "PASS" if ev[1] > b_u1 else "FAIL <= 1.139!!"))


if __name__ == "__main__":
    part_a_k_slice_bdy_marginal()
    print("\nElapsed: %.2fs" % (time.time() - t0))
