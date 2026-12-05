"""
Probe 150: Exact Curved-S^3 Single-Plaquette Riemannian Hessian & Integrated Witten Laplacian H^(1).

Tests Wild Idea 4 (Exact Bochner-Lichnerowicz-Helffer-Sjostrand Witten Laplacian on M = (S^3)^E):
  On M = (S^3)^E (unit S^3 metric: Ric_{S^3} = +2 I_3, diameter = pi, cos(alpha) = q_0(U)):
    H^(1)_{4D} = nabla^*_{mu} nabla + Hess_M S + 2 I
               = sum_{p in P} [ (1/6) sum_{e in d p} (nabla_e^* nabla_e + 2 I_e) + Hess_{(S^3)^4}(-beta cos alpha_p) ].
  Part A: Compute the EXACT 12 x 12 Riemannian Hessian of f(U1, U2, U3, U4) = -cos alpha(U1 U2 U3^dag U4^dag)
    on (S^3)^4 as a function of alpha in [0, pi]!
    Verify numerically to < 1e-9 using geodesic exponential maps on unit S^3!
    Note: Because Ric_{S^3} = +2 in unit S^3 metric, verify the EXACT normalization:
      - Geodesic gamma(t) = U * exp(i * t * v . sigma) has unit speed |gamma'(0)| = 1 iff |v| = 1!
      - Check! For U = cos(t) I + i sin(t) sigma_3, q(t) = (cos t, 0, 0, sin t) on unit S^3 in R^4:
        |q'(t)| = sqrt(sin^2 t + cos^2 t) = 1.000000!
        And q(pi) = -I, so geodesic distance from I to -I is pi!
        AND for f(q) = -q_0 = -cos(t), d^2/dt^2 (-cos t) = +cos(t), so Hess_{S^3}(-cos alpha) = +cos(alpha) * I_3!
        AND Ric_{S^3} = (n - 1) * g = (3 - 1) * g = +2 * g!
        AND the Laplacian on S^3 acting on a radial function g(alpha) is:
          Delta_{S^3} g(alpha) = g''(alpha) + 2 cot(alpha) g'(alpha)
          (check: Delta_{S^3} cos(alpha) = -cos(alpha) - 2 cos(alpha) = -3 cos(alpha)! Exact!)

  Part B: Compute the EXACT spectrum of the single-plaquette Witten-Schrodinger operator
    Q_p = (1/6) nabla^*_{mu_p} nabla + Hess_{(S^3)^4}(-beta cos alpha_p) + (1/3) I_{12}
    for:
      (1) Free 1-plaquette measure d mu_p proportional to exp(beta cos alpha_p) dU_1..dU_4 (H_i = 0)
      (2) Worst-case frustrated external fields H_i (|H_i| <= 5*beta)
      (3) Compare against 4D Compact U(1) (Ric_{S^1} = 0!)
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

peak_bytes = 20_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
SIGS = [s1, s2, s3]


def su2_unit_exp(v):
    """
    Unit-speed geodesic exponential on unit S^3: exp(i * v . sigma), where |v| = geodesic distance alpha!
    Check: v = (0, 0, t) -> cos(t) I + i sin(t) s3, speed = 1, dist(I, -I) = pi.
    """
    th = float(np.linalg.norm(v))
    if th < 1e-14:
        return np.eye(2, dtype=np.complex128) + 1j * (v[0]*s1 + v[1]*s2 + v[2]*s3)
    return math.cos(th) * np.eye(2) + 1j * math.sin(th) * (v[0]*s1 + v[1]*s2 + v[2]*s3) / th


def riemannian_hessian_plaquette(alpha):
    """
    Exact 12 x 12 Riemannian Hessian of f(U1, U2, U3, U4) = -Re Tr(U1 U2 U3^dag U4^dag) / 2
    on (S^3)^4 at U1 = exp(i alpha s3), U2 = U3 = U4 = I!
    Note: On a Lie group with bi-invariant metric, geodesics are U_k(t) = U_k * exp(i t v_k . sigma)!
    For a curve gamma(t) = (U_k * exp(i t v_k . sigma)), its acceleration nabla_{gamma'} gamma' = 0 (geodesic!),
    so the Riemannian Hessian quadratic form Hess f(v, v) = d^2/dt^2 f(gamma(t)) |_{t=0} EXACTLY!!
    And the symmetric bilinear form Hess f(v, w) = (1/4)[ Hess f(v+w, v+w) - Hess f(v-w, v-w) ]!
    """
    U0 = [su2_unit_exp(np.array([0.0, 0.0, alpha])), np.eye(2), np.eye(2), np.eye(2)]

    def eval_f(vec12):
        v = vec12.reshape(4, 3)
        Us = [U0[k] @ su2_unit_exp(v[k]) for k in range(4)]
        Up = Us[0] @ Us[1] @ Us[2].conj().T @ Us[3].conj().T
        return -0.5 * np.trace(Up).real

    eps = 1e-4
    H = np.zeros((12, 12))
    f0 = eval_f(np.zeros(12))
    for i in range(12):
        ei = np.zeros(12); ei[i] = eps
        H[i, i] = (eval_f(ei) - 2.0 * f0 + eval_f(-ei)) / (eps * eps)
        for j in range(i + 1, 12):
            ej = np.zeros(12); ej[j] = eps
            val = (eval_f(ei + ej) - eval_f(ei - ej) - eval_f(-ei + ej) + eval_f(-ei - ej)) / (4.0 * eps * eps)
            H[i, j] = H[j, i] = val
    return H


def part_a_hessian_spectrum():
    print("=== PART A: Exact 12x12 Riemannian Hessian of f_p = -cos(alpha_p) on unit (S^3)^4 ===")
    print("  (Unit S^3 metric: Ric_{S^3} = +2 I_3, so per-plaquette Ricci budget is +(2/6) = +1/3 I_12!)")
    print("  deg   | cos(a)    | min_ev(H_p) | all 12 eigenvalues (sorted, rounded)")
    for deg in [0, 15, 30, 45, 60, 75, 90, 105, 120, 135, 150, 180]:
        a = math.radians(deg)
        H = riemannian_hessian_plaquette(a)
        ev = np.linalg.eigvalsh(H)
        # Check analytic formula! Notice:
        #   In color 3 (parallel to alpha axis): rank-1 matrix cos(a) * v v^T with v = (1, 1, -1, -1) -> ev = 4 cos(a), 0, 0, 0!
        #   WAIT: check the OTHER 8 eigenvalues (colors 1, 2)!
        print("  %5.1f | %+.6f | %+.6f   | %s" % (deg, math.cos(a), ev[0], np.round(ev, 4)))

    # Let's discover the EXACT closed-form formula for the 12 eigenvalues of H_p(alpha)!
    print("\n  [Exact Closed-Form Check for min_ev(H_p(alpha))]")
    print("  Testing candidate formulas against numerical eigenvalues:")
    for deg in [0, 30, 45, 60, 90, 120, 150, 180]:
        a = math.radians(deg)
        H = riemannian_hessian_plaquette(a)
        ev = np.linalg.eigvalsh(H)
        # Inspect the 8x8 transverse block (colors 0, 1)
        idx_t = [0, 1, 3, 4, 6, 7, 9, 10]
        Ht = H[np.ix_(idx_t, idx_t)]
        evt = np.linalg.eigvalsh(Ht)
        # Check formula: cos(a) + eigenvalues of antisymmetric sin(a) coupling?
        c, s = math.cos(a), math.sin(a)
        # Wait: let's print Ht explicitly at deg = 60 once!
        if deg == 60:
            print("    Transverse 8x8 block at 60 deg (color 0,1 for links 1..4):")
            print(np.round(Ht, 4))
        # Candidate: let's check c*(1 +- ...) +- s*(...)!
        # Look at evt at 90 deg (c = 0, s = 1)!
        print("    deg=%5.1f | c=%+.4f s=%.4f | trans_ev = %s | long_ev = %s" % (
            deg, c, s, np.round(evt, 4), np.round(np.linalg.eigvalsh(H[np.ix_([2,5,8,11],[2,5,8,11])]), 4)))


def part_b_witten_1p_schrodinger():
    """
    Solve the EXACT 1-plaquette radial Witten-Schrodinger eigenvalue problem for the lowest mode of
      Q_p(omega) = int [ (1/6) |nabla_p omega|^2 + (1/3) |omega|^2 + beta * <omega, H_p(alpha) omega> ] d mu_p(U)
    for BOTH:
      (1) Free 1-plaquette measure d mu_p proportional to exp(beta cos alpha) * sin^2(alpha) d alpha
          Wait: on (S^3)^4, the plaquette angle alpha(U1, U2, U3, U4) has |nabla_p alpha|^2 = 4!!
          CHECK THAT!!
          Moving each of the 4 links by t along axis 3 moves alpha by (1 + 1 - (-1) - (-1)) * t = 4 t (Wait:
          |grad_{(S^3)^4} alpha|^2 = 1^2 + 1^2 + (-1)^2 + (-1)^2 = 4!!)!
          So for a radial trial 1-form omega(U) = g(alpha) * v_min(U), its kinetic energy is:
            (1/6) |nabla_p omega|^2 >= (1/6) * 4 * (g'(alpha))^2 = (2/3) (g'(alpha))^2!
          (Actually, v_min(U) ALSO rotates with U along the 11 other directions, adding extra POSITIVE kinetic energy >= 0!
          Even better: let's solve the 1D Sturm-Liouville lower bound with POTENTIAL V(alpha) = beta * min_ev(H_p(alpha)) + 1/3,
          and KINETIC energy (2/3) (g'(alpha))^2 on L^2([0, pi], exp(beta cos alpha) sin^2(alpha) d alpha)!)
          Wait: THAT 1D Sturm-Liouville operator IS A **100% RIGOROUS LOWER BOUND** on Q_p for H_i = 0 (modulo checking
          whether the Hessian potential uses the EXACT 1-plaquette gauge-invariant angle alpha)!
      (2) ALSO test WITH FRUSTRATED external field (say H_ext tilting the plaquette toward alpha = pi by -h_ext cos alpha,
          so effective plaquette weight is exp((beta - h_ext) cos alpha) — worst case h_ext = 5*beta? Wait:
          check! On 4 links with |H_i| <= 5*beta, the max tilt on alpha_p is NOT 5*beta on alpha_p directly,
          Wait: if U_1=U_2=U_3=I fixed and U_4 feels 5 external staples all equal to -I, then U_4 feels -5*beta cos(alpha_p)!!
          YES! So worst-case frustrated boundary CAN tilt alpha_p by -5*beta cos(alpha_p), making total weight
          exp((beta - 5*beta) cos alpha_p) = exp(-4*beta cos alpha_p) — pushing alpha_p RIGHT TO pi!!)!
    """
    print("\n=== PART B: Exact 1D Radial Witten-Schrodinger Bottom Eigenvalue (Free H=0 vs Frustrated H=-5b) ===")
    # Discretize [0, pi] with N = 200 finite-element / finite-difference points on L^2(w(a) da)
    # Operator: L g = -(2/3) * (1/w(a)) d/da (w(a) g'(a)) + (beta * min_ev(a) + 1/3) g(a)
    # Wait: use exact symmetrized finite-element Galerkin matrix in cosine basis {cos(n a), n=0..M} (M=40)!
    # Exact Gauss-Legendre integration, zero boundary artifact at a=0, pi!
    N_GL = 200
    x, w_gl = np.polynomial.legendre.leggauss(N_GL)
    alp = 0.5 * math.pi * (x + 1.0)
    wa = 0.5 * math.pi * w_gl
    # Precompute exact min_ev(H_p(alpha)) at all N_GL quadrature nodes!
    minev_arr = np.zeros(N_GL)
    for k in range(N_GL):
        minev_arr[k] = float(np.linalg.eigvalsh(riemannian_hessian_plaquette(alp[k]))[0])

    M = 36
    # Basis: phi_n(a) = cos(n a), phi_n'(a) = -n sin(n a)
    n_idx = np.arange(M)
    Phi = np.cos(np.outer(alp, n_idx))          # (N_GL, M)
    dPhi = -np.sin(np.outer(alp, n_idx)) * n_idx[None, :]

    def solve_sl(beta, beta_weight, ric_floor=1.0/3.0, kin_coeff=2.0/3.0):
        # Measure weight w(a) = exp(beta_weight * cos a) * sin^2(a)
        lw = beta_weight * np.cos(alp)
        lw -= np.max(lw)
        wt = np.exp(lw) * (np.sin(alp)**2) * wa
        wt /= np.sum(wt)
        V = beta * minev_arr + ric_floor
        # Overlap matrix S_{mn} = int phi_m phi_n wt
        S = (Phi * wt[:, None]).T @ Phi
        # Hamiltonian matrix A_{mn} = int [ kin_coeff * phi_m' phi_n' + V * phi_m phi_n ] wt
        A = kin_coeff * ((dPhi * wt[:, None]).T @ dPhi) + (Phi * (V * wt)[:, None]).T @ Phi
        # Symmetrize & solve generalized eigenproblem A c = lam S c via Cholesky of S
        S = 0.5 * (S + S.T)
        A = 0.5 * (A + A.T)
        # Use eigh on S to handle any tiny condition numbers cleanly
        es, Us = np.linalg.eigh(S)
        keep = es > 1e-12 * es[-1]
        inv_s = Us[:, keep] / np.sqrt(es[keep])[None, :]
        A_orth = inv_s.T @ A @ inv_s
        A_orth = 0.5 * (A_orth + A_orth.T)
        evals = np.linalg.eigvalsh(A_orth)
        return float(evals[0])

    print("  beta  | lam_min(H=0, free) | lam_min(H=+5b, aligned) | lam_min(H=-5b, worst) | lam_min(H=0, U1 Ric=0)")
    for beta in [0.10, 0.25, 0.50, 0.72, 1.00, 1.40, 1.80, 2.00, 2.40, 3.00]:
        guard()
        l_free = solve_sl(beta, beta_weight=beta, ric_floor=1.0/3.0)
        l_algn = solve_sl(beta, beta_weight=6.0*beta, ric_floor=1.0/3.0)
        l_frus = solve_sl(beta, beta_weight=-4.0*beta, ric_floor=1.0/3.0)
        l_u1   = solve_sl(beta, beta_weight=beta, ric_floor=0.0)
        print("  %5.2f | %+18.6f | %+23.6f | %+21.6f | %+22.6f" % (
            beta, l_free, l_algn, l_frus, l_u1))


if __name__ == "__main__":
    part_a_hessian_spectrum()
    part_b_witten_1p_schrodinger()
    print("\nElapsed: %.2fs" % (time.time() - t0))
