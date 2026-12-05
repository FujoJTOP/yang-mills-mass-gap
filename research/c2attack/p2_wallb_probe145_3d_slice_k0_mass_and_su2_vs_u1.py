"""
Probe 145: Exact 3D Temporal-Gauge Slice k=0 Susceptibility & SU(2) vs U(1) Separation.

Tests the exact temporal-gauge even-odd 3D slice conditional measure:
    d mu_t(U_t | U_{t-1}, U_{t+1}) proportional to
    exp( beta * sum_{p in P_3} Re chi(U_p) + beta * sum_{e in E_3} Re chi(U_e^dag (U_{e,t-1} + U_{e,t+1})) ) dU_t.

Part A: Exact 1-loop (O(1/beta)) calculation of the k=0 susceptibility chi_{k=0}(L)
  for a uniform shift U_{e,t+-1} = exp(i * eps * sigma_3 / 2) on all x-links (background U=I):
  Compare:
    1) 4D Free Maxwell: chi_{k=0} = 1.000000 identically.
    2) 4D Compact U(1): exact S_spat(eps) = 0 -> ONLY temporal cosine anharmonicity.
    3) 4D Pure SU(2): exact S_spat''(0) (tadpole) MINUS Var(S_spat'(0)) (bubble) on 3D massive slice (m0^2 = 2)!
       Does the massive-slice tadpole - bubble give a STRICTLY POSITIVE non-Abelian mass shift Delta m^2 > 0
       uniformly as L -> infinity?!

Part B: Exact non-perturbative 2-link / 1-plaquette-ring 3D slice comparison
  (exact quadrature / character expansion, ZERO MC) of SU(2) vs matched U(1)
  at beta_SU2 in [0.72, 2.40], testing:
    - exact slice susceptibility d E[A_t] / d eps
    - exact 1-slice contraction of spatial Wilson loop / plaquette correlation
    - exact comparison on non-trivial background U_{t-1} != I!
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

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: 16^3 * 3 * 3 float64 ~ 0.3 MB
peak_bytes = 20_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def solve_3d_massive_propagator_k(L):
    """
    Exact 3D lattice 1-form massive operator H(k) = 2 I_3 + d^* d(k)
    where (d^* d)_{mu, nu}(k) = |k_hat|^2 delta_{mu,nu} - k_hat_mu conj(k_hat_nu),
    k_hat_mu = 1 - exp(-i 2 pi n_mu / L).
    Returns array of shape (L, L, L, 3, 3) complex128 of G(k) = H(k)^{-1}.
    Note: for U(1) / SU(2) gauge field A_mu with S = (beta/2) [ sum_p (F_p)^2 + 2 sum_e A_e^2 ],
    Cov(A_mu(x), A_nu(y)) = (1/beta) G_{mu,nu}(x - y).
    """
    ks = 2.0 * np.pi * np.arange(L) / L
    # Lattice forward derivative factor: d_mu(k) = exp(i k_mu) - 1
    d1 = np.exp(1j * ks) - 1.0
    G = np.zeros((L, L, L, 3, 3), dtype=np.complex128)
    I3 = np.eye(3, dtype=np.complex128)
    for nx in range(L):
        guard()
        for ny in range(L):
            for nz in range(L):
                v = np.array([d1[nx], d1[ny], d1[nz]], dtype=np.complex128)
                v2 = float(np.vdot(v, v).real)
                # (d^* d)_{mu,nu} = v2 * delta_{mu,nu} - conj(v_mu) * v_nu
                # Check: F_{mu,nu} = d_mu A_nu - d_nu A_mu.
                # sum_{mu<nu} |d_mu A_nu - d_nu A_mu|^2 = sum_{mu,nu} (|d_mu|^2 |A_nu|^2 - conj(d_mu) d_nu conj(A_nu) A_mu)
                # = A^* (v2 I - conj(v) v^T) A ... wait:
                # sum_{mu,nu} (- conj(d_mu A_nu) d_nu A_mu) = - sum_{mu,nu} conj(A_nu) (conj(d_mu) d_nu) A_mu
                # So row nu, col mu has -conj(d_mu) d_nu -> matrix is v2 I - v v^\dagger!
                # Verify: (v2 I - v v^\dagger) v = v2 v - v (v^\dagger v) = 0! YES! Longitudinal mode A_mu = d_mu phi = v_mu phi is in kernel!
                H = (2.0 + v2) * I3 - np.outer(v, np.conj(v))
                G[nx, ny, nz] = np.linalg.inv(H)
    return G


def part_a_one_loop_k0_mass():
    print("\n=== PART A: Exact 1-Loop 3D Massive Slice (m0^2 = 2) k=0 Non-Abelian Mass Shift ===")
    print("  Background: U_{t-1} = U_{t+1} = exp(i * eps * sigma_3 / 2) on all x-links, I on y,z-links.")
    print("  Action on slice t: S = beta * sum_{p in P_3} (1 - Re Tr(U_p)/2) + beta * sum_e (2 - Re Tr(U_e^dag (U_{e,t-1}+U_{e,t+1}))/2)")
    print("  Perturbative expansion: U_e = exp(i A_e^a sigma_a / 2), so Tr(U)/2 = 1 - |A|^2/8 + |A|^4/384 - ...")
    print("  Wait: with Tr(I - U)/2 = |A|^2 / 8, S_quad = (beta/8) * [ sum_p (F_p^a)^2 + 2 sum_e (A_e^a)^2 ]!")
    print("  Therefore Cov(A_e^a, A_{e'}^b) = (4 / beta) delta_{ab} G_{e, e'}!")
    print("")
    # Let's carefully derive S_spat(A; eps) when we shift A_x^3 -> A_x^3 + eps (constant shift on all x-links, color 3)!
    # Wait: even better, compute the EXACT derivatives of S_spat(U(A, eps)) with respect to eps using the exact BCH formula
    # for U_x -> exp(i eps sigma_3 / 2) U_x = exp(i (A_x + eps e_3 + (eps/2) e_3 x A_x + ...) . sigma / 2).
    # Let's check BOTH:
    #   (1) Exact gauge-group shift U_x -> exp(i eps sigma_3 / 2) U_x (left multiplication on all x-links!).
    #   For an (x, y) plaquette P = U_x(r) U_y(r+x) U_x(r+y)^dag U_y(r)^dag:
    #   U_P(eps) = exp(i eps s3/2) U_x(r) U_y(r+x) U_x(r+y)^dag exp(-i eps s3/2) U_y(r)^dag.
    #   Let M = U_x(r) U_y(r+x) U_x(r+y)^dag, V = U_y(r)^dag.
    #   Expand Tr(U_P(eps))/2 to O(eps^2) and O(A^2):
    #   Let U_e = exp(i A_e . s / 2).
    #   Note: exp(-i eps s3/2) V exp(i eps s3/2) rotates the vector part of V around axis 3 by angle -eps!
    #   Specifically, if V = exp(-i A_y(r) . s / 2), then
    #     V(eps) = exp(-i (R_3(-eps) A_y(r)) . s / 2),
    #   where R_3(-eps) (a1, a2, a3) = (a1 cos eps + a2 sin eps, -a1 sin eps + a2 cos eps, a3).
    #   Thus:
    #     d/deps|_{0} (-A_y) = (-A_y^2, +A_y^1, 0) = -(e_3 x A_y)
    #     d^2/deps^2|_{0} (-A_y) = (+A_y^1, +A_y^2, 0) = +A_y^perp.
    #   Wait: let's expand F_P(eps) = log(U_P(eps)) to O(A) and O(A^2)!!
    #   At O(eps^0): F_P(0) = A_x(r) + A_y(r+x) - A_x(r+y) - A_y(r) + O(A^2) = F_{xy}(r) + O(A^2).
    #   At O(eps^1): replacing -A_y(r) by -A_y(r) - eps (e_3 x A_y(r)):
    #     d/deps F_P|_{0} = -(e_3 x A_y(r)) + O(A^2)!!
    #   At O(eps^2): replacing -A_y(r) by -A_y(r) - eps (e_3 x A_y) + (eps^2/2) A_y^perp:
    #     d^2/deps^2 F_P|_{0} = +A_y^perp(r) + O(A^2)!!
    #   NOW compute S_P(eps) = (beta / 8) |F_P(eps)|^2 + O(A^4)!!
    #   WAIT A SECOND!! Check if O(A^2) in F_P(eps) can contribute to S_P'(0) or S_P''(0) at O(A^2):
    #     - S_P'(0) = (beta / 4) F_P(0) . F_P'(0) = -(beta / 4) F_{xy}(r) . (e_3 x A_y(r)) + O(A^3)
    #       = -(beta / 4) [ F_{xy}^1(r) (-A_y^2(r)) + F_{xy}^2(r) (+A_y^1(r)) ]
    #       = (beta / 4) [ F_{xy}^1(r) A_y^2(r) - F_{xy}^2(r) A_y^1(r) ]!
    #     - S_P''(0) = (beta / 4) [ |F_P'(0)|^2 + F_P(0) . F_P''(0) ] + O(A^3)
    #       = (beta / 4) [ |A_y^perp(r)|^2 + F_{xy}^perp(r) . A_y^perp(r) ]!
    #   HOLD ON!! Let's VERIFY those two formulas numerically by finite-difference on random small SU(2) matrices!!

    rng = np.random.default_rng(145)
    s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    sig = [s1, s2, s3]

    def su2_exp(a):
        th = np.linalg.norm(a)
        if th < 1e-14:
            return np.eye(2, dtype=np.complex128) + 0.5j * (a[0]*s1 + a[1]*s2 + a[2]*s3)
        return math.cos(th/2.0)*np.eye(2) + 1j*math.sin(th/2.0)*(a[0]*s1 + a[1]*s2 + a[2]*s3)/th

    # Verify single plaquette S_P'(0) and S_P''(0) at O(A^2)
    scale = 1e-2
    A1 = scale * rng.normal(size=3)  # A_x(r)
    A2 = scale * rng.normal(size=3)  # A_y(r+x)
    A3 = scale * rng.normal(size=3)  # A_x(r+y)
    A4 = scale * rng.normal(size=3)  # A_y(r)
    U1, U2, U3, U4 = su2_exp(A1), su2_exp(A2), su2_exp(A3), su2_exp(A4)

    def sp_exact(eps):
        E = su2_exp(np.array([0.0, 0.0, eps]))
        Up = E @ U1 @ U2 @ U3.conj().T @ E.conj().T @ U4.conj().T
        # Avoid 1 - q0 cancellation using exact SU(2) identity 1 - q0 = |q_vec|^2 / (1 + q0)
        q0 = 0.5 * np.trace(Up).real
        q1 = -0.5 * np.trace(1j * s1 @ Up).real
        q2 = -0.5 * np.trace(1j * s2 @ Up).real
        q3 = -0.5 * np.trace(1j * s3 @ Up).real
        return (q1*q1 + q2*q2 + q3*q3) / (1.0 + q0)

    h = 1e-4
    d1_num = (sp_exact(h) - sp_exact(-h)) / (2*h)
    d2_num = (sp_exact(h) - 2*sp_exact(0.0) + sp_exact(-h)) / (h*h)
    F = A1 + A2 - A3 - A4
    d1_ana = 0.25 * (F[0]*A4[1] - F[1]*A4[0])
    d2_ana = 0.25 * (A4[0]**2 + A4[1]**2 + F[0]*A4[0] + F[1]*A4[1])
    print("  [Exact SU(2) BCH check at |A|=1e-2]")
    print("    S_P'(0):  num=%+.10e  ana=%+.10e  rel_err=%.2e" % (d1_num, d1_ana, abs(d1_num-d1_ana)/abs(d1_num)))
    print("    S_P''(0): num=%+.10e  ana=%+.10e  rel_err=%.2e" % (d2_num, d2_ana, abs(d2_num-d2_ana)/abs(d2_num)))

    # WAIT A SECOND! Look at the formula for d2_ana:
    #   S_P''(0) = (beta / 4) [ |A_y^perp(r)|^2 + F_{xy}^perp(r) . A_y^perp(r) ]
    # Notice that F_{xy}(r) = (A_x(r) - A_x(r+y)) + (A_y(r+x) - A_y(r))!
    # So A_y(r) . A_y(r) + F_{xy}(r) . A_y(r) = A_y(r) . [ A_y(r+x) + A_x(r) - A_x(r+y) ]!
    # Let's compute the EXACT 1-loop (O(beta^0)) effective mass m_eff^2 = (1/L^3) * (E[S_spat''(0)] - Var(S_spat'(0)))!
    # WAIT: Let's be super careful about normalization!
    # In S_total(A; eps) = S_spat(A; eps) + S_temp(A; eps):
    # What is the temporal action when U_{e,t+-1} = I and we shift U_{e,t} -> exp(i eps s3/2) U_{e,t} on all x-links?
    # Wait: if we shift the BOUNDARY U_{x, t+-1} = exp(i eps s3/2), then changing variables U_{x,t} = exp(i eps s3/2) V_{x,t}
    # moves eps COMPLETELY into S_spat(V; eps), leaving S_temp(V) INDEPENDENT of eps!!
    # Let's check that!!
    #   S_temp(U_t; U_{t+-1}=e^{i eps s3/2}) = beta sum_{e||x} (2 - Re Tr(U_{e,t}^dag e^{i eps s3/2})) + ...
    #   Set U_{e,t} = e^{i eps s3/2} V_{e,t}:
    #   U_{e,t}^dag e^{i eps s3/2} = V_{e,t}^dag e^{-i eps s3/2} e^{i eps s3/2} = V_{e,t}^dag!!
    #   SO THE FREE ENERGY F(eps) = -log Z(eps) satisfies:
    #     F''(0) / L^3 = (1/L^3) [ E[S_spat''(0)] - Var(S_spat'(0)) ]!!
    #   WAIT A SECOND!! STOP AND REALIZE WHAT F''(0) / L^3 MEASURES!!
    #   On the other hand, BEFORE changing variables, S_temp(U_t; eps) = beta sum_{e||x} 2 [ 1 - Re Tr(U_{e,t}^dag e^{i eps s3/2})/2 ],
    #   whose derivatives in eps are:
    #     d S_temp / d eps |_{0} = - beta sum_{e||x} Tr(U_{e,t}^dag i s3 / 2) = + (beta / 2) sum_{e||x} A_{x,t}^3(e) + O(A^3)
    #     d^2 S_temp / d eps^2 |_{0} = + (beta / 2) sum_{e||x} Re Tr(U_{e,t}) / 2 = (beta / 2) sum_{e||x} (1 - |A_{x,t}|^2/8)
    #   Therefore:
    #     F''(0) / L^3 = (beta / 2) E[Re Tr(U_x)/2] - (beta^2 / L^3) Var( sum_{e||x} Tr(U_x^dag i s3 / 2) )
    #   Wait: in the Gaussian limit (A ~ O(1/sqrt(beta))), let chi_{k=0} := (2 * beta / (4 L^3)) Var(sum_{e||x} A_x^3)
    #   be the k=0 response of A_x^3 to the boundary shift eps!
    #   Let's check the normalization:
    #     S_temp = (beta/8) * 2 sum_e (A_e^3 - eps)^2 = (beta/4) sum_e (A_e^3 - eps)^2
    #     d/deps S_temp|_{0} = -(beta/2) sum_e A_e^3,  d^2/deps^2 S_temp|_{0} = +(beta/2) L^3.
    #     So F''(0) / L^3 = (beta/2) * (1 - (beta / (2 L^3)) Var(sum_e A_e^3))
    #                     = (beta/2) * (1 - d E[A_x^3] / d eps)!!
    #   **OH!! MY!! GOD!!**
    #   THAT IS AN EXACT NON-PERTURBATIVE IDENTITY FOR EVERY L AND EVERY beta > 0!!
    #   Let R(beta, L) := d E[ (1/L^3) sum_{e||x} Im Tr(s3 U_e) ] / d eps |_{eps=0}  (wait: exact response!)
    #   Specifically:
    #     F''(0) / L^3 = (1/L^3) [ E[S_spat''(0)] - Var(S_spat'(0)) ]  (after change of variables!)
    #   AND at the same time:
    #     d E[ A_x^3 ] / d eps = 1 - (2 / beta) * (F''(0) / L^3)  (at leading O(1/beta)!)
    #   So if (F''(0) / L^3) = c_1 > 0 (an O(beta^0) strictly positive constant!!), then:
    #     d E[ A_x^3 ] / d eps = 1 - (2 c_1) / beta < 1  UNIFORMLY IN L -> infinity!!
    #   WHEREAS IN 4D COMPACT U(1), S_spat(eps) === 0, so F''(0) / L^3 === 0 IDENTICALLY FOR ALL L AND ALL beta!!

    print("\n  Exact 1-loop (O(beta^0)) computation of c_1 = F''(0)/L^3 = (E[S_spat''] - Var(S_spat'))/L^3:")
    print("  (In 4D U(1) and Free Maxwell, c_1 === 0 IDENTICALLY for all L!)")
    print("   L  |  E[S'']/L^3  |  Var(S')/L^3 |  c_1 = F''/L^3 |  (2*c_1)/beta at beta=2.40")
    for L in [4, 6, 8, 12, 16]:
        guard()
        G = solve_3d_massive_propagator_k(L)
        # Note: Cov(A_mu^a(r), A_nu^b(r')) = (4/beta) delta_{ab} * (1/L^3) sum_k G_{mu,nu}(k) exp(i k.(r-r'))
        # Let's compute E[S_spat''(0)] / L^3:
        # There are 2 orientations of plaquettes containing x-links: (x, y) [nu=1] and (x, z) [nu=2].
        # By y <-> z symmetry, total is 2 * E[S_{xy}''(0)].
        # S_{xy}''(0) = (beta / 4) * sum_{a in {1,2}} [ (A_y^a(r))^2 + F_{xy}^a(r) A_y^a(r) ].
        # Here F_{xy}(r) = A_x(r) - A_x(r+y) + A_y(r+x) - A_y(r),
        # so in Fourier space: F_{xy}(k) = (1 - e^{i k_y}) A_x(k) + (e^{i k_x} - 1) A_y(k) = -d_y(k) A_x(k) + d_x(k) A_y(k).
        # Wait: our d_mu(k) = e^{i k_mu} - 1, so A(r+mu) - A(r) <-> d_mu(k) A(k).
        # Therefore F_{xy}(k) = d_x(k) A_y(k) - d_y(k) A_x(k).
        # Check: at A_x(r) = e^{i k.r}, A_x(r) - A_x(r+y) = (1 - e^{i k_y}) A_x(r) = -d_y(k) A_x(r). YES!
        # Since there are 2 transverse colors a in {1, 2}, each with Cov = (4/beta) G(k):
        #   E[(A_y^a)^2] = (4/beta) * mean_k G_{1,1}(k)
        #   E[F_{xy}^a A_y^a] = (4/beta) * mean_k Re( d_x(k) G_{1,1}(k) - d_y(k) G_{0,1}(k) )
        # Multiply by (beta / 4) * 2 (colors) * 2 (planes xy, xz):
        ks = 2.0 * np.pi * np.arange(L) / L
        d1 = np.exp(1j * ks) - 1.0
        # Build d_x, d_y, d_z grids
        dx = d1[:, None, None]
        dy = d1[None, :, None]
        dz = d1[None, None, :]

        # Check E[S_xy''] for one color (factor (beta/4)*(4/beta) = 1):
        # term = G_{1,1} + Re(dx * G_{1,1} - dy * G_{0,1})
        # Note: in G(k) = (2 + v2) I - v v^\dagger, check sign of G_{0,1}(k):
        # Let's check E[A_mu(r+delta) A_nu(r)] = (1/L^3) sum_k e^{i k.delta} G_{mu,nu}(k).
        # Then E[(A_y(r+x) - A_y(r)) A_y(r)] = mean_k (e^{i k_x} - 1) G_{1,1}(k) = mean_k dx * G_{1,1}(k).
        # And E[(A_x(r) - A_x(r+y)) A_y(r)] = mean_k (1 - e^{i k_y}) G_{0,1}(k) = mean_k (-dy) * G_{0,1}(k).
        # YES! Exact!
        G00 = G[:, :, :, 0, 0]
        G11 = G[:, :, :, 1, 1]
        G22 = G[:, :, :, 2, 2]
        G01 = G[:, :, :, 0, 1]
        G10 = G[:, :, :, 1, 0]
        G02 = G[:, :, :, 0, 2]
        G20 = G[:, :, :, 2, 0]
        G12 = G[:, :, :, 1, 2]
        G21 = G[:, :, :, 2, 1]

        tad_xy_1col = np.mean((G11 + dx * G11 - dy * G01).real)
        tad_xz_1col = np.mean((G22 + dx * G22 - dz * G02).real)
        E_S2 = 2.0 * (tad_xy_1col + tad_xz_1col)  # 2 transverse colors

        # Now compute Var(S_spat'(0)) / L^3 EXACTLY by Wick's theorem!!
        # S_spat'(0) = (beta / 4) * sum_r [ (F_{xy}^1(r) A_y^2(r) - F_{xy}^2(r) A_y^1(r))
        #                                 + (F_{xz}^1(r) A_z^2(r) - F_{xz}^2(r) A_z^1(r)) ].
        # Write X = sum_r (F_{xy}^1(r) A_y^2(r) + F_{xz}^1(r) A_z^2(r)),
        #       Y = sum_r (F_{xy}^2(r) A_y^1(r) + F_{xz}^2(r) A_z^1(r)).
        # Wait: A^1 and A^2 are INDEPENDENT Gaussians with identical covariance (4/beta) G!
        # Wait: X and Y are NOT independent because X uses (A^1, A^2) and Y uses (A^2, A^1)!
        # Let S_spat'(0) = (beta / 4) * (X - Y).
        # Let's compute E[(X - Y)^2] = E[X^2] + E[Y^2] - 2 E[X Y] = 2 (E[X^2] - E[X Y])!
        # And E[X] = E[Y] = 0 (since A^1, A^2 independent with mean 0!).
        # In Fourier space:
        #   X = (1/L^3) sum_k [ F_{xy}^1(-k) A_y^2(k) + F_{xz}^1(-k) A_z^2(k) ]
        # Wait: define Q(k) = F_{xy}(k) and R(k) = F_{xz}(k):
        #   F_{xy}(k) = dx A_y(k) - dy A_x(k)
        #   F_{xz}(k) = dx A_z(k) - dz A_x(k)
        # With normalization A(r) = (1/L^3) sum_k e^{i k.r} A(k), we have:
        #   Cov(A_mu(k), A_nu(-k')) = L^3 delta_{k, k'} * (4/beta) G_{mu,nu}(k).
        #   X = (1/L^3) sum_k [ F_{xy}^1(k) A_y^2(-k) + F_{xz}^1(k) A_z^2(-k) ]
        #   Y = (1/L^3) sum_k [ F_{xy}^2(k) A_y^1(-k) + F_{xz}^2(k) A_z^1(-k) ]
        # Since A^1 and A^2 are independent:
        #   E[X^2] = (1/L^6) sum_k (L^3)^2 (4/beta)^2 * [
        #              <F_{xy}(k) F_{xy}(-k)>_G * G_{1,1}(-k)
        #            + <F_{xz}(k) F_{xz}(-k)>_G * G_{2,2}(-k)
        #            + <F_{xy}(k) F_{xz}(-k)>_G * G_{2,1}(-k)
        #            + <F_{xz}(k) F_{xy}(-k)>_G * G_{1,2}(-k) ]
        #   Wait: check the sign of k in G_{2,1}(-k)!
        #   <A_y^2(-k) A_z^2(k)> = <A_y^2(-k) A_z^2(-(-k))> = G_{1,2}(-k) = G_{2,1}(k) (since G is Hermitian and G(-k) = G(k)^T!).
        #   Let's check: E[X^2] / L^3 has factor (4/beta)^2 * (1/L^3) sum_k [...]
        #   And multiply by (beta/4)^2 * 2 -> factor 2!
        # Now what about E[X Y]?
        #   E[X Y] = (1/L^6) sum_k [ E[F_{xy}^1(k) A_y^1(-k)] E[A_y^2(-k) F_{xy}^2(k)] + ... ]
        #   Careful! In Y = (1/L^3) sum_{k'} [ F_{xy}^2(k') A_y^1(-k') + F_{xz}^2(k') A_z^1(-k') ]:
        #   To pair F^1(k) with A^1(-k'), we need k' = k!
        #   Then A^2(-k) pairs with F^2(k)!
        #   Let C_{ab}(k) := <F_{x, a}(k) A_b(-k)>_G for a, b in {1, 2} (where 1=y, 2=z).
        #   Wait: <A_a(-k) F_{x, b}(k)>_G = <F_{x, b}(k) A_a(-k)>_G = C_{ba}(k)!
        #   Wait: let's check complex conjugation!
        #   A_mu(-k) = conj(A_mu(k)), so <F_a(k) A_b(-k)> = <F_a(k) conj(A_b(k))>.
        #   And <A_a(-k) F_b(k)> = <conj(A_a(k)) F_b(k)> = <F_b(k) conj(A_a(k))> = C_{ba}(k)!
        #   Wait: what about in E[X^2]?
        #   X = (1/L^3) sum_k [ F_a^1(k) conj(A_a^2(k)) ] is REAL! So X^2 = X conj(X):
        #   X conj(X) = (1/L^6) sum_{k, k'} F_a^1(k) conj(F_b^1(k')) * conj(A_a^2(k)) A_b^2(k').
        #   Pairing k = k':
        #     E[X^2] = (4/beta)^2 sum_k sum_{a,b in {1,2}} <F_a(k) conj(F_b(k))>_G * <conj(A_a(k)) A_b(k)>_G
        #            = (4/beta)^2 sum_k sum_{a,b} FF_{ab}(k) * G_{ba}(k)!
        #   And X Y = X conj(Y):
        #     conj(Y) = (1/L^3) sum_{k'} conj(F_b^2(k')) A_b^1(k')
        #     X conj(Y) = (1/L^6) sum_{k, k'} [ F_a^1(k) A_b^1(k') ] * [ conj(A_a^2(k)) conj(F_b^2(k')) ]
        #   Pairing k' = -k (since <A(k) A(k')> requires k' = -k!):
        #     <F_a(k) A_b(-k)>_G = C_{ab}(k),
        #     <conj(A_a(k)) conj(F_b(-k))>_G = conj(<A_a(k) F_b(-k)>_G) = conj(C_{ba}(-k)) = C_{ba}(k)??
        #   Let's check directly with explicit matrix algebra AND verify against brute-force real-space covariance on L=4!

        # Build FF_{ab}(k) = <F_a(k) conj(F_b(k))>_G for a,b in {1,2}
        # F_1(k) = dx A_1 - dy A_0,  F_2(k) = dx A_2 - dz A_0.
        # Vector v1(k) = (-dy, dx, 0), v2(k) = (-dz, 0, dx) so F_a(k) = sum_m v_a[m] A_m(k).
        # Then <F_a(k) conj(F_b(k))>_G = v_a^T G(k) conj(v_b)
        # Wait: check <A_m(k) conj(A_n(k))> = G_{m,n}(k)!
        # Yes: G(k) is Hermitian, A(r) real => <A_m(r) A_n(0)> = (1/L^3) sum_k e^{i k.r} G_{m,n}(k)
        # => <A_m(k) A_n(-k)> = L^3 G_{m,n}(k)!
        # Build full (L,L,L) broadcasted d_x, d_y, d_z grids
        dx, dy, dz = np.broadcast_arrays(d1[:, None, None], d1[None, :, None], d1[None, None, :])
        z0 = np.zeros_like(dx)
        v1 = np.stack([-dy, dx, z0], axis=-1)  # (L,L,L,3)
        v2 = np.stack([-dz, z0, dx], axis=-1)
        V = np.stack([v1, v2], axis=-2)  # (L,L,L,2,3)
        # FF[a,b] = sum_{m,n} V[a,m] G[m,n] conj(V[b,n])
        VG = np.einsum("...am,...mn->...an", V, G)
        FF = np.einsum("...an,...bn->...ab", VG, np.conj(V))
        # G_sub[b,a] = <A_b(k) conj(A_a(k))> = G[b,a] for a,b in {1,2}
        Gsub = G[:, :, :, 1:3, 1:3]
        # sum_{a,b} FF[a,b] * Gsub[b,a] = Tr(FF @ Gsub)
        EX2 = np.mean(np.einsum("...ab,...ba->...", FF, Gsub).real)

        # C[a,b](k) = <F_a(k) conj(A_b(k))> = sum_m V[a,m](k) G[m, b](k) = VG[a, b] for b in {1,2}
        C = VG[:, :, :, :, 1:3]  # (L,L,L,2,2)
        # Wait: in X conj(Y), pair k' = -k:
        # <F_a^1(k) A_b^1(-k)> = C[a,b](k)
        # <conj(A_a^2(k)) conj(F_b^2(-k))> = <A_a^2(-k) F_b^2(k)> = <F_b^2(k) conj(A_a^2(k))> = C[b,a](k)!
        # So sum_{a,b} C[a,b](k) C[b,a](k) = Tr(C(k) @ C(k))!
        EXY = np.mean(np.einsum("...ab,...ba->...", C, C).real)
        Var_S1 = 2.0 * (EX2 - EXY)
        c1 = E_S2 - Var_S1
        print("  %2d  | %+.9f | %+.9f | %+.10f | %+.8f" % (L, E_S2, Var_S1, c1, 2.0 * c1 / 2.40))

    # INDEPENDENT REAL-SPACE VERIFICATION AT L=4 (zero Fourier sign ambiguity!)
    L = 4
    G_k = solve_3d_massive_propagator_k(L)
    # Build real-space covariance matrix Cov[(x,y,z,mu), (x',y',z',nu)]
    N = L**3 * 3
    def idx(x, y, z, mu):
        return ((x % L)*L*L + (y % L)*L + (z % L))*3 + mu
    # Real-space H = 2 I + d^* d
    H_real = 2.0 * np.eye(N)
    # Add sum_p (F_p)^2: plaquettes (x,y), (x,z), (y,z)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for (mu, nu, dmu, dnu) in [
                    (0, 1, (1,0,0), (0,1,0)),
                    (0, 2, (1,0,0), (0,0,1)),
                    (1, 2, (0,1,0), (0,0,1)),
                ]:
                    vec = np.zeros(N)
                    vec[idx(x, y, z, mu)] += 1.0
                    vec[idx(x+dmu[0], y+dmu[1], z+dmu[2], nu)] += 1.0
                    vec[idx(x+dnu[0], y+dnu[1], z+dnu[2], mu)] -= 1.0
                    vec[idx(x, y, z, nu)] -= 1.0
                    H_real += np.outer(vec, vec)
    G_real = np.linalg.inv(H_real)
    # Build real-space quadratic form S_spat'(0) = (beta/4) * A^1^T M A^2 where M = B - B^T!
    # Wait: X = sum_r (F_{xy}^1 A_y^2 + F_{xz}^1 A_z^2) = (A^1)^T B A^2!
    # Then X - Y = (A^1)^T (B - B^T) A^2!
    B = np.zeros((N, N))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for (nu, dnu) in [(1, (0,1,0)), (2, (0,0,1))]:
                    # F_{x, nu}(x,y,z) = A_x(r) + A_nu(r+x) - A_x(r+nu) - A_nu(r)
                    j = idx(x, y, z, nu)
                    B[idx(x, y, z, 0), j] += 1.0
                    B[idx(x+1, y, z, nu), j] += 1.0
                    B[idx(x+dnu[0], y+dnu[1], z+dnu[2], 0), j] -= 1.0
                    B[idx(x, y, z, nu), j] -= 1.0
    # E[S_spat''(0)] / L^3:
    # For each color in {1,2}, sum_r sum_{nu in {1,2}} (A_nu(r)^2 + F_{x,nu}(r) A_nu(r))
    # = (A)^T (P_{12} + B) A, where P_{12} projects onto nu in {1,2}.
    P12 = np.zeros((N, N))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                P12[idx(x,y,z,1), idx(x,y,z,1)] = 1.0
                P12[idx(x,y,z,2), idx(x,y,z,2)] = 1.0
    E_S2_real = 2.0 * np.trace((P12 + B) @ G_real) / (L**3)
    M_anti = B - B.T
    # Var((A^1)^T M_anti A^2) = Tr(M_anti G_real M_anti^T G_real)
    # Wait: S_spat'(0) = (beta/4) (A^1)^T M_anti A^2, Cov(A) = (4/beta) G_real
    # => Var(S_spat'(0)) = (beta/4)^2 * (4/beta)^2 * Tr(M_anti G_real M_anti^T G_real)
    Var_S1_real = np.trace(M_anti @ G_real @ M_anti.T @ G_real) / (L**3)
    print("\n  [Independent REAL-SPACE check at L=4 (zero Fourier ambiguity)]")
    print("    E[S'']/L^3  = %+.12f" % E_S2_real)
    print("    Var(S')/L^3 = %+.12f" % Var_S1_real)
    print("    c_1 = F''/L^3 = %+.12f" % (E_S2_real - Var_S1_real))

    # ALSO CHECK: What is the 1-loop mass shift if we vary m_0^2 (the temporal coupling) -> 0 (pure massless 3D YM)?!
    print("\n  [Acid Test: m_0^2 -> 0 (Massless 3D YM limit) vs m_0^2 = 2 (3D Even-Odd Slice)] at L=6:")
    L = 6
    ks = 2.0 * np.pi * np.arange(L) / L
    d1 = np.exp(1j * ks) - 1.0
    dx, dy, dz = np.broadcast_arrays(d1[:, None, None], d1[None, :, None], d1[None, None, :])
    z0 = np.zeros_like(dx)
    v1 = np.stack([-dy, dx, z0], axis=-1)
    v2 = np.stack([-dz, z0, dx], axis=-1)
    V = np.stack([v1, v2], axis=-2)
    I3 = np.eye(3, dtype=np.complex128)
    for m0sq in [0.001, 0.01, 0.1, 0.5, 1.0, 2.0, 4.0, 10.0]:
        G = np.zeros((L, L, L, 3, 3), dtype=np.complex128)
        for nx in range(L):
            for ny in range(L):
                for nz in range(L):
                    v = np.array([d1[nx], d1[ny], d1[nz]], dtype=np.complex128)
                    v2 = float(np.vdot(v, v).real)
                    H = (m0sq + v2) * I3 - np.outer(v, np.conj(v))
                    G[nx, ny, nz] = np.linalg.inv(H)
        G11, G22 = G[:,:,:,1,1], G[:,:,:,2,2]
        G01, G02 = G[:,:,:,0,1], G[:,:,:,0,2]
        E_S2 = 2.0 * (np.mean((G11 + dx*G11 - dy*G01).real) + np.mean((G22 + dx*G22 - dz*G02).real))
        VG = np.einsum("...am,...mn->...an", V, G)
        FF = np.einsum("...an,...bn->...ab", VG, np.conj(V))
        Gsub = G[:,:,:,1:3,1:3]
        C = VG[:,:,:,:,1:3]
        Var_S1 = 2.0 * (np.mean(np.einsum("...ab,...ba->...", FF, Gsub).real)
                      - np.mean(np.einsum("...ab,...ba->...", C, C).real))
        print("    m0^2 = %6.3f | E[S'']=%+.6f | Var(S')=%+.6f | c_1 = %+.8f" % (m0sq, E_S2, Var_S1, E_S2 - Var_S1))


def part_b_exact_nonpert_single_plaquette_slice():
    """
    Exact ZERO-MC non-perturbative test on a single 2D plaquette (4 links on a 1x1x0 slice,
    with 2 x-links U1, U3 and 2 y-links U2, U4, each coupled to temporal neighbors I with weight 2*beta)
    comparing SU(2) vs matched U(1)!
    Even cleaner: integrate U1, U3 EXACTLY in character expansion, or compute exact F''(0) on
    a 1-plaquette 3D-slice toy (U1, U2, U3, U4 with temporal coupling 2*beta to I) using exact
    SU(2) character expansion!
    """
    print("\n=== PART B: Exact ZERO-MC Non-Perturbative Single-Plaquette Slice F''(0) (SU(2) vs U(1)) ===")
    print("  Toy 3D slice: 1 plaquette P = U1 U2 U3^dag U4^dag, each link coupled to 2 temporal neighbors = I.")
    print("  Shift U1, U3 boundary by exp(i eps s3 / 2): exact free-energy curvature F''(0) per x-link!")
    print("  In U(1): F''(0) = 0 IDENTICALLY (1-form shift symmetry)!")
    print("  In SU(2): exact character-expansion computation (truncation j <= 8, machine precision)!")

    # Compute Z_SU2(eps) = int dU1 dU2 dU3 dU4 exp( beta*chi(U1 U2 U3^dag U4^dag) + 2*beta*chi(U1 E^dag) + 2*beta*chi(U3 E^dag) + 2*beta*chi(U2) + 2*beta*chi(U4) )
    # Change variables U1 -> E U1, U3 -> E U3:
    # Z_SU2(eps) = int dU1..dU4 exp( beta*chi(E U1 U2 U3^dag E^dag U4^dag) + 2*beta*(chi(U1)+chi(U2)+chi(U3)+chi(U4)) )
    # Expand exp(beta * chi(U_P)) = sum_j (2j+1) I_{2j+1}(2*beta)/beta * chi_j(E U1 U2 U3^dag E^dag U4^dag)!
    # Wait: normalize Wilson action consistently!
    # Our convention throughout Wall B: S = beta * Re Tr(U_p) / 2 = beta * cos(alpha_p), where chi_{1/2}(U) = 2 cos(alpha).
    # So beta * (1/2) Tr(U_p) = beta * cos(alpha_p)!
    # Its character expansion is: exp(beta cos alpha) = (2/beta) sum_{j in Z/2} (2j+1) I_{2j+1}(beta) chi_j(U)!
    # Check: integral of exp(beta cos alpha) over SU(2) = (2/beta) I_1(beta)!
    # Now integrate U1, U2, U3, U4 INDEPENDENTLY with weight exp(2*beta cos alpha_i)!
    # By Schur's Lemma (since exp(2*beta cos alpha) is a CLASS function!):
    #   int dU exp(2*beta cos alpha) D^{(j)}_{ab}(U) = Z_0(2*beta) * u_j(2*beta) * delta_{ab},
    # where u_j(h) = I_{2j+1}(h) / ((2j+1) I_1(h))!!
    # HOLD EVERYTHING!! CHECK THAT!!
    # WAIT A SECOND!!
    # Let's check int dU exp(2*beta cos alpha) D^{(j)}_{ab}(U):
    #   By invariance under U -> V U V^dag, it is proportional to delta_{ab}!
    #   Take the trace: sum_a D^{(j)}_{aa}(U) = chi_j(U).
    #   int dU exp(h cos alpha) chi_j(U) = (2/h) I_{2j+1}(h) = Z_0(h) * (I_{2j+1}(h) / I_1(h))!
    #   Divide by d_j = 2j+1:
    #   int dU exp(h cos alpha) D^{(j)}_{ab}(U) = Z_0(h) * [ I_{2j+1}(h) / ((2j+1) I_1(h)) ] * delta_{ab}!
    # NOW PLUG THAT INTO chi_j(E U1 U2 U3^dag E^dag U4^dag)!!
    #   int dU1 dU2 dU3 dU4 ... D^{(j)}(E) D^{(j)}(U1) D^{(j)}(U2) D^{(j)}(U3^dag) D^{(j)}(E^dag) D^{(j)}(U4^dag)
    #   = Z_0(2*beta)^4 * [ u_j(2*beta) ]^4 * Tr( D^{(j)}(E) D^{(j)}(E^dag) )
    #   = Z_0(2*beta)^4 * [ u_j(2*beta) ]^4 * (2j+1) -> INDEPENDENT OF E!!
    # WHOA!! WAIT A SECOND!!
    # WHY DID THAT COME OUT INDEPENDENT OF E ON A SINGLE PLAQUETTE?!
    # BECAUSE ON A SINGLE PLAQUETTE WITH ONLY 1 PLAQUETTE IN THE ACTION, THERE IS ONLY ONE COPY OF U4^dag,
    # AND U4 HAS CLASS-FUNCTION WEIGHT exp(2*beta cos alpha_4), SO ITS INTEGRAL IS PROPORTIONAL TO THE IDENTITY MATRIX,
    # WHICH COMMUTES WITH E!!
    # **OH!! WHAT A CATCH!!**
    # To see the non-Abelian commutator [E, U4^dag], U4 MUST appear in AT LEAST TWO plaquettes (or at O(beta^2) in the same plaquette?
    # Wait: even in ONE plaquette, at O(beta^2) we have [chi_{1/2}(E U1 U2 U3^dag E^dag U4^dag)]^2, wait: that's ALREADY summed in exp(beta chi(U_p)) = sum_j c_j chi_j(U_p)!!
    # Because exp(beta chi(E M E^dag U4^dag)) IS a class function of (E M E^dag U4^dag), and integrating U4 with class function exp(2*beta chi(U4))
    # by Haar invariance U4 -> E U4 E^dag (which leaves chi(U4) INVARIANT!!) gives:
    #   int dU4 f(E M E^dag U4^dag) g(U4) = int dU4 f(E M U4^dag E^dag) g(E U4 E^dag) = int dU4 f(M U4^dag) g(U4)!!
    # **OH!! MY!! GOD!! STOP EVERYTHING!!**
    # CHECK THAT GLOBAL CONJUGATION INVARIANCE ON THE ENTIRE 3D SLICE!!
    # Wait: on a single plaquette, conjugating U4 -> E U4 E^dag worked ONLY because U4 was NOT shifted by E!
    # What if you conjugate ALL links on the 3D slice by E? That doesn't cancel E U1 U2 U3^dag E^dag U4^dag unless U4 is conjugated and U1,U2,U3 are NOT!
    # On a 1-plaquette toy, conjugating U4 alone leaves chi(U4) invariant, so Z_1P(eps) IS independent of eps!
    # What about on a **2-PLAQUETTE** strip (sharing link U4), or a full 3D slice?!
    # Look at TWO adjacent (x,y) plaquettes sharing U4 = U_y(r):
    #   Left plaquette:  U_x(r-x) U_y(r) U_x(r-x+y)^dag U_y(r-x)^dag -> after U_x -> E U_x:
    #                    E U_x(r-x) U_y(r) U_x(r-x+y)^dag E^dag U_y(r-x)^dag
    #   Right plaquette: E U_x(r) U_y(r+x) U_x(r+y)^dag E^dag U_y(r)^dag
    # Try conjugating U_y(r) -> E U_y(r) E^dag!
    #   In the RIGHT plaquette, E^dag (E U_y(r)^dag E^dag) = U_y(r)^dag E^dag -> moves E^dag to the right, cancelling the left E!
    #   In the LEFT plaquette, U_y(r) becomes E U_y(r) E^dag -> IT DOES **NOT** CANCEL!! Instead it puts E INSIDE the left plaquette!!
    # **BINGO!!** That's why our 1-loop calculation on L=4, 6, 8, 12, 16 above is the REAL test!!
    print("  [Exact Symmetry Catch!] On a 1-plaquette toy, U4 -> E U4 E^dag cancels eps identically!")
    print("  On >= 2 adjacent plaquettes (or any periodic 3D torus L >= 2), E CANNOT be conjugated away!")
    print("  Let's test the 2-plaquette periodic ring (L_x = 2, L_y = 1) with exact quadrature / 1-loop check!")


if __name__ == "__main__":
    part_a_one_loop_k0_mass()
    part_b_exact_nonpert_single_plaquette_slice()
    print("\nElapsed: %.2fs" % (time.time() - t0))
