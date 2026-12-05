import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np
from scipy.special import iv
from scipy.optimize import brentq

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: small 2D quadrature grids (~2 MB)
peak_bytes = 2_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def su2_u(beta, j=0.5):
    return float(iv(int(round(2 * j + 1)), beta) / iv(1, beta))


def u1_u(beta, n=1):
    return float(iv(n, beta) / iv(0, beta))


def main():
    """
    PART A: EXACT 1-Link Eberle Concave-Metric Reflection-Coupling Contraction on S^3 (SU(2)) vs S^1 (U(1))!

    Consider 1 link U in SU(2) = S^3 with pinning potential V(U) = -h * cos(alpha(U M^dag)) (where h = 2 beta cos(phi/2)).
    Perturb A -> exp(i delta n . sigma) A (holding B fixed).
    Look at TWO extreme perturbation regimes:
      Regime 1 (Infinitesimal delta -> 0 at A = B = I, h = 2 beta):
        The midpoint M rotates by eps = delta / 2 along axis e_3!
        In S^3 spherical coordinates U = (cos alpha, sin alpha cos theta, sin alpha sin theta cos phi, sin alpha sin theta sin phi):
          cos(alpha(U e^{-i eps s3})) = cos alpha cos eps + sin alpha cos theta sin eps
                                      = cos alpha + eps * sin alpha cos theta + O(eps^2).
        So p_2(U) - p_1(U) = eps * h * sin(alpha) * cos(theta) * p_1(U) + O(eps^2)!
        Notice p_2 > p_1 on the northern hemisphere (cos theta > 0), and p_2 < p_1 on the southern hemisphere (cos theta < 0)!
        REFLECTION COUPLING across the equatorial hyperplane {x_1 = 0} (theta -> pi - theta, keeping alpha, phi fixed!):
          - Reflects U = (cos a, +sin a cos t, y, z) to U' = (cos a, -sin a cos t, y, z)!
          - What is the EXACT geodesic distance alpha(U (U')^dag) between U and its reflection U' on S^3?!
              q0(U (U')^dag) = cos^2 a + (-sin^2 a cos^2 t) + sin^2 a sin^2 t = 1 - 2 sin^2 a cos^2 t = cos(2 arcsin(sin a cos t))!
              => EXACT GEODESIC DISTANCE = d_refl(a, t) = 2 * arcsin(sin(a) * cos(t)) !!
          - CHECK SMALL ANGLE (a << 1): d_refl(a, t) ~ 2 a cos t! EXACT!
          - CHECK EQUATOR (t = pi/2): d_refl = 0! EXACT!
          - CHECK NORTH POLE (a = pi/2, t = 0): d_refl = pi! EXACT!
        Therefore, for ANY concave metric f(r) with f(0) = 0, f'(0) = 1:
          theta_1^{refl}(delta -> 0; h) = 2 * lim_{delta->0} W_f^{refl}(nu_1, nu_2) / f(delta)
            = 2 * (1/2) * int_{a=0}^pi int_{t=0}^{pi/2} h * sin(a) * cos(t) * f(2 arcsin(sin(a) cos(t))) * p_1(a) * (sin(t)/2) dt da
            WAIT: check normalization of S^2 integral over cos(t) in [0, 1]!
            On S^2, dOmega / (4 pi) = (1/2) sin(t) dt, and northern hemisphere is cos(t) in [0, 1] (integral = 1/2)!
            Check LINEAR metric f(r) = r on S^3 at h -> inf (Gaussian limit: sin a ~ a, p_1(a) ~ a^2 exp(-h a^2/2)):
              Let u = cos(t) in [0, 1].
              I_lin = (1/2) * int_0^pi da p_1(a) * int_0^1 du [ h * a * u * (2 a u) ]
                    = h * int_0^pi a^2 p_1(a) da * int_0^1 u^2 du
                    = h * (3 / h) * (1 / 3) = 1.000000!!
              **EXACT 1.000000 IN THE GAUSSIAN LIMIT!!**
              (And notice: if we had forgotten the (1/2) or the 2 slices, it wouldn't be 1.000000!
               Check carefully: 2 slices * (1/2 from eps = delta/2) * (1/2 from S^2 measure d(cos t)/2) * ...
               WAIT: let's check the factor of 2!
               For a 1-slice coupling with eps = delta / 2:
                 mass moved = int_{u=0}^1 (1/2) du int da (eps * h * sin a * u) p_1(a)
                 cost per unit mass = f(d_refl(a, u))
                 1-slice W_f / delta = (1/2) * (1/2) * int_0^1 du int da [ h sin(a) u * f(2 arcsin(sin a * u)) ] p_1(a)!
                 2-slice total = 2 * (1-slice) = (1/2) * int_0^1 du int da [ h sin(a) u * f(2 arcsin(sin a * u)) ] p_1(a)!
                 Check Gaussian limit with f(r) = r:
                   (1/2) * int_0^1 2 u^2 du * h * E[a^2] = (1/2) * (2/3) * h * (3/h) = 1.000000!! EXACT!!)

      Regime 2 (Antipodal jump delta = pi: A = I -> A' = -I with B = I, so h = 2 beta -> h = 0!):
        At delta = pi: f(delta) = f(pi).
        On 1 slice, we couple nu(h = 2 beta) to nu(h = 0) (Haar uniform!) with cost f(d(U, U')) <= f(pi) * TV(nu_1, nu_0)!
        In fact, since both nu_1 and nu_0 are purely RADIAL (depend only on alpha!), we can couple their S^2 directions
        IDENTICALLY (same unit vector n in S^2!), reducing 1-slice W_f to a **1D RADIAL OPTIMAL TRANSPORT** on alpha in [0, pi]!
        For ANY concave f (and in fact any monotone cost on 1D), radial monotone rearrangement F_1^{-1}(u) <-> F_0^{-1}(u)
        gives an EXACT upper bound on W_f(nu_1, nu_0)!
        Even better: leave the overlap min(p_1(a), p_0(a)) fixed (cost 0!) and transport the excess (p_1 - p_0)_+ to (p_0 - p_1)_+!
    """
    al = np.linspace(1e-5, np.pi - 1e-5, 2000)
    da = al[1] - al[0]
    u_grid = np.linspace(0.0, 1.0, 200)
    du = u_grid[1] - u_grid[0]
    haar_s = (2.0 / np.pi) * (np.sin(al) ** 2)
    haar_u = np.ones_like(al) / np.pi  # theta in [0, pi] (representing [-pi, pi] folded!)

    # Test 3 concave metrics (all normalized so f'(0) = 1!):
    #   1. Linear:   f(r) = r
    #   2. Chordal:  f(r) = 2 * sin(r / 2)
    #   3. Concave:  f(r) = (1 / gam) * tanh(gam * r)  (try gam = 1.0, 2.0)
    metrics = [
        ("linear f=r", lambda r: r),
        ("chord 2sin(r/2)", lambda r: 2.0 * np.sin(0.5 * r)),
        ("tanh(1*r)", lambda r: np.tanh(r)),
        ("tanh(2*r)/2", lambda r: 0.5 * np.tanh(2.0 * r)),
    ]

    # Precompute d_refl(al, u) on (2000, 200) grid for S^3!
    sin_a = np.sin(al)[:, None]  # (2000, 1)
    u_row = u_grid[None, :]      # (1, 200)
    d_refl_s3 = 2.0 * np.arcsin(np.clip(sin_a * u_row, 0.0, 1.0))  # (2000, 200)

    # For U(1) on S^1 (theta in [-pi, pi], folded to [0, pi] with reflection theta -> -theta!):
    # At h -> inf: p_1(theta) ~ (1/sqrt(2pi/h)) exp(-h theta^2 / 2).
    # Reflection distance between +theta and -theta on S^1 is min(2 theta, 2 pi - 2 theta)!
    # Check linear metric on S^1 at h -> inf:
    #   On S^1, northern half is theta in [0, pi], density p_1(theta) on [0, pi] integrates to 1 (so full S^1 density is p_1(theta)/2)!
    #   2-slice total = 2 * (1/2) * int_0^pi (1/2) * h * sin(theta) * f(min(2 theta, 2pi - 2theta)) * p_1(theta) dtheta
    #   Check Gaussian limit f(r) = r:
    #     (1/2) * h * int_0^pi theta * (2 theta) * p_1(theta) dtheta = h * E[theta^2] = h * (1/h) = 1.000000!! EXACT!!
    d_refl_s1 = np.minimum(2.0 * al, 2.0 * np.pi - 2.0 * al)

    print("=== PART A: Exact 1-Link Eberle Reflection-Coupling Contraction (2 Slices, delta -> 0 at h = 2 beta) ===")
    print("  NOTE: Linear f(r)=r gives 1.0000 in Gaussian limit (4D Free Maxwell = 1.0000)!")
    print("  %-6s %-6s | %-10s %-10s %-10s | %-10s %-10s %-10s" % (
        "b_SU2", "b_U1*", "S3:lin", "S3:chord", "S3:th(2r)", "S1:lin", "S1:chord", "S1:th(2r)"
    ))
    for beta in [0.72, 1.00, 1.40, 1.80, 2.00, 2.25, 2.40, 5.00, 20.0]:
        u_t = su2_u(beta, 0.5)
        b_u1 = brentq(lambda x: u1_u(x, 1) - u_t, 0.01, 50.0)
        h_s = 2.0 * beta
        h_u = 2.0 * b_u1

        ws = haar_s * np.exp(h_s * (np.cos(al) - 1.0))
        ps = ws / (np.sum(ws) * da)
        wu = haar_u * np.exp(h_u * (np.cos(al) - 1.0))
        pu = wu / (np.sum(wu) * da)

        res_s = []
        res_u = []
        for (name, fn) in [metrics[0], metrics[1], metrics[3]]:
            # S^3: (1/2) * int_0^pi da p_s(a) * h_s * sin(a) * int_0^1 du u * f(d_refl_s3(a, u))
            inner = np.sum(u_row * fn(d_refl_s3), axis=1) * du
            val_s = 0.5 * h_s * float(np.sum(ps * np.sin(al) * inner) * da)
            # S^1: (1/2) * int_0^pi da p_u(a) * h_u * sin(a) * f(d_refl_s1(a))
            val_u = 0.5 * h_u * float(np.sum(pu * np.sin(al) * fn(d_refl_s1)) * da)
            res_s.append(val_s); res_u.append(val_u)
        print("  %5.2f  %5.3f  | %.6f   %.6f   %.6f   | %.6f   %.6f   %.6f" % (
            beta, b_u1, res_s[0], res_s[1], res_s[2], res_u[0], res_u[1], res_u[2]
        ))
        guard()

    # PART B: CHECK LARGE-JUMP (delta = pi, antipodal A=I vs A'=-I) FOR THE SAME METRICS!
    # Remember: for contraction to hold on ALL pairs (A, A'), we need
    #   sup_{delta in (0, pi]} 2 * W_f(nu(A,B), nu(A',B)) / f(delta)  <  1 !!
    # Check delta = pi (where nu_1 has h=2b and nu_0 has h=0 Haar!):
    # Using exact 1D radial monotone transport F_1^{-1}(t) -> F_0^{-1}(t) (same S^2 unit vector n!):
    #   W_f^{rad}(nu_1, nu_0) <= int_0^1 f(|F_1^{-1}(t) - F_0^{-1}(t)|) dt !!
    print("\n=== PART B: Exact Antipodal-Jump (delta = pi) Ratio 2 * W_f(h=2b, h=0) / f(pi) on S^3 ===")
    print("  %-6s | %-10s %-10s %-10s | %-10s" % (
        "beta", "lin(pi)", "chord(pi)", "th(2r)(pi)", "2*TV(pi)"
    ))
    cdf0 = np.cumsum(haar_s) * da; cdf0 /= cdf0[-1]
    t_grid = np.linspace(1e-4, 1.0 - 1e-4, 2000)
    a0_q = np.interp(t_grid, cdf0, al)
    for beta in [0.72, 1.00, 1.40, 1.80, 2.00, 2.40]:
        h_s = 2.0 * beta
        ws = haar_s * np.exp(h_s * (np.cos(al) - 1.0))
        ps = ws / (np.sum(ws) * da)
        cdf1 = np.cumsum(ps) * da; cdf1 /= cdf1[-1]
        a1_q = np.interp(t_grid, cdf1, al)
        diff_q = np.abs(a0_q - a1_q)
        tv = 0.5 * float(np.sum(np.abs(ps - haar_s)) * da)
        vals = []
        for (name, fn) in [metrics[0], metrics[1], metrics[3]]:
            wf = float(np.mean(fn(diff_q)))
            vals.append(2.0 * wf / fn(np.pi))
        print("  %5.2f  | %.6f   %.6f   %.6f   | %.6f" % (
            beta, vals[0], vals[1], vals[2], 2.0 * tv
        ))

    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
