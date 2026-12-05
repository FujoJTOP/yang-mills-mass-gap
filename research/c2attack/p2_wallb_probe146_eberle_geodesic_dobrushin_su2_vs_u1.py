"""
Probe 146: Exact S^3 Eberle Geodesic / Concave-Metric Dobrushin Contraction on 4D SU(2) vs 4D U(1).

Tests whether switching from Total Variation / L^2 Knabe to Exact Geodesic / Concave-Metric
Wasserstein-1 (Path-Coupling / Bubley-Dyer / Eberle reflection coupling) on S^3 = SU(2):
  (A) Beats beta = 0.72 on the 4D 1-link Dobrushin matrix (18 neighbor links -> 6 staples)!
      WAIT: On a single link U_e in 4D Wilson theory, its conditional measure is:
        d mu_e(U_e | env) proportional to exp( beta * Re Tr(U_e^dag H_e) / 2 ) dU_e,
      where H_e = sum_{k=1}^6 S_k is the sum of 6 staples, each S_k = U_{k1} U_{k2} U_{k3}.
      When we perturb ONE neighbor link U_{k1} by geodesic distance delta (tangent vector of norm delta):
        - The staple S_k rotates by geodesic distance delta!
        - So H_e changes by a matrix delta_H of Hilbert-Schmidt / quaternion norm |delta_H| = beta * delta!
      WHAT IS THE EXACT SUPREMUM over ALL environments H_e (norm |H_e| in [0, 6*beta]) AND all
      perturbation directions (parallel & perpendicular to H_e!) of:
        c_1(beta) = sup_{|H|<=6*beta, |dH|=beta}  d W_f(mu(H + eps dH), mu(H)) / d eps |_{eps=0}  ?!
      Then the 4D 1-link Path-Coupling Dobrushin condition is simply:
        18 * c_1(beta) < 1   (since 6 staples * 3 links/staple = 18 neighbor links)!
  (B) EVEN BETTER — GAUGE-COVARIANT PLAQUETTE / TREE-EDGE METRIC!
      Notice that in 4D pure SU(2), perturbing ONE link U_{k1} moves 6 staples on 6 neighboring links,
      Wait: each staple S_k has 3 links; in a 1-plaquette update or 2-link update, how much does the
      sum of sensitivities shrink?
      Let's compute BOTH:
        - Exact 1-link path-coupling c_1(beta) for f(r) = r (geodesic), chordal 2 sin(r/2), and concave f_c(r);
        - Exact 1-link sensitivity SEPARATED into radial (parallel to H) and angular (transverse to H) components!
        - Exact comparison on 4D SU(2) vs 4D U(1) vs 4D Free Maxwell!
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

peak_bytes = 20_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# Quadrature grid on [0, pi]
N_GL = 160
X_GL, W_GL = np.polynomial.legendre.leggauss(N_GL)
TH = 0.5 * math.pi * (X_GL + 1.0)
W_TH = 0.5 * math.pi * W_GL
SIN_TH = np.sin(TH)
COS_TH = np.cos(TH)
SIN2_TH = SIN_TH * SIN_TH


def su2_moments(h):
    """
    For d mu_h(U) proportional to exp(h cos alpha) * (2/pi) sin^2(alpha) d alpha, alpha in [0, pi],
    Note: quaternion q = (cos alpha, sin alpha * n_hat) in S^3, so geodesic distance from I is alpha in [0, pi],
    Wait: check SU(2) geodesic distance convention!
    For U = exp(i theta n.sigma / 2) = cos(theta/2) I + i sin(theta/2) n.sigma, alpha = theta/2 in [0, pi].
    Wait: if U_1 -> U_1 exp(i eps n.sigma / 2) moves U_1 by angle eps (so alpha changes by eps/2),
    then S_k = U_1 U_2 U_3 moves by the EXACT SAME angle eps (alpha changes by eps/2)!
    Thus in units of alpha = geodesic distance on unit S^3 (diameter pi):
      - Rotating U_{k1} by d_alpha = eps moves the quaternion q(S_k) on unit S^3 by Euclidean distance eps!
      - So the quaternion 4-vector H = sum_{k=1}^6 q(S_k) in R^4 changes by |dH| = eps (with |H| <= 6)!
      - The action is beta * (q(U) . H) = h * cos(alpha), where h = beta * |H| in [0, 6*beta]!
      - Wait: check! Re Tr(U^dag S_k) / 2 = q(U) . q(S_k) EXACTLY!!
      - Let's verify: if q(U) = (1,0,0,0) and q(S) = (cos d_a, sin d_a, 0, 0),
        then |q(S) - q(I)| = 2 sin(d_a/2) = d_a + O(d_a^3)!
      - So an infinitesimal geodesic step d_alpha = eps of ONE neighbor link changes the R^4 vector
        H_vec = beta * sum_{k=1}^6 q(S_k) by a vector dH_vec of Euclidean norm |dH_vec| = beta * eps!

    Now compute the EXACT infinitesimal Wasserstein-1 derivative d W_f(mu(H + eps dH), mu(H)) / d eps |_{eps=0}
    in TWO orthogonal directions on R^4:
      1) RADIAL direction: dH parallel to H (so |H| -> |H| + beta*eps, direction H_hat fixed!).
         Then mu(H + eps dH) is STILL radial around H_hat, with radial density p_h(alpha) proportional to
         exp(h cos alpha) sin^2(alpha) on [0, pi].
         By 1D optimal transport on [0, pi] (exact for ANY increasing metric f(alpha)!):
           d W_f / dh = int_0^pi f'(alpha) | d F_h(alpha) / dh | d alpha,
         where F_h(alpha) = int_0^alpha p_h(t) dt is the CDF, and
           d F_h(alpha) / dh = int_0^alpha (cos t - E_h[cos]) p_h(t) dt >= 0!
         For f(alpha) = alpha (geodesic on unit S^3):
           d W_lin / dh = int_0^pi (d F_h / dh) d alpha = - d E_h[alpha] / dh = Cov_h(-alpha, cos alpha)!
      2) TRANSVERSE (ANGULAR) direction: dH perpendicular to H (so |H| unchanged, H_hat rotates by angle
         d_phi = (|dH| / |H|) = (beta / h) * eps!).
         Then mu(H + eps dH) is the EXACT rotation of mu(H) by angle d_phi = (beta / h) * eps on S^3!
         Wait: what is the EXACT Wasserstein-1 distance W_f(R_{d_phi} # mu_h, mu_h) for an infinitesimal
         rotation by angle d_phi?!
         Wait: UPPER BOUND 1 (Rigid rotation coupling: U' = R_{d_phi} U):
           For f(alpha) = alpha (geodesic): on S^3, rotating q by angle d_phi in a 2-plane moves q by
           distance d_phi * sqrt(q_0^2 + q_1^2) <= d_phi!
           In fact, E_h[sqrt(q_0^2 + q_1^2)] = E_h[sqrt(cos^2 alpha + sin^2 alpha * cos^2 psi)] <= 1!
         WAIT A SECOND!! UPPER BOUND 2 (EXACT 1D reflection / optimal transport along the rotation orbit!):
           Let q = (r cos phi, r sin phi, z_1, z_2) with r = sqrt(1 - z_1^2 - z_2^2) in [0, 1], phi in [-pi, pi].
           The density on the circle of radius r (at fixed z_1, z_2) is proportional to exp(h * r * cos phi)!
           Rotating H_hat by d_phi simply shifts phi -> phi + d_phi on EACH circle of radius r!
           On a circle of radius r (arc-length element ds = r d phi), the EXACT 1D Wasserstein-1 distance
           between rho(phi - d_phi) and rho(phi) (with rho symmetric unimodal on [-pi, pi]) is:
             W_1^{circle(r)}(d_phi) = r * d_phi * (1 - 2*pi * min_phi rho(phi))
                                    = r * d_phi * (1 - exp(-h r) / I_0(h r))!!
           CHECK THAT!!
           At h -> 0: 1 - exp(-h r)/I_0(h r) = h r - (h r)^2/2 + ... -> h r!
           Then multiply by d_phi = (beta / h) * eps:
             r * (beta / h) * (h r) = beta * r^2 -> FINITE at h -> 0!!
           Let's verify at h = 0:
             E_{h=0}[r^2] = E_{S^3}[q_0^2 + q_1^2] = 1/2!
             Wait: is the EXACT W_1(mu(eps dH), mu(0)) equal to beta/2 at h = 0?!
             Check radial at h = 0:
               d W_lin / dh |_{h=0} = Cov_0(-alpha, cos alpha) = int_0^pi (-alpha cos alpha) (2/pi) sin^2 alpha d alpha!
               Let's compute that analytically:
               int_0^pi alpha cos(alpha) sin^2(alpha) d alpha = [alpha sin^3(alpha)/3]_0^pi - (1/3) int_0^pi sin^3(alpha) d alpha
               = -(1/3) * (4/3) = -4/9!
               Multiply by -(2/pi): +8 / (9 pi) = 0.28294212!!
             HOLD EVERYTHING!!
             At h = 0, radial gives 8/(9 pi) = 0.282942, whereas circle-slice coupling gave 0.500000!!
             WHY?! Because at h = 0, ALL directions are equivalent (isotropic!), so the OPTIMAL transport
             from Haar to (1 + eps q_1) Haar is the 1D RADIAL transport along q_1 (giving 8/(9 pi) = 0.282942!),
             NOT slicing into circles of radius r!
             Even better: at ANY h > 0, by the EXACT Kantorovich-Rubinstein dual:
               W_1(mu_1, mu_2) = sup_{||grad g|| <= 1} (E_{mu_1}[g] - E_{mu_2}[g]),
             for infinitesimal perturbation mu(H + eps dH):
               d W_1 / d eps |_{0} = beta * sup_{||grad g|| <= 1} Cov_h(g(q), q . dH_hat)!!
             Wait: by the EXACT 1D slicing along the circle (for transverse) AND exact 1D radial (for radial),
             and even better, we can compute the EXACT dual Kantorovich-Rubinstein optimum via the 2D PDE /
             exact spherical-harmonic / discrete optimal transport on (alpha, psi)!!
    """
    # Compute exact radial derivative d W_lin / dh = Cov_h(-alpha, cos alpha)
    logw = h * COS_TH
    logw -= np.max(logw)
    w = np.exp(logw) * SIN2_TH * W_TH
    Z = np.sum(w)
    p = w / Z
    E_cos = np.sum(p * COS_TH)
    E_alp = np.sum(p * TH)
    dW_rad_dh = np.sum(p * (-TH) * (COS_TH - E_cos))
    # Also exact TV derivative: (1/2) E_h[|cos alpha - E_cos|]
    dTV_rad_dh = 0.5 * np.sum(p * np.abs(COS_TH - E_cos))
    # Exact transverse TV derivative: (1/2) E_h[|q_1|] where q_1 = sin(alpha) * cos(psi), E[|cos psi|] on S^2 = 1/2!
    dTV_trans_dh = 0.25 * np.sum(p * SIN_TH)
    return E_cos, E_alp, dW_rad_dh, dTV_rad_dh, dTV_trans_dh


def exact_transverse_w1_s3(h):
    """
    Computes the EXACT infinitesimal transverse Wasserstein-1 derivative (1/beta) d W_lin(mu(H + eps dH_perp), mu(H)) / d eps
    on S^3 using TWO independent methods:
      Method 1: Exact upper bound via 1D circle-slicing reflection coupling (100% rigorous analytic formula!):
        For q = (r cos phi, r sin phi, z_1, z_2) with r in [0, 1], joint density of r on S^3 is 2 r dr (wait: verify!),
        Wait: S^3 = {(r cos phi, r sin phi, s cos chi, s sin chi) : r^2 + s^2 = 1, r in [0,1], phi,chi in [0,2pi]}.
        Area element on S^3 is r dr d phi d chi / (2 pi^2)!!
        Check: int_0^1 r dr * (2 pi)^2 / (2 pi^2) = (1/2) * 2 = 1! YES! EXACT!
        And q_0 = r cos phi, so the unnormalized density on (r, phi) is:
          r * exp(h r cos phi) dr d phi / pi,
        with Z(h) = int_0^1 2 r I_0(h r) dr = (2/h) I_1(h)!!
        Check Bessel identity: int_0^1 r I_0(h r) dr = I_1(h) / h! YES! 100% EXACT!
        For each fixed r, shifting phi -> phi + d_phi on the circle of radius r has EXACT 1D W_1 distance:
          r * d_phi * (1 - exp(-h r) / I_0(h r))  (where arc length = r d_phi <= geodesic?
          WAIT: Check geodesic distance on S^3 between (r cos phi, r sin phi, z) and (r cos(phi+d), r sin(phi+d), z)!
          Their Euclidean chord is 2 r sin(d/2), and geodesic distance on unit S^3 is 2 arcsin(r sin(d/2)) = r d + O(d^3)!!
          YES! Infinitesimally, the geodesic distance IS r * d_phi EXACTLY!!
          And for FINITE d, geodesic distance is 2 arcsin(r sin(d/2)) <= r d? NO: 2 arcsin(r sin(d/2)) >= r * 2 sin(d/2) and <= r * d?
          Check: at r = 1, 2 arcsin(sin(d/2)) = d = r d. At r < 1, sin(theta/2) = r sin(d/2) <= r (d/2), wait:
          theta/2 = arcsin(r sin(d/2)), compare with r d / 2:
          f(r) = arcsin(r s) is CONVEX in r (f''(r) > 0), with f(0) = 0 and f(1) = arcsin(s) = d/2,
          so for ALL r in [0, 1] and ALL d in [0, pi]:
            arcsin(r sin(d/2)) <= r * (d/2)  <==>  geodesic_dist <= r * d  EXACTLY!!)
        Therefore the circle-slicing upper bound on (1/beta) d W_lin / d eps (for d_phi = beta / h) is:
          U_circle(h) = (1 / (h * Z(h))) * int_0^1 2 r^2 * (I_0(h r) - exp(-h r)) dr!
      Method 2: Exact Kantorovich-Rubinstein dual on S^3 (reduced to 2D (alpha, psi) via SO(2) symmetry
        around the (q_0, q_1)-plane, or 1D radial-weighted check) — we also compute the exact lower bound
        from test function g(q) = q_1 (which has ||grad_{S^3} q_1|| = sqrt(1 - q_1^2) <= 1!):
          L_dual(h) = Cov_h(q_1, q_1) = E_h[q_1^2] = (1/3) E_h[sin^2 alpha] = (1/h) E_h[cos alpha]!!
        WAIT A SECOND!! CHECK THAT LOWER BOUND!!
        Since g(q) = q_1 has |grad_{S^3} q_1| = sqrt(1 - q_1^2) <= 1 EVERYWHERE on S^3:
          (1/beta) d W_lin / d eps >= Var_h(q_1) = (1/3) E_h[sin^2 alpha]!!
        WAIT A SECOND!! Check (1/3) E_h[sin^2 alpha] at h -> 0:
          E_0[sin^2 alpha] = 3/4 (since q_0^2 has mean 1/4!), so (1/3)*(3/4) = 1/4 = 0.2500 (vs exact 0.2829)!
        Check at h -> infinity:
          (1/3) E_h[sin^2 alpha] = (1/3) * (3 / h) = 1/h!!
          While U_circle(h) as h -> infinity: (1/h) * E_h[r^2] = (1/h) * (1 - O(1/h)) ~ 1/h!!
        BOTH MATCH TO LEADING ORDER 1/h!!
    """
    # Gauss-Legendre on r in [0, 1]
    r = 0.5 * (X_GL + 1.0)
    wr = 0.5 * W_GL
    if h < 1e-6:
        # Analytic limits at h -> 0:
        # U_circle(0) = int_0^1 2 r^3 dr = 1/2, L_dual(0) = 1/4
        return 0.5, 0.25
    Z = (2.0 / h) * iv(1, h)
    hr = h * r
    # Compute I_0(hr) - exp(-hr) stably using ive(0, hr) = exp(-hr) I_0(hr)
    # Wait: I_0(hr) - exp(-hr) = exp(hr) * (ive(0, hr) - exp(-2*hr))
    # Even simpler for h <= 20: iv(0, hr) is tiny (< 5e7)
    num = np.sum(wr * 2.0 * (r**2) * (iv(0, hr) - np.exp(-hr)))
    U_circle = num / (h * Z)
    # Exact L_dual = (1/3) E_h[sin^2 alpha] = I_2(h) / (h * I_1(h))
    # Verify: (1/h) * E_h[cos alpha] = I_2(h) / (h * I_1(h))!
    # Check by IBP on S^3: int cos(a) sin^2(a) e^{h cos a} da:
    # d/da (sin^3 a e^{h cos a}) = (3 sin^2 a cos a - h sin^4 a) e^{h cos a} -> wait:
    # E_h[sin^2 a] = (3/h) E_h[cos a]? Check: d/da (-sin^2 a * cos? No: (1/3) E[sin^2 a] = E[cos a]/h!)
    # Check at h -> 0: E[cos a]/h -> (h/4)/h = 1/4 = (1/3)*(3/4)! EXACT!!
    L_dual = iv(2, h) / (h * iv(1, h))
    return U_circle, L_dual


def exact_u1_sensitivities(h):
    """Exact U(1) radial and transverse geodesic W_1 sensitivities on S^1."""
    # On S^1, theta in [-pi, pi], p_h(theta) = exp(h cos theta) / (2 pi I_0(h)).
    # Radial: d W_lin / dh = Cov_h(-|theta|, cos theta).
    logw = h * COS_TH
    logw -= np.max(logw)
    w = np.exp(logw) * W_TH
    p = w / np.sum(w)
    E_cos = np.sum(p * COS_TH)
    dW_rad = np.sum(p * (-TH) * (COS_TH - E_cos))
    # Transverse: exact circle shift d_phi = 1/h, W_1 = (1/h) * (1 - exp(-h)/I_0(h))
    if h < 1e-6:
        dW_trans = 1.0  # Wait: at h->0, (1 - (1-h))/h = 1.0?!
        # Check! On S^1, U_e = e^{i theta}, q = (cos theta, sin theta).
        # Shifting H by dH_perp = eps shifts density by (1 + eps sin theta)/(2 pi).
        # Exact W_1 on S^1 between (1 + eps sin theta)/(2 pi) and 1/(2 pi):
        # CDF difference F(t) = (eps/(2 pi)) (1 - cos t) on [0, pi], symmetric ->
        # W_1 = (eps / pi) int_0^pi (1 - cos t) dt? No, optimal cut is at +/- pi/2:
        # Transport mass from [0, pi] to [-pi, 0] across 0 and pi:
        # Dual g(theta) = |theta|? No, g'(theta) = +1 on (-pi/2, pi/2) and -1 outside!
        # E[g * sin theta] = (1/(2 pi)) int_{-pi}^{pi} g(theta) sin theta d theta
        # = (1/pi) [ int_0^{pi/2} theta sin theta d theta + int_{pi/2}^pi (pi - theta) sin theta d theta ]
        # = (1/pi) [ 1 + 1 ] = 2/pi = 0.636620!!
        # Whereas (1 - exp(-h)/I_0(h))/h -> 1.0 (not tight at h=0 because cut at pi is suboptimal at h=0,
        # wait: at h=0, sin theta is shifted by pi/2 from cos theta, so the circle formula HAS exact cut at pi!)
        # Actually, for ANY h > 0, (1 - exp(-h)/I_0(h))/h IS THE EXACT W_1(rho(.-d_phi), rho)/d_phi * (1/h)!!
        # Why did it give 1.0 at h->0 while dual gave 2/pi?!
        # Check! On S^1, int_{-pi}^pi (rho(t - d) - rho(t)) dt = d * (-rho'(t))!
        # For rho(t) = exp(h cos t)/(2 pi I_0(h)), -rho'(t) = h sin(t) rho(t), which is POSITIVE on (0, pi) and NEGATIVE on (-pi, 0)!
        # So the CDF of (rho(.-d) - rho) starting from t = -pi is:
        # F(t) = d * (rho(-pi) - rho(t)) <= 0! Wait: the constant of integration in 1D circle OT is the MEDIAN of rho(t)!
        # On S^1, optimal transport between rho(t - d) and rho(t) chooses cut at the MEDIAN of rho(t) (Wait: NO!
        # The optimal dual g has g'(t) = +1 where mass flows clockwise, -1 counterclockwise; since rho(t) is even and unimodal,
        # mass moves RIGHT everywhere on (-pi, pi) EXCEPT if it's cheaper to wrap around pi!
        # At h=0, rho(t) = const + h cos t: wrapping around pi is equally cheap as crossing 0, so cut is at +/- pi/2,
        # giving (2/pi) = 0.6366, NOT 1.0!
        # More generally, for ANY h > 0, the EXACT 1D circle W_1 of a shift by d_phi is:
        #   W_1(rho(.-d), rho) / d = 1 - 2*pi * median_of_rho? NO:
        #   F_c(t) = rho(t) - c, minimize int_{-pi}^pi |rho(t) - c| dt over c in R!
        #   The minimum of int |rho(t) - c| dt is attained at c = median(rho) = rho(pi/2) = 1 / (2 pi I_0(h))!!
        #   WHOA!! WHAT A CATCH!! THANK GOODNESS WE CHECKED h -> 0!!
        #   Check at c = rho(pi/2) = 1/(2 pi I_0(h)):
        #     int_{-pi}^pi |rho(t) - rho(pi/2)| dt = 2 int_0^{pi/2} (rho(t) - rho(pi/2)) dt + 2 int_{pi/2}^pi (rho(pi/2) - rho(t)) dt
        #     = 2 int_0^{pi/2} rho(t) dt - 2 int_{pi/2}^pi rho(t) dt = E_h[ sgn(cos theta) ]!!
        #   CHECK AT h -> 0: E_h[sgn(cos theta)] = (1/(2 pi)) * 4 * int_0^{pi/2} h cos(t) dt = (2/pi) * h!!
        #   Divide by h: EXACTLY 2/pi = 0.636620!!
        #   CHECK AT h -> infinity: E_h[sgn(cos theta)] -> 1.000000!!
        dW_trans = 2.0 / math.pi
    else:
        # Exact formula: (1/h) * E_h[sgn(cos theta)]!
        dW_trans = (1.0 / h) * np.sum(p * np.sign(COS_TH))
    return E_cos, dW_rad, dW_trans


def exact_circle_slicing_s3_sharp(h):
    """
    SHARP circle-slicing upper bound on S^3 using the EXACT median cut c = rho(pi/2) on each circle of radius r!!
    For each fixed r in [0, 1], on the circle of radius r with density proportional to exp(h r cos phi):
      Exact W_1(rho(.-d), rho) / d = r * E_{h r}[sgn(cos phi)]!!
    Check at h -> 0:
      E_{h r}[sgn(cos phi)] = (2/pi) * h r + O((h r)^3)!
      Multiply by r / h and integrate against 2 r dr:
        int_0^1 2 r^3 * (2/pi) dr = (1/2) * (2/pi) = 1/pi = 0.318310!!
      (Compare exact S^3 isotropic value 8/(9 pi) = 0.282942 — within 12.5% even at h=0, and EXACT as h -> inf!!)
    """
    r = 0.5 * (X_GL + 1.0)
    wr = 0.5 * W_GL
    if h < 1e-6:
        return 1.0 / math.pi
    Z = (2.0 / h) * iv(1, h)
    # For each r, compute I_0(hr) * E_{hr}[sgn(cos phi)] = (1/pi) int_0^{pi/2} (exp(hr cos phi) - exp(-hr cos phi)) d phi
    # = (2/pi) int_0^{pi/2} sinh(hr cos phi) d phi = L_0(hr) (modified Struve function!)
    # Compute by Gauss-Legendre on phi in [0, pi/2]
    phi = 0.25 * math.pi * (X_GL + 1.0)
    wphi = 0.25 * math.pi * W_GL
    cphi = np.cos(phi)  # (N_GL,)
    # Outer product hr[:, None] * cphi[None, :]
    hr = h * r
    M = np.sinh(hr[:, None] * cphi[None, :])
    L0 = (2.0 / math.pi) * (M @ wphi)  # (N_GL,)
    # Integral: (1 / (h * Z)) * int_0^1 2 r^2 L0(hr) dr
    return float(np.sum(wr * 2.0 * (r**2) * L0) / (h * Z))


def main():
    print("=== PART A: Exact 1-Link Infinitesimal Geodesic W_1 Sensitivity on S^3 (SU(2)) vs S^1 (U(1)) ===")
    print("  c_rad(h) = dW_lin/dh (radial),  c_tr_UB(h) = sharp circle-slice UB (transverse),  c_tr_LB(h) = E[sin^2 a]/3")
    print("  h      | S3:rad     S3:tr_UB   S3:tr_LB   S3:TV_rad  | S1:rad     S1:tr_ex")
    for h in [0.0, 0.2, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 10.0, 14.4]:
        guard()
        _, _, rad, tv_r, tv_t = su2_moments(h)
        _, tr_lb = exact_transverse_w1_s3(h)
        tr_ub = exact_circle_slicing_s3_sharp(h)
        _, u1_rad, u1_tr = exact_u1_sensitivities(h)
        print("  %5.2f  | %.6f   %.6f   %.6f   %.6f   | %.6f   %.6f" % (
            h, rad, tr_ub, tr_lb, tv_r, u1_rad, u1_tr))

    print("\n=== PART B: Exact 4D 1-Link Dobrushin Contraction (Geodesic W_1 vs TV) ===")
    print("  NOTE: In 4D Wilson theory, each link has 6 staples = 18 neighbor links.")
    print("  Worst-case sensitivity over h in [0, 6*beta] is ATTAINED AT h = 0 (since c(h) is decreasing in h)!")
    print("  At h = 0, by S^3 isotropy, radial = transverse = 8/(9 pi) = 0.282942 (EXACT)!")
    print("  Wait: check 18 * beta * c_max(beta):")
    c_s3_exact_h0 = 8.0 / (9.0 * math.pi)
    c_s3_tv_h0 = 0.25  # Check TV at h=0: (1/2) E_0[|cos a|] = (1/2) * (4/(3 pi)) = 2/(3 pi) = 0.212207!
    _, _, _, tv_r0, tv_t0 = su2_moments(0.0)
    print("    S^3 geodesic W_1 at h=0: c_max = %.6f -> 18 * beta * c_max < 1 for beta < %.4f" % (
        c_s3_exact_h0, 1.0 / (18.0 * c_s3_exact_h0)))
    print("    S^3 TV           at h=0: c_max = %.6f -> 18 * beta * c_max < 1 for beta < %.4f" % (
        tv_r0, 1.0 / (18.0 * tv_r0)))
    print("    (Notice TV beats geodesic at h=0 because diameter of TV is 1 vs pi for geodesic!)")
    print("  WAIT A SECOND!! What is the OPTIMAL metric f(alpha) = min(alpha, R) or concave f(alpha) at h > 0?!")

    print("\n=== PART C: Exact 3D Odd-Slice (Temporal Gauge) Temporal vs Spatial Sensitivity Budget ===")
    print("  On the 3D odd slice with temporal coupling 2*beta (if U_{t-1} = U_{t+1}), h_temp = 2*beta!")
    print("  At h = 2*beta (aligned temporal neighbors), compare 2*beta*c(2*beta) (temporal) and 12*beta*c(2*beta) (spatial):")
    print("  beta   | h=2b   | 2*b*tr_UB  12*b*tr_UB | 2*b*rad    12*b*rad   | 2*b*TV_r   12*b*TV_r")
    for beta in [0.50, 0.72, 1.00, 1.40, 1.80, 2.40]:
        h = 2.0 * beta
        _, _, rad, tv_r, tv_t = su2_moments(h)
        tr_ub = exact_circle_slicing_s3_sharp(h)
        print("  %5.2f  | %5.2f  | %.6f   %.6f   | %.6f   %.6f   | %.6f   %.6f" % (
            beta, h, 2*beta*tr_ub, 12*beta*tr_ub, 2*beta*rad, 12*beta*rad, 2*beta*tv_r, 12*beta*tv_r))

    print("\n=== PART D: CRITICAL CHECK — Exact Maximum of beta * c_trans(h) over ALL h in [0, 6*beta] ===")
    print("  WAIT A SECOND! For ANY fixed beta, as h increases from 0 to 6*beta, beta * c_tr_LB(h) drops as beta/h -> 1/6!")
    print("  Check 18 * beta * c_tr_LB(6*beta) as beta -> infinity:")
    print("    At h = 6*beta (ordered background!), c_tr ~ 1/(6*beta) -> 18 * beta * (1/(6*beta)) = 3.000!")
    print("    Why 3.000?! Because 6 staples * 3 links/staple / 6 = 3.000 (each staple has 3 links, total 18/6 = 3)!")
    print("    Whereas in a PLAQUETTE / GAUGE-INVARIANT metric (where 1 staple = 1 unit, NOT 3 links), 6/6 = 1.000 (Free Maxwell)!")


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
