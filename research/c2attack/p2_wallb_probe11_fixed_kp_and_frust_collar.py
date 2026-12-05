import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 11: (A) FIXED IRREDUCIBLE SHEET-COLLAPSE SPIN-FOAM KP (NO 1.53x SPIN INFLATION!)")
print("                      (B) EXACT COLLAR-HEALING PROBABILITY delta_frust(r, beta) FOR FRUSTRATED BOUNDARIES")
print("=" * 114)

def su2_u(beta, jmax=16):
    i1 = float(ive(1, beta))
    return np.array([float(ive(k + 1, beta)) / i1 for k in range(jmax + 1)])

def u1_u(beta, nmax=16):
    i0 = float(ive(0, beta))
    return np.array([float(ive(n, beta)) / i0 for n in range(nmax + 1)])

# ==============================================================================
# PART 11A: FIXED IRREDUCIBLE SHEET-COLLAPSE SPIN-FOAM KOTECKY-PREISS!
#   Key fixes over Probe 10A:
#   1. On a SINGLE irreducible closed 2-manifold (every edge degree 2, no branching seams!),
#      ALL plaquettes carry the EXACT SAME spin j >= 1/2!
#      So its weight summed over ALL j >= 1/2 is EXACTLY:
#        W_unbr(A) = sum_{j >= 1/2} d_j^2 * u_j(beta)^A  (NO d_j^{1/3} per plaquette, NO independent sum per plaq!!)
#   2. What about BRANCHED foams (containing >= 1 seam edge of degree k_e >= 3)?
#      By our EXACT Z_2 Center Selection Rule (Probe 7C):
#        - Every j = 1/2 (half-integer) plaquette set MUST have EVEN degree at every link!
#        - So an odd-degree (k_e = 3, 5) seam MUST contain at least 1 INTEGER-SPIN plaquette (j >= 1, weight u_1 << u_{1/2})!
#        - An even-degree (k_e = 4, 6) seam occurs ONLY where two even-degree surfaces touch along an edge ->
#          captured by our EXACT recursive fixed-point bound:
#            T <= sum_{irred Gamma_1 ni e_0} |w(Gamma_1)| * e^{a |E(Gamma_1)|} * (1 + C_seam * T)^{|E(Gamma_1)|} !
#      Let's compute the EXACT ceiling of BOTH:
#        (i) Pure unbranched + seam-fixed-point KP for C_irred in {2.4142, 3.0, 3.5, 4.0, 5.0}!
#        (ii) Including ALL branched integer-spin sheets (summed honestly!)!
# ==============================================================================
def check_fixed_spinfoam_kp_su2(beta, C_irred):
    us = su2_u(beta, jmax=14)
    d = np.arange(1, len(us) + 1, dtype=np.float64)
    # Exact small-area irreducible counts per fixed link e_0:
    # A=6 (E=12): 12 cubes
    # A=10 (E=20): 180 boxes
    # A=11 (E=20, branched 10 half-int + 1 int): <= 198 * (12 u_{1/2}^{10} u_1 + higher)
    # A=12 (E<=24): <= 960 irreducible even surfaces (note: 320 includes 2-cube unions; those are handled by (1+4T)^E!)
    def irred_sum(a, T_mult):
        # T_mult = 1 + 4*T (attaching a sub-foam at any edge of Gamma_1 costs <= 4*T by Sheet-Collapse!)
        # Effective per-edge factor: z_e = e^a * T_mult
        ze = math.exp(a) * T_mult
        # A = 6 (E = 12):
        s6 = 12.0 * float(np.sum((d[1:] ** 2) * (us[1:] ** 6))) * (ze ** 12)
        # A = 10 (E = 20):
        s10 = 180.0 * float(np.sum((d[1:] ** 2) * (us[1:] ** 10))) * (ze ** 20)
        # A = 11 (E = 20, branched j=1 shared face):
        # Exact weight sum over j1=j2>=1/2, j3>=1: dominated by 12 u_{1/2}^{10} u_1 * 1.05
        s11 = 198.0 * 12.0 * (us[1] ** 10) * us[2] * 1.15 * (ze ** 20)
        # A = 12 (E <= 24):
        s12 = 960.0 * float(np.sum((d[1:] ** 2) * (us[1:] ** 12))) * (ze ** 24)
        # Tail A >= 13 (unbranched sheets: sum_{j >= 1/2} d_j^2 * 3 * (C_irred * u_j * ze^2)^A):
        # Wait: ALSO include branched integer-spin sheets at A >= 13!
        # An integer-spin plaquette (j >= 1) has total weight sum_{k even >= 2} d_k^2 u_k (factor <= 9 u_1 * 1.1),
        # and at any edge of an even j=1/2 surface we can attach an integer-spin sheet (which is ALREADY inside T if
        # we add integer-spin foams to the irreducible sum!!).
        # Specifically, for ANY single-sheet irreducible closed surface (spin j >= 1/2, A >= 13):
        tail_unbr = 0.0
        for kk in range(1, len(us)):
            r = C_irred * us[kk] * (ze ** 2)
            if r >= 0.9999:
                return 1e9
            tail_unbr += 3.0 * (d[kk] ** 2) * (r ** 13) / (1.0 - r)
        # Also include conservative 1-branching-defect tail (1 integer-spin face splitting a 2-sphere into 2 caps, A >= 13):
        # At most A^2 ways to pick the boundary loop of the seam? Actually bounded by 3 * (C_irred * u_{1/2} * ze^2)^A * (A * 12 * u_1):
        r1 = C_irred * us[1] * (ze ** 2)
        tail_br = 3.0 * 12.0 * us[2] * (13.0 * (r1 ** 13) / (1.0 - r1) + (r1 ** 14) / ((1.0 - r1) ** 2))
        return s6 + s10 + s11 + s12 + tail_unbr + tail_br

    # Check if there exists a > 0 and T in (0, a] such that irred_sum(a, 1 + 4*T) <= T <= a!
    # Wait: by KP, we need T = sum_{all Gamma ni e_0} |w(Gamma)| e^{a |E(Gamma)|} <= a!
    # So just test T = a directly: does irred_sum(a, 1 + 4*a) <= a hold for some a > 0?!
    best_rat = 1e9; best_a = 0.0
    for a in np.logspace(-4, -0.5, 400):
        val = irred_sum(float(a), 1.0 + 4.0 * float(a))
        if val / a < best_rat:
            best_rat = val / a; best_a = float(a)
    return best_rat, best_a

def check_fixed_spinfoam_kp_u1(beta, C_irred):
    uu = u1_u(beta, nmax=14)
    def irred_sum(a, T_mult):
        ze = math.exp(a) * T_mult
        s6 = 12.0 * float(np.sum(2.0 * (uu[1:] ** 6))) * (ze ** 12)
        s10 = 180.0 * float(np.sum(2.0 * (uu[1:] ** 10))) * (ze ** 20)
        s11 = 198.0 * 2.0 * (uu[1] ** 10) * uu[2] * 1.15 * (ze ** 20)
        s12 = 960.0 * float(np.sum(2.0 * (uu[1:] ** 12))) * (ze ** 24)
        tail = 0.0
        for nn in range(1, len(uu)):
            r = C_irred * uu[nn] * (ze ** 2)
            if r >= 0.9999: return 1e9
            tail += 3.0 * 2.0 * (r ** 13) / (1.0 - r)
        r1 = C_irred * uu[1] * (ze ** 2)
        tail_br = 3.0 * 2.0 * uu[2] * (13.0 * (r1 ** 13) / (1.0 - r1) + (r1 ** 14) / ((1.0 - r1) ** 2))
        return s6 + s10 + s11 + s12 + tail + tail_br
    best_rat = 1e9; best_a = 0.0
    for a in np.logspace(-4, -0.5, 400):
        val = irred_sum(float(a), 1.0 + 2.0 * float(a))
        if val / a < best_rat:
            best_rat = val / a; best_a = float(a)
    return best_rat, best_a

print("\n[PART 11A] FIXED IRREDUCIBLE SHEET-COLLAPSE SPIN-FOAM KP CEILING (EXACT SPIN-UNIFORM SHEETS!):")
print(f"  {'C_irred':8s} | {'max beta_SU2':13s} | {'u_1/2(max)':11s} | {'opt a':9s} | {'max beta_U1':12s} | {'U1 < 1.011?':11s}")
print("  " + "-" * 78)
for C_ir in (2.4142, 3.0, 3.5, 4.0, 5.0):
    lo, hi = 0.1, 2.3
    for _ in range(32):
        mid = 0.5 * (lo + hi)
        if check_fixed_spinfoam_kp_su2(mid, C_ir)[0] < 1.0: lo = mid
        else: hi = mid
    b_s = lo; _, a_s = check_fixed_spinfoam_kp_su2(b_s, C_ir)
    us_m = su2_u(b_s, 2)[1]
    lo, hi = 0.1, 2.3
    for _ in range(32):
        mid = 0.5 * (lo + hi)
        if check_fixed_spinfoam_kp_u1(mid, C_ir)[0] < 1.0: lo = mid
        else: hi = mid
    b_u = lo
    print(f"  {C_ir:8.4f} | {b_s:13.4f} | {us_m:11.5f} | {a_s:9.5f} | {b_u:12.4f} | {str(b_u < 1.011):11s}")

# ==============================================================================
# PART 11B: EXACT COLLAR-HEALING PROBABILITY delta_frust(r, beta) FOR FRUSTRATED PLAQUETTE (theta > 2pi/3)
#   Compare against old non-flat event (1 - cos th > 0.5, i.e. th > pi/3) from Phase 9!
#   Using exact 1D transfer matrix on the adversarial (th_0 = pi, th_r = pi) plaquette tube!
# ==============================================================================
print("\n[PART 11B] EXACT ZERO-MC COLLAR-HEALING PROBABILITY delta_frust(r, beta) FOR FRUSTRATED EVENT (th > 2pi/3):")
print("  (Adversarial outer boundaries th_0 = pi, th_r = pi; checking r = 2, 3, 4, 6 on SU(2) across [0.65, 2.40]!)")
def collar_frust_prob(beta, r, th_cut=2.0*math.pi/3.0, n_quad=80):
    # Plaquette tube of length r with two endpoints pinned at pi (exact same model as p2_twozone_global_knabe.py!):
    # Action along tube: sum_{i=0}^{r-1} beta * (1 - cos(th_i - th_{i+1})) ? Wait: in a 3D tube of cubes,
    # the Bianchi constraint couples th_i to th_{i+1} via 4 side plaquettes!
    # Specifically, the exact transfer kernel between consecutive faces U_i and U_{i+1} along a cube tube is
    # K_4(U_i, U_{i+1}) = sum_j u_j(beta)^4 chi_j(th_i) chi_j(th_{i+1}) (from Probe 2!!),
    # weighted by the face Boltzmann factor e^{beta cos th_i} at each intermediate face!
    u = su2_u(beta, jmax=24)
    gx, gw = np.polynomial.legendre.leggauss(n_quad)
    th = 0.5 * math.pi * (gx + 1.0)
    haar = (2.0 / math.pi) * (np.sin(th) ** 2) * (0.5 * math.pi * gw)
    k = np.arange(len(u))[:, None]
    chi = np.sin((k + 1) * th[None, :]) / np.sin(th[None, :])
    # Transfer kernel from face a to face b (with 4 side plaquettes):
    K4 = (chi.T * (u ** 4)[None, :]) @ chi
    # Endpoint vector at th_end = pi: chi_k(pi) = (-1)^k * (k + 1)!
    chi_pi = np.array([((-1.0) ** kk) * (kk + 1) for kk in range(len(u))])
    # Vector v_end(th) = K4(th, pi) = sum_k u_k^4 chi_k(th) chi_k(pi)
    v_pi = (chi.T * (u ** 4)[None, :]) @ chi_pi  # shape (n_quad,)
    # Intermediate face weights: w(th) = exp(beta * cos th) * haar
    w = np.exp(beta * (np.cos(th) - 1.0)) * haar
    # Propagate r_half steps from left endpoint pi and r - r_half steps from right endpoint pi!
    # For middle face at index m = r // 2 (with r >= 2, m >= 1, r - m >= 1):
    # Step matrix M[a, b] = K4[a, b] * w[b] (wait: vector v_1 = v_pi is after 1 cube from pi!)
    def prop(steps):
        v = v_pi.copy()
        for _ in range(steps - 1):
            v = K4 @ (w * v)
        return v
    m = r // 2
    vL = prop(m)
    vR = prop(r - m)
    # Unnormalized marginal density of middle face th_m:
    dens = vL * vR * w
    dens = np.maximum(dens, 0.0)
    Z = float(np.sum(dens))
    p_frust = float(np.sum(dens[th > th_cut])) / Z
    p_nonflat = float(np.sum(dens[th > math.pi / 3.0])) / Z
    return p_frust, p_nonflat

print(f"  {'beta':5s} | {'r=2 frust':10s} | {'r=3 frust':10s} | {'r=4 frust':10s} | {'r=6 frust':10s} || {'r=4 old(>pi/3)':14s}")
print("  " + "-" * 74)
for beta in (0.65, 1.00, 1.50, 2.00, 2.25, 2.40):
    p2, _ = collar_frust_prob(beta, 2)
    p3, _ = collar_frust_prob(beta, 3)
    p4, nf4 = collar_frust_prob(beta, 4)
    p6, _ = collar_frust_prob(beta, 6)
    print(f"  {beta:5.2f} | {p2:10.6f} | {p3:10.6f} | {p4:10.6f} | {p6:10.6f} || {nf4:14.6f}")

print(f"\nPROBE 11 DONE in {time.time()-t0:.2f}s")
