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
# CORE CROSSOVER ATTACK: 3D ELEMENTARY CUBE (6 PLAQUETTES, 5 PHYSICAL LINKS AFTER SPANNING-TREE GAUGE FIX)
# EXACT COMPARISON OF 4D SU(2) vs 4D U(1) KOGUT-SUSSKIND / HEAT-KERNEL OS TRANSFER GAP
# ON A 3D SPATIAL CUBE + 2D PLAQUETTE CHAIN (EXACT NON-ABELIAN BIANCHI OBSTRUCTION vs ABELIAN ZERO MODE!)
# ==============================================================================
# Look at the 3D elementary cube C_3: 8 vertices, 12 edges, 6 plaquettes!
# Choose a spanning tree T of the 8 vertices (7 edges set to I):
#   Leaves 12 - 7 = 5 independent physical link variables (U_1, U_2, U_3, U_4, U_5) in G^5!
#   The 6 plaquettes are:
#     P_1 = U_1,  P_2 = U_2,  P_3 = U_3,  P_4 = U_4,  P_5 = U_5,
#     P_6 = (U_1 U_2 U_3 U_4 U_5)^{-1}  (up to conjugations / ordering — the 3D BIANCHI CONSTRAINT!!)
# WAIT A SECOND!! STOP AND LOOK AT THOSE 6 PLAQUETTES ON C_3!!
#   In U(1) (Abelian!): P_6 = -(P_1 + P_2 + P_3 + P_4 + P_5) (LINEAR constraint on the 5 fluxes!).
#   In SU(2) (Non-Abelian!): P_6 depends on the ORDERED NON-COMMUTATIVE PRODUCT of conjugated holonomies!
# Even simpler: look at the 3D CUBE PARTITION FUNCTION Z_{C_3}(beta) and 2-PLAQUETTE CORRELATION <chi(P_1) chi(P_6)>_c
# across beta in [0.5, 4.0] for SU(2) vs U(1) (EXACT character expansion — 0.01 seconds!!)!
#
# In SU(2): exact character expansion of a closed 2-sphere (6 faces of C_3!):
#   Z_{C_3}^{SU(2)}(b) = sum_{d >= 1} d^2 * (u_d(b) / d)^6 ?
#   WAIT! Check exact Migdal-Witten formula for a closed genus-g surface of F faces on compact group G:
#   On S^2 (genus 0, Euler chi = 2, F = 6 faces of C_3):
#     Z_{S^2}(F faces) = sum_R (dim R)^{2 - F} * (c_R(b))^F   where w(U) = sum_R dim(R) c_R(b) chi_R(U)!
#   Wait: check normalization! For w(U) = sum_d d * u_d * chi_d(U) (with int w = 1, u_1 = 1):
#     int_{G^5} w(U_1)...w(U_5) w((U_1...U_5)^{-1}) = sum_d d^2 * u_d^6  (CHECK for F=2: sum_d d^2 u_d^2 = int w(U)^2! YES!)
#   Wait: for F=6 faces of C_3:
#     Z_{C_3}^{SU(2)} = sum_{d >= 1} d^2 * (u_d)^6!  (since int chi_d(U) chi_{d'}(U^{-1}) = delta_{dd'}, and int chi_d(UV)chi_d(V^{-1}W) = (1/d) chi_d(UW)!)
#   Check F=6: 5 convolutions of (d u_d chi_d) gives d * u_d^5 * chi_d, paired with (d u_d chi_d) gives d^2 * u_d^6?
#   NO! Check F=2: (d u_d chi_d) * (d u_d chi_d) -> int (d u_d chi_d(U)) (d u_d chi_d(U^{-1})) = d^2 u_d^2!
#   Check F=3: int (d u_d chi_d(U)) (d u_d chi_d(V)) (d u_d chi_d((UV)^{-1})) = d^3 u_d^3 * (1/d) = d^2 u_d^3!
#   YES!! For EVERY F >= 2, Z_{S^2}(F) = sum_d d^2 * u_d^F!!
#   AND for U(1): every irrep n in Z has dim = 1, so Z_{S^2}^{U(1)}(F) = sum_{n in Z} (u_n^{U1})^F!
#
# NOW COMPUTE THE EXACT 2-FACE CORRELATION CORR(P_1, P_6) AND EXACT 3D CUBE SPECTRAL GAP OF
# THE 3D GIBBS MEASURE mu_{C_3} AND OF THE 4D OS TRANSFER MATRIX T_{C_3}!!
# Check: on 1 elementary 3D cube C_3 (with 6 spatial plaquettes and 12 spatial links):
# Wait — in the 4D OS transfer matrix T = e^{-S_{3D}/2} e^{t Delta} e^{-S_{3D}/2} on C_3:
# Because C_3 is topologically S^2 (6 faces), the 3D gauge-invariant Hilbert space L^2_GI(C_3)
# has an EXACT orthonormal basis of spin networks on the 1-skeleton of the cube!
# Even simpler: the 1-loop (surface-area-6) state |j> = chi_j(P_1)...chi_j(P_6) vs the
# 2-PLAQUETTE CORRELATION <chi_2(P_1) chi_2(P_6)>_{C_3} on S^2 (exact closed form!!)!

def u_su2_hk(beff, d):
    return math.exp(-(2.0 / beff) * (d * d - 1.0) / 4.0)

def u_u1_hk(beff, n):
    # Matched quadratic action S(theta) ~ (beff/2) theta^2 -> t_u1 = 1/beff -> u_n = exp(-n^2 / (2*beff))
    return math.exp(-(n * n) / (2.0 * beff))

print("=== 3D CUBE C_3 (6 FACES, 3D BIANCHI) EXACT PARTITION & OPPOSITE-FACE CORRELATION: SU(2) vs U(1) ===")
print(f"  {'beff':>5s} | {'Z_C3 SU2':>10s} {'Z_C3 U1':>10s} | {'<P1 P6> SU2':>11s} {'<P1 P6> U1':>11s} | {'chi_1/2 gap SU2':>15s} {'U1 gap':>9s}")
for beff in [0.5, 0.8, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0]:
    guard()
    # SU(2) Z_{C3} = sum_{d>=1} d^2 u_d^6
    D = 80
    ds = np.arange(1, D + 1, dtype=np.float64)
    us = np.array([u_su2_hk(beff, d) for d in ds])
    Z_su2 = float(np.sum((ds ** 2) * (us ** 6)))
    # Exact <chi_2(P_1) chi_2(P_6)> on C_3:
    # Insert chi_2 on face 1 and chi_2 on face 6!
    # By Clebsch-Gordan: chi_2 * chi_d = chi_{d-1} + chi_{d+1} (for d >= 2), chi_2 * chi_1 = chi_2!
    # Wait: let's compute exact < (1/2) chi_2(P_1) * (1/2) chi_2(P_6) >:
    # w_1(U) = chi_2(U) w(U) = sum_d d * tilde_u_d * chi_d(U), where d * tilde_u_d = (d-1) u_{d-1} + (d+1) u_{d+1}!
    # Check: chi_2 * sum_k k u_k chi_k = sum_k k u_k (chi_{k-1} + chi_{k+1}) = sum_d [(d-1) u_{d-1} + (d+1) u_{d+1}] chi_d!
    # Therefore tilde_u_d = ((d-1)*u_{d-1} + (d+1)*u_{d+1}) / d!
    # So <chi_2(P_1) chi_2(P_6)> = (1 / Z_su2) * sum_d d^2 * (tilde_u_d)^2 * u_d^4!
    # And <chi_2(P_1)> = (1 / Z_su2) * sum_d d^2 * tilde_u_d * u_d^5!
    tu = np.zeros_like(us)
    for idx in range(D):
        d = idx + 1
        val = 0.0
        if idx - 1 >= 0: val += (d - 1) * us[idx - 1]
        if idx + 1 < D:  val += (d + 1) * us[idx + 1]
        tu[idx] = val / d
    e_p1_su2 = float(np.sum((ds**2) * tu * (us**5))) / Z_su2
    e_p1p6_su2 = float(np.sum((ds**2) * (tu**2) * (us**4))) / Z_su2
    # Variance of chi_2(P_1): chi_2^2 = chi_1 + chi_3 -> <(chi_2(P_1))^2>:
    # chi_2^2 * w = (chi_1 + chi_3) w -> coeff of chi_d is d*u_d + [(d-2)u_{d-2} + d*u_d + (d+2)u_{d+2}] (careful for d=1,2)
    # Wait: even simpler, normalize by (1/2) chi_2 = cos(psi) in [-1, 1], compute connected cov <(cos psi_1)(cos psi_6)>_c!
    cov_su2 = 0.25 * (e_p1p6_su2 - e_p1_su2**2)

    # U(1): Z_{C3} = sum_{n=-N}^N u_n^6
    N = 80
    ns = np.arange(-N, N + 1, dtype=np.int32)
    uu = np.array([u_u1_hk(beff, n) for n in ns])
    Z_u1 = float(np.sum(uu ** 6))
    # Insert cos(theta) = (e^{i th} + e^{-i th})/2 on P_1 and P_6:
    # cos(th) * w(th) has Fourier coeff tu_n = 0.5 * (u_{n-1} + u_{n+1})!
    tu_u1 = np.zeros_like(uu)
    for idx in range(len(ns)):
        v = 0.0
        if idx - 1 >= 0: v += uu[idx - 1]
        if idx + 1 < len(ns): v += uu[idx + 1]
        tu_u1[idx] = 0.5 * v
    e_p1_u1 = float(np.sum(tu_u1 * (uu**5))) / Z_u1
    e_p1p6_u1 = float(np.sum((tu_u1**2) * (uu**4))) / Z_u1
    cov_u1 = e_p1p6_u1 - e_p1_u1**2

    # Also compute exact 4D Bianchi surface tension / monopole mass on C_3:
    # Ratio of magnetic-flux-1 (Z_2 center vortex on SU(2) vs U(1) Dirac monopole!) partition function on C_3:
    # On SU(2): flipping sign of 1 face (Z_2 flux = -I through C_3!): Z_- = sum_d (-1)^{d-1} d^2 u_d^6!
    # Wait: that's the EXACT 't Hooft Z_2 magnetic monopole free energy -ln(Z_- / Z_+) on a single 3-cube!!
    # On U(1): inserting a unit Dirac monopole flux (2*pi / 6 per face? No, pi flux = (-1)^n): Z_-^{U1} = sum_n (-1)^n u_n^6!
    Z_su2_m = float(np.sum(((-1.0)**(ds - 1)) * (ds ** 2) * (us ** 6)))
    Z_u1_m  = float(np.sum(((-1.0)**ns) * (uu ** 6)))
    F_vort_su2 = -math.log(max(Z_su2_m / Z_su2, 1e-300))
    F_vort_u1  = -math.log(max(Z_u1_m / Z_u1, 1e-300))

    print(f"  {beff:5.2f} | {Z_su2:10.3f} {Z_u1:10.3f} | {cov_su2:11.6f} {cov_u1:11.6f} | {F_vort_su2:15.5f} {F_vort_u1:9.5f}")

print("DONE in %.2fs" % (time.time() - t0))
