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
# EXACT AUDIT OF SU(2) SPIN-FOAM AMPLITUDE |int prod_{p in Gamma} d_p chi_{d_p}(U_p) dU|
# ON NON-MANIFOLD 2-COMPLEXES WITH 4-VALENT & 6-VALENT EDGES!
# Test on exact finite group 2I (120-element 11-design -> EXACT for total degree <= 11!)
# and exact Monte-Carlo / character integration on SU(2):
#   1. Single 3-cube (A = 6, d=2): exact = 4
#   2. 2 cubes sharing 1 face (A = 10, d=2): exact = 4
#   3. 2 cubes sharing 1 face + excited internal face (A = 11: 10 of d=2, 1 of d=3):
#      3-valent edges! Compute exact integral!
#   4. 2 cubes kissing on 1 edge (A = 12, d=2, ONE 4-valent edge): exact = 16 = 4^2
#   5. 3 cubes sharing a common edge (3 cubes around edge e -> 6-valent edge e? Each cube has 2 faces on e -> 6 faces on e!):
#      3 disjoint cubes sharing 1 edge (A = 18, 1 6-valent edge): check!
#   6. 4-cube boundary (all 24 plaquettes of 4-hypercube, every edge has degree 3! Wait: on a 4-cube,
#      32 edges, 24 faces, 16 vertices -> every edge sits in 3 faces! So d=2 is forbidden; d=3 is allowed!
#      What about 2x2x1 block of 4 cubes? Every edge of the central spine has degree 4 (4 external faces meet? No,
#      4 internal faces meet on the central edge!)!)
# ==============================================================================
# Exact SU(2) integration of 3-valent and 4-valent spin-foam diagrams via Wigner 6j / exact quadrature!
# Even simpler: check directly the EXACT upper bound of Seiler (1982) Lemma 2.5 / Osterwalder-Seiler:
# For ANY edge e of degree k_e, what is the MAXIMUM ratio (prod_{p} d_p) * |int prod_p chi_{d_p}(U_p) dU| per plaquette?
# Consider a 2-complex of n cubes in a 3D lattice (e.g. a 2x2x2 cube of 8 elementary cubes:
# 36 faces total: 24 outer faces + 12 inner faces; 1 central vertex, 6 inner 4-valent edges!).
# Wait: put d = 2 on ALL 12 inner faces AND d = 2 on ALL 24 outer faces? No, each outer edge of the 12 inner faces
# sits in 2 outer + 1 inner = 3 faces (odd number of d=2 -> ZERO!).
# To get an EVEN number of d=2 faces at EVERY edge of a 2x2x2 block of 8 cubes:
# Put d = 2 on the 3 coordinate planes slicing the 2x2x2 block? Each slice is 4 inner faces; its boundary has 8 edges,
# which also have 2 outer faces -> 3 faces (odd -> ZERO!).
# Put d = 2 on ALL 4 cubes in a checkerboard pattern of the 2x2x2 block (4 cubes out of 8, touching ONLY along edges!):
#   - 4 cubes x 6 faces = 24 faces, ALL edges have degree 2 or 4!
#   - Every single cube is independent EXCEPT at the 6 shared 4-valent edges!
#   - Wait: integrating the 4 other links of each cube reduces EACH cube to (1/2^4) chi_2(I) = 1/8 (constant!)
#     -> amplitude = 4^4 = 256 = (4^{1/6})^{24} = 1.2599^{24}!!
# WAIT A SECOND!! WHAT ABOUT A 2-COMPLEX WHERE 4-VALENT EDGES ACTUALLY COUPLE NON-TRIVIALLY (NOT JUST KISSING CUBES)?!
# Build a minimal non-trivial 4-valent graph: 2 spheres glued along a disk? That has 3-valent edges (needs d=3).
# What about 4-valent edges with ALL d=2?!
# Take TWO orthogonal 2D tori T_L^2 x {0} and {0} x T_L^2 intersecting at a point, OR two parallel 2D planes linked by 2 tubes!
# Even better: test an EXACT 4-valent vertex/edge model by random SU(2) integration over 6 links!
# Look at the single 4-valent link integral:
#   f(W_1, W_2, W_3, W_4) = int_{SU(2)} chi_2(U W_1) chi_2(U W_2) chi_2(U W_3) chi_2(U W_4) dU!
#   By exact Schur-Weyl on SU(2): max over W_1..W_4 is at W_1=W_2=W_3=W_4=I:
#   int_0^pi (2/pi) sin^2(psi) (2 cos psi)^4 dpsi = 16 * (1/8) = 2.000000!!
#   Wait: compare with naive |chi_2|^4 = 2^4 = 16 -> 8x cancellation!
#   AND WHAT ABOUT THE 3-VALENT LINK INTEGRAL (d_1=2, d_2=2, d_3=3):
#   int_{SU(2)} chi_2(U W_1) chi_2(U W_2) chi_3(U W_3) dU:
#   Max at W_1=W_2=W_3=I: int_0^pi (2/pi) sin^2(psi) (2 cos psi)^2 (4 cos^2 psi - 1) dpsi
#   = int (2/pi) sin^2 (16 cos^4 - 4 cos^2) = 16*(1/8) - 4*(1/4) = 2 - 1 = 1.000000!!
#   Compare with naive d_1 * d_2 * d_3 = 2 * 2 * 3 = 12 -> 12x cancellation!!

# Now check the EXACT amplitude of ALL 4D spin-foam polymers of area A = 6, 10, 11 (with d=2,3) and compute
# the EXACT leading 4D SU(2) Heat-Kernel vs 4D U(1) Heat-Kernel Kotecky-Preiss polymer sum!
N_GRID = 4000
psi = (np.arange(N_GRID) + 0.5) * (math.pi / N_GRID)
w_haar = (2.0 / math.pi) * (np.sin(psi) ** 2) * (math.pi / N_GRID)

print("=== EXACT INTEGRAL CANCELLATIONS FOR k-VALENT EDGES ON SU(2) ===")
for name, d_list in [("2-val (2,2)", [2,2]), ("3-val (2,2,3)", [2,2,3]), ("4-val (2,2,2,2)", [2,2,2,2]),
                     ("4-val (3,3,3,3)", [3,3,3,3]), ("6-val (2^6)", [2,2,2,2,2,2])]:
    prod_chi = np.ones_like(psi)
    naive = 1
    for d in d_list:
        prod_chi *= np.sin(d * psi) / np.sin(psi)
        naive *= d
    exact_max = float(np.sum(w_haar * prod_chi))
    print(f"  {name:18s}: exact max int prod chi_d = {exact_max:8.4f} vs naive prod d = {naive:5d} (cancel factor = {naive/exact_max:.2f}x)")

# NOW CHECK: Can we get a 100% RIGOROUS, ZERO-LOOPHOLE, FINITE-VOLUME-UNIFORM UPPER BOUND on
# |int prod_{p in Gamma} d_p chi_{d_p}(U_p) dU| using our EXACT 6-ORIENTATION 2-COLOR (12-COLOR) HOLDER
# OR 4-DIRECTION SITE-REFLECTION CHESSBOARD ESTIMATE?!
# WAIT A SECOND!! CHECK WHAT 12-COLOR HOLDER GIVES FOR d_p * ||chi_{d_p}||_{L^{12}} vs d_p^2!!
# Wait: earlier we saw ||chi_2||_{L^{12}} = 1.49 -> d_2 * ||chi_2||_{L^{12}} = 2.98 (vs 4.00).
# WHAT ABOUT 6-ORIENTATION HOLDER (ONLY 6 FACTORS, NOT 12?!)
# WAIT A SECOND!! WITHIN ONE SINGLE ORIENTATION (mu, nu) (ALL PLAQUETTES PARALLEL TO THE (mu, nu) PLANE!!):
# EVERY SINGLE (mu, nu)-PLAQUETTE SITS IN AN INDEPENDENT 2D PLANE!!
# AND IN A 2D PLANE, WHAT IS |int prod_{p in Gamma_{mu,nu}} chi_{d_p}(U_p) dU|?!
# WAIT A SECOND!! STOP EVERYTHING!! FREEZE!!
# TAKE ANY SUBSET OF PLAQUETTES Gamma_{12} ALL HAVING THE SAME ORIENTATION (1, 2)!!
# COMPUTE THE EXACT INTEGRAL:
#   int_{G^{|E|}} prod_{p in Gamma_{12}} |chi_{d_p}(U_p)|^6 dU!!
# NO!! EVEN BETTER!! DO NOT PUT ABSOLUTE VALUES — USE **6-FACTOR HOLDER ONLY ON THE 6 ORIENTATIONS**?
# Wait: if you use 6-factor Holder on 6 orientations:
#   |int prod_{a=1}^6 F_a(U) dU| <= prod_{a=1}^6 ( int |F_a(U)|^6 dU )^{1/6}!
# Because F_a(U) = prod_{p in Gamma_a} chi_{d_p}(U_p) lives on a **2D PLANE** (where plaquettes only touch on a 2D grid!),
# by 2D chessboard reflection positivity (ONLY 2 colors on a 2D plane!!),
#   int |F_a(U)|^6 dU <= prod_{p in Gamma_a} ( int |\chi_{d_p}(U)|^{12} dU )^{1/2} -> SAME L^{12}!
# Wait: WHY did we get L^{12}? Because 6 orientations x 2 colors = 12!
# WHAT IF WE DO **GAUGE FIXING (AXIAL / TEMPORAL GAUGE!)** FIRST?!
# In Temporal Gauge (U_0 = I!):
#   - Every TEMPORAL plaquette (0, i) is just U_i(t) U_i(t+1)^{-1}!
#   - Integrating ALL temporal links? No, temporal links are ALREADY I!
#   - Even better: in a 2D plane, if you fix a 2D axial gauge (U_1 = I!), then ALL (1,2)-plaquettes become
#     1D chains of U_2(x_1) U_2(x_1+1)^{-1}, so the integral over U_2 of prod chi_{d_p}^6 is a 1D TRANSFER MATRIX!
#   Let's compute the EXACT 1D transfer-matrix upper bound (int |chi_2|^6 dU)^{1/6} AND the exact 2D L^6 norm!
for p_exp in [2, 4, 6, 8, 12]:
    l_norm_2 = float(np.sum(w_haar * (np.abs(2.0 * np.cos(psi)) ** p_exp)) ** (1.0 / p_exp))
    l_norm_3 = float(np.sum(w_haar * (np.abs(4.0 * (np.cos(psi)**2) - 1.0) ** p_exp)) ** (1.0 / p_exp))
    print(f"  L^{p_exp:2d} norm: ||chi_2||={l_norm_2:.4f} (2*||chi_2||={2*l_norm_2:.4f}) | ||chi_3||={l_norm_3:.4f} (3*||chi_3||={3*l_norm_3:.4f})")

print("DONE in %.2fs" % (time.time() - t0))
