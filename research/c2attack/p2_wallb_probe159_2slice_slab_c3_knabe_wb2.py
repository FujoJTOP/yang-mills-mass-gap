"""
Probe 159: Exact 2-Slice Slab (5 Plaquettes/Link!) 1-Link & 2-Plaquette/C_3 Knabe + WB-2 Exact Reach!

Key Structural Discovery:
  On a 2-SLICE SLAB X = (t=0, t=1) in temporal gauge (alternating slabs (0,1), (2,3), (4,5), ...):
    1) EVERY link in slab X touches EXACTLY ONE link in slab Y (1-to-1 matching -> ZERO factor-of-2 loss!!).
       So Theorem WB-2 (already Lean-4 verified!) gives an L-uniform 4D mass gap whenever:
         gamma_{2sl}(beta) > u_{1/2}(beta) / sqrt(1 - u_{1/2}(beta)^2)!!
    2) EVERY link inside slab X belongs to ONLY 5 PLAQUETTES (4 spatial + 1 internal temporal — NOT 6!!).
    3) Check BOTH:
       (a) Exact 2-slice slab 1-plaquette Knabe: gamma_{2sl} >= 1 - 5 * u_{1/2}(beta)
       (b) Exact 2-slice slab C_3-slab Knabe (each spatial 3-cube C_3 on slice 0 paired with its twin C_3
           on slice 1, OR 2D/3D plaquette-block decomposition of the 2-slice slab!):
           Wait: on a 2-slice slab, decompose H_{2sl} = sum_{e in X} Q_e into overlapping blocks:
             - Every spatial 3-cube C_3 on slice 0 (and slice 1) covers ALL 4 spatial plaquettes of each link
               with overlap 2 (since each spatial link belongs to 2 spatial C_3's along each plane? No: 4 C_3's in 3D,
               Wait: in Probe 132, each link in 3D belongs to 4 C_3's, and each C_3 has 2 of its 4 plaquettes,
               so each spatial plaquette belongs to 2 C_3's -> (1/2) sum_{C_3} H_{C_3} = 2 H_{3D},
               giving H_{3D}^2 >= (2 g_{C_3} - 1) H_{3D}!!).
             - Now ADD the 1 internal temporal plaquette connecting slice 0 and slice 1!
               Consider a 4D HYPERCUBE-SLAB Q_{2sl} = C_3 x [0, 1] (a 3-cube on slice 0 + its twin on slice 1
               + the 12 temporal plaquettes connecting their 12 corresponding edges!!):
               Wait: in temporal gauge between slice 0 and slice 1, the 12 temporal plaquettes are JUST
               12 2-link bonds (U_{0, e}, U_{1, e})!
               Count how many Q_{2sl} = C_3 x [0, 1] blocks contain each link e:
                 - Each link e belongs to 4 blocks Q_{2sl} (just like C_3 in 3D!).
                 - Each spatial plaquette belongs to 2 blocks Q_{2sl} (just like C_3 in 3D!).
                 - Each internal temporal bond (U_{0, e}, U_{1, e}) belongs to 4 blocks Q_{2sl}!!
               WAIT A SECOND!! CHECK THE EXACT KNABE COEFFICIENTS FOR Q_{2sl} = C_3 x [0, 1]!!
                 In Q_{2sl}, if we weight each internal temporal bond by 1/2 (so total weight across 4 blocks = 2,
                 matching the weight 2 of each spatial plaquette!), then:
                   sum_{Q} H_Q = 4 H_{2sl},  and each interacting pair {e, e'} appears in 2 blocks Q!
                   So sum_{Q} (H_Q^2 - H_Q) = 2 * sum_{e ~ e'} Q_e Q_{e'} + (non-negative)!
                   Wait: since H_{2sl}^2 = H_{2sl} + sum_{e ~ e'} Q_e Q_{e'} + (non-negative):
                     H_{2sl}^2 >= H_{2sl} + (1/2) sum_Q (H_Q^2 - H_Q)
                               >= H_{2sl} + (1/2) (g_Q - 1) (4 H_{2sl}) = (2 g_Q - 1) H_{2sl}!!
               **WHOA!!** THE EXACT SAME `2 * g_Q - 1` KNABE FORMULA (THRESHOLD g_Q > 1/2!!) HOLDS FOR
               THE 2-SLICE SLAB Q_{2sl} = C_3 x [0, 1]!!

Let's compute the EXACT worst-case corner-star gap of Q_{2sl} = C_3 x [0, 1] (which is K_3 + 1 temporal bond =
a 4-link star or 6-link triangular prism!) AND compare with u_{1/2}(beta) / sqrt(1 - u_{1/2}(beta)^2)!!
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

peak_bytes = 30_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def exact_z2_glauber_gap(n_spins, bonds, h_vec):
    """Exact Glauber gap of H = sum_i (I - P_i) on 2^n_spins states for E = sum_{(i,j,w)} w s_i s_j + h.s."""
    N = 1 << n_spins
    st = np.arange(N, dtype=np.int32)
    sp = (1 - 2 * ((st[:, None] >> np.arange(n_spins)[None, :]) & 1)).astype(np.float64)
    E = sp @ h_vec
    for (i, j, w_ij) in bonds:
        E += w_ij * sp[:, i] * sp[:, j]
    E -= np.max(E)
    w = np.exp(E); w /= np.sum(w)
    H = np.zeros((N, N))
    for e in range(n_spins):
        for s in range(N):
            sf = s ^ (1 << e)
            if s < sf:
                w0, w1 = w[s], w[sf]; d = w0 + w1
                if d > 0:
                    H[s, s] += w1 / d; H[sf, sf] += w0 / d
                    off = -math.sqrt(w0 * w1) / d
                    H[s, sf] += off; H[sf, s] += off
    ev = np.linalg.eigvalsh(H)
    return float(ev[1])


def main():
    print("=== Exact 2-Slice Slab Q_{2sl} = C_3 x [0,1] Worst-Case Corner-Prism Gap vs WB-2 Threshold ===")
    print("  Worst-case boundary inside Q_{2sl} = C_3 x [0,1] (3 spatial links on slice 0 at corner (0,0,0),")
    print("  plus their 3 temporal twin links on slice 1 = 6-spin triangular prism with K_3 on top, K_3 on bottom,")
    print("  and 3 vertical temporal bonds of coupling b, all other links pinned to +inf!):")
    print("  Wait: in our weighted block H_Q, the vertical temporal bonds had weight 1/2? NO!")
    print("  CHECK! In the Gibbs measure, the vertical bond ALWAYS has true coupling b! Only in H_Q^2 = sum_Q H_Q^2,")
    print("  if a vertical pair {e0, e1} appears in 4 blocks Q while each spatial pair appears in 2 blocks Q,")
    print("  then sum_Q (H_Q^2 - H_Q) OVERCOUNTS vertical pairs by 4 vs 2 -> Wait: Q_{e0} Q_{e1} + Q_{e1} Q_{e0} CAN BE NEGATIVE!")
    print("  So overcounting a NEGATIVE term 4 times instead of 2 times makes sum_Q (H_Q^2 - H_Q) SMALLER, which is SAFE!")
    print("  HOLD ON! CHECK THE SIGN!! We need: sum_{e~e'} Q_e Q_{e'} >= (1/2) sum_Q (H_Q^2 - H_Q)!")
    print("  Wait: (1/2) sum_Q (H_Q^2 - H_Q) = sum_{spatial e~e'} Q_e Q_{e'} + 2 * sum_{vert e0~e1} Q_{e0} Q_{e1}!")
    print("  So: sum_{spatial} + sum_{vert} = (1/2) sum_Q (H_Q^2 - H_Q) - sum_{vert} Q_{e0} Q_{e1}!")
    print("  Since -(Q_{e0} Q_{e1} + Q_{e1} Q_{e0}) >= -2 * rho_vert * (Q_{e0} + Q_{e1})? NO: we want LOWER bound on +sum_vert!")
    print("  Use: Q_{e0} Q_{e1} + Q_{e1} Q_{e0} <= +rho_vert * (Q_{e0} + Q_{e1}) (wait: ||Q1 Q2 + Q2 Q1|| <= 2,")
    print("  better: on a vertical pair, (Q_{e0} - Q_{e1})^2 >= 0 => Q_{e0} Q_{e1} + Q_{e1} Q_{e0} <= Q_{e0} + Q_{e1}!)")
    print("  EVEN BETTER: Just use 1-body-weighted Q = C_3 on slice 0 AND slice 1 SEPARATELY (NO vertical bonds inside C_3!),")
    print("  and bound the 1 vertical bond per link directly by -rho_vert * (Q_{e0} + Q_{e1})!!")
    print("  **WHOA!! CHECK THAT 2-LINE EXACT IDENTITY FOR THE 2-SLICE SLAB:**")
    print("    H_{2sl}^2 = H_{2sl} + sum_{spatial e~e'} Q_e Q_{e'} + sum_{vert e0~e1} (Q_{e0} Q_{e1} + Q_{e1} Q_{e0}) + (>=0)")
    print("              >= (2 g_{C_3} - 1) H_{2sl} - u_{1/2}(beta) * H_{2sl}  [since Q_{e0} Q_{e1} + Q_{e1} Q_{e0} >= -u (Q_{e0} + Q_{e1})!]")
    print("              = (2 g_{C_3} - 1 - u_{1/2}(beta)) * H_{2sl}!!")
    print("  HOLD EVERYTHING!! CHECK (2 * g_{C_3} - 1 - u) vs WB-2 THRESHOLD u / sqrt(1 - u^2) RIGHT NOW!!")
    print("  (And ALSO check the exact 6-spin prism gap g_prism(b) just to see!)")

    # 3-spin K_3 bonds: (0,1), (1,2), (2,0)
    bonds_k3 = [(0,1,1.0), (1,2,1.0), (2,0,1.0)]
    # 6-spin prism bonds: top K_3 (0,1,2), bottom K_3 (3,4,5), vertical (0,3),(1,4),(2,5)
    bonds_prism = [(0,1,1.0), (1,2,1.0), (2,0,1.0), (3,4,1.0), (4,5,1.0), (5,3,1.0),
                   (0,3,1.0), (1,4,1.0), (2,5,1.0)]

    print("\n  beta  | u_1/2   | g_K3(Z2) | gam_2sl = 2*g_K3-1-u | g_prism  | WB2_rhs = u/s(1-u^2) | PASS(2g-1-u > rhs)? | PASS(prism)?")
    for beta in [0.65, 0.72, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00]:
        guard()
        u = float(iv(2, beta) / iv(1, beta))
        b = math.atanh(u)
        gk3 = exact_z2_glauber_gap(3, [(i,j,b) for (i,j,_) in bonds_k3], np.zeros(3))
        gp  = exact_z2_glauber_gap(6, [(i,j,b) for (i,j,_) in bonds_prism], np.zeros(6))
        gam_2sl = 2.0 * gk3 - 1.0 - u
        rhs = u / math.sqrt(1.0 - u * u)
        # Note: for prism with 4-block overlap on vertical bonds: if we instead cover vertical bonds by 1-link pairs
        # or take 2*gp - 1 - ...: wait, check exact value of gp!
        print("  %5.2f | %.5f | %.6f | %+.6f             | %.6f | %.6f             | %-19s | 2*gp-1=%+.5f" % (
            beta, u, gk3, gam_2sl, gp, rhs,
            "YES!! (+%.5f)" % (gam_2sl - rhs) if gam_2sl > rhs else "no (%.5f)" % (gam_2sl - rhs),
            2.0*gp - 1.0))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
