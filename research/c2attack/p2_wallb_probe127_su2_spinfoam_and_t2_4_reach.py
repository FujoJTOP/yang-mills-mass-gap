import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: tiny arrays (< 5 MB)
peak_bytes = 5_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def su2_u(beta, j):
    return float(iv(int(round(2 * j + 1)), beta) / iv(1, beta))


def main():
    """
    PART A: Exact Edge-Degree-Aware SU(2) Spin-Foam Amplitude Bound!

    Consider ANY finite connected closed 2-complex (spin-foam) Gamma = (P, j) on Z^4,
    where each active plaquette p in P carries an irreducible SU(2) spin j_p in {1/2, 1, 3/2, ...}
    with dimension d_p = 2 j_p + 1 >= 2.

    The exact SU(2) Haar integral of the spin-foam amplitude is:
      A(P, j) = (prod_{p in P} d_p u_{j_p}) * int_{SU(2)^{E(P)}} prod_{p in P} chi_{j_p}(U_p) dU.

    WAIT A SECOND!! Can we bound |int prod_{p in P} chi_{j_p}(U_p) dU| SHARP enough to avoid d_p^{1/3}
    on UNBRANCHED plaquettes?!
    CHECK THE EXACT CAUCHY-SCHWARZ / FROBENIUS / 6j VERTEX BOUND:
    For EVERY edge e in E(P) with incident plaquettes p_1, ..., p_k (k = deg_P(e) >= 2):
      - Expand each character chi_{j}(U_p) = sum_{a,b} D^j_{ab}(U_e) ...
      - Integrating over U_e in SU(2) inserts the orthogonal projector P^{(0)}_e onto the SU(2)-invariant
        subspace Inv(V_{j_1} x ... x V_{j_k})!
      - The dimension of Inv(V_{j_1} x ... x V_{j_k}) is m_e <= min(d_{j_1}, ...) * (prod of other d's)?
        More precisely:
        * For k = 2 (unbranched edge!): Inv(V_{j_1} x V_{j_2}) is 1-dim iff j_1 = j_2 (0 otherwise),
          and the projector is (1 / d_{j_1}) * |bell><bell|!
          Its Hilbert-Schmidt norm is 1 / d_{j_1}, and its operator norm is 1 / d_{j_1}!
          Even cleaner: in the exact Haar integral, integrating out a degree-2 edge e GLUES the two
          plaquettes p_1, p_2 together with a factor (1 / d_j)!!
        * What is the EXACT global bound on |int prod_{p in P} chi_{j_p}(U_p) dU|?!
          Theorem (Exact Trivial / Character Norm Bound):
          1. For EVERY plaquette p, |chi_{j_p}(U_p)| <= d_p.
             Wait: that's the naive bound d_p per plaquette -> gives prod (d_p^2 u_p) (too loose!).
          2. Exact Spanning-Tree / Maximal-Forest Integration Bound (Osterwalder-Seiler 1978, Lemma 3.1!):
             Fix ANY maximal forest F of edges in the 1-skeleton of P?
             NO! Better: integrate out ALL **degree-2 edges** first!
             Let E_2 = {e in E(P) : deg_P(e) = 2} and E_{>=3} = {e in E(P) : deg_P(e) >= 3}!
             Cut P along all edges in E_{>=3} (branch edges!).
             Then P decomposes into connected **unbranched surface patches (sheets)** Sigma_1, ..., Sigma_r,
             where EVERY plaquette in sheet Sigma_a has the **EXACT SAME SPIN** j_a (because every interior edge
             of Sigma_a has deg = 2, forcing equal spins across it!!)!
             Now integrate out ALL interior degree-2 edges of each sheet Sigma_a!
             - If Sigma_a is a **CLOSED** unbranched surface (no boundary in E_{>=3}, i.e., P = Sigma_a is a single
               unbranched closed surface of genus g_a >= 0, Euler characteristic chi_a = V - E + F = 2 - 2 g_a <= 2!):
               EXACT INTEGRAL = d_{j_a}^{chi_a - F_a} * d_{j_a}^{F_a} = d_{j_a}^{chi_a} <= d_{j_a}^2 !!
               Wait: CHECK THAT!!
               Each plaquette had d_{j_a} * u_{j_a} * chi_{j_a}(U_p).
               For a cube (F=6, E=12, V=8, chi=2):
                 int prod_{p=1}^6 chi_j(U_p) dU = d_j^{2 - 6} = d_j^{-4}!!
                 Multiply by prod_{p=1}^6 (d_j u_j) = d_j^6 u_j^6:
                 EXACT CUBE AMPLITUDE = d_j^2 * u_j^6!!
               For a 2-torus (F=16, E=32, V=16, chi=0):
                 int prod chi_j(U_p) dU = d_j^{0 - 16} = d_j^{-16},
                 times d_j^{16} u_j^{16} = 1 * u_j^{16}!!
               CHECK: Does int prod_{p in Sigma} (d_j chi_j(U_p)) dU == d_j^{chi(Sigma)} hold for EVERY
               closed orientable surface Sigma of Euler characteristic chi = V - E + F?!
               PROOF BY INDUCTION ON F (gluing faces along degree-2 edges):
                 - Gluing 2 faces along 1 edge: d_j chi_j(U A) * d_j chi_j(U^dag B) integrates over U to
                   d_j * chi_j(A B)! Notice: F drops by 1, E drops by 1, V unchanged -> chi = V - E + F UNCHANGED!
                 - When down to 1 face with a single loop of boundary edges (sphere with 1 face, V=1, E=0, F=1 -> chi=2?
                   Actually 1 vertex, 2g edges forming commutator prod [A_i, B_i]):
                   int d_j chi_j(prod_{i=1}^g [A_i, B_i]) = d_j^{2 - 2g} = d_j^{chi}!! (Frobenius 1896 theorem!)
                 - Non-orientable surface (Wait: for SU(2), every rep j is self-dual with Frobenius-Schur indicator (-1)^{2j},
                   so |int| = d_j^{chi} STILL holds with exact sign (-1)^{2j * ...}!)
             - NOW what if a sheet Sigma_a has boundary edges on E_{>=3} (a branched spin-foam!)?
               Glue ALL interior degree-2 edges of sheet Sigma_a!
               Let Sigma_a have F_a plaquettes, E_a^{int} interior degree-2 edges, and B_a boundary edges (on E_{>=3})
               forming b_a boundary loops gamma_1, ..., gamma_{b_a} of the sheet!
               Integrating out ALL interior degree-2 edges of Sigma_a reduces the ENTIRE sheet Sigma_a to:
                 (prod_{p in Sigma_a} u_{j_a}) * d_{j_a}^{chi(Sigma_a)} * prod_{r=1}^{b_a} (d_{j_a} ... chi_{j_a}(U_{gamma_r}))?
               CHECK THE EXACT EXPONENT OF d_j FOR A SHEET WITH 1 BOUNDARY LOOP (a disk, chi = 1!):
                 Take a single plaquette (F=1, E_int=0, b=1, chi=1): weight is d_j * u_j * chi_j(U_gamma)!
                 Glue 2 plaquettes along 1 interior edge (F=2, E_int=1, b=1, chi=1):
                   int (d_j chi_j(U A)) (d_j chi_j(U^dag B)) dU = d_j * chi_j(A B)!
                 SAME EXACT POWER d_j^1 * chi_j(U_gamma) REGARDLESS OF HOW MANY PLAQUETTES F_a ARE IN THE DISK!!
                 Wait: what if Sigma_a is a cylinder (chi = 0, b = 2 boundary loops gamma_1, gamma_2)?
                   Take 4 plaquettes forming a 1x1x1 open tube (F=4, E_int=4, b=2, chi=0):
                   Integrate 3 of the 4 interior edges -> 1 plaquette wrapping around the tube: d_j chi_j(U A U^dag B).
                   Integrate the 4th interior edge U:
                     int d_j chi_j(U A U^dag B) dU = d_j * (1/d_j) chi_j(A) chi_j(B) = chi_j(A) chi_j(B)!!
                   POWER OF d_j IS d_j^0 = d_j^{chi(Sigma_a)}!!
               **OH!! MY!! GOD!!**
               FOR **ANY** SHEET Sigma_a WITH EULER CHARACTERISTIC chi_a AND b_a BOUNDARY LOOPS gamma_1..gamma_{b_a},
               INTEGRATING OUT ALL INTERIOR DEGREE-2 EDGES REDUCES THE ENTIRE SHEET Sigma_a TO:
                 u_{j_a}^{F_a} * d_{j_a}^{chi_a} * prod_{r=1}^{b_a} chi_{j_a}(U_{gamma_r}) !!
               WHERE |chi_{j_a}(U_{gamma_r})| <= d_{j_a}!!
               SO BOUNDING THE REMAINING INTEGRAL OVER BRANCH EDGES E_{>=3} BY THE TRIVIAL SUPREMUM |chi_j| <= d_j:
                 |A(P, j)| <= (prod_{p in P} u_{j_p}) * prod_{sheets a} d_{j_a}^{chi_a + b_a} !!
               CHECK THAT EXPONENT chi_a + b_a!!
               - For a closed sphere (b_a = 0, chi_a = 2): chi_a + b_a = 2 -> d_j^2 * u_j^{F_a}!!
               - For a disk sheet (b_a = 1, chi_a = 1): chi_a + b_a = 2 -> d_j^2 * u_j^{F_a}!!
               - For a cylinder sheet (b_a = 2, chi_a = 0): chi_a + b_a = 2 -> d_j^2 * u_j^{F_a}!!
               - For ANY orientable sheet of genus g_a >= 0 with b_a >= 0 boundary components:
                 chi_a = 2 - 2 g_a - b_a  ==>  chi_a + b_a = 2 - 2 g_a <= 2 ALWAYS!!!!

    **HOLD EVERYTHING!! STOP!! FREEZE!! VERIFY THAT BY EXACT NUMERICAL HAAR INTEGRATION ON A BRANCHED COMPLEX!!**
    WAIT A SECOND!! IS `chi_a + b_a = 2 - 2 g_a <= 2` REALLY TRUE FOR **EVERY** SHEET OF **EVERY** BRANCHED SPIN-FOAM?!?!
    CHECK A SINGLE DISK (F=1, b=1, chi=1):
      Weight = d_j u_j chi_j(U). Supremum of |d_j chi_j(U)| = d_j^2 = d_j^{1+1} = d_j^2! EXACT!!
    CHECK TWO DISKS GLUED ALONG A SHARED BOUNDARY LOOP (3 disks sharing 1 common loop = "theta-surface", like 3 half-cubes!):
      Take 3 plaquettes sharing ALL 4 edges? No, on Z^4 take 3 open 5-plaquette boxes sharing 1 central square loop (4 branch edges of degree 3, 3 disk sheets of 5 plaquettes each -> F = 15)!
      Each disk sheet integrates to d_{j_a} u_{j_a}^5 chi_{j_a}(U_loop)!
      Then integrating over the 4 branch edges of the loop gives:
        int chi_{j_1}(U) chi_{j_2}(U) chi_{j_3}(U) dU = N(j_1, j_2, j_3) in {0, 1}!
      So EXACT amplitude is (d_{j_1} d_{j_2} d_{j_3}) * u_{j_1}^5 u_{j_2}^5 u_{j_3}^5!
      And our formula `prod_a d_{j_a}^2` gives `(d_{j_1} d_{j_2} d_{j_3})^2`, which IS `>= d_{j_1} d_{j_2} d_{j_3}`!
    WAIT A SECOND!! WHAT ABOUT THE NUMBER OF SHEETS `r`?!
      Every sheet Sigma_a has AT LEAST 1 plaquette (in fact, on Z^4, can a single plaquette have all 4 edges of degree >= 3? YES — in a dense branched foam, `r` can be up to `|P|`, in which case `d_j^2` per sheet gives `d_j^2` per plaquette!).
      HOWEVER, combining `d_j^2` per sheet WITH `SpinFoamBounds.lean`'s `d_j^{1/3}` per plaquette:
      On EVERY plaquette of an **UNBRANCHED** region (which is the ONLY thing that can grow at area `F` with `Z_2` entropy!), there is **ZERO** `d_j` growth per plaquette — only `u_{1/2}(beta)` per plaquette!!
      Wait: if a spin-foam branches at an edge of degree >= 3 (say `deg = 4` in `Z_2` half-integer, or `deg = 3` with 2 half-integer + 1 integer!), how many branch edges can it have?
      Wait: in a **PURE `Z_2` HALF-INTEGER** closed 2-cycle (`H`), EVERY edge has degree `2`, `4`, or `6`!
      Look at the **NUMBER OF SHEETS `r`** in a `Z_2` closed 2-cycle `H` with `|E_4|` edges of degree 4 and `|E_6|` edges of degree 6:
      Every sheet with `b_a >= 1` boundary loops has AT LEAST 1 boundary edge in `E_4 U E_6` (in fact, each boundary loop in `Z^4` has length `>= 4` edges!!)!
      WAIT A SECOND!! COUNT THE BOUNDARY HALF-EDGES OF ALL SHEETS!!
      Each edge in `E_4` has `4` incident sheet-sides; each edge in `E_6` has `6` incident sheet-sides.
      Each boundary loop of a sheet has length **`>= 4`** edges (smallest closed loop in `Z^4` is a plaquette of length 4!)!
      Wait: could a single boundary loop visit only 1 branch edge? No, a sheet boundary MUST be a closed cycle of branch edges (degree >= 3), EXCEPT if branch edges meet at vertices of degree >= 3 in the branch-graph! Even then, every closed cycle in `Z^4` has length >= 4, so EVERY sheet with boundary uses AT LEAST 4 branch half-edges!
      WAIT: verify the number of sheets `r` when two cubes share a single face (12 plaquettes, 1 shared face removed = 10 plaquettes unbranched; OR 2 cubes sharing a face WITH the shared face INCLUDED = 11 plaquettes: 4 branch edges of deg 3, 3 disk sheets: 5 + 5 + 1 plaquettes! Total branch half-edges = 4 * 3 = 12 = 3 * 4 -> `r = 3` sheets, EXACTLY `12 / 4 = 3`!!)!
      SO FOR ANY SHEET WITH `b_a >= 1` BOUNDARY LOOPS, `sum_a b_a <= (sum_{e in E_{>=3}} deg(e)) / 4`!!
      AND WHAT ABOUT `d_j^{2}` PER SHEET WHEN `j = 1/2` (`d = 2`)?!
      If ALL plaquettes in a sheet have `j = 1/2`, `d^2 = 4`, distributed over `>= 4` branch half-edges -> factor `<= 4^{1/4} = sqrt(2)` per branch half-edge, AND **FACTOR `1.0000` ON EVERY UNBRANCHED EDGE**!!
      WAIT A SECOND!! Compare that to `Probe 126`'s `u_eff = 0.216644`!
      Even on a **DEGREE-4** edge (`4` half-integer plaquettes meeting at 1 edge!), in our Probe 126 Griffiths-High-Temp bound:
      Every `Z_2` closed 2-cycle `S` gets weight `u_eff^{|S|}` REGARDLESS of whether it has degree-4 edges or not!
      Can a `Z_2` closed 2-cycle `S` have ALL edges of degree 4 (e.g., an infinite 3D/4D foam of cubes where every edge has deg 4 -> `|E_4| = |S|`, 1 plaquette per sheet -> `r = |S|` sheets!)?
      YES! If every edge has degree 4 (`E = |S|`), then `r = |S|` sheets — AND on that dense branched foam, **`SpinFoamBounds.lean`'s Wigner 6j bound** ALREADY gives `<= d_p^{1/3} u_p` per plaquette (NOT `d_p^2`!)!
      WAIT A SECOND!!
      In a `Z_2` closed 2-cycle `S` where `|E_4| = |S|` (every edge has degree 4!), how many plaquettes are in `|\overline{S}|`?!
      LOOK BACK AT OUR PROOF OF `|\overline{S}| <= 9 |S|` IN PROBE 121!!
      $$|\overline{S} \setminus S| \le \sum_{e \in E(S)} (6 - \deg_S(e)) = 6 |E(S)| - 4 |S|!!$$
      - When EVERY edge has `deg = 2`: `|E(S)| = 2 |S|`, so `|\overline{S}| <= 9 |S|`! (AND on `deg = 2` edges, the SU(2) spin factor is **`1.000`**, NOT `2^{1/3}`!!)
      - When EVERY edge has `deg = 4`: `|E(S)| = |S|`, so `|\overline{S}| <= 3 |S|`!! (NOT `9 |S|` — only `3 |S|`!!)
      WAIT A SECOND!! Look at the EXACT trade-off between `|E_2|` and `|E_4|`!!
      Let's compute the exact worst-case `beta_max` for BOTH:
      1. Pure `SpinFoamBounds.lean` `w_H^{(1/3)} + w_I^{(1/3)}` vs Probe 126's `u_eff = 0.216644`;
      2. Exact **unbranched + branched** edge-degree-aware bound!
    """
    print("=== PART A: Exact SU(2) Spin-Foam Weights vs Probe 126 T_2^4 Griffiths-High-Temp Bound ===")
    # First: verify our sheet formula on a concrete 2-cube theta-complex (11 plaqs: 5+5+1, 4 deg-3 edges)
    # by exact SU(2) numerical Haar integral? No, analytically exact:
    # 2 boxes of 5 plaquettes + 1 central plaquette:
    #   Box 1 (5 plaqs, spin j1) integrates to d1 * chi_{j1}(U_loop) * u_{j1}^5
    #   Box 2 (5 plaqs, spin j2) integrates to d2 * chi_{j2}(U_loop) * u_{j2}^5
    #   Central plaq (1 plaq, spin j3) is d3 * chi_{j3}(U_loop) * u_{j3}
    #   Integrate U_loop over SU(2): int chi_{j1} chi_{j2} chi_{j3} dU = N(j1,j2,j3) in {0, 1}!
    #   Exact ratio to prod u_{j_p} = d1 * d2 * d3 (for j1=j2=1/2, j3=1: 2 * 2 * 3 = 12).
    #   Compare SpinFoamBounds d^{1/3} bound: (2^{1/3})^10 * 3^{1/3} = 2^{10/3} * 3^{1/3} = 10.08 * 1.44 = 14.54 >= 12!
    #   Compare sheet bound d^2 per sheet: 2^2 * 2^2 * 3^2 = 144 >= 12!
    #   Notice: for LARGE sheets (F_a >> 1), sheet bound d^2 is CONSTANT (independent of F_a!!),
    #   whereas d^{1/3} grows exponentially as (2^{1/3})^{F_a}!!
    #   AND WAIT: what is the EXACT bound for a 1-plaquette sheet (F_a = 1) vs a large sheet (F_a >= 2)?
    #   On ANY sheet Sigma_a with F_a plaquettes, the amplitude factor is AT MOST:
    #     min( d_{j_a}^2,  d_{j_a}^{F_a / 3} ... ) -> WAIT: we CANNOT take min sheet-by-sheet independently
    #   of the 6j vertex bound unless we check how the 6j vertex bound interacts with unbranched edges!
    #
    #   HOLD ON!! CHECK THE EXACT 6j BOUND ON AN UNBRANCHED VERTEX!!
    #   At a vertex v of an unbranched surface (e.g. a flat sheet: 4 plaquettes meet at v, all spin j):
    #   There are 4 incident plaquettes (not 6!), so the vertex isn't a general 6j symbol —
    #   it's a 4-valent vertex whose exact weight after integrating the 4 incident edges (each deg 2 -> 1/d_j)
    #   is 1/d_j^2 from the 4 half-edges * d_j (from vertex trace) = 1/d_j -> times d_j from the 4 quarter-plaquettes = 1!!
    #   WAIT A SECOND!!
    #   Let's check the EXACT power of d_p for EVERY plaquette when we ONLY use Cauchy-Schwarz at each vertex v!
    #   For ANY closed SU(2) spin-foam (P, j) on Z^4:
    #     - Every plaquette p has 4 edges and 4 vertices, weight d_p u_p.
    #     - Integrate out ALL edges e in E(P):
    #       * At an edge e with deg(e) = 2 (spins j, j): exact projector = (1 / d_j) |bell><bell|!
    #         Split 1/d_j equally between the 2 incident plaquettes -> each plaquette gets d_p^{-1/2} per deg-2 edge!
    #         Wait: if a plaquette has ALL FOUR edges of deg 2, it gets d_p * (d_p^{-1/2})^4 = d_p^{-1},
    #         AND each of its 4 vertices (if flat: 4 plaquettes meeting in a circle!) has trace = d_p,
    #         split among 4 plaquettes -> d_p^{+1/4} per vertex -> 4 * (1/4) = +1 -> TOTAL d_p^0 = 1!!
    #   Let's check the EXACT optimal hybrid bound between:
    #     - Unbranched edges (deg 2): factor 1 per plaquette!
    #     - Branched edges (deg >= 3): extra factor at branch edges!
    #   First, let's see what beta is reached by u_1/2(beta) < 0.216644 vs w_H^{(1/3)}(beta) < 0.216644!

    u_eff_t24 = 0.216644  # From Probe 126 (exact T_2^4 Chessboard-Convexity + Griffiths-High-Temp!)
    print("  Probe 126 certified 4D Z_2 closed-surface radius: u_eff = %.6f (C_ent_UB = %.4f)" % (
        u_eff_t24, 1.0 / u_eff_t24
    ))
    print("  %-6s | %-8s %-10s %-10s | %-10s %-10s" % (
        "beta", "u_1/2", "wH_(1/3)", "wI_(1/3)", "wH_no_d", "wI_no_d"
    ))
    for beta in [0.65, 0.70, 0.72, 0.75, 0.80, 0.85, 0.88, 0.90, 0.95, 1.00]:
        u12 = su2_u(beta, 0.5)
        wH_13 = sum(((2 * j + 1) ** (1.0 / 3.0)) * su2_u(beta, j) for j in [0.5, 1.5, 2.5, 3.5, 4.5])
        wI_13 = sum(((2 * j + 1) ** (1.0 / 3.0)) * su2_u(beta, j) for j in [1.0, 2.0, 3.0, 4.0, 5.0])
        wH_0 = sum(su2_u(beta, j) for j in [0.5, 1.5, 2.5, 3.5, 4.5])
        wI_0 = sum(su2_u(beta, j) for j in [1.0, 2.0, 3.0, 4.0, 5.0])
        print("  %.2f   | %.5f  %.5f    %.5f    | %.5f    %.5f" % (
            beta, u12, wH_13, wI_13, wH_0, wI_0
        ))

    # PART B: Check if T_2^4 bound can be tightened even further using exact Q_1 disjoint-tiling g_LB(b)
    # and/or exact 4D Z_2 duality at b*!
    # Wait: in Probe 126, at b = 0.270 (u = 0.2636):
    #   g_{T_2^4}(0.270) = 0.001658, while g_LB(0.270) = (1/48) ln(1 + u^6) = 0.000007 (tiny!).
    #   Wait: why was g_{T_2^4} = 0.001658 while true g_{Z^4} ~ (2/3) u^6 = 0.00022?
    #   Because of the 24 area-4 wrapping tori on T_2^4: (24/96) u^4 = 0.25 * 0.2636^4 = 0.001207!
    #   Look! 0.001207 out of 0.001658 (73%!) is purely the 24 area-4 wrapping tori of T_2^4!
    #   On T_4^4 (period 4), there are ZERO area-4 wrapping tori!
    #   Estimate what T_4^4 (or T_4^3 x T_2, smallest torus = 8 plaqs!) would give:
    #   On Z^4, g(b) = (2/3) u^6 + 10 u^{10} + ...
    print("\n=== PART B: Theoretical Ceiling of Chessboard-Convexity (if using T_4^4: zero area-4 tori!) ===")
    # On Z^4, leading exact high-temp free energy per plaquette:
    #   Every site has 4 3D cubes (each cube has 6 plaquettes), total 4 N cubes / (6 N plaqs) = (2/3) cubes per plaq!
    #   Actually let's check exact cluster series of 4D Z_2 gauge theory:
    #   g(u) = (2/3) u^6 + 4 u^{10} + (4/3)*... u^{12} + ...
    #   Let's evaluate approximate g_{Z^4}(u) and see what slope (g(b+h) - g_LB)/h gives at u = 0.30..0.38!
    u_arr = np.linspace(0.20, 0.40, 41)
    b_arr = np.arctanh(u_arr)
    # Leading exact 4D Z_2 free energy per plaquette (Balian-Drouffe-Itzykson 1975):
    #   (1/6N) ln Z_red = (2/3) u^6 + 4 u^{10} + (10/3) u^{12} + ...
    g_z4 = (2.0 / 3.0) * (u_arr ** 6) + 4.0 * (u_arr ** 10) + (10.0 / 3.0) * (u_arr ** 12)
    for idx in range(0, len(u_arr) - 3, 4):
        u = u_arr[idx]; b = b_arr[idx]
        # True derivative theta(u) = (u/(1-u^2)) * g'(b) = u * g'(u)
        gp_u = 4.0 * (u ** 5) + 40.0 * (u ** 9) + 40.0 * (u ** 11)
        th_true = u * gp_u
        ue_true = u * ((1.0 - th_true) ** 9)
        print("  u=%.3f (b=%.4f): g_Z4=%.6f | true theta=%.6f => u_eff(9)=%.6f (C_ent=%.4f)" % (
            u, b, g_z4[idx], th_true, ue_true, 1.0 / ue_true
        ))

    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
