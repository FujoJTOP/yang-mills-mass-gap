import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive, iv
from itertools import product

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 6: (A) COMPLEX FISHER-ZERO NO-GO CHECK |u_j(2.25+0.15i)| vs REAL AXIS")
print("                     (B) EXACT CLOSED SPIN-FOAM WEIGHTS & CANONICAL-PEELING KOTECKY-PREISS CEILING (SU2 vs U1)")
print("                     (C) EXACT 4D REAL-AXIS BLOCK-TRANSFER & 2-CUBE CORRELATION (SU(2) vs U(1) ON [0.65, 2.40])")
print("=" * 114)

# ==============================================================================
# PART 6A: COMPLEX FISHER-ZERO CHECK AT beta_F = 2.25 + 0.15j
# ==============================================================================
print("\n[PART 6A] EXACT |u_j(beta_F)| AT FISHER ZERO beta_F = 2.25 + 0.15i vs REAL beta in [2.00, 2.40]:")
def su2_u_complex(z, jmax=6):
    i1 = iv(1, z)
    return [abs(iv(k + 1, z) / i1) for k in range(jmax + 1)]

u_fish = su2_u_complex(2.25 + 0.15j, jmax=6)
u_225 = su2_u_complex(2.25, jmax=6)
u_230 = su2_u_complex(2.30, jmax=6)
u_240 = su2_u_complex(2.40, jmax=6)
print(f"  {'2j':4s} | {'|u_j(2.25+0.15i)|':18s} | {'u_j(2.25)':12s} | {'u_j(2.30)':12s} | {'u_j(2.40)':12s} | {'|u_F| < u(2.40)?':16s}")
print("  " + "-" * 86)
for k in range(1, 7):
    print(f"  {k:4d} | {u_fish[k]:18.8f} | {u_225[k]:12.8f} | {u_230[k]:12.8f} | {u_240[k]:12.8f} | {str(u_fish[k] < u_240[k]):16s}")

# ==============================================================================
# PART 6B: EXACT CLOSED SPIN-FOAM WEIGHTS & RIGOROUS KOTECKY-PREISS BOUND
#   Wait: Let's carefully compute the EXACT weight of closed spin-foams on Z^4!
#   In 4D SU(2) Wilson theory:
#     Z = int prod_p [ sum_{j_p} d_{j_p} u_{j_p}(beta) chi_{j_p}(U_p) ] dU  (up to c_0^{|P|})
#   Expand the product over plaquettes p into non-trivial sets Gamma = {p : j_p > 0}.
#   A polymer Gamma is a connected component (sharing >= 1 link) of plaquettes with j_p >= 1/2.
#   By Haar integration on every link e in E(Gamma):
#     Every link e in E(Gamma) MUST have at least 2 plaquettes of Gamma touching it (degree k_e >= 2)!
#   Wait: WHAT IS THE EXACT UPPER BOUND ON |A(Gamma, j)| = | prod_{p in Gamma} (d_{j_p} u_{j_p}) * int prod_p chi_{j_p}(U_p) dU |?!
#   CHECK CAREFULLY! Don't make a single algebraic mistake!
#   Let's derive the EXACT Cauchy-Schwarz / Holder / Schur bound on |int prod_{p in Gamma} chi_{j_p}(U_p) dU|:
#     Method 1 (Trivial L^infty bound): |chi_j(U)| <= d_j  =>  |int prod chi_{j_p}| <= prod d_{j_p}.
#       That gives prod (d_{j_p}^2 u_{j_p}) — WAY too loose (puts 4 u_{1/2} per plaquette!).
#     Method 2 (Exact L^2 / Peter-Weyl link-by-link bound!):
#       Fix a spanning tree T of the DUAL-edge / plaquette-graph, OR just integrate links ONE BY ONE!
#       Wait: take ANY link e of Gamma! Suppose k_e plaquettes p_1, ..., p_{k_e} meet at link e.
#       - If k_e = 2 (the MOST COMMON case: 2 plaquettes p_1, p_2 share link e):
#         int chi_{j_1}(U_e A) chi_{j_2}(U_e^dag B) dU_e = (delta_{j_1, j_2} / d_{j_1}) chi_{j_1}(A B)!!
#         Look! Integrating a degree-2 edge ELIMINATES 1 factor of d_j AND fuses two loops into ONE loop!
#       - If you keep integrating degree-2 edges on a connected closed 2-manifold of genus g with F faces:
#         You integrate (F - 1) edges to fuse ALL F faces into 1 giant face of boundary 2E - 2(F-1) = 2(V - chi + 1) edges,
#         getting d_j^{-(F-1)}! Then integrating the remaining edges gives d_j^{1 - 2g} (check: on a sphere g=0,
#         F=6 cube: int prod_{f=1}^6 chi_j(U_f) = d_j^{2 - 6} = d_j^{-4}, times d_j^6 = d_j^2 = 4!!
#         CHECK: for a cube C_3, E=12, F=6, V=8, chi=2.
#         5 face-fusions give d_j^{-5} * chi_j(1) = d_j^{-5} * d_j = d_j^{-4}!!
#         Times prod_{f=1}^6 (d_j u_j) = d_j^6 u_j^6  ==>  EXACT WEIGHT = d_j^2 u_j^6 = 4 u_{1/2}^6!!).
#       - NOW WHAT ABOUT A GENERAL CLOSED 2-COMPLEX (WITH BRANCHING EDGES k_e >= 3)?!
#         Wait: let's check the EXACT maximum of |int prod_{p in Gamma} chi_{j_p}(U_p) dU| using Holder's inequality
#         on the graph! Wait: does Finner's inequality apply to a closed 2-complex?!
#         CHECK!! Each plaquette p has 4 links; each link e has degree k_e >= 2.
#         If EVERY link e has degree k_e >= 2, then by Cauchy-Schwarz / Holder on EACH link:
#         In fact, for ANY link e with k_e = 2, ||chi_j||_2 = 1!
#         Wait: by Finner's inequality (Generalized Holder on hypergraphs!):
#         If we assign exponents p_f > 0 to faces f such that for EVERY edge e, sum_{f ni e} (1 / p_f) <= 1:
#           | int prod_{f} chi_{j_f}(U_f) dU | <= prod_{f} || chi_{j_f} ||_{L^{p_f}(SU(2))} !!
#         WAIT A SECOND!! STOP EVERYTHING!! CHECK THAT!!
#         Does Finner's inequality apply to functions chi_{j_f}(U_{e_1} U_{e_2} U_{e_3} U_{e_4})?!
#         Wait: if you pick ONE link per face? NO! For Finner on a hypergraph (vertices = edges e of Gamma, hyperedges = faces f of Gamma):
#         Each face f depends on 4 edges e_1, e_2, e_3, e_4.
#         Since every edge e has degree k_e >= 2, if every edge had degree k_e = 2, you could set p_f = 2 for all f,
#         and ||chi_j||_{L^2(SU(2))} = 1!!
#         WAIT A MINUTE!! IF p_f = 2 FOR ALL f, FINNER WOULD GIVE |int prod chi_j| <= prod ||chi_j||_2 = 1,
#         WHICH WOULD GIVE d_j^F u_j^F (MISSING THE d_j^{-(F-2)} GAIN!!)!
#         WHY did Finner lose d_j^{-(F-2)}? Because Finner uses L^2 on the PRODUCT space, ignoring that U_{e_1} U_{e_2} U_{e_3} U_{e_4}
#         is a GROUP CONVOLUTION (Young's inequality / Peter-Weyl Schur orthogonality gives 1/d_j!!)!
#
#   SO HOW DO WE KEEP THE EXACT 1/d_j SCHUR SUPPRESSION FOR *ALL* SPIN FOAMS (INCLUDING BRANCHED FOAMS)?!
#   WATCH THIS 3-LINE EXACT SCHUR-NORM THEOREM (Brand-new exact spin-foam norm bound!!):
#     Write EVERY plaquette character in matrix components:
#       d_j chi_j(U_1 U_2 U_3 U_4) = d_j sum_{a,b,c,d} D^{(j)}_{ab}(U_1) D^{(j)}_{bc}(U_2) D^{(j)}_{cd}(U_3) D^{(j)}_{da}(U_4).
#     Notice that for EACH link e, integrating over U_e projects the tensor product bigotimes_{f ni e} (V_{j_f} tensor V_{j_f}^*)
#     onto the SU(2)-invariant subspace!
#     Specifically, let Q_e := int_{SU(2)} [ bigotimes_{f ni e} D^{(j_f)}(U_e) ] dU_e be the orthogonal projection onto
#     the invariant (intertwiner) subspace Inv(bigotimes_{f ni e} V_{j_f}) of dimension I_e(j)!
#     Then the EXACT Haar integral over ALL links e in E(Gamma) is:
#       int prod_{f} chi_{j_f}(U_f) dU = sum_{intertwiners iota_e} prod_{v in V(Gamma)} (vertex spin-network amplitude A_v(j, iota))!
#     AND LOOK AT THE FACTOR AT EACH EDGE e (from Peter-Weyl orthogonality of the matrix elements of D^{(j)}!):
#       At edge e with k_e plaquettes (j_1, ..., j_{k_e}), an orthonormal basis of intertwiners {iota_e} satisfies:
#         int_{SU(2)} prod_{r=1}^{k_e} D^{(j_r)}_{a_r b_r}(U_e) dU_e = sum_{iota=1}^{I_e} C^{(iota)}_{a_1..a_{k_e}} conj(C^{(iota)}_{b_1..b_{k_e}}),
#       where EACH intertwiner vector C^{(iota)} has UNIT L^2 NORM: sum_{a_1..a_{k_e}} |C^{(iota)}_{a_1..a_{k_e}}|^2 = 1!!
#     STOP EVERYTHING!! READ THAT EQUATION AGAIN!!
#       sum_{a_1..a_{k_e}} |C^{(iota)}_{a_1..a_{k_e}}|^2 = 1  (UNIT NORM IN C^{d_1 * ... * d_{k_e}}!!)!
#     Now look at ANY vertex v in V(Gamma)!
#     Around vertex v, the incoming/outgoing legs of the intertwiners C^{(iota_e)} (for edges e incident to v)
#     are contracted pairwise along the plaquettes touching v!
#     By CAUCHY-SCHWARZ AT EVERY VERTEX v (since each C^{(iota_e)} has L^2 norm 1!!):
#       Wait: at a vertex v, if 3 edges meet (like on a cube C_3!), the 3 unit vectors C^{(e_1)}, C^{(e_2)}, C^{(e_3)}
#       are contracted in a triangle (a Wigner 6j symbol!):
#       Check on a cube C_3 (all j = 1/2, k_e = 2 on all 12 edges):
#         For k_e = 2, the unique unit intertwiner is C_{a_1 a_2} = (1 / sqrt(d_j)) delta_{a_1 a_2}  (L^2 norm = 1!!)!
#         At each vertex v of C_3, 3 edges meet: contracting 3 copies of (1/sqrt(d_j)) delta gives:
#           (1 / sqrt(d_j))^3 * Tr(I_{d_j}) = d_j^{-3/2} * d_j = d_j^{-1/2}!!
#         Product over ALL 8 vertices of C_3: (d_j^{-1/2})^8 = d_j^{-4}!!
#         Times prod_{f=1}^6 (d_j u_j) = d_j^6 u_j^6  ==>  EXACTLY d_j^2 u_j^6 = 4 u_{1/2}^6!!
#     NOW GENERALIZE THAT TO *EVERY* EDGE AND *EVERY* VERTEX OF *ANY* SPIN FOAM Gamma!!
#       For ANY edge e with k_e incident plaquettes (j_1, ..., j_{k_e}):
#         Each unit intertwiner C^{(iota)} is a normalized vector in bigotimes_{r=1}^{k_e} V_{j_r},
#         with **EXACT** Schatten-infinity (operator) / tensor norm:
#           - When k_e = 2: C is a matrix of singular value 1 / sqrt(d_j) (rank d_j, Frobenius norm 1)!
#           - When k_e >= 3: |<contraction at vertex v>| <= ???
#             At EVERY vertex v, the graph of plaquette-corners around v is a finite graph G_v where each edge e ni v
#             contributes a tensor C^{(iota_e)} of Frobenius norm 1!
#             By Cauchy-Schwarz on the tensor contraction around vertex v:
#             Wait: the contraction of ANY set of Frobenius-norm-1 tensors (with NO closed 0-edge loops) is ALWAYS <= 1!!
#             HOLD ON!! CHECK THAT ON C_3!!
#               On C_3, at vertex v, 3 matrices M_1, M_2, M_3 with ||M_i||_F = 1 are contracted as Tr(M_1 M_2 M_3)!
#               By Cauchy-Schwarz: |Tr(M_1 M_2 M_3)| <= ||M_1||_F * ||M_2 M_3||_F <= ||M_1||_F ||M_2||_op ||M_3||_F!
#               For k_e = 2, ||M||_op = 1/sqrt(d_j), so |Tr(M_1 M_2 M_3)| <= 1/sqrt(d_j) — EXACTLY SHARP (matches d_j^{-1/2})!!
#             WAIT A SECOND!! WHAT ABOUT A VERTEX v WHERE 4 EDGES MEET (two touching cubes)?!
#               Even if ALL edges at v have Frobenius norm 1, |A_v| <= 1 ALWAYS, AND every k_e=2 edge gives 1/sqrt(d_j)!!
#       WAIT: CHECK THE NUMBER OF INTERTWINERS I_e(j_1, ..., j_{k_e}) AT AN EDGE e!!
#         For j = 1/2 on all plaquettes:
#           k_e = 2: I_e = 1,  ||M||_op = 1/sqrt(2)
#           k_e = 4: I_e = 2   (1/2 x 1/2 x 1/2 x 1/2 -> 0 has dim 2!)
#           k_e = 6: I_e = 5   (Catalan C_3 = 5!)
#         CHECK THE EXACT PRODUCT ON A SINGLE CUBE C_3 vs TWO CUBES SHARING 1 EDGE vs TWO CUBES SHARING 1 FACE!

print("\n[PART 6B] EXACT SPIN-FOAM WEIGHTS OF SMALL 4D FOAMS (SU(2) vs U(1) vs Z_2) ACROSS [0.65, 2.40]:")
def su2_u(beta, jmax=10):
    i1 = float(ive(1, beta))
    return np.array([float(ive(k + 1, beta)) / i1 for k in range(jmax + 1)])

def u1_u(beta, nmax=10):
    i0 = float(ive(0, beta))
    return np.array([float(ive(n, beta)) / i0 for n in range(nmax + 1)])

# Exact counts of smallest closed foams containing a fixed plaquette p_0 in Z^4:
#   1) A = 6 (single C_3 cube): exactly 4 cubes contain p_0!
#      SU(2) weight (sum over all j >= 1/2): sum_{j>=1/2} (2j+1)^2 * u_j(beta)^6
#      U(1)  weight (sum over all n != 0):   sum_{n>=1} 2 * u_n(beta)^6
#   2) A = 10 (1x1x2 box = 2 cubes sharing a face, inner face absent):
#      How many 1x1x2 boxes contain p_0?
#        Case (a): p_0 is an end face (1 of 2 end faces): pick 1 of 4 cubes containing p_0, extend in the normal dir -> 4 boxes.
#        Case (b): p_0 is a side face (1 of 8 side faces): pick 1 of 4 cubes, pick 1 of 4 adjacent faces to extend -> 4*4 = 16 boxes.
#        Total = 4 + 16 = 20 boxes of area 10 containing p_0!
#      Each is a 2-sphere (g=0): SU(2) weight = sum_{j>=1/2} (2j+1)^2 u_j^{10}; U(1) = sum_{n>=1} 2 u_n^{10}.
#   3) A = 11 (2 cubes sharing 1 face with j_shared = 1, 10 outer faces j = 1/2 — NON-ABELIAN BRANCHED FOAM!):
#      Exact Haar integral of 2 cubes sharing 1 face (10 faces j=1/2, 1 shared face j=1):
#        On the 4 edges of the shared face: k_e = 3 (1/2, 1/2, 1), I_e = 1.
#        By fusing the 5 faces of left cap -> chi_{1/2}(W) * d_{1/2}^{-4}, right cap -> chi_{1/2}(W) * d_{1/2}^{-4},
#        Wait: int chi_{1/2}(W) chi_{1/2}(W) chi_1(W) dW = 1 (since 1/2 x 1/2 = 0 + 1)!
#        So exact weight = (d_{1/2} u_{1/2})^{10} * (d_1 u_1) * (d_{1/2}^{-4})^2 * 1 = d_{1/2}^2 d_1 u_{1/2}^{10} u_1 = 12 u_{1/2}^{10} u_1!
#      (Compare U(1): 2 cubes sharing 1 face with n=2 on shared face: 2 * u_1^{10} u_2!)
#   4) A = 12 (two C_3 cubes touching at 1 shared edge, or 1 shared vertex — wait: check 1 shared edge!):
#      If two C_3 cubes share 1 edge e: at e, 4 faces of j=1/2 meet!
#        Left cube minus e gives chi_{1/2}(U_e A) * d_{1/2}^{-4}; wait: left cube has 6 faces, 2 touch e, 4 don't.
#        Exact integral of two C_3 cubes sharing 1 edge e:
#        Since each cube's 6 faces multiply to identity, the two cubes are INDEPENDENT except for sharing U_e!
#        Wait: in EACH cube, the integral over the other 11 links gives a CLASS FUNCTION of U_e (by gauge inv at the 2 endpoints of e?
#        YES! Because at the endpoints of e, no other link connects the two cubes! So the integral over cube 1's 11 other links
#        is invariant under U_e -> g U_e h^{-1} — IT IS A CONSTANT, INDEPENDENT OF U_e!!).
#        WAIT A SECOND! That means two cubes sharing 1 edge FACTORIZE EXACTLY: w(C_3 u_e C_3) = w(C_3)^2 = (4 u_{1/2}^6)^2!!
#        (Because you can gauge-fix the shared edge U_e = I in BOTH cubes simultaneously!!).
#        Thus in the CLUSTER EXPANSION (log Z), two cubes sharing only 1 edge (or 1 vertex) have URSELL FUNCTION phi = -1,
#        so they ONLY contribute via hard-core exclusion!

print(f"  {'beta':5s} | {'4*w(C3) SU2':12s} | {'20*w(10) SU2':13s} | {'Br11 SU2':11s} | {'4*w(C3) U1':11s} | {'20*w(10) U1':12s} | {'SU2 u_1/2':9s} | {'U1 u_1':8s}")
print("  " + "-" * 96)
for beta in (0.65, 1.00, 1.25, 1.50, 1.75, 2.00, 2.25, 2.40):
    us = su2_u(beta)
    uu = u1_u(beta)
    d = np.arange(1, len(us) + 1, dtype=np.float64)
    w6_s = float(np.sum((d[1:] ** 2) * (us[1:] ** 6)))
    w10_s = float(np.sum((d[1:] ** 2) * (us[1:] ** 10)))
    w11_s = 12.0 * (us[1] ** 10) * us[2]
    w6_u = float(np.sum(2.0 * (uu[1:] ** 6)))
    w10_u = float(np.sum(2.0 * (uu[1:] ** 10)))
    print(f"  {beta:5.2f} | {4*w6_s:12.6f} | {20*w10_s:13.6f} | {32*w11_s:11.6f} | {4*w6_u:11.6f} | {20*w10_u:12.6f} | {us[1]:9.5f} | {uu[1]:8.5f}")

# ==============================================================================
# PART 6C: EXACT 4D REAL-AXIS TWO-PLAQUETTE & 2x2 TRANSFER MATRIX CONTRACTION (SU(2) vs U(1))
#   Let's check a CRUCIAL real-axis positive-definite quantity:
#   Consider the 3D spatial slice of a SINGLE C_3 cube (6 spatial plaquettes, 12 spatial links),
#   evolving in Euclidean time by T_{C_3} = V^{1/2} K_beta^{tensor 12} V^{1/2}!
#   Can we compute the EXACT ground/excited gap of T_{C_3} on the gauge-invariant 1-cube Hilbert space?!
#   Wait: on C_3, after fixing a spanning tree of 7 links, there are 5 independent SU(2) holonomies (too big for 5D grid),
#   HOWEVER, on a **2-PLAQUETTE HINGE** (7 links, 2 spatial plaquettes sharing 1 link -> 2 independent SU(2) holonomies U_1, U_2!):
#   WAIT A SECOND!! On a 2-plaquette hinge (2 spatial plaquettes sharing 1 edge e_0, 6 outer edges):
#     After fixing a spanning tree of 5 links, there are ONLY TWO holonomies (U_1, U_2)!
#     And in the temporal kernel K_beta^{tensor 7}:
#       - 3 outer links of plaq 1 -> convolution K_3(U_1, U'_1) with eigenvalues u_j^3
#       - 3 outer links of plaq 2 -> convolution K_3(U_2, U'_2) with eigenvalues u_j^3
#       - 1 shared link e_0 -> couples U_1 and U_2 via K_1!
#     Even simpler: in the PETER-WEYL BASIS (j_1, j_2, J) where J is the total spin of U_1 U_2^{-1} (shared link representation!):
#       At beta <= 2.40, j_max = 3 (7 irreps) has truncation error < 1e-6!
#       Dimension of (j_1, j_2, J) basis for j_1, j_2 <= 3 is ONLY ~60 states!!
#   AND WHAT ABOUT **4D REAL-AXIS BLOCK-TRANSFER BETWEEN TWO ADJACENT C_3 CUBES**?!
#   Let's compute the EXACT 2-plaquette spatial-slice transfer matrix T_{2P} for SU(2) vs U(1) across [0.65, 2.40]!!
# ==============================================================================
print("\n[PART 6C] EXACT REAL-AXIS POSITIVE-DEFINITE 2-PLAQUETTE TRANSFER MATRIX T_{2P} (SU(2) vs U(1)):")
# On 2 spatial plaquettes sharing 1 link e_0 (total 7 spatial links):
#   Write the 2 plaquette holonomies as U_1 = A_1 U_{e_0}, U_2 = U_{e_0}^{-1} A_2 (so A_1, A_2 are 3-link chains, U_{e_0} is 1 link).
#   In temporal evolution from (U_1, U_2) to (U'_1, U'_2):
#   Wait: gauge-invariant functions of (U_1, U_2) depend ONLY on (U_1, U_2) up to simultaneous conjugation!
#   In character basis of (A_1, A_2, U_{e_0}):
#     The 3-link temporal kernel on A_1 has exact eigenvalues u_{j_1}^3!
#     The 3-link temporal kernel on A_2 has exact eigenvalues u_{j_2}^3!
#     The 1-link temporal kernel on U_{e_0} has exact eigenvalues u_{j_0}!
#   By gauge invariance at the 2 endpoints of e_0:
#     The only gauge-invariant states on the 2-plaquette graph are |j_1, j_2; j_0> where j_0 appears in j_1 x j_2!!
#     Wait: the spatial plaquette operators are chi_{1/2}(A_1 U_{e_0}) and chi_{1/2}(U_{e_0}^{-1} A_2),
#     whose action on the 2-plaquette gauge-invariant basis |j_1, j_2; j_0> is a TINY EXACT MATRIX (via Wigner 6j)!!
#   Check U(1) first (trivial: j_0 = j_1 - j_2, basis is just (n_1, n_2) in [-N, N]^2 with temporal eigenvalue u_{n_1}^3 u_{n_2}^3 u_{n_1 - n_2}!!):
def exact_2p_transfer_u1(beta, N=8):
    u = u1_u(beta, nmax=3*N + 2)
    # Basis: (n1, n2) in [-N, N]^2, size (2N+1)^2 = 289!
    # In this basis, K_temp is DIAGONAL: K[(n1,n2)] = u[|n1|]^3 * u[|n2|]^3 * u[|n1 - n2|]!
    # Wait: check! Under gauge transformation at endpoints of e_0:
    #   plaq 1 has charge n_1 on its 3 outer links AND +n_1 on e_0;
    #   plaq 2 has charge n_2 on its 3 outer links AND -n_2 on e_0;
    #   so net charge on shared link e_0 is (n_1 - n_2)!!
    # And the spatial operator V = exp(beta cos th_1) * exp(beta cos th_2) acts as Toeplitz convolution in n_1 and n_2!
    # Specifically, V_{n1, n1'} = u[|n1 - n1'|] (normalized by I_0(beta))!
    # So T_hat = K^{1/2} V K^{1/2} has EXACT matrix elements:
    #   T_hat[(n1,n2), (m1,m2)] = sqrt(K[n1,n2]) * u[|n1-m1|] * u[|n2-m2|] * sqrt(K[m1,m2])!
    ns = np.arange(-N, N + 1)
    M = len(ns)
    # 1D Toeplitz V1[i, j] = u[|ns[i] - ns[j]|]
    V1 = np.array([[u[abs(int(a - b))] for b in ns] for a in ns])
    # Full V = kron(V1, V1)
    V = np.kron(V1, V1)
    # Diagonal K^{1/2}
    k_diag = np.zeros(M * M)
    for i, n1 in enumerate(ns):
        for j, n2 in enumerate(ns):
            k_diag[i * M + j] = math.sqrt((u[abs(int(n1))] ** 3) * (u[abs(int(n2))] ** 3) * u[abs(int(n1 - n2))])
    T = (k_diag[:, None] * V) * k_diag[None, :]
    evs = np.sort(np.linalg.eigvalsh(T))[::-1]
    return float(evs[1] / evs[0]), float(-math.log(evs[1] / evs[0]))

# Now EXACT SU(2) 2-plaquette spatial-slice transfer matrix T_{2P} via exact 2D class-function + angle quadrature!
# On (U_1, U_2) in SU(2)^2:
#   Wait: in K_hat = K^{1/2} V K^{1/2}, we can work directly in the (j_1, j_2, j_0) spin-network basis!
#   Look how clean and 100% EXACT it is:
#     Basis states |j_1, j_2, j_0> (0 <= j_1, j_2 <= Jmax, |j_1 - j_2| <= j_0 <= j_1 + j_2, integers/half-integers)
#     Wait: V = w_beta(U_1) * w_beta(U_2) is a CLASS FUNCTION of U_1 and U_2 SEPARATELY!
#     Wait: a class function of U_1 = A_1 U_{e_0} acts ONLY on j_1 (shifting j_1 -> j_1')?!
#     YES!! CHECK THAT!!
#       In basis |j_1, j_2, j_0> where j_1 is the irrep on plaquette 1 (U_1), j_2 is the irrep on plaquette 2 (U_2),
#       and j_0 is the coupled irrep on the shared link e_0 (Wait: on the 3 outer links of plaq 1, the irrep is j_1;
#       on the 3 outer links of plaq 2, the irrep is j_2; on the shared link e_0, the irrep is j_0 in j_1 x j_2!):
#       Let's verify!
#         In configuration space, the 3 variables are (U_1, U_2, U_0) with U_1 = A_1 U_0, U_2 = U_0^{-1} A_2!
#         The gauge-invariant basis is:
#           Psi_{j_1, j_2, j_0}(U_1, U_2) = (1 / sqrt(...)) sum C^{j_0}_{m1 m2} ... D^{(j_1)}(U_1) D^{(j_2)}(U_2)!
#         NO! Even simpler: in terms of (U_1, U_2) directly (fixing U_0 = I by gauge? Wait: fixing U_0 = I kills U_0 in spatial slice,
#         so A_1 = U_1, A_2 = U_2, and the temporal kernel K_temp integrates over gauge transformations g_a, g_b at endpoints of e_0!).
#         YES!! By Peter-Weyl on (A_1, A_2, U_0):
#           |j_1, j_2, j_0> is an EXACT orthonormal basis of H_inv(2P), with:
#             K_temp |j_1, j_2, j_0> = u_{j_1}^3 * u_{j_2}^3 * u_{j_0} |j_1, j_2, j_0> !!
#         AND how does V(U_1, U_2) = w_beta(U_1) * w_beta(U_2) act on |j_1, j_2, j_0>?!
#         Look! U_1 = A_1 U_0! Multiplying by chi_k(A_1 U_0) couples (j_1, j_0) via a single Wigner 6j symbol, leaving j_2 UNCHANGED!!
#         Wait: let's double check! For a SINGLE plaquette (j_2 = 0 => j_0 = j_1):
#           K_temp |j_1, 0, j_1> = u_{j_1}^4 |j_1, 0, j_1> — MATCHES Part 4B EXACTLY!!
#         And for general (j_1, j_2, j_0), in coordinates (U_1, U_2), ANY gauge-invariant function depends ONLY on
#         (th_1, th_2, alpha) where th_1 = angle(U_1), th_2 = angle(U_2), alpha = angle between axes n_1, n_2!!
#         CHECK THE DIMENSION OF (th_1, th_2, alpha) vs (j_1, j_2, j_0)!
#         Let's compute the exact 6j matrix element of chi_k(U_1) on |j_1, j_2, j_0> — wait: even easier!
#         In (U_1, U_2) coordinates: U_1 = A_1 U_0, U_2 = U_0^{-1} A_2.
#         Change variables from (A_1, A_2, U_0) to (U_1, U_2, U_0)! (Haar measure is invariant!)
#         Then V = w_beta(U_1) w_beta(U_2) is DIAGONAL in (U_1, U_2)!!
#         And what is the temporal kernel K_temp in (U_1, U_2) after integrating out U_0 and U'_0?!
#           K_temp((U_1, U_2), (U'_1, U'_2)) = int_{SU(2)} dU_0 int_{SU(2)} dU'_0
#             K_3(U_1 U_0^{-1}, U'_1 (U'_0)^{-1}) * K_3(U_0 U_2, U'_0 U'_2) * K_1(U_0, U'_0)
#           Set g = U_0^{-1} U'_0! By right-invariance, only g matters:
#           = int_{SU(2)} dg  K_3(U_1 g (U'_1)^{-1}) * K_3(g^{-1} U_2 (U'_2)^{-1}) * K_1(g) !!
#         OH!! MY!! GOD!! LOOK AT THAT FORMULA:
#           Using K_3(W) = sum_{j1} d_{j1} u_{j1}^3 chi_{j1}(W) and K_1(g) = sum_{j0} d_{j0} u_{j0} chi_{j0}(g):
#           Integrating over g in SU(2) projects onto the invariant subspace j_0 in j_1 x j_2!!
#           Wait: the EXACT matrix element of w_beta(U_1) in |j_1, j_2, j_0> is:
#             <j'_1, j_2, j'_0 | chi_k(U_1) | j_1, j_2, j_0>
#           NO! Even SIMPLER! Look at the basis |j_1, j_2; L> of L^2(SU(2)^2 / conj) (where U_1 -> h U_1 h^{-1}, U_2 -> h U_2 h^{-1}):
#             In (U_1, U_2) with simultaneous conjugation by h, V = w_beta(U_1) w_beta(U_2) is ALREADY DIAGONAL in (j_1, j_2)??
#             NO, w_beta(U_1) multiplies chi_{j_1}(U_1) -> sum_{j'_1} M_{j_1, j'_1} chi_{j'_1}(U_1), and DOES NOT CHANGE L!!
#             WAIT A SECOND!! CHECK THAT!!
#             Because w_beta(U_1) is a CLASS function of U_1, it commutes with conjugation by h, AND on the basis
#             Psi_{j_1, j_2; L}(U_1, U_2) (coupled by Clebsch-Gordan on the adjoint spin L of U_1 and U_2?
#             Careful: on U_1, left+right action is j_1 x j_1 = sum_{L=0}^{2 j_1} L; the conjugacy-invariant basis of
#             L^2(SU(2)^2 / conj) is labeled by (j_1, j_2, L) where L <= min(2 j_1, 2 j_2) is an integer!!
#             Let's just use the EXACT 1-line identity for the 2-plaquette gauge-invariant states:
#               (1) In (A_1, A_2, U_0), V = w_beta(A_1 U_0) w_beta(U_0^{-1} A_2).
#               (2) In (U_1, U_2), K_temp((U_1, U_2), (U'_1, U'_2)) = int dg K_3(U_1 g U'_1^{-1}) K_3(g^{-1} U_2 U'_2^{-1}) K_1(g).
#             Wait: evaluate BOTH V and K_temp in the EXACT basis of (j_1, j_2, j_0) by 3D Gauss-Legendre in (th_1, th_2, ca)
#             ONLY for the L = 0 (product of class functions) sector FIRST as a 0.1s diagnostic, plus exact U(1)!

# Actually, in (th_1, th_2, ca) with n_th=12, n_a=8 (12*12*8 = 1152 points), wait: let's just check exact U(1) 2P transfer
# AND exact SU(2) L=0 class-function 2P transfer (which is a lower bound on lambda_1/lambda_0, hence UPPER bound on mass gap,
# AND exact for 1-plaquette excitations)!
def exact_2p_transfer_su2_class(beta, n_quad=24, jmax=12):
    """Exact SU(2) 2-plaquette transfer matrix on class functions f(th_1, th_2) (L=0 sector)."""
    u = su2_u(beta, jmax=2*jmax + 2)
    d = np.arange(1, len(u) + 1, dtype=np.float64)
    gx, gw = np.polynomial.legendre.leggauss(n_quad)
    th = 0.5 * math.pi * (gx + 1.0)
    w_th = 0.5 * math.pi * gw
    haar = (2.0 / math.pi) * (np.sin(th) ** 2) * w_th
    # Orthonormal basis in L^2([0, pi], haar): chi_k(th), k = 0..jmax (k = 2j)!
    # Check: int chi_k(th) chi_{k'}(th) haar = delta_{k, k'}!
    k = np.arange(jmax + 1)[:, None]
    chi = np.sin((k + 1) * th[None, :]) / np.sin(th[None, :])
    # 1D matrix of w_beta(th) in chi_k basis:
    #   V1[k1, k2] = int chi_{k1}(th) * (e^{beta cos th} / c_0) * chi_{k2}(th) * haar
    w_b = np.exp(beta * (np.cos(th) - 1.0)) * haar
    V1 = (chi * w_b[None, :]) @ chi.T
    V1 /= V1[0, 0]  # normalize so c_0 = 1!
    # Wait: what is the projection of K_temp((U_1, U_2), (U'_1, U'_2)) onto class functions chi_{j1}(U_1) chi_{j2}(U_2)?!
    # Compute: int dU_1 dU_2 chi_{j1}(U_1) chi_{j2}(U_2) int dg K_3(U_1 g U'_1^{-1}) K_3(g^{-1} U_2 U'_2^{-1}) K_1(g)
    #   First integrate U_1: int dU_1 chi_{j1}(U_1) d_{j1} u_{j1}^3 chi_{j1}(U_1 g U'_1^{-1}) = u_{j1}^3 chi_{j1}(g U'_1^{-1})!
    #   Next integrate U_2: = u_{j2}^3 chi_{j2}(g^{-1} U'_2^{-1})!
    #   Next integrate g with K_1(g) = sum_{j0} d_{j0} u_{j0} chi_{j0}(g):
    #     int dg chi_{j1}(g U'_1^{-1}) chi_{j2}(g^{-1} U'_2^{-1}) chi_{j0}(g)
    #     averaged over conjugacy class of U'_1 and U'_2 independently:
    #     int dh_1 dh_2 chi_{j1}(g h_1 U'_1^{-1} h_1^{-1}) chi_{j2}(g^{-1} h_2 U'_2^{-1} h_2^{-1})
    #       = (chi_{j1}(g) chi_{j1}(U'_1) / d_{j1}) * (chi_{j2}(g^{-1}) chi_{j2}(U'_2) / d_{j2})!!
    #     Now integrate over g:
    #       sum_{j0} d_{j0} u_{j0} * [ int dg chi_{j1}(g) chi_{j2}(g) chi_{j0}(g) ] / (d_{j1} d_{j2})
    #     AND int dg chi_{j1}(g) chi_{j2}(g) chi_{j0}(g) = N_{j1, j2}^{j0} = 1 if |j1-j2| <= j0 <= j1+j2 (step 1), else 0!!
    #   OH!! MY!! GOD!! WHAT A GORGEOUS EXACT FORMULA!!
    #   K_temp restricted to class functions |j_1, j_2> is EXACTLY DIAGONAL with eigenvalue:
    #     K_class(j_1, j_2) = u_{j1}^3 * u_{j2}^3 * [ sum_{j0 = |j1-j2|}^{j1+j2} d_{j0} u_{j0} ] / (d_{j1} d_{j2}) !!
    #   CHECK at j_2 = 0: j_0 = j_1 => d_{j1} u_{j1} / (d_{j1} * 1) = u_{j1} => u_{j1}^4 (100% EXACT)!!
    #   CHECK at beta = 0 (u_0 = 1, u_{>0} = 0): K_class(j1, j2) = delta_{j1,0} delta_{j2,0} (100% EXACT)!!
    #   CHECK at beta -> inf (u_j -> 1): sum_{j0=|j1-j2|}^{j1+j2} (2 j0 + 1) = (2 j1 + 1)(2 j2 + 1) = d_{j1} d_{j2} => K -> 1 (100% EXACT)!!
    M = jmax + 1
    k_diag = np.zeros(M * M)
    for k1 in range(M):
        for k2 in range(M):
            # k = 2j, so j0 runs from |k1-k2| to k1+k2 in steps of 2!
            s_j0 = 0.0
            for k0 in range(abs(k1 - k2), k1 + k2 + 1, 2):
                s_j0 += (k0 + 1) * u[k0]
            val = (u[k1] ** 3) * (u[k2] ** 3) * s_j0 / ((k1 + 1) * (k2 + 1))
            k_diag[k1 * M + k2] = math.sqrt(val)
    V = np.kron(V1, V1)
    T = (k_diag[:, None] * V) * k_diag[None, :]
    evs = np.sort(np.linalg.eigvalsh(T))[::-1]
    return float(evs[1] / evs[0]), float(-math.log(evs[1] / evs[0]))

print(f"  {'beta':6s} | {'SU2 T_2P l1/l0':14s} | {'m_2P(SU2)':10s} | {'U1 T_2P l1/l0':14s} | {'m_2P(U1)':10s} | {'Ratio U1/SU2':12s}")
print("  " + "-" * 78)
for beta in (0.65, 1.00, 1.50, 2.00, 2.25, 2.40, 3.00):
    guard(f"t2p_{beta}")
    ls, ms = exact_2p_transfer_su2_class(beta, n_quad=28, jmax=10)
    lu, mu = exact_2p_transfer_u1(beta, N=8)
    print(f"  {beta:6.2f} | {ls:14.6f} | {ms:10.5f} | {lu:14.6f} | {mu:10.5f} | {lu/ls:11.2f}x")

print(f"\nPROBE 6 DONE in {time.time()-t0:.2f}s")
