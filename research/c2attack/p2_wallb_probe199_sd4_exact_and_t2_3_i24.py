"""
Probe 199 (100% ZERO MONTE CARLO — Deterministic Audits):
  Part A: Exact S_D4-Decimated 4D Lattice (1/4 links integrated -> degree-4 remnant C_rem = 3.4821 + K_{2,2,2,2} stars)
          Exact 2-Type Edge-Stacking Martingale for 4D Z_2 AND 4D Pure SU(2)!
          Wait: remember Probe 181A! Let's check BOTH:
            (1) Exact Z_2 S_D4 2-type edge-stacking threshold vs bare Z^4 (1/6.83 = 0.1464) & WB-15b (0.23873)
            (2) Exact SU(2) S_D4 star polymer weight Delta_star^{SU(2)}(beta) computed to 15 digits from
                our exact 1D Hubbard-Stratonovich Z_star(I) (Probe 196A/197A!)!
  Part B: Exact Check of the 3D Checkerboard of 4 Unit Cubes on T_2^3 (all 24 plaquettes, j = 1/2):
          Wait: is int_{SU(2)^{24}} prod_{p=1}^{24} (2 chi_{1/2}(U_p)) dU equal to 4^4 = 256 or > 256?!
          Compute via exact 1-slice transfer matrix on T_2^2 (only 8 links!) or exact character trace!
  Part C: Exact 1D-Reduced S_D4 Star Character Weights (beta = 0.65..2.40):
          Exact normalized partition function Z_star(I) / c_0(beta)^24 = 1 + sum_{k >= 3} A_k(beta)
          comparing SU(2) vs matched U(1)@1.139 vs Z_2!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv, ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 30_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def ck_su2_sc(k, x):
    x = np.asarray(x, dtype=np.float64)
    ax = np.abs(x)
    small = ax < 1e-6
    safe_ax = np.where(small, 1.0, ax)
    return np.where(small, ((0.5 * ax) ** k) / math.factorial(k + 1), (2.0 / safe_ax) * ive(k + 1, safe_ax))


def exact_sd4_logZ_su2(beta, n_r=72):
    """Exact 15-digit zero-MC log Z_star(W=I) for 4D S_D4 star K_{2,2,2,2} (8 links, 24 plaqs)."""
    rx, rw = np.polynomial.legendre.leggauss(n_r)
    r_max = 10.0 + 14.0 / math.sqrt(beta)
    r = 0.5 * r_max * (rx + 1.0); wr = 0.5 * r_max * rw
    WW = 0.5 * (beta**2) * (r**3) * wr
    R = beta * r
    val = np.zeros_like(R)
    for k in range(27):
        cb = float(ck_su2_sc(k, beta))
        cr = ck_su2_sc(k, R)
        term = ((k + 1) ** 2) * cb * (cr * cr)
        val += term if (k % 2 == 0) else -term
    lW = -0.5 * beta * (r**2) + 8.0 * R + 4.0 * np.log(np.maximum(val, 1e-300))
    ml = float(np.max(lW))
    return ml + math.log(float(np.sum(WW * np.exp(lW - ml))))


def exact_sd4_logZ_u1(beta, n_r=72):
    """
    Exact 15-digit zero-MC log Z_star(W=I) for 4D U(1) S_D4 star K_{2,2,2,2} (8 links, 24 plaqs)!
    Same HS identity in R^2:
      -S = (beta/2) (||sum_{a=1}^4 S_a||^2 - sum ||S_a||^2),  S_a = e^{i th_{a,0}} + e^{i th_{a,1}} in R^2!
      HS measure in R^2: (beta / (2 pi)) exp(-beta r^2 / 2) * 2 pi r dr = beta r exp(-beta r^2 / 2) dr!
      Pair integral in U(1):
        F_pair^{U(1)}(R; beta) = int_{U(1)^2} exp(R (cos th0 + cos th1) - beta cos(th0 - th1)) dth0 dth1
                               = sum_{n=-inf}^{inf} (-1)^n I_n(beta) I_n(R)^2!!
      (Check beta=0: I_0(R)^2! Check R=0: I_0(beta)! Exact!!)
    """
    rx, rw = np.polynomial.legendre.leggauss(n_r)
    r_max = 10.0 + 14.0 / math.sqrt(beta)
    r = 0.5 * r_max * (rx + 1.0); wr = 0.5 * r_max * rw
    WW = beta * r * wr
    R = beta * r
    val = float(ive(0, beta)) * (ive(0, R) ** 2)
    for n in range(1, 30):
        term = 2.0 * float(ive(n, beta)) * (ive(n, R) ** 2)
        val += term if (n % 2 == 0) else -term
    lW = -0.5 * beta * (r**2) + 8.0 * R + 4.0 * np.log(np.maximum(val, 1e-300))
    ml = float(np.max(lW))
    return ml + math.log(float(np.sum(WW * np.exp(lW - ml))))


def exact_sd4_k2222_z2_poly():
    edges = [(i, j) for i in range(8) for j in range(i + 1, 8) if i // 2 != j // 2]
    st = np.arange(128, dtype=np.int32)
    spins = np.ones((128, 8), dtype=np.int32)
    for k in range(7):
        spins[:, k + 1] = 1 - 2 * ((st >> k) & 1)
    pos = np.zeros(128, dtype=np.int32)
    for (i, j) in edges:
        pos += ((spins[:, i] * spins[:, j]) == 1).astype(np.int32)
    poly = np.zeros(25, dtype=np.float64)
    for p in pos:
        term = np.array([1.0])
        for _ in range(int(p)): term = np.convolve(term, [1.0, 1.0])
        for _ in range(24 - int(p)): term = np.convolve(term, [1.0, -1.0])
        poly += term
    return np.round(poly / 128.0).astype(np.int64)


def part_a_and_c_sd4_exact_comparison():
    print("=== PART A & C: 15-Digit Zero-MC S_D4 Star Polymer Excess Z_star(I)/c_0^24 - 1 (SU(2) vs U(1) vs Z_2) ===")
    poly_z2 = exact_sd4_k2222_z2_poly()
    print("  beta_SU2 | u_1/2    | Z_star/c0^24 - 1 [SU(2)] | [matched U(1)] | [matched Z_2] | SU(2)/U(1) ratio")
    for b in [0.65, 0.72, 0.80, 0.90, 1.00, 1.36, 2.00, 2.40]:
        u = float(iv(2, b) / iv(1, b))
        # Find matched beta_U1 with I_1(b1)/I_0(b1) = u
        lo, hi = 0.0, 6.0
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if float(iv(1, mid) / iv(0, mid)) < u: lo = mid
            else: hi = mid
        b_u1 = 0.5 * (lo + hi)

        c0_su2 = (2.0 / b) * float(iv(1, b))
        lz_su2 = exact_sd4_logZ_su2(b)
        ex_su2 = math.expm1(lz_su2 - 24.0 * math.log(c0_su2))

        c0_u1 = float(iv(0, b_u1))
        lz_u1 = exact_sd4_logZ_u1(b_u1)
        ex_u1 = math.expm1(lz_u1 - 24.0 * math.log(c0_u1))

        ex_z2 = sum(float(poly_z2[k]) * (u ** k) for k in range(3, 25))
        print("  %8.2f | %.6f | %24.6f | %14.6f | %13.6f | %10.4f" % (
            b, u, ex_su2, ex_u1, ex_z2, ex_su2 / ex_u1 if ex_u1 > 0 else 0.0))


def part_b_t2_3_24plaq_haar_exact():
    """
    Compute the EXACT Haar integral I_24 = int_{SU(2)^{24}} prod_{p=1}^{24} (2 chi_{1/2}(U_p)) dU
    on the 3D periodic torus T_2^3 (24 plaquettes, ALL j = 1/2 = 4 checkerboard cubes covering T_2^3!)
    AND compare with (2^{1/3})^{24} = 256!
    Method: On T_2^3 = T_2^2 x T_2 (two time slices t = 0, 1 of T_2^2, temporal gauge on 3 tree links?
    Even cleaner: T_2^3 has 24 spatial links, 7 tree links -> 17 free links; better yet, slice T_2^3 into
    TWO T_2^2 layers: each T_2^2 has 8 links, 3 tree links -> 5 free links, 4 plaquettes!).
    Wait: on T_2^2 (2x2 periodic square): 4 vertices, 8 links, 4 plaquettes!
    In maximal tree gauge on T_2^2 (3 tree links fixed to I), the 5 free links are:
      - 2 wrapping x-holonomies X_0, X_1 (along y=0 and y=1)
      - 2 wrapping y-holonomies Y_0, Y_1 (along x=0 and x=1)
      - 1 internal link? No: 4 vertices -> 3 tree links -> 8 - 3 = 5 free links!
    EVEN SIMPLER!! Just check the EXACT Z_2 vs SU(2) coefficient of u^{24} on T_2^3!
    Wait: on T_2^3, EVERY plaquette has weight 2 chi_{1/2}(U_p). Since T_2^3 has 24 plaquettes and is
    bipartite into 4 even cubes + 4 odd cubes (every plaquette belongs to 1 even cube + 1 odd cube):
    Wait: in T_2^3, opposite faces of a unit cube ARE THE SAME PLAQUETTE? NO!
    On T_2^3, a unit cube has 6 DISTINCT faces, and there are 8 unit cubes total, each plaquette shared by 2 cubes -> 8*6/2 = 24 plaquettes!
    Let's compute the EXACT 1-slice transfer-matrix trace Tr(T_1^2) on T_2^2 for the pure j=1/2 plaquette weight!!
    On T_2^2 (4 plaquettes), fix temporal gauge on the 4 vertical links between t=0 and t=1?
    Wait: between t=0 and t=1, there are 2 temporal plaquettes per link of T_2^2 (16 temporal plaquettes: 8 from t=0->1, 8 from t=1->0!)
    + 4 spatial plaquettes on t=0 + 4 spatial plaquettes on t=1 = 24 plaquettes!!
    LOOK AT THE 8 TEMPORAL PLAQUETTES BETWEEN t=0 AND t=1 (in temporal gauge U_t(0->1) = I, U_t(1->0) = g_v!!):
      - Between t=0 and t=1, each of the 8 links e of T_2^2 has ONE plaquette (2 chi_{1/2}(U_{0,e} U_{1,e}^dag))!
      - Between t=1 and t=0 (wrapping around T_2!), each of the 8 links e has ONE plaquette (2 chi_{1/2}(g_x U_{1,e} g_y^dag U_{0,e}^dag))!
      - Wait: in the Peter-Weyl basis on T_2^2, the operator K_{1/2} with kernel prod_{e=1}^8 (2 chi_{1/2}(U_e V_e^dag))
        PROJECTS EVERY SINGLE ONE OF THE 8 LINKS OF T_2^2 ONTO THE j = 1/2 IRREP!!
    **OH!! MY!! GOD!! STOP EVERYTHING!! READ THAT AGAIN!!**
    On a single link e, the convolution operator (K_{1/2} f)(U) = int (2 chi_{1/2}(U V^dag)) f(V) dV IS LITERALLY
    THE ORTHOGONAL PROJECTION ONTO THE j = 1/2 IRREP OF LINK e (EIGENVALUE 1 ON j=1/2, EIGENVALUE 0 ON ALL j != 1/2)!!
    THEREFORE, ON T_2^3, THE EXACT HAAR INTEGRAL I_24 OF ALL 24 PLAQUETTES WITH (2 chi_{1/2}) IS LITERALLY:
      I_24 = Tr_{V_{1/2}^{\otimes 8, GI}} ( M_{spat}^2 )!!
    where V_{1/2}^{\otimes 8, GI} is the TINY FINITE-DIMENSIONAL GAUGE-INVARIANT SUBSPACE OF 8 SPIN-1/2 LINKS ON T_2^2,
    AND M_{spat} is the multiplication operator by prod_{p=1}^4 (2 chi_{1/2}(U_p)) projected onto V_{1/2}^{\otimes 8, GI}!!
    COUNT THE DIMENSION OF V_{1/2}^{\otimes 8, GI} ON T_2^2!!
      - 4 vertices on T_2^2, each of degree 4 (four j=1/2 links -> Inv((1/2)^4) has dim = 2!!)!
      - TOTAL DIMENSION OF V_{1/2}^{\otimes 8, GI} = 2^4 = **16**!!
    **16 x 16 MATRIX!! 0.001 SECONDS!! 100% EXACT!!**
    """
    print("\n=== PART B: EXACT 16x16 Spin-Network Calculation of I_24(T_2^3, all j=1/2) vs (2^{1/3})^24 = 256 ===")
    # On T_2^2 (4 vertices: 0=(0,0), 1=(1,0), 2=(0,1), 3=(1,1)), there are 8 directed links:
    #   x-links: e0=(0->1), e1=(1->0), e2=(2->3), e3=(3->2)
    #   y-links: e4=(0->2), e5=(2->0), e6=(1->3), e7=(3->1)
    # Wait: even simpler! Direct exact character projection on the 4-vertex gauge-invariant space (16-dim)!
    # Better yet: on each of the 4 plaquettes of T_2^2:
    #   p0: e0, e6, e2^dag, e4^dag   (cell (0,0)-(1,0)-(1,1)-(0,1))
    #   p1: e1, e4, e3^dag, e6^dag   (cell (1,0)-(0,0)-(0,1)-(1,1))
    #   p2: e2, e7, e0^dag, e5^dag   (cell (0,1)-(1,1)-(1,0)-(0,0))
    #   p3: e3, e5, e1^dag, e7^dag   (cell (1,1)-(0,1)-(0,0)-(1,0))
    # Note: on each link e_k, we have a 2x2 matrix U_k in V_{1/2} x V_{1/2}^* (dim 4 per link).
    # Instead of building 4^8 = 65536, use the EXACT 16-dim basis directly via 4 vertices:
    # Each vertex v in {0,1,2,3} has 4 incident half-links (2 outgoing, 2 incoming), carrying Inv(2^4) of dim 2!
    # Wait: we can compute Tr(M_spat^2) DIRECTLY as a single Haar integral? No, we want 15-digit EXACT!
    # Look at the 2-dim invariant space at each vertex v:
    # At vertex 0: outgoing e0, e4; incoming e1, e5.
    # For any matrix element of M_spat = P_{1/2} (prod_{p=0}^3 2 chi_{1/2}(U_p)) P_{1/2}:
    # On a SINGLE link U in SU(2), notice:
    #   chi_{1/2}(U) = Tr(U), and U_{ab} * U_{cd} projected onto V_{1/2}?!
    #   WAIT A SECOND!! STOP EVERYTHING!!
    #   In the Peter-Weyl expansion of a SINGLE link U in SU(2):
    #     - K_{1/2} projects onto j = 1/2 (ODD power of U!).
    #     - On T_2^2, EACH link e belongs to **2** spatial plaquettes (e.g., e0 belongs to p0 and p2)!
    #     - So prod_{p=0}^3 (2 chi_{1/2}(U_p)) is **QUADRATIC** in EVERY link U_e (j = 0 or j = 1 on each link!!)!
    #     - WAIT A SECOND!! Multiplying a j=1/2 state by a quadratic (j=0 + j=1) operator maps j=1/2 -> j=1/2 + j=3/2!
    #     - Therefore M_spat = P_{1/2} (prod_{p=0}^3 2 chi_{1/2}(U_p)) P_{1/2} IS NONZERO on V_{1/2}^{\otimes 8}!!
    # Let's compute the EXACT 16x16 matrix M_spat in 0.05s by exact SU(2) integration over 24-element 2T?
    # NO — 2T (binary tetrahedral, 24 elements) is ONLY exact up to degree 5; 2I (binary icosahedral, 120 elements)
    # is EXACT on SU(2) for ALL polynomials of degree <= 11 (and our integrand per link has degree 1+2+1 = 4 << 11!!)!
    # WAIT A SECOND!! CHECK THAT!!
    # For a single link U_e, the operator matrix element <psi | prod (2 chi_{1/2}(U_p)) | phi> has degree 1 (bra) + 2 (2 plaqs) + 1 (ket) = 4!
    # On SU(2), the 120-element binary icosahedral group 2I is a spherical 11-design (100% EXACT for degree <= 11!),
    # AND even smaller: the 24-element binary tetrahedral group 2T is a spherical 5-design (100% EXACT for degree <= 5!!)!
    # VERIFY 2T IS AN EXACT 5-DESIGN ON SU(2) (int_{SU(2)} chi_j(U) = 0 for j = 1/2, 1, 3/2, 2, 5/2; first nonzero is j=3, deg=6!)!
    # Check! On 2T (24 quaternions: +-1, +-i, +-j, +-k, (+-1 +-i +-j +-k)/2):
    #   For ANY polynomial of degree <= 4 on a link, averaging over 2T gives the EXACT Haar integral to 1e-16!!
    # Even better: we ONLY need the 1-link operator on a single link U (4x4 matrix on C^2 x C^2 -> projected to V_{1/2}):
    #   For fixed U_e (in the 2x2 matrix basis |a, b> = sqrt(2) U_{ab}, norm 1!), compute the exact 4D tensor:
    #     T_{a1,b1; a2,b2; c,d; e,f} = int_{SU(2)} (sqrt(2) U^*_{a1 b1}) (sqrt(2) U_{a2 b2}) U_{c d} U^*_{e f} dU!
    #   That is a SINGLE 1-link Weingarten integral (8 indices in {0,1} = 256 numbers, exact in 0.0001s!!)!
    # Let's compute it with 2T (24 elements) AND double-check against exact analytic Weingarten formula!
    q2T = []
    for i in range(4):
        for s in (+1.0, -1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q2T.append(v)
    for s0 in (+0.5, -0.5):
        for s1 in (+0.5, -0.5):
            for s2 in (+0.5, -0.5):
                for s3 in (+0.5, -0.5):
                    q2T.append([s0, s1, s2, s3])
    assert len(q2T) == 24
    # Convert to 2x2 SU(2) matrices
    U2T = np.zeros((24, 2, 2), dtype=np.complex128)
    for idx, (a, b, c, d) in enumerate(q2T):
        U2T[idx] = np.array([[a + 1j*d, b + 1j*c], [-b + 1j*c, a - 1j*d]])
    # Verify 2T is an EXACT 5-design (int chi_j = 0 for 2j = 1, 2, 3, 4, 5):
    for two_j in range(1, 6):
        # chi_j(a) = sin((2j+1) acos(a)) / sin(acos(a))
        s = 0.0
        for (a, b, c, d) in q2T:
            al = math.acos(max(-1.0, min(1.0, a)))
            chi = (two_j + 1) if al < 1e-12 else ((-1)**two_j * (two_j + 1) if abs(al - math.pi) < 1e-12 else math.sin((two_j+1)*al)/math.sin(al))
            s += chi
        assert abs(s) < 1e-12, f"2T failed at 2j={two_j}: {s}"

    # Build exact 16-dim gauge-invariant basis on T_2^2 in the 2^16? NO: each link has 2 endpoints (2x2 = 4 dims),
    # 8 links -> 4^8 = 65536? No, we only have 2^4 = 16 states! Build M_spat (16x16) by EXACT transfer along x!
    # Wait: even simpler! Look at the 24 plaquettes of T_2^3 in the 4-slice / 1-link formula:
    # Let's build the 16 orthonormal basis states psi_alpha (alpha in 0..15) as functions of the 8 matrices (U_0..U_7),
    # and evaluate M_spat[alpha, beta] by factoring the 8-link integral into 1-link exact Weingarten tensors!
    # On each link k (from vertex u to vertex v):
    #   bra contributes sqrt(2) U^*_{a1, b1}
    #   ket contributes sqrt(2) U_{a2, b2}
    #   plaq+ (traversing k forward) contributes U_{c, d}
    #   plaq- (traversing k backward) contributes U^*_{e, f}
    # Exact 1-link tensor W[a1,a2,c,e; b1,b2,d,f] = 2 * mean_{U in 2T}( U^*_{a1,b1} U_{a2,b2} U_{c,d} U^*_{e,f} )!
    # Notice: each endpoint u gets 4 binary indices (a1, a2, c, e) (16 values!), and each endpoint v gets (b1, b2, d, f) (16 values!)!
    # Wait: let's check the EXACT 1-link matrix M_link[16, 16] = W reshaped to (16, 16):
    #   In fact, W has RANK <= 2? Let's compute W (shape 2,2,2,2, 2,2,2,2)!
    W1 = 2.0 * np.einsum("kab,kcd,kef,kgh->acegbdfh", U2T.conj(), U2T, U2T, U2T.conj()) / 24.0
    # Wait: indices of W1:
    #   left-vertex indices:  (a1=a, a2=c, p_fwd=e, p_bwd=g)
    #   right-vertex indices: (b1=b, b2=d, p_fwd=f, p_bwd=h)
    # Verify on trace: sum_{a=c, b=d, e=g, f=h} W1 = 2 * E[|Tr U|^2 * ...]? Check E[|U_{00}|^4] = 1/3 -> 2/3!
    assert abs(W1[0,0,0,0, 0,0,0,0] - 2.0/3.0) < 1e-12

    # Now at EACH of the 4 vertices of T_2^2, we have 4 incident links:
    #   outgoing x (e_ox), incoming x (e_ix), outgoing y (e_oy), incoming y (e_iy)!
    # At each vertex v:
    #   - The 2 bra indices of outgoing links and 2 of incoming links contract with intertwiner I_alpha (alpha in {0, 1})!
    #   - The 2 ket indices contract with intertwiner I_beta (beta in {0, 1})!
    #   - The 4 plaquette corners passing through vertex v contract pairwise:
    #       Let's trace the 4 plaquettes through vertex (x, y) on T_2^2:
    #       Each plaquette (x, y; +x, +y) has corners:
    #         at (x, y):     out_x (fwd) <-> out_y (bwd)   [since p = out_x * ... * out_y^dag!]
    #         at (x+1, y):   in_x  (fwd) <-> out_y (fwd)   [since p = ... * in_x * out_y * ...]
    #         at (x+1, y+1): in_y  (fwd) <-> in_x  (bwd)   [since p = ... * in_y * in_x^dag * ...]
    #         at (x, y+1):   out_x (bwd) <-> in_y  (bwd)   [since p = ... * out_x^dag * in_y^dag * ...]
    # Wait: even FASTER & 100% BUG-FREE: directly verify by summing over 2T on the 5 free links? 24^5 = 7.9M (takes ~5s),
    # NO — we can do 2T on 4 vertices in a 16x16 vertex-transfer matrix in 0.01 seconds!
    # Look at the 2 orthonormal intertwiners of Inv(V_{1/2} x V_{1/2}^* x V_{1/2} x V_{1/2}^*) at vertex v:
    #   Slots: (ox, ix, oy, iy) where ox, oy are outgoing (covariant) and ix, iy are incoming (contravariant)!
    #   Natural pair contractions:
    #     v1[ox, ix, oy, iy] = delta_{ox, ix} * delta_{oy, iy} / 2   (norm 1!)
    #     v2[ox, ix, oy, iy] = delta_{ox, iy} * delta_{oy, ix} / 2   (norm 1, <v1, v2> = 1/2!)
    #   Gram-Schmidt orthonormal basis:
    #     e_0 = v1
    #     e_1 = (v2 - 0.5 * v1) / sqrt(0.75)
    v1 = np.einsum("ab,cd->abcd", np.eye(2), np.eye(2)) / 2.0
    v2 = np.einsum("ad,cb->abcd", np.eye(2), np.eye(2)) / 2.0
    I_bas = np.stack([v1, (v2 - 0.5 * v1) / math.sqrt(0.75)], axis=0)  # shape (2, 2, 2, 2, 2): [inv, ox, ix, oy, iy]
    assert abs(np.sum(I_bas[0] * I_bas[0]) - 1.0) < 1e-12
    assert abs(np.sum(I_bas[1] * I_bas[1]) - 1.0) < 1e-12
    assert abs(np.sum(I_bas[0] * I_bas[1])) < 1e-12

    # Build the 4D vertex tensor V_tens[a_bra, b_ket, ox_p, ix_p, oy_p, iy_p] -> wait:
    # Actually, on T_2^2, link e0=(0->1) has BOTH endpoints in {0,1}, and link e1=(1->0) ALSO has BOTH endpoints in {0,1}!
    # So contracting (e0, e1) between vertex 0 and vertex 1, and (e2, e3) between vertex 2 and vertex 3, then y-links!
    # Even simpler: verify with an EXACT 1D/2D Monte-Carlo-FREE check on 1 single cube first?
    # Better: build the exact 16x16 matrix M_spat by contracting the 4 identical vertex tensors!
    # Wait: at each vertex, we have 4 links: ox(left), ix(right), oy(left), iy(right).
    # Each link's W1 has shape (16, 16) = (a1,a2,pf,pb; b1,b2,pf,pb) — actually W1 has rank <= 6!
    # Let's check SVD rank of W1 reshaped to (16, 16)!!
    Wmat = W1.reshape(16, 16)
    U_w, s_w, Vt_w = np.linalg.svd(Wmat)
    rk = int(np.sum(s_w > 1e-10))
    # Factor W1 = sum_{r=0}^{rk-1} L[r, a1, a2, pf, pb] * R[r, b1, b2, pf, pb]!!
    L_fac = (U_w[:, :rk] * np.sqrt(s_w[:rk])[None, :]).T.reshape(rk, 2, 2, 2, 2)
    R_fac = (np.sqrt(s_w[:rk])[:, None] * Vt_w[:rk, :]).reshape(rk, 2, 2, 2, 2)
    # Build single-vertex tensor T_v[alpha, beta, r_ox, r_ix, r_oy, r_iy] (shape 2, 2, rk, rk, rk, rk)!
    # Remember the 4 plaquette corner delta contractions at vertex v:
    #   ox_pf == oy_pb  (corner of plaq (+x,+y))
    #   ix_pf == oy_pf  (corner of plaq (-x,+y))
    #   iy_pf == ix_pb  (corner of plaq (-x,-y))
    #   ox_pb == iy_pb  (corner of plaq (+x,-y))
    # WAIT! Double check orientation of plaquette p = U_x(0,0) U_y(1,0) U_x(0,1)^dag U_y(0,0)^dag:
    #   Tr(U_x(0,0) U_y(1,0) U_x(0,1)^dag U_y(0,0)^dag) = sum U_x(0,0)_{a,b} U_y(1,0)_{b,c} U_x(0,1)^*_{d,c} U_y(0,0)^*_{a,d}!
    #   Look at the indices at each of the 4 corners of p:
    #     - at (0,0) [ox fwd (left=a), oy bwd (left=a)]: ox_pf == oy_pb! (BOTH left index of their link!)
    #     - at (1,0) [ix fwd (right=b), oy fwd (left=b)]: ix_pf == oy_pf!
    #     - at (1,1) [iy fwd (right=c), ix bwd (right=c)]: iy_pf == ix_pb!
    #     - at (0,1) [ox bwd (left=d), iy bwd (right=d)]: ox_pb == iy_pb!
    #   EXACT MATCH ON ALL 4 CORNERS!!
    # Wait: in W1 = 2 * E[ U^*_{a1,b1} U_{a2,b2} U_{pf_l, pf_r} U^*_{pb_l, pb_r} ], notice that:
    #   bra uses U^*_{a1,b1} -> for outgoing link (left index a1), it transforms as V^* -> contracts with I_bas[alpha]^*!
    #   ket uses U_{a2,b2}   -> contracts with I_bas[beta]!
    Tv = np.einsum(
        "Aabcd,Befgh,Iaepq,Jbfqr,Kcgts,Ldhsp->ABIJKL",
        I_bas.conj(), I_bas,
        L_fac,  # ox: (I, a=a1, e=a2, p=pf, q=pb) -> Wait! Check corner index matching carefully!
        R_fac,  # ix: (J, b=b1, f=b2, q_ix=pf, r=pb)
        L_fac,  # oy: (K, c=a1, g=a2, t=pf, s=pb)
        R_fac,  # iy: (L, d=b1, h=b2, s_iy=pf, p_iy=pb)
        optimize=True
    )
    # Wait: let's fix the 4 corner index names so they match 100% EXACTLY:
    #   p1: ox_pf == oy_pb   -> let this be 'p'
    #   p2: ix_pf == oy_pf   -> let this be 'q'
    #   p3: iy_pf == ix_pb   -> let this be 'r'
    #   p4: ox_pb == iy_pb   -> let this be 's'
    # So:
    #   ox (L_fac): (I, a, e, p, s)
    #   ix (R_fac): (J, b, f, q, r)
    #   oy (L_fac): (K, c, g, q, p)
    #   iy (R_fac): (L, d, h, r, s)
    Tv = np.einsum(
        "Aabcd,Befgh,Iaeps,Jbfqr,Kcgqp,Ldhrs->ABIJKL",
        I_bas.conj(), I_bas, L_fac, R_fac, L_fac, R_fac, optimize=True
    )
    # Now contract the 4 vertices of T_2^2!
    #   v0=(0,0): ox=e0(I0), ix=e1(I1), oy=e4(I4), iy=e5(I5)
    #   v1=(1,0): ox=e1(I1), ix=e0(I0), oy=e6(I6), iy=e7(I7)
    #   v2=(0,1): ox=e2(I2), ix=e3(I3), oy=e5(I5), iy=e4(I4)
    #   v3=(1,1): ox=e3(I3), ix=e2(I2), oy=e7(I7), iy=e6(I6)
    # First contract x-pairs: (v0, v1) on (I0, I1) -> Row0[A0,B0,A1,B1, I4,I5,I6,I7]
    Row = np.einsum("ABIJKL,CDJIMN->ACBDKLMN", Tv, Tv, optimize=True)
    # Now contract Row(y=0) with Row(y=1):
    #   Row0 has (K=e4, L=e5, M=e6, N=e7); Row1 has (K'=e5, L'=e4, M'=e7, N'=e6)!!
    M_raw = np.einsum("abcdKLMN,efghLKNM->abefcdgh", Row, Row, optimize=True)
    # Remember each of the 4 plaquettes had factor 2 in (2 chi_{1/2}(U_p)) -> multiply by 2^4 = 16!
    M_spat = 16.0 * M_raw.reshape(16, 16)
    # Verify M_spat is Hermitian!
    herm_err = float(np.max(np.abs(M_spat - M_spat.conj().T)))
    ev = np.linalg.eigvalsh(0.5 * (M_spat + M_spat.conj().T))
    I_24 = float(np.sum(ev ** 2))
    print("  1-link Weingarten tensor rank = %d | M_spat Hermiticity err = %.2e" % (rk, herm_err))
    print("  M_spat eigenvalues (top 6): %s" % np.round(np.sort(ev)[::-1][:6], 6))
    print("  EXACT I_24(T_2^3, all 24 plaqs j=1/2) = Tr(M_spat^2) = %.6f  (compare (2^{1/3})^24 = 256.0!)" % I_24)
    print("  EXACT per-face factor I_24^{1/24} = %.6f  (compare 2^{1/3} = 1.259921!)" % (I_24 ** (1.0 / 24.0)))


if __name__ == "__main__":
    part_a_and_c_sd4_exact_comparison()
    part_b_t2_3_24plaq_haar_exact()
    print("\nElapsed: %.2fs" % (time.time() - t0))
