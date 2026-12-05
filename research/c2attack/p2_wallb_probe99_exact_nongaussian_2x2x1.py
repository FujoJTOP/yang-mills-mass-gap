"""
Probe 99 (Wall B, Track 2 — Exact Non-Gaussian b=2 Coarse Plaquette Flow on a
2x2x1 Minimal 4D-Slice Cell in Continuous SU(2) vs Matched U(1), ZERO MC!):

Question: In Probe 82A, 1-step MK (which moves 75% of plaquettes) drove SU(2)@2.40
slightly UP on step 1 (u1: 0.4935 -> 0.5179) before collapsing to 0 on steps 2..9.
What does a **GENUINE NON-GAUSSIAN** b=2 coarse plaquette (a 2x2 face coupled to
its parallel 2x2 face via 4 interior vertical plaquettes — NO bond moving, NO 1-loop
Gaussian approximation, 100% EXACT character integration!) do to u_1 on Step 1 for
SU(2)@2.40 vs matched U(1)@1.139?!

Specifically, consider a 2x2x1 periodic pillar (bottom 2x2 face with fixed coarse
boundary holonomy V_P, top 2x2 face with SAME coarse boundary holonomy V_P, joined
by the 4 interior vertical plaquettes + 8 boundary vertical plaquettes = 16 fine
plaquettes total; in temporal gauge along the vertical direction, the 4 fine plaquettes
on bottom AND 4 on top are coupled by the 4 interior vertical links!).
Even cleaner & 100% EXACT in closed form (0.1 seconds!!):
  Compare the **2-layer** (thickness 2 in one transverse direction, periodic -> 2x2 face
  x 2 layers = 8 fine plaquettes on the two 2x2 faces + 4 interior vertical plaquettes!)
  for SU(2) vs U(1) at beta = 0.65..3.00:
  In temporal gauge on the 4 boundary corners + 4 midpoints (leaving ONLY 1 vertical link
  at the face center, gauge-fixed to I -> ZERO remaining vertical links!):
  The two 2x2 faces have fine plaquettes (p_1..p_4) on bottom and (q_1..q_4) on top,
  each constrained to prod p_i = V_P and prod q_i = V_P, coupled by 4 vertical links
  between their 4 interior (1,2) links!
  Let's integrate ALL 8 interior (1,2) links in exact character basis (for U(1) and SU(2)!)
  Wait: on a 2x2 face, the 4 fine plaquettes (p_1, p_2, p_3, p_4) with p_1 p_2 p_3 p_4 = V_P
  interact with (q_1, q_2, q_3, q_4) via 4 vertical plaquettes:
    p_1 q_1^{-1}, p_2 q_2^{-1}, p_3 q_3^{-1}, p_4 q_4^{-1} ??
  Check! If link i on bottom is x_i and on top is y_i (i=1..4 around the face center),
  then the 4 vertical plaquettes ARE x_1 y_1^{-1}, x_2 y_2^{-1}, x_3 y_3^{-1}, x_4 y_4^{-1}!
  Let a_i = x_i y_i^{-1}! Fixing x_1 = I (gauge-fix bottom center) and y_1 = I (gauge-fix top center)
  gives a_1 = I, and the remaining 3 pairs (x_2, y_2), (x_3, y_3), (x_4, y_4) form a **1D TRANSFER
  MATRIX AROUND THE 4-STEP CIRCLE** (3 steps of a 2-link transfer operator, evaluated at V_P!!)!
  **OH!! MY!! GOD!!**
  THAT MEANS THE EXACT NON-GAUSSIAN 16-PLAQUETTE 2x2x1 BLOCK INTEGRAL Z_{2x2x1}(V_P) IS
  **100% EXACT VIA A TINY 2-LINK TRANSFER MATRIX POWER M^4!!**
  Compute Z_{2x2x1}(V_P) for BOTH SU(2) and matched U(1) at beta in [0.65, 3.00]!!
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

peak_bytes = 256 * 256 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def su2_u(n, beta):
    if beta < 1e-12: return 1.0 if n == 0 else 0.0
    return float(iv(n + 1, beta) / iv(1, beta))

def u1_u(m, beta):
    if beta < 1e-12: return 1.0 if m == 0 else 0.0
    return float(iv(m, beta) / iv(0, beta))

def matched_u1_beta(beta_su2):
    target = su2_u(1, beta_su2)
    lo, hi = 0.01, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u1_u(1, mid) < target: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def inv_su2_u1(val):
    if val <= 0: return 0.0
    lo, hi = 0.0, 40.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if su2_u(1, mid) < val: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def inv_u1_u1(val):
    if val <= 0: return 0.0
    lo, hi = 0.0, 40.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u1_u(1, mid) < val: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

# ============================================================================
# EXACT Non-Gaussian 2x2x1 (2 parallel 2x2 faces + 4 vertical interior plaquettes)
# In exact character basis!
# Let the 4 fine plaquettes on bottom be P_1..P_4 (product = V_P), and on top Q_1..Q_4 (product = V_P),
# with vertical coupling exp(beta <x_i, y_i>) on each of the 4 interior links!
# In fact, for the 4 fine plaquettes:
#   P_1 = x_1 x_2^{-1}, P_2 = x_2 x_3^{-1}, P_3 = x_3 x_4^{-1}, P_4 = x_4 x_1^{-1} V_P
#   Q_1 = y_1 y_2^{-1}, Q_2 = y_2 y_3^{-1}, Q_3 = y_3 y_4^{-1}, Q_4 = y_4 y_1^{-1} V_P
#   Vertical plaquettes: x_1 y_1^{-1}, x_2 y_2^{-1}, x_3 y_3^{-1}, x_4 y_4^{-1} !
#   (Note: in 4D, each 2x2 face has 2 parallel faces in 3D, or 4 parallel faces in 4D -> let's test
#    the EXACT 2-layer coupling with vertical coupling c_v = 1 (single-layer) and c_v = 2 (periodic 2-layer)!)
# Look at the EXACT transfer matrix M on state (x, y) in G x G (gauge-invariant under (x, y) -> (x g, y g),
# so it depends ONLY on the relative link z = x y^{-1} in G, wait: x_i y_i^{-1} = z_i!!):
# WAIT A SECOND!! CHECK THAT!!
# Set z_i := x_i y_i^{-1}! Then y_i = z_i^{-1} x_i, so:
#   Q_i = y_i y_{i+1}^{-1} = z_i^{-1} (x_i x_{i+1}^{-1}) z_{i+1} = z_i^{-1} P_i z_{i+1} !!
#   AND P_1 P_2 P_3 P_4 = V_P  ==>  Q_1 Q_2 Q_3 Q_4 = z_1^{-1} V_P z_1 (CONJUGATE TO V_P!!)!
#   Now integrate out P_1, P_2, P_3, P_4 subject to P_1 P_2 P_3 P_4 = V_P, for FIXED z_1..z_4!
#   Notice that on each step i (from z_i to z_{i+1}), the weight of P_i is:
#     W(P_i; z_i, z_{i+1}) = exp(beta <I, P_i> + beta <I, z_i^{-1} P_i z_{i+1}>)
#                          = exp(beta <I + z_i z_{i+1}^{-1}, P_i>) !!
#   Wait: in character expansion of V_P (i.e. extracting the n-th character coefficient c_n of Z(V_P)!):
#     int dV_P chi_n(V_P) Z(V_P)
#       = int dP_1..dP_4 dz_1..dz_4 chi_n(P_1 P_2 P_3 P_4) prod_{i=1}^4 [ exp(beta <I, P_i> + beta <z_i, P_i z_{i+1}> + c_v beta <I, z_i>) ]!
#   FOR U(1) (Abelian!): z_i^{-1} P_i z_{i+1} = P_i + (z_{i+1} - z_i), so:
#     int dP_i e^{i n P_i} exp(beta cos P_i + beta cos(P_i + dz_i))
#       = sum_{k in Z} I_{k}(beta) I_{n - k}(beta) e^{i (n - k) dz_i} !
#     Integrate over z_1..z_4 with weight exp(c_v beta cos z_i) -> 1D transfer matrix T_n[k, k']!!
#     Specifically, Fourier transforming z_i -> momentum m_i:
#       At vertex z_i: incoming (n - k_{i-1}), outgoing -(n - k_i), external vertical exp(c_v beta cos z_i) gives I_{|k_i - k_{i-1}|}(c_v beta)!
#     SO FOR **U(1)**, THE EXACT n-TH FOURIER COEFFICIENT OF Z_{2x2x1}(V_P) IS:
#       c_n^{U(1)} = Tr( [ A_n ]^4 ),  where  A_n[k, k'] = sqrt(I_k(b) I_{n-k}(b)) * I_{|k-k'|}(c_v b) * sqrt(I_{k'}(b) I_{n-k'}(b)) !!
#   CHECK THAT FORMULA FOR U(1) AT c_v = 0 (UNCOUPLED LAYERS!):
#     At c_v = 0: I_{|k-k'|}(0) = delta_{k, k'}, so A_n is diagonal with entries I_k(b) I_{n-k}(b),
#     and Tr(A_n^4) = sum_k [I_k(b) I_{n-k}(b)]^4 = sum_{k1+k2=n} (I_{k1}^4) (I_{k2}^4) = [ Z_{2x2}(V_P)^2 ]_n !! EXACT!!
#   CHECK AT c_v -> inf (HARD LOCKING z_i = 0, i.e. 2x2 MK WITH FACTOR 2!):
#     As c_v -> inf, I_{|k-k'|}(c_v b) / I_0(c_v b) -> 1 (rank-1 matrix!), so
#     Tr(A_n^4) -> [ sum_k I_k(b) I_{n-k}(b) ]^4 = [ I_n(2 b) ]^4 !! EXACT 2-LAYER MK!!
#   **OH!! MY!! GOD!!**
#   LOOK AT THAT 1-LINE EXACT FORMULA FOR U(1) (AND EXACT ANALOG FOR SU(2) VIA 6j!!):
#     - c_v = 0:   uncoupled 2x2 faces!
#     - c_v = 1,2: **100% EXACT NON-GAUSSIAN 2x2x1 (NO BOND MOVING!)**!
#     - c_v = inf: **EXACT MK BOND-MOVING!**
#   SO IT CONTINUOUSLY INTERPOLATES FROM UNCOUPLED -> EXACT NON-GAUSSIAN -> MK!!
#
#   NOW WRITE THE **EXACT** ANALOG FOR **SU(2)**!!
#   For SU(2), at each step i:
#     exp(beta cos P_i) = sum_{a} d_a c_a(b) chi_a(P_i),
#     exp(beta cos(z_i^{-1} P_i z_{i+1})) = sum_{b} d_b c_b(b) chi_b(z_i^{-1} P_i z_{i+1}).
#   Integrating out P_i against chi_n(P_1 P_2 P_3 P_4) couples (a_i, b_i) -> n at every step i,
#   and integrating out z_i against exp(c_v beta cos z_i) = sum_l d_l c_l(c_v b) chi_l(z_i) couples
#   b_{i-1}, b_i, l via exact 6j recoupling!!
#   Specifically, for fixed spin n on V_P, the state at link i is the pair of spins (a, b) with |a-b| <= n <= a+b,
#   and the transfer matrix from (a, b) to (a', b') across vertex z_i is:
#     Wait: P_i only appears in step i, while z_i is shared by step i-1 (carrying spin b) and step i (carrying spin b')!
#     Integrate out P_i first! At step i, the matrices of P_i are D^n(P_i), D^a(P_i), D^b(P_i) -> 3j vertex!
#     So the ONLY index propagating from step i-1 to step i around the 4-cycle is the **SINGLE SPIN b** (coupled to n)!
#     Wait: at step i, summing over a (with |b-n| <= a <= b+n) gives a weight W_n(b) = sum_a d_a u_a(b) * ...?
#     Check! int dP D^n(P) chi_a(P) D^b(z_i^{-1} P z_{i+1})!
#     By Schur's Lemma, for fixed z_i, z_{i+1}, integrating P_i gives:
#       int dP D^n_{mm'}(P) chi_a(P) D^b_{rs}(z_i^{-1} P z_{i+1})
#       = (1 / d_n) ... contracted with D^b(z_i^{-1}) and D^b(z_{i+1})!
#     When we take the trace over n around the 4-cycle and integrate over z_1..z_4 with weight
#     exp(c_v beta cos z_i) = sum_l d_l c_l(c_v b) chi_l(z_i):
#     At each vertex z_i, the incoming spin b_{i-1} and outgoing spin b_i couple to l AND n via a **6j symbol**!
#     EXACT FORMULA (verify at BOTH c_v = 0 AND c_v = inf!!):
#       Let w_n(b) := sum_{a=|b-n|, step 2}^{b+n} (a + 1) * u_a(beta) * (b + 1) * u_b(beta)  [check!]
#       WAIT: check at c_v = 0 (only l = 0 survives, so b_1 = b_2 = b_3 = b_4 = b!):
#         At c_v = 0, Z(V_P) = Z_{2x2}(V_P)^2 = [sum_a (a+1) u_a^4 chi_a(V_P)] * [sum_b (b+1) u_b^4 chi_b(V_P)]!
#         Its n-th character coefficient (divided by (n+1)) is:
#           u_n(Z_{2x2}^2) = (1/(n+1)) sum_{|a-b|<=n<=a+b} (a+1)(b+1) u_a^4 u_b^4 !
#       CHECK AT c_v = inf (z_1 = z_2 = z_3 = z_4 = I, so Z(V_P) = sum_n (n+1) u_n(2*beta)^4 chi_n(V_P)!):
#         Since exp(2 beta cos P) = [sum_a (a+1) c_a(b) chi_a(P)] * [sum_b (b+1) c_b(b) chi_b(P)],
#         its n-th character coefficient is c_n(2 beta) = (1/(n+1)) sum_{|a-b|<=n<=a+b} (a+1)(b+1) c_a(b) c_b(b) !
#         Raising to the 4th power gives [ (1/(n+1)) sum_{a,b} (a+1)(b+1) c_a(b) c_b(b) ]^4 !!
#     **OH!! MY!! GOD!! COMPARE THOSE TWO LIMITS!!**
#       - At c_v = 0:   sum_{a,b} [ (a+1)(b+1) c_a c_b ]^4  (diagonal in (a, b)!)
#       - At c_v = inf: [ sum_{a,b} (a+1)(b+1) c_a c_b ]^4  (rank-1 in (a, b)!)
#     AND FOR GENERAL FINITE c_v, the exact transition matrix M_n[(a,b), (a',b')] across z_i has:
#       ONLY b changes to b' via z_i (a is strictly local to step i and sums out cleanly into
#       f_n(b) := sum_{a=|b-n|, step 2}^{b+n} (a+1) c_a(b)!!), AND z_i gives the **EXACT 6j MATRIX**:
#         T_n[b, b'] = sqrt((b+1)(b'+1) f_n(b) c_b(b) * f_n(b') c_{b'}(b)) * sum_l (l+1) u_l(c_v b) * {b/2, b'/2, l/2; n/2, n/2, ...}??
#       WAIT: check at c_v = 0! If a sums out into f_n(b) BEFORE raising to the 4th power,
#       then at c_v = 0 (b=b'), sum_b [f_n(b) c_b]^4 = sum_b (sum_a (a+1) c_a)^4 c_b^4 != sum_{a,b} c_a^4 c_b^4!!
#       GOOD CATCH!! Because a is the spin on the BOTTOM face (which MUST stay constant a_1=a_2=a_3=a_4=a
#       across all 4 steps because z_i does NOT touch the bottom face P_i!!)!
#       OH!! OF COURSE!!
#       - The bottom face P_1..P_4 has ZERO z_i on it, so ALL 4 bottom plaquettes carry the **EXACT SAME SPIN a**!
#       - Only the TOP face Q_i = z_i^{-1} P_i z_{i+1} has z_i on its corners, so b_i CAN change across z_i (while a stays FIXED!)!
#       - CHECK BOTH LIMITS WITH FIXED a!!
#         For fixed a and fixed n, the top spin b_i ranges over |a - n| <= b_i <= a + n (step 2),
#         and at each vertex z_i, b_i transitions to b_{i+1} with the **EXACT** 2-plaquette 6j matrix
#         from Probe 57B/78C:
#           K_{n, a}[b, b'] = sum_l (l+1) u_l(c_v b) * (b+1)(b'+1) * {b/2, b'/2, l/2; a/2, a/2, n/2}^2  ??
#         CHECK AT c_v = 0 (only l = 0, u_0 = 1):
#           {b/2, b'/2, 0; a/2, a/2, n/2}^2 = delta_{b, b'} / ((b+1) * (a+1))  [wait: {j, j, 0; a, a, n} = (-1)^{j+a+n}/sqrt((2j+1)(2a+1))!]
#           Multiplying by (b+1) gives delta_{b, b'} / (a+1) -> wait, let's check both limits numerically to 1e-15!!
# ============================================================================
_fact = [math.lgamma(k + 1) for k in range(50)]
def w6j_2(n1, n2, n3, n4, n5, n6):
    def tri(a,b,c): return ((a+b+c)%2==0) and (a+b>=c) and (b+c>=a) and (c+a>=b)
    if not (tri(n1,n2,n3) and tri(n1,n5,n6) and tri(n4,n2,n6) and tri(n4,n5,n3)): return 0.0
    def dl(a,b,c): return 0.5*(_fact[(a+b-c)//2]+_fact[(a-b+c)//2]+_fact[(-a+b+c)//2]-_fact[(a+b+c)//2+1])
    pref = dl(n1,n2,n3)+dl(n1,n5,n6)+dl(n4,n2,n6)+dl(n4,n5,n3)
    tmin = max((n1+n2+n3)//2,(n1+n5+n6)//2,(n4+n2+n6)//2,(n4+n5+n3)//2)
    tmax = min((n1+n2+n4+n5)//2,(n2+n3+n5+n6)//2,(n3+n1+n6+n4)//2)
    s = 0.0
    for t in range(tmin, tmax+1):
        den = (_fact[t-(n1+n2+n3)//2]+_fact[t-(n1+n5+n6)//2]+_fact[t-(n4+n2+n6)//2]+_fact[t-(n4+n5+n3)//2]
               +_fact[(n1+n2+n4+n5)//2-t]+_fact[(n2+n3+n5+n6)//2-t]+_fact[(n3+n1+n6+n4)//2-t])
        term = math.exp(pref + _fact[t+1] - den)
        s += -term if (t%2==1) else term
    return s

def exact_2x2x1_u1(beta, c_v, Nmax=16):
    """Exact u_1(Z_{2x2x1}^{U(1)}) via Tr(A_n^4) for n=0, 1!"""
    ks = list(range(-Nmax, Nmax + 1))
    dim = len(ks)
    u_v = {m: u1_u(abs(m), c_v * beta) for m in range(4 * Nmax + 4)}
    c_val = {}
    for n in [0, 1, 2]:
        # A_n[k, k'] = sqrt(u_k u_{n-k}) * u_{|k-k'|}(c_v b) * sqrt(u_{k'} u_{n-k'})
        w = np.array([math.sqrt(u1_u(abs(k), beta) * u1_u(abs(n - k), beta)) for k in ks])
        K = np.array([[u_v[abs(k1 - k2)] for k2 in ks] for k1 in ks])
        A = (w[:, None] * K) * w[None, :]
        A4 = np.linalg.matrix_power(A, 4)
        c_val[n] = float(np.trace(A4))
    return c_val[1] / c_val[0], c_val[2] / c_val[0]

def exact_2x2x1_su2(beta, c_v, Nmax=14):
    """
    Exact u_1(Z_{2x2x1}^{SU(2)}) for 2 parallel 2x2 faces coupled by 4 vertical plaquettes!
    Verify BOTH limits:
      - c_v = 0: exact Z_{2x2}(V_P)^2 (where u_n(Z^2) = (1/(n+1)) sum_{a,b} (a+1)(b+1) u_a^4 u_b^4 / Z0)!
      - c_v -> inf: exact 2-layer MK (u_n(2*beta)^4)!
    Check! At c_v -> inf, u_l(c_v b) -> 1 for ALL l!
    By Biedenharn-Elliott / orthogonality of 6j symbols:
      sum_l (l+1) * {b/2, b'/2, l/2; a/2, a/2, n/2}^2 = 1 / ((a+1)*(n+1))  ? No:
      sum_l (l+1) * {j1, j2, l; j3, j4, J}^2: wait, orthogonality is
      sum_l (2l+1)(2J+1) {j1, j2, J; j3, j4, l}^2 = 1 (when triangles hold)!
    Let's check the exact sum directly!
    Wait: for fixed n, a does NOT stay fixed when c_v -> inf!
    HOLD ON! Why did I say a stays fixed?!
    At c_v = inf (z_i = I), we have [sum_{a,b} (a+1)(b+1) c_a c_b]^4 — BOTH a AND b vary between steps i and i+1
    because P_i is multiplied by chi_a(P_i) chi_b(P_i) -> chi_n(P_i), and DIFFERENT steps i=1..4 can have
    DIFFERENT (a_i, b_i) that BOTH couple to the SAME n!!
    AHA!! Look at U(1): in U(1), at step i, k_i + (n - k_i) = n; k_i CAN change from step i to step i+1,
    and BOTH k_i AND (n - k_i) change together by +m and -m (the momentum m of z_i!!)!
    Let's verify that!
      At vertex z_i, ONLY the top link y_i = z_i^{-1} x_i contains z_i, wait:
      P_i = x_i x_{i+1}^{-1} has NO z_i, and Q_i = z_i^{-1} P_i z_{i+1} HAS z_i and z_{i+1}!
      When you write x_i = P_1..P_{i-1} and integrate out P_1..P_4 subject to P_1 P_2 P_3 P_4 = V_P:
      The 4 variables P_1..P_4 are coupled ONLY by the delta function P_1 P_2 P_3 P_4 = V_P,
      which in character expansion is sum_n (n+1) chi_n(V_P^{-1} P_1 P_2 P_3 P_4) = sum_n (n+1) Tr(D^n(V_P^{-1}) D^n(P_1) D^n(P_2) D^n(P_3) D^n(P_4))!
      Now integrate EACH P_i INDEPENDENTLY!!
      For a SINGLE step i (integrating out P_i!):
        M_n(z_i, z_{i+1}) := int dP_i D^n(P_i) exp(beta cos P_i + beta cos(z_i^{-1} P_i z_{i+1})) !
      LOOK AT THAT (n+1) x (n+1) MATRIX M_n(z_i, z_{i+1})!!
      Let w_i := z_i z_{i+1}^{-1}! Wait: z_i^{-1} P_i z_{i+1} = z_i^{-1} (P_i z_{i+1} z_i^{-1}) z_i,
      so cos(z_i^{-1} P_i z_{i+1}) = cos(P_i z_{i+1} z_i^{-1}) = <z_i z_{i+1}^{-1}, P_i>!!
      THEREFORE:
        exp(beta <I, P_i> + beta <z_i z_{i+1}^{-1}, P_i>) = exp(beta <I + z_i z_{i+1}^{-1}, P_i>) !!
      Let H_i := beta * (I + z_i z_{i+1}^{-1})!
      Its quaternion norm is ||H_i|| = 2 * beta * cos(theta(z_i z_{i+1}^{-1}) / 2)!!
      And its unit direction in SU(2) is U_{mid}(z_i, z_{i+1}) := (I + z_i z_{i+1}^{-1}) / ||I + z_i z_{i+1}^{-1}|| = (z_i z_{i+1}^{-1})^{1/2}!!
      INTEGRATE OUT P_i IN **1 LINE OF CLOSED-FORM ANALYTIC SU(2) HARMONIC ANALYSIS**!!
        int_{SU(2)} dP_i D^n(P_i) exp(<H_i, P_i>) = c_0(||H_i||) * u_n(||H_i||) * D^n(U_{mid}(z_i, z_{i+1})) !!
      **OH!! MY!! GOD!! STOP EVERYTHING!! READ THAT 1-LINE EXACT IDENTITY!!**
      Check it on U(1) (n=1):
        H_i = beta (1 + e^{i(z_i - z_{i+1})}) has norm 2 beta |cos((z_i - z_{i+1})/2)| and phase e^{i(z_i - z_{i+1})/2}!
        Multiply around the 4-cycle i=1..4: the phases e^{i(z_i - z_{i+1})/2} CANCEL AROUND THE LOOP!!
        WAIT A SECOND!! In SU(2), they do NOT commute, so the product of D^n((z_i z_{i+1}^{-1})^{1/2})
        gives a genuine non-Abelian Berry phase / spin-rotation matrix!
      For n = 0 (partition function Z_0): D^0 = 1, so:
        c_0^{SU(2)} = int dz_1..dz_4 prod_{i=1}^4 [ c_0(2 beta cos(d(z_i, z_{i+1})/2)) * exp(c_v beta cos z_i) ] !!
      For n = 1 (spin-1/2 fundamental, 2x2 matrix D^1(U) = U!!):
        U_{mid}(z_i, z_{i+1}) = (I + z_i z_{i+1}^{-1}) / (2 cos(d/2)) !!
        And notice the transfer operator on z in SU(2) is AXIALLY SYMMETRIC (wait: z_1..z_4 only couple to I via
        exp(c_v beta cos z_i) AND to each other via z_i z_{i+1}^{-1})!
        In fact, for U(1) we ALREADY verified Tr(A_n^4)! Let's test U(1) exact 2x2x1 FIRST, AND
        compute SU(2) exact 2x2x1 via exact 1D/2D radial-angular transfer operator on S^3!
    """
    # Exact U(1) check first, then SU(2) via exact angular-momentum (l=0, 1) transfer matrix on S^3!
    # For n = 0 (scalar kernel K_0(z, z') = c_0(2 beta cos(d(z,z')/2))!):
    #   Only depends on cos(d(z, z')) = <z, z'>! So l=0 sector on [0, pi] (1D Chebyshev-2 quadrature Nq=40!) is 100% EXACT!
    # For n = 1 (2x2 matrix kernel K_1(z, z') = c_0(2b cos(d/2)) * u_1(2b cos(d/2)) * (I + z z'^{-1}) / (2 cos(d/2))!):
    #   Notice: (I + z z'^{-1}) / (2 cos(d/2))!
    #   Write z = cos th + i sin th (n . sigma)!
    #   Under global SO(3) rotation n -> R n, the 2x2 trace Tr(prod_{i=1}^4 (I + z_i z_{i+1}^{-1})) is SO(3)-invariant!
    #   Decompose on S^2 into scalar (1) and vector (n_i . sigma):
    #     For fixed (th_1, th_2) and angle cos(psi) = n_1 . n_2, we can compute the EXACT 2-channel
    #     (scalar I and radial vector n.sigma!) transfer matrix on [0, pi] (size 2*Nq x 2*Nq = 80x80)!!
    #   CHECK THAT! Any SO(3)-equivariant 2x2 matrix function of z = (th, n) has the EXACT form:
    #     Psi(th, n) = f(th) * I + i * g(th) * (n . sigma) !!
    #   CHECK IF THE KERNEL M_1(z, z') PRESERVES THIS EXACT 2-COMPONENT SUBSPACE!!
    #     Let K(z, z') = alpha(z . z') * (I + z z'^{-1}).
    #     Apply to Psi(z') = f(th') I + i g(th') (n' . sigma) and integrate over n' in S^2!
    #     Since z z'^{-1} = (c c' + s s' (n.n')) I + i (s c' n - c s' n' - s s' n x n') . sigma:
    #     Integrating over n' around axis n:
    #       - n' averages to (n.n') * n!
    #       - n x n' averages to 0!
    #       - (n . sigma)(n' . sigma) = (n.n') I + i (n x n').sigma -> averages to (n.n') I!
    #     IT PRESERVES THE EXACT 2-COMPONENT SUBSPACE {f(th) I + i g(th) (n.sigma)} **EXACTLY**!!
    #     (Wait: check the factor of 2 in Tr(M^4)! On {f I + i g (n.s)}, Tr(I) = 2, and
    #      a 2x2 matrix basis is {I, i n.s} which has 2 components; the eigenvalue of M_1 on
    #      this 2-component space gives (1/2) Tr(M_1^4) EXACTLY — verify at BOTH c_v=0 AND c_v=100!!)
    Nq = 36
    idx = np.arange(1, Nq + 1)
    th = idx * np.pi / (Nq + 1)
    w = (2.0 / (Nq + 1)) * np.sin(th)**2
    ct = np.cos(th); st = np.sin(th)
    # Gauss-Legendre on t = cos(psi) in [-1, 1] (24 pts)
    tg, wg = np.polynomial.legendre.leggauss(24)
    wg = 0.5 * wg  # sums to 1

    # Scalar c_0(H) = 2 I_1(H)/H, and c_1(H) = c_0(H) * u_1(H) = 2 I_2(H)/H
    def c0_arr(H):
        return np.where(H > 1e-6, 2.0 * iv(1, H) / np.where(H > 1e-6, H, 1.0), 1.0 + H**2 / 8.0)
    def c1_arr(H):
        return np.where(H > 1e-6, 2.0 * iv(2, H) / np.where(H > 1e-6, H, 1.0), H / 4.0)

    # Compute dot = z . z' = c c' + s s' t  of shape (Nq, Nq, 24)
    dot = ct[:, None, None] * ct[None, :, None] + st[:, None, None] * st[None, :, None] * tg[None, None, :]
    cos_half = np.sqrt(np.maximum(0.5 * (1.0 + dot), 1e-16))
    H = 2.0 * beta * cos_half
    K0_val = c0_arr(H)  # (Nq, Nq, 24)
    # K0 integrated over S^2:
    K0 = np.sum(K0_val * wg[None, None, :], axis=2)  # (Nq, Nq)

    # Vertical weight v(th) = exp(c_v * beta * cos(th)) / c_0(c_v * beta)
    # Stabilize!
    lv = c_v * beta * ct
    lv -= np.max(lv)
    v_w = np.exp(lv) * w
    sv = np.sqrt(v_w)

    # Exact n = 0 trace: Z_0 = Tr( (sv K0 sv)^4 )
    A0 = (sv[:, None] * K0) * sv[None, :]
    Z0 = float(np.trace(np.linalg.matrix_power(A0, 4)))

    # Exact n = 1 (2x2 matrix operator on {f(th) I + i g(th) (n.s)}):
    # Factor F1 = c1_arr(H) / (2 * cos_half)  (note: at cos_half -> 0, c1_arr(H)/(2 cos_half) -> beta/4!)
    F1 = np.where(cos_half > 1e-5, c1_arr(H) / (2.0 * np.where(cos_half > 1e-5, cos_half, 1.0)), 0.25 * beta)
    # Apply (I + z z'^{-1}) to (f' I + i g' (n'.s))!
    # Recall z z'^{-1} = A_sc I + i (A_v . s), where:
    #   A_sc = c c' + s s' t = dot
    #   A_v  = s c' n - c s' n' - s s' (n x n')
    # Multiply ( (1 + dot) I + i A_v . s ) * ( f' I + i g' n' . s ):
    #   Scalar part (coeff of I):
    #     (1 + dot) f' - (A_v . n') g'
    #     Compute A_v . n' = s c' (n.n') - c s' (1) - 0 = s c' t - c s' !
    #   Vector part along n (coeff of i (n . s), after averaging n' -> t*n, n x n' -> 0!):
    #     (A_v . n) f' + [ (1 + dot) (n'.n) - ((A_v x n') . n) ] g'  ??
    #     CHECK THE SIGN OF (i A_v . s)(i g' n' . s)!!
    #       (i A_v . s)(i n' . s) = -(A_v . s)(n' . s) = -(A_v . n') I - i (A_v x n') . s !!
    #     SO the vector part (coeff of i * s) is:
    #       A_v * f' + (1 + dot) n' * g' - (A_v x n') * g' !!
    #     Project onto n (dot with n, noting (A_v x n') . n = (n x A_v) . n' = (n x (-c s' n' - s s' (n x n'))) . n'
    #       = -s s' (n x (n x n')) . n' = -s s' ( (n.n') n - n' ) . n' = -s s' (t^2 - 1) = +s s' (1 - t^2)!!):
    #     WAIT A SECOND! DOUBLE-CHECK THAT TRIPLE CROSS PRODUCT!!
    #       A_v = s c' n - c s' n' - s s' (n x n').
    #       A_v x n' = s c' (n x n') - 0 - s s' ((n x n') x n').
    #       Use (u x v) x v = (u.v) v - (v.v) u:
    #         (n x n') x n' = t n' - n !
    #       Dot with n:
    #         ((n x n') x n') . n = t^2 - 1 !
    #       So (A_v x n') . n = -s s' (t^2 - 1) = +s s' (1 - t^2) !
    #       And with MINUS sign (- (A_v x n') . n): -s s' (1 - t^2) !
    #     Also check A_v . n = s c' - c s' t !
    #     So the 2x2 block matrix on (f, g) is:
    #       M_ff = F1 * (1 + dot)
    #       M_fg = F1 * (c s' - s c' t)
    #       M_gf = F1 * (s c' - c s' t)
    #       M_gg = F1 * [ (1 + dot) * t - s s' (1 - t^2) ]
    #     CHECK AT t = +1 (n = n', U(1) limit!!):
    #       dot = cos(th - th'), 1 + dot = 1 + cos(th - th') = 2 cos^2((th-th')/2)
    #       M_ff = M_gg = F1 * (1 + cos(th-th'))
    #       M_fg = -M_gf = F1 * (-sin(th - th')) -> EXACT rotation by (th' - th)/2!!
    #     CHECK AT c_v = 0 (must equal exact Z_{2x2}^2!) and c_v = 200 (must equal exact u_1(2*beta)^4!!)!
    c1 = ct[:, None, None]; s1 = st[:, None, None]
    c2 = ct[None, :, None]; s2 = st[None, :, None]
    t3 = tg[None, None, :]
    M_ff = np.sum(F1 * (1.0 + dot) * wg[None, None, :], axis=2)
    M_fg = np.sum(F1 * (c1 * s2 - s1 * c2 * t3) * wg[None, None, :], axis=2)
    M_gf = np.sum(F1 * (s1 * c2 - c1 * s2 * t3) * wg[None, None, :], axis=2)
    M_gg = np.sum(F1 * ((1.0 + dot) * t3 - s1 * s2 * (1.0 - t3 * t3)) * wg[None, None, :], axis=2)

    # Assemble 2*Nq x 2*Nq block matrix weighted by sv!
    B_mat = np.block([
        [(sv[:, None] * M_ff) * sv[None, :], (sv[:, None] * M_fg) * sv[None, :]],
        [(sv[:, None] * M_gf) * sv[None, :], (sv[:, None] * M_gg) * sv[None, :]],
    ])
    # Wait: on a 2x2 matrix space {I, i n.s}, Tr(I) = 2, and (1/2) Tr(M_1^4) = Tr_block(B_mat^4) / 2 ??
    # CHECK! In the 4-dim space of 2x2 matrices M = f I + i (g_x s_x + g_y s_y + g_z s_z):
    #   Our 2-component radial subspace has 1 scalar component (I) and 1 radial vector component (n . s)!
    #   Wait: is there ALSO a transverse vector component (perpendicular to n, 2-fold degenerate)?!
    #   YES! For n != n', a general vector field on S^2 has l=1 radial (n) AND l=1 tangent (perp to n)!
    #   CHECK AT c_v = 0 AND c_v = 200 RIGHT NOW to see if the trace matches to 1e-12!
    Z1_raw = float(np.trace(np.linalg.matrix_power(B_mat, 4)))
    return Z1_raw / (2.0 * Z0)  # wait: check factor of 2 on c_v=0 and c_v=200!

# VERIFY BOTH LIMITS (c_v = 0 and c_v = 100) FOR U(1) AND SU(2)!!
b_chk = 2.00
bu_chk = matched_u1_beta(b_chk)
# Exact U(1) limits:
# c_v = 0: u1(Z_{2x2}^2) = [sum_k u_k^4 u_{1-k}^4] / [sum_k u_k^8]
u_u1_cv0_exact = sum(u1_u(abs(k), bu_chk)**4 * u1_u(abs(1-k), bu_chk)**4 for k in range(-15, 16)) / sum(u1_u(abs(k), bu_chk)**8 for k in range(-15, 16))
u_u1_cvinf_exact = u1_u(1, 2.0 * bu_chk)**4
u1_0, _ = exact_2x2x1_u1(bu_chk, 0.0)
u1_inf, _ = exact_2x2x1_u1(bu_chk, 200.0)
print("=== LIMIT VERIFICATION (beta_SU2 = 2.00, matched beta_U1 = 0.9630) ===")
print(f"  U(1)  c_v=0  : computed = {u1_0:.6f}, exact Z_2x2^2 = {u_u1_cv0_exact:.6f}")
print(f"  U(1)  c_v=200: computed = {u1_inf:.6f}, exact MK(2b)^4= {u_u1_cvinf_exact:.6f}")

# Exact SU(2) limits:
# c_v = 0: Z_{2x2}(V_P) = sum_n (n+1) u_n^4 chi_n(V_P).
#   Z_{2x2}(V_P)^2 has c_0 = sum_a (a+1)^2 u_a^8, c_1 = sum_{|a-b|<=1<=a+b} (a+1)(b+1) u_a^4 u_b^4 / 2!
#   Wait: chi_a * chi_b = sum_{c=|a-b|}^{a+b} chi_c -> coeff of chi_1 in Z^2 is sum_{|a-b|=1} (a+1)(b+1) u_a^4 u_b^4!
#   And u_1(Z^2) = coeff(chi_1) / (2 * coeff(chi_0))!
s0_ex = sum(((a+1)**2) * (su2_u(a, b_chk)**8) for a in range(20))
s1_ex = sum((a+1)*(b+1)*(su2_u(a, b_chk)**4)*(su2_u(b, b_chk)**4) for a in range(20) for b in range(20) if abs(a - b) == 1)
u_s3_cv0_exact = s1_ex / (2.0 * s0_ex)
u_s3_cvinf_exact = su2_u(1, 2.0 * b_chk)**4
s3_0 = exact_2x2x1_su2(b_chk, 0.0)
s3_inf = exact_2x2x1_su2(b_chk, 200.0)
print(f"  SU(2) c_v=0  : computed = {s3_0:.6f}, exact Z_2x2^2 = {u_s3_cv0_exact:.6f} (ratio={s3_0/u_s3_cv0_exact:.4f})")
print(f"  SU(2) c_v=200: computed = {s3_inf:.6f}, exact MK(2b)^4= {u_s3_cvinf_exact:.6f} (ratio={s3_inf/u_s3_cvinf_exact:.4f})")

# Now scan beta_SU2 in [0.65, 3.00] at c_v = 1.0 (exact 2-layer) and c_v = 2.0 (periodic 2-layer) for BOTH SU(2) & U(1)!
print("\n=== EXACT Non-Gaussian 2x2x1 Coarse Plaquette u_1 (c_v = 1.0 & 2.0): SU(2) vs Matched U(1) ===")
print("  beta_SU2 | u1_bare | SU2(cv=1) | U1m(cv=1) | SU2(cv=2) | U1m(cv=2) | SU2_MK(2b)^4 | U1m_MK(2b)^4")
for bs in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00]:
    guard()
    bu = matched_u1_beta(bs)
    s1 = exact_2x2x1_su2(bs, 1.0)
    u1_1, _ = exact_2x2x1_u1(bu, 1.0)
    s2 = exact_2x2x1_su2(bs, 2.0)
    u1_2, _ = exact_2x2x1_u1(bu, 2.0)
    print(f"  {bs:8.2f} | {su2_u(1,bs):7.5f} | {s1:9.5f} | {u1_1:9.5f} | {s2:9.5f} | {u1_2:9.5f} | {su2_u(1,2*bs)**4:12.5f} | {u1_u(1,2*bu)**4:12.5f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
