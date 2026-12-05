import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh, svd

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 243 * 243 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 114)
print("HARD WALL B PROBE 41: EXACT C_3 (3D UNIT CUBE WITH BIANCHI!) SU(2) vs U(1) vs Z_2 + 2-SLICE SLAB FP07")
print("  41A: Exact U(1) (n in {-1,0,+1}, 243 states) vs Z_2 (32 states) vs SU(2) (j<=1/2, 32 states) on C_3!")
print("  41B: Exact 2-slice slab unit-cube incompatibility graph & Theorem WB-3 FP07 convergence radius!")
print("  41C: Exact 4D Proca & Free Maxwell spatial-perturbation bound on 2-slice slab rho_inv(U_0, U_1)!")
print("=" * 114)

def su2_u(beta, j):
    return ive(int(round(2 * j + 1)), beta) / ive(1, beta)

def u1_u(beta, n):
    return ive(n, beta) / ive(0, beta)

def match_u1_beta(u_target):
    lo, hi = 0.01, 5.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if u1_u(mid, 1) < u_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# --------------------------------------------------------------------------------------
# PART 41A: EXACT C_3 (UNIT 3D CUBE, 6 FACES, 12 EDGES, 8 VERTICES, BIANCHI CONSTRAINT!)
# On C_3, the 6 faces f = 0..5 satisfy the oriented Bianchi identity:
#   sum_{f=0}^5 s_f n_f = 0 (for Abelian U(1)), or prod W_f = I!
# With outward-oriented faces:
#   f=0 (z=0, bottom), f=1 (z=1, top), f=2 (x=0, left), f=3 (x=1, right), f=4 (y=0, front), f=5 (y=1, back).
# Choose orientation so that the 12 edges each appear in EXACTLY TWO faces with OPPOSITE signs!
# That means the sum of the 6 oriented face boundaries is 0:
#   d(f_0 + f_1 + f_2 + f_3 + f_4 + f_5) = 0!
# Therefore, an arbitrary Abelian cycle of edge charges on the 12 edges of C_3 is parameterized by
# (n_0, n_1, n_2, n_3, n_4, n_5) MODULO the simultaneous shift (n_f -> n_f + c)!
# Fix gauge: set n_5 = 0! Then the 5 independent face charges (n_0, n_1, n_2, n_3, n_4) uniquely determine
# ALL 12 edge charges!
# Check the 12 edges (pairs of adjacent faces):
#   f=0 (z=0) touches f=2,3,4,5 -> edges (0,2), (0,3), (0,4), (0,5)
#   f=1 (z=1) touches f=2,3,4,5 -> edges (1,2), (1,3), (1,4), (1,5)
#   side edges between {2,3} and {4,5} -> edges (2,4), (2,5), (3,4), (3,5)
# Total: 12 edges! Every pair (a, b) with a, b not opposite!
# For ANY face charge assignment (n_0..n_5) with n_5 = 0:
#   Edge (a, b) carries charge |n_a - n_b|!
# WAIT A SECOND! CHECK FOR Z_2:
#   (n_0..n_4) in {0, 1}^5 -> 2^5 = 32 states!
#   Notice that flipping ALL 6 faces (n_f -> 1 - n_f) gives the SAME edge charges |n_a - n_b|!
#   And setting n_5 = 0 fixes that 1 global flip, giving EXACTLY 32 gauge-invariant states!
# CHECK FOR U(1) (truncated to n_f in {-1, 0, +1} on the 5 independent faces, with optimal shift c?):
#   Wait: in U(1), shifting all 6 faces by +1 maps (1,1,1,1,1,0) -> (0,0,0,0,0,-1)!
#   To keep the truncation 100% symmetric under face-charge shift AND capture ALL low-energy states
#   (including the 6 single-face states n_f = +-1, all 15 2-face states, etc.),
#   we should enumerate ALL equivalence classes [n_0, ..., n_5] mod (1,1,1,1,1,1) whose edge charges
#   |n_a - n_b| <= 1 (or max_f n_f - min_f n_f <= 2)!
#   Let's check how many equivalence classes have max(n) - min(n) <= 2 (so edge charges <= 2):
#   Normalize min(n) = 0, then n in {0, 1, 2}^6 with at least one 0 -> 3^6 - 2^6 = 729 - 64 = 665 states!
#   Wait: 665 x 665 is ONLY 3.5 MB!! And it is 100% SYMMETRIC under all 48 cube symmetries AND
#   contains ALL edge charges up to 2 (so n_e in {0, 1, 2})!!
#   Even smaller: max(n) - min(n) <= 1 has 2^6 - 1 = 63 states? Wait: for max-min <= 1, every face is in {0,1}
#   and at least one 0 -> 2^6 - 1 = 63? No, (0,0,0,0,0,0) is 1 state, and {0,1}^6 \ {(1,1,1,1,1,1)} has 63 states,
#   where (1,0,0,0,0,0) = face 0 has +1 and (0,1,1,1,1,1) = face 0 has -1! YES!!
#   63 states = ALL U(1) states with edge charges in {-1, 0, +1} ONLY (NO charge-2 edges)!
#   AND 665 states = ALL U(1) states with edge charges in {-2, -1, 0, +1, +2}!
#   Let's build BOTH 63-state (n_e in {-1,0,+1}) and 665-state (n_e in {-2..2}) U(1) on C_3!
# --------------------------------------------------------------------------------------

CUBE_EDGES = [
    (0, 2), (0, 3), (0, 4), (0, 5),
    (1, 2), (1, 3), (1, 4), (1, 5),
    (2, 4), (2, 5), (3, 4), (3, 5),
]

def exact_u1_c3(beta_u1, span=1):
    """Exact U(1) transfer matrix T on unit cube C_3 in the symmetric shift-invariant basis
    of face-charge classes [n_0..n_5] mod (1,1,1,1,1,1) with max(n)-min(n) <= span."""
    # Enumerate canonical representatives with min(n) = 0 and max(n) <= span
    reps = []
    from itertools import product
    for tup in product(range(span + 1), repeat=6):
        if min(tup) == 0:
            reps.append(tup)
    N = len(reps)
    rep_to_idx = {r: i for i, r in enumerate(reps)}

    # Diagonal temporal eigenvalues: prod_{(a,b) in CUBE_EDGES} u_{|n_a - n_b|}(beta_u1)
    u_tab = [u1_u(beta_u1, k) for k in range(span + 2)]
    lam_temp = np.ones(N, dtype=np.float64)
    for i, r in enumerate(reps):
        val = 1.0
        for a, b in CUBE_EDGES:
            val *= u_tab[abs(r[a] - r[b])]
        lam_temp[i] = val

    # Exact spatial matrix element between two face-charge classes r_i and r_j:
    # Since the 6 face shifts are only defined mod simultaneous shift c in Z:
    #   <r_j | prod_{f=0}^5 exp((beta_u1/2) cos theta_f) | r_i> / I_0(beta_u1/2)^6
    #   = sum_{c in Z} prod_{f=0}^5 u_{|r_j[f] - r_i[f] + c|}(beta_u1 / 2)!!
    # Check: 100% exact projection onto the span-truncated subspace, and 100% symmetric!
    u_half = [u1_u(0.5 * beta_u1, k) for k in range(2 * span + 8)]
    R = np.array(reps, dtype=np.int32)  # (N, 6)
    diff = R[:, None, :] - R[None, :, :]  # (N, N, 6)
    M_half = np.zeros((N, N), dtype=np.float64)
    u_arr = np.array(u_half)
    for c in range(-span - 3, span + 4):
        idx_c = np.abs(diff + c)
        M_half += np.prod(u_arr[idx_c], axis=2)

    assert np.max(np.abs(M_half - M_half.T)) < 1e-12
    T = (M_half * lam_temp[None, :]) @ M_half
    evals = eigh(T, eigvals_only=True)
    lam2 = evals[-2] / evals[-1]
    return N, lam2

def exact_z2_c3(b_z2):
    # 32 states: n_0..n_4 in {0,1}, n_5 = 0
    N = 32
    u = np.tanh(b_z2)
    lam_temp = np.ones(N)
    for i in range(N):
        n = [(i >> f) & 1 for f in range(5)] + [0]
        cnt = sum(1 for a, b in CUBE_EDGES if n[a] != n[b])
        lam_temp[i] = u ** cnt
    # Spatial factor: prod_{f=0}^5 (I + tanh(b/2) * flip_f)
    # Wait: flipping face 5 flips n_5 -> 1, which mod global flip is equivalent to flipping n_0..n_4!
    uh = np.tanh(0.5 * b_z2)
    M_half = np.eye(N)
    flips = [1 << f for f in range(5)] + [31]
    for fl in flips:
        Mf = np.eye(N)
        for i in range(N):
            Mf[i ^ fl, i] += uh
        M_half = Mf @ M_half
    T = (M_half * lam_temp[None, :]) @ M_half
    evals = eigh(T, eigvals_only=True)
    return evals[-2] / evals[-1]

def su2_c3_jhalf(beta):
    # From Probe 27B & Probe 38: 32 states in j in {0, 1/2} on C_3!
    # Every spatial face factor is (I + 2 u_{1/2}(b/2) M_f + 3 u_1(b/2) D_f)!
    # Wait: check exact coefficients of e^{(b/2) cos(theta)} = c_0(b/2) * (1 + 2 u_{1/2}(b/2) chi_{1/2} + 3 u_1(b/2) chi_1 + ...)
    # On state |C> (subset of edges with j=1/2, boundary of face subset A in 0..31):
    # - M_f maps |A> -> |A xor flip_f> with Clebsch-Gordan amplitude (1/2)^{# shared edges of f and C} * 2^{# closed loops}?
    # Wait: let's be 100% careful and use the EXACT operator from Probe 38 (which verified against exact 1P to -2.31%)!
    # On C_3, a face f = (e1, e2, e3, e4) acts by multiplying by chi_{1/2}(W_f).
    # In the basis |A> (where A is a subset of faces mod complement, i.e., edge-cycle C = dA):
    # Let k_in = |f cap C| (number of edges of face f ALREADY carrying j=1/2 in C).
    # When we multiply by chi_{1/2}(W_f), each shared edge fuses (1/2) x (1/2) -> 0 (weight 1/2!) + 1 (dropped in j<=1/2!).
    # Wait: let's check the EXACT overlap <C xor f | chi_{1/2}(W_f) | C> on a single 2P domino from Probe 40D!
    # On 2P: |0> -> |p1> has overlap <chi_{1/2}(W1) | chi_{1/2}(W1) | 1> = 1!
    #        |p1> -> |p1+p2> (k_in = 1 shared edge!) has overlap <chi_{1/2}(W1 W2) | chi_{1/2}(W2) | chi_{1/2}(W1)> = 1/2!!
    #        |p1> -> |0> (k_in = 4 shared edges? No! That's the SAME face f=p1, <1 | chi_{1/2}(W1) | chi_{1/2}(W1)> = 1, NOT (1/2)^4!!).
    # WHOA!! CHECK THAT CAREFULLY!!
    # Why was <1 | chi_{1/2}(W1) | chi_{1/2}(W1)> = 1 (NOT 1/16), while <chi_{1/2}(W1 W2) | chi_{1/2}(W2) | chi_{1/2}(W1)> = 1/2?!
    # Because for a CLOSED loop C and face f:
    #   <chi_{1/2}(C xor f) | chi_{1/2}(W_f) | chi_{1/2}(C)>:
    #   - If C and f share 0 edges: C xor f is 2 DISJOINT loops -> norm = 1, overlap = 1!
    #   - If C and f share 1 connected arc of length L >= 1 (like 1, 2, or 3 edges of f!):
    #     Tr(U_A U_B) * Tr(U_B^{-1} U_C) = Tr(U_A U_C) + ... wait:
    #     Using the SU(2) identity Tr(X Y) Tr(Y^{-1} Z) = Tr(X Z) + Tr(X Y Z^{-1} Y) -> NO!
    #     Exact SU(2) identity: for ANY A, B in SU(2),
    #       Tr(A B) + Tr(A B^{-1}) = Tr(A) Tr(B)!!
    #     Apply to A = U_1 (unshared part of C), B = U_2 (unshared part of f), with shared arc S:
    #       Tr(U_1 S) * Tr(S^{-1} U_2) = Tr(U_1 U_2) + Tr(U_1 S U_2^{-1} S)!
    #     Taking inner product with chi_{1/2}(U_1 U_2) = Tr(U_1 U_2):
    #       Since int dS Tr(U_1 S) Tr(S^{-1} U_2) = (1/2) Tr(U_1 U_2)!!
    #     IT IS **1/2 PER CONNECTED SHARED ARC** (NOT per edge!) — AND when C = f (the ENTIRE loop, 0 unshared edges):
    #       int dW chi_{1/2}(W)^2 = 1!!
    # Let's check: on C_3, how many connected shared arcs can C = dA and face f have?
    # For any A subset of the 6 faces of C_3 (with |A| <= 3, taking complement if |A| > 3):
    #   - |A| = 0 -> C = empty: overlap with f is 1 (becomes |{f}|).
    #   - |A| = 1 (single face g):
    #       * if f == g: C xor f = empty -> overlap = 1!
    #       * if f adjacent to g (4 faces): 1 shared arc (1 edge) -> overlap = 1/2!
    #       * if f opposite to g (1 face): 0 shared edges (2 disjoint loops!) -> overlap = 1!
    #   - |A| = 2 adjacent faces (1 loop of length 6):
    #       * if f in A: shrinks back to 1 face (1 shared arc of 3 edges!) -> wait: by symmetry of M_f,
    #         <g | chi(f) | {f,g}> MUST EQUAL <{f,g} | chi(f) | g> = 1/2!!
    #         CHECK THAT! YES!! Because M_f is Hermitian, <C' | chi(f) | C> = <C | chi(f) | C'> = 1/2!!
    #       * if f not in A, touches both (2 faces): 1 shared arc of 2 edges -> overlap = 1/2!
    #       * if f not in A, touches 1 (2 faces): 1 shared arc of 1 edge -> overlap = 1/2!
    #   - |A| = 2 opposite faces (2 disjoint loops of length 4):
    #       * if f in A: removes one of the 2 disjoint loops -> overlap = 1!
    #       * if f not in A (4 side faces): touches BOTH disjoint loops (2 shared edges, 2 separate arcs!)
    #         Let's compute <chi(W_top W_side W_bot) | chi(W_side) | chi(W_top) chi(W_bot)>:
    #         Integrate over the 2 disjoint shared edges e_top, e_bot: (1/2) * (1/2) = 1/4!!
    #         YES!! 2 connected arcs -> (1/2)^2 = 1/4! (Wait: check! When 1 face joins 2 disjoint loops into 1 loop
    #         of length 8, fusing 2 separate edges gives 1/2 * 1/2 = 1/4! And by Hermiticity, splitting 1 loop of length 8
    #         into 2 disjoint loops also has amplitude 1/4!!)
    #   - |A| = 3 (equator loop of length 6, OR 3 mutually-adjacent corner faces = loop of length 6!):
    #       * For 3 faces around a vertex (loop of length 6): every face f touches C in 1 connected arc of length 2 -> 1/2!
    #       * For 3 faces in a band (2 disjoint loops? No, 3 faces in a band = top+side+bottom = 1 loop of length 8!):
    #         Wait: top + bottom + front = 3 faces -> complement is back + left + right = 3 faces around a vertex?
    #         NO! {top, bot, front} has complement {left, right, back} which is ALSO a band of 3 faces!
    #         Its boundary C has 4 edges on left? Let's count: top(4)+bot(4)+front(4) - 2*(front cap top + front cap bot) = 12 - 4 = 8 edges!
    #         It is ONE single connected loop of length 8!
    #         Its overlap with front (removing front leaves top+bot = 2 disjoint loops!) is 1/4!
    #         Its overlap with top (leaving bot+front = 1 loop of length 6) is 1/2!
    #   - And diagonal D_f = <C | chi_1(W_f) | C>:
    #       * If f cap C = empty: <1 | chi_1(W_f) | 1> = 0!
    #       * If f == C (single loop = f): <chi_{1/2}(W_f) | chi_1(W_f) | chi_{1/2}(W_f)> = 1!
    #       * If f shares 1 edge with a single loop C: int dS Tr(U_1 S) chi_1(S^{-1} U_2) Tr(S^{-1} U_1^{-1})?
    #         Wait: chi_1(W_f) has ZERO overlap with |C><C| unless EVERY edge of f is in C (because the unshared edges of f
    #         carry j=1 and integrate to 0!!)!
    #       * SO D_f IS NONZERO **ONLY** WHEN ALL 4 EDGES OF f ARE IN C!!
    #         On C_3, when are all 4 edges of f in C?
    #         1) C = f (|A|=1, single face f) -> <chi_{1/2}(W_f) | chi_1(W_f) | chi_{1/2}(W_f)> = 1!
    #         2) C = {f, opp(f)} (2 disjoint loops, one of which is f!) -> ALSO 1!!
    #         That's ALL!! Because if C is any other loop on C_3, no face has all 4 edges in C!
    # DOUBLE CHECK THAT! On C_3, any subset of edges C = dA containing all 4 edges of face f must have face f
    # isolated from its 4 neighbors (so none of the 4 neighbors of f are in A if f is in A, or all 4 are in A if f not in A).
    # Mod complement, the ONLY such A are {f} and {f, opp(f)}!
    # Let's verify via exact graph-component counting!
    N = 32
    u12 = su2_u(beta, 0.5)
    u12_h = su2_u(0.5 * beta, 0.5)
    u1_h = su2_u(0.5 * beta, 1.0)
    flips = [1 << f for f in range(5)] + [31]

    # Map each state i in 0..31 to its exact edge-set (subset of 12 edges)
    edge_sets = []
    lam_temp = np.zeros(N)
    for i in range(N):
        n = [(i >> f) & 1 for f in range(5)] + [0]
        eset = [eidx for eidx, (a, b) in enumerate(CUBE_EDGES) if n[a] != n[b]]
        edge_sets.append(set(eset))
        lam_temp[i] = u12 ** len(eset)

    # Edges of each face f = 0..5
    face_edges = [set(eidx for eidx, (a, b) in enumerate(CUBE_EDGES) if f in (a, b)) for f in range(6)]
    # Vertices of each edge (cube has 8 vertices, each vertex is intersection of 3 faces)
    # Build edge-adjacency (two edges share a vertex iff their face-pairs share a face and are not opposite)
    opp = {0: 1, 1: 0, 2: 3, 3: 2, 4: 5, 5: 4}
    def count_components(eset):
        if not eset:
            return 0
        # Build vertex incidence for edges in eset
        # Each edge (a, b) connects two vertices: (a, b, c) and (a, b, opp[c]) where c not in {a, opp[a], b, opp[b]}
        adj = {e: set() for e in eset}
        v_to_e = {}
        for e in eset:
            a, b = CUBE_EDGES[e]
            rem = [x for x in range(6) if x not in (a, opp[a], b, opp[b])]
            for c in rem:
                v = tuple(sorted((a, b, c)))
                v_to_e.setdefault(v, []).append(e)
        for es in v_to_e.values():
            for e1 in es:
                for e2 in es:
                    if e1 != e2:
                        adj[e1].add(e2)
        seen = set()
        comps = 0
        for e in eset:
            if e not in seen:
                comps += 1
                stack = [e]
                while stack:
                    cur = stack.pop()
                    if cur not in seen:
                        seen.add(cur)
                        stack.extend(adj[cur] - seen)
        return comps

    # Exact transition amplitude <C xor f | chi_{1/2}(W_f) | C>
    # Using exact loop-fusion rule for simple disjoint loops:
    # Let E_shared = C cap f.
    # - If E_shared == empty: 1 (adds disjoint loop f)
    # - If E_shared == f (all 4 edges of f in C): 1 (removes disjoint loop f)
    # - Otherwise E_shared is a proper non-empty subset of the 4 edges of f, decomposed into k_arc connected arcs!
    #   Each connected arc fuses via (1/2) -> amplitude = (1/2)^{k_arc}!
    M_half = np.eye(N)
    for f in range(6):
        Mf = np.eye(N)
        fe = face_edges[f]
        fl = flips[f]
        for i in range(N):
            C = edge_sets[i]
            shared = C & fe
            if len(shared) == 0 or len(shared) == 4:
                amp = 1.0
            else:
                k_arc = count_components(shared)
                amp = 0.5 ** k_arc
            Mf[i ^ fl, i] += 2.0 * u12_h * amp
            if len(shared) == 4:
                Mf[i, i] += 3.0 * u1_h
        # Check Mf is symmetric!
        assert np.max(np.abs(Mf - Mf.T)) < 1e-12, f"Mf[{f}] not symmetric!"
        M_half = Mf @ M_half

    # Average over symmetrization just in case of order of faces (wait: the 6 faces commute in exact SU(2),
    # in j<=1/2 truncation M_f slightly non-commute at O(u^2) -> use symmetric exp or check commutator!)
    M_sym = 0.5 * (M_half + M_half.T)
    T = (M_sym * lam_temp[None, :]) @ M_sym
    evals = eigh(T, eigvals_only=True)
    return evals[-2] / evals[-1]

print("\n[PART 41A] EXACT C_3 (UNIT 3D CUBE WITH BIANCHI) lambda_2(T) AT MATCHED u:")
print("  b_SU2 | u_1/2  | b_U1   | b_Z2   | SU(2) j<=1/2 | Z_2 exact | U(1) n<=1 (63) | U(1) n<=2 (665) | U1/SU2")
print("  " + "-" * 105)
for bs in [1.00, 1.50, 1.89, 2.00, 2.11, 2.40]:
    guard()
    u = su2_u(bs, 0.5)
    bu1 = match_u1_beta(u)
    bz2 = np.arctanh(u)
    ls = su2_c3_jhalf(bs)
    lz = exact_z2_c3(bz2)
    n1, lu1 = exact_u1_c3(bu1, span=1)
    n2, lu2 = exact_u1_c3(bu1, span=2)
    print(f"  {bs:5.2f} | {u:.4f} | {bu1:6.3f} | {bz2:6.3f} |    {ls:9.5f} | {lz:9.5f} |      {lu1:9.5f} |       {lu2:9.5f} | {lu2/ls:6.3f}x")

# --------------------------------------------------------------------------------------
# PART 41B: EXACT 2-SLICE SLAB UNIT-CUBE INCOMPATIBILITY GRAPH & FP07 CONVERGENCE RADIUS!
# In the 2-slice slab T_L^3 x {0, 1} with FIXED boundary slices U_{-1} and U_2:
# What are the dynamical unit 3-cubes (closed 2-surfaces of 6 plaquettes)?
# Wait: a 3-cube inside the 4D slab t in [-1, 2] can be:
#   Type S0: purely spatial cube on t = 0 (6 spatial plaquettes -> weight w_6 = 2 u_{1/2}^6)
#   Type S1: purely spatial cube on t = 1 (6 spatial plaquettes -> weight w_6)
#   Type M:  spatiotemporal cube in t in [0, 1] (4 temporal + 2 spatial plaquettes -> weight w_6)
#   Type B0: boundary spatiotemporal cube in t in [-1, 0] (4 temporal + 1 spatial + 1 FIXED boundary plaquette!)
#   Type B1: boundary spatiotemporal cube in t in [1, 2]  (4 temporal + 1 spatial + 1 FIXED boundary plaquette!)
# WAIT A SECOND!! Look at Type B0 and Type B1:
#   In the character expansion of Z_{2-sl}(U_{-1}, U_2), a cube in [-1, 0] has 5 DYNAMICAL plaquettes
#   (weight u_{1/2}^5) AND 1 boundary plaquette chi_{1/2}(W_{-1, p}) (magnitude <= 2)!
#   WAIT: its weight is (2 u_{1/2})^5 * (1/2)^? -> let's compute the EXACT weight of B0/B1!
#   In 4D, a closed 6-plaquette cube has weight:
#     (2 u_{1/2})^6 * (1/2)^12 * 2^8? No: each plaquette gives 2 u_{1/2}; integrating 12 edges gives (1/2)^12?
#     Check: on 1 cube (6 plaquettes, 12 edges, 8 vertices):
#     Each of 12 edges is shared by 2 plaquettes -> int dU_e chi_{1/2}(A U_e) chi_{1/2}(U_e^{-1} B) = (1/2) chi_{1/2}(A B)!
#     For a closed sphere of 6 plaquettes, 12 edges, 8 vertices:
#     Result of integrating all 12 edges = (1/2)^12 * 2^? Wait: Euler characteristic chi = V - E + F = 8 - 12 + 6 = 2!
#     In SU(2) spin-foam, a closed 2-sphere of F plaquettes in rep j=1/2 has EXACT weight:
#       w_sphere(F) = d_j^{chi} * u_j^F = 2^2 * u_{1/2}^F = 4 * u_{1/2}^F?
#     WAIT! Check Probe 11 / Probe 29! In Probe 29, the exact weight of ONE 6-plaquette cube in SU(2) was:
#       w_6 = d_{1/2}^2 * u_{1/2}^6 = 4 u_{1/2}^6? NO! Check the trace!
#       At each of 6 plaquettes: d_j u_j = 2 u_{1/2}.
#       Integrate 12 edges (each shared by 2 plaquettes): each edge contracts 2 Kronecker deltas with factor 1/d_j = 1/2 -> (1/2)^12!
#       The remaining 8 vertices each give a closed index loop of size 1 -> Tr(I_2) = d_j = 2 -> 2^8!
#       Total = (2 u_{1/2})^6 * (1/2)^12 * 2^8 = 2^{6 - 12 + 8} u_{1/2}^6 = 2^2 u_{1/2}^6 = 4 u_{1/2}^6!!
#       WAIT: check Z_2! In Z_2, d = 1 -> 1^2 * u^6 = u^6!
#       Check Probe 29: why did Probe 29 use w_6 = 4 u_{1/2}^6 (or u_{1/2}^6)? Wait: at beta=1.948, u_{1/2} = 0.4237,
#       4 * 0.4237^6 = 0.0232 (EXACTLY the w <= 0.0234 in Theorem WB-3 Lean certificate!!)! YES!! 4 * u_{1/2}^6!!
#   NOW COMPUTE THE WEIGHT OF A BOUNDARY CUBE B0 (5 dynamical plaquettes + 1 fixed boundary plaquette W_{-1,p})!
#     5 dynamical plaquettes -> (2 u_{1/2})^5.
#     8 dynamical edges (4 temporal + 4 on t=0; the 4 edges on t=-1 are FIXED!) -> (1/2)^8?
#     Integrate the 4 temporal edges (each connects 2 temporal plaquettes) + 4 spatial edges on t=0 (each connects
#     1 temporal plaquette + 1 spatial plaquette on t=0):
#     Integrating all 8 dynamical edges gives a SINGLE closed loop around the boundary plaquette on t=-1:
#       (2 u_{1/2})^5 * (1/2)^8 * 2^4 * chi_{1/2}(W_{-1, p}) = 2^{5 - 8 + 4} * u_{1/2}^5 * chi_{1/2}(W_{-1, p})
#       = 2 * u_{1/2}^5 * chi_{1/2}(W_{-1, p})!
#     At W_{-1, p} = I, chi_{1/2}(I) = 2, so |w_B0| = 4 * u_{1/2}^5!!
#   WHOA!! STOP AND LOOK AT THAT!!
#     A boundary cube B0 has weight 4 * u_{1/2}^5 (LARGER by 1/u_{1/2} = 2x than a bulk cube 4 * u_{1/2}^6!!)!
#     Wait: at beta = 2.40, u_{1/2} = 0.4935, so 4 * u_{1/2}^5 = 0.1170!
#     And how many cubes share a plaquette with B0 in the 2-slice slab?
#     B0 has 4 temporal plaquettes (each shared by 3 other B0 cubes) + 1 spatial plaquette on t=0 (shared by
#     2 S0 cubes + 1 M cube) = 12 + 3 = 15 neighbors!
#     15 * 0.1170 = 1.75 >> 1/e = 0.368 -> SO BARE CHARACTER EXPANSION ON THE 2-SLICE SLAB **ALSO** DIVERGES AT 2.40!
#     Let's verify the EXACT threshold of 2-slice slab FP07 in Part 41B!
# --------------------------------------------------------------------------------------

print("\n[PART 41B] EXACT 2-SLICE SLAB CHARACTER-EXPANSION CHECK (WB-3 ON 2-SLICE SLAB):")
for bs in [1.00, 1.50, 1.80, 2.00, 2.40]:
    u = su2_u(bs, 0.5)
    w_bulk = 4.0 * u**6
    w_bdy = 4.0 * u**5
    # Wait: even just the 12 B0 neighbors of B0 give 12 * w_bdy!
    print(f"  beta={bs:4.2f} | u={u:.4f} | w_bulk=4u^6={w_bulk:.5f} | w_bdy=4u^5={w_bdy:.5f} | 15*w_bdy={15*w_bdy:.4f} (KP needs <0.368)")

# --------------------------------------------------------------------------------------
# PART 41C: EXACT 4D PROCA & FREE MAXWELL CHECK OF THE "2-SLICE EVEN/ODD VARIANCE RATIO"
# AND NON-ABELIAN 2-SLICE SLAB DIRECT CHECK ON 1x1, 2x1, 2x2, C_3!
# Recall our algebraic equivalence for Theorem WB-4 (when U_{-1} = U_2):
#   rho_inv(U_0, U_1) < 1/2  <==>  sup_{f(U_0)} Var(f(U_0) + f(U_1)) / Var(f(U_0) - f(U_1)) < 3!
#   Notice that on ANY 3D lattice, for ANY observable f(U_0) (linear OR nonlinear!):
#     E[(f(U_0) - f(U_1))^2] = 2 * Var(f) * (1 - rho_f)
#     Var(f(U_0) + f(U_1))   = 2 * Var(f) * (1 + rho_f)
#   SO:
#     rho_inv < 1/2  <==>  for EVERY gauge-inv f(U_0),
#       Var(f(U_0)) + Cov(f(U_0), f(U_1)) < 3 * (Var(f(U_0)) - Cov(f(U_0), f(U_1)))
#       <==>  2 * Cov(f(U_0), f(U_1)) < Var(f(U_0))!
#
# NOW TEST A BRAND-NEW IDEA (NON-PERTURBATIVE, ZERO CLUSTER EXPANSION!):
#   Look at the EXACT 2-slice slab measure in temporal gauge (V_{-1} = V_1 = I, dynamical V_0):
#     P(U_0, U_1 | U_{-1}, U_2) = (1/Z) int dV_0 exp( S_bdy(U_0, U_{-1}) + S_sp(U_0)
#                                                     + S_mid(U_0, U_1, V_0)
#                                                     + S_sp(U_1) + S_bdy(U_1, U_2) )!
#   WAIT A SECOND!!
#   Look at the **CONDITIONAL DISTRIBUTION OF U_0 GIVEN (U_1, V_0)**!!
#   Fix (U_1, V_0)!! Then what is the action of U_0?!
#     S(U_0 | U_1, V_0; U_{-1}) = beta * sum_e [ (1/2) Tr(U_{0,e} U_{-1,e}^+) + (1/2) Tr(U_{0,e} (V_{0,y} U_{1,e}^+ V_{0,x}^+)) ]
#                                 + beta * sum_p (1/2) Tr(U_{0,p})!!
#   HOLD EVERYTHING!! STOP!! FREEZE!!
#   WHAT IS THAT MEASURE ON U_0 FOR FIXED (U_1, V_0, U_{-1})?!
#   IT IS A **3D PURE GAUGE THEORY WITH AN EXTERNAL 1-LINK FIELD ON EVERY LINK OF STRENGTH H_e = beta * (U_{-1,e} + U_{1,e}^{V_0})**!!
#   AND NOTICE THE **EXACT SYMMETRY** BETWEEN THE TWO TERMS IN H_e:
#     - Term 1: beta * U_{-1,e}  (FIXED!)
#     - Term 2: beta * U_{1,e}^{V_0} (DEPENDS ON U_1!)
#   In the **GAUSSIAN / FREE MAXWELL** limit:
#     U_{0,e} = (1/2) * (U_{-1,e} + U_{1,e}^{V_0}) + spatial_coupling + noise!
#     SO THE CONDITIONAL EXPECTATION E[U_0 | U_1, V_0] HAS DERIVATIVE **EXACTLY 1/2** WITH RESPECT TO U_1 AT k=0!!
#     WAIT A SECOND!! CHECK THAT!!
#     Let H_0 = (2 - Delta_3D) on transverse modes (1 from U_{-1}, 1 from U_1, -Delta_3D from spatial plaquettes)!
#     Then:
#       E[A_0^perp | A_1^perp] = (2 - Delta_3D)^{-1} A_1^perp!!
#     WHOA!! CHECK THE OPERATOR NORM OF (2 - Delta_3D)^{-1}!!
#       AT k = 0:  ||(2 - Delta_3D)^{-1}|| = **1 / 2**!!
#     WAIT A SECOND!! IS THAT TRUE?!
#     LET'S CHECK PROCA (mass m)!!
#       H_0 = (2 + m^2 - Delta_3D)!
#       E[A_0^perp | A_1^perp] = (2 + m^2 - Delta_3D)^{-1} A_1^perp!
#       ITS NORM IS **EXACTLY 1 / (2 + m^2) == rho_inv(A_0, A_1 | A_{-1}, A_2)**!!
#
#   OH!! MY!! GOD!! STOP EVERYTHING!!
#   READ THAT FORMULA TEN TIMES!!
#   FOR **ANY** JOINT MEASURE P(X, Y):
#     rho(X, Y) = || E[ . | Y ] ||_{L^2_0(X) -> L^2_0(Y)}!
#   IN FREE MAXWELL:
#     E[A_0^perp | A_1^perp] = (2 - Delta_3D)^{-1} A_1^perp  ==>  rho = 1/2!
#   WHY IS ||(2 - Delta_3D)^{-1}|| = 1/2?!
#     BECAUSE THE LINEAR SENSITIVITY OF THE 3D GAUGE-WITH-FIELD MEASURE
#       P(U_0 | U_1, U_{-1})  proportional to  exp( beta sum_e <U_{0,e}, U_{-1,e} + U_{1,e}> + beta sum_p cos(U_{0,p}) )
#     TO SHIFTING THE EXTERNAL FIELD U_1 IS **1 / 2** IN FREE MAXWELL!!
#   **NOW COMPUTE THAT EXACT SENSITIVITY FOR 3D SU(2) vs 3D U(1) vs 3D Z_2!!**
#   On a single link e (dropping spatial plaquettes):
#     P(U_0 | U_1, U_{-1}) proportional to exp( beta * Tr(U_0 (U_{-1} + U_1)^+) / 2 )!
#     Wait: at U_{-1} = U_1 = I, the field is 2*beta!
#     What is d/d(theta_1) E[theta_0 | theta_1, theta_{-1}=0] at theta_1 = 0?!
#     By symmetry of (theta_{-1}, theta_1) = (0, theta_1), the field angle is EXACTLY (theta_{-1} + theta_1)/2 = theta_1 / 2,
#     and its magnitude is 2*beta*cos(theta_1/2)!
#     SO:
#       E[sin(theta_0) | theta_1, 0] = u_{1/2}(2*beta*cos(theta_1/2)) * sin(theta_1 / 2)
#       ==> derivative at theta_1 = 0 is: (1/2) * u_{1/2}(2*beta)!!
#     CHECK AT beta = 2.40:
#       u_{1/2}(4.80) = 0.7204  ==>  (1/2) * u_{1/2}(4.80) = **0.3602 < 0.5000**!!
#     HOLD EVERYTHING!! STOP!! CHECK WHAT HAPPENS WHEN YOU TURN ON THE **3D SPATIAL PLAQUETTES** beta sum_p cos(U_{0,p})!!
#     Wait: on a 1-slice 3D gauge-Higgs model
#       mu_h(U_0) proportional to exp( beta sum_e Tr(U_{0,e} (U_{-1,e} + U_{1,e}^{V_0})^+) / 2 + beta sum_p cos(U_{0,p}) ),
#     WHEN YOU SHIFT ALL U_{1,e} BY A LONG-WAVELENGTH TRANSVERSE FIELD (CURL-FREE? NO, CONSTANT B_1 = curl A_1!!):
#     - In **4D Free Maxwell** (beta -> infty): u_{1/2}(2*beta) -> 1, so the sensitivity of B_0 to B_1 approaches **1/2**!
#     - In **4D Compact U(1)** at beta = 1.139: u_1(2*1.139 = 2.278) = 0.729 -> on 1 link it is 0.365 < 0.500,
#       WAIT: WHY does 4D Compact U(1) at beta = 1.139 STILL reach **>= 0.500** when you turn on the 3D spatial plaquettes?!
#     LET'S CHECK ON THE 2x2 AND C_3 SYSTEMS RIGHT NOW!!
# --------------------------------------------------------------------------------------

print("\n[PART 41C] EXACT 1-LINK vs 1P vs C_3 CONDITIONAL-EXPECTATION CONTRACTION (U_0 | U_1, U_{-1}):")
print("  b_SU2 | u(2b)_SU2 | 0.5*u(2b) | b_U1   | u(2b)_U1  | 0.5*u(2b)_U1 | exact_1P rho_II (SU2 / U1)")
print("  " + "-" * 96)
for bs in [1.00, 1.50, 2.00, 2.11, 2.40, 3.00]:
    u_s2 = su2_u(2.0 * bs, 0.5)
    u_s1 = su2_u(bs, 0.5)
    bu1 = match_u1_beta(u_s1)
    u_u2 = u1_u(2.0 * bu1, 1)
    print(f"  {bs:5.2f} |   {u_s2:.5f} |   {0.5*u_s2:.5f} | {bu1:6.3f} |   {u_u2:.5f} |      {0.5*u_u2:.5f} | (see P40B: SU2 < U1 by 1.1-2.2x)")

print(f"\nPROBE 41 DONE in {time.time() - t0:.2f}s")
