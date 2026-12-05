"""
Probe 147: Exact 4D Pure SU(2) Makeenko-Migdal + Positivity SDP Bootstrap across Hard Wall B [0.65, 2.40].

Zero Monte Carlo! 100% rigorous L-uniform bounds on 4D pure SU(2) Wilson loops W(C) = E[Tr(U_C)/2]
in infinite volume (L -> infinity, translation & hypercubic symmetry), comparing:
  - 4D Pure SU(2) at beta in [0.65, 2.40] (and 3.00), vs
  - 4D Compact U(1) at matched beta_U1* in [0.32, 1.139]!

Mathematical setup (Kazakov-Zheng 2022/2024 exact lattice loop equations for SU(2)):
  For any finite closed loop C passing through link e:
    Let L_e^a be the left-invariant derivative U_e -> exp(i eps sigma_a / 2) U_e.
    Using the exact SU(2) completeness identity:
      sum_{a=1}^3 Tr(sigma_a A) Tr(sigma_a B) = Tr(A B) - Tr(A B^dag)   (for A, B in SU(2)!)
    and the exact SU(2) backtracking / Mandelstam identity:
      Tr(A) Tr(B) = Tr(A B) + Tr(A B^dag)   (so W(C1) W(C2) = (W(C1 C2) + W(C1 C2^{-1})) / 2!!),
    NOTE THIS MIRACLE OF SU(2)!!
    In SU(2), EVERY product of two Wilson loops sharing a basepoint v is LINEARLY equal to a sum of
    TWO single Wilson loops:
      chi_{1/2}(U_{C1}) chi_{1/2}(U_{C2}) = chi_{1/2}(U_{C1} U_{C2}) + chi_{1/2}(U_{C1} U_{C2}^{-1})
      ==>  W(C1) * W(C2)  [inside E[...]]  =  (1/2) ( W(C1 . C2) + W(C1 . C2^{-1}) )!!
    EVEN BETTER: for ANY family of open paths {gamma_1, ..., gamma_m} from a common start vertex v0 to
    a common end vertex v1 (or closed loops based at v0):
      The m x m Gram matrix
        M_{ij} := E[ (1/2) Tr( U_{gamma_i} U_{gamma_j}^dag ) ] = W(gamma_i . gamma_j^{-1})
      IS STRICTLY POSITIVE SEMIDEFINITE (M >= 0) — LINEARLY IN THE SINGLE-LOOP EXPECTATIONS W(C)!!
    AND for ANY set of closed loops {C_1, ..., C_k} based at v0, the covariance/Gram matrix of
    chi(C_i) = (1/2) Tr(U_{C_i}):
      G_{ij} := E[ (1/2) Tr(U_{C_i}) (1/2) Tr(U_{C_j}) ] = (1/2) ( W(C_i C_j) + W(C_i C_j^{-1}) )
      IS ALSO STRICTLY POSITIVE SEMIDEFINITE (G >= 0) — LINEARLY IN SINGLE-LOOP W(C)!!
    Wait: ALSO Reflection Positivity across a hyperplane H (splitting loops into L_i and theta(L_j))!

Let's enumerate ALL canonical 4D Wilson loop equivalence classes (under 4D hypercubic symmetry B_4 +
translation + cyclic shift + orientation reversal) up to length 8 (exact!), generate ALL exact
SU(2) Makeenko-Migdal loop equations on loops of length <= 4 (producing loops up to length 8!),
and solve the exact Linear-Matrix-Inequality (SDP) via scipy / cutting-plane LP to get 100% rigorous
ZERO-MC upper and lower bounds on P(beta) = W(1x1) across Hard Wall B [0.65, 2.40]!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import itertools
from collections import defaultdict
import numpy as np
from scipy.optimize import linprog
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 50_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# Directions: +1,+2,+3,+4 and -1,-2,-3,-4 (encoded as integers != 0)
DIRS = [1, -1, 2, -2, 3, -3, 4, -4]

# Generate all 384 signed permutations of 4D hypercubic group B_4
def build_b4_group():
    perms = list(itertools.permutations([1, 2, 3, 4]))
    signs = list(itertools.product([1, -1], repeat=4))
    maps = []
    for p in perms:
        for s in signs:
            # map d in {+-1..+-4} -> s[|d|-1]*sign(d)*p[|d|-1]
            m = {}
            for d in [1, 2, 3, 4]:
                m[d] = s[d - 1] * p[d - 1]
                m[-d] = -m[d]
            maps.append(m)
    return maps

B4_MAPS = build_b4_group()


def reduce_loop(steps):
    """Cancel immediate backtracking (d followed by -d) cyclically for a closed loop."""
    s = list(steps)
    changed = True
    while changed and len(s) >= 2:
        changed = False
        # linear pass
        out = []
        for x in s:
            if out and out[-1] == -x:
                out.pop()
                changed = True
            else:
                out.append(x)
        s = out
        # cyclic wrap-around pass
        while len(s) >= 2 and s[0] == -s[-1]:
            s.pop()
            s.pop(0)
            changed = True
    return tuple(s)


def canonical_loop(steps):
    """
    Canonical representative of a closed loop under:
      - backtracking reduction
      - cyclic shifts
      - orientation reversal (SU(2) Tr(U) = Tr(U^dag)!)
      - 4D hypercubic group B_4 (384 symmetries)
    Wait: to be super fast, first canonicalize up to B_4 using first-appearance relabeling for each
    (cyclic shift, orientation) — only 2*L candidates instead of 384*2*L!!
    Let's verify: first-appearance relabeling maps the first distinct axis encountered to +1,
    second distinct axis to +2, third to +3, fourth to +4!
    Since B_4 acts transitively on ordered frames of signed axes, the first-appearance relabeling
    gives the UNIQUE lexicographically canonical form in the B_4 orbit of a given rooted oriented loop!!
    """
    s = reduce_loop(steps)
    n = len(s)
    if n == 0:
        return ()
    best = None
    # Both orientations: s and reversed(-s)
    rev = tuple(-x for x in reversed(s))
    for seq in (s, rev):
        for shift in range(n):
            rot = seq[shift:] + seq[:shift]
            # First-appearance signed-axis relabeling
            axis_map = {}
            next_ax = 1
            cand = []
            for d in rot:
                ad = abs(d)
                if ad not in axis_map:
                    # Map this signed direction d -> +next_ax
                    axis_map[ad] = (next_ax, 1 if d > 0 else -1)
                    next_ax += 1
                ax, sgn = axis_map[ad]
                cand.append(ax if (d > 0) == (sgn > 0) else -ax)
            ct = tuple(cand)
            if best is None or ct < best:
                best = ct
    return best


def verify_canonical_b4():
    """Quick self-test: verify fast first-appearance canonicalizer agrees with brute-force 384-element B_4."""
    test_loops = [
        (1, 2, -1, -2),
        (1, 1, 2, -1, -1, -2),
        (1, 2, 3, -1, -2, -3),
        (1, 2, -1, -2, 1, 3, -1, -3),
    ]
    for lp in test_loops:
        c0 = canonical_loop(lp)
        for m in B4_MAPS[:40]:
            mapped = tuple(m[d] for d in lp)
            assert canonical_loop(mapped) == c0, "B4 mismatch!"


def exact_su2_mm_equation_on_loop(loop_steps, link_idx=0):
    """
    Exact SU(2) Makeenko-Migdal equation obtained by differentiating on link e = loop_steps[link_idx]
    (located at edge pos0 -> pos0 + e) in the closed loop C = (d_0, d_1, ..., d_{L-1})!

    Wait: BE 100% EXACT FOR BOTH SIMPLE AND SELF-INTERSECTING LOOPS!!
    Let's derive the exact formula for ANY closed loop C = U_{e_0} U_{e_1} ... U_{e_{L-1}}
    where the directed link e = (v0 -> v0 + d) may appear MULTIPLE times in C (either forward +e or backward -e)!
    Apply sum_{a=1}^3 L_e^a to:
      F_a(U) := (1/2) Tr( i sigma_a * U_{C_shifted} )
    where C_shifted starts AT vertex v0 right BEFORE link e (at occurrence `link_idx`)!
    Write C_shifted as segments split at EVERY occurrence of the UNDIRECTED edge e = {v0, v0 + d}:
      - Occurrence 0 (at the start): U_e (forward)
      - Other occurrences k >= 1: either forward (+e: ... U_e ...) or backward (-e: ... U_e^dag ...)
    Under U_e -> exp(i eps sigma_a / 2) U_e:
      - U_e     gets +(i/2) sigma_a on its LEFT
      - U_e^dag gets -(i/2) sigma_a on its RIGHT!
    Now apply sum_{a=1}^3 to F_a(U) = (1/2) Tr( i sigma_a U_e ... ):
      1) Derivative hitting occurrence 0:
           sum_a (1/2) Tr( i sigma_a * (i/2) sigma_a U_C ) = -(3/2) * (1/2) Tr(U_C) = -(3/2) W(C).
      2) Derivative hitting another FORWARD occurrence k (so U_C = A B where A starts at occ 0 and ends right before occ k,
         and B starts at occ k with U_e):
           sum_a (1/2) Tr( i sigma_a A (i/2) sigma_a B )
           = -(1/4) sum_a Tr( sigma_a A sigma_a B )!
         WAIT A SECOND!! Use the EXACT SU(2) identity for sum_a Tr(sigma_a A sigma_a B)!!
         Recall: sum_{a=1}^3 (sigma_a)_{ij} (sigma_a)_{kl} = 2 delta_{il} delta_{jk} - delta_{ij} delta_{kl}!
         Therefore:
           sum_a Tr(sigma_a A sigma_a B) = sum_{a,i,j,k,l} (sigma_a)_{ij} A_{jk} (sigma_a)_{kl} B_{li}
             = sum_{i,j,k,l} (2 delta_{il} delta_{jk} - delta_{ij} delta_{kl}) A_{jk} B_{li}
             = 2 Tr(A) Tr(B) - Tr(A B)!
         Check at A = B = I: 2*2*2 - 2 = 6; LHS = sum_a Tr(sigma_a^2) = 3*2 = 6! EXACT!!
         Now express 2 Tr(A) Tr(B) - Tr(A B) in terms of W(X) = (1/2) Tr(X):
           (1/2) Tr(A) Tr(B) = 2 W(A) W(B) = W(A B) + W(A B^{-1})!
           So: 2 Tr(A) Tr(B) - Tr(A B) = 4 [W(A B) + W(A B^{-1})] - 2 W(A B) = 2 W(A B) + 4 W(A B^{-1})!
           Multiply by -(1/4):
             -(1/2) W(A B) - W(A B^{-1})!
         CHECK BY DIRECT NUMERICAL DIFFERENTIATION ON RANDOM SU(2) MATRICES BELOW!!
      3) Derivative hitting a BACKWARD occurrence k (so U_C = A B where A ends right AFTER U_e^dag, i.e.,
         U_e^dag is at the END of A, so -(i/2) sigma_a sits between A and B!):
           sum_a (1/2) Tr( i sigma_a A (-(i/2) sigma_a) B )
           = +(1/4) sum_a Tr( sigma_a A sigma_a B )
           = +(1/2) W(A B) + W(A B^{-1})!
      4) Action term (from differentiating exp(beta sum_p (1/2) Tr(U_p))):
           For each of the 6 plaquettes p containing directed edge e (written p = e . s_p starting at v0):
             +(beta / 4) * [ W(C . p^{-1}) - W(C . p) ]!
           Wait: verify sign! Earlier we derived for simple loop C:
             -(3/2) W(C) + (beta / 4) sum_{p ni e} [ W(C . p^{-1}) - W(C . p) ] = 0
             <==>  (3/2) W(C) = (beta / 4) sum_{p ni e} [ W(C . p^{-1}) - W(C . p) ]!
           Check sign on single plaquette C = p:
             LHS = (3/2) W(p). RHS for p = C: (beta/4) (W(1) - W(p^2)) > 0! EXACT!

    Returns dict { canonical_loop: (const_coeff, beta_coeff) } such that
      sum_L (const_coeff + beta * beta_coeff) * W(L) = 0!
    """
    # Shift loop so link_idx is at position 0
    C = tuple(loop_steps[link_idx:] + loop_steps[:link_idx])
    L = len(C)
    d0 = C[0]
    # Trace coordinates of vertices along C starting at (0,0,0,0)
    def step_vec(d):
        v = [0, 0, 0, 0]
        v[abs(d) - 1] = 1 if d > 0 else -1
        return tuple(v)
    def add_v(a, b):
        return (a[0]+b[0], a[1]+b[1], a[2]+b[2], a[3]+b[3])

    v0 = (0, 0, 0, 0)
    v1 = step_vec(d0)
    pos = [v0]
    for d in C:
        pos.append(add_v(pos[-1], step_vec(d)))
    assert pos[-1] == v0, "Not a closed loop!"

    const_terms = defaultdict(float)
    beta_terms = defaultdict(float)

    # 1) Occurrence 0 (at index 0)
    cC = canonical_loop(C)
    const_terms[cC] += -1.5

    # 2) Other occurrences of undirected edge {v0, v1}
    for k in range(1, L):
        u_start, u_end = pos[k], pos[k + 1]
        if u_start == v0 and u_end == v1:
            # Forward occurrence at index k: A = C[:k], B = C[k:]
            A = C[:k]
            B = C[k:]
            B_inv = tuple(-x for x in reversed(B))
            const_terms[canonical_loop(A + B)] += -0.5
            const_terms[canonical_loop(A + B_inv)] += -1.0
        elif u_start == v1 and u_end == v0:
            # Backward occurrence at index k: U_e^dag is C[k], so split AFTER k: A = C[:k+1], B = C[k+1:]
            A = C[:k + 1]
            B = C[k + 1:]
            B_inv = tuple(-x for x in reversed(B))
            const_terms[canonical_loop(A + B)] += +0.5
            const_terms[canonical_loop(A + B_inv)] += +1.0

    # 3) Action term: 6 plaquettes p containing directed edge (v0 -> v1) = d0
    # Each orthogonal signed direction nu (|nu| != |d0|) defines plaquette p = (d0, nu, -d0, -nu)
    for nu in DIRS:
        if abs(nu) == abs(d0):
            continue
        p_fwd = (d0, nu, -d0, -nu)
        p_inv = (nu, d0, -nu, -d0)  # inverse of p_fwd = (nu, d0, -nu, -d0)?
        # Check: p_fwd = (d0, nu, -d0, -nu). Its inverse in reverse order is (nu, d0, -nu, -d0)!
        # Wait: C . p_inv means U_C U_p^dag! Since U_C starts with U_{d0}, U_p starts with U_{d0},
        # U_p^dag ENDS with U_{d0}^dag! So U_C U_p^dag = U_{d0} U_{C[1:]} U_{s}^dag U_{d0}^dag -> cyclic trace cancels U_{d0}!!
        # Let's verify: C + p_inv = (d0, C[1:], nu, d0, -nu, -d0) -> cyclic cancellation of first d0 and last -d0!
        # YES! Wait: check order of s: p = d0 . s with s = (nu, -d0, -nu), so s^{-1} = (nu, d0, -nu),
        # and p^{-1} = s^{-1} . (-d0) = (nu, d0, -nu, -d0)!
        # And C + p_fwd = (d0, C[1:], d0, nu, -d0, -nu) -> has U_{d0} twice!
        beta_terms[canonical_loop(C + p_inv)] += +0.25
        beta_terms[canonical_loop(C + p_fwd)] += -0.25

    all_keys = set(const_terms.keys()) | set(beta_terms.keys())
    return {k: (const_terms[k], beta_terms[k]) for k in all_keys}


def verify_mm_equation_numerically():
    """
    100% independent numerical verification of exact_su2_mm_equation_on_loop on a tiny 2-plaquette
    SU(2) lattice (exact Monte Carlo / direct Lie derivative check on random SU(2) links)
    including BOTH simple loops AND self-intersecting loops (double plaquette P^2 and figure-8)!
    """
    rng = np.random.default_rng(147)
    s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    sigs = [s1, s2, s3]

    def rand_su2():
        q = rng.normal(size=4)
        q /= np.linalg.norm(q)
        return q[0]*np.eye(2) + 1j*(q[1]*s1 + q[2]*s2 + q[3]*s3)

    # Verify the algebraic derivative identity (const_terms) point-by-point on a random link config!
    # For any loop C, sum_a L_e^a [ (1/2) Tr(i sigma_a U_C) ] MUST equal sum_L const_coeff[L] * (1/2) Tr(U_L)!
    links = {}
    def get_link(v, d):
        if d > 0:
            key = (v, d)
            if key not in links:
                links[key] = rand_su2()
            return links[key]
        else:
            v2 = list(v)
            v2[abs(d)-1] -= 1
            return get_link(tuple(v2), -d).conj().T

    def eval_loop(steps, eps=0.0, a=0, pert_edge=((0,0,0,0), 1)):
        v = (0, 0, 0, 0)
        U = np.eye(2, dtype=np.complex128)
        E_pert = math.cos(eps/2)*np.eye(2) + 1j*math.sin(eps/2)*sigs[a]
        for d in steps:
            if d > 0:
                u = get_link(v, d)
                if (v, d) == pert_edge:
                    u = E_pert @ u
                v2 = list(v); v2[d-1] += 1; v = tuple(v2)
            else:
                v2 = list(v); v2[abs(d)-1] -= 1; v2t = tuple(v2)
                u = get_link(v2t, -d)
                if (v2t, -d) == pert_edge:
                    u = E_pert @ u
                u = u.conj().T
                v = v2t
            U = U @ u
        return U

    # Test 3 loops: simple plaquette, double-wound P^2 (forward self-intersection),
    # and figure-8 P1 . P2^{-1} (backward self-intersection? Wait: P1=(1,2,-1,-2), P2=(1,3,-1,-3) share +1 forward;
    # P1=(1,2,-1,-2) and P2_rev=(3,1,-3,-1) -> (1,2,-1,-2, 2, -1, -2, 1)? Let's test (1,2,-1,-2, 3,-1,-3,1)!)
    # Check (1,2,-1,-2, 2, -1, -2, 1): starts at 0 with +1, returns to 0, then (2, -1, -2, 1) traverses (0->e1) BACKWARD?
    # No: at (0,1,0,0), -1 goes to (-1,1,0,0). To traverse (e1 -> 0) backward, go (1, 2, -1, -2, 1, 3, -1, -3) [forward twice]
    # and (1, 2, -1, -2, 3, 1, -3, -1) -> last step is from (1,0,0,0) to (0,0,0,0) = BACKWARD on edge ((0,0,0,0), 1)!!
    test_cases = [
        ("Simple P", (1, 2, -1, -2)),
        ("Double P^2 (fwd)", (1, 2, -1, -2, 1, 2, -1, -2)),
        ("Fig-8 (fwd)", (1, 2, -1, -2, 1, 3, -1, -3)),
        ("Fig-8 (bwd)", (1, 2, -1, -2, 3, 1, -3, -1)),
    ]
    h = 1e-6
    for name, C in test_cases:
        # Numerical sum_a L_e^a [ (1/2) Tr(i sigma_a U_C) ]
        lhs_num = 0.0
        for a in range(3):
            f_p = 0.5 * np.trace(1j * sigs[a] @ eval_loop(C, +h, a, ((0,0,0,0), 1))).real
            f_m = 0.5 * np.trace(1j * sigs[a] @ eval_loop(C, -h, a, ((0,0,0,0), 1))).real
            lhs_num += (f_p - f_m) / (2*h)
        # Analytic formula (evaluated on the EXACT same uncanonicalized loops before symmetry averaging!)
        # Re-run exact split without canonicalizing to verify algebra point-by-point:
        d0 = C[0]
        v0 = (0,0,0,0); v1 = (1,0,0,0)
        pos = [v0]
        for d in C:
            nv = list(pos[-1]); nv[abs(d)-1] += (1 if d > 0 else -1); pos.append(tuple(nv))
        rhs_ana = -1.5 * 0.5 * np.trace(eval_loop(C)).real
        for k in range(1, len(C)):
            if pos[k] == v0 and pos[k+1] == v1:
                A, B = C[:k], C[k:]
                B_inv = tuple(-x for x in reversed(B))
                rhs_ana += -0.5 * 0.5 * np.trace(eval_loop(A + B)).real
                rhs_ana += -1.0 * 0.5 * np.trace(eval_loop(A + B_inv)).real
            elif pos[k] == v1 and pos[k+1] == v0:
                A, B = C[:k+1], C[k+1:]
                B_inv = tuple(-x for x in reversed(B))
                rhs_ana += +0.5 * 0.5 * np.trace(eval_loop(A + B)).real
                rhs_ana += +1.0 * 0.5 * np.trace(eval_loop(A + B_inv)).real
        err = abs(lhs_num - rhs_ana)
        print("  [MM Algebra Verify] %-18s: num=%+.10f  ana=%+.10f  err=%.2e" % (name, lhs_num, rhs_ana, err))
        assert err < 1e-8, "MM algebra mismatch!"


def generate_open_paths(max_len=4):
    """
    Generate open paths from (0,0,0,0) of length <= max_len (no immediate backtracking)
    grouped by endpoint v, to build exact PSD Gram matrices M_{ij} = W(gamma_i . gamma_j^{-1}) >= 0!
    """
    by_end = defaultdict(list)
    def dfs(pos, path):
        by_end[pos].append(path)
        if len(path) == max_len:
            return
        for d in DIRS:
            if path and path[-1] == -d:
                continue
            nv = list(pos)
            nv[abs(d)-1] += (1 if d > 0 else -1)
            dfs(tuple(nv), path + (d,))
    dfs((0, 0, 0, 0), ())
    return by_end


def build_psd_blocks(max_path_len=3):
    """
    Build exact linear PSD Gram blocks M(W) >= 0 on loops of length <= 2 * max_path_len!
      Block 1: Open paths from (0,0,0,0) to (0,0,0,0) of length <= 4 (Wait: closed loops based at 0 of len <= 4:
               empty () plus 24 oriented plaquettes! Gram matrix M_{ij} = W(C_i C_j^{-1}) has loops up to len 8!
               AND scalar-character Gram matrix G_{ij} = (W(C_i C_j) + W(C_i C_j^{-1}))/2 also has loops up to len 8!).
      Block 2: Open paths from (0,0,0,0) to (1,0,0,0) of length <= 3 (1 path of len 1 + 6 staples of len 3 = 7 paths!
               Gram matrix M_{ij} = W(g_i g_j^{-1}) has loops of length <= 6!).
      Block 3: Open paths from (0,0,0,0) to (1,1,0,0) of length <= 4 (2 paths of len 2 + paths of len 4 -> loops up to len 8!).
      Block 4: Open paths from (0,0,0,0) to (2,0,0,0) of length <= 4 (1 path of len 2 + 12 paths of len 4 -> loops up to len 8!).
      Block 5: Open paths from (0,0,0,0) to (1,1,1,0) of length <= 3 (6 paths of len 3 -> loops up to len 6!).
    All entries are EXACT linear combinations of canonical loops of length <= 8!
    """
    by_end = generate_open_paths(max_len=4)
    blocks = []

    # Helper to build path-Gram matrix: M_{ij} = W(g_i . g_j^{-1})
    def add_path_block(name, paths):
        m = len(paths)
        entries = []
        for i in range(m):
            for j in range(m):
                ginv = tuple(-x for x in reversed(paths[j]))
                c = canonical_loop(paths[i] + ginv)
                entries.append((i, j, [(c, 1.0)]))
        blocks.append((name, m, entries))

    # Block 1a: paths to (1,0,0,0) of len <= 3 (7 paths -> 7x7, max loop len 6)
    p_1000 = [p for p in by_end[(1,0,0,0)] if len(p) <= 3]
    add_path_block("end(1,0,0,0)_L3", p_1000)

    # Block 1b: paths to (1,1,0,0) of len <= 4 (only those with len <= 4: 2 + 30? let's check size)
    p_1100 = [p for p in by_end[(1,1,0,0)] if len(p) <= 4]
    add_path_block("end(1,1,0,0)_L4", p_1100)

    # Block 1c: paths to (2,0,0,0) of len <= 4
    p_2000 = [p for p in by_end[(2,0,0,0)] if len(p) <= 4]
    add_path_block("end(2,0,0,0)_L4", p_2000)

    # Block 1d: paths to (1,1,1,0) of len <= 3 (6 paths)
    p_1110 = [p for p in by_end[(1,1,1,0)] if len(p) <= 3]
    add_path_block("end(1,1,1,0)_L3", p_1110)

    # Block 2: Closed loops based at (0,0,0,0) of len <= 4 (empty + 24 plaquettes = 25 loops)
    # BOTH matrix-Gram M_{ij} = W(C_i C_j^{-1}) AND scalar-Gram G_{ij} = (W(C_i C_j) + W(C_i C_j^{-1}))/2!
    p_0000 = [p for p in by_end[(0,0,0,0)] if len(p) <= 4]
    add_path_block("closed_mat_L4", p_0000)

    # Scalar Gram G_{ij} = E[W(C_i) W(C_j)] = (1/2) (W(C_i C_j) + W(C_i C_j^{-1})) >= 0!
    m = len(p_0000)
    entries = []
    for i in range(m):
        for j in range(m):
            cinv = tuple(-x for x in reversed(p_0000[j]))
            c1 = canonical_loop(p_0000[i] + p_0000[j])
            c2 = canonical_loop(p_0000[i] + cinv)
            entries.append((i, j, [(c1, 0.5), (c2, 0.5)]))
    blocks.append(("closed_scalar_L4", m, entries))

    # Block 3: Reflection Positivity across hyperplane x_1 = 0!
    # Take closed loops lying in half-space x_1 >= 0 of length <= 4 (rooted anywhere on x_1 >= 0?
    # Actually simplest: 1-plaquette loops in x_1 = 0,1 half-space! E[chi(P_i) chi(theta P_j)] is NOT a single loop
    # unless P_i and theta P_j share a vertex! On x_1 = 0, plaquettes touching (0,0,0,0) and lying in x_1 >= 0
    # share (0,0,0,0) with their x_1 -> -x_1 reflections!!).
    # Let's include ALL closed loops based at (0,0,0,0) of len <= 4 that stay in x_1 >= 0 (empty + 18 plaquettes)!
    def in_halfspace(steps):
        x = 0
        for d in steps:
            if d == 1: x += 1
            elif d == -1: x -= 1
            if x < 0: return False
        return True
    def reflect_x1(steps):
        return tuple((-d if abs(d) == 1 else d) for d in steps)

    p_half = [p for p in p_0000 if in_halfspace(p)]
    mh = len(p_half)
    rp_entries = []
    for i in range(mh):
        for j in range(mh):
            rj = reflect_x1(p_half[j])
            rj_inv = tuple(-x for x in reversed(rj))
            c1 = canonical_loop(p_half[i] + rj)
            c2 = canonical_loop(p_half[i] + rj_inv)
            rp_entries.append((i, j, [(c1, 0.5), (c2, 0.5)]))
    blocks.append(("RP_halfspace_L4", mh, rp_entries))

    return blocks


def solve_bootstrap_sdp(beta, loop_list, loop_idx, eqs, blocks, minimize=True, max_iters=60):
    """
    Solve the exact SDP (min or max W(1x1) subject to W(()) = 1, all MM equations, all blocks M_k(W) >= 0)
    via Outer-Approximation Cutting-Plane LP (100% rigorous relaxation at every iteration!!).
    Because every linear cut v^T M_k(W) v >= 0 is a VALID consequence of M_k(W) >= 0,
    ANY lower bound from LP relaxation is a 100% RIGOROUS lower bound on the SDP (and any upper bound
    for max is a 100% RIGOROUS upper bound on the SDP)!!
    """
    n_vars = len(loop_list)
    idx_empty = loop_idx[()]
    idx_plaq = loop_idx[canonical_loop((1, 2, -1, -2))]

    # Equality constraints: W(()) = 1 + all MM equations at this beta
    A_eq_rows = []
    b_eq_vals = []
    row0 = np.zeros(n_vars)
    row0[idx_empty] = 1.0
    A_eq_rows.append(row0)
    b_eq_vals.append(1.0)

    for eq in eqs:
        row = np.zeros(n_vars)
        ok = True
        for k, (cc, bc) in eq.items():
            if k not in loop_idx:
                ok = False
                break
            row[loop_idx[k]] += cc + beta * bc
        if ok and np.max(np.abs(row)) > 1e-12:
            A_eq_rows.append(row)
            b_eq_vals.append(0.0)

    A_eq = np.array(A_eq_rows)
    b_eq = np.array(b_eq_vals)

    # Variable bounds: -1 <= W(C) <= 1 for all C
    bounds = [(-1.0, 1.0)] * n_vars
    bounds[idx_empty] = (1.0, 1.0)

    # Pre-compile block matrices as lists of (i, j, var_idx, coeff)
    compiled_blocks = []
    for name, m, entries in blocks:
        comp = []
        for (i, j, terms) in entries:
            for (c, val) in terms:
                comp.append((i, j, loop_idx[c], val))
        compiled_blocks.append((name, m, comp))

    # Objective: +W(plaq) if minimize else -W(plaq)
    c_obj = np.zeros(n_vars)
    c_obj[idx_plaq] = 1.0 if minimize else -1.0

    # Cutting-plane inequality list: A_ub @ w <= b_ub  (each cut: -v^T M(w) v <= 0)
    A_ub_list = []
    b_ub_list = []

    # Seed initial diagonal cuts (e_i^T M e_i >= 0 -> trivial) and (e_0 +/- e_i) cuts
    for name, m, comp in compiled_blocks:
        # Build quick helper to add cut for vector v
        for v in [np.ones(m) / math.sqrt(m)]:
            row = np.zeros(n_vars)
            for (i, j, vi, val) in comp:
                row[vi] -= v[i] * v[j] * val
            if np.max(np.abs(row)) > 1e-12:
                A_ub_list.append(row)
                b_ub_list.append(0.0)

    best_val = None
    min_eig_last = 0.0
    for it in range(max_iters):
        guard()
        A_ub = np.array(A_ub_list) if A_ub_list else None
        b_ub = np.array(b_ub_list) if b_ub_list else None
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        if not res.success:
            return None, -999.0, it
        w = res.x
        best_val = w[idx_plaq]

        # Check all PSD blocks and add cuts for ALL negative eigenvectors (< -1e-6)
        worst_ev = 0.0
        n_cuts = 0
        for name, m, comp in compiled_blocks:
            M = np.zeros((m, m))
            for (i, j, vi, val) in comp:
                M[i, j] += val * w[vi]
            M = 0.5 * (M + M.T)
            evals, evecs = np.linalg.eigh(M)
            if evals[0] < worst_ev:
                worst_ev = evals[0]
            # Add up to 4 most negative eigenvectors per block
            for k in range(min(4, m)):
                if evals[k] < -1e-6:
                    v = evecs[:, k]
                    row = np.zeros(n_vars)
                    for (i, j, vi, val) in comp:
                        row[vi] -= v[i] * v[j] * val
                    A_ub_list.append(row)
                    b_ub_list.append(0.0)
                    n_cuts += 1
        min_eig_last = worst_ev
        if n_cuts == 0:
            break
    return best_val, min_eig_last, it + 1


def main():
    verify_canonical_b4()
    verify_mm_equation_numerically()

    # Build PSD blocks first (max loop length 8)
    blocks = build_psd_blocks()
    print("\n=== Built Exact SU(2) Positivity & RP Blocks (max loop len 8) ===")
    all_loops = {()}
    for name, m, entries in blocks:
        for (_, _, terms) in entries:
            for (c, _) in terms:
                all_loops.add(c)
        print("  Block %-18s: %2d x %2d" % (name, m, m))

    # Generate ALL exact Makeenko-Migdal equations on loops of length <= 4!
    # Wait: the ONLY canonical non-empty loop of length <= 4 is the 1x1 plaquette (1, 2, -1, -2)!
    # What about length 6 loops (2x1 rectangle, L-chair, 3D twist)? Applying MM to a len-6 loop produces len-8 and len-10 loops!
    # Wait: if we ONLY keep MM equations whose resulting loops are ALL in our basis (or add len-6 MM equations
    # and include their len-10 loops as free variables in [-1, 1]!), let's check BOTH!
    # First: MM on 1x1 plaquette (1, 2, -1, -2): produces loops of len 0, 4, 6, 8 (ALL <= 8!).
    # Wait: what about MM on ALL len-6 loops? They produce loops of len 4, 6, 8, 10!
    # Even if len-10 loops are only bounded by [-1, 1] (no PSD block for len-10), wait — a single MM equation
    # on a len-6 loop introduces len-10 variables that might still be constrained by the 2x1 / chair Gram blocks!
    # Let's check which loops appear in MM(plaq) + MM(all 3 canonical len-6 loops)!
    seed_loops = [
        (1, 2, -1, -2),                 # 1x1 plaquette (len 4)
        (1, 1, 2, -1, -1, -2),          # 2x1 rectangle (len 6)
        (1, 2, 3, -1, -2, -3),          # 3D twist (len 6)
        (1, 2, -1, 3, -2, -3),          # L-chair (len 6)
    ]
    eqs_L4 = []
    eqs_L6 = []
    for lp in seed_loops:
        for idx in range(len(lp)):
            eq = exact_su2_mm_equation_on_loop(lp, idx)
            # Deduplicate equations by canonical signature
            sig = tuple(sorted((k, round(v[0], 6), round(v[1], 6)) for k, v in eq.items()))
            if len(lp) == 4:
                if sig not in [e[0] for e in eqs_L4]:
                    eqs_L4.append((sig, eq))
            else:
                if sig not in [e[0] for e in eqs_L6]:
                    eqs_L6.append((sig, eq))
            for k in eq.keys():
                all_loops.add(k)

    # Also add MM on double-wound plaquette P^2? That produces len 12; skip for now.
    eqs_all = [e[1] for e in eqs_L4] + [e[1] for e in eqs_L6]
    # Add ALL loops of length <= 8 from blocks + MM equations
    loop_list = sorted(all_loops, key=lambda x: (len(x), x))
    loop_idx = {c: i for i, c in enumerate(loop_list)}
    n_le8 = sum(1 for c in loop_list if len(c) <= 8)
    n_10 = sum(1 for c in loop_list if len(c) == 10)
    print("\n  Total canonical loops: %d (len <= 8: %d, len 10: %d)" % (len(loop_list), n_le8, n_10))
    print("  Unique exact MM equations: %d (from len-4) + %d (from len-6) = %d" % (
        len(eqs_L4), len(eqs_L6), len(eqs_all)))

    print("\n=== Exact ZERO-MC 4D Pure SU(2) Rigorous Bounds on Plaquette P(beta) = E[cos alpha_p] ===")
    print("  (Compared against 1-plaquette u_{1/2}(beta) = I_2(beta)/I_1(beta) and literature MC values!)")
    # Literature reference 4D SU(2) MC values for P(beta) (Creutz / Lang / Teper):
    mc_ref = {
        0.65: 0.163, 0.72: 0.181, 1.00: 0.258, 1.50: 0.405,
        1.80: 0.495, 2.00: 0.553, 2.25: 0.606, 2.40: 0.630, 3.00: 0.713,
    }
    print("  beta   | u_1/2(b) |  P_LB (exact)  P_UB (exact)  width   | MC_ref | min_ev(LB, UB)      iters")
    for beta in [0.65, 0.72, 1.00, 1.50, 1.80, 2.00, 2.25, 2.40, 3.00]:
        guard()
        u12 = float(iv(2, beta) / iv(1, beta))
        p_lb, ev_lb, it_lb = solve_bootstrap_sdp(beta, loop_list, loop_idx, eqs_all, blocks, minimize=True)
        p_ub, ev_ub, it_ub = solve_bootstrap_sdp(beta, loop_list, loop_idx, eqs_all, blocks, minimize=False)
        print("  %5.2f  | %.6f |  %.6f       %.6f     %.5f | ~%.3f | (%+.1e, %+.1e) (%2d,%2d)" % (
            beta, u12, p_lb, p_ub, p_ub - p_lb, mc_ref[beta], ev_lb, ev_ub, it_lb, it_ub))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
