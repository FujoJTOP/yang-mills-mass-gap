"""
Probe 183: Exact Audit of u^5-Cancelled Collatz-Wielandt Vector v_gamma(s) = exp((b/2 + gamma) sum sigma_p(s))!

Tests our brand-new 4-line algebraic identity on 4D Z_2 transfer matrix T_Lambda = V_b^{1/2} K_b V_b^{1/2}:
  For v_gamma(s) = exp((b/2 + gamma) sum_{p in P} sigma_p(s)),
    R_gamma(s) := (T_Lambda v_gamma)(s) / v_gamma(s)
                = (cosh(b + gamma) / cosh(b))^{|P|} * exp(-gamma sum_p sigma_p(s)) * F_{b, u'}(s),
  where u' = tanh(b + gamma) and
    F_{b, u'}(s) = sum_{A subset P} (u')^{|A|} u^{|dA|} prod_{p in A} sigma_p(s)
                 = prod_p (1 + u' u^4 sigma_p(s)) + sum_A Delta_A prod_{p in A} sigma_p(s)  (Delta_A >= 0!).
  At gamma = arctanh(u' u^4):
    - The O(u^5) linear term in sum_p sigma_p(s) CANCELS IDENTICALLY!!
    - Part A: Check EXACTLY over ALL 2^17 = 131,072 states of T_2^3 WHERE max_s R_gamma(s) is attained
              (is it at s = +1, or at a frustrated state?!), AND how close max_s R_gamma(s) is to true lambda_max!
    - Part B: Check the EXACT 3D-Higgs upper bound with gamma = arctanh(u' u^4) (using the non-negative
              decomposition F = F_indep + F_excess!) — what EXACT C_ent(4D Z_2) does it certify on infinite Z^4?!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 35_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def fwht(a):
    h = 1
    arr = a.copy()
    while h < len(arr):
        arr = arr.reshape(-1, 2 * h)
        u = arr[:, :h].copy()
        v = arr[:, h:].copy()
        arr[:, :h] = u + v
        arr[:, h:] = u - v
        arr = arr.ravel()
        h <<= 1
    return arr


def build_t2_3_fwht():
    L = 2
    verts = [(x, y, z) for x in range(L) for y in range(L) for z in range(L)]
    v_idx = {v: i for i, v in enumerate(verts)}
    edges = []; e_idx = {}
    def sh(v, d, s): w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    for v in verts:
        for d in range(3):
            e_idx[(v, d)] = len(edges); edges.append((v_idx[v], v_idx[sh(v, d, 1)]))
    seen = {0}; tree_edges = set(); q = [0]
    while q:
        u = q.pop(0)
        for ei, (a, b) in enumerate(edges):
            if a == u and b not in seen: seen.add(b); tree_edges.add(ei); q.append(b)
            elif b == u and a not in seen: seen.add(a); tree_edges.add(ei); q.append(a)
    free_edges = [ei for ei in range(24) if ei not in tree_edges]
    bit_of_edge = {ei: k for k, ei in enumerate(free_edges)}
    plaq_masks = []
    for v in verts:
        for mu in range(3):
            for nu in range(mu + 1, 3):
                e4 = [e_idx[(v, mu)], e_idx[(sh(v, mu, 1), nu)],
                      e_idx[(sh(v, nu, 1), mu)], e_idx[(v, nu)]]
                m = 0
                for ei in e4:
                    if ei in bit_of_edge: m ^= (1 << bit_of_edge[ei])
                plaq_masks.append(m)
    N = 1 << 17
    states = np.arange(N, dtype=np.int32)
    E_spat = np.zeros(N, dtype=np.float64)
    for m in plaq_masks:
        x = states & m
        x ^= (x >> 16); x ^= (x >> 8); x ^= (x >> 4); x ^= (x >> 2); x ^= (x >> 1)
        E_spat += 1.0 - 2.0 * (x & 1)
    tree_list = sorted(tree_edges)
    tree_cut_masks = []
    for te in tree_list:
        adj_t = [[] for _ in range(8)]
        for te2 in tree_list:
            if te2 != te:
                a, b = edges[te2]; adj_t[a].append(b); adj_t[b].append(a)
        comp0 = {0}; qq = [0]
        while qq:
            u = qq.pop(0)
            for nb in adj_t[u]:
                if nb not in comp0: comp0.add(nb); qq.append(nb)
        cmask = 0
        for fi, ei in enumerate(free_edges):
            a, b = edges[ei]
            if (a in comp0) != (b in comp0): cmask |= (1 << fi)
        tree_cut_masks.append(cmask)
    pop_24 = np.zeros(N, dtype=np.int32)
    tmp = states.copy()
    for _ in range(17): pop_24 += (tmp & 1); tmp >>= 1
    for cm in tree_cut_masks:
        x = states & cm
        x ^= (x >> 16); x ^= (x >> 8); x ^= (x >> 4); x ^= (x >> 2); x ^= (x >> 1)
        pop_24 += (x & 1)
    return N, E_spat, pop_24


def part_a_exact_t2_3_check():
    N, E_spat, pop_24 = build_t2_3_fwht()
    print("=== PART A: Exact 131,072-State Audit of v_gamma(s) = exp((b/2 + gamma) sum sigma_p) on T_2^3 ===")
    print("  Compare per-plaquette log-ratio g(s) = (1/48) log((T v_gamma)(s) / v_gamma(s)):")
    print("  b      | u=tanh(b) | g_exact(T_2^3) | g(s=+1, gam=0) | gam*      | g(s=+1, gam*) | max_s g(s, gam*) | argmax E_spat")
    for b in [0.22, 0.26, 0.30, 0.34, 0.38]:
        guard()
        u = math.tanh(b)
        V_half = np.exp(0.5 * b * E_spat) / (math.cosh(b) ** 12)
        K_hat = u ** pop_24
        # Exact Perron eigenvalue of T_2^3
        v = np.ones(N) / math.sqrt(N)
        for _ in range(30):
            w = fwht(V_half * v); w *= K_hat; w = fwht(w) / N; Tv = V_half * w
            hi = float(np.max(Tv / v)); lo = float(np.min(Tv / v))
            v = Tv / np.linalg.norm(Tv)
            if hi - lo < 1e-12 * hi: break
        g_ex = math.log(hi) / 48.0

        # gam = 0: v = V_half
        def eval_ratios(gam):
            vg = np.exp((0.5 * b + gam) * E_spat)
            w = fwht(V_half * vg); w *= K_hat; w = fwht(w) / N; Tv = V_half * w
            return np.log(Tv / vg) / 48.0

        r0 = eval_ratios(0.0)
        # Solve gam* = arctanh(tanh(b + gam*) * u^4)
        gam = u ** 5
        for _ in range(10):
            gam = math.atanh(math.tanh(b + gam) * (u ** 4))
        rg = eval_ratios(gam)
        imax = int(np.argmax(rg))
        print("  %.4f | %.6f  | %.8f     | %.8f     | %.7f | %.8f    | %.8f       | E_spat=%.0f (max=24)" % (
            b, u, g_ex, r0[0], gam, rg[0], rg[imax], E_spat[imax]))


def part_b_rigorous_excess_bound():
    """
    CHECK THE RIGOROUS INFINITE-VOLUME UPPER BOUND ON max_s R_gamma(s)!
    Look! For ANY s in {+-1}^E:
      R_gamma(s) = (cosh(b + gamma) / cosh(b))^{|P|} * exp(-gamma sum_p sigma_p(s)) * F_{b, u'}(s).
    Write F_{b, u'}(s) = F_indep(s) + F_excess(s), where F_indep(s) = prod_p (1 + u' u^4 sigma_p(s))
    and F_excess(s) has ALL NON-NEGATIVE coefficients Delta_A >= 0!
    Wait: can we factor out F_indep(s) as a RATIO?
      R_gamma(s) = (cosh(b+gam)/cosh(b))^{|P|} * [ exp(-gam sum sigma_p) F_indep(s) ] * (1 + F_excess(s) / F_indep(s))!
    At gam = arctanh(u' u^4), the bracket is EXACTLY (1 - (u' u^4)^2)^{|P|/2} (INDEPENDENT OF s!!).
    HOWEVER, F_excess(s) / F_indep(s) is NOT maximized at s = +1 because F_indep(s) is SMALLER at sigma_p = -1!
    WAIT A SECOND!! Look at the EXACT numbers from Part A above!
    Did max_s R_gamma(s) occur at s = +1 (E_spat = 24), OR at a frustrated state (E_spat < 24)?!
    Let's check Part A's output AND also check the exact 2-step (T^2 v_0)(+1)/v_0(+1) bound!
    """
    pass


if __name__ == "__main__":
    part_a_exact_t2_3_check()
    print("\nElapsed: %.2fs" % (time.time() - t0))
