import math
import time
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 30_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

print("=== R553 M4-7i: EXACT DISJOINT DUAL-CYCLE OBSTRUCTION & MULTIPLICATIVE BERNOULLI BLOCK FACTORIZATION ===")
violations = 0
rng = np.random.default_rng(55301)

# ---------------------------------------------------------------------------
# PART 1: Exact verification on 2-cube (11 plaquettes, 2,048 omega) of:
#   (1a) Dual 2-cycle obstruction: if C* subset eta with prod_{p in C*} dualSpin(tau, p) = +1
#        and |C* cap S_A| odd, then N_tw(eta) = 0 IDENTICALLY!
#   (1b) Disjoint dual-block multiplicative bound:
#        For k pairwise disjoint dual cycles C*_1..C*_k (or disjoint subsets B_1..B_k),
#        P_Bern(N_tw(eta) > 0) <= prod_{i=1}^k (1 - prod_{p in C*_i} b_p)!
# ---------------------------------------------------------------------------
print("\n[PART 1] Exact dual-cycle obstruction & disjoint multiplicative Bernoulli bound on 2-cube:")

# Dual of 2-cube: 3 dual vertices (v0, v1, v2), 11 bonds:
#   bonds 0..4: (v0, v1)  [5 parallel bonds!]
#   bond 5:     (v1, v2)
#   bonds 6..10:(v0, v2)  [5 parallel bonds!]
# Notice ANY pair {p1, p2} in {0..4} is a dual cycle C* (since (tau0*tau1)*(tau0*tau1) = +1)!
# Take S_A = {0, 6} (spanning surface touching 1 bond of {0..4} and 1 bond of {6..10}):
# Then C*_1 = {0, 1} (in {0..4}, |C*_1 cap S_A| = |{0}| = 1 odd!) and
#      C*_2 = {6, 7} (in {6..10}, |C*_2 cap S_A| = |{6}| = 1 odd!)
# are PAIRWISE DISJOINT dual cycles, EACH intersecting S_A an odd number of times!
# Even better: take a 3-cycle {0, 5, 6} -> |{0, 5, 6} cap {0, 6}| = 2 (EVEN -> NOT an obstruction!).
# Take S_A = {0, 2, 6, 8} (4 bonds): then C*_1={0,1}, C*_2={2,3}, C*_3={6,7}, C*_4={8,9} are
# FOUR pairwise disjoint dual cycles, EACH with |C*_i cap S_A| = 1 (odd)!

bits3 = ((np.arange(8)[:, None] >> np.arange(3)[None, :]) & 1)
tau3 = 1.0 - 2.0 * bits3
dual_bonds = np.zeros((8, 11), dtype=np.int64)
for p in range(5):
    dual_bonds[:, p] = (tau3[:, 0] * tau3[:, 1]).astype(np.int64)
dual_bonds[:, 5] = (tau3[:, 1] * tau3[:, 2]).astype(np.int64)
for p in range(6, 11):
    dual_bonds[:, p] = (tau3[:, 0] * tau3[:, 2]).astype(np.int64)

omega_bits = ((np.arange(2048)[:, None] >> np.arange(11)[None, :]) & 1)

S_A = [0, 2, 6, 8]
disjoint_cycles = [[0, 1], [2, 3], [6, 7], [8, 9]]

# Verify every C* is a genuine dual cycle (prod dualSpin == +1 for all 8 tau) and has odd |C* cap S_A|:
for C in disjoint_cycles:
    prods = np.prod(dual_bonds[:, C], axis=1)
    assert np.all(prods == 1), "Not a dual cycle!"
    assert len(set(C).intersection(S_A)) % 2 == 1, "Not odd intersection!"

target = np.ones((1, 11), dtype=np.int64)
target[0, S_A] = -1
mismatch_tw = (dual_bonds != target).astype(np.int64)
ind_tw = (np.sum((omega_bits @ mismatch_tw.T) == 0, axis=1) > 0).astype(np.float64)

# Verify pointwise obstruction: whenever ANY C_i subset eta, ind_tw[eta] == 0!
obst_viol = 0
for C in disjoint_cycles:
    has_C = np.all(omega_bits[:, C] == 1, axis=1)
    if np.any(ind_tw[has_C] > 0):
        obst_viol += 1

# Verify exact multiplicative Bernoulli bound across 500 random b in (0, 1)^11:
max_mult_viol = 0.0
ratios = []
for trial in range(500):
    guard()
    b = rng.uniform(0.1, 0.9, size=11)
    bern_w = np.exp(omega_bits @ np.log(b) + (1 - omega_bits) @ np.log(1.0 - b))
    p_exact = float(np.sum(bern_w * ind_tw))
    p_bound = 1.0
    for C in disjoint_cycles:
        p_bound *= (1.0 - float(np.prod(b[C])))
    if p_exact - p_bound > max_mult_viol:
        max_mult_viol = p_exact - p_bound
    if p_bound > 1e-12:
        ratios.append(p_exact / p_bound)

print("  4 pairwise disjoint dual cycles on 2-cube (S_A={0,2,6,8}):")
print("    Pointwise obstruction viol = %d | 500 trials P_Bern(N_tw>0) <= prod (1 - prod b_p) viol = %+.3e (mean ratio = %.4f)" %
      (obst_viol, max_mult_viol, float(np.mean(ratios))))
if obst_viol > 0 or max_mult_viol > 1e-13:
    violations += 1

# ---------------------------------------------------------------------------
# PART 2: 4D Lattice Primal-Link Coboundary 6-Plaquette Perimeter Obstruction
#         & Explicit Quantitative Evaluation on Vol I HK across [0.6678, 1.50]!
#         For any boundary link e in A = d2 S_A on Z^4:
#         delta(e) consists of 6 plaquettes (1 in S_A, 5 outside S_A), forming an
#         EXACT dual 3-cube boundary (prod_{p in delta(e)} dualSpin(tau, p) = +1)!
#         Taking k disjoint boundary links around a perimeter P = |A| (k = |A|/2 on a
#         planar R x T rectangle!), each contributes (1 - b_min^6) -> strict exponential
#         perimeter decay for ALL beta > 0!
# ---------------------------------------------------------------------------
print("\n[PART 2] 4D Vol I HK exact worst-case & K^+-mean 6-plaquette dual-cube blocking probability:")
th = np.linspace(1e-6, math.pi / 2 - 1e-6, 4000)
dth = th[1] - th[0]
sin_th = np.sin(th)
print("  beta   | b_min = (1-r_max)/(1+r_max) | 1 - b_min^6 (worst-case 6-plaq) | E_{K+}[b] | 1 - E[b]^6")
for beta in [0.6678, 0.7218, 0.8000, 0.8595, 0.9500, 1.0085, 1.5000]:
    guard()
    kp = np.ones_like(th)
    km = np.zeros_like(th)
    for d in range(2, 22):
        ud = math.exp(-(d * d - 1.0) / (2.0 * beta))
        if ud < 1e-16:
            break
        chi = np.sin(d * th) / sin_th
        if d % 2 == 1:
            kp += d * ud * chi
        else:
            km += d * ud * chi
    r = np.clip(np.abs(km / kp), 0.0, 1.0 - 1e-15)
    w = (4.0 / math.pi) * (sin_th ** 2) * kp * dth
    w /= np.sum(w)
    rmax = float(np.max(r))
    bmin = (1.0 - rmax) / (1.0 + rmax)
    eb = float(np.sum(w * (1.0 - r) / (1.0 + r)))
    print("  %.4f | %.6f                    | %.6f                        | %.6f  | %.6f" %
          (beta, bmin, 1.0 - bmin ** 6, eb, 1.0 - eb ** 6))

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.2fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
