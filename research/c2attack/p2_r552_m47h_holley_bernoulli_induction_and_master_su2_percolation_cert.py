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

print("=== R552 M4-7h: INDUCTIVE HOLLEY-BERNOULLI DOMINATION + END-TO-END SU(2) -> SO(3) x BERNOULLI PERCOLATION ===")
violations = 0
rng = np.random.default_rng(55201)

# ---------------------------------------------------------------------------
# PART 1: Verify exact marginal-preservation & inductive Holley-Bernoulli
#         domination on 500 ARBITRARY (non-FKG!) measures on {0, 1}^6 satisfying
#         (1 - b_p) mu(w u {p}) >= b_p mu(w)!
# ---------------------------------------------------------------------------
print("\n[PART 1] 500 random arbitrary (non-FKG!) measures on {0,1}^6 satisfying (1-b_p) mu(insert p w) >= b_p mu(w):")
n_bits = 6
N_st = 1 << n_bits
bits = ((np.arange(N_st)[:, None] >> np.arange(n_bits)[None, :]) & 1)  # (64, 6)

max_marg_viol = 0.0
max_dom_viol = 0.0
for trial in range(500):
    guard()
    # Build an arbitrary positive measure mu on {0,1}^6 by starting from random positive weights
    # and enforcing mu(w u {p}) >= (b_p / (1 - b_p)) * mu(w) bottom-up by Hamming weight!
    b = rng.uniform(0.15, 0.85, size=n_bits)
    r = b / (1.0 - b)
    mu = rng.uniform(0.1, 2.0, size=N_st)
    # Enforce bottom-up by popcount so EVERY edge satisfies (1-b_p) mu(on) >= b_p mu(off):
    popcnt = np.sum(bits, axis=1)
    for k in range(1, n_bits + 1):
        for w in np.where(popcnt == k)[0]:
            req = mu[w]
            for p in range(n_bits):
                if (w >> p) & 1:
                    w_off = w ^ (1 << p)
                    req = max(req, r[p] * mu[w_off] * rng.uniform(1.0, 1.5))
            mu[w] = req
    # Check marginal preservation after summing out bit p0 = 0:
    mu_marg = np.zeros(N_st // 2)
    for w_sub in range(N_st // 2):
        mu_marg[w_sub] = mu[w_sub << 1] + mu[(w_sub << 1) | 1]
    for p in range(1, n_bits):
        bit_p = p - 1
        for w_sub in range(N_st // 2):
            if not ((w_sub >> bit_p) & 1):
                w_on = w_sub | (1 << bit_p)
                viol = b[p] * mu_marg[w_sub] - (1.0 - b[p]) * mu_marg[w_on]
                if viol > max_marg_viol:
                    max_marg_viol = viol
    # Build an arbitrary decreasing function f on {0,1}^6 (top-down from popcount 6 to 0):
    f = rng.uniform(-1.0, 1.0, size=N_st)
    for k in range(n_bits - 1, -1, -1):
        for w in np.where(popcnt == k)[0]:
            req = f[w]
            for p in range(n_bits):
                if not ((w >> p) & 1):
                    req = max(req, f[w | (1 << p)] + rng.uniform(0.0, 0.3))
            f[w] = req
    # Compute E_mu[f] and E_{Bern(b)}[f]:
    e_mu = float(np.sum(mu * f) / np.sum(mu))
    bern_w = np.prod(np.where(bits == 1, b[None, :], 1.0 - b[None, :]), axis=1)
    e_bern = float(np.sum(bern_w * f))
    if e_mu - e_bern > max_dom_viol:
        max_dom_viol = e_mu - e_bern

print("  Marginal preservation viol = %+.3e | Holley-Bernoulli E_mu[f] <= E_Bern[f] viol = %+.3e" %
      (max_marg_viol, max_dom_viol))
if max_marg_viol > 1e-13 or max_dom_viol > 1e-13:
    violations += 1

# ---------------------------------------------------------------------------
# PART 2: End-to-End Chained Audit (M4-7c + M4-7f + M4-7g + M4-7h):
#         Frustrated Z2 2-cube (11 plaquettes, arbitrary signed J_omega) ->
#         |sum w W_so3 <sigma_{d2 S_A}>_{J_w}| <= sum w P_Bern({(1-tanh|J_w|)/(1+tanh|J_w|)})(N_tw > 0)!
# ---------------------------------------------------------------------------
print("\n[PART 2] End-to-End Chained Audit (M4-7c + M4-7f + M4-7g + M4-7h) on 300 frustrated 2-cube ensembles:")
bits9 = ((np.arange(512)[:, None] >> np.arange(9)[None, :]) & 1)
s9 = 1.0 - 2.0 * bits9
sp2 = np.zeros((512, 11), dtype=np.float64)
sp2[:, 0:4] = s9[:, 0:4]
sp2[:, 5] = s9[:, 4]
sp2[:, 4] = np.prod(s9[:, 0:5], axis=1)
sp2[:, 6:10] = s9[:, 5:9]
sp2[:, 10] = s9[:, 4] * np.prod(s9[:, 5:9], axis=1)

bits3 = ((np.arange(8)[:, None] >> np.arange(3)[None, :]) & 1)
tau3 = 1.0 - 2.0 * bits3
dual_bonds = np.zeros((8, 11), dtype=np.int64)
for p in range(5):
    dual_bonds[:, p] = (tau3[:, 0] * tau3[:, 1]).astype(np.int64)
dual_bonds[:, 5] = (tau3[:, 1] * tau3[:, 2]).astype(np.int64)
for p in range(6, 11):
    dual_bonds[:, p] = (tau3[:, 0] * tau3[:, 2]).astype(np.int64)

omega_bits = ((np.arange(2048)[:, None] >> np.arange(11)[None, :]) & 1)
S_A = [0, 6]
target = np.ones((1, 11), dtype=np.int64)
target[0, S_A] = -1
mismatch_tw = (dual_bonds != target).astype(np.int64)
ind_tw = (np.sum((omega_bits @ mismatch_tw.T) == 0, axis=1) > 0).astype(np.float64)
obs_A = sp2[:, 0] * sp2[:, 6]

max_chain_viol = 0.0
ratios = []
for trial in range(300):
    guard()
    # Ensemble of 4 SO(3) configs with random weights w, |W_so3| <= 1, and random signed couplings J_omega!
    w_ens = rng.uniform(0.1, 1.0, size=4)
    w_ens /= np.sum(w_ens)
    W_so3 = rng.uniform(-1.0, 1.0, size=4)
    lhs_sum = 0.0
    rhs_sum = 0.0
    for k in range(4):
        J_sgn = rng.uniform(-1.0, 1.0, size=11)
        J_sgn = np.where(np.abs(J_sgn) < 0.05, 0.05 * np.sign(J_sgn + 1e-9), J_sgn)
        wp = np.exp(sp2 @ J_sgn)
        ev_primal = float(np.sum(obs_A * wp) / np.sum(wp))
        lhs_sum += w_ens[k] * W_so3[k] * ev_primal
        t_abs = np.tanh(np.abs(J_sgn))
        b = (1.0 - t_abs) / (1.0 + t_abs)
        bern_w = np.exp(omega_bits @ np.log(b) + (1 - omega_bits) @ np.log(1.0 - b))
        p_bern = float(np.sum(bern_w * ind_tw))
        rhs_sum += w_ens[k] * p_bern
    viol = abs(lhs_sum) - rhs_sum
    if viol > max_chain_viol:
        max_chain_viol = viol
    if rhs_sum > 1e-6:
        ratios.append(abs(lhs_sum) / rhs_sum)

print("  300 random frustrated 4-config SO(3)xZ2 ensembles:")
print("    |E[W_so3 * <W_A>_J]| <= E[P_Bern(N_tw > 0)]: max_viol = %+.3e, mean(LHS/RHS) = %.4f" %
      (max_chain_viol, float(np.mean(ratios))))
if max_chain_viol > 1e-13:
    violations += 1

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.2fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
