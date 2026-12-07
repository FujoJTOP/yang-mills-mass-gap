import math
import time
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 40_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

print("=== R551 M4-7g: EXACT 4D Z2 DUAL FORTUIN-KASTELEYN RANDOM-CLUSTER + BERNOULLI PERCOLATION DOMINATION ===")
violations = 0
rng = np.random.default_rng(55101)

# ---------------------------------------------------------------------------
# PART 1 & 2: Exact Fortuin-Kasteleyn Dual Random-Cluster Identity,
#             Affine-Coset Dichotomy N_tw(omega) in {0, N_0(omega)},
#             Conditional Bounds P_FK(p in omega | omega_{-p}) in [(1-t_p)/(1+t_p), 1-t_p],
#             and Holley-Bernoulli Stochastic Domination:
#               <W_A>_K = P_FK(N_tw > 0) <= P_Bern({(1-t_p)/(1+t_p)})(N_tw > 0)!
# ---------------------------------------------------------------------------
print("\n[PART 1 & 2] Exact FK Dual Random-Cluster & Holley-Bernoulli Domination on 2-cube (11 plaquettes, 2,048 omega):")

# Dual of 2-cube: 3 dual vertices (8 spin configs tau in {+-1}^3), 11 dual bonds:
# bonds 0..4: (v0, v1); bond 5: (v1, v2); bonds 6..10: (v0, v2)
bits3 = ((np.arange(8)[:, None] >> np.arange(3)[None, :]) & 1)
tau3 = 1.0 - 2.0 * bits3  # (8, 3)
dual_bonds = np.zeros((8, 11), dtype=np.int64)
for p in range(5):
    dual_bonds[:, p] = (tau3[:, 0] * tau3[:, 1]).astype(np.int64)
dual_bonds[:, 5] = (tau3[:, 1] * tau3[:, 2]).astype(np.int64)
for p in range(6, 11):
    dual_bonds[:, p] = (tau3[:, 0] * tau3[:, 2]).astype(np.int64)

# All 2^11 = 2048 open dual-plaquette subsets omega subset {0..10}
omega_bits = ((np.arange(2048)[:, None] >> np.arange(11)[None, :]) & 1)  # (2048, 11)

# Compute N_0(omega) = #{tau : forall p in omega, dual_bonds[tau, p] == +1}
# For each tau (8) and omega (2048): compatible iff no p has omega[p]==1 and dual_bonds[tau,p]==-1
neg_bonds = (dual_bonds == -1).astype(np.int64)  # (8, 11)
# incompat_0[w, tau] = sum_p omega[w, p] * neg_bonds[tau, p] == 0
incompat_0 = (omega_bits @ neg_bonds.T) == 0  # (2048, 8)
N0 = np.sum(incompat_0, axis=1)  # (2048,)

# Verify exact single-plaquette factor-2 halving bound: N0(w \ {p}) in {N0(w u {p}), 2 * N0(w u {p})}!
halving_viol = 0
for p in range(11):
    mask_off = (omega_bits[:, p] == 0)
    idx_off = np.where(mask_off)[0]
    idx_on = idx_off + (1 << p)
    ratio = N0[idx_off] / N0[idx_on]
    if not np.all((ratio == 1.0) | (ratio == 2.0)):
        halving_viol += 1

print("  Exact 2-state halving check N0(w\\{p})/N0(w u {p}) in {1, 2} across all 11x1024=11,264 pairs: viol=%d" % halving_viol)
if halving_viol > 0:
    violations += 1

# Test multiple spanning surfaces S_A:
S_A_list = [[0], [5], [0, 6], [0, 5, 6]]
coset_viol = 0
mono_dec_viol = 0
max_fk_Z_err = 0.0
max_fk_W_err = 0.0
max_cond_lo_viol = 0.0
max_cond_hi_viol = 0.0
max_bern_dom_viol = 0.0

for S_A in S_A_list:
    # Target signs on S_A are -1, outside S_A are +1:
    target = np.ones((1, 11), dtype=np.int64)
    target[0, S_A] = -1
    mismatch_tw = (dual_bonds != target).astype(np.int64)  # (8, 11)
    incompat_tw = (omega_bits @ mismatch_tw.T) == 0
    Ntw = np.sum(incompat_tw, axis=1)  # (2048,)
    # Check exact affine-coset dichotomy Ntw(w) in {0, N0(w)}:
    if not np.all((Ntw == 0) | (Ntw == N0)):
        coset_viol += 1
    # Check decreasing property: if w <= w' (adding one plaquette p) and Ntw(w') > 0 then Ntw(w) > 0:
    ind_tw = (Ntw > 0).astype(np.float64)
    for p in range(11):
        idx_off = np.where(omega_bits[:, p] == 0)[0]
        idx_on = idx_off + (1 << p)
        if np.any(ind_tw[idx_on] > ind_tw[idx_off]):
            mono_dec_viol += 1

    # 100 random inhomogeneous couplings per S_A (400 total):
    for trial in range(100):
        guard()
        K = rng.uniform(0.05, 1.3, size=11)
        t = np.tanh(K)
        p_star = 1.0 - t
        p_bern = (1.0 - t) / (1.0 + t)
        K_star = -0.5 * np.log(t)
        # Direct dual partition functions:
        Z_d = float(np.sum(np.exp(dual_bonds @ K_star)))
        K_star_tw = K_star.copy()
        K_star_tw[S_A] = -K_star_tw[S_A]
        Z_d_tw = float(np.sum(np.exp(dual_bonds @ K_star_tw)))
        ev_dual = Z_d_tw / Z_d
        # FK weights: prod_{p in w} p_star[p] * prod_{p notin w} (1 - p_star[p])
        # Vectorized log-product:
        log_p = np.log(p_star)
        log_q = np.log(t)  # 1 - p_star = t
        base_w = np.exp(omega_bits @ log_p + (1 - omega_bits) @ log_q)  # (2048,)
        fk_unnorm = N0 * base_w
        pref = float(np.prod(np.exp(K_star)))
        Z_fk = pref * float(np.sum(fk_unnorm))
        ev_fk = float(np.sum(fk_unnorm * ind_tw) / np.sum(fk_unnorm))
        max_fk_Z_err = max(max_fk_Z_err, abs(Z_d - Z_fk) / Z_d)
        max_fk_W_err = max(max_fk_W_err, abs(ev_dual - ev_fk))
        # Bernoulli domination at p_bern = (1 - t)/(1 + t):
        bern_w = np.exp(omega_bits @ np.log(p_bern) + (1 - omega_bits) @ np.log(1.0 - p_bern))
        ev_bern = float(np.sum(bern_w * ind_tw))
        if ev_fk - ev_bern > max_bern_dom_viol:
            max_bern_dom_viol = ev_fk - ev_bern
        # Check exact conditional single-plaquette bounds on first 5 trials:
        if trial < 5 and S_A == [0]:
            for p in range(11):
                idx_off = np.where(omega_bits[:, p] == 0)[0]
                idx_on = idx_off + (1 << p)
                w_on = fk_unnorm[idx_on]
                w_off = fk_unnorm[idx_off]
                p_cond = w_on / (w_on + w_off)
                max_cond_lo_viol = max(max_cond_lo_viol, float(np.max(p_bern[p] - p_cond)))
                max_cond_hi_viol = max(max_cond_hi_viol, float(np.max(p_cond - p_star[p])))

print("  Exact affine-coset dichotomy N_tw(w) in {0, N_0(w)}:              viol = %d" % coset_viol)
print("  Exact decreasing-event check {N_tw > 0} monotone decreasing:      viol = %d" % mono_dec_viol)
print("  400 random inhomogeneous 2-cubes (4 loops S_A):")
print("    Z_dual <-> Z_FK rel_err = %.3e | <W_A> <-> P_FK(N_tw>0) err = %.3e" % (max_fk_Z_err, max_fk_W_err))
print("    Conditional P_FK(p|w_{-p}) in [(1-t)/(1+t), 1-t] viol = (%.3e, %.3e)" % (max_cond_lo_viol, max_cond_hi_viol))
print("    Holley-Bernoulli domination P_FK(N_tw>0) <= P_Bern(N_tw>0) viol = %+.3e" % max_bern_dom_viol)
if (coset_viol > 0 or mono_dec_viol > 0 or max_fk_Z_err > 1e-13 or max_fk_W_err > 1e-13
        or max_cond_lo_viol > 1e-14 or max_cond_hi_viol > 1e-14 or max_bern_dom_viol > 1e-13):
    violations += 1

# ---------------------------------------------------------------------------
# PART 3: Vol I Unified Heat-Kernel Bernoulli Plaquette Percolation Profile
#         p_p^{Bern}(theta) = (1 - |r_beta(theta)|) / (1 + |r_beta(theta)|) under K_beta^+
#         vs 4D Self-Dual Bernoulli 2-Plaquette Percolation Threshold p_c = 1/2 = 0.5000!
# ---------------------------------------------------------------------------
print("\n[PART 3] Vol I HK Bernoulli domination profile E_{K+}[(1-|r|)/(1+|r|)] vs 4D self-dual p_c = 0.5000:")
th = np.linspace(1e-6, math.pi / 2 - 1e-6, 5000)
dth = th[1] - th[0]
sin_th = np.sin(th)
print("  beta   | E_{K+}[1-|r|] (p*) | E_{K+}[(1-|r|)/(1+|r|)] (p_Bern) | margin above 1/2 | P_{K+}(p_Bern > 1/2)")
for beta in [0.6678, 0.7218, 0.8000, 0.8595, 0.9000, 0.9400, 0.9500, 1.0085]:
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
    p_s = 1.0 - r
    p_b = (1.0 - r) / (1.0 + r)
    ep_s = float(np.sum(w * p_s))
    ep_b = float(np.sum(w * p_b))
    frac_hi = float(np.sum(w[p_b > 0.5]))
    print("  %.4f | %.6f           | %.6f                         | %+.6f         | %.6f" %
          (beta, ep_s, ep_b, ep_b - 0.5, frac_hi))
    if beta == 0.7218 and ep_b <= 0.65:
        violations += 1
    if beta == 0.9000 and ep_b <= 0.53:
        violations += 1

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.2fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
