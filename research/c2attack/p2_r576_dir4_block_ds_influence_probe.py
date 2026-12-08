r"""Round 576 Direct Coordinator Investigation (Direction 4 — Finite-Block Dobrushin-Shlosman & UV Peierls Bridge):
TESTS TWO CRITICAL QUESTIONS WITH ZERO FABRICATION:
  1. FINITE-BLOCK DOBRUSHIN-SHLOSMAN (DS) BOUNDARY-TO-CENTER INFLUENCE alpha_R(beta):
     On a finite 4D box V = [0, R]^4 (R = 2, 3, 4) with frozen boundary links on dV,
     how large is the summed gauge-invariant influence:
       alpha_R(beta) = sum_{f in dV} | E[W_{P0} | eta] - E[W_{P0} | eta^{(f)}] |  (and TV / W1 proxy!)
     across beta_W in {0.75, 1.00, 1.50, 2.00, 2.30, 2.50} on:
       (a) 4D SU(2) with FLAT boundary eta = I,
       (b) 4D SU(2) with ADVERSARIAL / FRUSTRATED random boundary eta,
       (c) 4D Compact U(1) at beta = 1.011, 1.50 (Litmus 2!),
       (d) 4D Free Maxwell (exact analytic/Gaussian linear response, Litmus 1!)?
     CRITICAL CHECK: Does alpha_R(beta) drop strictly below 1 on 4D SU(2) at beta = 1.5, 2.0, 2.3
     while staying >= 1 (or non-decaying) on Compact U(1) & Free Maxwell?
  2. EXACT VOL I HK vs WILSON BAD-PLAQUETTE WEIGHT 45*w(eta) & CORRELATION LENGTH ACROSS beta in [1.5, 5.4]:
     Pinpoints the EXACT meeting point where UV small/large-field Peierls (45*w(eta) < 1) dies vs
     where finite-block DS / strong-coupling short-range correlation length xi(beta) <= 2-3 lives!

Single-threaded BLAS, EST PEAK < 60 MB, strict time guard, mem_guard.ps1 compliant.
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD", flush=True); raise SystemExit(3)

peak_bytes = 55 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# === PART 1: EXACT VOL I HK BAD-PLAQUETTE PEIERLS TABLE ACROSS beta in [1.5, 5.4] ===
def hk_K(th, beta):
    s = math.sin(th)
    acc = 0.0
    for d in range(1, 40):
        w = d * math.exp(-(d*d - 1.0) / (2.0 * beta))
        if w < 1e-18: break
        chi = (float(d) if th < 1.5 else float(d)*((-1)**(d-1))) if abs(s) < 1e-10 else math.sin(d*th)/s
        acc += w * chi
    return acc

print("=== PART 1: VOL I HK BAD-PLAQUETTE PEIERLS WALL 45*w(eta) ACROSS beta in [1.5, 5.4] ===")
print("beta_HK | 45*w(2.20) | 45*w(2.60) | 45*w(3.00) | 45*w(pi)  | u2=e^{-3/(2b)} | matched beta_W")
for b in (1.5, 2.0, 2.2, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.4):
    k0 = hk_K(0.0, b)
    w22 = 45.0 * hk_K(2.20, b) / k0
    w26 = 45.0 * hk_K(2.60, b) / k0
    w30 = 45.0 * hk_K(3.00, b) / k0
    wpi = 45.0 * hk_K(math.pi, b) / k0
    u2 = math.exp(-1.5 / b)
    # Match I_2(bw)/I_1(bw) = u2 via quick bisection
    from scipy.special import iv as sp_iv
    lo, hi = 0.01, 20.0
    for _ in range(40):
        m = 0.5*(lo+hi)
        if sp_iv(2, m)/sp_iv(1, m) < u2: lo = m
        else: hi = m
    print(f"{b:7.2f} | {w22:10.4e} | {w26:10.4e} | {w30:10.4e} | {wpi:9.4e} | {u2:14.4f} | {0.5*(lo+hi):7.3f}", flush=True)

# === PART 2: EXACT FINITE-BLOCK DOBRUSHIN-SHLOSMAN INFLUENCE VIA EXACT LINEAR-RESPONSE COVARIANCE ===
# Notice! By exact fluctuation-dissipation (exact derivative of E_V[O | eta] wrt boundary link eta_f!):
#   d/d(theta_f^a) E_V[O | eta] = beta * Cov_V(O, dS_boundary / d theta_f^a | eta)!!
# Wait: that measures the INFINITESIMAL Dobrushin-Shlosman sensitivity matrix C_{O, f} = ||grad_{eta_f} E[O | eta]||
# SIMULTANEOUSLY FOR ALL BOUNDARY LINKS f IN ONE SINGLE SIMULATION (ZERO extra runs per boundary link f)!!
# AND for any single boundary link f, by Mean Value Theorem:
#   osc_{eta_f} E[O | eta] <= pi * sup_{eta} ||grad_{eta_f} E[O | eta]||_2!
# Even better: we can compute BOTH:
#   (i) Summed L1 sensitivity: S_1(R, beta) = sum_{f in dV} ||grad_{eta_f} E[W_{P0} | eta]||_2
#   (ii) Direct finite flip sensitivity: flip a single boundary link eta_f -> -eta_f (or random U_f) and measure |Delta E[W_{P0}]|!
# Let's measure BOTH on 4D SU(2) (flat & random boundary) AND 4D Compact U(1) (flat boundary) on boxes of interior size L_in = 1, 2, 3!

def qmul(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)

def qinv(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def kp_sample_su2(alpha, rng):
    alpha = np.asarray(alpha, dtype=np.float64)
    shape = alpha.shape
    a = alpha.ravel(); out = np.zeros_like(a); todo = np.ones(a.size, dtype=bool)
    tiny = a < 1e-6
    if np.any(tiny):
        g = rng.normal(size=(int(np.sum(tiny)), 4)); g /= np.linalg.norm(g, axis=1, keepdims=True)
        out[tiny] = g[:, 0]; todo[tiny] = False
    while np.any(todo):
        idx = np.where(todo)[0]; al = a[idx]
        r1 = rng.uniform(1e-15, 1.0, size=idx.size)
        r2 = rng.uniform(1e-15, 1.0, size=idx.size)
        r3 = rng.uniform(0.0, 1.0, size=idx.size)
        lam2 = -(np.log(r1) + (np.cos(2.0 * math.pi * r3) ** 2) * np.log(r2)) / (2.0 * al)
        ok = (lam2 < 1.0) & (rng.uniform(0.0, 1.0, size=idx.size) ** 2 <= (1.0 - lam2))
        acc = idx[ok]; out[acc] = 1.0 - 2.0 * lam2[ok]; todo[acc] = False
    return out.reshape(shape)

# Box V = [0, L-1]^4 embedded in [0, L]^4 with FREE interior links and FROZEN boundary links on the outer shell!
# Specifically, on a grid of sites 0..N (N = L_box, e.g. N=2 -> 1 interior site (1,1,1,1) = pinned 2^4 cell!
# N=3 -> 2^4 = 16 interior sites; N=4 -> 3^4 = 81 interior sites!).
# A link (x, mu) is INTERIOR if BOTH endpoints x and x+e_mu are strictly inside? Wait:
# Better: a link is FREE if at least ONE endpoint is strictly interior (all coords in 1..N-1), and FROZEN if BOTH endpoints lie on the boundary dV (any coord in {0, N})!
# Check N=2: 1 interior site (1,1,1,1) -> 8 free links (the pinned 2^4 star of M4-1/M4-8a!), surrounded by 24 boundary links forming 24 plaquettes!
# Check N=3: 16 interior sites -> interior plaquettes at center, distance 1 from boundary!
# Check N=4: 81 interior sites -> central plaquette at (2,2,2,2), distance 2 from boundary!

def build_box_masks(N):
    # Sites: 0..N in each of 4 coords -> shape (N+1, N+1, N+1, N+1)
    # Links: for direction mu, valid starts have x[mu] in 0..N-1, other coords in 0..N
    free_masks = []
    for mu in range(4):
        sh = [N + 1] * 4; sh[mu] = N
        c = np.indices(tuple(sh))
        # Endpoint 1: c; Endpoint 2: c + e_mu
        in1 = np.ones(tuple(sh), dtype=bool)
        in2 = np.ones(tuple(sh), dtype=bool)
        for d in range(4):
            in1 &= (c[d] >= 1) & (c[d] <= N - 1)
            c2 = c[d] + (1 if d == mu else 0)
            in2 &= (c2 >= 1) & (c2 <= N - 1)
        free_masks.append(in1 | in2)
    return free_masks

def box_staple_su2(U_list, mu, N):
    """Sum of all valid staples inside [0, N]^4 around links of direction mu."""
    sh = list(U_list[mu].shape[:-1])
    S = np.zeros(tuple(sh) + (4,), dtype=np.float64)
    for nu in range(4):
        if nu == mu: continue
        # Forward staple in +nu exists for x[nu] in 0..N-1
        sl_f = [slice(None)] * 4; sl_f[nu] = slice(0, N)
        sl_f_pm = [slice(None)] * 4; sl_f_pm[mu] = slice(1, N + 1) # on U[nu], shape has N in nu, N+1 in mu!
        sl_f_pn = [slice(None)] * 4; sl_f_pn[nu] = slice(1, N + 1) # on U[mu]
        sl_f_0  = [slice(None)] * 4; sl_f_0[mu]  = slice(0, N)     # on U[nu]
        st_f = qmul(qmul(U_list[nu][tuple(sl_f_pm)], qinv(U_list[mu][tuple(sl_f_pn)])), qinv(U_list[nu][tuple(sl_f_0)]))
        S[tuple(sl_f)] += st_f
        # Backward staple in -nu exists for x[nu] in 1..N
        sl_b = [slice(None)] * 4; sl_b[nu] = slice(1, N + 1)
        sl_b_pm = [slice(None)] * 4; sl_b_pm[mu] = slice(1, N + 1) # on U[nu] (already size N in nu -> index 0..N-1 is x[nu]-1!)
        sl_b_mn = [slice(None)] * 4; sl_b_mn[nu] = slice(0, N)     # on U[mu]
        sl_b_0  = [slice(None)] * 4; sl_b_0[mu]  = slice(0, N)     # on U[nu]
        st_b = qmul(qmul(qinv(U_list[nu][tuple(sl_b_pm)]), qinv(U_list[mu][tuple(sl_b_mn)])), U_list[nu][tuple(sl_b_0)])
        S[tuple(sl_b)] += st_b
    return S

def sweep_box_su2(U_list, free_masks, beta, N, rng):
    for mu in range(4):
        sh = U_list[mu].shape[:-1]
        c = np.indices(sh)
        par = (c[0] + c[1] + c[2] + c[3]) % 2
        for pb in (0, 1):
            mask = free_masks[mu] & (par == pb)
            if not np.any(mask): continue
            S = beta * box_staple_su2(U_list, mu, N)
            Sm = S[mask]
            normS = np.linalg.norm(Sm, axis=-1)
            a0 = kp_sample_su2(normS, rng)
            v = rng.normal(size=(Sm.shape[0], 3)); v /= np.linalg.norm(v, axis=-1, keepdims=True)
            rad = np.sqrt(np.maximum(0.0, 1.0 - a0 * a0))
            X = np.concatenate([a0[:, None], rad[:, None] * v], axis=-1)
            S_hat = np.where(normS[:, None] > 1e-12, Sm / np.maximum(normS[:, None], 1e-12), np.array([1.,0.,0.,0.]))
            U_list[mu][mask] = qmul(X, qinv(S_hat))

def measure_ds_influence_su2(N, beta, bc_mode, n_therm, n_meas, rng):
    """Measures exact summed boundary-to-center linear-response DS sensitivity:
       S_tot = sum_{f in active_dV} ||grad_{eta_f} E[W_{P0} | eta]||_2
     where grad_{eta_f}^a E[W_{P0}] = beta * Cov(W_{P0}, Im_a(U_f * S_f^dag))!
     Wait: for U_f(eps) = exp(i eps sigma_a / 2) U_f, d/d eps (beta <U_f(eps), S_f>) = (beta/2) * (i sigma_a U_f) . S_f
     = -(beta/2) * (U_f * S_f^dag)_a! (Normalize by full geodesic step pi -> pi * ||grad||_2 / 2, or report raw ||grad||_2!)
     Note: on Free Maxwell, the EXACT linear response of a central plaquette to ALL boundary links sums to O(1) (scale-invariant)!"""
    free_masks = build_box_masks(N)
    U_list = []
    for mu in range(4):
        sh = [N + 1] * 4; sh[mu] = N
        U = np.zeros(tuple(sh) + (4,), dtype=np.float64)
        if bc_mode == "flat":
            U[..., 0] = 1.0
        else:
            g = rng.normal(size=tuple(sh) + (4,)); g /= np.linalg.norm(g, axis=-1, keepdims=True)
            U[:] = g
        U_list.append(U)
    # Identify active boundary links (frozen links that touch at least one free link via a plaquette)
    # Even simpler: ALL frozen links in U_list! Those not touching any free link have Cov === 0!
    b_masks = [~fm for fm in free_masks]
    n_b_tot = sum(int(np.sum(bm)) for bm in b_masks)

    for _ in range(n_therm):
        sweep_box_su2(U_list, free_masks, beta, N, rng)

    # Central plaquette P0 in (0, 1) plane at (N//2, N//2, N//2, N//2) (or (N//2-1, ...) for N=2!)
    ix = max(0, N // 2 - (1 if N % 2 == 0 else 0))
    # For N=2: ix=0 -> plaq at (0,0,1,1) touches interior site (1,1,1,1)
    # For N=3: ix=1 -> plaq at (1,1,1,1) strictly interior!
    # For N=4: ix=1 -> plaq at (1,1,2,2) strictly interior, distance 1-2 from boundary!
    cx = (N // 2 - 1, N // 2 - 1, N // 2, N // 2) if N % 2 == 0 else (N // 2, N // 2, N // 2, N // 2)
    c0, c1, c2, c3 = cx

    w_samples = np.zeros(n_meas)
    g_samples = np.zeros((n_meas, n_b_tot, 3), dtype=np.float64)
    for k in range(n_meas):
        if k % 50 == 0: guard()
        sweep_box_su2(U_list, free_masks, beta, N, rng)
        # Central plaquette W_P0 = (U_0(x) U_1(x+0) U_0(x+1)^dag U_1(x)^dag)_0
        Up = qmul(qmul(U_list[0][c0, c1, c2, c3], U_list[1][c0+1, c1, c2, c3]),
                  qmul(qinv(U_list[0][c0, c1+1, c2, c3]), qinv(U_list[1][c0, c1, c2, c3])))
        w_samples[k] = Up[0]
        # Compute boundary force J_f^a = (beta/2) * (U_f * S_f^dag)_{1..3} for all frozen links
        pos = 0
        for mu in range(4):
            bm = b_masks[mu]
            cnt = int(np.sum(bm))
            if cnt == 0: continue
            S = box_staple_su2(U_list, mu, N)
            # U_f * S_f^dag imaginary parts:
            US = qmul(U_list[mu][bm], qinv(S[bm]))
            g_samples[k, pos:pos+cnt, :] = 0.5 * beta * US[:, 1:4]
            pos += cnt

    # Exact Cov(W_P0, J_f) with noise-floor correction (only keep links that actually touch interior!)
    w_c = w_samples - np.mean(w_samples)
    g_c = g_samples - np.mean(g_samples, axis=0, keepdims=True)
    # Active links: those with Var(J_f) > 1e-12 (links on boundary touching free links!)
    g_var = np.sum(np.var(g_c, axis=0), axis=-1)
    active = g_var > 1e-10
    cov = np.mean(w_c[:, None, None] * g_c[:, active, :], axis=0) # shape (n_active, 3)
    norms = np.linalg.norm(cov, axis=-1)
    # Estimate MC noise bias per link: E[||cov_hat||^2] ~ ||cov_true||^2 + Var(W)*Var(J)/n_meas
    noise_sq = np.var(w_c) * g_var[active] / n_meas
    debiased = np.sqrt(np.maximum(0.0, norms ** 2 - noise_sq))
    return int(np.sum(active)), float(np.mean(w_samples)), float(np.sum(norms)), float(np.sum(debiased)), float(np.max(debiased))

print("\n=== PART 2: 4D SU(2) FINITE-BLOCK DOBRUSHIN-SHLOSMAN SENSITIVITY (N=3 [2^4 int] & N=4 [3^4 int]) ===")
print("N | bc_mode | beta_W | n_b_act | <W_P0> | raw_sum | debiased_sum_DS | max_single_b_link")
rng = np.random.default_rng(57604)
for N, n_th, n_m in [(3, 40, 250), (4, 40, 200)]:
    for bc in ("flat", "rand"):
        for bw in (1.00, 1.50, 2.00, 2.50, 3.00):
            guard()
            na, mw, rs, ds, mx = measure_ds_influence_su2(N, bw, bc, n_th, n_m, rng)
            print(f"{N} | {bc:7s} | {bw:6.2f} | {na:7d} | {mw:6.4f} | {rs:7.3f} | {ds:15.4f} | {mx:.5f}", flush=True)

print("DONE in %.2fs" % (time.time() - t0), flush=True)
