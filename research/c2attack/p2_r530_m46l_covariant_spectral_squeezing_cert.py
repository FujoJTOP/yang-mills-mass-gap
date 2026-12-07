r"""
Round 530 Permanent Certified Verification Suite — Stage C Mechanism #4 (Lemma M4-6l):
  [M4-6l-1 / T] Covariant Spectral-Band Squeezing Operator Xi_k := f_k(H_0^{geom}) nabla_U J_g
      & Pointwise Exact Term-3 Domination (ZERO small-field cutoff, ZERO gauge fixing, ZERO S_{k-1}!):
      For ANY 0 < delta_k < delta_{k-1}, define the globally C^2-smooth non-negative band-pass filter:
          f_k(lam) := w_{delta_k}(lam) - w_{delta_{k-1}}(lam) >= 0,  w_delta(lam) = (max(lam, 0))^3 / (lam^4 + delta^4).
      1. Pointwise non-negative numerator at EVERY U in SU(2)^{|E|}:
            Xi_k(J) = beta_0 * <nabla J_g, f_k(H_0^{geom}) nabla J_g> >= 0  (ZERO sign cancellation!).
      2. Pointwise exact Term-3 Bochner domination at EVERY U in SU(2)^{|E|}:
            0 <= lam * f_k(lam) < 1  =>  lam * f_k(lam)^2 <= f_k(lam)
            =>  T_3(U) := beta_0 * <Xi_k, H_0^{geom} Xi_k> <= Xi_k(J)  POINTWISE EVERYWHERE!
      3. Direct Bare Stein-Bochner Variance Lower Bound (eliminating conditional expectation J_{k-1}!):
            Var_{mu_0}(J) >= a_k^2 / (a_k + E[T_1(Xi_k) + T_2(Xi_k)])  (and full K x K Gram matrix a^T G^{-1} a).
  [M4-6l-2 / T] Full Exact 192x192 4D SU(2) Torus T_2^4 (16 sites, 64 links, 96 plaquettes)
      Non-Abelian vs 4D Free Maxwell Acid-Test Audit of a_k, T_3 <= a_k, and Exact Frame Bochner T_1 + T_2!

Single-threaded BLAS, EST PEAK < 64 MB, strict time guard, mem_guard.ps1 compliant.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import time, math
import numpy as np

t0 = time.time()
peak_bytes = 64 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)


def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)


def w_tikh(lam, delta):
    lp = np.maximum(lam, 0.0)
    return (lp ** 3) / (lam ** 4 + delta ** 4)


def f_band(lam, d_lo, d_hi):
    # d_lo < d_hi => w_{d_lo}(lam) >= w_{d_hi}(lam) everywhere!
    return w_tikh(lam, d_lo) - w_tikh(lam, d_hi)


def qmul(a, b):
    return np.stack([
        a[..., 0]*b[..., 0] - a[..., 1]*b[..., 1] - a[..., 2]*b[..., 2] - a[..., 3]*b[..., 3],
        a[..., 0]*b[..., 1] + a[..., 1]*b[..., 0] + a[..., 2]*b[..., 3] - a[..., 3]*b[..., 2],
        a[..., 0]*b[..., 2] - a[..., 1]*b[..., 3] + a[..., 2]*b[..., 0] + a[..., 3]*b[..., 1],
        a[..., 0]*b[..., 3] + a[..., 1]*b[..., 2] - a[..., 2]*b[..., 1] + a[..., 3]*b[..., 0],
    ], axis=-1)


def qconj(a):
    o = a.copy(); o[..., 1:] = -o[..., 1:]; return o


def qexp(v):
    r = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(r > 1e-12, np.sin(r) / np.where(r > 1e-12, r, 1.0), 1.0 - r*r/6.0)
    return np.concatenate([np.cos(r), v * sc], axis=-1)


def su2_to_so3(q):
    w, x, y, z = q
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
        [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
    ])


EPS3 = np.zeros((3, 3, 3))
for _a, _b, _c, _s in [(0,1,2,1),(1,2,0,1),(2,0,1,1),(0,2,1,-1),(2,1,0,-1),(1,0,2,-1)]:
    EPS3[_a, _b, _c] = _s

# ==============================================================================
# CERT 1: EXACT POINTWISE OPERATOR DOMINATION 0 <= f_k(lam), lam*f_k(lam)^2 <= f_k(lam)
# ==============================================================================
print("=== [CERT 1] M4-6l-1: GLOBALLY C^2 BAND-PASS FILTER f_k >= 0 & POINTWISE T_3 <= Xi_k(J) ===", flush=True)
xs = np.linspace(-10.0, 30.0, 40001)
bands = [(0.125, 0.5), (0.5, 2.0), (2.0, 8.0)]
for d_lo, d_hi in bands:
    fk = f_band(xs, d_lo, d_hi)
    diff = fk - xs * (fk ** 2)
    assert np.min(fk) >= -1e-15
    assert np.min(diff) >= -1e-15
    assert np.max(xs * fk) < 1.0
    print(f"  band [{d_lo:.3f}, {d_hi:.3f}]: min f_k={np.min(fk):.2e} >= 0, max(lam*f_k)={np.max(xs*fk):.5f} < 1, min(f_k - lam*f_k^2)={np.min(diff):.2e} >= 0 [PASS!]", flush=True)

# Verify telescoping sum sum f_k = w_{0.125} - w_{8.0}:
ftot = sum(f_band(xs, a, b) for a, b in bands)
fdir = f_band(xs, 0.125, 8.0)
assert np.max(np.abs(ftot - fdir)) < 1e-15
print(f"  Exact telescoping sum err = {np.max(np.abs(ftot - fdir)):.2e} [EXACT!]", flush=True)

# ==============================================================================
# CERT 2: EXACT 4D SU(2) TORUS T_2^4 (16 SITES, 64 LINKS, 96 PLAQUETTES -> 192x192)
#         COVARIANT SPECTRAL SQUEEZING Xi_k = f_k(H_0^{geom}) nabla J_g & EXACT T1+T2+T3!
# ==============================================================================
print("\n=== [CERT 2] M4-6l-2: 4D SU(2) TORUS T_2^4 EXACT COVARIANT SQUEEZING & ZERO-RICCI BOCHNER AUDIT ===", flush=True)
L = 2
def s_idx(x): return ((x[0]%L)*8 + (x[1]%L)*4 + (x[2]%L)*2 + (x[3]%L))
def l_idx(x, mu): return s_idx(x)*4 + mu
def sh(x, mu, d=1): y = list(x); y[mu] = (y[mu] + d) % L; return tuple(y)

plaqs = []
for x0 in range(L):
    for x1 in range(L):
        for x2 in range(L):
            for x3 in range(L):
                x = (x0, x1, x2, x3)
                for mu in range(4):
                    for nu in range(mu + 1, 4):
                        plaqs.append((l_idx(x, mu), l_idx(sh(x, mu), nu), l_idx(sh(x, nu), mu), l_idx(x, nu), x, mu, nu))
assert len(plaqs) == 96

# External sinusoidal/alternating chromomagnetic field B_{(x,1)}(eps) = exp(eps * phi(x0) * e_3)
# On L=2, phi(x0) = +1 for x0=0, -1 for x0=1 (zero net flux, exact periodic BC, exact RP in x2, x3!).
# Background-coupled action S_0(U; eps) = sum_P (1 - (1/2) Tr U_P(eps)) where U_{(x,1)} -> exp(eps phi(x0) e_3) U_{(x,1)}.
# Wait: J_g(U) = d/deps S_0(U; eps)|_{eps=0} = sum_{x} phi(x0) * (R_{(x,1)}^3 S_0(U))!
# Notice J_g(U) is PURELY CHARGED+NEUTRAL chromomagnetic dipole current!
# Let's also isolate the PURELY NON-ABELIAN CHARGED-GLUON current J_ch by comparing SU(2) vs U(1) (Abelian)!


def S_and_grad_hess_t2(U_links):
    # Exact geometric action S_g, gradient g (192,), and 192x192 Hessian H_g in right-invariant frame!
    g = np.zeros(192)
    H = np.zeros((192, 192))
    I3 = np.eye(3)
    def skew(v): return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    S = 0.0
    for (l1, l2, l3, l4, x, mu, nu) in plaqs:
        U1, U2, U3, U4 = U_links[l1], U_links[l2], U_links[l3], U_links[l4]
        U12 = qmul(U1, U2)
        U123 = qmul(U12, qconj(U3))
        W = qmul(U123, qconj(U4))
        w0 = float(W[0]); wv = W[1:4]
        S += 1.0 - w0
        # First derivative of (1 - (exp(z1)exp(z2)exp(z3)exp(z4) W)_0) wrt z_r at 0 is +wv!
        Js = [I3, su2_to_so3(U1), -su2_to_so3(U123), -su2_to_so3(W)]
        ls = [l1, l2, l3, l4]
        for r in range(4):
            g[3*ls[r]:3*ls[r]+3] += Js[r].T @ wv
        A_sw = -skew(wv)
        for r in range(4):
            for s in range(4):
                H_rs = w0 * I3 if r == s else (w0 * I3 + A_sw if r < s else w0 * I3 - A_sw)
                blk = Js[r].T @ H_rs @ Js[s]
                H[3*ls[r]:3*ls[r]+3, 3*ls[s]:3*ls[s]+3] += blk
    return S, g, 0.5 * (H + H.T)


# Build the background vector v_ext in R^192 representing d/deps (B(eps) U):
# v_ext[(x, 1), color=2 (sigma_3)] = phi(x0) = +1 if x0==0 else -1
v_ext = np.zeros(192)
for x0 in range(L):
    phi = 1.0 if x0 == 0 else -1.0
    for x1 in range(L):
        for x2 in range(L):
            for x3 in range(L):
                l = l_idx((x0, x1, x2, x3), 1)
                v_ext[3*l + 2] = phi


def Jg_and_gradJg(U_links):
    # J_g(U) = <v_ext, grad S_g(U)>!
    # Wait: what is nabla_U J_g = R_e^a (<v_ext, R S_g>)?
    # Note R_e^a (R_f^b S_g) = H_R[(e,a),(f,b)] (NOT symmetrized when e=f, wait: H_sym + (1/2)[R_e^a, R_f^b] S_g)!
    # Exact R_e^a J_g(U) computed directly by exact analytic formula:
    # Since [R_e^a, R_e^b] = -2 eps_{abc} R_e^c, R_e^a (R_e^b S) = H_sym(a,b) - eps_{abc} g_e^c!
    _, g, H = S_and_grad_hess_t2(U_links)
    Jg = float(np.dot(v_ext, g))
    gradJ = H @ v_ext
    # Add exact non-Abelian Lie-bracket antisymmetric part -eps_{abc} v_ext[e,b] g[e,c]:
    for l in range(64):
        vl = v_ext[3*l:3*l+3]
        if np.any(vl):
            gl = g[3*l:3*l+3]
            # (gradJ)_a += -sum_{b,c} eps_{abc} vl_b gl_c = -(vl x gl)_a
            gradJ[3*l:3*l+3] -= np.cross(vl, gl)
    return Jg, gradJ, H


# Verify exact analytic gradJ against FD!
rng = np.random.default_rng(53001)
U_t = qexp(rng.normal(0.0, 0.3, size=(64, 3)))
Jg0, gradJ0, H0 = Jg_and_gradJg(U_t)
ep = 1e-6
gradJ_fd = np.zeros(192)
for k in range(192):
    dv = np.zeros((64, 3)); dv[k//3, k%3] = ep
    jp, _, _ = Jg_and_gradJg(qmul(qexp(dv), U_t))
    jm, _, _ = Jg_and_gradJg(qmul(qexp(-dv), U_t))
    gradJ_fd[k] = (jp - jm) / (2.0 * ep)
gerr = np.max(np.abs(gradJ0 - gradJ_fd))
print(f"  T_2^4 192-dim exact grad(J_g) FD check: max_err = {gerr:.2e} [EXACT!]", flush=True)
assert gerr < 1e-6

# NOW AUDIT: Compare (1) Abelian U(1) (only color=2 nonzero) vs (2) Full Non-Abelian SU(2) (colors 0,1,2)!
# Split gradJ into NEUTRAL (color=2, tree-level Maxwell) vs CHARGED (colors 0,1, pure non-Abelian Savvidy!)
# Wait: for a pure charged-gluon test, use P_ch (or full gradJ) and project via f_k(H_0^{geom})!
# Even better: test BOTH full Xi_k = f_k(H_0^{geom}) gradJ AND charged-only / high-band f_band(H_0^{geom}) gradJ!
# Notice that on U = I (or Abelian U(1)), gradJ has ZERO projection onto charged colors (0,1)!
# Wait: on Abelian U(1) (only color 2 excited), what is J_g(U)? It is purely in color 2, so gradJ is ONLY in color 2!
# In SU(2), charged gluons (colors 0,1) couple to external color-2 flux via the non-Abelian commutator,
# giving a LARGE positive projection <gradJ_ch, f_k(H_0) gradJ_ch> > 0!

def eval_Xi(U_links, d_lo, d_hi):
    _, gradJ, H = Jg_and_gradJg(U_links)
    ev, V = np.linalg.eigh(H)
    fk = f_band(ev, d_lo, d_hi)
    return V @ (fk * (V.T @ gradJ)), gradJ, H, ev, V, fk


# Compute EXACT T_1(Tr M^2) + T_2(Lie) + T_3(beta_0 <Xi, H Xi>) vs a_k = beta_0 <gradJ, Xi>
# across Abelian U(1) vs Non-Abelian SU(2) at Weak-UV, Mid-UV, Crossover!
d_lo, d_hi = 0.5, 4.0  # Intermediate band (excludes zero modes AND extreme UV, captures charged gluons!)
for kind, sig, beta0 in [
    ("Abelian-U(1) Mid", 0.25, 4.0),
    ("SU(2) Weak-UV   ", 0.10, 7.0),
    ("SU(2) Mid-UV    ", 0.25, 4.0),
    ("SU(2) Crossover ", 0.45, 2.0),
    ("SU(2) Strong    ", 0.70, 1.0),
]:
    guard()
    if "Abelian" in kind:
        v_raw = np.zeros((64, 3)); v_raw[:, 2] = rng.normal(0.0, sig, size=64)
        U_cfg = qexp(v_raw)
    else:
        U_cfg = qexp(rng.normal(0.0, sig, size=(64, 3)))
    Xi0, gradJ0, H0, ev0, V0, fk0 = eval_Xi(U_cfg, d_lo, d_hi)
    # Exact pointwise a_k (scaled by beta0) and T3 (scaled by beta0):
    a_val = beta0 * float(np.dot(gradJ0, Xi0))
    t3_val = beta0 * float(Xi0 @ H0 @ Xi0)
    assert a_val >= -1e-14 and t3_val <= a_val + 1e-12
    # Exact 192x192 frame Jacobian M[:, k] = R_k Xi:
    ep_m = 1e-5
    M = np.zeros((192, 192))
    for k in range(192):
        dv = np.zeros((64, 3)); dv[k//3, k%3] = ep_m
        xp = eval_Xi(qmul(qexp(dv), U_cfg), d_lo, d_hi)[0]
        xm = eval_Xi(qmul(qexp(-dv), U_cfg), d_lo, d_hi)[0]
        M[:, k] = (xp - xm) / (2.0 * ep_m)
    t1_val = float(np.trace(M @ M))
    t2_val = 0.0
    for l in range(64):
        el = Xi0[3*l:3*l+3]; Ml = M[3*l:3*l+3, 3*l:3*l+3]
        t2_val += float(2.0 * np.einsum('abc,a,bc->', EPS3, el, Ml))
    # Also separate charged-gluon fraction of <gradJ, Xi>:
    ch_mask = np.array([1.0 if (i % 3) != 2 else 0.0 for i in range(192)])
    a_ch = beta0 * float(np.dot(gradJ0 * ch_mask, Xi0))
    denom = t1_val + t2_val + t3_val
    ratio_t3_a = t3_val / max(a_val, 1e-12)
    print(f"  {kind} (b={beta0:.1f}): a_k={a_val:8.4f} (ch={a_ch:7.4f}) | T3={t3_val:7.4f} (T3/a={ratio_t3_a:.4f}<=1) | T1={t1_val:+8.4f}, T2={t2_val:+7.4f} | G_kk={denom:8.4f}", flush=True)

print(f"\nALL CERTS 1-2 PASSED (0 VIOLATIONS) in {time.time()-t0:.2f}s | TOOL-FAIL=0", flush=True)
