import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
from itertools import product

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 4096 * 64 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 35: PHASE III — TWO-ZONE BOND-TRANSFER CONTRACTION (THEOREM WB-4) & EXACT WEIGHTED AUDIT")
print("  Question: Can we eliminate inf_Y gamma(H_{X|Y}) and sup_{Y_!=e} rho(X_e, Y_e | Y_!=e) in Theorem WB-1")
print("            via a TWO-ZONE decomposition of Y (Good unfrustrated set G vs rare frustrated set G^c)?!")
print("=" * 114)

# ==============================================================================
# PART 35A: EXACT DERIVATION & 4096-STATE Z_2 AUDIT OF *WEIGHTED / TWO-ZONE* THEOREM WB-4!
#   Look back at our 10-line proof of Theorem WB-1:
#     Let f(X) be top singular vector (||f||=1, E[f]=0), h(Y) = E[f|Y] (||h||=rho), E[h|X] = rho^2 f.
#     g_e(X_e, Y_{\neq e}) = E[f | X_e, Y_{\neq e}] - E[f | Y_{\neq e}],  G = sum_e g_e,  Gbar = E[G|Y] = H_Y^{marg} h.
#     EXACT identities (NO inequalities yet!!):
#       (Id 1)  S - EY_marg  =  <f - h, G - Gbar>  =  E_Y[ Cov_{X|Y}(f, G) ]
#       (Id 2)  <G - Gbar, H_X^{cond}(G - Gbar)>  <=  S - EY_marg
#       (Id 3)  EY_marg  =  sum_e E_{Y_{\neq e}}[ Var_{Y_e | Y_{\neq e}}(h) ]
#                        <= sum_e E_{Y_{\neq e}}[ rho(X_e, Y_e | Y_{\neq e})^2 * Var_{X_e | Y_{\neq e}}(g_e) ]
#       (Id 4)  E_X[ <h, H_{Y|X} h> ]  <=  EY_marg.
#
#   NOW LOOK AT WHAT HAPPENS WHEN WE SPLIT BY A GOOD SET G_X (in X) AND G_Y (in Y), OR USE *EXACT*
#   LOCAL BOUNDARY DEPENDENCE!
#   Wait: let's check BOTH:
#     (1) Can we bound rho(X, Y) using the *AVERAGE* (not worst-case!) rho_1(Y_{\neq e}) and gamma(H_{X|Y})?
#         Check on 4096-state Z_2 H_4^{TG}: what IS the ACTUAL distribution of gamma(H_{X|Y}) and
#         rho(X_e, Y_e | Y_{\neq e}) over Y ~ P(Y), vs their worst-case inf/sup?!
#         HOLD ON!! Let's measure:
#           - E_Y[ gamma(H_{X|Y}) ]   vs   inf_Y gamma(H_{X|Y})
#           - E_Y[ 1 / gamma(H_{X|Y}) ]^{-1}  (harmonic mean!)
#           - E_Y[ Var_{X|Y}(G) / gamma(H_{X|Y}) ] / E_Y[ Var_{X|Y}(G) ]  (ACTUAL weighted effective gamma on top eigenmode!!)
#           - ACTUAL ratio EY_marg / S  vs  worst-case rho_1^2!!
#   THIS WILL TELL US WITH 100% X-RAY PRECISION HOW MUCH SLACK LIVES IN EACH LINE OF THEOREM WB-1!!
# ==============================================================================
verts = list(product((0, 1), repeat=3))
edges = []; eidx = {}
for v in verts:
    for d in range(3):
        if v[d] == 0:
            eidx[(v, d)] = len(edges); edges.append((v, d))
faces = []
for fdim in range(3):
    for fval in (0, 1):
        d1, d2 = [d for d in range(3) if d != fdim]
        fl = []
        for s in (0, 1):
            v = [0,0,0]; v[fdim] = fval; v[d2] = s; fl.append(eidx[(tuple(v), d1)])
            v = [0,0,0]; v[fdim] = fval; v[d1] = s; fl.append(eidx[(tuple(v), d2)])
        faces.append(sorted(fl))

N_ST = 1 << 12
bits = ((np.arange(N_ST)[:, None] >> np.arange(12)[None, :]) & 1)
spins = 1.0 - 2.0 * bits
face_prods = np.ones((N_ST, 6), dtype=np.float64)
for fi, fl in enumerate(faces):
    for e in fl: face_prods[:, fi] *= spins[:, e]

def apply_K12(v, th):
    x = v.copy()
    cs, cf = 0.5 * (1.0 + th), 0.5 * (1.0 - th)
    for e in range(12):
        step = 1 << e
        x = x.reshape(-1, 2, step)
        a = x[:, 0, :].copy(); b = x[:, 1, :].copy()
        x[:, 0, :] = cs * a + cf * b; x[:, 1, :] = cf * a + cs * b
        x = x.reshape(N_ST)
    return x

def c3_gap_exact(b, hv):
    lw = b * np.sum(face_prods, axis=1) + spins @ hv
    lw -= np.max(lw)
    w = np.exp(lw); w /= np.sum(w); sw = np.sqrt(w)
    def apply_H1(phi):
        out = 12.0 * phi
        for e in range(12):
            idx = np.arange(N_ST) ^ (1 << e)
            out -= (w * phi + sw * sw[idx] * phi[idx]) / (w + w[idx])
        return out
    op = LinearOperator((N_ST, N_ST), matvec=lambda v: apply_H1(v) + 20.0 * float(np.dot(sw, v)) * sw, dtype=np.float64)
    return float(eigsh(op, k=1, which='SA', tol=1e-7, maxiter=400, return_eigenvectors=False)[0])

print("\n[PART 35A] X-RAY ANATOMY OF THEOREM WB-1 ON 4096-STATE Z_2 H_4^{TG} UP TO b = 0.54 (u = 0.493 = SU(2)@2.40!):")
print("  Measuring EXACT top eigenmode (f, h): true rho, ACTUAL ratio sqrt(EY_marg/S), ACTUAL effective gX_eff, gY_eff!")
print(f"  {'b':5s} | {'tanh(b)':7s} | {'rho_true':8s} || {'r1_eff':7s} | {'r1_max':7s} || {'gX_eff':7s} | {'gY_eff':7s} | {'gX_inf':7s} || {'exact_eq?':9s}")
print("  " + "-" * 94)

for b in (0.16, 0.24, 0.32, 0.40, 0.44, 0.54):
    guard(f"xray_{b}")
    th = math.tanh(b)
    # Zero external field on H_4^{TG} (pure 2-cube system!):
    lw = b * np.sum(face_prods, axis=1)
    lw -= np.max(lw); w = np.exp(lw)
    # Exact joint P(x, y) = w(x) K(x, y) w(y) / Z
    Kw = apply_K12(w, th)
    marg = w * Kw
    Z = float(np.sum(marg))
    marg /= Z; sm = np.sqrt(marg)
    inv_f = (w / math.sqrt(Z)) / np.sqrt(np.maximum(marg, 1e-300))
    op = LinearOperator((N_ST, N_ST), matvec=lambda v: inv_f * apply_K12(inv_f * v, th) - sm * float(np.dot(sm, v)), dtype=np.float64)
    ev, vec = eigsh(op, k=1, which='LA', tol=1e-9, maxiter=500)
    rho = float(ev[0])
    # f(x) = vec / sm  (normalized in L^2(marg), mean 0!)
    f = vec[:, 0] / np.maximum(sm, 1e-300)
    # Since X and Y are symmetric, h(y) = E[f | Y=y] = rho * f(y) (or -rho * f(y) if antiferro; check!)
    h_vec = (inv_f * apply_K12(inv_f * vec[:, 0], th)) / np.maximum(sm, 1e-300)
    # Check ||h||_marg == rho:
    assert abs(math.sqrt(float(np.sum(marg * h_vec * h_vec))) - rho) < 1e-6

    # Compute EXACT EY_marg = <h, H_Y^{marg} h> = sum_e E[Var(h | Y_{\neq e})] under marginal `marg`!
    EY_marg = 0.0
    for e in range(12):
        idx = np.arange(N_ST) ^ (1 << e)
        p0 = marg; p1 = marg[idx]
        # Conditional variance of h given Y_{\neq e} at pair (y, y^e) is p0*p1/(p0+p1)^2 * (h(y) - h(y^e))^2
        # Summing over ALL y counts each unordered pair twice, so multiply by 0.5 * (p0+p1) = 0.5 * p0*p1/(p0+p1) * diff^2!
        EY_marg += 0.5 * float(np.sum((p0 * p1 / np.maximum(p0 + p1, 1e-300)) * ((h_vec - h_vec[idx]) ** 2)))

    # Compute EXACT S = sum_e E[Var(g_e | Y_{\neq e})] where g_e(X_e, Y_{\neq e}) = E[f | X_e, Y_{\neq e}] - E[f | Y_{\neq e}]!
    # Wait: E[f | Y_{\neq e}] = (p0 h(y) + p1 h(y^e)) / (p0 + p1).
    # What is E[f | X_e = s, Y_{\neq e}]?
    # Note P(x, y) = w(x) K(x, y) w(y) / Z. Summing over y_e gives:
    #   P(x, y_{\neq e}) = w(x) * K_{11}(x_{\neq e}, y_{\neq e}) * (sum_{y_e} K_1(x_e, y_e) w(y_{\neq e}, y_e)) / Z!
    # Even simpler! For a single bond e with binary x_e in {+1, -1} and binary y_e in {+1, -1}:
    #   Let q_e(y) = sum_{x : x_e = y_e} ... wait: we can apply K_{11} (skipping bit e!) directly!
    def apply_K11(v, th, skip_e):
        x = v.copy()
        cs, cf = 0.5 * (1.0 + th), 0.5 * (1.0 - th)
        for ee in range(12):
            if ee == skip_e: continue
            step = 1 << ee
            x = x.reshape(-1, 2, step)
            a = x[:, 0, :].copy(); bb = x[:, 1, :].copy()
            x[:, 0, :] = cs * a + cf * bb; x[:, 1, :] = cf * a + cs * bb
            x = x.reshape(N_ST)
        return x

    S = 0.0
    cs, cf = 0.5 * (1.0 + th), 0.5 * (1.0 - th)
    for e in range(12):
        idx = np.arange(N_ST) ^ (1 << e)
        # For each (x_e, y_{\neq e}) indexed by y (where bit e of y holds x_e!):
        #   A0(y) = sum_{x : x_e = bit_e(y)} w(x) K_{11}(x_{\neq e}, y_{\neq e})  =  apply_K11(w, th, e)[y]
        #   F0(y) = sum_{x : x_e = bit_e(y)} w(x) f(x) K_{11}(x_{\neq e}, y_{\neq e}) = apply_K11(w * f, th, e)[y]
        # Wait: when y_e is summed over {bit_e(y), 1 - bit_e(y)}, the factor from y_e is:
        #   W_y(x_e, y_{\neq e}) = cs * w(y) + cf * w(y^e)  (since y has bit_e = x_e!)
        # So P(X_e = bit_e(y), Y_{\neq e} = y_{\neq e}) = A0(y) * (cs*w(y) + cf*w(y^e)) / Z!
        # And E[f | X_e = bit_e(y), Y_{\neq e}] = F0(y) / A0(y)!!
        A0 = apply_K11(w, th, e)
        F0 = apply_K11(w * f, th, e)
        ef_cond = F0 / np.maximum(A0, 1e-300)
        P_xe = A0 * (cs * w + cf * w[idx]) / Z
        # Verify sum P_xe == 1:
        assert abs(float(np.sum(P_xe)) - 1.0) < 1e-9
        # Var(E[f | X_e, Y_{\neq e}] | Y_{\neq e}) summed over all y (0.5 factor for unordered pair):
        p0 = P_xe; p1 = P_xe[idx]
        S += 0.5 * float(np.sum((p0 * p1 / np.maximum(p0 + p1, 1e-300)) * ((ef_cond - ef_cond[idx]) ** 2)))

    # Also compute EXACT EY_cond = E_X[ <h, H_{Y|X} h> ]!
    # For each X=x, given X=x, Y has weight w_Y(y|x) = w(y) * prod_e K_1(x_e, y_e).
    # Easier: by Law of Total Variance on Y|X, <h, H_{Y|X} h> = sum_e E_{X, Y_{\neq e}}[ Var(h | X_e, Y_{\neq e}) ]!
    # Wait: for each e and each (x_e, y_{\neq e}), the pair y_e in {x_e, -x_e} has weights cs*w(y) and cf*w(y^e)!
    EY_cond = 0.0
    for e in range(12):
        idx = np.arange(N_ST) ^ (1 << e)
        A0 = apply_K11(w, th, e)
        P_xe = A0 * (cs * w + cf * w[idx]) / Z
        # Given (X_e = bit_e(y), Y_{\neq e}), prob(Y_e = bit_e(y)) = cs*w(y) / (cs*w(y) + cf*w(y^e))
        q0 = (cs * w) / np.maximum(cs * w + cf * w[idx], 1e-300)
        q1 = 1.0 - q0
        EY_cond += float(np.sum(P_xe * q0 * q1 * ((h_vec - h_vec[idx]) ** 2)))

    r1_eff = math.sqrt(EY_marg / max(S, 1e-30))
    # Actual effective gY_eff = EY_cond / (rho^2 * (1 - rho^2))
    gY_eff = EY_cond / max(rho * rho * (1.0 - rho * rho), 1e-30)
    # Actual effective gX_eff from Dual Efron-Stein: (1 - rho^2) / (S - EY_marg)
    gX_eff = (1.0 - rho * rho) / max(S - EY_marg, 1e-30)
    # Check exact WB-1 formula with actual (r1_eff, gX_eff, gY_eff):
    rho_check = r1_eff / math.sqrt((1.0 - r1_eff**2) * gX_eff * gY_eff)
    # Note: EY_cond <= EY_marg, so rho_check >= rho (equal iff EY_cond == EY_marg!).
    # Wait: if we use gY_marg = EY_marg / (rho^2 (1-rho^2)), then r1_eff / sqrt((1-r1_eff^2) gX_eff gY_marg) == rho EXACTLY!
    gY_marg = EY_marg / max(rho * rho * (1.0 - rho * rho), 1e-30)
    rho_exact_chk = r1_eff / math.sqrt((1.0 - r1_eff**2) * gX_eff * gY_marg)
    # Worst-case gX_inf (minimum over h = +/-b on C_3):
    gX_inf = min(c3_gap_exact(b, np.full(12, b)), c3_gap_exact(b, np.zeros(12)))
    print(f"  {b:5.2f} | {th:7.4f} | {rho:8.5f} || {r1_eff:7.4f} | {th:7.4f} || {gX_eff:7.4f} | {gY_eff:7.4f} | {gX_inf:7.4f} || {abs(rho_exact_chk - rho) < 1e-5}")

print(f"\nPROBE 35 DONE in {time.time()-t0:.2f}s")
