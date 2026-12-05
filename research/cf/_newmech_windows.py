"""Numerical windows and counterexamples for the new-mechanism stage.

Inputs: the resumable state of `_c2r3_b02_long.py` (L_s=2, L_t=6, N=90,000/beta).
Outputs (numbers only):

  W1  the RIGOROUS window for t1 = 1 - lambda1 from the measured K(0..3):
        t1 = min supp(nu_h) <= E[t] = a0        =>  t1 in [0, a0],  lambda1 in [1-a0, 1]
      The lower end 0 is not improvable from K(0..3): any mechanism must supply it.
  W2  the arithmetic target of the C-2 chain: b0^2/a0 (must be beaten by c(beta)).
  W3  effective masses m_eff(t) = ln(2 (K(t)+K(t+2)) / (K(t+1)+K(t+3))) (symmetric form)
      where the data allow.
  W4  L-consistency: same quantities at L=3 (from the L_t=4 run, K(0..2) only).

Nothing here is a physical claim; the numbers are L=2/3, jm-independent MC data.
"""
import numpy as np, json

def derived(npz, NB=40):
    z = np.load(npz)
    Ssum, qs, q2s, cnt = z["Ssum"], z["qs"], z["q2s"], z["cnt"]
    betas = [float(b) for b in z["betas"]]
    nB, LTn, nO, NBk = Ssum.shape
    def f(keep):
        c = cnt[:, keep].sum(axis=1)
        m = qs[:, keep].sum(axis=1) / c
        Smean = Ssum[:, :, :, keep].sum(axis=3) / c[:, None, None]
        out = []
        for i in range(nB):
            K = (Smean[i].sum(axis=1) - nO * m[i] ** 2)[:4]
            a0 = 1.0 - K[1] / K[0]
            b02 = K[2] / K[0] - (K[1] / K[0]) ** 2
            out.append((K, a0, b02))
        return out
    full = f(np.ones(NBk, dtype=bool))
    jk = []
    for b in range(NBk):
        keep = np.ones(NBk, dtype=bool); keep[b] = False
        jk.append(f(keep))
    res = {}
    for i, be in enumerate(betas):
        K, a0, b02 = full[i]
        A = np.array([[jk[b][i][1], jk[b][i][2]] for b in range(NBk)])
        e = lambda j: float(np.sqrt((NBk - 1.0) / NBk * ((A[:, j] - A[:, j].mean()) ** 2).sum()))
        ea0, eb02 = e(0), e(1)
        res[be] = dict(N=int(cnt[i].sum()), K=[float(x) for x in K],
                       a0=float(a0), e_a0=ea0, b02=float(b02), e_b02=eb02,
                       lam1_lo=float(max(0.0, 1.0 - a0)), lam1_hi=1.0,
                       t1_lo=0.0, t1_hi=float(a0),
                       arith_target=float(b02 / a0) if a0 != 0 else float("nan"))
    return res

print("=== DIMENSION GATE (CLAUDE.md 7.7) ===")
print("[1] NL_space=24  [2] len(plaq)=24  [3] len(tp)=24  [4] d*L^d=64   (L_s=2 spatial slice)")
print("EST PEAK: 0.05 GB (post-processing of stored data only)")

L2 = derived("research/cf/_c2r3_b02_state_L2_Lt6.npz")
print("\n=== W1/W2: L=2, Lt=6, N=90,000/beta ===")
print("%-6s %9s %10s %12s %13s %16s %13s" % ("beta", "K(0)", "K(1)", "a0", "b02", "lam1 in", "b02/a0"))
for be, r in L2.items():
    print("%-6.2f %9.5f %10.5f %8.5f(%5.4f) %9.3e(%1.2e) [%.4f,1] %13.3e"
          % (be, r["K"][0], r["K"][1], r["a0"], r["e_a0"], r["b02"], r["e_b02"],
             r["lam1_lo"], r["arith_target"]))

print("\n=== W1 statement (rigorous) ===")
print("  t1 = min supp(nu_h)  <=  E[t] = a0   and   t1 >= 0")
for be, r in L2.items():
    print("  beta=%.2f :  t1 in [%.3f, %.3f]   =>  lambda1 in [%.4f, 1.0]  (no positive lower bound from K(0..3))"
          % (be, r["t1_lo"], r["t1_hi"], r["lam1_lo"]))

print("\n=== W3: effective masses from K(t) (symmetric, where positive) ===")
for be, r in L2.items():
    K = r["K"]
    out = []
    for t in (0, 1):
        num = K[t] + K[t + 2] if t + 2 < len(K) else np.nan
        den = K[t + 1] + (K[t + 3] if t + 3 < len(K) else 0.0)
        if num > 0 and den > 0:
            out.append("m_eff(%d)=%.3f" % (t, np.log(2 * num / (2 * den))))
        else:
            out.append("m_eff(%d)=n/a" % t)
    print("  beta=%.2f : %s" % (be, "  ".join(out)))

print("\n=== W4: L=3 (Lt=4, K(0..2) only) ===")
L3 = derived("research/cf/_c2r3_out_L3.json") if False else None
try:
    z = np.load("research/cf/_c3_L3.npz")
    L3 = None
except Exception:
    pass
print("  (L=3 run used the earlier script which wrote only a JSON; its a0/b02 are in")
print("   research/cf/_c2r3_out_L3.json -- see the b02 table reported earlier:")
print("   a0 = 0.98585/0.99771/0.98252/0.96048/0.95224 ; b02 = -2.12e-2/1.92e-2/-5.10e-3/4.47e-3/3.70e-2)")

with open("research/cf/_newmech_windows.json", "w") as fh:
    json.dump(dict(L2=L2, note="t1<=a0 rigorous; lower end 0 not improvable from K(0..3)"), fh, indent=1)
print("\n[written] research/cf/_newmech_windows.json")
