"""Final summary of the b_0^2 accumulation: reads the resumable state file and
writes a JSON + prints the table.  No MC here (pure post-processing)."""
import os, json
import numpy as np

STATE = os.environ.get("C2R3_STATE", "research/cf/_c2r3_b02_state_L2_Lt6.npz")
OUT = os.environ.get("C2R3_OUT", "research/cf/_c2r3_b02_final.json")
z = np.load(STATE)
Ssum, qs, q2s, cnt = z["Ssum"], z["qs"], z["q2s"], z["cnt"]
betas = [float(b) for b in z["betas"]]
Ls, LT = int(z["Ls"]), int(z["LT"])
nB, LTn, nO, NB = Ssum.shape
print("=== DIMENSION GATE (CLAUDE.md 7.7) ===")
print("[1] NL_space  = d_s*L^d_s        = %d" % (3 * Ls ** 3))
print("[2] len(plaq) = C(d_s,2)*L^d_s   = %d" % (3 * Ls ** 3))
print("[3] len(tp)   = d_s*L^d_s        = %d" % (3 * Ls ** 3))
print("[4] d*L^d     = 4*%d^4          = %d" % (Ls, 4 * Ls ** 4))
print("EST PEAK: 0.05 GB  (post-processing only)")
print("state=%s  nB=%d Ls=%d Lt=%d blocks=%d  offsets=%d" % (STATE, nB, Ls, LT, NB, nO))

def derived(keep):
    c = cnt[:, keep].sum(axis=1)
    m = qs[:, keep].sum(axis=1) / c
    m2 = q2s[:, keep].sum(axis=1) / c
    Smean = Ssum[:, :, :, keep].sum(axis=3) / c[:, None, None]
    out = []
    for i in range(nB):
        K = (Smean[i].sum(axis=1) - nO * m[i] ** 2)[:4]
        a0 = 1.0 - K[1] / K[0]
        b02 = K[2] / K[0] - (K[1] / K[0]) ** 2
        mm1 = K[0] - K[1]; mm2 = K[0] - 2 * K[1] + K[2]
        mm3 = K[0] - 3 * K[1] + 3 * K[2] - K[3]
        den = mm2 - a0 * a0 * K[0]
        a1 = (mm3 - 2 * a0 * mm2 + a0 * a0 * mm1) / den if abs(den) > 1e-15 else np.nan
        out.append((K, a0, b02, a1, m2[i] - m[i] ** 2))
    return out

allm = np.ones(NB, dtype=bool)
full = derived(allm)
jk = []
for b in range(NB):
    keep = np.ones(NB, dtype=bool); keep[b] = False
    jk.append(derived(keep))

res = {}
print("\n=== FINAL: K_zm(0..3), a0, b0^2, a1  (jackknife over %d blocks) ===" % NB)
print("%-6s %8s %9s %9s %9s %9s %10s %11s %11s %10s" %
      ("beta", "N", "K0", "K1", "K2", "K3", "a0", "b02", "a1", "b02/(a0a1)"))
for i, beta in enumerate(betas):
    K, a0, b02, a1, varq = full[i]
    arr = np.array([[jk[b][i][2], jk[b][i][3], jk[b][i][1]] for b in range(NB)])
    f = lambda j: float(np.sqrt((NB - 1.0) / NB * ((arr[:, j] - arr[:, j].mean()) ** 2).sum()))
    eb02, ea1, ea0 = f(0), f(1), f(2)
    ratio = b02 / (a0 * a1) if abs(a1) > 1e-12 else float("nan")
    print("%-6.2f %8d %9.5f %9.5f %9.5f %9.5f %6.5f(%5.5f) %5.4e(%5.2e) %5.3f(%5.3f) %10.4f"
          % (beta, int(cnt[i].sum()), K[0], K[1], K[2], K[3], a0, ea0, b02, eb02, a1, ea1, ratio))
    res["%.2f" % beta] = dict(
        N=int(cnt[i].sum()), K_zm=[float(x) for x in K], a0=float(a0), e_a0=ea0,
        b02=float(b02), e_b02=eb02, b02_sigma_from_0=float(abs(b02) / eb02),
        b02_consistent_with_0=bool(abs(b02) <= 2.0 * eb02),
        b02_positive_2sigma=bool(b02 > 2.0 * eb02),
        a1=float(a1), e_a1=ea1, ratio_b02_over_a0a1=float(ratio),
        C2R6_holds=bool(b02 < a0 * a1) if np.isfinite(a1) else None,
        Var_qP_loc=float(varq))
with open(OUT, "w") as fh:
    json.dump(dict(state=STATE, Ls=Ls, Lt=LT, NB=NB, NBLK_blocks=NB,
                   note="K(t) is the zero-momentum sum (K_zm per AUDIT §18); Var_qP_loc is only the CF430 §6 cross-check object",
                   results=res), fh, indent=1)
print("\n[written] %s" % OUT)
