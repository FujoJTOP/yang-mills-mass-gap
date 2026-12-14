"""
Hostile-referee diagnostic: inspect WH_lip vs B146 WH on EVERY 1pt-WH slice in LEDGER_61!
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
import trackB_u39_kr_lip_helper as H
import p2_r1442c_b147_GRAND_UNION_100PCT_ZERO_CUTOFF as G

print("\n=== HOSTILE-REFEREE WH_LIP vs B146 DROP DIAGNOSTIC (52 1pt-WH SLICES) ===", flush=True)
for bL, bR, b0, rcA, eng_k, meth, dval, sc, lbl, mc_c in G.LEDGER_61:
    if meth != "1pt-WH": continue
    _, eps_o = E.eval_U38B_WH_exact(b0, bR, rcA, 20.0, "VI")
    drop_o = max(eps_o, 36.9) * (bR - b0)
    d_l21, eps_l21, lip21 = H.eval_U38B_WH_lip(b0, bR, rcA, 20.0, "VI", n_t=21, n_r=401)
    d_l81, eps_l81, lip81 = H.eval_U38B_WH_lip(b0, bR, rcA, 20.0, "VI", n_t=81, n_r=801)
    diff21 = (20.0 - d_l21) - drop_o
    diff81 = (20.0 - d_l81) - drop_o
    if diff21 > 0.05 or dval > 0.88:
        print("  [%.5f,%.5f] (%s, d=%.4f): drop_o=%.3f | drop_l21=%.3f (%+.3f) | drop_l81=%.3f (%+.3f) | %s" % (
            bL, bR, sc, dval, drop_o, 20.0-d_l21, diff21, 20.0-d_l81, diff81, lbl), flush=True)
