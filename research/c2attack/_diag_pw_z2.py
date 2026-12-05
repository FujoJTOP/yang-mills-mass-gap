import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

peak_bytes = int(1.5e8)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9), flush=True)

import time, math
import numpy as np
t0 = time.time()
def guard():
    if time.time() - t0 > 25:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c2attack61_core as c61

pw_tiers = c61.make_pw_j1_tiers()
zspecs = [(0.00, 0.30, 0.00, 0.0), (0.30, 0.65, 0.30, 0.0), (0.65, 1.00, 0.50, 0.0)]
# Test [0.54, 0.56] (width 0.02 rad!) and measure evals/s!
t_s = time.time()
pw_l, _, _, eq, fp = c61.certify_j1_slab(
    pw_tiers, {}, 0.6200, 0.6300, 5.0/6.0 + 0.0003, 0.8348, zspecs, "DIAG", guard,
    mode="pw", zone_filter={2}, theta_range=(0.54, 0.56))
dt = time.time() - t_s
tot_ev = sum(tp.evals for tp in pw_tiers)
print(f"[0.54,0.56] DONE in {dt:.2f}s: leaves={pw_l}, tot_evals={tot_ev} ({1000*dt/max(1,tot_ev):.2f} ms/eval)", flush=True)
