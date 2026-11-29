import sys
import importlib.util

spec = importlib.util.spec_from_file_location("cg", "tools/certified_gap.py")
cg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cg)

rows = []
for (d_s, L) in ((2, 2), (2, 3)):
    for beta in (0.5, 0.7, 0.9):
        print("=" * 78)
        print("### d_s=%d  L=%d  beta=%.2f" % (d_s, L, beta))
        lo, hi = cg.main(d_s, L, beta)
        rows.append((d_s, L, beta, lo, hi))
        sys.stdout.flush()

print("=" * 78)
print("SUMMARY  (certified intervals)")
print("%-10s %-6s %-22s %-22s %-12s" % ("model", "beta", "LB", "UB", "width"))
for (d_s, L, beta, lo, hi) in rows:
    print("%-10s %-6.2f %-22.12f %-22.12f %-12.6f"
          % ("d_s=%d,L=%d" % (d_s, L), beta, lo, hi, hi - lo))
