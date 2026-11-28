import subprocess, re, sys
print("EST PEAK: 0.01 GB")
import io
files = ["docs/FORK4-R13-ASSEMBLY-THEOREM.md","docs/FORK4-R19-FINAL-CONSOLIDATED-STATE.md"]
print("=== AUDIT: assembly-table rows in both docs ===")
for f in files:
    txt = io.open(f,encoding="utf-8").read()
    rows = re.findall(r'^\*\*(S\d[\u2032\']?)\*\*\s*\|', txt, re.M)
    print("  %-46s rows: %s"%(f, ",".join(rows)))
print()
print("=== required elements present? ===")
checks = {
 "S5' (E0')": ["S5\u2032"],
 "A=33": ["A=33"],
 "exact C_4n": ["4n\\Gamma(2n)","4n\\\\Gamma(2n)","4n ?(2n)"],
 "S6 Cauchy-Schwarz": ["Cauchy"],
 "S9 both sides": ["??","both"],
}
for f in files:
    txt = io.open(f,encoding="utf-8").read()
    print("  "+f)
    for name,pats in checks.items():
        hit = any(p in txt for p in pats)
        print("     %-22s %s"%(name,"OK" if hit else "MISSING"))
