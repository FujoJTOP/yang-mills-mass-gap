import re
p = r"D:\Dev\math\research\c2attack\c2attack26_variants.py"
s = open(p, encoding="utf-8").read()
s = s.replace("""    for j in range(NS + 1):
        s = (PI / 2) * mp.mpf(j) / NS
        c = mp.cos(s)
        Dbar = 1 + 2 * rho[2] * c - So - c * Se4""",
"""    for j in range(NS):
        s = (PI / 2) * mp.mpf(j) / NS
        c = mp.cos(s)
        Dbar = 1 + 2 * rho[2] * c - So - c * Se4""")
s = s.replace("""    for j in range(NS + 1):
        s = (PI / 2) * mp.mpf(j) / NS
        c = mp.cos(s)
        if s == 0:""",
"""    for j in range(NS):
        s = (PI / 2) * mp.mpf(j) / NS
        c = mp.cos(s)
        if s == 0:""")
open(p, "w", encoding="utf-8").write(s)
print("patched")
