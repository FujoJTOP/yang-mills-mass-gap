# -*- coding: utf-8 -*-
"""Prepend a g^2-convention correction banner to CHAIN-NEEDS-ONLY-BOUNDEDNESS.md.
PREPEND only => no truncation risk (lesson 23)."""
import io, os
import numpy as np

b0 = 0.046438875836
c1 = np.log(4) + 1

rows = []
for a in (1e-2, 1e-4, 1e-8):
    L = np.log(1 / a)
    g2 = 1 / (2 * b0 * L)
    val = a * a * (1 + g2 * c1)
    rows.append((a, L, g2, val))

tbl = "\n".join("| `%s` | `%.3f` | **`%.6f`** | **`%.4e`** |"
                % ("10^{%d}" % int(round(np.log10(a))), L, g2, val)
                for (a, L, g2, val) in rows)

banner = """> **\u26a0\ufe0f \u7ea6\u5b9a\u66f4\u6b63\uff08\u7b2c 164 \u8f6e\uff09**\uff1a**\u4e0b\u8868\u7528\u7684 `g^{2}\\approx2/(b_0L)` \u662f\u9519\u7684**\u3002
>
> **\u6b63\u786e**\uff1a`\\beta=4/g^{2}=8b_0L$` \u21d2 **`g^{2}=1/(2b_0L)$**\uff08\u6211\u5dee\u56e0\u5b50 4\u3001\u5206\u53c9 3 \u5dee\u56e0\u5b50 2\uff09\u3002
>
> **\u66f4\u6b63\u540e\u7684\u8868**\uff08`c_1=\\ln4+1$`\uff09\uff1a
>
> | `a` | `L` | **`g^{2}=1/(2b_0L)`** | **`a^{2}c_{\\rm dyn}$** |
> |---|---|---|---|
%s
>
> **\u7ed3\u8bba\u4e0d\u53d8**\uff08\u56e0\u5b50\u53ea\u6539\u7cfb\u6570\u3001\u4e0d\u6539\u9636\uff09\uff1a`a^{2}c_{\\rm dyn}\\to0$`\u3002
>
> \u8be6\u89c1 `docs/G2-CONVENTION-BOTH-WRONG.md`\u3002

---

""" % tbl

path = "docs/CHAIN-NEEDS-ONLY-BOUNDEDNESS.md"
with io.open(path, encoding="utf-8") as f:
    txt = f.read()

if "\u7ea6\u5b9a\u66f4\u6b63\uff08\u7b2c 164 \u8f6e\uff09" in txt[:600]:
    print("already has banner")
else:
    with io.open(path, "w", encoding="utf-8") as f:
        f.write(banner + txt)
    print("banner prepended to", path)

with io.open(path, encoding="utf-8") as f:
    t2 = f.read()
print("total lines:", len(t2.splitlines()))
print("has ????:", "\ufffd" in t2)
print("\ncorrected table:")
print(tbl)
