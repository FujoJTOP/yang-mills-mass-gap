# -*- coding: utf-8 -*-
"""Strip the corrupted (ASCII-mangled) sign-correction note from round 107
and re-append a correct UTF-8 version."""
import io, os

targets = [
    "docs/CONDITIONAL-THEOREM-FINAL.md",
    "docs/FORK2-CLEAN-STATE.md",
    "docs/FORK2-FINAL-TECHNICAL-SUMMARY.md",
    "docs/THEOREM-MODEL-CLASS-CLOSURE.md",
    "docs/TJ-SECOND-ORDER-CLOSED-FORM.md",
]

note = """

---

> **\u26a0\ufe0f 符号更正（第 106 轮，分叉 2；第 119 轮重发 \u2014\u2014 第 107 轮那一版因编码事故损坏）**
> 本文若出现 `m=\\ln\\frac{1-\\sigma_{(1)}/(2\\beta)}{1-\\sigma_{(2)}/(2\\beta)}`（`\\sigma_{(1)}\\ge\\sigma_{(2)}`），
> 该式给出 `m<0`，**不可能**。正确形式是
> $$m=\\ln\\frac{1-\\sigma_{(2)}/(2\\beta)}{1-\\sigma_{(1)}/(2\\beta)}+O(e^{-\\beta\\Delta'})$$
> 或等价地 `m=-\\ln\\frac{1-\\sigma_{\\max}/(2\\beta)}{1-\\sigma_{\\min}/(2\\beta)}`
> （关键：`T|_P=e^{\\beta v_1}(1-\\sigma/(2\\beta))` \u21d2 **`T` 的最大本征值对应**最小**的 `\\sigma`**）。
> **结论（`m\\to0`）不变**；数值核验见 `docs/FORK2-FINAL-STATE-R67.md` 第 106 轮。
"""

MARK = "> **?? ?????? 106"

fixed, skipped = 0, 0
for t in targets:
    if not os.path.exists(t):
        print("SKIP missing:", t); continue
    with io.open(t, encoding="utf-8") as f:
        txt = f.read()
    i = txt.find(MARK)
    if i < 0:
        print("no corrupted note in", t); skipped += 1; continue
    j = txt.rfind("\n---\n", 0, i)
    if j < 0:
        j = i
    clean = txt[:j].rstrip("\n")
    with io.open(t, "w", encoding="utf-8") as f:
        f.write(clean + note)
    fixed += 1
    print("fixed:", t)
print("\nfixed=%d skipped=%d" % (fixed, skipped))
