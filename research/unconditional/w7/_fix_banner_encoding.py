# -*- coding: utf-8 -*-
"""Strip the corrupted (ASCII-mangled) correction banner appended in round 114,
then re-append a correct UTF-8 banner."""
import io, os, re

targets = [
    "docs/BOGOMOLNY-CLOSES-TUNNELING.md",
    "docs/TUNNELING-GENERAL-CRITERION.md",
    "docs/COMPLETE-WINDOW-THEOREM.md",
    "docs/COMPLETE-DICHOTOMY.md",
    "docs/CORRECTION-WINDOW-IS-RESTATEMENT.md",
    "docs/CROSSCHECK-FORK4-WINDOW.md",
    "docs/CROSS-REGISTRATION-R50.md",
    "docs/FORK2-CLEAN-STATE.md",
    "docs/FORK2-FINAL-STATE-R67.md",
    "docs/FORK2-FINAL-TECHNICAL-SUMMARY.md",
    "docs/REDUCTION-TO-ONE-VARIABLE.md",
    "docs/PROOF-C-INFINITY-EXACT.md",
]

banner = """

---

> **\u26a0\ufe0f 全库更正横幅（第 119 轮重发；第 114 轮那一版因编码事故损坏，已替换）**
> 本文若出现下列任一论证，**均已撤回**，请以 `docs/THEOREM-MODEL-CLASS-CLOSURE.md` \u00a7113 为准：
>
> 1. **「`k=22/3\\notin\\mathbb Z` \u21d2 所需机制不可能」** \u2014\u2014 **已撤回**（第 111 轮）：
>    该论证把 `n` 固定成 1；取 `n=3,\\ k=11h^\\vee=22` 得 `2\\cdot3\\cdot\\pi^2/22=2.6917102912=c_{\\rm req}`
>    （**逐位相同**）。数集隶属 \u2260 构型可实现。
> 2. **sphaleron 行（`c_d=6.5797`）** \u2014\u2014 **已撤回**（第 112 轮）：`6.58<2\\pi^2=19.74` **违反 Bogomolny**；
>    sphaleron 是静态 3D 鞍点（欧氏作用量 `\\to\\infty`），**不是** 4D 有限作用量构型。
> 3. **`\\mathcal C=\\{0\\}\\cup\\{2n\\pi^2/k\\}` 的「k-free 更强版」** \u2014\u2014 **已撤回**（第 111 轮）：
>    `k` 可任意大 \u21d2 该族含任意小正元 \u21d2 从 `\\notin[2\\pi^2,\\infty)` 推不出 `\\notin\\{2n\\pi^2/k\\}`。
>
> **仍成立的（`[T]`）**：`\\mathcal C_{\\rm phys}=\\{0\\}\\cup[2\\pi^2,\\infty)`，
> `c_{\\rm req}=2.6917<2\\pi^2=19.739` \u21d2 `c_{\\rm req}\\notin\\mathcal C_{\\rm phys}`；
> **物理障碍是 `\\rho=S_{\\rm req}/S_{\\min}=3/22<1`（Bogomolny 挡住 `Q\\ne0` 的隧穿）。**
> **\u26a0\ufe0f 限定**：Bogomolny 只排除 `Q\\ne0`；`Q=0` 但 `c_d\\in(0,2\\pi^2)` 的非微扰机制**不被本论证覆盖**。
"""

# the corrupted banner begins with a line containing the mangled round-114 header
MARK = "> **?? ???????? 114"

fixed, skipped = 0, 0
for t in targets:
    if not os.path.exists(t):
        print("SKIP missing:", t)
        continue
    with io.open(t, encoding="utf-8") as f:
        txt = f.read()
    i = txt.find(MARK)
    if i < 0:
        print("no corrupted banner in", t, "(skipped)")
        skipped += 1
        continue
    # cut back to the preceding "\n---\n\n"
    j = txt.rfind("\n---\n", 0, i)
    if j < 0:
        j = i
    clean = txt[:j].rstrip("\n")
    with io.open(t, "w", encoding="utf-8") as f:
        f.write(clean + banner)
    fixed += 1
    print("fixed:", t)
print("\nfixed=%d  skipped=%d" % (fixed, skipped))
