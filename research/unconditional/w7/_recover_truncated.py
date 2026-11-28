# -*- coding: utf-8 -*-
"""RECOVERY: the round-119 fix truncated 5 files because it cut at the wrong '---'.
Restore each from the parent commit 6138d24 (complete content, corrupted notes),
then strip ONLY the corrupted note blocks and re-append correct UTF-8 notes."""
import io, subprocess, os

REV = "6138d24"

files = [
    "FORK2-CLEAN-STATE.md",
    "FORK2-FINAL-TECHNICAL-SUMMARY.md",
    "CONDITIONAL-THEOREM-FINAL.md",
    "THEOREM-MODEL-CLASS-CLOSURE.md",
    "TJ-SECOND-ORDER-CLOSED-FORM.md",
]

sign_note = """
> **\u26a0\ufe0f 符号更正（第 106 轮，分叉 2；第 120 轮重发）**
> 本文若出现 `m=\\ln\\frac{1-\\sigma_{(1)}/(2\\beta)}{1-\\sigma_{(2)}/(2\\beta)}`（`\\sigma_{(1)}\\ge\\sigma_{(2)}`），
> 该式给出 `m<0`，**不可能**。正确形式是
> $$m=\\ln\\frac{1-\\sigma_{(2)}/(2\\beta)}{1-\\sigma_{(1)}/(2\\beta)}+O(e^{-\\beta\\Delta'})$$
> 或等价地 `m=-\\ln\\frac{1-\\sigma_{\\max}/(2\\beta)}{1-\\sigma_{\\min}/(2\\beta)}`
> （关键：`T|_P=e^{\\beta v_1}(1-\\sigma/(2\\beta))` \u21d2 **`T` 的最大本征值对应**最小**的 `\\sigma`**）。
> **结论（`m\\to0`）不变**；数值核验见 `docs/FORK2-FINAL-STATE-R67.md` 第 106 轮。
"""

banner = """
> **\u26a0\ufe0f 全库更正横幅（第 120 轮重发）**
> 本文若出现下列任一论证，**均已撤回**，请以 `docs/THEOREM-MODEL-CLASS-CLOSURE.md` \u00a7113 为准：
>
> 1. **「`k=22/3\\notin\\mathbb Z` \u21d2 所需机制不可能」** \u2014\u2014 **已撤回**（第 111 轮）：
>    该论证把 `n` 固定成 1；取 `n=3,\\ k=11h^\\vee=22` 得 `2\\cdot3\\cdot\\pi^2/22=2.6917102912=c_{\\rm req}`（**逐位相同**）。
> 2. **sphaleron 行（`c_d=6.5797`）** \u2014\u2014 **已撤回**（第 112 轮）：`6.58<2\\pi^2=19.74` **违反 Bogomolny**。
> 3. **`\\mathcal C=\\{0\\}\\cup\\{2n\\pi^2/k\\}` 的「k-free 更强版」** \u2014\u2014 **已撤回**（第 111 轮）。
>
> **仍成立的（`[T]`）**：`\\mathcal C_{\\rm phys}=\\{0\\}\\cup[2\\pi^2,\\infty)`，`c_{\\rm req}=2.6917<2\\pi^2=19.739` \u21d2 `c_{\\rm req}\\notin\\mathcal C_{\\rm phys}`；
> **物理障碍是 `\\rho=S_{\\rm req}/S_{\\min}=3/22<1`。** **\u26a0\ufe0f 限定**：Bogomolny 只排除 `Q\\ne0`。
"""

# which notes each file needs
need = {
    "FORK2-CLEAN-STATE.md": (True, True),
    "FORK2-FINAL-TECHNICAL-SUMMARY.md": (True, True),
    "CONDITIONAL-THEOREM-FINAL.md": (True, False),
    "THEOREM-MODEL-CLASS-CLOSURE.md": (True, True),
    "TJ-SECOND-ORDER-CLOSED-FORM.md": (True, False),
}

MARK = "> **?? "
report = []
for f in files:
    rel = "docs/" + f
    src = subprocess.run(["git", "show", "%s:docs/%s" % (REV, f)],
                         capture_output=True, text=True, encoding="utf-8")
    if src.returncode != 0:
        report.append((f, "GIT FAIL", 0, 0)); continue
    txt = src.stdout
    before = len(txt.splitlines())

    # strip corrupted blocks starting at the FIRST "> **?? " marker
    i = txt.find(MARK)
    if i >= 0:
        # back up over an immediately preceding "---\n\n" (allow small whitespace gap)
        j = txt.rfind("\n---\n", 0, i)
        if j >= 0 and (i - j) < 20:
            cut = j
        else:
            # back up over the "> " quote block start: find the newline before the marker
            cut = txt.rfind("\n", 0, i) + 1
        txt = txt[:cut].rstrip("\n") + "\n"

    want_sign, want_banner = need[f]
    tail = "\n---\n" + sign_note
    if want_banner:
        tail += banner
    txt = txt.rstrip("\n") + "\n" + tail

    with io.open(rel, "w", encoding="utf-8") as fh:
        fh.write(txt)
    after = len(txt.splitlines())
    report.append((f, "restored", before, after))

print("%-44s %-10s %-8s %-8s" % ("file", "status", "at6138d24", "now"))
for r in report:
    print("%-44s %-10s %-8d %-8d" % r)
