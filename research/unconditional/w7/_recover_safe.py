# -*- coding: utf-8 -*-
"""SAFE recovery: restore each file from 6138d24 verbatim (all content intact),
then replace ONLY the corrupted '> **?? ...' quote-blocks in place, line by line.
No cutting from '---' separators => no content loss."""
import io, subprocess

REV = "6138d24"
files = [
    "FORK2-CLEAN-STATE.md",
    "FORK2-FINAL-TECHNICAL-SUMMARY.md",
    "CONDITIONAL-THEOREM-FINAL.md",
    "THEOREM-MODEL-CLASS-CLOSURE.md",
    "TJ-SECOND-ORDER-CLOSED-FORM.md",
]

sign = [
    "> **\u26a0\ufe0f 符号更正（第 106 轮，分叉 2；第 120 轮重发）**",
    "> 本文若出现 `m=\\ln\\frac{1-\\sigma_{(1)}/(2\\beta)}{1-\\sigma_{(2)}/(2\\beta)}`（`\\sigma_{(1)}\\ge\\sigma_{(2)}`），",
    "> 该式给出 `m<0`，**不可能**。正确形式是",
    "> $$m=\\ln\\frac{1-\\sigma_{(2)}/(2\\beta)}{1-\\sigma_{(1)}/(2\\beta)}+O(e^{-\\beta\\Delta'})$$",
    "> 或等价地 `m=-\\ln\\frac{1-\\sigma_{\\max}/(2\\beta)}{1-\\sigma_{\\min}/(2\\beta)}`",
    "> （关键：`T|_P=e^{\\beta v_1}(1-\\sigma/(2\\beta))` \u21d2 **`T` 的最大本征值对应**最小**的 `\\sigma`**）。",
    "> **结论（`m\\to0`）不变**；数值核验见 `docs/FORK2-FINAL-STATE-R67.md` 第 106 轮。",
]

banner = [
    "> **\u26a0\ufe0f 全库更正横幅（第 120 轮重发）**",
    "> 本文若出现下列任一论证，**均已撤回**，请以 `docs/THEOREM-MODEL-CLASS-CLOSURE.md` \u00a7113 为准：",
    ">",
    "> 1. **「`k=22/3\\notin\\mathbb Z` \u21d2 所需机制不可能」** \u2014\u2014 **已撤回**（第 111 轮）：该论证把 `n` 固定成 1；",
    ">    取 `n=3,\\ k=11h^\\vee=22` 得 `2\\cdot3\\cdot\\pi^2/22=2.6917102912=c_{\\rm req}`（**逐位相同**）。",
    "> 2. **sphaleron 行（`c_d=6.5797`）** \u2014\u2014 **已撤回**（第 112 轮）：`6.58<2\\pi^2=19.74` **违反 Bogomolny**。",
    "> 3. **`\\mathcal C=\\{0\\}\\cup\\{2n\\pi^2/k\\}` 的「k-free 更强版」** \u2014\u2014 **已撤回**（第 111 轮）。",
    ">",
    "> **仍成立的（`[T]`）**：`\\mathcal C_{\\rm phys}=\\{0\\}\\cup[2\\pi^2,\\infty)`，",
    "> `c_{\\rm req}=2.6917<2\\pi^2=19.739` \u21d2 `c_{\\rm req}\\notin\\mathcal C_{\\rm phys}`；**物理障碍是 `\\rho=S_{\\rm req}/S_{\\min}=3/22<1`。**",
    "> **\u26a0\ufe0f 限定**：Bogomolny 只排除 `Q\\ne0`。",
]

want_banner = {
    "FORK2-CLEAN-STATE.md": True,
    "FORK2-FINAL-TECHNICAL-SUMMARY.md": True,
    "CONDITIONAL-THEOREM-FINAL.md": False,
    "THEOREM-MODEL-CLASS-CLOSURE.md": True,
    "TJ-SECOND-ORDER-CLOSED-FORM.md": False,
}


def is_quote(line):
    return line.startswith(">")


def is_corrupt_start(line):
    return line.startswith("> **?? ") or line.startswith("> **??")


for f in files:
    rel = "docs/" + f
    src = subprocess.run(["git", "show", "%s:docs/%s" % (REV, f)],
                         capture_output=True, text=True, encoding="utf-8")
    if src.returncode != 0:
        print("GIT FAIL", f); continue
    lines = src.stdout.splitlines()

    # locate all corrupted quote-blocks (start at a '> **?? ' line, run while lines start with '>')
    blocks = []
    i = 0
    while i < len(lines):
        if is_corrupt_start(lines[i]):
            j = i
            while j < len(lines) and is_quote(lines[j]):
                j += 1
            blocks.append((i, j))
            i = j
        else:
            i += 1

    # replace from the END so earlier indices stay valid
    for (a, b) in reversed(blocks):
        if want_banner[f]:
            repl = list(sign) if len(blocks) > 1 and (a, b) == blocks[0] else list(banner)
        else:
            repl = list(sign)
        lines[a:b] = repl

    with io.open(rel, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("%-44s blocks=%d lines=%d" % (f, len(blocks), len(lines)))
