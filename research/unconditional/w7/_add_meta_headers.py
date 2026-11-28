# -*- coding: utf-8 -*-
"""Prepend the AGENTS.md 8.3 metadata header to my docs that lack it.
PREPEND only (no cutting) => no truncation risk."""
import io, os

GOAL = "goal-7ad12799-a8c4-4d44-b546-d93ef2f1a359"

# file -> (creation round, status summary)
meta = {
    "PROOF-C-INFINITY-EXACT.md": (89, "[T]（三段覆盖：本文 3.1-3.4 + FORK3-R44/R45 + 一行界）；Step 5 已撤回（第 93 轮）"),
    "SOURCE-QUALITY-CONTROL.md": (72, "[T]（检索执行 + 判据 + 审计）；结论：项目未被不实文献污染"),
    "OS-AXIOMS-TWO-CONVENTIONS.md": (71, "[T]（OS 两套约定 + (E0-prime) 线性增长 + A=33）"),
    "TJ-STRUCTURAL-FORM.md": (57, "[T]（c_j^(2)=s_j(s_j-2)/8 与 t_j ~ exp(-s_j/(2 beta-1))）"),
    "TJ-LOG-THIRD-ORDER.md": (58, "[T]（ln t_j 到 beta^-3 的闭式 + c_j^(2) 独立再推导）"),
    "TJ-THIRD-ORDER-CLOSED-FORM.md": (64, "[T]（t_j 的三阶闭式；数值反解不可靠已记录）"),
    "TJ-APPROXIMATION-REGIMES.md": (65, "[T]（三个近似式的精度分界 s_j ~ 2 beta）"),
    "FORK2-FINAL-STATE-R67.md": (67, "[T]（条件定理 + 装配 + 自有定理）；两输入 [U]"),
    "FORK2-CLEAN-STATE.md": (67, "[T]（同上；已被 FORK2-FINAL-STATE-R67 取代）"),
}

for f, (rnd, status) in meta.items():
    path = "docs/" + f
    if not os.path.exists(path):
        print("SKIP missing:", f); continue
    with io.open(path, encoding="utf-8") as fh:
        txt = fh.read()
    marker = "> goal `%s`" % GOAL
    if marker in txt[:800]:
        print("already has header:", f); continue
    head = (
        "> goal `%s` \u00b7 \u7b2c %d \u8f6e \u00b7 2026-11-28\n"
        "> \u72b6\u6001: %s \u00b7 \u524d\u7f6e: \u89c1\u6587\u672c\u5185\u5f15\u7528\n"
        "> \u82e5\u672c\u6587\u4ef6\u63a8\u7ffb\u4e86\u67d0\u7ed3\u8bba\uff1a\u89c1\u672c\u6587\u672b\u5c3e\u7684\u66f4\u6b63\u5757\u4e0e `docs/FORK-COORDINATION.md`\n\n---\n\n"
    ) % (GOAL, rnd, status)
    with io.open(path, "w", encoding="utf-8") as fh:
        fh.write(head + txt)
    print("prepended header:", f)
print("done")
