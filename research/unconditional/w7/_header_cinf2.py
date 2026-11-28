# -*- coding: utf-8 -*-
import io

path = "docs/PROOF-C-INFINITY-EXACT.md"

header = """> **⚠️⚠️ 状态头（第 118 轮，分叉 2，必读）**
>
> **本文的 §3.5（Step ⑤）已撤回（第 93 轮）**：`g(a)=1/\\sin^2 a-1/a^2` 在 `(\\pi/2,\\pi]` 上**不是**负的，
> 而是在 `a\\to\\pi` 时**发散** ⇒ 界 `f\\le\\tfrac14 g(\\|x\\|)` 在那里 vacuous。
> （反例：`g(2.0)=+0.9595`、`g(3.0)=+50.103`，由分叉 3 给出、本分叉复核。）
>
> **因此本文 §3.5 及依赖它的「`\\|x\\|\\gt\\pi/2` 不贡献」结论**作废**。**
>
> **当前 `C_\\infty=\\tfrac14-\\tfrac1{\\pi^2}` 的证明是三段覆盖（全 `[T]`）：**
>
> | 段 | 界 | 出处 |
> |---|---|---|
> | `S\\in[0,1]` | `f\\le\\tfrac14 G(S)\\le\\tfrac14 G(1)` | 本文 §3.1–§3.4 + 第 88 轮不等式 |
> | `S\\in[1,2]` | `f\\le\\tfrac14 G_2(S)\\le\\tfrac14 G_2(1)` | **`FORK3-R44` / `FORK3-R45`**（`h` 的凸性 + `AB\\le1`） |
> | `S\\in[2,4]` | `f\\le\\tfrac1{4S}\\le\\tfrac18\\lt\\tfrac14-\\tfrac1{\\pi^2}` | 一行 |
>
> **⇒ 结论 `C_\\infty=\\tfrac14-\\tfrac1{\\pi^2}` 是 `[T]`；但权威出处应是**
> **`docs/FORK3-R44-CLOSE-S-GAP.md`、`docs/FORK3-R45-THEOREM-COMPLETE.md`、`docs/REDUCTION-TO-ONE-VARIABLE.md`**
> **（本分叉的一维化 + 独立数值交叉），不是本文**（本文只提供 §3.1–§3.4 与独立验证）。
>
> **另：本文 §3.1–§3.4（顶点引理 `S\\ge\\sin^2\\|x\\|`、`g` 在 `(0,\\pi/2]` 严格增）仍 `[T]`。**

---

"""

with io.open(path, encoding="utf-8") as f:
    lines = f.readlines()

# find the original heading line (first line starting with "# ")
start = None
for i, ln in enumerate(lines):
    if ln.startswith("# "):
        start = i
        break

if start is None:
    raise SystemExit("ERROR: original heading not found")

with io.open(path, "w", encoding="utf-8") as f:
    f.write(header)
    f.writelines(lines[start:])

print("stripped %d corrupted header lines; original heading was at index %d" % (start, start))
print("new total lines:", len(io.open(path, encoding="utf-8").readlines()))
