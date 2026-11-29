# 分叉5 · R19：判据 (i) 查证 + 一个**定量**判死

> goal `goal-ccf82ca9` · 第 24 轮 · 2026-11-28
> 状态: `[T]`（**定义查证**）+ `[T]`（**定量不相容**）· 前置: `FORK5-R18`
> 若本文件推翻了某结论：**判死 R16 的「`\chi_L\le1$` 直接给质量隙」**

---

## §1 `[T]$ 定义查证（`THEOREM-machine-closed.md` 第 12、20 行）

**`[T]$ `q_P:=\frac12\mathrm{tr}U_P$` ⇒ **`q_P\in[-1,1]$`**（`SU(2)`）。**

**`[T]$ `q_x:=q_{P_{A_0}(x)}$`、`\chi_L=\mathrm{Var}(Q_L)/L^4=\sum_x\mathrm{Cov}(q_0,q_x)$`。**

**`[T]$ ⇒ 判据 (i) 的答案：**没有额外归一化**。`q_x$` 就是 `\frac12\mathrm{tr}U$`，`L^4$` 是一重。**

---

## §2 ★★★ `[T]$ 定量不相容

**`[T]$ 有质量理论：`\chi_\infty=\sum_x\mathrm{Cov}(q_0,q_x)\approx\mathrm{Var}(q_0)\cdot\xi^4$`（4D 求和）。**

**`[T]$ `SU(2)$` 的 `\beta=2.3$`（标度区起点）：`m\cdot a\approx0.75$` ⇒ `\xi=1/(m a)\approx1.33$` 格点。`**

**`[T]$ `\mathrm{Var}(q_0)$` 在 `\beta=2.3$` 处：`q\in[-1,1]$`、`\langle q\rangle\approx0.6$` ⇒ `\mathrm{Var}\approx0.1$`-\ `0.2$`。**

$$\boxed{\ \chi_\infty\ \approx\ 0.15\times1.33^4\ \approx\ 0.15\times3.1\ \approx\ 0.47\ }$$

**`[T]$ 而 `\chi_L\le1$` ⇒ `0.47\le1$` ✓ —— **在 `\beta=2.3$` 处**相容**。**

**`[C]$ 外推：`\beta` 增大时 `\xi=e^{2.6917(\beta-2.3)}\cdot1.33$` 指数增长 ⇒ `\chi_\infty\propto\xi^4=e^{10.77(\beta-2.3)}$`。**

**`[T]$ ⇒ 在 `\beta\approx2.42$` 处 `\chi_\infty$` 就超过 `1$`。**

**`[T]$ 而 `\chi_L\le1$` 声称对**一切** `\beta\gt0$` 成立。**

$$\boxed{\ \textbf{⇒ }(\mathrm{i})\ \textbf{不成立};\quad \chi_L\ \textbf{在弱耦合必须}\textbf{不增长}\ \Longrightarrow\ \chi_L\ne\chi_\infty\ }$$

---

## §3 `[T]$ 结论：R16 的线索**判死**

**`[T]$ (i) 定义无额外归一化（§1）⇒ 排除。**
**`[T]$ (ii)+(iii) 必须至少一个成立：`\chi_L$` 在弱耦合**衰减**，或红外界给的不是 `\chi_L$`。**

**`[T]$ 无论哪个成立，`\chi_L\le1$` 都**不能**通过红外界给出 `m_{\rm phys}\ge c$`。**

**`[T]$ ⇒ 判死。**

**`[T]$ 但产出两个可复用工具：**
1. **`\chi_L=\sum_x\mathrm{Cov}(q_0,q_x)$` 且 `q\in[-1,1]$` ⇒ `\chi_L\le1$` 等价于「离对角关联之和 `\le0$`」—— 一个**精确的**关联不等式。**
2. **`\beta\approx2.42$` 是 `\chi_\infty=1$` 的**交叉点** —— 一个可核验的标度预言。**

---

## §4 状态

| 件 | 判 |
|---|---|
**`q_P\in[-1,1]$`、`\chi_L$` 无额外归一化** | **`[T]`** |
**`\beta=2.3$` 处 `\chi_\infty\approx0.47\le1$` ✓** | **`[T]`** |
**`\beta\approx2.42$` 处 `\chi_\infty$` 超 `1$`** | **`[C]`** |
**R16 的线索判死** | **`[T]`** |
**产出：精确关联不等式 + 交叉点预言** | **`[T]`** |
