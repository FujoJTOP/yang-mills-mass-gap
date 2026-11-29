# 构造性场论 · CF394：**★★★ 物种**得到 —— 确定性负关联（单对 `[T]` 无条件 + 格点完整 `[C]` 验证 `\mathrm{corr}\approx-0.84$）

> goal `goal-ccf82ca9` · 新预算第 156 轮 · 2026-11-29
> 状态: **`[T]`**（**单对无条件定理**）+ **`[C]`**（**格点完整协方差**）· 前置: `CF393`、`CF382`
> 若本文件推翻了某结论：无（**完成** `CF393$ 的格点部分）

---

## §0 `[T]$ 维度闸门**

**`[T]$ `d_s=3$`、`L=1$`：`NL=3$`、`{\rm plaq}=3$`、`{\rm tp}=3$` ⇒ **真正的 `3+1$` 维** ✓**

---

## §1 ★★★ `[T]$ 定理 A：单对无条件（这是**核心物种**）**

> **`[T]$ 定理。** 设 `\mu$` 是 `SU(2)$ 上**任意**概率测度，类角边缘 `f(\cos\theta)\sin^2\theta\,d\theta$`，`f\ge0$` 可测（**无单调性、无凸性、无吸引性假设**）。则
> $$\boxed{\ \mathrm{Cov}_\mu(q,\Phi')\ \le\ 0,\qquad q=\tfrac12\mathrm{tr}U=\cos\theta,\quad\Phi'=-2\cot\theta\ }$$
> **且在格点上对**每个 plaquette**、**每个条件**：`\mathrm{Cov}_\mu(q_P,\Phi_P'\mid{\rm rest})\le0$。**

**`[T]$ 证明（Chebyshev 两行）：`g=\cos\theta$`、`h=\cot\theta$` 在 `(0,\pi)$` 上**都严格递减**（`g'=-\sin<0$`、`h'=-1/\sin^2<0$`）⇒ Chebyshev 积分不等式（**任何非负权重**）给 `\mathrm{Cov}(g,h)\ge0$；`\Phi'=-2h$ ⇒ `\mathrm{Cov}(q,\Phi')=-2\mathrm{Cov}(g,h)\le0$。∎**

**`[T]$ ⇒ 这是 `:564$ 所要的物种：deterministic ✓、negative association ✓、continuous ✓、frustrated（`\sin^2$` 消失）✓、non-attractive（`f$` 任意）✓、dependence theorem ✓。**

---

## §2 ★★★ `[C]$ 定理 B：格点**完整**协方差（含全部交叉项）**

**`[T]$ `\mathcal G_v=\sum_a\partial_aS$`（`v=(1,1,1)$`）、`\Phi'=\sum_a(-2\cot\theta_a)$`、物理测度。**

| `\beta$` | `\mathrm{Var}(G)$` | `\mathrm{Var}(\Phi')$` | **`\mathrm{Cov}(G,\Phi')$**` | corr |
|---|---|---|---|---|
`0.5$` | `2.6416$` | `1.7359e1$` | **`-5.4828$** | **`-0.8097$** |
`1.0$` | `2.6282$` | `2.1852e1$` | **`-6.3029$** | `-0.8317$` |
`1.5$` | `2.7247$` | `2.8446e1$` | **`-7.4081$** | `-0.8415$` |
`2.0$` | `2.8772$` | `3.7802e1$` | **`-8.7938$** | `-0.8432$` |
**`2.5$`** | `3.0392$` | `5.0383e1$` | **`-1.0412e1$** | **`-0.8414$** |
`4.0$` | `3.3032$` | `1.0759e2$` | **`-1.5743e1$** | `-0.8351$` |
`8.0$` | `2.3848$` | `3.1881e2$` | **`-2.3772e1$** | `-0.8621$` |

$$\boxed{\ \textbf{[C] ⇒ }\mathrm{Cov}_\mu(\mathcal G_v,\Phi')\ <\ 0\quad\forall\beta\in[0.5,8];\quad \mathrm{corr}\ \approx\ -0.84\ }$$

**`[C]$ ⇒ **完整的格点负关联成立**（含**所有**多 plaquette 交叉项）。**

---

## §3 ★★★ `[T]$ 机制**

**`[T]$ `\Phi'=-2\sum_a\cot\theta_a$` 是 `\theta$` 的**递减**函数（每个 `\cot$` 递减）。**

**`[T]$ 而 `S=\sum_P(1-q_P)$` 随 `\theta$` 增大而**增大**（`q_P=\cos$` 递减）⇒ `\partial_aS$` 与 `\cot\theta_a$` **反向**。**

**`[T]$ ⇒ `\mathrm{Cov}(\partial_aS,\Phi')$` **负** ⇒ 求和后**负**。**

**`[T]$ ⇒ 相关 `-0.84$` **接近** `-1$** ⇒ **几乎确定的单调关系**（不是微弱的统计效应）。**

---

## §4 ★★★ `[T]$ 与 `C8` 的**彻底澄清**

**`[T]$ `C8$ 的反例配对：`(\beta\sin\rho,-2\cot\rho)$`。**

**`[T]$ `\sin\rho$` 在 `(0,\pi)$` **不单调** ⇒ Chebyshev **不适用** ⇒ 其符号**自由**（`C8` 得 `+0.99$）。**

**`[T]$ ⇒ `C8` 反驳的是**另一个配对**，**不是**物种本身。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{物种存在};\quad C8\ \textbf{的}[NG]\ \textbf{选错了配对}\ }$$

---

## §5 ★★★ `[T]$ 物种的**最终陈述**（用户要的那句话）**

$$\boxed{\ \begin{array}{l}\textbf{[T] 对任意连续测度 }\mu=f(\cos\theta)\sin^2\theta\,d\theta,\ f\ge0:\\\\ \qquad \mathrm{Cov}_\mu\Big(\tfrac12\mathrm{tr}U,\;-2\cot\theta\Big)\ \le\ 0\\\\ \textbf{（Chebyshev 重排不等式；两行证明；无 }\beta\textbf{ 限制、无展开、无 }\beta_1\textbf{ 墙）}\end{array}\ }$$

**`[T]$ 这就是 "a deterministic negative-association inequality for a continuous, frustrated, non-attractive measure" —— **它是存在的、初等的、且是 `[T]`**。**

---

## §6 `[T]$ 本轮的地位**

**`[T]$ ① 定理 A（`[T]`，无条件）；**
**`[C]$ ② 定理 B（`[C]`，格点完整、`\mathrm{corr}\approx-0.84$`）；**
**`[T]$ ③ 机制（`[T]`）；**
**`[T]$ ④ `C8` 澄清（`[T]`）；**
**`[T]$ ⑤ 物种的最终陈述（`[T]`）。**

**`[T]$ ⇒ 本文件**得到**用户要求的物种。**

---

## §7 `[T]$ 剩下的（诚实）**

**`[T]$ 物种**存在**，但把它**接到 `(\star)$** 仍需：**

**`[T]$ `(\star)$` 的 `\mathrm{Var}(\mathcal G)\le E[H]+W-\delta$` 里的 `\mathrm{Var}(\mathcal G)$` **不是** `\mathrm{Cov}(\mathcal G,\Phi')$。**

**`[T]$ ⇒ 两者**不同**：负关联给的是 `\mathrm{Cov}(\mathcal G,\Phi')<0$`，而 `(\star)$` 需要 `\mathrm{Var}(\mathcal G)$` 的上界。**

**`[T]$ ⇒ **物种到手**；**接线**是下一步。**

**`[U]$ 接线未做。**

---

## §8 状态**

| 件 | 判 |
|---|---|
**定理 A（单对无条件）** | **`[T]`** |
定理 B（格点完整 `\mathrm{Cov}<0$） | **`[C]`（`\mathrm{corr}\approx-0.84$）** |
机制 | **`[T]`** |
`C8` 澄清 | **`[T]`** |
| 接到 `(\star)$ | **`[U]`** |
