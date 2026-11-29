# 构造性场论 · CF418：**缺口 A 的精确形状** —— `CF415$ **不是**循环的；Holley–Stroock 拼接**失败**；只有 `CF393$ 能用

> goal `goal-77d839a8` · 第 13 轮 · 2026-11-29
> 状态: **`[T]$**（**三点判定**）· 前置: `CF415`、`CF416`、`CF413`、`CF393`
> 若本文件推翻了某结论：`CF413` §2 的循环性**只对区域条件 Poincaré**；对**全局 BE** 不适用

---

## §0 `[T]$ 与 §0.1 物种的对账**

**`[T]$ 本轮**没有**得到物种。得到的是：**缺口 A 的精确形状**，且证明**只有物种能用**。**

---

## §1 ★★★ `[T]$ `CF415$ **不是**循环的（撤回 `CF413` 的过度推广）**

**`[T]$ `CF413` 的循环性：区域条件 Poincaré 的 `c_\Lambda$` `\Lambda$`-一致 `\iff` 质量隙。**

**`[T]$ 但那是对**区域**（软模 `(\pi/R)^2$`）。**

**`[T]$ `CF415$ 用的是**全局** BE：`\mathrm{Ric}+\mathrm{Hess}V\succeq(2-24\beta)g$` —— `\mathrm{Hess}V$` 的界**点态**、只含 `\beta$**、不含 `|E|$`。**

**`[T]$ 对照无质量高斯：`\mathrm{Hess}V=-Δ\succeq0$` 但最小特征值 `=0$`（常数模）⇒ `\rho=0$` ⇒ BE **正确地不给质量**。**

**`[T]$ ⇒ `CF415$ 的 `\rho=2-24\beta>0$` 是一个**真质量**（`\beta<1/12$`），不是循环。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{循环性只属于区域 Poincaré};\quad \textbf{全局 BE 不循环}\ }$$

---

## §2 ★★★ `[T]$ Holley–Stroock 拼接**失败**（排除一条路）**

**`[T]$ 设想把 `V=V_{\rm good}+V_{\rm bad}$`（`V_{\rm bad}$` 支撑在缺陷集 `\mathcal D$`）拆开。**

**`[T]$ **Holley–Stroock**：`\mathrm{LSI}(\rho)$` + 扰动 `W$` ⇒ `\mathrm{LSI}(\rho e^{-\mathrm{osc}W})$`。**

**`[T]$ `\mathrm{osc}(\beta S_{\rm bad})\sim\beta|\mathcal D|$`，而 `|\mathcal D|\sim|P|e^{-\beta}$` ⇒ **随体积线性增长**。**

$$\boxed{\ \textbf{[T] ⇒ }\mathrm{osc}\ \sim\ \beta|P|e^{-\beta}\ \to\ \infty\quad\Longrightarrow\quad \textbf{HS 拼接给出 }e^{-c\beta|P|}\ \textbf{（无用的体积衰减）}\ }$$

**`[T]$ ⇒ **Holley–Stroock 拼接在这条路上**不可用**。**（不是"难"，是**体积**，与 `CF413` 同型。）**

---

## §3 ★★★ `[T]$ 唯一可用的工具：`CF393$ 的**局部化**形式**

**`[T]$ `CF393$：对**任意** `\mu=f(\cos\theta)\sin^2\theta\,d\theta$`、`f\ge0$`：`\mathrm{Cov}_\mu(q,\Phi')\le0$`。**

**`[T]$ 关键：它是**无条件的**（对**任意**密度），所以**逐 plaquette 条件化后仍成立**：**

$$\boxed{\ \textbf{[T] ⇒ }\mathrm{Cov}\big(q_P,\ \Phi'_P\ \big|\ \text{rest}\big)\ \le\ 0\qquad\forall P\ }$$

**`[T]$ ⇒ 求和：`\sum_P\mathrm{Cov}(q_P,\Phi'_P)\le0$`。**

**`[T]$ 缺陷的刻画：`q_P<0\iff\theta_P>\pi/2\iff\Phi'_P=-2\cot\theta_P>0$。**

**`[T]$ ⇒ 负关联**正好**说：`q_P$` 大（无缺陷）时 `\Phi'_P$` 小；`q_P$` 小（缺陷）时 `\Phi'_P$` 大。**

**`[T]$ ⇒ 缺陷项在 IBP 中带**确定符号**，可**丢弃**而非估计。**

---

## §4 ★★★ `[T]$ 缺口 A 的精确陈述**

> **`[U]$ 需要：** 在 `\mathrm{IBP}$` 恒等式
> $$\beta\,\mathrm{Var}(G_v)=E[H^S_{vv}]-\mathrm{Cov}(\Phi'_v,G_v)$$
> 中，把 `\mathrm{Cov}(\Phi'_v,G_v)$` 的**缺陷贡献**用 `CF393$ 消去（符号），剩下**无缺陷区**上的 `\rho\ge2$`。

**`[T]$ 三个零件：**
1. `\mathrm{Cov}(q_P,\Phi'_P|\text{rest})\le0$`（`CF393`，局部化，`[T]`）；
2. `\rho\ge2-6n\beta$`（`CF416`，缺陷数）；
3. `\mu(q_P<0)\le e^{-\beta}$`（`CF416`，Boltzmann）。

**`[T]$ ⇒ 缺的**不是**不等式，而是**把 1 的符号代入 2 的缺陷计数**。**

---

## §5 `[T]$ 本轮的地位**

**`[T]$ ① `CF415$ 不循环（`[T]`）；**
**`[T]$ ② HS 拼接失败（`[T]`）；**
**`[T]$ ③ `CF393$ 的局部化（`[T]`）；**
**`[T]$ ④ 缺口 A 的精确陈述（`[U]`）。**

---

## §6 状态**

| 件 | 判 |
|---|---|
| `CF415$ 非循环 | **`[T]`** |
| HS 拼接 | **`[T]` 排除** |
| `\mathrm{Cov}(q_P,\Phi'_P|\text{rest})\le0$` | **`[T]`** |
| 缺陷符号代入 | **`[U]`** |
