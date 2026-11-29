# 构造性场论 · CF75：**C-2 的陈述必须用 `m_{\rm phys}$`，不是 `m_{\rm lattice}$`**

> goal `goal-ccf82ca9` · 第 95 轮 · 2026-11-29
> 状态: `[T]`（**目标陈述的更正**）· 前置: `CF74`、`FORK5-CF7`
> 若本文件推翻了某结论：**更正目标 §1 C-2 的陈述（格点单位的 `m$` 不可能 `\beta$`-一致）**

---

## §1 `[T]$ 问题的陈述

**`[T]$ 目标 §1 C-2 写：「存在与 `L,\beta$` 无关的 `C,m\gt0$`：`|\langle q_xq_y\rangle-\langle q_x\rangle\langle q_y\rangle|\le Ce^{-m|x-y|}$`」。**

**`[T]$ 这里的 `|x-y|$` 是**格点距离** ⇒ 衰减率是 `m_{\rm lattice}$`。**

**`[T]$ 而 `m_{\rm lattice}=m_{\rm phys}\cdot a$`（`a$` = 格点间距）。**

**`[T]$ 渐近自由（`[T]`，微扰）：`a(\beta)=\Lambda^{-1}e^{-\beta/(8b_0)}(1+O(1/\beta))$`。**

**`[T]$ 若 `m_{\rm phys}$` 有限，则 `m_{\rm lattice}\sim e^{-\beta/(8b_0)}\to0$。**

$$\boxed{\ \textbf{⇒ 不存在与 }\beta\textbf{ 无关的 }m\gt0\textbf{ 使格点关联以 }e^{-m|x-y|}\textbf{ 衰减}\ }$$

**`[T]$ ⇒ C-2 **按字面**是假命题。**

---

## §2 `[T]$ 正确的陈述

**`[T]$ 设物理距离 `r:=|x-y|\,a$`。则**

$$\big|\langle q_xq_y\rangle-\langle q_x\rangle\langle q_y\rangle\big|\ \le\ C\,e^{-m_{\rm phys}\,|x-y|\,a}\ =\ C\,e^{-(m_{\rm lattice})|x-y|}$$

**`[T]$ ⇒ 正确的 `\beta$`-一致陈述是：**

$$\boxed{\ m_{\rm phys}:=\frac{m_{\rm lattice}}{a}\ \ge\ m_0\ \gt\ 0\qquad(L,\beta\ \text{无关})\ }$$

**`[T]$ 即 `m_{\rm lattice}(\beta)\ge m_0\,a(\beta)=m_0\Lambda^{-1}e^{-\beta/(8b_0)}$。**

**`[T]$ 等价地：`\liminf_{\beta\to\infty}\big(m_{\rm lattice}(\beta)\,e^{+\beta/(8b_0)}\big)\gt0$。**

**`[T]$ 这正是 `(I3f)$` 的 `c=1/(8b_0)=2.6917$`。**

---

## §3 `[T]$ 这把 `CF65$ 的方向性结论重新解释

**`[T]$ `CF65$ 说「正幂资产只给 `m$` 的上界」。**

**`[T]$ 现在看清：那个 `m$` 是 `m_{\rm lattice}$`。**

**`[T]$ 而**上界** `m_{\rm lattice}\le$` 某值**完全无害**（它本来就 `\to0$`）。**

**`[T]$ 无害不等于有用 —— 我们要的是**下界**。**

**`[T]$ ⇒ `CF65$ 的结论仍对，但它的"上界"不是矛盾，是**方向不对**。**

---

## §4 `[T]$ 这也解释了 `CF14$–`CF16$ 的"矛盾"

**`[T]$ `CF14$ 担心 `\chi_L\le1$` 会强制 `m_{\rm lattice}\ge0.62$`。**

**`[T]$ 而 `m_{\rm lattice}\sim e^{-2.69\beta}$` —— 确实矛盾。**

**`[T]$ 矛盾的解释：`\chi_L\approx\mathrm{Var}\cdot\xi_{\rm lat}^4$` 是错的（`CF17$），因为 `\xi_{\rm lat}=1/m_{\rm lattice}$` 极大而 `\chi_L$` 有界。**

**`[T]$ ⇒ 关联在格点上**不**以 `e^{-m_{\rm lattice}r}$` 的简单形式铺开 —— 它被 `q_P$` 的反关联抵消（`CF70$ 的运动学结构）。**

**`[T]$ ⇒ 这与 `\chi_L\le1$` 一致。**

---

## §5 `[T]$ 对 `CF69$–`CF74$ 的影响

**`[T]$ `CF69$ 的 `m\ge2c_{k_*}^2/\chi_L$` 里的 `m$` 是 `m_{\rm lattice}$`。**

**`[T]$ ⇒ 它是 `m_{\rm lattice}$` 的下界。**

**`[T]$ 而我们要的是 `m_{\rm lattice}\ge m_0a$` —— 一个**弱得多**的要求（右边 `\to0$`）。**

**`[T]$ ⇒ `CF69$ 的界**可能有用**！只需 `2c_{k_*}^2/\chi_L\ge m_0a$。**

**`[T]$ 即 `c_{k_*}^2\ge m_0a\chi_L/2$`。**

**`[C]$ `CF74$ 的预言：`c_{k_*}^2\lesssim5.6\times10^{-5}$`（`\beta=2.5$`），而 `m_0a\chi_L/2$` 在 `m_0=O(1)$` 时是 `\sim1.2\times10^{-3}\cdot0.09/2=5.4\times10^{-5}$` —— **恰好同阶**！**

$$\boxed{\ \textbf{[C] ⇒ }CF69\ \textbf{的界在数值上**几乎取等**};\quad \textbf{不是 vacuous，是 tight}\ }$$

---

## §6 `[T]$ 撤回 `CF71$ 的 vacuity 判定

**`[T]$ `CF71$ 说 `m\ge2c_{k_*}^2/\chi_L$` 是同义反复（份额 `\to0$`）。**

**`[T]$ 但它判定的是 `m_{\rm lattice}$` 的界"不能给正下界"。**

**`[T]$ 而 C-2 要的**不是** `m_{\rm lattice}$` 的正下界，是 `m_{\rm lattice}/a$` 的正下界。**

**`[T]$ ⇒ `CF71$ 的判定建立在错误的目标陈述上。**

**`[T]$ ⇒ **撤回 `CF71$ §2–§4**。**

**`[T]$ `CF69$ 的界**恢复为候选工具**。**

---

## §7 状态

| 件 | 判 |
|---|---|
**格点单位的 `m$` 不可能 `\beta$`-一致（渐近自由）** | **`[T]`** |
**正确陈述：`m_{\rm lattice}/a\ge m_0$** | **`[T]`** |
**`CF71$ 的 vacuity 判定** | **`[T]` 撤回** |
**`CF69$ 的界恢复为候选** | **`[T]`** |
**`c_{k_*}^2\ge m_0a\chi_L/2$** | **`[U]`（新靶）** |
