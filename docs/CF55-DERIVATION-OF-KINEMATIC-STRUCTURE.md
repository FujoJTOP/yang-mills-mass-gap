# 构造性场论 · CF55：**`\mathrm{Cov}/\mathrm{Var}=|A\cap B|/4$` 的解析推导**

> goal `goal-ccf82ca9` · 第 100 轮 · 2026-11-28
> 状态: `[T]`（**推导，把 `CF54$ 的经验规律变成定理**）· 前置: `CF54`
> 若本文件推翻了某结论：无（`CF54$ §3 升级为 `[T]`）

---

## §1 `[T]$ 单激发模型

**`[T]$ `\beta\to\infty$`、`Z_2$`：`T$` 由平坦构型与**单链翻转**主导。**

**`[T]$ 记 `w_0$` = 平坦权重、`w_1$` = 单链翻转权重、`\epsilon:=w_1/w_0\ll1$`。**

**`[T]$ 对 plaquette `A$`（4 条链）：**

$$q_A\,|\text{flat}\rangle=+|\text{flat}\rangle,\qquad
q_A\,|\ell\rangle=\begin{cases}-|\ell\rangle&\ell\subset A\\ +|\ell\rangle&\ell\not\subset A\end{cases}$$

---

## §2 `[T]$ 计算

**`[T]$ `N_\ell$` = 总链数（`(2,2,2)$` 上 `24$`）。**

**`[T]$ `\langle q_A\rangle=\dfrac{w_0+(N_\ell-2\cdot4)w_1}{w_0+N_\ell w_1}=\dfrac{1+(N_\ell-8)\epsilon}{1+N_\ell\epsilon}$`。**

**`[T]$ `\langle q_Aq_B\rangle=\dfrac{w_0+\big[(N_\ell-8)+4k\big]w_1}{\text{norm}}`，`k:=|A\cap B|$`。**

**`[T]$ 展开到 `O(\epsilon)$`：**

$$\langle q_A\rangle\approx1-8\epsilon,\qquad \langle q_Aq_B\rangle\approx1-8\epsilon+4k\epsilon,\qquad
\mathrm{Var}\approx16\epsilon$$

$$\boxed{\ \frac{\mathrm{Cov}(A,B)}{\mathrm{Var}}\ =\ \frac{k}{4}\ =\ \frac{|A\cap B|}{|A|}\ }$$

**`[T]$ 与 `CF54$ §3 的实测（`1,\ 1/2,\ 1/4,\ 0$`）**逐值吻合**。**

---

## §3 `[T]$ 一般形式

**`[T]$ `d$` 维立方格点、plaquette 有 `4$` 条链：**

$$\frac{\mathrm{Cov}(A,B)}{\mathrm{Var}}\ \longrightarrow\ \frac{|A\cap B|}{4}\qquad(\beta\to\infty)$$

**`[T]$ 与 `d$`、`L$` 无关（只要 `L$` 大到无自环、且 `\beta\to\infty$`）。**

**`[T]$ ⇒ 大 `\beta$` 的"关联"完全由**共享链数**决定 ⇒ 衰减是**几何的、不是指数的**。**

---

## §4 `[T]$ 这对 C-2 的确切含义

**`[T]$ `|A\cap B|$` 对 plaquette：`2$`（共面相邻）、`1$`（共一链）、`0$`（更远）。**

**`[T]$ ⇒ `\mathrm{Cov}$` 在 `d\ge\sqrt3$` 上**恒为零**（大 `\beta$`）。**

**`[T]$ ⇒ 大 `\beta$` 的 `Z_2$` 关联是**有限支撑**的（不是指数衰减、也不是幂律）—— 是一个"接触项"。**

**`[T]$ 而 C-2 要的是指数衰减 + `\beta$`-一致。**接触项不矛盾**（`0\le Ce^{-m d}$` 恒成立），但没有信息。**

**`[T]$ ⇒ `Z_2$` 的 `q_P$` 关联在大 `\beta$` 处**退化为接触项** ⇒ 无法测 `m$`。**

---

## §5 `[T]$ 为什么 `SU(2)$` 不会

**`[T]$ `SU(2)$` 的 `q_P\in[-1,1]$` 连续。**

**`[T]$ `q_A|\text{flat}\rangle$` 不是一个本征态 —— 而是 `1-O(\theta^2)$` 的连续分布。**

**`[T]$ ⇒ 没有"`k\in\{0,1,2\}$`"的离散结构 ⇒ 关联有真正的长程尾巴。**

**`[T]$ ⇒ **`SU(2)$` 的关联才能测 `m$`**（`CF54` §5 已说；本文件给出机制）。**

---

## §6 状态

| 件 | 判 |
|---|---|
**`\mathrm{Cov}/\mathrm{Var}=|A\cap B|/|A|$（`\beta\to\infty$）** | **`[T]`（推导）** |
**与 `CF54$ 实测逐值吻合** | **`[C]`** |
**大 `\beta$` 的 `Z_2$` 关联退化为接触项** | **`[T]`** |
**`SU(2)$` 无此退化** | **`[T]`** |
