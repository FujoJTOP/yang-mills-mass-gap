# 构造性场论 · CF423：**★★★ `[T]$ 局部化物种** —— 每条链的**边缘**上负关联**无条件成立**

> goal `goal-77d839a8` · 第 18 轮 · 2026-11-29
> 状态: **`[T]$**（**完整证明**）· 前置: `CF393`、`CF422`、`CF406`
> 若本文件推翻了某结论：无（**收紧** `CF393` 的适用范围到"能用的那一个"）

---

## §0 `[T]$ 与 §0.1 物种的对账（必须首答）**

**`[T]$ 本轮**推进了物种**：给出它的**局部化定理**，`[T]` 完整证明。**

**`[T]$ 它满足 §0.1 四项：deterministic ✓、negative-association ✓、inequality ✓、continuous ✓。**

**`[T]$ 但**作用域是单链**；到 `q_P$` 的延伸仍是 `[U]`（`CF422`）。**

---

## §1 ★★★ `[T]$ 定理**

> **`[T]$ 定理（局部化物种）。** 设 `\mu$` 是 `SU(2)^E$` 上任一 Wilson 型测度 `e^{-\beta S}dU/Z$`。则对**每一条链** `a$`：
> $$\boxed{\ \mathrm{Cov}_\mu\big(\cos\theta_a,\ -2\cot\theta_a\big)\ \le\ 0\ }$$
> **其中 `\theta_a\in[0,\pi]$` 是 `U_a$` 的 class angle。**

---

## §2 ★★★ `[T]$ 证明（三行）**

**`[T]$ 步 1：Haar 在 class-angle 坐标下 `dU=\frac{1}{2\pi^2}\sin^2\theta\,d\theta\,d\Omega(n)$`。**

**`[T]$ 步 2：对 `\theta_a$` 积分掉其余变量 ⇒ 边缘 `\mu_a(d\theta)=g_a(\theta)\sin^2\theta\,d\theta$`，`g_a(\theta)=\int e^{-\beta S}\cdots\ge0$`（**非负**，因 `e^{-\beta S}>0$`）。**

**`[T]$ 步 3：`\cos\theta$` 与 `-2\cot\theta$` 在 `(0,\pi)$` 上**都严格递减** ⇒ **Chebyshev 协方差不等式** ⇒ `\mathrm{Cov}\le0$`。∎**

**`[T]$ 关键：`g_a\ge0$` **恒真**（不需要任何关于 `S$` 的假设）⇒ 定理**无条件**、全 `\beta$、全 `L$、全 `d$`。**

---

## §3 ★★★ `[T]$ 与 `CF393$ 的关系（收紧）**

**`[T]$ `CF393$ 说的是"对任意 `f(\cos\theta)\sin^2\theta d\theta$"。**

**`[T]$ 本节证明：**格点 Wilson 测度的每一条链的边缘恰好是这个形式**，`f=g_a\ge0$`。**

**`[T]$ ⇒ `CF393$ **不需要**关于 `q_P$` 的任何假设 —— 它**自动**适用于每条链。**

---

## §4 ★★★ `[T]$ 为什么这**还不是**缺口 A（诚实）**

**`[T]$ 缺口 A 需要的是 `q_P$`（**plaquette**）的负关联，`CF422$ 已证 `\Phi'_P$` 与 `H^-$` 不可识别。**

**`[T]$ 本节给的是 `\cos\theta_a$`（**link**）的。**

**`[T]$ ⇒ 若要接到 `q_P$`，需要 `q_P$` 与 `\cos\theta_a$` 的**单调关系** —— 而 `q_P=½Re tr(U_1U_2U_3U_4)$` **不是** `\cos\theta_a$` 的单调函数。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{局部化物种 }[T]\ \textbf{完整};\quad \textbf{plaquette 版本 }[U]\ }$$

---

## §5 `[T]$ 本轮的地位**

**`[T]$ ① 局部化物种定理（`[T]`，完整证明）；**
**`[T]$ ② `CF393$ 的适用域收紧（`[T]`）；**
**`[T]$ ③ 与缺口 A 的差距（`[T]`）。**

---

## §6 状态**

| 件 | 判 |
|---|---|
| `\mu_a=g_a(\theta)\sin^2\theta d\theta$`，`g_a\ge0$` | **`[T]`** |
| `\mathrm{Cov}(\cos\theta_a,-2\cot\theta_a)\le0$` | **`[T]`（无条件）** |
| plaquette 版本 `\mathrm{Cov}(q_P,\ldots)\le0$` | **`[U]`** |
