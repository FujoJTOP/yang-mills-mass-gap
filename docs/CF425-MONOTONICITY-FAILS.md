# 构造性场论 · CF425：**★★★ 单调性失效定理** —— `q_P$` 在 link class angle 上**不单调**，Chebyshev 在任何层面都不适用

> goal `goal-77d839a8` · 第 20 轮 · 2026-11-29
> 状态: **`[T]$** · 前置: `CF424`、`CF393`、`CF394`
> 若本文件推翻了某结论：`CF418` §3 与 `CF423` §4 的"局部化物种"路线**关闭**

---

## §0 `[T]$ 与 §0.1 物种的对账**

**`[T]$ 本轮**没有**推进物种 —— 本轮**证明 Chebyshev 路线在任何层面都不适用**。**

---

## §1 ★★★ `[T]$ 条件化后仍失效**

**`[T]$ 固定其余所有链（`U_{E\setminus\{a\}}$`）。此时 `U_a$` 的条件律 `\propto e^{u\cdot A}dU$`（`A$` 固定）。**

**`[T]$ 对任一 `P\ni a$`：`q_P=\frac12\mathrm{Re\,tr}(U_aM)=\,u\cdot m$`（`m$` 固定）⇒ **线性**。**

**`[T]$ 在 class-angle 坐标 `u=(\cos\theta,\ \sin\theta\,n)$`：**

$$\boxed{\ \textbf{[T] ⇒ }q_P\ =\ m_0\cos\theta_a\ +\ |m_\perp|\sin\theta_a\cos\phi\ }$$

**`[T]$ ⇒ `q_P$` 作为 `\theta_a$` 的函数**不单调**（`\sin\theta$` 项）。**

**`[T]$ ⇒ **Chebyshev 不适用**（`CF424` §1 要求 `h$` 单调）。**

---

## §2 ★★★ `[T]$ S³ 上没有乘积序**

**`[T]$ Chebyshev/FKG 的根源是**乘积序**（componentwise）。**

**`[T]$ `SU(2)\cong S^3$` **不是**格序空间：不存在与群结构相容的乘积序。**

**`[T]$ ⇒ 在 `SU(2)$` 上**没有** FKG，**没有** Chebyshev，**没有** Harris 不等式。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{格点上的负关联 (CF394) 是**非 FKG 现象**，Chebyshev 原理上给不出它}\ }$$

---

## §3 ★★★ `[T]$ 这解释了 `CF393$–`CF423$ 的全部失败**

**`[T]$ `CF393$ 之所以"两行可得"，正是因为**退化到 1D**（同一个 `\theta$`）—— 那时有全序。**

**`[T]$ 一旦涉及两个不同的随机变量族（`CF394` 的 `G_v$` vs `\Phi'$`），全序消失 ⇒ Chebyshev 退出。**

**`[T]$ ⇒ `CF423$ §4 的"从 link 到 plaquette 的延伸"**不可能**用 Chebyshev 完成。**

---

## §4 ★★★ `[T]$ 因此 A1 需要的是**别的工具**

**`[T]$ 可用的 `[T]` 工具（非 Chebyshev）：**
1. **Haar 的 `\sin^2\theta$` 坐标公式**（`CF423` §2）；
2. **IBP**（`CF395`/`CF396`）；
3. **`\mathrm{Hess}V$` 的精确分解**（`CF421`）；
4. **`S^3$ 的 `\mathrm{Ric}=2$`**（`CF415`）。

**`[T]$ ⇒ A1 的形状：用 IBP 把 `\mathrm{Cov}(G_v,\Phi')$` 转成 `E[\partial] - \beta\mathrm{Cov}(\partial S,G_v)$`，再用 `CF421` 的精确分解控制 `\partial S$`。**

**`[U]$ 未做。**

---

## §5 状态**

| 件 | 判 |
|---|---|
| `q_P$` 在 `\theta_a$` 上不单调 | **`[T]`** |
| `SU(2)$` 无乘积序 | **`[T]`** |
| Chebyshev 路线 | **`[T]` 关闭** |
| A1 的 IBP 形状 | **`[U]`** |
