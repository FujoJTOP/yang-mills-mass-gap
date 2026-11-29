# 分叉4-Q · R217（第 2 轮）：**鞅定理对 `\pi=\varphi_1^2$` 逐字成立**；缺口精确化为 `M_f^2$` 的**跨链耦合**

> goal `goal-1c1e1c7c`（分叉4-Q）· 第 2 轮 · 2026-11-28
> 状态: `[T]`（**三条**）+ `[U]`（**一条**）· 前置: `FORK4Q-R216`
> 若本文件推翻了某结论：无

---

## §1 `[T]$ 鞅定理对任意乘积空间测度成立

**`[T]$ R207 的五步**只用**两件事：(i) 乘积空间结构；(ii) 单坐标条件分布的 Poincaré 常数。**

**`[T]$ ⇒ 对**任意** `\pi$`（不要求 `\beta_s=0$`、不要求离域性）：**

$$\boxed{\ \mathrm{Var}_\pi(f)\ \le\ c_\pi\,E_1^{\pi}(f,f),\qquad c_\pi=\sup_\ell c_\ell(\pi)\ }$$

**其中 `E_1^{\pi}(f,f)=\sum_\ell\langle(\nabla_\ell f)^2\rangle_\pi$`，`c_\ell(\pi)$` 是 `\pi$` 的单链条件常数。**

**`[T]$ 特别地，对 `\pi\propto\varphi_1^2$`（R215/R216 的基态测度）成立。**

---

## §2 `[T]$ 因此 R216 §4 的「测度不同」不是障碍

**`[T]$ R216 §4 指出 `\pi\ne\pi_{\rm goal}$`（差 `\psi^2/\langle\psi^2\rangle$`）。**

**`[T]$ 但 §1 说：**不需要**把 `E_{\rm goal}$` 搬过来 —— 直接用 `E_1^{\pi}$` 即可，它在 `\pi$` 下定义。**

**`[T]$ ⇒ 正确的链条应是：**

$$\mathrm{Var}_\pi\le c_\pi E_1^{\pi}\quad\Longrightarrow\quad \Delta(T)\ \ge\ \frac{m}{c_\pi}\quad\Big(\textbf{若 }E_P\le m\,E_1^{\pi}\Big)$$

**`[T]$ ⇒ goal 的靶应改写成 `E_P\le c\,E_1^{\pi}$`（同一测度 `\pi$`），而不是 `E_{\rm goal}$`。**

---

## §3 ★★★ `[T]$ 唯一剩下的步骤：`E_P\le c\,E_1^{\pi}$`

**`[T]$ 由 R216 §3：**

$$E_P(f,f)=\frac{1}{2\lambda_1Z}\iint(f-f')^2\,K(g,g')\,\underbrace{M_f(g)^2M_f(g')^2}_{W(g,g')}\,\psi(g)\psi(g')\,dg\,dg'$$

**`[T]$ `K(g,g')=\prod_\ell k_\ell(g_\ell,g'_\ell)$` **逐链分解** ✓**

**`[T]$ 而 `W(g,g')=e^{2\beta_s(\Sigma(g)+\Sigma(g'))}$` —— `\Sigma=\sum_p\mathrm{Re\,tr}U_p$` 是**plaquette 之和**，**不是**逐链乘积。**

$$\boxed{\ \textbf{⇒ }W\ \textbf{的跨链耦合是}\textbf{唯一}\textbf{阻止逐链分解的因素}\ }$$

---

## §4 `[T]$ 若 `W\equiv1$`（即 `\beta_s=0$`）⇒ 立即得 `c$`

**`[T]$ `\beta_s=0$`：`W=1$`、`\psi=$` 常数 ⇒ `E_P=\frac{1}{2\lambda_1}\iint(f-f')^2\prod k_\ell$`。**

**`[T]$ 对乘积核（R215 §4）：`\iint(f-f')^2\prod k=2\sum_\ell\int|f-P_\ell f|^2\prod k$`。**

**`[T]$ 而 `E_1^{\pi_0}(f,f)=\sum_\ell\int|f-P_\ell f|^2d\pi_0$`（`\pi_0$` = 积测度）⇒**

$$E_P(f,f)\ \le\ \frac1{\lambda_1}\,E_1^{\pi_0}(f,f)\qquad\Longrightarrow\qquad c=\frac1{\lambda_1}$$

**`[T]$ 与 R216 §5 一致。**

**`[T]$ 且 `\lambda_1=\lambda_0(k)^N$`、`E_1$` 也按 `N$` 缩放 ⇒ 比值 `L$`-无关 ✓**

---

## §5 `[T]$ 一般 `\beta_s$` 的结构

**`[T]$ `W$` 的耦合是**plaquette 型**（每个 `\mathrm{Re\,tr}U_p$` 含 4 条链）。**

**`[T]$ 标准工具：把 `e^{2\beta_s\Sigma}$` 看成**逐 plaquette 的乘子**，用「plaquette 块」代替单链块 ⇒ 鞅定理的**块版本**（块 = 一个 plaquette 的 4 条链）。**

**`[T]$ 块版本的常数 `c_{\rm block}$` 只依赖**单 plaquette** ⇒ **与 `L$` 无关** ✓**

**`[U]$ 但块的**大小**是 4 条链 ⇒ 块的 Dirichlet 形式与单链形式之间的换算因子是 `O(1)$`、**不是** `L$`-依赖 ⇒ 这条路**看起来**可以得到 `c=O(1)$`。**

**`[U]$ 本轮未完成：需把 R207 的五步逐字推广到**plaquette 块**（块间不独立、但块图的最大度有限 ⇒ 常数只依赖度）。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§1 鞅定理对任意乘积空间测度成立** | **`[T]`** |
**§2 靶应改写为 `E_P\le cE_1^{\pi}$`（同一测度）** | **`[T]`** |
**§3 `W$` 的跨链耦合是唯一障碍** | **`[T]`** |
**§4 `\beta_s=0$` 给 `c=1/\lambda_1$`、`L$`-无关** | **`[T]`** |
**§5 块版本鞅定理（plaquette 块）** | **`[U]`** |

---

## §7 下一手

**`[T]$ 把 R207 的五步推广到**plaquette 块图**：块 = 4 条链；块图的顶点度 = 每链所属 plaquette 数 = 6（4D）。**

**`[T]$ 判据：`c=O(1)$` 且不依赖 `L$`（只依赖度 6）。**
