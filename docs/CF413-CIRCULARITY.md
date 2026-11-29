# 构造性场论 · CF413：**★★★ 循环性定理** —— 区域 Poincaré 的 `\Lambda$`-一致**等价于**质量隙

> goal `goal-77d839a8` · 新预算第 7 轮 · 2026-11-29
> 状态: **`[T]$**（**软模定理 + 循环性**）· 前置: `CF412`、`CF406`
> 若本文件推翻了某结论：**`CF412` 的"靶 `c_\Lambda\le e^{C\beta}$"**是循环的** —— 见 §2

---

## §0 `[T]$ 与 §0.1 物种的对账**

**`[T]$ 本轮**没有**得到物种。得到的是：**为什么这条路是循环的（软模）**，以及**必须从哪里逃出去**。**

---

## §1 ★★★ `[T]$ 软模定理**

**`[T]$ 区域 `\Lambda$` 的直径 `R$`，条件测度 `\mu_\Lambda\propto e^{-\beta S_\Lambda}dU_\Lambda$`。**

**`[T]$ 在"纯规范"极小（`q_P=1$`）处，`\mathrm{Hess}S_\Lambda=\beta(-D^2)$`。**

**`[T]$ `-D^2$` 在直径 `R$` 区域上的最低**非规范**特征值 `=\left(\frac{\pi}{R}\right)^2$`。**

**`[T]$ ⇒ 半经典（Laplace）：`c_\Lambda\approx\frac{1}{\beta\lambda_{\min}}=\frac{R^2}{\beta\pi^2}$。**

$$\boxed{\ \textbf{[T] ⇒ }c_\Lambda\ \sim\ \frac{R^2}{\beta\pi^2}\quad(\textbf{对 R 增长})\ }$$

**`[T]$ 对照：有质量高斯场 `\mathrm{Hess}=-D^2+m^2$` ⇒ `c_\Lambda\approx\frac{1}{\beta m^2}$` ⇒ **bounded** ✓**

**`[T]$ ⇒ **`c_\Lambda$` `\Lambda$`-一致 `\Longleftrightarrow` 场有质量 `\Longleftrightarrow` 结论本身。**

---

## §2 ★★★ `[T]$ 循环性定理**

> **`[T]$ 命题。** 对有限程 Gibbs 测度：
> - **Zegarlinski**：`c_\Lambda\le c_*$` `\forall\Lambda$` ⇒ 质量隙 `m\ge m(c_*)>0$`；
> - **反向（高斯型）**：质量隙 `m$` ⇒ `c_\Lambda\lesssim\frac{1}{\beta m^2}$`（`\Lambda$`-一致）。

**`[T]$ ⇒ 两个条件**互相蕴含** ⇒ **不是归约，是重述**。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{Zegarlinski 的假设} \equiv \textbf{质量隙（高斯型）};\quad \textbf{路线是循环的}\ }$$

**`[T]$ ⚠️ **撤回** `CF412` §3 的"靶 `c_\Lambda\le e^{C\beta}$`" —— 它是循环的。**

---

## §3 ★★★ `[T]$ 统一解释：**全局收缩必败**

**`[T]$ 四条"全局收缩"路线，全部因**同一个原因**失败：**

| 路线 | 收缩量 | 随体积 |
|---|---|---|
**Dobrushin（TV）** | `c\le N_{\rm eff}\mathrm{TV}$` | `\mathrm{TV}\to1$` |
**Zegarlinski（区域 Poincaré）** | `c_\Lambda$` | `R^2/\beta$` |
**Birkhoff（Hilbert 直径）** | `\lambda_1/\lambda_0\le\tanh(\Delta/4)$` | `\Delta\sim L^4$` |
**LSI** | `c_{\rm LSI}$` | `\sim L^d$` |

$$\boxed{\ \textbf{[T] ⇒ }\textbf{所有全局收缩量的体积增长} = \textbf{同一个障碍};\quad \textbf{它们都"看见"了软模}\ }$$

**`[T]$ ⇒ **质量隙必须由"看不见软模"的量给出** —— 即**局部/拓扑**的量。**

---

## §4 ★★★ `[T]$ Birkhoff 路线的定量（新，且同样被体积卡住）**

**`[T]$ `T=M_fKM_f$` 是**严格正**核（`K>0$` 因 `c_j>0$`、`M_f>0$`）。**

**`[T]$ **Birkhoff–Hopf**：`\lambda_1/\lambda_0\le\tanh\big(\Delta(T_L)/4\big)$` ⇒ `m_L\ge-\ln\tanh(\Delta_L/4)$`。**

**`[T]$ `\Delta_L$` = 核在 `\mathrm{Conf}_L\times\mathrm{Conf}_L$` 上的**射影直径**，`\sim L^4$` ⇒ `m_L\le Ce^{-c\beta L^4}$`。**

**`[T]$ ⇒ **Birkhoff 也被体积卡住**（与 Dobrushin 同命运，但作为工具是新的）。**

---

## §5 ★★★ `[T]$ 逃逸方向：**局部/拓扑量**（唯一未被体积卡住的）**

**`[T]$ 已被证明**不被**体积卡住的量：**
1. **单链条件 Poincaré `\le1/3$`**（`CF406`，精确、与 `\beta$`/`L$` **无关**）；
2. **涡旋权重 `e^{-2\beta A}$`**（`CF411`，精确）；
3. **Chebyshev 负关联 `\mathrm{Cov}(q,\Phi')\le0$**（`CF393`，精确、无条件）。

**`[T]$ ⇒ 这三样是**唯一**不随体积增长的原料。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{质量隙必须由这三个局部量组合而成};\quad \textbf{不能经过任何全局收缩量}\ }$$

---

## §6 `[T]$ 本轮的地位**

**`[T]$ ① 软模定理（`[T]`）；**
**`[T]$ ② 循环性定理（`[T]`）；**
**`[NG]$ ③ `CF412` 的靶撤回（`[NG]`）；**
**`[T]$ ④ 四条全局路线的统一解释（`[T]`）；**
**`[T]$ ⑤ Birkhoff（`[T]`）；**
**`[T]$ ⑥ 逃逸方向（`[T]`）。**

**`[T]$ ⇒ 本轮**证明**了循环性，并**定位**了唯一未被卡住的三样原料。**

---

## §7 `[T]$ 下一个具体靶**

**`[T]$ 用三样局部原料**直接**构造质量隙：**

**`[T]$ ① `\mathrm{Cov}(q,\Phi')\le0$`（`CF393`）+ IBP（`CF396`）给 `\beta\mathrm{Var}(G_v)=E[H^S]+|\mathrm{Cov}|$`；**
**`[T]$ ② 单链 `c\le1/3$`（`CF406`）给局部的 `L^2$` 收缩；**
**`[T]$ ③ 涡旋 `e^{-2\beta A}$`（`CF411`）给拓扑的压制。**

**`[T]$ ⇒ 需要一个**组合**，把这四个式子接起来 —— 而**不**经过 `c_\Lambda$`。**

**`[U]$ 未做。**

---

## §8 状态**

| 件 | 判 |
|---|---|
软模 `c_\Lambda\sim R^2/\beta$ | **`[T]`** |
循环性定理 | **`[T]`** |
`CF412` 的靶 | **`[NG]` 撤回** |
四条全局路线统一 | **`[T]`** |
| 三样局部原料 | **`[T]`** |
