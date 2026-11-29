# 构造性场论 · CF231：**Schur 界恒空** —— 新工具：`T_\varepsilon$` 的 Hilbert–Schmidt 上界

> goal `goal-ccf82ca9` · 第 253 轮 · 2026-11-29
> 状态: `[NG]`（**Schur/变分双侧界恒空**）+ **`[T]`**（**HS 新工具**）· 前置: `CF230`、`CF193`、`CF200`
> 若本文件推翻了某结论：`CF230` §4 的 "`m\ge\ln\frac{R(f)}{\sup_U\int T}$>"**恒为空**（右端 `\le0$`）

---

## §0 `[T]$ 维度闸门**

**`[T]$ 抽象算子论证 + `k=2$`（`d_s=2$`、`L=1$`）的 3 维实现。**

---

## §1 ★★ `[NG]$ Schur 界恒空（证明）**

**`[T]$ `T$` 是正核 ⇒ `\|T\|_{2\to2}\le\sqrt{\|T\|_{1\to\infty}\|T\|_{\infty\to1}}$`（Schur 检验）。**

**`[T]$ 对称正核：`\|T\|_{1\to\infty}=\sup_U\int T[U,V]dV$`。**

**`[T]$ 而 `\lambda_0\le\|T\|\le\sup_U\int T[U,V]dV$`（因为 `\int T[U,V]dV$` 是 `T$` 作用于 `1$` 的值）。**

**`[T]$ 且 `R(f)\le\|T\|$`（Rayleigh 商的变分性质）。**

$$\boxed{\ \textbf{[NG] ⇒ }R(f)\ \le\ \|T\|\ \le\ \sup_U\!\int T\ \Longrightarrow\ \ln\frac{R(f)}{\sup_U\!\int T}\ \le\ 0\ }$$

**`[NG]$ ⇒ `CF230` §4 的界**恒为空**（对任何试验函数）。**

**`[T]$ 根因：`\mu_\varepsilon\le\|T\|$` 是**平凡**的；要 `m>0$` 必须证明 `\mu_\varepsilon$` **严格**小于 `\lambda_0$`，而 Schur 给不出。**

---

## §2 ★★ `[T]$ 新工具：`T_\varepsilon$ 的 HS 上界**

**`[T]$ 由 `CF193`/`CF200`：`T_\varepsilon=\frac12(T-DT)$`，`D$` 是中心变换。**

**`[T]$ `D$` 是**规范变换** ⇒ `T[DU,DV]=T[U,V]$` ⇒ `(DT)[U,V]=T[DU,V]$`。**

**`[T]$ ⇒ `T_\varepsilon[U,V]=\frac12\big(T[U,V]-T[DU,V]\big)$。**

**`[T]$ ⇒ Hilbert–Schmidt 范数：**

$$\boxed{\ \textbf{[T] ⇒ }\|T_\varepsilon\|_{HS}^2=\frac14\int\!\!\int\big(T[U,V]-T[DU,V]\big)^2dUdV\ }$$

**`[T]$ `\|T_\varepsilon\|_{2\to2}\le\|T_\varepsilon\|_{HS}$` ⇒**

$$\boxed{\ \textbf{[T] ⇒ }m=-\ln\frac{\mu_\varepsilon}{\lambda_0}\ \ge\ \ln\frac{R(f)}{\|T_\varepsilon\|_{HS}}\ }$$

**`[T]$ 分子：Rayleigh 下界（`R(f)\le\lambda_0$`），MC 可算。**

**`[T]$ 分母：`\frac14$` 乘 `(T[U,V]-T[DU,V])^2$` 的二重积分，**MC 可算**（无网格）。**

**`[T]$ ⇒ 该界**非空**当 `\|T_\varepsilon\|_{HS}<\lambda_0$`，即 `\beta$` 大时。**

---

## §3 `[T]$ 与 `CF230` 的对比**

| 界 | 分子 | 分母 | 是否恒空 |
|---|---|---|---|
`CF230` 的 Schur | `R(f)$ | `\sup\int T$` | **恒空** |
**本节 HS** | `R(f)$ | **`\|T_\varepsilon\|_{HS}$** | **非空（当 `\beta$` 大）** |

**`[T]$ 关键差别：`\|T_\varepsilon\|_{HS}$` **不是** `T$` 的范数上界，而是**奇部**的上界；它利用了 `T[U,V]-T[DU,V]$` 的抵消。**

**`[T]$ ⇒ `D$` 把 `U\to DU$` 时 `T$` 的变化越小 ⇒ 奇部越小 ⇒ `m$` 越大。这正是 `CF193` 的确定性机制。**

---

## §4 `[T]$ 诚实：`\|T_\varepsilon\|_{HS}$` 的可算性与紧度`

**`[T]$ `T[U,V]=M_f(U)K[U,V]M_f(V)$`，故**

$$T[U,V]-T[DU,V]=M_f(U)M_f(V)\big(K[U,V]-K[DU,V]\big)$$

**（因 `M_f(DU)=M_f(U)$`，`CF221` §4）**

**`[T]$ ⇒ `\|T_\varepsilon\|_{HS}^2=\frac14\int\!\!\int M_f(U)^2M_f(V)^2\big(K[U,V]-K[DU,V]\big)^2$`。**

**`[T]$ ⇒ 这是 `2(3k-3)$` 维积分，MC 可算。**

**`[T]$ 紧度：`\|T_\varepsilon\|_{HS}\ge\|T_\varepsilon\|_{2\to2}$`，比通常大 `\sqrt{\text{rank}}$` 倍 ⇒ 对高维核**很松**。**

**`[T]$ ⇒ 该界仍可能空，但**不是恒空** —— 这是与 `CF230` 的本质区别。**

**`[U]$ 紧度未算。**

---

## §5 `[T]$ 本轮的地位**

**`[NG]$ ① Schur 界恒空（`[NG]`，含证明）；**
**`[T]$ ② `T_\varepsilon[U,V]=\frac12(T[U,V]-T[DU,V])$（`[T]`）；**
**`[T]$ ③ HS 界 `m\ge\ln(R(f)/\|T_\varepsilon\|_{HS})$`（`[T]`，**非恒空**）；**
**`[T]$ ④ `\|T_\varepsilon\|_{HS}^2$` 的显式（`[T]`，MC 可算）。**

**`[T]$ ⇒ 死路的出口：**用奇部的 HS 范数**代替全范数 —— 抵消由 `D$` 提供，正是确定性机制的定量化。**

---

## §6 `[T]$ 下一个具体靶**

**`[T]$ ① 在 `k=2$`（`L=1$`）上算 `\|T_\varepsilon\|_{HS}$` 与 `R(1)$`，检查是否 `\|T_\varepsilon\|_{HS}<\lambda_0^{(0)}$`。**

**`[T]$ ② 若成，`m\ge\ln(\text{比值})>0$` ⇒ **第一个严格的 `L=1$` 正下界**（不依赖网格）。**

**`[T]$ ③ 推到 `k=5$`、`k=17$` ⇒ `L$`-一致性。**

**`[U]$ ①②③ 未做。**

---

## §7 状态**

| 件 | 判 |
|---|---|
Schur 界恒空 | **`[NG]`（含证明）** |
`T_\varepsilon=\frac12(T-DT)$` | **`[T]`** |
HS 界（非恒空） | **`[T]`（新工具）** |
`\|T_\varepsilon\|_{HS}^2$` 显式 | **`[T]`** |
紧度与数值 | **`[U]`（下一靶）** |
