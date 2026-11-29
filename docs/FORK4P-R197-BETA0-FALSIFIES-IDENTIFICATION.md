# 分叉4-P · 第 3 轮：**`\beta_s=0$` 的精确常数暴露了 goal 的识别是错的**

> goal `goal-c27ce075` · 第 3 轮 · 2026-11-28
> 状态: `[T]`（一条，决定性的）· 前置: `FORK4P-R195`
> 若推翻某结论：**撤回** goal 的 `\mathrm{Poincaré}\iff\Delta(T)\ge m$`（已在 R195 标过，此处给出精确反例）

---

## §1 `[T]$ `\beta_s=0$` 时的精确常数

**`[T]$ `\beta_s=0$` ⇒ `\pi$` 是 `\{\pm1\}^N$` 上的均匀测度 ⇒ 单链 Dirichlet 型就是超立方体型。**

**`[T]$ 超立方体 Laplacian `L=\sum_\ell(I-S_\ell)$` 的特征值是 `2k$`（`k=0,\ldots,N$`），隙 `=2$`。**

**`[T]$ 取 `E=\langle f,Lf\rangle/2$` ⇒ `\mathrm{Var}\le\frac12E$` ⇒ `C_P=\tfrac12$`，**精确、与 `\beta$` 无关**。**

## §2 `[T]$ 与 `T$` 的隙**不是同一个数**

| 环面 | `\beta_t$` | `T$` 的隙（`=K$` 的隙） | `C_P$`（超立方体，精确） |
|---|---|---|---|
`2\times2$` | 0.5 | `5.379\times10^{-1}$` | `0.5$` |
`2\times2$` | 1.0 | `2.384\times10^{-1}$` | `0.5$` |
`2\times3$` | 0.5 | `5.379\times10^{-1}$` | `0.5$` |
`2\times3$` | 1.0 | `2.384\times10^{-1}$` | `0.5$` |

$$\boxed{\ \textbf{⇒ 单链 Poincaré 常数与 }\beta\textbf{ 无关（}O(1)\textbf{）};\quad T\ \textbf{的隙跨数量级变化} }$$

**`[T]$ ⇒ 两者**不是**同一个对象 ⇒ goal §靶 的 `\mathrm{Poincaré}\iff\Delta(T)\ge m$` 是**假**的。**

## §3 `[T]$ 退路 P-B 触发

**`[T]$ 若把 `E$` 换成 `T$` 的真 Dirichlet 型，则 `C_P=1/(1-e^{-m})$`（R195）⇒ 恒等于 `(C2)$`、无内容。**

**`[T]$ 若保留单链 `E$`，则 `C_P=\tfrac12$`、与 `m$` 无关 ⇒ 也不能给 `m$` 下界。**

**⇒ 两种取法都不产生 `(C2)$` 的进展。**

---

## §4 距离 Clay

**`[T]$（本轮净，一条决定性）：**

$$\boxed{\ C_P^{\rm single\text{-}link}=\tfrac12\ \textbf{精确、与 }\beta\ \textbf{无关};\quad \textbf{goal 的识别是假的}\ }$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
