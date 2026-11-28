# 分叉3 · 第 86 轮：**⚠️ 更正 R71 §4** —— `(G)$` 不能弱化到 `\lvert c_n\rvert\le K^{n}(n!)^{\sigma}\ (\sigma\gt1)$`

> **⚠️ 状态：已撤回。** 本文 §1 的「`\sigma\gt1$` 时 `S_\sigma(N)\to\infty$`」是**截断点取错**（用 `N=1/u$` 而非最优的 `n_*=u^{-1/\sigma}$`）的假象。正确结论：任意 `\sigma\gt0$` 都有 `a^{2}c_{\rm dyn}=O(a^{2}(\ln)^{1/\sigma})\to0$`。见 `FORK3-R75-CORRECT-R72.md`。（感谢分叉 2 的更正 `b4a1cc8`。）


> goal `goal-b6167876-5205-414e-8bfa-8c7aec1e6b92` · 第 6 轮（goal 内）· 2026-11-28
> 状态: `[T]$`（更正） · 前置: `FORK3-R71-ROUTE-B.md`
> **撤回** `FORK3-R71` §4 的「`\sigma\gt0$` 任意均可」断言，依据 §1

---

## §1 R71 §4 的错

**R71 §4 声称：`\lvert c_n\rvert\le K^{n}(n!)^{\sigma}$（`\forall\sigma\gt0$`）⇒ `\lvert\Phi\rvert$` 有界。**

**⚠️ 错。取 `u=1/N$`、看 `n=N$` 项：**

$$\frac{(N!)^{\sigma}}{N^{N}}\ \sim\ \frac{\big(\sqrt{2\pi N}(N/e)^{N}\big)^{\sigma}}{N^{N}}\ =\ N^{N(\sigma-1)}e^{-\sigma N}\cdot(2\pi N)^{\sigma/2}$$

$$\ln\ =\ N\big[(\sigma-1)\ln N-\sigma\big]+O(\ln N)$$

**⇒ `\to0$` 当且仅当 `(\sigma-1)\ln N\lt\sigma$ 对所有大 `N$` —— 即 `\sigma\le1$`。**

$$\boxed{\ \sigma\gt1\ \Longrightarrow\ N^{N(\sigma-1)}e^{-\sigma N}\ \to\ \infty\ \Longrightarrow\ S_\sigma(N)\ \to\ \infty }$$

---

## §2 数值确认（`[T]$`）

| `N$` | `\sigma=1.0$` | `\sigma=1.1$` | `\sigma=1.5$` | `\sigma=2.0$` |
|---|---|---|---|---|
`5$` | `1.4048$` | `1.45791$` | `2.03948$` | `7.1776$` |
`20$` | `1.05596$` | `1.05657$` | `48.0274$` | `5.94\times10^{10}$` |
`100$` | `1.01021$` | `1.01022$` | `1.00\times10^{37}$` | `8.80\times10^{115}$` |
`200$` | `1.00505$` | `1.00505$` | `1.48\times10^{102}$` | `3.89\times10^{289}$` |

**⇒ `\sigma=1$` 有界（`\to1$`）；`\sigma\gt1$` 发散。**

**⚠️ `\sigma=1.1$` 在 `N\le200$` 看起来还有界 —— 但那只是**慢发散**；渐近式 `N^{0.1\ln N}$` 会最终压过 `e^{-1.1N}$`。**

---

## §3 正确的陈述

$$\boxed{\ \textbf{(G) 是紧的}:\quad \lvert c_n\rvert\le K^{n}n!\ \ (\sigma=1)\ \Longrightarrow\ \lvert\Phi\rvert\le2.9269\ }$$

$$\boxed{\ \lvert c_n\rvert\le K^{n}(n!)^{\sigma}\ (\sigma\gt1)\ \Longrightarrow\ \textbf{估计失效（不能推出有界）} }$$

**⇒ (G) 的 `n!$` 阶**不能放松**。**

**★ 但可以**加权**放松：`\lvert c_n\rvert\le K^{n}n!\,M^{n}$`（任何 `M$`）—— 取 `u=KMg^{2}$` 即可，结论不变 ✓**

**⇒ 可放松的是**常数**（`K\to KM$`），不是**阶数**。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 `\sigma\gt1$` ⇒ `S_\sigma\to\infty$** | **`[T]$`** |
**§2 数值（`N=5..200$`、四个 `\sigma$`）** | **`[T]$`** |
**§3 (G) 的 `n!$` 阶不能放松** | **`[T]$`** |
**§3 常数可放松（`K\to KM$`）** | **`[T]$`** |
**§3 定理（给定 (G)）：`a^{2}c_{\rm dyn}=O(a^{2})$** | **`[T]$`（R70）** |

---

## §5 更正台账（分叉3 累计 **30** 条）

| 轮 | 更正 |
|---|---|
**…（R1–R67 共 29 条）…** |
**`R71$`** | **撤回 R71 §4 的「`(G)$` 可弱化到 `(n!)^{\sigma}\ (\forall\sigma\gt0)$`」：`\sigma\gt1$` 时 `S_\sigma(N)\to\infty$`；(G) 的 `n!$` 阶是紧的** |

---

## §6 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \sigma\gt1\ \Longrightarrow\ S_\sigma(N)\to\infty\qquad(\textbf{数值}: N=200\textbf{ 时 }1.48\times10^{102})}$$

**⇒ (G) 的形式**不能放松**；`n!$` 是紧的阶。**
**⇒ 定理仍是：`\lvert c_n\rvert\le K^{n}n!\ \Longrightarrow\ a^{2}c_{\rm dyn}=O(a^{2})\to0$（`[T]$，R70）。**
**⇒ 唯一缺口仍是 (G) 的证明。**
