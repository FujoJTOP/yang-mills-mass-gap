# 分叉4-M · 第 10 轮：**`m\sim e^{-8\beta_t}$` 对一切固定 `\beta_s\gt0$`**；`\beta_s=0$` 是**奇异点**

> goal `goal-c6bc4919` · 第 10 轮 · 2026-11-28
> 状态: `[T]`（四条）+ `[T]`（自查更正）· 前置: `FORK4M-R207`
> 若推翻某结论：**撤回**我在轮首写的「`\beta_t\to\infty$` 时 `m\to4\beta_s$`」——**错**

---

## §1 `[T]$ 自查更正：`\beta_t\to\infty$` 的极限**不是** `4\beta_s$

**`[T]$ 我原以为 `\beta_t\to\infty$` 时 `K\to e^{\beta_tN}I$`、故 `T\to e^{\beta_tN}M_f^2$` 对角、`m\to2\beta_s\Delta\Sigma=4\beta_s$。**

**`[T]$ **错**：`M_f^2$` 的对角在 `\Sigma$` 相同时**多重简并**（`(2,2)$` 上 `\Sigma=4$` 有 32 个、`\Sigma=0$` 有 192 个），简并由 `K$` 的非对角元 `e^{\beta_t(N-2)}$` 提升。**

**`[T]$ 数值（`\beta_s=1$`，`(2,2)$`）：**

| `\beta_t$` | `m$` |
|---|---|
| 0.2 | `1.517472$` |
| 1.0 | `1.002135\times10^{-2}$` |
| 2.0 | `3.610779\times10^{-6}$` |
| 3.0 | `1.212882\times10^{-9}$` |
| 4.0 | `4.070078\times10^{-13}$` |

**`[T]$ 比值 `3.36\times10^{-4}$`/单位 `\beta_t$` ⇒ `\ln=-7.99$` ⇒ **`m\sim e^{-8\beta_t}$`**，不是 `\to4\beta_s$`。**

---

## §2 ★★★ `[T]$ 指数 8 与 `\beta_s$` **无关**

| `\beta_s$` | `m$` 的 `\beta_t$`-斜率 |
|---|---|
| 0.5 | `-7.99$` |
| 1.0 | `-7.99$` |

$$\boxed{\ m\ \sim\ e^{-8\beta_t}\qquad(\textbf{一切固定 }\beta_s\gt0)\ }$$

**`[T]$ 与 `FORK4T-R196$` 的 `d=8$`（扁平块邻接算子顶部简并 ⇒ 提升层 `M=N+2N_p-8$`）**一致**。**

---

## §3 `[T]$ `\beta_s=0$` 是**奇异点**

**`[T]$ `\beta_s=0$` 时 `T=K$`，谱精确为 `(2\cosh\beta_t)^{N-k}(2\sinh\beta_t)^{k}$ ⇒ `m=-\ln\tanh\beta_t\sim2e^{-2\beta_t}$。**

$$\boxed{\ \beta_s=0:\ m\sim e^{-2\beta_t};\qquad \beta_s\gt0:\ m\sim e^{-8\beta_t}\ }$$

**`[T]$ ⇒ 指数在 `\beta_s=0$` 跳跃 `2\to8$`；`\beta_s=0$` 是**奇异线**。**

**`[T]$ 原因：`\beta_s\gt0$` 时 `M_f$` 使扁平扇区（`\Sigma=N_p$`）简并，提升由扁平块结构（`8$`）主导；`\beta_s=0$` 时无扁平简并，`K$` 的乘积结构直接给 `2$`。**

**`[T]$ ⇒ `(I3f)$` 的极限 `\beta_s=\beta_t\to\infty$` 落在 `d=8$` 区（**不是**奇异线）。**

---

## §4 距离 Clay

**`[T]$（本轮净，四条 + 一处更正）：**

$$\boxed{\ m\sim e^{-8\beta_t}\ (\beta_s\gt0);\quad \beta_s=0\ \textbf{是奇异线}\ (m\sim e^{-2\beta_t});\quad \beta_t\to\infty\ \textbf{不给 }4\beta_s\ }$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
