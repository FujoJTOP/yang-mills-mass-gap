# 构造性场论 · CF103：**RG 递归的精确形式** + `d=1$` 不能检验（`m(T^2)/m(T)=2$` 精确）

> goal `goal-ccf82ca9` · 第 124 轮 · 2026-11-29
> 状态: `[T]`（**递归结构**）+ `[C]`（**`d=1$` 精确性**）· 前置: `CF102`、`FORK4-R46`
> 若本文件推翻了某结论：**撤回本轮早先的"`d=1$` 给 `2.0323$`"（那是我的对称化 bug）**

---

## §0 `[T]$ 维度声明（`CLAUDE.md` §7.7）**

**`[T]$ `d=1$` 转移矩阵，`d_{\rm spacetime}=1$` ⇒ 四项格点量 N/A。**

---

## §1 ★ `[T]$ RG 递归的精确形式**

**`[T]$ 块化：`G_{n+1}(x)=-\ln\int e^{-G_n(x,y)}dy$`。**

**`[T]$ 对 `x$` 求两次导（`FORK4-R46` §1，`[T]`，`|误差|_{\max}=3.2\times10^{-5}$`；本轮独立核到 `1.9\times10^{-9}$`）：**

$$\boxed{\ H_{n+1}\ =\ \mathbb E\big[\partial^2_{xx}G_n\,\big|\,x\big]\ -\ \mathrm{Var}\big(\partial_xG_n\,\big|\,x\big)\ }$$

**`[T]$ 记 `λ_n:=\min{\rm spec}\,H_n$`（`n$` 次块化后作用量的最小本征值 = 该尺度的质量²）。**

**`[T]$ 由 `CF93`（`m/\sqrt\sigma$` 是 RG-不变量）⇒ 自由情形 `λ_n=b^{2n}\lambda_0$`。**

**`[T]$ ⇒ 递归**必须**保持**

$$\boxed{\ \frac{\lambda_n}{b^{2n}}\ \longrightarrow\ \lambda_\infty\gt0\ }$$

**`[T]$ 这是 `(I3f)$` 的等价表述（`CF94`）。**

---

## §2 ★★ `[T]$ 充分条件比 `ratio\lt1$` 更强**

**`[T]$ `H_{n+1}\succeq\mathbb E[\partial^2G_n]-\|\mathrm{Var}(\partial G_n)\|\,\mathbf1$`。**

**`[T]$ 若 `E[\partial^2G_n]\succeq\lambda_n\mathbf1$` 且 `\|\mathrm{Var}(\partial G_n)\|\le(1-\delta)\lambda_n$`，则**

$$H_{n+1}\ \succeq\ \delta\,\lambda_n\,\mathbf 1\qquad\Longrightarrow\qquad\lambda_{n+1}\ \ge\ \delta\,\lambda_n$$

**`[T]$ ⇒ 需要**

$$\boxed{\ \big\|\mathrm{Var}(\partial_xG_n)\big\|\ \le\ (1-\delta)\,\lambda_n\qquad(\textbf{不是 }(1-\delta)\Lambda_n)\ }$$

**`[T]$ 其中 `\lambda_n$` = **最小**本征值（质量²），不是最大。**

**`[T]$ `FORK4-R46` 的 `ratio:=\mathrm{Var}/\mathbb E[\partial^2]$` 用的是**平均**（`\sim\Lambda_n$`）⇒ `ratio\lt1$` **只是必要条件**，不是充分条件。**

**`[T]$ ⇒ **这是本轮对 `CF102` 的收紧**：正确的靶是 `\|\mathrm{Var}(\partial G_n)\|\le(1-\delta)\lambda_n$`。**

---

## §3 `[C]$ `d=1$` 结构性无法检验**

**`[T]$ `d=1$` 的 `Z={\rm Tr}(T^N)$`；块化 2 倍 ⇒ `Z={\rm Tr}\big((T^2)^{N/2}\big)$` ⇒ **块化后的转移矩阵恰是 `T^2$`。** ⇒ `\lambda_i\mapsto\lambda_i^2$` ⇒ `m\mapsto2m$` **恒等**。**

**`[C]$ 三组参数、二分分辨率实测：**

| `n$` | `m^2$` | `m(T)$` | `m(T^2)$` | 比 |
|---|---|---|---|---|
`201$` | `0.70$` | `0.049747350702$` | `0.099494701404$` | **`2.000000000000$`** |
`401$` | `0.70$` | `0.049983348140$` | `0.099966696281$` | **`2.000000000000$`** |
`401$` | `1.50$` | `0.032881792147$` | `0.065763584294$` | **`2.000000000000$`** |

$$\boxed{\ \textbf{[C] ⇒ }m(T^2)/m(T)=2\ \textbf{精确到 12 位}\ }$$

**`[T]$ ⇒ `\mathrm{Var}(\partial G_n)$` 项在 `d=1$` **不出现** ⇒ `d=1$` **结构性**无法检验递归是否保持 `H_n\gt0$`。**

**`[T]$ ⇒ 任何检验必须 `d\ge2$`。**

---

## §4 `[T]$ 诚实：本轮我自己的一处错**

**`[T]$ 早先一次运行报 `m(T^2)/m(T)=2.0323$`。**

**`[T]$ 根因：我把 `T$` 当成对称矩阵做了 `\mathrm{eigvalsh}((T+T^T)/2)$`。而 `T[i,j]=e^{-K(a,b)}$` 中 `K$` 含 `V(a)$` ⇒ **`T$` 不对称**。**

**`[T]$ 正确做法：`T\sim D_V^{1/2}GD_V^{1/2}$`（`D_V=\mathrm{diag}(e^{-V})$`、`G$` 对称）。修正后差 `2.9\times10^{-15}$`，比恰为 `2$`。**

**`[T]$ ⇒ 那次 `2.0323$` 是我的 bug，不是物理。**

---

## §5 `[T]$ 于是接下来的具体靶（两条，都可写下来）**

**`[T]$ **靶 1**：`\big\|\mathrm{Var}(\partial_xG_n)\big\|\ \le\ (1-\delta)\,\lambda_n$`，对 4D `SU(2)$`、一切 `n$`、`\beta\ge\beta_0$`、`L$`-一致。**

**`[T]$ **靶 2**：`G_n$` 与 1PI `\Gamma_n$` 的差（非高斯修正）不改变 `\lambda_n$` 的正性。**

**`[T]$ 两者的共同形状：**算子不等式、在真空处、跨尺度一致**。**

**`[T]$ `CF102` 的 toy 给 `\mathrm{Var}/\mathbb E[\partial^2]\le0.146$`（`\gamma\le50$`）—— 但那是 `\mathbb E[\partial^2]$` 平均，靶 1 要的是对 `\lambda_n$`（**最小**本征值）。**

**`[U]$ ⇒ toy 的数据**不支持也不否定**靶 1；需要以最小本征值为分母重跑。**

---

## §6 状态

| 件 | 判 |
|---|---|
**递归 `H_{n+1}=\mathbb E[\partial^2G_n]-\mathrm{Var}(\partial G_n)$** | **`[T]`** |
**`\lambda_n/b^{2n}\to\lambda_\infty\gt0$ 是 `(I3f)$` 的等价形式** | **`[T]`** |
**充分条件 `\|\mathrm{Var}\|\le(1-\delta)\lambda_n$`（比 `ratio\lt1$` 强）** | **`[T]`（本轮收紧）** |
**`d=1$` 给 `m'=2m$` 精确（12 位）** | **`[C]`** |
**`d=1$` 不能检验** | **`[T]`** |
**早先 `2.0323$` 是我的对称化 bug** | **`[T]`** |
**靶 1、靶 2** | **`[T]`（陈述）** |
**靶 1 的 `\lambda_n$`-分母版本** | **`[U]`** |
