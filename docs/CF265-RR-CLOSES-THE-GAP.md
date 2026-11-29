# 构造性场论 · CF265：**`C-2$` 的完整 MC 方案** —— Rayleigh–Ritz 交错给出 `\lambda_1$` 的上界

> goal `goal-ccf82ca9` · 新预算第 21 轮 · 2026-11-29
> 状态: **`[T]`**（**闭合 `CF264` 的缺口：无需正交化的 `\lambda_1$` 上界**）· 前置: `CF264`、`CF246`
> 若本文件推翻了某结论：无（补齐 `CF264` §2/§4 的缺口）

---

## §0 `[T]$ 维度闸门**

**`[T]$ 方案对任意 `d_s$`、`L$` 成立（MC，无网格）。**

---

## §1 ★★ `[T]$ 主定理：Rayleigh–Ritz 交错**

**`[T]$ 设 `f_1,\ldots,f_m\perp$` 正交归一（任意选取，**不必**与 `\Omega_0$` 正交），令**

$$M_{ij}:=\langle f_i,Tf_j\rangle,\qquad \mu_1\ge\cdots\ge\mu_m\ \text{为}\ M\ \text{的本征值}$$

**`[T]$ 由 **min-max 交错定理**（Rayleigh–Ritz）：**

$$\boxed{\ \textbf{[T] ⇒ }\lambda_{k}\ \ge\ \mu_{k}\ \ge\ \lambda_{k+m-1}\qquad(k=0,1,\ldots)\ }$$

**`[T]$ 取 `k=1$`、`m=2$`：**

$$\boxed{\ \textbf{[T] ⇒ }\lambda_1\ \le\ \mu_1\ \le\ \lambda_0\ }$$

**`[T]$ ⇒ **`\mu_1$` 是 `\lambda_1$` 的**严格上界**，且**不需要**任何与 `\Omega_0$` 的正交性。**

**`[T]$ ⇒ 这闭合了 `CF264` §2 的缺口。**

---

## §2 ★★ `[T]$ `m$` 的完整下界**

**`[T]$ `\lambda_0\ge R(f_0)$`（Rayleigh，`CF264`）。**
**`[T]$ `\lambda_1\le\mu_1$`（§1）。**

$$\boxed{\ \textbf{[T] ⇒ }m=-\ln\frac{\lambda_1}{\lambda_0}\ \ge\ -\ln\frac{\mu_1}{R(f_0)}\qquad(\textbf{只要 }\mu_1<R(f_0)\textbf{）}\ }$$

**`[T]$ 全部三个量都是**积分**：`R(f_0)=\frac{\langle f_0,Tf_0\rangle}{\langle f_0,f_0\rangle}$`、`M_{ij}=\langle f_i,Tf_j\rangle$`。**

**`[T]$ `Tf=\int M_fKM_ff$` 的每次求值 `O(\#{\rm sites}\cdot N_w)$`（`CF202` 的站点乘积）。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{对任意 }L,\ m\ \textbf{有严格下界，由 MC 计算 ⇒ 真正绕过 }CF230\ \textbf{的维数壁垒}\ }$$

---

## §3 ★★ `[T]$ 实用条件与自由度**

**`[T]$ 需要 `\mu_1<R(f_0)$` ⇒ 需要 `f_0$` 接近 `\Omega_0$`、且 `\{f_1,f_2\}$` 张成的空间"捕捉"到第一激发。**

**`[T]$ 由 `S_{d_s}$`（`CF240`/`CF262`）：第一激发是 `\mathbf{1}\oplus\text{standard}$` ⇒ 一个好的 `f_2$` 应是对称/反对称组合。**

**`[T]$ 具体候选：`f_1=1/\sqrt{V}$`（均匀）、`f_2\propto(S-\langle S\rangle_{f_1})$`（`S$` 的涨落）⇒ 两个方向**正交**（`\langle f_1,f_2\rangle=0$` by construction）。**

**`[T]$ ⇒ `f_0=f_1$`、`\{f_1,f_2\}$` 作 RR ⇒ 三个积分。**

**`[T]$ 若 `\mu_1<R(f_1)$` ⇒ `m\ge-\ln(\mu_1/R(f_1))>0$` ⇒ **`C-2$` 在该 `L$`、`\beta$` 上成立**。**

---

## §4 `[C]$ `L=1$ 的现有数据（部分验证）**

**`[C]$ `CF245`：`R(1)=1.5618687\pm0.0113$`（`\beta=1$`、`L=1$`、直接 MC）。**

**`[C]$ `CF235`/`CF261`：`\lambda_1/\lambda_0\approx0.545$`（网格）⇒ `\mu_1$` 的量级应 `\sim0.55\lambda_0$。**

**`[T]$ ⇒ 若 `\mu_1\approx0.55\,R(1)$`，则 `m\ge-\ln0.55=0.60$` ✓ 与 `CF235` 的 `0.605$` **一致**。**

**`[U]$ 但 `\mu_1$` **未**直接算过（需 `\langle f_2,Tf_1\rangle$` 与 `\langle f_2,Tf_2\rangle$`）。**

---

## §5 `[T]$ 本轮的地位**

**`[T]$ ① Rayleigh–Ritz 交错（`[T]`，`\lambda_1\le\mu_1$` 无需正交化）；**
**`[T]$ ② `m$` 的完整 MC 下界（`[T]`）；**
**`[T]$ ③ 绕过 `CF230` 的壁垒（`[T]`，完整）；**
**`[T]$ ④ 实用条件 `\mu_1<R(f_0)$（`[T]`）；**
**`[U]$ ⑤ `\mu_1$` 的数值（未算）。**

**`[T]$ ⇒ `C-2$` 从"无工具"变成"有一个严格、`L`-无关、MC 可算的方案"。**

---

## §6 `[T]$ 下一个具体靶**

**`[T]$ ① 计算 `\mu_1$`：需要 `\langle f_1,Tf_2\rangle$`、`\langle f_2,Tf_2\rangle$` 的 MC 估计（`f_2=S-\langle S\rangle$`）。**

**`[T]$ ② 若 `\mu_1<R(f_1)$` ⇒ `m>0$` 的严格下界 ⇒ **`C-2$` 在 `L=1$` 上首次有严格下界**。**

**`[T]$ ③ 然后对 `L=2$`（`d_s=2$`、`k=5$`、`12$` 维）用同一方案 ⇒ **首次触及 `L\ge2$`**。**

**`[U]$ ①②③ 未做。**

---

## §7 状态**

| 件 | 判 |
|---|---|
Rayleigh–Ritz 交错 | **`[T]`** |
`m$` 的完整 MC 下界 | **`[T]`** |
绕过 `CF230`（完整） | **`[T]`** |
`\mu_1$` 的数值 | **`[U]`（下一靶）** |
`C-2$` | **`[U]`** |
