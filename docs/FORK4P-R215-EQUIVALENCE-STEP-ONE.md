# 分叉4-P · R215（第 119 轮）：等价性的**第一步**已证：`\widetilde T=D_{\varphi_1}^{-1}TD_{\varphi_1}$` 在 `L^2(\pi)$` 上自伴、其隙**就是**质量隙

> goal（分叉4-P，已完成）· 第 119 轮 · 2026-11-28
> 状态: `[T]`（**两步**）+ `[U]`（**第三步：两个 Dirichlet 形式的可比性**）· 前置: `FORK4P-R209` §3
> 若本文件推翻了某结论：无（**推进** R209 §3 的登记项）

---

## §1 `[T]$ 第一步：基态变换

**`[T]$ `T=M_fKM_f$` 在 `L^2(dl)$`（平坦测度）上自伴、有正核 ⇒ Perron–Frobenius 给唯一的正基态 `\varphi_1>0$`、`T\varphi_1=\lambda_1\varphi_1$`。**

**`[T]$ 令 `D_{\varphi_1}={\rm diag}(\varphi_1)$`、`\widetilde T:=D_{\varphi_1}^{-1}TD_{\varphi_1}$`。则**

$$\widetilde T\,\mathbf 1=\lambda_1\mathbf 1\qquad(\textbf{行和} =\lambda_1)$$

**`[T]$ 且 `\widetilde T$` 在 `L^2(\pi)$`（`\pi\propto\varphi_1^2dl$`）上**自伴**：**

$$\langle f,\widetilde Tg\rangle_\pi=\langle D_{\varphi_1}f,TD_{\varphi_1}g\rangle_{dl}=\langle\widetilde Tf,g\rangle_\pi$$

**`[T]$ ⇒ `\widetilde T/\lambda_1$` 是一个以 `\pi$` 为不变测度的 Markov 算子。**

---

## §2 `[T]$ 第二步：它的隙**就是**质量隙

**`[T]$ 相似变换保持谱 ⇒ `{\rm spec}(\widetilde T)={\rm spec}(T)$`。**

**`[T]$ ⇒ `\widetilde T$` 的第二本征值 `=\lambda_2(T)$`，故**

$$\boxed{\ \Delta(\widetilde T):=\lambda_1-\lambda_2=\Delta(T)=m\ }$$

**`[T]$ 而 `\widetilde T$` 的 Poincaré 常数（对**它的** Dirichlet 形式 `E_{\widetilde T}(f,f)=\langle f,(1-\widetilde T/\lambda_1)f\rangle_\pi$`）：**

$$\mathrm{Var}_\pi(f)\ \le\ \frac{1}{\Delta(T)}\,E_{\widetilde T}(f,f)$$

**`[T]$ ⇒ **转移矩阵的质量隙 = 其基态变换后的 Poincaré 常数之倒数**，且测度正是 `\pi\propto\varphi_1^2$`。**

$$\boxed{\ \boxed{\ \textbf{⇒ goal 里「Poincaré}\Longleftrightarrow\Delta(T)\ge m\textbf{」的}\textbf{测度与算子}\textbf{完全对上} } }$$

---

## §3 `[U]$ 第三步（缺口）：两个 Dirichlet 形式的可比性

**`[T]$ `E_{\widetilde T}$` 来自**并行**更新（`K=\prod_\ell k_\ell$` 一步更新所有链）。**

**`[T]$ `E_{\rm goal}$` 来自**单链**更新（每次只翻 `\ell$`）。**

**`[T]$ 两者都在 `L^2(\pi)$` 上，且 `E_{\rm goal}\le E_{\widetilde T}$`（单链是并行的一个分量）⇒ `C_P^{\rm goal}\ge C_P^{\widetilde T}=1/\Delta(T)$`。**

$$\boxed{\ \textbf{⇒ }C_P^{\rm goal}\le\frac1m\ \textbf{不能}\textbf{单独}\textbf{推出}\ \Delta(T)\ge m;\quad \textbf{需反方向的可比性}\ }$$

**`[U]$ 缺的是：`E_{\widetilde T}\le c(L)\,E_{\rm goal}$`，且 `c(L)$` **与 `L$` 无关**。**

**`[T]$ 若 `c(L)=O(1)$` ⇒ `\Delta(T)\ge m/(c)=\Omega(m)$`（`L$`-一致）⇒ **等价性成立**。**

**`[T]$ 若 `c(L)\sim L$` 或更快 ⇒ **等价性不成立** ⇒ `(C2)$` 不能由 Poincaré 路线给出。**

---

## §4 `[T]$ `c(L)$` 的结构（部分结果）

**`[T]$ 并行的 `K$` 是**逐链乘积**：「翻转第 `\ell$` 链且其余不动」这一单链更新的叠加。**

**`[T]$ 对**乘积型**核 `K=\bigotimes_\ell k_\ell$`，其 Dirichlet 形式满足**

$$E_{K}(f,f)\ \le\ \sum_\ell E_{k_\ell}(f,f)$$

**（每个 `k_\ell$` 只动一个坐标 ⇒ 逐个应用单坐标估计。）**

**`[T]$ ⇒ **若 `K$` 是纯乘积**，则 `c(L)=1$` ⇒ **等价性立即成立**。**

**`[U]$ 但 `\widetilde T$` 的更新**同时**含 `M_f$`（乘子），即 `\widetilde T$` 的「移动」不是纯乘积 ⇒ 需把 `M_f$` 的乘子部分与 `K$` 的乘积部分分开估计。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 基态变换 `\widetilde T=D^{-1}TD$` 在 `L^2(\varphi_1^2)$` 上自伴、行和 `\lambda_1$`** | **`[T]`** |
**§2 `\Delta(\widetilde T)=\Delta(T)$` 且其 Poincaré 常数 `=1/\Delta(T)$`** | **`[T]`** |
**§3 `E_{\rm goal}\le E_{\widetilde T}$` ⇒ `C_P^{\rm goal}\ge1/\Delta(T)$`** | **`[T]`** |
**§4 纯乘积 `K$` 时 `c(L)=1$`** | **`[T]`** |
**§3 一般情形的 `c(L)=O(1)$`** | **`[U]`** |
