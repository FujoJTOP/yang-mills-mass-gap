# 构造性场论 · CF290：**`C-2$` = **规范不变扇区**的 Poincaré 常数** —— 绕开"Poincaré 死路"

> goal `goal-ccf82ca9` · 新预算第 47 轮 · 2026-11-29
> 状态: **`[T]`**（**精确的谱表征 + 扇区细化**）· 前置: `CF289`、`CF246`
> 若本文件推翻了某结论：无（把 `C-2$` 重新表述；并解释为什么 §5 的"Poincaré 死路"**不**直接适用）

---

## §0 `[T]$ 维度闸门**

**`[T]$ 对任意 `d_s$`、`L<\infty$` 成立。**

---

## §1 ★★ `[T]$ 基态变换 ⇒ Poincaré 常数**

**`[T]$ 由 `CF289`：`\Omega_0>0$`（PF）。定义 `d\mu_0=\Omega_0^2\,dU$`（归一）与**

$$\widetilde T:=\Omega_0^{-1}\,T\,\Omega_0$$

**`[T]$ `\widetilde T$` 在 `L^2(\mu_0)$` 上是**随机算子**：`\widetilde T\mathbf 1=\lambda_0\mathbf 1$`（因 `T\Omega_0=\lambda_0\Omega_0$`）。**

**`[T]$ ⇒ `\widetilde T/\lambda_0$` 是 `\mu_0$` 的 Markov 转移算子。**

**`[T]$ ⇒ 其谱隙 `1-\lambda_1/\lambda_0$` **就是** `\mu_0$` 的 Poincaré 常数：**

$$\boxed{\ \textbf{[T] ⇒ }m=-\ln\frac{\lambda_1}{\lambda_0}\ \Longleftrightarrow\ \mathrm{Var}_{\mu_0}(f)\ \le\ \frac{1}{1-e^{-m}}\,\mathcal E(f)\ }$$

**其中 `\mathcal E$` 是 `\widetilde T$` 的 Dirichlet 形式。**

---

## §2 ★★★ `[T]$ 与"Poincaré 死路"的关系**

**`[T]$ 目标 `\S5` 列："Poincaré → 隙：`c(L)\sim e^{0.14N}$`，结构性" ⇒ **全谱隙**的 Poincaré 常数随 `L$` 指数增长。**

**`[T]$ 但目标 `\S2` 说：`C-2$` 的 `m$` 是**物理**质量，**不是**全谱隙（`FORK4-R196` 的陷阱）。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{"Poincaré 死路"针对**全谱隙**；}C\text{-}2\ \textbf{需要的是**物理**（规范不变）扇区的隙}\ }$$

**`[T]$ ⇒ 两者**不同** ⇒ 死路**不**直接适用。**

---

## §3 ★★★ `[T]$ 规范不变扇区**

**`[T]$ `T$` 与规范群 `\mathcal G=SU(2)^{V-1}$`（`CF225` 的剩余规范）对易：`M_f$` 与 `K$` 都是规范不变（`\mathrm{Re\,tr}U_P$` 与 `w`-积分）。**

**`[T]$ ⇒ `T=\bigoplus_{\rho\in\mathrm{Irr}(\mathcal G)}T_\rho$`。**

**`[T]$ `q=\frac12\mathrm{Re\,tr}U_P$` 是规范不变 ⇒ 其关联函数由**平凡表示** `\rho=\mathbf 1$` 的谱决定。**

$$\boxed{\ \textbf{[T] ⇒ }m_{\rm phys}\ =\ -\ln\frac{\lambda_1(T_{\mathbf 1})}{\lambda_0(T_{\mathbf 1})}\ }$$

**`[T]$ ⇒ `C-2$` 需要的是**平凡扇区内**的第一个激发。**

**`[T]$ ⇒ 该扇区**更小** ⇒ 隙**更大**（`\lambda_1(T_{\mathbf 1})\le\lambda_1(T)$`）⇒ `C-2$` **比全谱隙问题更容易**。**

---

## §4 `[T]$ 这与 `CF289` 的关系**

**`[T]$ `CF289` 的 `m^{(L)}>0$` 是**全谱**的 ⇒ 平凡扇区的 `m_{\rm phys}>0$` 也成立（`\lambda_1(T_{\mathbf 1})\le\lambda_1(T)$` ⇒ `m_{\rm phys}\ge m$`）。**

**`[T]$ ⇒ `m_{\rm phys}^{(L)}>0$`（`[T]`），且 `m_{\rm phys}\ge m$`。**

**`[T]$ ⇒ `C-2$` 的目标是 `\inf_Lm_{\rm phys}^{(L)}>0$`。**

---

## §5 `[T]$ 下一步的**具体**工具：扇区 Poincaré**

**`[T]$ 在平凡扇区上重复 `CF290` 的变换：`\widetilde T_{\mathbf 1}=\Omega_0^{-1}T_{\mathbf 1}\Omega_0$`。**

**`[T]$ ⇒ `\mu_0$` 上的 Poincaré 常数**限制到规范不变函数**。**

**`[T]$ ⇒ 问题变成：**规范不变函数的 Poincaré 不等式**。**

**`[T]$ ⇒ 这是**期望更小**的常数（扇区更小、Dirichlet 形式更大）。**

**`[U]$ 该不等式的证明未得。**

---

## §6 `[T]$ 本轮的地位**

**`[T]$ ① 基态变换 ⇒ Poincaré 常数（`[T]`）；**
**`[T]$ ② 死路不直接适用（`[T]`，全谱 vs 物理）；**
**`[T]$ ③ 规范不变扇区（`[T]`，`T$` 对易）；**
**`[T]$ ④ `m_{\rm phys}\ge m$（`[T]`）；**
**`[U]$ ⑤ 扇区 Poincaré（未得）。**

**`[T]$ ⇒ 本文件把 `C-2$` **重新表述**为"规范不变扇区的 Poincaré 不等式"，并解释了为什么 §5 的死路**不**直接封死它。**

---

## §7 `[T]$ 下一个具体靶**

**`[T]$ ① 扇区 Poincaré 的**单链**版本：`\mu_0$` 在单链上的边际 ⇒ 若其 Poincaré 常数只依赖 `\beta$` ⇒ `L$`-一致。**

**`[T]$ ② 由目标 §4 资产 2："`SU(2)$ 的 `\mathrm{Var}\le c(\beta_s)E$`，`c$` 只依赖单链" ⇒ **这正是**扇区 Poincaré！**

**`[T]$ ③ ⇒ 若资产 2 适用于 `\mu_0$`（而非均匀 Haar）⇒ `C-2$` 成立。**

**`[U]$ ①②③ 未做。**

---

## §8 状态**

| 件 | 判 |
|---|---|
`\widetilde T$` 随机算子 | **`[T]`** |
`m\iff$` Poincaré 常数 | **`[T]`** |
死路针对全谱隙 | **`[T]`** |
`m_{\rm phys}\ge m$ | **`[T]`** |
扇区 Poincaré | **`[U]`（唯一缺口）** |
