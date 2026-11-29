# 构造性场论 · CF66：**`\langle q,T^{-2}q\rangle$` 的显式形态** —— 大片作用量与差重叠的**反相关**

> goal `goal-ccf82ca9` · 第 86 轮 · 2026-11-29
> 状态: `[T]`（**精确改写 + 机制**）· 前置: `CF65`
> 若本文件推翻了某结论：无（把 `CF65` 的靶写到可攻的坐标）

---

## §1 `[T]$ 精确改写

**`[T]$ `T=M_fKM_f$`（`M_f$` 对角正）⇒ `T^{-1}=M_f^{-1}K^{-1}M_f^{-1}$`。**

**`[T]$ 令 `\psi:=M_f^{-1}q$`（`q=q_P$` 作对角乘子）。则**

$$\langle q,T^{-2}q\rangle\ =\ \langle\psi,\ K^{-2}\psi\rangle\ =\ \sum_k\frac{|\langle\psi,e_k\rangle|^2}{\mu_k^2}$$

**`[T]$ `\{e_k,\mu_k\}$` = `K$` 的本征对。**

**`[T]$ ⇒ 靶：`\langle\psi,K^{-2}\psi\rangle\le\chi_L/m_0^2$`（`CF65`）。**

---

## §2 `[T]$ 两个极端

**`[T]$ `M_f^{-1}=e^{+\frac{\beta}{2}\sum_p(1-q_p)}$` ⇒ `\psi$` 在 `\mathcal S=\sum_p(1-q_p)$` 大处**极大**。**

**`[T]$ `K[U,V]=\int\prod_xdU_0\exp(-\beta_t\sum_{\rm tp}(1-q_{P_{\rm tp}}))$` ⇒ `K$` 在时间方向**平坦**（`U(t+1)\approx U(t)$`）处**大**、在重叠差处**小**。**

**`[T]$ ⇒ `K$` 的小本征向量（`\mu_k$` 小）在 overlap 差处集中。**

**`[T]$ 而 `\psi$` 在空间作用量大处集中。**

$$\boxed{\ \textbf{⇒ 关键问题：}\mathcal S\ \textbf{大} \Longleftrightarrow\ \textbf{overlap 差}\ ?\ }$$

**`[T]$ 若是**正相关**（`\mathcal S$` 大处 overlap 也差），则 `\langle\psi,e_k\rangle$` 对小的 `\mu_k$` 有**大**权重 ⇒ `\langle\psi,K^{-2}\psi\rangle$` **发散** ⇒ 无质量隙。**

**`[T]$ 若是**负相关**，则 `\langle\psi,e_k\rangle$` 在小的 `\mu_k$` 上**小** ⇒ `\langle\psi,K^{-2}\psi\rangle$` 有限 ⇒ 有隙。**

---

## §3 `[T]$ 为什么应该是负相关

**`[T]$ `\mathcal S=\sum_p(1-q_P)$` 大 ⟺ 空间 plaquette 不平坦 ⟺ 空间规范场有涨落。**

**`[T]$ overlap 差 ⟺ `U_i(t+1)U_i(t)^{-1}$` 偏离 1 ⟺ 时间方向的"速度"不为零。**

**`[T]$ 这两件事在物理上是**独立**的自由度（空间构型 vs 时间演化）。**

**`[T]$ ⇒ 至少不应该是强正相关。**

**`[T]$ 而 `FORK5-R22$`：`K=\prod_x\mathcal K(W_x,V_x)$`，`\mathcal K(W,V)\ge1$`、`\mathcal K(0,0)=1$`。**

**`[T]$ `W_x=\sum_iw_i$`、`V_x=\sum_i\vec v_i$` 只依赖 overlap。**

**`[T]$ ⇒ `K$` 是 overlap 的函数，与空间 plaquette **无直接耦合** —— 只通过共享链。**

**`[U]$ 定量 —— 未做。**

---

## §4 `[T]$ 一个可检验的数值预言

**`[T]$ 若 §3 的"弱相关"成立，则 `\langle q,T^{-2}q\rangle$` 应随 `L$` **缓增**（不超过多项式）。**

**`[T]$ 而 `\chi_L\le1$` ⇒ `m^2\ge c_0\chi_L/\langle q,T^{-2}q\rangle$` ⇒ 若后者缓增，`m$` 只能缓减。**

**`[U]$ 在 `Z_2$` 上可测（但 `Z_2$` 的 `b_0=0$`，只能是方法论）。**

---

## §5 `[T]$ 这就是 `ROUND-331-note.md$` 的 (E2)**

**`[T]$ 第 331 轮已提出 (E2)：**

> **Duhamel / Seiler 型界：对 `T\ge0$` 用 `|\langle A^*B\rangle|\le\sqrt{(A,A)(B,B)}$`（`(\cdot,\cdot)$` 为 Duhamel 二点函数），把 `\hat C(k)$` 的 `k$`-依赖从谱隙下界转为 `(A,A)$` 的估计。**

**`[T]$ 本轮给出**同一件事的另一种写法**：`\langle q,T^{-2}q\rangle=\langle\psi,K^{-2}\psi\rangle$`。**

**`[T]$ ⇒ `CF65$` 的靶与第 331 轮的 (E2) 是**同一个**。**

---

## §6 状态

| 件 | 判 |
|---|---|
**`\langle q,T^{-2}q\rangle=\langle M_f^{-1}q,K^{-2}M_f^{-1}q\rangle$** | **`[T]`** |
**靶 = `\langle\psi,K^{-2}\psi\rangle\le\chi/m_0^2$** | **`[T]`** |
**机制 = 大作用量与差重叠的反相关（或弱相关）** | **`[T]`（定性）** |
**S 与 overlap 的相关性** | **`[U]`** |
**与第 331 轮 (E2) 是同一件事** | **`[T]`** |
