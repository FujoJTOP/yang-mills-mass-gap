# 分叉4-S · R235（第 1 轮）：**核心关系是恒等式（退路 S-A）；Balaban 的界与谱隙之间是类型鸿沟（退路 S-C）**

> goal `goal-0cd7a996`（分叉4-S）· 第 1 轮 · 2026-11-28
> 状态: `[NG]`（**S-A**）+ `[NG]`（**S-C**）+ `[T]`（**两条诊断**）· 前置: `FORK3-R9`、`FORK3-DELIVERABLE-UV-COMPACTNESS`、`FORK4P-R190`
> 若本文件推翻了某结论：**推翻本 goal 的假说本身**

---

## §1 `[NG]$ 交付项 1：核心关系是**恒等式**（退路 S-A）

**`[T]$ 设定：`a=a_0e^{-\beta/(8b_0)}$`（`a_0=1/\Lambda$` 是 `\Lambda$` 的定义）、`m_k:=a_km_{\rm phys}=2^km_0$`。**

**`[T]$ 代入 `\beta=\beta_k-2b_0k\ln2$`：**

$$e^{-\beta/(8b_0)}=e^{-\beta_k/(8b_0)}\cdot e^{2b_0k\ln2/(8b_0)}=e^{-\beta_k/(8b_0)}\cdot2^{k/4}$$

**`[T]$ ⇒**

$$m_k=2^k\,m_{\rm phys}\,a_0\,2^{k/4}\,e^{-\beta_k/(8b_0)}=2^{5k/4}\,(m_{\rm phys}a_0)\,e^{-\beta_k/(8b_0)}$$

$$\boxed{\ \frac{m_k\,e^{\beta_k/(8b_0)}}{2^{5k/4}}\ =\ m_{\rm phys}\,a_0\ =\ \frac{m_{\rm phys}}{\Lambda}\ }$$

**`[T]$ 右端是**定义**，左端是**代数重排** ⇒ **恒等式，无独立内容**。**

**`[T]$ 「与 `k$` 无关」不是被证的，是被构造的（`m_k=2^km_0$` 与 `\beta_k$` 的线性性）。**

**`[T]$ ⇒ 退路 S-A 触发：本 goal 的核心关系**不构成靶**。**

---

## §2 `[T]$ 更根本的问题：`m_k=2^km_0$` 本身假定了要证的东西

**`[T]$ `m_k=2^km_0$` 成立**当且仅当** `m_{\rm phys}$` 是 RG-不变量。**

**`[T]$ 而「`m_{\rm phys}$` 是 RG-不变量」**正是** `(I3f)$`（`m_{\rm phys}\propto\Lambda$` 的另一种说法）。**

$$\boxed{\ \textbf{⇒ 恒等式把要证的东西放进了定义里}\ }$$

---

## §3 `[NG]$ 交付项 2–3：Balaban 的界与谱隙之间的**类型鸿沟**（退路 S-C）

**`[T]$ Balaban 给的是（`FORK3-R9`、`FORK3-DELIVERABLE` §B.1、`FORK4-R182`）：**

$$S_k=\beta_kS_W+\sum_X\epsilon_k(X),\qquad \|\epsilon_k(X)\|\le C_R\,g_j^{\kappa_0}\,e^{-\kappa d_j(X)}$$

**`[T]$ 这是**有效作用量**（Boltzmann 权）的局域项**大小**的界。**

**`[T]$ 而要控制转移矩阵的谱隙，需要的是 `S_k$` 的**二阶变分**（Hessian）的下界。**

$$\boxed{\ \textbf{⇒ }|\epsilon_k|\le C\ \textbf{不给出 } \mathrm{Hess}\,S_k\ge\lambda\gt0\ }$$

**`[T]$ 具体：`|\epsilon|$` 的上界与 `\mathrm{Hess}\,\epsilon$` 的上界是**不同**的量；前者不控制后者（一般情形下 `\mathrm{Hess}$` 可比函数本身大任意倍）。**

**`[T]$ ⇒ 退路 S-C 触发：Balaban 的界与「谱隙」之间**方向/类型都不对**。**

---

## §4 `[T]$ 这个鸿沟的一个**反例**（说明它不是技术困难）

**`[T]$ 取一维模型 `S_\lambda(x)=\lambda\cos x$`、`|S_\lambda|\le\lambda$`。**

**`[T]$ 而 `\mathrm{Hess}\,S_\lambda=-\lambda\cos x$` ⇒ 在 `x=\pi$` 处 `=\lambda\gt0$`、在 `x=0$` 处 `=-\lambda\lt0$`。**

**`[T]$ ⇒ **同一个 `|S|\le\lambda$` 的界**既允许 `\mathrm{Hess}\ge\lambda$` 也允许 `\mathrm{Hess}\le-\lambda$`。**

$$\boxed{\ \textbf{⇒ 「} |S|\le C\ \textbf{」在原理上不能定 } \mathrm{Hess}\ \textbf{的符号}\ }$$

**`[T]$ ⇒ 这不是「再努力一点」的问题，是**信息不足以**的问题。**

---

## §5 `[T]$ 要把这条路走通，需要什么新输入

**`[T]$ 需要一个**比 Balaban 的 `\epsilon_k$`-界更强**的东西：**

$$\textbf{(H-Hess)}:\qquad \mathrm{Hess}\,S_k\ \ge\ \lambda(\beta_k)\ \gt\ 0\qquad(\textbf{在适当的规范/加权范数下})$$

**`[T]$ 若 `(H-Hess)$` 成立且 `\lambda(\beta_k)\ge c\,e^{-\beta_k/(8b_0)}$` ⇒ 谱隙（Gaussian 情形）⇒ `(I3f)$`。**

**`[T]$ 而 `(H-Hess)$` **不在** Balaban 的任何定理里（他的界是 `|\epsilon|$`、不是 `\mathrm{Hess}$`）。**

**`[U]$ `(H-Hess)$` 本身是否成立、如何证 —— 未知。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§1 核心关系是恒等式（S-A）** | **`[NG]`** |
**§2 恒等式把靶放进了定义** | **`[T]`** |
**§3 Balaban 的界控制 `|S|$`、不控制 `\mathrm{Hess}\,S$** | **`[T]`** |
**§4 `|S|\le C$` 不能定 `\mathrm{Hess}$` 符号（一维反例）** | **`[T]`** |
**§5 需要的新输入 `(H-Hess)$** | **`[T]`（陈述）** |
**§5 `(H-Hess)$` 是否成立** | **`[U]`** |

---

## §7 下一轮

**`[T]$ 按 §5，把靶改成 `(H-Hess)$`：`\mathrm{Hess}\,S_k\ge\lambda(\beta_k)\gt0$`。**

**`[T]$ 检查 `(H-Hess)$` 在**可解情形**（`\beta_s=0$`、`SU(2)$` 单链）是否成立、`\lambda$` 的具体依赖。**

**`[T]$ 若 `(H-Hess)$` 在这些情形成立且 `\lambda\sim e^{-\beta/(8b_0)}$` ⇒ 有真内容；若 `\lambda$` 的依赖不同 ⇒ 又一条 `[NG]$`。**
