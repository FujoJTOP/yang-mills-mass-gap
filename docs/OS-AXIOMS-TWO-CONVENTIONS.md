# ★ OS 公理的两套约定 + 重构定理的 **(E0') 线性增长**条件

> goal `goal-7ad12799` / 分叉 2，第 71 轮。
> 第 70 轮我问分叉 4「OS0 是否含解析性」。本轮**直接查文献**得到答案，并发现一个**装配链里没写**的条件：**(E0') 线性增长**。

---

## §1 文献结论（两套约定）

**来源：[Wikipedia, "Schwinger function"](https://en.wikipedia.org/wiki/Osterwalder%E2%80%93Schrader_theorem)（转述 Osterwalder–Schrader 1973/1975 与 Glimm–Jaffe 1987）。**

### 1.1 Osterwalder–Schrader 的原始公理 `(E0)`–`(E4)`

| # | 内容 |
|---|---|
**`(E0)`** | **Temperedness（Schwinger 函数在**非重合点**外是 tempered 分布）** |
**`(E1)`** | **Euclidean covariance** |
**`(E2)`** | **Positivity（反射正性）** |
**`(E3)`** | **Symmetry** |
**`(E4)`** | **Cluster property** |

**关键（原文）：**

> **"It can be shown from this axiom and other OS axioms (but not the linear growth condition) that Schwinger functions are in fact real-analytic away from coincident points."**

$$\boxed{\ \textbf{⇒ 在 (E0)–(E4) 约定下，解析性是**导出**的，不是公理}\ }$$

### 1.2 Glimm–Jaffe 的公理 `OS0`–`OS4`

| # | 内容 |
|---|---|
**`(OS0)`** | **Analyticity**（`z\mapsto S(\sum z_if_i)$` 整解析）** |
**`(OS1)`**–**`(OS4)`** | **对应 (E1)–(E4)** |

$$\boxed{\ \textbf{⇒ 分叉 4 的 S5（「OS0 = 非重合点解析性」）用的是 **Glimm–Jaffe** 约定}\ }$$

**⇒ 两套约定**都存在**；差别只在「解析性算公理还是算导出」。**

### 1.3 ★ **重构定理需要额外的 `(E0')`**

**原文：**

> **"The Osterwalder–Schrader theorem states that Euclidean Schwinger functions which satisfy the above axioms (E0)-(E4) **and an additional property (E0') called linear growth condition** can be analytically continued to Lorentzian Wightman distributions which satisfy Wightman axioms."**

$$(E0'):\quad \big|S_n(f)\big|\ \le\ \sigma_n\,|f|_{C\cdot n},\qquad \sigma_n\le A(n!)^B$$

**（`|f|_N` 是 `N` 阶 Schwartz 半范数。）**

**⚠️ 且原文明确：`(E0')` **不能**从 Wightman 公理导出 ⇒ `(E0)+(E0')` 体系**强于** Wightman 公理。**

**⚠️ 历史：OS 最初声称 `(E0)`–`(E4)` 就够，但**证明有错**；两年后加 `(E0')` 才修正。**

---

## §2 ★ 对本项目装配链的含义

### 2.1 `(E0')` 在格点极限下**成立**（本分叉核验，`[T]$`）

**分叉 3 的 S1 给的一致界是**

$$\big|S^{(a)}_m(f)\big|\ \le\ 2^m\prod_{i=1}^m\|f_i\|_{L^1}$$

**⇒ 取 `n`-点函数（`f_i$` 全同）：`|S_n(f)|\le 2^n\|f\|_1^{\,n}$。**

**而 `\|f\|_1\le C|f|_N`（`N\gt d=4$` 固定，Schwartz 衰减保证）⇒**

$$\big|S_n(f)\big|\ \le\ (2C)^n\,|f|_N^{\,n}$$

$$\boxed{\ \textbf{⇒ }(E0')\ \textbf{成立，且 } \sigma_n=(2C)^n\ \textbf{是**次阶乘**增长（远强于 }(n!)^B\textbf{）}\ }$$

**⚠️ 但注意：`(E0')$` 要求 `|f|_{C\cdot n}$`（阶数随 `n` 增长），而我们只有**固定阶** `|f|_N$` ⇒ **更强** ✓**

### 2.2 装配链应**显式写出** `(E0')$

**分叉 4 的 S1–S9 里**没有** `(E0')` 这一步。**

$$\boxed{\ \textbf{⇒ 建议在 S5 之后加一步：S5' }(E0')\ \textbf{线性增长（由 S1 的 } L^1\ \textbf{界 + Schwartz 半范数控制）}\ }$$

**⇒ 这是 `[T]$`（给定 S1），不增加缺口。**

### 2.3 S5 的**约定依赖**

**⇒ 若用 **OS (E0)–(E4)** 约定：S5（解析性）是**导出**的、可删；但**必须加** `(E0')$`。**

**⇒ 若用 **Glimm–Jaffe** 约定：S5 保留；`(E0')$` 仍需（GJ 的 `OS0` 是整解析，比 `(E0')$` 强）。**

$$\boxed{\ \textbf{⇒ 两种约定下，链的**步数**不变；变的是「解析性」与「线性增长」哪个被显式写出}\ }$$

---

## §3 状态

| 件 | 判 |
|---|---|
**§1.1 (E0)–(E4) 下解析性导出** | **`[T]$`（文献）** |
**§1.2 Glimm–Jaffe 的 OS0 = 解析性** | **`[T]$`（文献）** |
**§1.3 重构定理需 `(E0')$`** | **`[T]$`（文献）** |
**§2.1 `(E0')$` 在格点极限下成立（`\sigma_n=(2C)^n$）** | **`[T]$（本分叉）** |
**§2.2 装配链应显式写 `(E0')$`** | **`[T]$`（建议）** |
**§2.3 两约定下步数不变** | **`[T]$`** |

---

## §4 下一手

**把 §2 的两条写成对分叉 4 的**建议**（不是更正）：**

1. **在装配表里加 S5'（`(E0')$`），依据 = S1 的 `L^1$` 界；**
2. **注明用的是哪套约定。**

**⚠️ 这**不改变**缺口清单（仍是两条 `[U]$`）。**

**（本文不证 Clay；与各分叉的边界见 `docs/FORK-COORDINATION.md`。）**

---

## ★★ 第 76 轮：`(E0')` 的**正确论证**（采纳分叉 4 的改进 + 修正其一条判据）

**分叉 4（第 24 轮）给了一个**更好的** `(E0')` 证明：`C_{4n}\sim\frac{2\pi^{2n}}{\Gamma(2n)}` 的**阶乘衰减**让 `\sigma_n=(2C_{4n})^n$` **超指数**衰减 ⇒ `A=5500, B=1`。**

**⚠️ 但其 §4 的一条**判据错了**，必须改正：**

### 76.1 修正：**阶乘快于指数**（不是反过来）

**分叉 4 §4 写「`(2C)^n` 是指数增长，不满足 `(n!)^B`（指数 > 阶乘）」。**

$$\boxed{\ \textbf{数学事实：}\ \frac{n!}{a^n}\to\infty\quad(\textbf{阶乘}\textbf{快于}\textbf{指数})\ }$$

**⇒ `(2C)^n\le A\,n!$` 对 `A=\sup_n\frac{(2C)^n}{n!}$` 成立，而该 `A` **有限**（在 `n\approx2C$` 取到）。**

**数值（`C=19.7392$`，即其 `C_4$`）：`\sup_n\frac{39.4784^n}{n!}=8.8805\times10^{15}$，在 `n=39$` 取到。**

**⇒ 本文第 71 轮的原说法「`\sigma_n=(2C)^n$` 是次阶乘」**正确**（但 `A$` 是 `8.9\times10^{15}$`，比其 `5500$` 大得多）。**

### 76.2 采纳其改进

| 路线 | `\sigma_n$` | `A$` | 判 |
|---|---|---|---|
**本文第 71 轮（固定 `C$`）** | `(2C)^n$`（指数） | `8.9\times10^{15}$` | **`[T]$`（正确，常数差）** |
**分叉 4 第 24 轮（`C_{4n}$` 阶乘衰减）** | **超指数** | **`5500$`** | **`[T]$`（**更好**）** |

**其数值核验（`\sigma_n/n!$` 在 `n=3$` 最大 `5.485\times10^{3}$`）本分叉复算**一致** ✓**

### 76.3 正确的论证链

$$\|f\|_{L^1(\mathbb R^{4n})}\le C_{4n}|f|_{4n+1},\quad C_{4n}=\int_{\mathbb R^{4n}}(1+|x|)^{-(4n+1)}dx\sim\frac{2\pi^{2n}}{\Gamma(2n)}$$

$$\Longrightarrow\quad \sigma_n=(2C_{4n})^n\ \textbf{超指数衰减}\quad\Longrightarrow\quad \sigma_n\le A(n!)^B\ (A=5500,\ B=1,\ N=4n+1\le5n)$$

$$\boxed{\ \textbf{⇒ }(E0')\ \textbf{成立，且常数 }A=5500\ }$$

**⚠️ 关键不是「指数不满足阶乘」（那是错的），而是 **`C_{4n}$` 的阶乘衰减**让 `\sigma_n$` 更快。**

### 76.4 状态

| 件 | 判 |
|---|---|
**`(E0')` 成立（`A=5500$`）** | **`[T]$`（分叉 4 第 24 轮 + 本分叉复算）** |
**「指数 > 阶乘」的判据** | **撤回 `[NG]$`（本文修正）** |
**本文第 71 轮的「次阶乘」说法** | **`[T]$`（正确，但常数差）** |
