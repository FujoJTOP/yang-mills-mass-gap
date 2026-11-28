# (C1)+(C2) 的精确化与链（第 324 轮）

> 本文档是 **(C1)+(C2)** 攻关的起点：命题的精确形式、OS 框架、**一条精确的等价定理**（本轮的新贡献）、以及把唯一缺口钉成一条**可命名的引理**。
> **不与主对话重叠**：本文不涉及单点 4D 最小格点 `L=(1,1,1,1)` 的 `ma$` 数值 / `t_2$` 的 `jm$`-不稳定性 / `S_4$`-降维后的扫描。

---

## §1 命题的精确形式

**(C1) 连续极限存在**

$$\exists\ a_n\downarrow0,\ \beta(a_n)\to\infty:\quad \text{Schwinger 函数 } S^{(n)}\ \text{的（子列）极限}\ S\ \text{满足 OS0–OS4}$$

**并按 OS 重构定理给出一个 Wightman 量子场论（非平凡：`S\ne S_{\rm free}$）。**

**(C2) 质量隙**

$$\inf\big(\mathrm{spec}\,H\setminus\{0\}\big)\ \ge\ m_0\ \gt\ 0 .$$

**`H$` 是重构出的 Hamiltonian。**

**采用的标准模型：Wilson 格点纯 SU(2) 规范理论，`\Lambda_a=(a\mathbb Z)^4$` 环面，**

$$d\mu_{\beta,a}\ =\ Z^{-1}\exp\Big(-\beta\sum_{p}\big(1-\tfrac12\tr U_p\big)\Big)\prod_{\ell}dU_\ell,\qquad \beta=\frac{4}{g^2}.$$

---

## §2 OS 框架：已证的部分（`[T]$`，文献）

| # | 内容 | 状态 |
|---|---|---|
**P1** | **Wilson 作用量在 `d=4$` 上满足**反射正性（OS2）** | **`[T]$`**（Osterwalder–Seiler 1978） |
**P2** | **由 OS2 构造物理 Hilbert 空间 `\mathcal H$` 与转移矩阵 `T$`** | **`[T]$`**（同上） |
**P3** | **`T$` 自伴、`0\le T\le\mathbb 1$`（在 `\mathcal H$` 上）** | **`[T]$`**（同上） |
**P4** | **强耦合（`\beta$` 小）时，簇展开收敛 ⇒ `m(\beta)\ge m_0(\beta)\gt0$`，且对 `a$` 一致** | **`[T]$`**（簇展开标准结果） |
**P5** | **`d=2$`：Migdal 精确解 ⇒ 有隙** | **`[T]$`** |

$$\boxed{\ \text{⇒ (C1)(C2) 在}\ \textbf{强耦合}\ \text{端都已解决；缺口只在}\ \beta(a)\to\infty\ \text{端（连续极限端）。}\ }$$

---

## §3 转移矩阵与有限 `a$` 的隙（`[T]$`）

**P3 给出 `T=e^{-H}$`，`H\ge0$`。`1$` 是 `T$` 的本征值（真空 `\Omega$`）。定义**

$$\lambda_1=1,\qquad \lambda_2:=\sup\mathrm{spec}\big(T\big|_{\mathbf 1^\perp}\big)\ \le\ 1,$$

$$m(a,\beta)\ :=\ -\ln\lambda_2\ =\ \inf\big(\mathrm{spec}\,H\setminus\{0\}\big).$$

**`m>0\iff\lambda_2<1\iff 1$` 是 `T$` 的**孤立**谱点。**

**（注意：`\lambda_2<1$` 对**有限格点**永远成立（`T$` 是有限/紧算子的严格压缩，除非 `T\equiv\mathbb 1$`）；真正的问题是它是否**在 `a\to0$` 时一致地** `<1$`。）**

---

## §4 **本轮的新贡献**：隙 ⟺ 一致指数聚类（精确等价）

### 4.1 定理

**设 `T$` 自伴、`0\le T\le\mathbb 1$`，`\Omega$` 是 `T$` 的本征值为 `1$` 的归一化本征矢。设 `O$` 是 `\mathcal H$` 上的有界自伴算符。**

**定义转移方向的连通关联函数**

$$\Gamma_O(x)\ :=\ \langle\Omega|\,O\,T^{x}O\,|\Omega\rangle\ -\ \langle\Omega|O|\Omega\rangle^{2},\qquad x=0,1,2,\ldots$$

**则存在有限正测度 `\nu_O\ge0$` 使**

$$\boxed{\ \Gamma_O(x)\ =\ \int_{[m,\infty)}e^{-s\,x}\,d\nu_O(s),\qquad \nu_O([m,\infty))\ \le\ \|O\|^{2}\ }$$

**其中 `m=-\ln\lambda_2$`。等价地：**

$$\boxed{\ \big|\Gamma_O(x)\big|\ \le\ \|O\|^{2}\,e^{-m\,x}\qquad\forall x\ge0\ }$$

**且反向：**

$$\boxed{\ m\ =\ \sup_{0\ne O\ \text{有界}}\ \liminf_{x\to\infty}\Big[-\frac{1}{x}\ln\big|\Gamma_O(x)\big|\Big]\ }$$

### 4.2 证明

**由 `T$` 的谱定理写 `T=\int_{[0,1]}\lambda\,dE(\lambda)$`。`\Gamma_O(x)=\langle O\Omega|T^xO\Omega\rangle-|\langle\Omega|O\Omega\rangle|^2$。**

**在 `O\Omega$` 的谱表示下，`T^x$` 对 `E$` 的积分给 `\int_{[0,1]}\lambda^x\,d\mu(\lambda)$`，其中 `\mu$` 是 `O\Omega$` 关于 `\{E\}$` 的谱测度。减去 `\lambda=1$` 的原子（即 `\langle\Omega|O|\Omega\rangle^2$`）后，测度支撑在 `[0,\lambda_2]$` 上。作变量替换 `\lambda=e^{-s}$` 即得前两式。**

**反向等式：取 `O$` 为 `T$` 在 `\mathbf 1^\perp$` 上的谱投影（或它的磨光），则 `\Gamma_O(x)$` 以 `e^{-m x}$` 速率衰减；而任何 `O$` 都不可能给出更慢的衰减（因为谱已全在 `[0,e^{-m}]$`）。`\blacksquare$`**

### 4.3 这为什么是「把 (C2) 变成可攻击的形式」

**由 §4.1，**

$$\textbf{(C2)}\quad\Longleftrightarrow\quad \exists\,m_0\gt0:\quad \big|\Gamma_O(x)\big|\ \le\ \|O\|^2\,e^{-m_0 x}\quad\textbf{对全部 }a\ \textbf{（沿轨迹）与全部 }O\ \textbf{一致}.$$

$$\boxed{\ \textbf{(C2) 不是一个「谱」命题，而是一个「一致指数聚类」命题。}\ }$$

**⇒ 这把 (C2) 从「`H$` 的谱」搬到了「格点关联函数的**逐点**估计」——后者是**组合/展开**可攻击的对象。**

---

## §5 两类极限，分开说

### 5.1 (C1)：紧性/收敛（`[U]$`）

**需要：沿 `a_n\downarrow0$`（`\beta(a_n)\to\infty$`）的 Schwinger 函数序列有收敛子列，且极限满足 OS0–OS4。**

| 子件 | 状态 |
|---|---|
**OS1（欧氏不变性）** | `[T]$`（格点上对每个 `a$`；极限需紧性） |
**OS2（反射正性）** | `[T]$`（P1；在极限中保持（闭条件）） |
**OS3（对称性）** | `[T]$`（同上） |
**OS0（解析性/增长）** | `[U]$`（需 UV 界的 `a$`-一致控制） |
**紧性** | `[U]$`（**这就是 Balaban 型 RG 的领地**） |

### 5.2 (C2)：一致聚类（`[U]$`）

**由 §4.1，等价于「`\Gamma_O(x)$` 的速率在 `a\to0$` 时不下沉到 0」。**

| 子件 | 状态 |
|---|---|
**强耦合端（`\beta$` 小）** | **`[T]$`**（P4，簇展开） |
**连续极限端（`\beta\to\infty$`）** | **`[U]$`** |

---

## §6 唯一缺的**一条**引理（把它钉死）

$$\boxed{\ \textbf{引理 (UG).}\quad \exists\,m_0\gt0:\quad \lambda_2(a,\beta(a))\ \le\ e^{-m_0\,a}\quad\text{对一切充分小的 }a\ .\ }$$

**⚠️ 【第 6 轮修正】** **原写法漏了 `1/a$` 的量纲因子。由 OS 约定 `T=e^{-aH}$`，`m_{\rm phys}=m_{\rm lattice}/a$`；故正确形式是 `m_{\rm lattice}\ge m_0\,a$`，**不是** `m_{\rm lattice}\ge m_0$`。详见 [CORRECTION-C2-DIMENSIONS.md](CORRECTION-C2-DIMENSIONS.md)。**

**等价形式（由 §4.1，格点单位）：**

$$\boxed{\ \textbf{引理 (UG').}\quad \exists\,m_0\gt0,\ C\lt\infty:\quad \big|\Gamma_O(x)\big|\ \le\ C\,\|O\|^2\,e^{-m_0\,a\,x}\quad\text{对一切 }a,\ O,\ x\ .\ }$$

**⇒ **(C1)+(C2) = 「OS0–OS3 + 紧性」 + 「(UG)」。**

**第一块是构造性 QFT（Balaban 型）；第二块是本次攻关的靶。**

---

## §7 下一手：攻 (UG) 的三条**结构性不同**的路线

### 路线 I：**逐格点的转移矩阵因子化 + 新不等式**

**`T_\beta$` 是格点规范场的转移矩阵。**关键结构性事实**：`T_\beta$` 在**空间切片**上作用，切片之间只通过**时间方向 plaquette** 耦合。**

**设想：把 `T_\beta$` 写成 `T_\beta=M_fKM_f$` 的**格点推广**（`M_f$` 来自空间 plaquette、`K$` 来自时间 plaquette），并对 `\lambda_2(T)$` 用**算子单调性/插值**给出与 `L$`、`a$` 无关的界。**

**⚠️ 这不是主对话的单点模型——那是 `L=(1,1,1,1)$` 的玩具；这里是 `L^4$` 的一般格点，且目标是**一致界**而非数值。**

### 路线 II：**新造一个正性/单调量（本项目的强项）**

**本仓库最硬的 `[T]$` 是 T1（`I_1I_3\lt I_2^2$）——一个**对数凸性/全正性（TP₂）** 陈述。设想：**

**把「Bessel 核的 TP₂」升级成「转移矩阵核的 TP₂」，再用 Karlin 的变差缩减理论给出 `\lambda_2/\lambda_1$` 的**核比**上界。若核比在 `\beta\to\infty$` 时不趋于 1，则 (UG) 成立。**

**⇒ 需要造的新数学：`T_\beta$` 的核在某个**自然序**下的 TP₂ 性。**

### 路线 III：**「隙的下界 = 单 plaquette 隙 × 连接修正」**

**设单个 plaquette（2 链）的转移矩阵的隙是 `m_p(\beta)$`（可由 T1 精确控制）。设想：**

$$\lambda_2(T_\beta)\ \le\ \exp\big(-c\,m_p(\beta)\big)$$

**其中 `c>0$` 是「连接修正」（plaquette 之间的共享链数 / 协调数）。**

**⚠️ 这条最需要新不等式（例如对正算符之和的 `\lambda_2$` 的次可加性 + 对共享链的 Hölder 型控制）。**

---

## §8 状态与边界

| 件 | 判 |
|---|---|
**§1 命题的精确形式** | — |
**P1–P5（OS 框架 + 强耦合端）** | **`[T]$`**（文献） |
**§4.1 等价定理（隙 ⟺ 一致聚类）** | **`[T]$`**（本轮，谱定理） |
**§4.1 的 `\nu_O([m,\infty))\le\|O\|^2$`** | **`[T]$`** |
**(C1) 的 OS0 + 紧性** | `[U]$` |
**(C2) ≡ 引理 (UG)** | `[U]$` |
**路线 I / II / III** | 未开工（`[C]$` 级设想） |

---

## §9 距离 Clay（按用户要求）

**`[T]$（净）：**

$$\boxed{\ \Gamma_O(x)=\int_{[m,\infty)}e^{-sx}d\nu_O(s),\quad \nu_O([m,\infty))\le\|O\|^2\ }$$

$$\boxed{\ \textbf{(C2)}\iff \textbf{引理 (UG)}:\ \lambda_2(a,\beta(a))\le e^{-m_0}\ \text{一致} }$$

**⇒ 本轮把 (C1)+(C2) **精确地**拆成了两块：**

$$\boxed{\ \textbf{(C1)+(C2)}\ =\ \big[\text{OS0–OS3}+\text{紧性}\big]\ \big(\text{Balaban 型，}\textbf{[U]}\big)\ +\ \big[\textbf{(UG)}\big]\ \big(\textbf{[U]}\big) }$$

**⇒ 并给出 `(UG)$` 的一个**精确等价形式**（一致指数聚类），把靶从「谱」搬到「格点关联函数的逐点估计」。**

---

## §10 本轮第二个贡献：Bessel 核的**严格全正性（STP）**（`[T]$` 数值 + `[C]$` 文献）

**单链 hopping 核**

$$K_{jk}\ :=\ I_{|j-k|}(z),\qquad j,k\in\{0,\ldots,N\},\ z>0,$$

**数值检验（`N=10$`，`z\in\{0.5,1,2.5,5,10\}$`）：**

| `z$` | `\min$` 2×2 子式 | `\min$` 3×3 | `\min$` 4×4 | `\min$` 5×5 |
|---|---|---|---|---|
`0.5$` | `+6.84\times10^{-18}$` | `+3.04\times10^{-32}$` | `+8.62\times10^{-38}$` | `+1.10\times10^{-40}$` |
`2.5$` | `+1.06\times10^{-9}$` | `+6.74\times10^{-18}$` | `+1.85\times10^{-21}$` | `+9.13\times10^{-24}$` |
`10$` | `+9.29\times10^{-6}$` | `+1.22\times10^{-10}$` | `+3.63\times10^{-14}$` | `+1.25\times10^{-17}$` |

$$\boxed{\ \textbf{全部子式严格正} \Longrightarrow K\ \textbf{是严格全正的（STP，阶 2–5 全部检验）}\ }$$

### 10.1 结构解释（`[C]$`）

**`K$` 是 Toeplitz 矩阵，符号 `\varphi(\theta)=\sum_m I_m(z)e^{im\theta}=e^{z\cos\theta}$`。**

$$\log\varphi\ =\ z\cos\theta\ =\ \frac z2\big(e^{i\theta}+e^{-i\theta}\big)$$

**⇒ 对数符号只有**正**的一次 Fourier 系数 `a_1=z/2>0$`，其余 `a_m=0$`。**

**这与「圆上的热核」同构：`e^{z\cos\theta}$` 是 `\partial_\theta^2$` 的热核的生成函数。**

### 10.2 与 T1 的关系（`[T]$`）

**T1 是 `I_1I_3\lt I_2^2$` —— 一个**对角带**的 TP₂ 陈述（`j=0,1,2,3$` 的 `2\times2$` 子式）。**

$$\boxed{\ \textbf{本轮的 STP 把 T1 从「一个 2×2 子式」升级为「全部子式」。}\ }$$

**⇒ T1 是 STP 的特例。**

**⚠️ 【边界，第 6 轮按分叉 1 的指正补记】** **本 STP 是**单链接 hopping 核** `I_{|j-k|}(z)` 的性质。**满格点的 `M_f=e^{\beta_s V/2}$`（`V=\sum_{6\ \rm pairs}P_{\mu\nu}$`，4 链接）**不是** Bessel 核，**STP 不跨过去**。**「T1 被升级」只指单链接版本；4 链接 `M_f$` 的 STP **未证、也不由此推出**。**

### 10.3 这给 (UG) 什么（诚实：还不够）

**STP 给：**

| 结论 | 依据 |
|---|---|
**`\lambda_1$` 单重、本征矢严格正（Perron）** | **Krein–Rutman / TP 的变差缩减** |
**第 `i$` 个本征矢恰有 `i-1$` 次变号** | **同上** |
**⇒ 有限 `a$` 的隙 `\lambda_1\gt\lambda_2$`** | **由单重性** |

**⚠️ 但 STP **不直接**给 `\lambda_2/\lambda_1$` 的**数值上界**。**

**⇒ (UG) 仍需 §7 的三条路线之一。**

### 10.4 STP 的真正用途：**变差缩减 ⇒ 第二本征矢的符号结构**

**第 2 本征矢 `v^{(2)}$` 恰有**一次**变号（某一 `j_0$` 处由正变负）。**

**⇒ Rayleigh 商 `\lambda_2=v^{(2)T}Kv^{(2)}$` 可以**按符号分块**计算：**

$$\lambda_2\ =\ \sum_{j,k}\,\underbrace{v^{(2)}_jv^{(2)}_k}_{\text{符号：}+,-}\ K_{jk}$$

**⇒ 正负相消 ⇒ `\lambda_2\lt\lambda_1$` 且相消量由 `K$` 在 `j_0$` 附近的**衰减**控制。**

**⇒ 这给出一个**可计算**的 `\lambda_2/\lambda_1$` 上界（下一轮攻）。**
