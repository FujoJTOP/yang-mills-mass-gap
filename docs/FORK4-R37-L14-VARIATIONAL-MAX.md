# 分叉4 · 第 37 轮：**L14 —— `m$` 的**极大值刻画**：`m=-\ln\sup_{A,B}|\langle ATB\rangle_c|/(\|A\|\|B\|)$`, 故「上界易、下界难」有了 `[T]$` 的根据

> 分叉4（goal `goal-433d8102`）。L3 说「有限 `k$` 只给上界」。**本轮给它一个更根本的根据：`m$` 是一个**极大值**，不是极小值。**
> **⇒ 「下界」本质上是「证明一个 max 很小」——这不是变分原理能做的。**

---

## §1 定理 33（L14，`[T]$`）

$$\boxed{\ m\ =\ -\ln\ \sup_{\substack{A,B\ \text{Hermitian}\\\|A\|,\|B\|\le1}}\Big|\langle\Omega|A\,T\,B|\Omega\rangle-\langle\Omega|A|\Omega\rangle\langle\Omega|B|\Omega\rangle\Big|\ }$$

**等价写法：**

$$\boxed{\ m\ =\ -\ln\rho(T),\qquad \rho(T)=\sup_{A,B}\frac{\big|\langle A\,T B\rangle_c\big|}{\|A\|\,\|B\|}\ }$$

### 1.1 证明

**① `\le$`：`\langle ATB\rangle_c=\langle\Omega|A(T-P_\Omega)B|\Omega\rangle$`，`\|T-P_\Omega\|=\rho$` ⇒ `|\langle ATB\rangle_c|\le\rho\|A\|\|B\|$` ✓**
**② `\ge$`：取 `A=B=|\Omega\rangle\langle v_2|+|v_2\rangle\langle\Omega|$`（`v_2$` = `\rho$`-本征向量）：`\langle A\rangle=0$`、`B|\Omega\rangle=|v_2\rangle$`、`T|v_2\rangle=\rho|v_2\rangle$`、`A|v_2\rangle=|\Omega\rangle$` ⇒ `\langle ATB\rangle_c=\rho$` ✓** `\blacksquare$`

---

## §2 数值（`[T]$`，`research/fork4/_L14_variational.py`，`n=40$`）

| `\rho$` | `m=-\ln\rho$` | **4000 组随机 `A,B$` 的 sup** | **最优 `A,B$` 达到** | `\sup\le\rho$`? |
|---|---|---|---|---|
`0.9$` | `0.105361$` | `0.099706$` | **`0.900000$`** | ✓ |
`0.5$` | `0.693147$` | `0.045162$` | **`0.500000$`** | ✓ |
`0.1$` | `2.302585$` | `0.012271$` | **`0.100000$`** | ✓ |
`0.01$` | `4.605170$` | `0.000982$` | **`0.010000$`** | ✓ |

$$\boxed{\ \textbf{⇒ 随机 }A,B\ \textbf{的比值远小于 }\rho;\ \textbf{上确界只由**最优可观测量**达到}}$$

---

## §3 结构推论：**为什么「下界难」（`[T]$`）**

### 3.1 任何关联子给出的是**上界**

**对任意 `A,B$` 与任意 `a$`：`|\langle AT^aB\rangle_c|\le\|A\|\|B\|\rho^a$` ⇒**

$$\boxed{\ m\ \le\ -\frac1a\ln\frac{\big|\langle AT^aB\rangle_c\big|}{\|A\|\|B\|}\qquad(\textbf{上界，不是下界})\ }$$

**⇒ 这是 L3 的**根本原因**：`m$` 是 max，任何「具体观测量的关联子」都只能**小于**那个 max，故给的是**上界**。**

### 3.2 为什么变分原理帮不上

**变分原理（`\rho=\sup_\varphi\langle\varphi|T|\varphi\rangle/\langle\varphi|\varphi\rangle$`）与 L14 是**同一个 max** 的两种写法。**
**⇒ 要证 `m\ge m_0a$`（即 `\rho\le1-m_0a$`），必须证**一个 max 很小** —— 这是**全局**陈述；而变分原理只能通过**给出**一个测试向量来**下界**那个 max。**

$$\boxed{\ \textbf{方向表}\quad\begin{cases}\textbf{给出测试向量/观测量}&\Rightarrow\ \rho\ \textbf{的下界}\ \Rightarrow\ m\ \textbf{的上界}\quad(\textbf{已有，易})\\ \textbf{证明对所有测试向量都小}&\Rightarrow\ \rho\ \textbf{的上界}\ \Rightarrow\ m\ \textbf{的下界}\quad(\textbf{GAP-2 所需，难})\end{cases}\ }$$

**⇒ 与 R5 §3 的结论一致，但本轮给了**更根本**的表述：难的不是「方向」，而是**「证明一个极大值小」的全局性**。**

---

## §4 与已有引理的关系（`[T]$`）

| 引理 | 与 L14 的关系 |
|---|---|
**L2′（`m\le m_{\rm eff}(k)$`）** | 取 `A,B$` 为「最优」前的**具体**选择 ⇒ 只给 `\le$` 一侧 |
**L3（有限 `k$` 只给上界）** | **L14 ⇒ L3**（max 刻画 ⇒ 任何具体对 `(A,B)$` 都是上界） |
**L12（`n$`-点聚类，上界 `\|A\|\|B\|e^{-m|a|}$`）** | **同一个不等式的两个用法**：L12 用它做聚类（给定 `m$`），L14 用它反解 `m$` 的上界 |
**R33 定理 32（`\rho^k$` sharp）** | `a$`-步版本：`\sup_{A,B,a}|\langle AT^aB\rangle_c|/(\|A\|\|B\|)=\rho^a$`（取 `a=1$` 即 L14） |

**⇒ L14 是 L3/L12/R33-32 的**共同根据**。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 定理 33（`m=-\ln\sup|\langle ATB\rangle_c|/(\|A\|\|B\|)$）** | **`[T]$`** |
**§2 数值（4000 随机 vs 最优：`0.0997$` vs `0.9$` 等）** | **`[T]$`** |
**§3.1 任何关联子只给上界** | **`[T]$`** |
**§3.2 方向表（给测试向量 ⇒ `\rho$` 下界；证全局小 ⇒ `\rho$` 上界）** | **`[T]$`** |
**§4 L14 ⇒ L3 的根本原因** | **`[T]$`** |
**(I1)、(I3f)** | **`[U]$`** |

---

## §6 下一手

**由 §3.2，GAP-2 的难点被精确定位为：**证明一个极大值 `\rho(T_a)$` 小于 `1-m_0a$`。****

**⇒ 这是**全局**陈述（对所有可观测量），不是「找一个好的」能解决的。**

**⇒ 7 类路线的失败（R12 §3 + R36）在此有一个统一解释：它们都在**给测试向量**（⇒ `\rho$` 下界、`m$` 上界），除了 Cheeger（R9–R11，它也是等价改写）与幂律界（R1，方向过强）。**

**⇒ 下一轮：把 L14 同步进 `FORK4-R14`（新增 L14）与 R12 §3 的「统一解释」。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ m\ =\ -\ln\ \sup_{\|A\|,\|B\|\le1}\frac{\big|\langle A\,T B\rangle_c\big|}{\|A\|\,\|B\|}\qquad(\textbf{极大值刻画})}$$

$$\boxed{\ \textbf{任何关联子都给出 } m\ \textbf{的上界}（L3\ \textbf{的根本原因}）;\qquad \textbf{GAP-2 需证「一个 max 很小」——全局陈述}\ }$$

**⇒ 本轮给 L3 一个**根本**的根据：`m$` 是**极大值**，所以「给测试向量」只能得 `m$` 的上界；下界需要「证全局小」。**

$$\boxed{\ \text{Clay 未证。}\ \textbf{Clay}(SU(2))\Longleftarrow(H\text{-UV})\wedge(I3f)\ \text{（两条 }[U]\text{）。}\ }$$
