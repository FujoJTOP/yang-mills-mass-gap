# 分叉4 · 第 58 轮：**第三种表述 —— Fredholm 零点**（第 7 个 `[T]$` 等价形式）+ 第三族**仍归 A 族**

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 58 轮 · 2026-11-28
> 状态: `[T]`（第 7 等价形式）+ `[T]`/`[NG]$`（第三族判定） · 前置: `FORK4-R14` §2、`FORK4-R37`（L14）、`FORK4-R57`
> 若推翻某结论：无（新增等价形式）

---

## §1 本轮试的**新**路线：**第三族**（算子单调凸 / 非线性能量：`{\rm Tr}$`、`\log\det$`、Fredholm 行列式）

**动机**：`FORK4-R57` 判定 A 族（线性泛函）方向错、B 族（收缩范数）量级错。**第三族 = 非线性的谱泛函。**

---

## §2 `[T]$ 第 7 个等价形式：**Fredholm 零点**

### 2.1 陈述

**令 `T=T_a$`、`\lambda_1=1>\lambda_2\ge\cdots$`、`D(z):=\det(1-zT)$`（Fredholm 行列式）。则 `D$` 的零点恰为 `z_k=1/\lambda_k$`，且**

$$\boxed{\ m_{\rm lattice}\ =\ -\ln\lambda_2\ =\ \ln z_2\qquad(z_2\ \textbf{= 第二小的正零点})}$$

$$\boxed{\ \textbf{(I3f)}\ \Longleftrightarrow\ \ln z_2(a)\ \sim\ C'\,a\qquad(a\to0)$$

### 2.2 `[T]$ 验证（`research/fork4/_fredholm_zeros.py`）

| `\rho=\lambda_2$` | `m=-\ln\rho$` | `z_2=1/\rho$` | `\ln z_2$` | 相等？ |
|---|---|---|---|---|
`0.9$` | `0.10536052$` | `1.1111$` | `0.10536052$` | **✓** |
`0.5$` | `0.69314718$` | `2.0000$` | `0.69314718$` | **✓** |
`0.1$` | `2.30258509$` | `10.0000$` | `2.30258509$` | **✓** |
`0.01$` | `4.60517019$` | `100.0000$` | `4.60517019$` | **✓** |

### 2.3 读法

**`D(z)=\sum_n Z_n z^n$`（`Z_n={\rm tr}(T^n)$` = `n$`-层 slab 的配分函数）⇒ `D$` 的零点是**slab 配分函数的 Fisher 零点**。**

$$\boxed{\ \textbf{(I3f)}\ \Longleftrightarrow\ \textbf{第二个 Fisher 零点落在 } z=1+Ca+o(a)\ }$$

**⚠️ 注意 `z_1=1$` 恒成立（`\lambda_1=1$`）⇒ `D(1)=0$` **总是**。**

---

## §3 `[T]$/`[NG]$` 第三族**仍归 A 族**

### 3.1 迹（`{\rm Tr}$`）方向

$${\rm Tr}(T^p)=1+\lambda_2^p+\cdots\quad\Longrightarrow\quad
\begin{cases}{\rm Tr}(T^p)\ \ge\ 1+\lambda_2^p&\Rightarrow\ \lambda_2\ge({\rm Tr}-1)^{1/p}\ \Rightarrow\ m\ \textbf{上界}\\
{\rm Tr}(T^p)\ \le\ 1+(K-1)\lambda_2^p&\Rightarrow\ \lambda_2\ge\big(\tfrac{{\rm Tr}-1}{K-1}\big)^{1/p}\ \Rightarrow\ m\ \textbf{上界}\end{cases}$$

$$\boxed{\ \textbf{⇒ } {\rm Tr}(T^p)\ \textbf{的两个方向都只给 } m\ \textbf{的上界};\quad {\rm Tr}\ \in\ \textbf{A 族}\ }$$

### 3.2 Jensen 路线（`[NG]$`，但**原因很具体**）

**本想用 Jensen 公式数零点。**核查发现一个**对象错位**：**

$$\widehat D(z):=D(z)-\frac1{1-z}=\sum_{k\ge2}\frac{1}{1-z\lambda_k}\qquad(\textbf{收敛于 }|z|\lt1/\lambda_2=e^m)$$

**`\widehat D$` 在 `z_k=1/\lambda_k$` 处是**极点**，**不是零点** ⇒ **Jensen 数的是零点，用错了对象。**

**⇒ 要对 `1/\widehat D$` 用 Jensen ⇒ 但 `1/\widehat D$` 是**配分函数的倒数**，界它的对数均值**至少与原问题同难**。**

$$\boxed{\ \textbf{⇒ Jensen 路线}\ \textbf{不是}\textbf{一条路线，而是把困难搬进「复 fugacity 的自由能」}\ }$$

---

## §4 状态

| 件 | 判 |
|---|---|
**§2 第 7 等价形式 `m=\ln z_2$** | **`[T]$`（数值四位全中）** |
**§2 `(I3f)\iff$` 第二 Fisher 零点 `=1+Ca$** | **`[T]$`** |
**§3.1 `{\rm Tr}$` 两方向都只给上界** | **`[T]$`** |
**§3.2 Jensen 用于 `\widehat D$` 是对象错位（极点≠零点）** | **`[T]$`** |
**§3.2 `1/\widehat D$` 同难** | **`[NG]$`（该路线）** |
**三族分类：A（方向错）/ B（体积指数）/ C（归 A）** | **`[T]$`（结构）** |
**`(I3f)$** | **`[U]$`** |

---

## §5 下一手

**由 §3，第三族**归 A 族**。三族分类完成：**

$$\boxed{\ \textbf{A（线性泛函）方向错};\quad \textbf{B（收缩范数）体积指数};\quad \textbf{C（谱泛函）}\to\textbf{A}\ }$$

**⇒ 但 §2 给了**新东西**：`(I3f)$` 的第 7 个等价形式（**Fisher 零点位置**）。**

**⇒ 下一轮试：**Fisher 零点的位置**能否由**配分函数的解析结构**（而非平均值）控制 —— 具体地：`Z_n$` 的**正性**（`Z_n>0$`，因它是配分函数）+ **log-凸性**（`Z_n$` 关于 `n$` 的 log-凸性，来自 Hölder）是否给出零点位置的约束。**

**⚠️ `Z_n$` 的 log-凸性是一个**真**的 `[T]$ 性质（Hölder），而零点位置与 log-凸性的关系是**经典**的（Newton 不等式 / 多项式零点）。这是**第四次**尝试非 A/B/C 族的东西。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{(I3f)}\ \Longleftrightarrow\ \ln z_2\ \sim\ C'a\qquad(z_2=\textbf{第二 Fisher 零点 of } D(z)=\det(1-zT))\ }$$

$$\boxed{\ \textbf{第三族}\to\textbf{A 族}（{\rm Tr} 两方向皆上界）;\quad \textbf{Jensen 对象错位（极点}\ne\textbf{零点）}\ }$$

**⇒ 本轮得到 `(I3f)$` 的**第 7 个 `[T]$ 等价形式**（Fredholm/Fisher 零点），并判掉第三族。**

**⇒ 下一手转向**配分函数的解析结构**（`Z_n$` 的 log-凸性 + 零点位置），这是第四条非 A/B/C 的线。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U].\quad \textbf{下一手}:\ Z_n\ \textbf{的 log-凸性与零点位置}.\ }$$
