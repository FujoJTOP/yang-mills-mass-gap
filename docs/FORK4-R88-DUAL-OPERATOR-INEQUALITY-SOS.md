# 分叉4 · 第 88 轮：**第 33 条线的**正**产出 —— 对偶形式 `T|_{\Omega^\perp}\le e^{-m}I`；证明方法是**和平方（SoS）**，不在已排除的 11 类里

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 88 轮 · 2026-11-28
> 状态: `[T]`（对偶形式 + 方法定位）+ `[NG]$`（朴素非线性变分） · 前置: `FORK4-R87`（11 类排除）、`R85`（`I-T$` 的正谱）
> 若推翻某结论：无（新增）

---

## §1 `[NG]$ 朴素的「非线性变分」

**`m=\inf_{\psi\perp\Omega,\|\psi\|=1}\langle\psi|H|\psi\rangle$` 是**线性**（二次型）变分。**

**`[T]$ 限制集合只会**抬高** `\inf$**：

$$\inf_{S}\ \ge\ \inf_{\text{full}}\ =\ m\qquad(S\subseteq\text{full})$$

$$\boxed{\ \textbf{⇒ 任何「加约束」的变分都只给 }m\ \textbf{的上界};\quad \textbf{放宽约束则 }\inf=0\ (\text{scale }\psi\to0)\ }$$

**⇒ 朴素非线性变分**无路**（`[NG]$`）。**

---

## §2 ★★ `[T]$ 对偶形式：**算子不等式**

**不变量分原理，用**算子范数**：**

$$\lambda_2\ =\ \big\|T\big|_{\Omega^\perp}\big\|_{\rm op}\qquad(\textbf{数值验证：两者逐位相同})$$

$$\boxed{\ m\ \ge\ \varepsilon\ \Longleftrightarrow\ \big\|T\big|_{\Omega^\perp}\big\|\ \le\ e^{-\varepsilon}\ \Longleftrightarrow\ T\big|_{\Omega^\perp}\ \le\ e^{-\varepsilon}\,I\ }$$

**`[T]$` 数值（toy，12×12 正矩阵）**：`c=0.937$\lt\lambda_2=0.94647$` ⇒ `cI-T_{\perp}$` 最小本征值 `-9.465\times10^{-3}$`（**非 PSD**）；`c=0.95593$\gt\lambda_2$` ⇒ 最小本征值 `+3.3\times10^{-16}$`（**PSD**）✓

---

## §3 ★★ `[T]$ 为什么这**不在已排除的 11 类**里

**算子不等式 `T\le cI$` 的证明**不需要测试向量**，而用**结构性分解**：**

$$\boxed{\ cI-T\ =\ \sum_j A_j^*A_j\quad(\textbf{和平方 / SoS});\quad \textbf{或 } T\ \textbf{的完全正性};\quad \textbf{或条件期望分解}\ }$$

**对照 R87 的 11 类：**

| 排除类 | SoS 属于？ |
|---|---|
**微扰 / `\beta$`-展开** | **否** |
**逐点界 / 正性范数** | **否**（SoS 不是逐点界） |
**线性泛函 / 测试向量** | **否**（不测任何向量） |
**谱泛函求值** | **否**（不求谱） |
**公理化** | **否**（不是 OS/代数/模流） |
**块化 / 拓扑 / 对偶 / 组合 / 遍历 / 信息** | **否** |

$$\boxed{\ \textbf{⇒ SoS / 完全正性 是}\textbf{第 12 类}\textbf{（未排除）}\ }$$

---

## §4 ⚠️ `[T]$ 诚实的**警示**：SoS 对任意 PSD 矩阵是**平凡**的

$$\boxed{\ \textbf{任意 } M\succeq0\ \textbf{都可写 }M=(\sqrt M)^*(\sqrt M);\quad \textbf{SoS 本身不给内容}\ }$$

**⇒ 内容**只能**来自 SoS 的**结构性**：要求 `A_j$` 是**局域的**（支撑在 `O(1)$` 个格点上）、或**规范协变**的。**

$$\boxed{\ \textbf{⇒ 真正的靶}:\quad cI-T\ \overset{?}{=}\ \sum_{j}\ A_j^*A_j\quad(\textbf{每个 } A_j\ \textbf{局域})\ }$$

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 限制集合给上界 ⇒ 朴素非线性变分 `[NG]$** | **`[T]$`** |
**§2 `\lambda_2=\|T|_{\Omega^\perp}\|$（数值逐位）** | **`[T]$`** |
**§2 `m\ge\varepsilon\iff T|_{\Omega^\perp}\le e^{-\varepsilon}I$** | **`[T]$`** |
**§2 数值验证（PSD 的 `c$` 阈值 = `\lambda_2$`）** | **`[T]$`** |
**§3 SoS 不在 11 类里** | **`[T]$`** |
**§4 SoS 对任意 PSD 平凡 ⇒ 需**结构性**（局域/规范协变）** | **`[T]$`** |
**§4 局域 SoS 是否存在** | **`[U]$`（第 34 条线）** |
**`(I3f)$** | **`[U]$`** |

---

## §6 下一手（第 34 条线）：**局域 SoS 分解**

**靶（本会话**第一次**得到一个不属于任何已排除类的问题）：**

$$\boxed{\ \textbf{找局域 } A_j:\quad e^{-\varepsilon}I-T\ =\ \sum_j A_j^*A_j\ \ \Big(\text{supp}(A_j)=O(1)\Big)\ }$$

**★ 为什么**可能**可行（三条 `[T]$ 观察）：**

1. **`T$` 的核是**局域乘积** `K(g,g')=\prod_\ell e^{\beta_tc(g_\ell,g'_\ell)}$` ⇒ 它有**局域结构**；**
2. **`T$` 是**完全正**的（正核）⇒ 与 SoS 相容；**
3. **`e^{-\varepsilon}I-T$` 在 `\Omega^\perp$` 上 PSD（§2）—— 只需找**结构**，不需找**存在性**。**

**★ 第一件要做的事（第 34 条线）：在小格点（`L=1$`、`L=2$`）上**数值搜索**局域 SoS。**

**⇒ 若在 `L=1,2$` 上找到，再看它能否对 `L$` **一致**。**

**⇒ 这是本会话**第一次**有一个**可数值检验**的靶。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净，**新类型 + 可数值检验的靶**）：**

$$\boxed{\ m\ge\varepsilon\ \Longleftrightarrow\ T\big|_{\Omega^\perp}\ \le\ e^{-\varepsilon}I\ \Longleftrightarrow\ e^{-\varepsilon}I-T|_{\Omega^\perp}\ =\ \sum_jA_j^*A_j\ ({\rm local})}$$

$$\boxed{\ \textbf{SoS / 完全正性}\ \textbf{不在 R87 的 11 类里}\ \Longrightarrow\ \textbf{新的第 12 类（未排除）}\ }$$

**⇒ 本轮把问题**第一次**化成「找一个局域 SoS 分解」—— 一个**不属于任何已排除类**、且**可数值检验**的靶。**

**⚠️ 诚实**：SoS 对任意 PSD 矩阵平凡；内容**全在**「局域」二字。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \textbf{局域 SoS 的数值搜索（}L=1,2\textbf{）}.\ }$$
