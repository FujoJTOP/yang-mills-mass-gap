# 无穷体积版的「聚类 ⟺ 隙」等价：**不需要紧性/离散谱**

> (C1)+(C2) 攻关第 21 轮（goal `goal-7ad12799`）。
> 我第 5 轮（`C1C2-CHAIN.md` §4.1）与跨会话第 334 轮（`goal-a3fca033` 定理 B′）都证了「聚类 ⟺ 隙」，但**都针对紧算子/离散谱**。
> **Clay 要的是无穷体积 + 连续谱。** 本轮把这个等价**去掉紧性假设**，只保留反射正性（`\nu_O\ge0$`）。

---

## §1 定理（`[T]$`，连续谱版）

### 设定

**`\mathcal H$` 是物理 Hilbert 空间（无穷体积也可），`T$` 自伴、`0\le T\le\mathbb 1$`，`\Omega$` 为 `T$` 的本征值 `1$` 的归一化本征矢（真空）。`O$` 有界自伴。**

**连通 2-点函数（转移方向）：**

$$S_O(x)\ :=\ \frac{\langle\Omega|OT^xO|\Omega\rangle}{\ \|T^{x/2}\Omega\|^2\ }\ -\ \big|\langle\Omega|O|\Omega\rangle\big|^2 .$$

**若 `T\Omega=\Omega$`（`\|T\|=1$`），则 `\|T^{x/2}\Omega\|=1$`，上式 `=\langle\Omega|OT^xO|\Omega\rangle-|\langle\Omega|O|\Omega\rangle|^2$`。**

**由反射正性 + 谱定理，存在**有限正测度** `\nu_O\ge0$` 使**

$$S_O(x)\ =\ \int_{[0,\infty)}e^{-\lambda x}\,d\nu_O(\lambda),\qquad \nu_O([0,\infty))\ \le\ \|O\|^2 .$$

**定义**

$$\lambda_{\min}(O)\ :=\ \inf{\rm supp}\,\nu_O\ \in\ [0,\infty] .$$

### 定理

$$\boxed{\ \exists C\lt\infty:\ \big|S_O(x)\big|\le C\,e^{-m x}\ \ \forall x\ge0\qquad\Longleftrightarrow\qquad \lambda_{\min}(O)\ \ge\ m\ }$$

**⚠️ **不需要** `T$` 紧、不需要谱离散、不需要 `t_r$` 离散。**

---

## §2 证明

### (⇐)

**若 `{\rm supp}\,\nu_O\subset[m,\infty)$`：**

$$S_O(x)=\int_{[m,\infty)}e^{-\lambda x}d\nu_O\ \le\ e^{-mx}\int d\nu_O\ \le\ e^{-mx}\|O\|^2 .$$

**⇒ 取 `C=\|O\|^2$` ✓**

### (⇒)

**反设 `\nu_O([0,m))\gt0$`。由于是有限正测度，`\nu_O([0,m-1/k])\nearrow\nu_O([0,m))$` 单调递增（`k\to\infty$`），故 `\exists k$` 使**

$$\nu_O\big([0,m-\tfrac1k]\big)\ \ge\ \tfrac12\nu_O([0,m))=:c\gt0 .$$

**则对一切 `x\ge0$`：**

$$S_O(x)\ \ge\ \int_{[0,m-1/k]}e^{-\lambda x}d\nu_O\ \ge\ e^{-(m-1/k)x}\,\nu_O\big([0,m-\tfrac1k]\big)\ \ge\ c\,e^{-(m-1/k)x} .$$

**与 `S_O(x)\le Ce^{-mx}$` 联立：`c\,e^{x/k}\le C$` 对一切 `x$` ⇒ `x\to\infty$` 矛盾。 $\blacksquare$`**

---

## §3 数值验证（`[T]$`）

### (A) `{\rm supp}\,\nu\subset[m,\infty)$` ⇒ 界成立

**`m=0.7$`，`\nu={\bf 1}_{[m,\infty)}e^{-(\lambda-m)}d\lambda$`（总量 `1$`）：**

| `x$` | `S(x)$` | `Ce^{-mx}$` | 判 |
|---|---|---|---|
`0.5$` | `4.697921\times10^{-1}$` | `7.046881\times10^{-1}$` | **OK** |
`2.0$` | `8.219899\times10^{-2}$` | `2.465970\times10^{-1}$` | **OK** |
`5.0$` | `5.032897\times10^{-3}$` | `3.019738\times10^{-2}$` | **OK** |
`10.0$` | `8.289836\times10^{-5}$` | `9.118820\times10^{-4}$` | **OK** |

### (B) 有 `m$` 以下质量 ⇒ 界**必定失效**

**`\nu=\tfrac12\delta_0+\tfrac12{\bf 1}_{[m,\infty)}e^{-(\lambda-m)}d\lambda$`：**

| `x$` | `S(x)$` | `e^{-mx}$` | **`S/e^{-mx}$** |
|---|---|---|---|
`1.0$` | `6.241463\times10^{-1}$` | `4.965853\times10^{-1}$` | `1.257$` |
`5.0$` | `5.025164\times10^{-1}$` | `3.019738\times10^{-2}$` | `16.64$` |
`10.0$` | `5.000414\times10^{-1}$` | `9.118820\times10^{-4}$` | `548.4$` |
`20.0$` | `5.000000\times10^{-1}$` | `8.315287\times10^{-7}$` | `6.01\times10^{5}$` |
`50.0$` | `5.000000\times10^{-1}$` | `6.305117\times10^{-16}$` | `7.93\times10^{14}$` |

**⇒ `S/e^{-mx}$` 按 `e^{mx}$` 增长 ⇒ 不存在 `Ce^{-mx}$` 型界 ✓**

---

## §4 为什么这一条对 Clay 链重要

**Clay 的 `(C2)$` 是关于**无穷体积**理论的 `\inf({\rm spec}H\setminus\{0\})$`。**

**第 5 轮 / 跨会话第 334 轮的等价依赖 `T$` 紧（有限体积）⇒ 严格说只对**有限**格点成立。**

**本轮去掉紧性 ⇒ 等价直接适用于无穷体积 + 连续谱：**

$$\boxed{\ \textbf{(C2)}\ \Longleftrightarrow\ \exists m_0\gt0:\ S_O(x)\le\|O\|^2e^{-m_0 x}\ \ \forall x,\ \ \textbf{对所有 }O\ \textbf{（含无穷体积）}\ }$$

**⇒ `(C2)$` 的**等价刻画**在 Clay 所需的设定下成立。**

---

## §5 但这**不**缩小缺口

**定理只把「隙」换成「聚类」，**没有**给出 `m_0>0$` 的证明。**

**⇒ 唯一缺的仍是：**

$$\boxed{\ \inf_{O}\ \lambda_{\min}(O)\ \ge\ m_0\ \gt\ 0\quad(\textbf{与 }a\textbf{ 一致，沿轨迹})\ }$$

**⇒ 与第 19 轮 GAP-2 是同一件事。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§1 定理（无穷体积、连续谱版）** | **`[T]$`** |
**证明只用 `\nu_O\ge0$`（反射正性），不用紧性** | **`[T]$`** |
**数值验证 (A)(B)** | **`[T]$`** |
**`(C2)\iff` 聚类（无穷体积版）** | **`[T]$`** |
**`\inf_O\lambda_{\min}(O)\ge m_0$**` | **`[U]$`** |
**`a\to0$` 一致** | **`[U]$`** |

---

## §7 下一手

**等价已到无穷体积。剩下的是 `\inf_O\lambda_{\min}(O)\ge m_0$` 的**一致下界**。**

**下一轮：检查这条下界在**谱型语言**里是否等价于某个「`L$`-一致的 Poincaré 不等式」——若等价，则至少把问题归到一个更标准的分析命题。**

**（模型限制不变；与分叉 1 的边界见 `docs/FORK-COORDINATION.md`。）**
