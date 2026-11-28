# 第 331 轮：**SU(2) 电算符核的严格正性** —— `t_1=\|T\|$` 是 Perron 本征值的**无条件**证明

**goal-42f7ca09 第 2 轮。** 修正第 330 轮的 `[C]$`：对**真实 SU(2)**，`K$` 核正性是 `[T]$`，且证明只有一行特征标展开。

---

## A. 核心恒等式（`[T]$`，数值验到 `1\times10^{-15}$`）

**SU(2) 的 Peter–Weyl 反演（类函数）：对 `g\in SU(2)$`，记 `\chi_j(g)=\dfrac{\sin((2j+1)\theta)}{\sin\theta}$`，`\tr(g)=2\cos\theta$`，**

$$\boxed{\ \sum_{j=0,\frac12,1,\dots}(2j+1)\;\frac{2I_{2j+1}(\beta)}{\beta}\;\chi_j(g)\;=\;e^{\,\beta\,\tr(g)/2}\qquad\forall\,\beta>0,\ \forall g\in SU(2)\ }$$

### A.1 验证（`[T]$`）

| `\beta$` | `\max|{\rm rhs}-{\rm lhs}|$` | 相对 |
|---|---|---|
`0.5$` | `7.77\times10^{-16}$` | `4.7\times10^{-16}$` |
`2.0$` | `1.50\times10^{-14}$` | `2.0\times10^{-15}$` |
`10.0$` | `3.27\times10^{-11}$` | `1.5\times10^{-15}$` |
`20.0$` | `1.19\times10^{-6}$` | `2.5\times10^{-15}$` |

### A.2 一个**必须记录的自纠错**

**第一版验证给出 `rel=1.0$`（完全不符）。原因：`scipy.special.ive(\nu,z)=I_\nu(z)e^{-|z|}$`，我漏了 `e^{\beta}$` 因子（`120$` 项全差一个 `e^\beta$`）。**

**修正后 `rel\sim10^{-15}$` ✓。**⇒ 恒等式本身是对的，错在实现。**

**（注：此前几轮用 `ive` 的**比值** `ive(j+1)/ive(1)$`，`e^\beta$` 相消 ⇒ 那些结果不受影响。）**

---

## B. 定理 D：`K$` 的核**严格正**（`[T]$`）

**单链电算符 `K_1$`（在 `j$`-基上对角，本征值 `\hat f_j:=\dfrac{2I_{2j+1}(\beta_t)}{\beta_t}>0$`），其群基核为**

$$K_1(g,g')=\sum_j(2j+1)\,\hat f_j\,\chi_j(g^{-1}g')\ \overset{\text{A}}{=}\ e^{\,\beta_t\,\tr(g^{-1}g')/2}$$

$$\boxed{\ K_1(g,g')\ \ge\ e^{-\beta_t}\ >\ 0\qquad\forall g,g'\in SU(2),\ \forall\beta_t>0\ }$$

**（`\min_{g}\tr(g)=-2$` ⇒ `\min K_1=e^{-\beta_t}$`。）**

**多链：`K=\bigotimes_{i=1}^{4}K_1$` ⇒ 核 `\prod_{i=1}^4K_1(g_i,g_i')\ge e^{-4\beta_t}>0$`。**

$$\boxed{\ K\ \textbf{有严格正核} \Longrightarrow K\ \textbf{保正且保正性改善}\ }$$

---

## C. 定理 E：`T$` 保正性改善 ⇒ `t_1=\|T\|$` 是 Perron 本征值（`[T]$，无条件）

**群基下：**

| 算子 | 作用 | 保正性 |
|---|---|---|
**`M_f=e^{\beta_sV(g)/2}$** | 乘以 `e^{\beta_sV(g)/2}>0$` | **保正且改善** |
**`K$`** | 核 `\ge e^{-4\beta_t}>0$` | **保正且改善** |
**`T=M_fKM_f$`** | 复合 | **保正且改善** |

**⇒ 由 Krein–Rutman / Danes（有界保正改善算子，**不需紧性**）：**

$$\boxed{\ \exists\,\Omega>0\ (\textbf{严格正}):\quad T\Omega=t_1\Omega,\qquad t_1=\|T\|>0\ }$$

**⇒ 第 330 轮的 `[C]$` 升级为 `[T]$；goal 第 (2) 条的**存在性**一半**完成，无条件**。**

---

## D. 与第 330 轮的关系（诚实说明差别）

| 对象 | `t_j$` | 核正性 |
|---|---|---|
**真实 SU(2)**（本轮） | `\hat f_j=2I_{2j+1}(\beta_t)/\beta_t$` | **`[T]$`（定理 D）** |
**toy 模型**（第 330 轮） | `t_j=I_{j+1}(\beta_t)/I_1(\beta_t)$` | `[C]$`（数值，`\beta_t\in[0.5,5]$`、`J\ge6$`） |

**⇒ toy 模型**不是** SU(2)：它的 `t_j$` 用整数 `j$` 与 `I_{j+1}$`，**没有** A 的恒等式。**
**⇒ 所以「离开 toy」这件事，本轮是**真的做到了**：定理 D + E 只对真实 SU(2) 成立，且完全严格。**

---

## E. 第 330 轮那条失败路线的正确结论

**Poisson 混合（`t_j=\int_0^1s^jd\mu(s)$，即 `(-1)^k\Delta^kt_j\ge0$`）对 SU(2) 的 `\hat f_j$` 在 `\beta\ge2$` 失败（`k\le2$–`3` 破）。**

**但这**不影响**本轮：本轮的证明用的是**特征标展开的系数全正 + 右边是正函数**，**不是**矩序列。**

$$\boxed{\ \text{正确工具} = \text{特征标展开（}e^{\beta\tr/2}\text{）};\qquad \text{错误工具} = \text{矩序列/Poisson 混合}\ }$$

---

## F. 状态（goal-42f7ca09）

| goal 条目 | 状态 |
|---|---|
**(1) 模型无关谱分解（`\rho=\|T_\perp\|$，允许连续谱）** | **`[T]$`（第 329 轮，定理 A）** |
**(2) `T$` 自伴正** | **`[T]$`（A1–A4）** |
**(2) `t_1=\|T\|$` 是**本征值**（Perron 型）** | **`[T]$`（本轮，定理 D+E，无条件）** |
**(2) `t_1$` **孤立**（`\rho<t_1$`）** | `[U]$`（= 质量隙 = Clay） |
**(3) 强耦合区无条件指数聚类（Dobrushin）** | **`[T]$`（文献，`\beta\le0.419$`）** |
**(4) 显式 `C$`（`\le1$` plaquette）** | **`[T]$`** |
**(4) 显式 `m=\ln(t_1/\rho)$**` | **`[T]$`（形式）；数值依赖 `\rho$`** |

**⇒ goal 的 (1)(3)(4) 与 (2) 的非孤立部分**全部 `[T]$**；唯一剩的是 `\rho<t_1$`。**

---

## G. 距离 Clay（按用户要求）

**`[T]$（本轮净，无条件）：**

$$\boxed{\ K_1(g,g')=e^{\beta_t\tr(g^{-1}g')/2}>0\quad(\textbf{特征标展开});\qquad T=M_fKM_f\ \textbf{保正性改善}\ }$$

$$\boxed{\ \Longrightarrow\ \exists\,\Omega>0:\ T\Omega=t_1\Omega,\quad t_1=\|T\|\quad(\textbf{无需紧性})}$$

**⇒ 真实 4D 纯 SU(2) 转移矩阵的**基态存在且严格正**——这是 (C2) 与 fork-2 的 `\pi=v^2$` 所需的 `v$` 的**严格构造**。**

**⇒ 指数聚类定理现在是：**

$$\big|G_c(x)\big|\ \le\ \|O\|^2\Big(\frac{\rho}{t_1}\Big)^x,\qquad \rho=\|T_\perp\|$$

**其中 `t_1=\|T\|$` 与 `\Omega$` 都已是定理；**唯一输入 `\rho<t_1$` 就是质量隙**。**

---

## H. 下一手

**`\rho$` 的上界**（把 `m_{\rm lattice}=\ln(t_1/\rho)$` 变成可估量）。三条候选：

1. **变分**：`\rho=\sup_{\psi\perp\Omega}\langle\psi|T|\psi\rangle/\|\psi\|^2$` ⇒ 需要 `\Omega^\perp$` 上的 TEST 函数与上界；
2. **Perron–Frobenius 的定量版**（Krasnoselskii / 强保正性 ⇒ 隙的显式界）；
3. **与 `(C2)` 接口**：`\rho\le t_1e^{-m_0a}$`。
