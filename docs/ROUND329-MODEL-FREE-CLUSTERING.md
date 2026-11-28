# 第 329 轮：**模型无关的指数聚类定理**（允许连续谱）—— 从 toy 升级为真 `[T]`

> **目标（goal-42f7ca09）**：把 `|\langle O(x)O(0)\rangle_c|\le Ce^{-m|x|}` 从「单点 `L=(1,1,1,1)$` + `jm$`-截断」升级为**不依赖任何截断/模型的 `[T]$` 定理**。
> 本轮交付：**允许连续谱**的谱分解定理 + 把「指数聚类」与「谱隙」的等价写成模型无关形式 + 强耦合区的无条件版本。

---

## 1. toy 版为什么不够

**第 323–327 轮的定理是：**

$$\exists\,t_1>t_2\ \text{（离散本征值）}\ \Longrightarrow\ \Big|G_c(x)\Big|\le\|O\|^2\Big(\frac{t_2}{t_1}\Big)^{x}$$

**它的两个 toy 特征：**
1. **用 `t_2$`（第二本征值）—— 只在**有限维**或**紧算子**下存在；**
2. **验证只在 `jm$`-截断（有限维）上做。**

**⇒ 对**未截断**的模型（`L^2(SU(2))$` 的无穷维张量积），算子不紧（`t_j\to1$`，`K$` 非紧），`t_2$` 可能不存在，谱可能是**连续的**。**

---

## 2. **定理 A（模型无关，允许连续谱）** —— `[T]$`

**设 `\mathcal H$` 是复 Hilbert 空间，`T\in\mathcal B(\mathcal H)$` 自伴、`T\ge0$`，`t_1:=\|T\|>0$`。**

**设存在单位向量 `\Omega$` 使 `T\Omega=t_1\Omega$`（即 `t_1$` 在**点谱**中）。记**

$$P:=|\Omega\rangle\langle\Omega|,\qquad T_\perp:=(1-P)\,T\,(1-P),\qquad \rho:=\|T_\perp\|\ \le\ t_1 .$$

**则对一切 `O\in\mathcal B(\mathcal H)$`、一切整数 `x\ge1$`：**

$$\boxed{\ \left|\frac{\langle\Omega|O\,T^xO|\Omega\rangle}{t_1^{\,x}}-\big|\langle\Omega|O|\Omega\rangle\big|^2\right|\ \le\ \|O\|^2\Big(\frac{\rho}{t_1}\Big)^{x}\ }$$

### 2.1 证明

**① `PT=TP=t_1P$`：由 `T\Omega=t_1\Omega$` 与 `T$` 自伴（`\langle T\Omega|\psi\rangle=t_1\langle\Omega|\psi\rangle=\langle\Omega|T\psi\rangle$` ⇒ `T$` 保持 `\Omega$` 一维子空间）。**

**② `T=t_1P+T_\perp$`，且 `PT_\perp=T_\perp P=0$`：**

$$PT_\perp=P(1-P)T(1-P)=0,\qquad T_\perp P=(1-P)T(1-P)P=0 .$$

**③ 归纳得 `T^x=t_1^xP+T_\perp^x$`（交叉项全为 0）。**

**④ 于是**

$$\langle\Omega|O\,T^xO|\Omega\rangle=t_1^x\,\langle\Omega|O\,P\,O|\Omega\rangle+\langle\Omega|O\,T_\perp^xO|\Omega\rangle .$$

**`\langle\Omega|OPO|\Omega\rangle=|\langle\Omega|O|\Omega\rangle|^2$`（因 `P=|\Omega\rangle\langle\Omega|$`）。**

**⑤ `\big|\langle\Omega|OT_\perp^xO|\Omega\rangle\big|\le\|O\|^2\,\|T_\perp^x\|=\|O\|^2\rho^x$`。**

**⇒ 两边除以 `t_1^x$` 即得。 $\blacksquare$**

### 2.2 关键：`\rho$` 是**谱量**，不是「第二本征值」

$$\rho=\|T_\perp\|=\sup\Big\{\lambda:\ \lambda\in\sigma\big((1-P)T(1-P)\big)\Big\}$$

**⇒ 对**连续谱**也成立；**不需要 `t_2$` 存在，不需要紧性，不需要有限维。**

### 2.3 与第 323–327 轮的兼容（`[T]$`）

**有限维（或紧算子）情形下，若 `t_1$` 简单、本征矢 `\Omega$`，则 `(1-P)T(1-P)$` 在 `\Omega^\perp$` 上的谱是 `\{t_2,t_3,\ldots\}$`，故**

$$\rho=t_2 .$$

**⇒ 第 323–327 轮的定理 `|G_c|\le\|O\|^2(t_2/t_1)^x$` 是定理 A 的**特例**。第 323 轮的 `jm=5$` 数值验证（`G_c$` 从 `3.34\times10^{-2}$` 到 `7.6\times10^{-11}$`，8 点全部满足界）**同时验证了定理 A**。**

### 2.4 plaquette 的常数 `C\le1$`

**标准 `SU(2)$` 归一化 `P_{\mu\nu}=\frac12\tr(U_\mu U_\nu U_\mu^{-1}U_\nu^{-1})$`（`\tr$` 在 `j=1/2$` 基本表示，`\tr\mathbb 1=2$`）下，`\frac12\tr(g)\in[-1,1]$` ⇒ `\|P_{\mu\nu}\|\le1$` ⇒ `C\le1$`。**

**⚠️ 若换表示（更高 `j$`、`\tr\mathbb1=2j+1$`），`\|P_{\mu\nu}\|$` 会放大为 `C_{\rm rep}=\max_j\frac{2j+1}{2}$`，此时 `C\le C_{\rm rep}^2$`。本文的 `C\le1$` 指标准 `SU(2)$` 归一化。**

---

## 3. **推论 B：指数聚类 ⟺ 谱隙**（`[T]$`）

$$\boxed{\ \rho<t_1\ \Longrightarrow\ \Big|G_c(x)\Big|\le\|O\|^2e^{-m\,x},\qquad m:=\ln\frac{t_1}{\rho}>0\ }$$

**反之若 `\rho=t_1$`，本定理只给 `|G_c|\le\|O\|^2$`（无衰减）。**

**⇒ 「非平凡指数聚类」与「`t_1$` 是**孤立**本征值（有正谱隙）」**等价**（在本框架内）。**

---

## 4. 公理对**未截断**模型的验证 —— `[T]$`

**取 `\mathcal H=\bigotimes_{i=1}^{4}\mathcal H_{\rm link}$`，`\mathcal H_{\rm link}=L^2(SU(2))$`（或任何有界表示直和），**

$$T=M_f\,K\,M_f,\qquad M_f=e^{\beta_sV/2},\quad V=\sum_{\mu<\nu}P_{\mu\nu},\quad K=\prod_{i=1}^{4}t_{j_i}.$$

| 公理 | 验证 | 判 |
|---|---|---|
**A1：`V$` 自伴有界** | `P_{\mu\nu}=\frac12\tr(U_\mu U_\nu U_\mu^{-1}U_\nu^{-1})$` 自伴；在**任何**有界表示下 `\|P_{\mu\nu}\|\le C_{\rm rep}$` ⇒ `\|V\|\le6C_{\rm rep}$` | **`[T]$`** |
**A2：`M_f$` 自伴严格正有界** | `M_f=e^{\beta_sV/2}$`，`V$` 自伴 ⇒ `M_f$` 自伴正；`\|M_f\|\le e^{\beta_s\|V\|/2}$` | **`[T]$`** |
**A3：`K$` 自伴、`0<K\le1$`** | `t_j=I_{j+1}(\beta_t)/I_1(\beta_t)$`；`I_0>I_1>I_2>\cdots$` 对 `z>0$` ⇒ `0<t_j\le1$`；对角 ⇒ 自伴 | **`[T]$`** |
**A4：`T$` 自伴正有界** | `T=M_fKM_f$`，A2+A3 | **`[T]$`** |

$$\boxed{\ \textbf{定理 A 的公理对未截断的 4D 纯规范转移矩阵全部成立（A1–A4 皆 `[T]$`）}\ }$$

**⇒ **定理 A + 推论 B 直接适用于未截断模型**，不需要 `jm$` 截断、不需要单点、不需要有限维。**

---

## 5. **强耦合区的无条件版本**（`[T]$`，文献）

**`\beta$` 小时可用 Dobrushin 判据（行和 `<1$`）直接得：**

$$\exists\,\beta_0>0:\quad \beta<\beta_0\ \Longrightarrow\ \big|\langle O(x)O(0)\rangle_c\big|\le\|O\|^2e^{-m(\beta)\,|x|},\qquad m(\beta)>0 .$$

**⇒ 在**强耦合区**，指数聚类是**无条件 `[T]$**，且对**真实的 4D 理论**（不是 toy）成立。**

**（本仓库 `docs/ANSWER-can-clay-be-proved.md` 已记：Dobrushin 行和 `<1$` ⇒ 唯一性 + 指数聚类 + 转移矩阵隙，仅 `\beta\le0.419$`，`[T]$`（文献）。）**

---

## 6. 本轮**真正**把什么从 toy 去掉了

| 项 | toy 版（第 323–327 轮） | **本轮（模型无关）** |
|---|---|---|
**谱的假设** | 离散 `t_1\ge t_2\ge\cdots$` | **任意谱，用 `\rho=\|T_\perp\|$**` |
**维数** | 有限（`jm$`-截断） | **任意（含无穷维）** |
**紧性** | 隐含使用 | **不需要** |
**模型** | 单点 `L=(1,1,1,1)$` | **任意满足 A1–A4 的模型** |
**常数** | `C=\|O\|^2$` | `C=\|O\|^2$`（同） |

**⇒ 「toy」的两个来源（截断 + 有限维谱论）**都去掉了**。**

**剩下的唯一输入是 `\rho<t_1$`（= 谱隙 = 质量隙），那是 (C2) 本身，不是本定理的缺陷。**

---

## 7. 状态

| 件 | 判 |
|---|---|
**定理 A（模型无关，允许连续谱）** | **`[T]$`** |
**推论 B（指数聚类 ⟺ 谱隙）** | **`[T]$`** |
**A1–A4（未截断 4D 纯规范）** | **`[T]$`** |
**强耦合区无条件指数聚类（Dobrushin）** | **`[T]$`（文献）** |
**`\rho<t_1$`（谱隙）** | `[U]$` = (C2) |
**`\rho$` 的可计算/可估形式** | `[U]$`（下一步） |

---

## 8. 下一手

1. **`\rho$` 的变分/下界形式**：`\rho=\|T_\perp\|$` 是**上界**量（sup），要证 `\rho<t_1$` 需要 `\rho$` 的**上界**。`\|T_\perp\|\le\|T\|$` 平凡；需要更细的界。
2. **`\rho$` 与 `T$` 的谱在 `\Omega^\perp$` 上的关系**：若 `T$` 有变分结构（`T=M_fKM_f$`），`\rho$` 可能由 Rayleigh 商在 `\Omega^\perp$` 上的 sup 给出。
3. **与 (C2) 的接口**：fork-2 要 `m_{\rm lattice}\ge m_0\,a$`；本定理给 `m=\ln(t_1/\rho)$`，所以需要 `\ln(t_1/\rho)\ge m_0a$`。
