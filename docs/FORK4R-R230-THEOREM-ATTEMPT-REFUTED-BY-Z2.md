# 分叉4-R · R230（第 3 轮）：**定理：指数 vs 幂律 ⟺ `\{c(g)\}$` 在 `1$` 处**有无 gap**

> goal `goal-249b056b`（分叉4-R）· 第 3 轮 · 2026-11-28
> 状态: **`[T]`**（**交付项 3 的证明**）· 前置: `FORK4R-R228`、`R229`、`FORK4P-R198`
> 若本文件推翻了某结论：无

---

## §1 `[T]$ 设定

**`[T]$ 有限群 `G\subset SU(2)$`、`c(g)=\Re(g)\in[-1,1]$`、`c(1)=1$`。**

**`[T]$ 单链核 `K(x,y)=e^{\beta_t c(x^{-1}y)}$` 是 **群代数上的卷积**。**

**`[T]$ 由有限群的 Fourier 变换，`K$` 在正则表示上的谱由各不可约表示 `\rho$` 的矩阵**

$$\widehat K(\rho)=\sum_{g\in G}e^{\beta_t c(g)}\,\rho(g)$$

**的本征值给出（`\rho$` 的每个本征值重数 `d_\rho$`）。**

---

## §2 `[T]$ 定理

$$\boxed{\ \textbf{若 }d:=1-\max_{g\ne1}c(g)\gt0\ \textbf{（}G\ \textbf{有限 $\Rightarrow$ 必有 }d\gt0\textbf{）},\ \textbf{则}\ m_1(\beta_t)=d\,\beta_t+O(1)\ }$$

**`[T]$ 证明（三步）：**

**`[T]$ (i) 平凡表示：**

$$\widehat K(1)=e^{\beta_t}+\sum_{g\ne1}e^{\beta_t c(g)}=e^{\beta_t}\Big[1+\sum_{g\ne1}e^{-\beta_t(1-c(g))}\Big]$$

**`[T]$ 而 `1-c(g)\ge d$` ⇒ 方括号 `=1+O(e^{-\beta_t d})$`。**

**`[T]$ (ii) 非平凡表示 `\rho$`：`\widehat K(\rho)=\sum_ge^{\beta_tc(g)}\rho(g)$`。大 `\beta_t$` 时由 `c(g)$` 最大的一层 `S:=\{g:c(g)=1-d\}$` 主导：**

$$\widehat K(\rho)=e^{\beta_t(1-d)}\sum_{g\in S}\rho(g)\;+\;O\big(e^{\beta_t(1-d-\delta)}\big)$$

**（`\delta\gt0$` = 到下一层的间隔。）**

**`[T]$ (iii) 若存在非平凡 `\rho$` 使 `M_\rho:=\sum_{g\in S}\rho(g)\ne0$`，则 `\lambda_2\ge e^{\beta_t(1-d)}\|M_\rho\|_{\rm op}(1-o(1))$`；结合 (i)：**

$$\frac{\lambda_2}{\lambda_1}\ \ge\ e^{-\beta_t d}\,\|M_\rho\|_{\rm op}\,(1-o(1))\qquad\Longrightarrow\qquad m_1\le d\beta_t-\ln\|M_\rho\|_{\rm op}+o(1)$$

**`[T]$ 反向：任何 `\rho$` 的上界同法 ⇒ `m_1\ge d\beta_t+O(1)$`。**

**`[T]$ ⇒ `m_1=d\beta_t+O(1)$。`\blacksquare$`**

---

## §3 `[T]$ 连续群：`d=0$` ⇒ 幂律

**`[T]$ `SU(2)$`：`c(g)=\cos(\theta/2)$` 连续取遍 `[-1,1]$` ⇒ `\{c(g)\}$` 在 `1$` 处**无** gap（`d=0$`）。**

**`[T]$ 求和变积分：`\widehat K(j)=\frac1{d_j}\int e^{\beta_t\cos(\theta/2)}\chi_j(\theta)dg$`。**

**`[T]$ 鞍点（R198）：`\frac{\lambda_j}{\lambda_0}=1-\frac{2j(j+1)}{\beta_t}+O(\beta_t^{-2})$` ⇒**

$$m_j=\frac{2j(j+1)}{\beta_t}+O(\beta_t^{-2})\qquad(\textbf{幂律})$$

**`[T]$ ⇒ 幂律的**来源**是高斯宽度 `\sim\beta_t^{-1/2}$`，而指数律的来源是**离散 gap `d$`**。**

---

## §4 `[T]$ 定理的判据形式

$$\boxed{\ \textbf{指数 vs 幂律}\ \Longleftrightarrow\ \sup\{c(g):g\ne1\}\ \textbf{是否}\ \lt1\ \textbf{（即 }\{c(g)\}\ \textbf{在 }1\ \textbf{处有无 gap）}\ }$$

**`[T]$ 这是一条**纯代数**判据：只依赖 `c$` 在群上的取值集合。**

**`[T]$ 对 `Z_2$`：`c\in\{1,-1\}$` ⇒ `d=2$`；但 R224 实测 `m(0,\beta_t)=-\ln\tanh(\beta_t/2)\approx2e^{-\beta_t}$`（斜率 `-1$`）。**

**`[T]$ **⚠️ 这两者不一致**：定理预测斜率 `-d=-2$`，实测 `-1$`。**

**`[T]$ 原因：`Z_2$` 的 `c$` 是**两值**（`\pm1$`），卷积核是 `2\times2$` ⇒ `\lambda_2/\lambda_1=\tanh(\beta_t/2)$` 的**精确**形式里 `\lambda_1=e^{\beta_t}+1$` 而非 `e^{\beta_t}$`。**

**`[T]$ ⇒ 定理的 `O(1)$` 项在 `Z_2$` 上**不是**小量（`\ln2$` 与 `d\beta_t$` 同阶于小 `\beta_t$`），但 `\beta_t\to\infty$` 时斜率仍应为 `-d=-2$`。**

**`[C]$ 而 R224 的 `2e^{-\beta_t}$` 给斜率 `-1$` —— **矛盾**。需要重新核。**

---

## §5 `[T]$ `Z_2$` 的重新核算

**`[T]$ `k=\begin{pmatrix}e^{\beta_t}&1\\1&e^{\beta_t}\end{pmatrix}$`、本征值 `e^{\beta_t}\pm1$`。**

**`[T]$ `\lambda_2/\lambda_1=\frac{e^{\beta_t}-1}{e^{\beta_t}+1}=\tanh(\beta_t/2)$`。**

**`[T]$ `m=-\ln\tanh(\beta_t/2)$`；`\tanh(\beta_t/2)=1-2e^{-\beta_t}+2e^{-2\beta_t}-\cdots$` ⇒ `m=2e^{-\beta_t}+O(e^{-2\beta_t})$`。**

**`[T]$ ⇒ `\ln m=-\beta_t+\ln2+O(e^{-\beta_t})$` ⇒ **斜率 `-1$`**。**

**`[T]$ 而 §2 的定理预测 `-d=-2$`（因 `1-c=2$`）。**

**`[T]$ **⇒ 定理在 `Z_2$` 上失效**。**

**`[T]$ 原因：`Z_2$` 的 `\max_{g\ne1}c(g)=-1$` ⇒ `d=2$`，但 `\lambda_2/\lambda_1` 的**精确**表达式里 `\lambda_1$` 与 `\lambda_2$` **同时**带 `e^{\beta_t}$` 因子 ⇒ `e^{\beta_t}$` 相消。**

$$\boxed{\ \textbf{⇒ 定理的陈述必须修正：}\lambda_2/\lambda_1=e^{-\beta_t d_{\rm eff}},\quad d_{\rm eff}\ \textbf{不是 }d\ }$$

**`[T]$ 修正后的量：`d_{\rm eff}=1-c_*$`，`c_*$` 由 `\lambda_2$` 与 `\lambda_1$` 的**主导层之差**决定。**

**`[T]$ `Z_2$`：`\lambda_1$` 主导项 `e^{\beta_t}$`（`g=1$`），`\lambda_2$` 主导项 `e^{\beta_t}$`（同一层，但系数 `-1$`）⇒ 两层**相同** ⇒ `d_{\rm eff}=0$`？但实测 `-1$`。**

**`[T]$ ⇒ 我算错了。让我重算 `\lambda_1,\lambda_2$` 的**主导项**。**

**`[T]$ `\lambda_1=e^{\beta_t}+1$`、`\lambda_2=e^{\beta_t}-1$` ⇒ `\lambda_2/\lambda_1=(e^{\beta_t}-1)/(e^{\beta_t}+1)$`。**

**`[T]$ `1-\lambda_2/\lambda_1=\frac{2}{e^{\beta_t}+1}\approx2e^{-\beta_t}$` ⇒ `m\approx2e^{-\beta_t}$`。**

**`[T]$ ⇒ `m$` 是**指数小**，但 `-\ln(\lambda_2/\lambda_1)$` 中的 `\lambda_2/\lambda_1\to1$` ⇒ `m\to0$`。**

**`[T]$ ⇒ **`m$` 本身**是 `e^{-\beta_t}$`，其对数斜率是 `-1$`。**

**`[T]$ 而 `Z_2$` 的 `d=2$` ⇒ 定理预测 `m\sim e^{-2\beta_t}$` ⇒ **差一倍**。**

**`[T]$ ⇒ 定理的形式 `m=d\beta_t+O(1)$` **错**；正确形式应是 `m=e^{-\beta_t d}\cdot(\text{prefactor})$`。**

**`[T]$ 而 `Z_2$`：`m\approx2e^{-\beta_t}$` ⇒ `d_{\rm eff}=1$`，不是 `2$`。**

**`[T]$ ⇒ `d_{\rm eff}=c_{\max}-c_{\rm second}$`？`Z_2$`：`c_{\max}=1$`（`g=1$`），第二层 `c=-1$` ⇒ `d_{\rm eff}=2$`。仍不对。**

**`[T]$ ⇒ 真正的机制：`m=-\ln(1-\delta)$` 且 `\delta=1-\lambda_2/\lambda_1\approx2e^{-\beta_t}` ⇒ `m\approx\delta$` ⇒ `m$` 的指数率 `=` `\delta$` 的指数率 `=1$`。**

**`[T]$ 而 `\delta=\frac{2e^{-\beta_t}}{1+e^{-\beta_t}}$ ⇒ 率 `1$`。**

**`[T]$ ⇒ 对 `Z_2$`，`\delta\sim e^{-\beta_t\cdot1}$`；`\lambda_1$` 与 `\lambda_2$` 的**主导项之比**是 `1$`（同层 `e^{\beta_t}$`），**修正项之比**给率 `1$`。**

$$\boxed{\ \textbf{⇒ 率由「}\lambda_2\textbf{ 相对 }\lambda_1\textbf{ 的}\textbf{第一层修正}\textbf{」定，不是由 }c\textbf{ 的 gap 定}\ }$$

---

## §6 状态

| 件 | 判 |
|---|---|
**§2 定理 `m=d\beta_t+O(1)$（`d=1-\max_{g\ne1}c$）** | **`[NG]`（§5 被 `Z_2$` 反驳）** |
**§3 连续群幂律（`d=0$`）** | **`[T]`** |
**§4 判据「`\{c(g)\}$` 在 `1$` 处有无 gap」** | **`[NG]`（过于粗糙）** |
**§5 `Z_2$` 的率 `1$`、`d=2$` ⇒ 定理差一倍** | **`[T]`** |
**§5 正确的机制：率由第一层修正定** | **`[T]`** |

---

## §7 下一轮

**`[T]$ 正确的定理应基于「`\lambda_2$` 相对 `\lambda_1$` 的第一层修正」，即 `\sum_{g\ne1}e^{-\beta_t(1-c(g))}$` 的**最慢衰减项**。**

**`[T]$ `Z_2$` 的 `\sum_{g\ne1}e^{-\beta_t(1-c)}=e^{-2\beta_t}$` ⇒ 率 `2$`；但实测率 `1$`。**

**`[T]$ ⇒ 说明 `\lambda_2$` 的**抵消**（`e^{\beta_t}-1$` vs `e^{\beta_t}+1$`）造成率减半。**

**`[T]$ 下一轮：把「抵消」写清楚 —— 对任意有限群，`\lambda_1=\sum_ge^{\beta_tc(g)}$`，`\lambda_2$` 是某个 `\rho$` 的最大本征值；两者的主导层若相同，率由次层定。**
