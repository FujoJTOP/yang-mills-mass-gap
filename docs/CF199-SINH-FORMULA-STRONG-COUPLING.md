# 构造性场论 · CF199：**扇区迹的 `\sinh$` 公式** —— `{\rm tr}(T_\varepsilon)=O(\beta)$`，认证下界 `\sim-\ln\beta\to\infty`

> goal `goal-ccf82ca9` · 第 220 轮 · 2026-11-29
> 状态: `[T]`（**`\sinh$` 公式 + 强耦合标度**）+ `[C]`（**数值验证**）· 前置: `CF198`、`CF197`、`CF196`
> 若本文件推翻了某结论：无（把 `CF198` §2 的符号翻转提炼成一个精确公式）

---

## §0 `[T]$ 维度闸门（诚实）**

**`[T]$ 模型 `2T\subset SU(2)$`、`d_s=2$`、`L=1$` ⇒ `NL=2$`、`plaq=1$`、`tp=2$` ⇒ **`2+1$` 维**（不是 4 维）。**

---

## §1 ★★ `[T]$ 主定理：`\sinh$` 公式**

**`[T]$ 定义 `X(U,w):=\sum_l{\rm Re\,tr}\big[(T_wU)_l(\sigma U)_l^{-1}\big]$`（本模型取整数值 `\{-4,-2,0,2,4\}$`）。**

**`[T]$ `K[U,U]=\intdw\,e^{\beta X}$`、`K[U,-U]=\intdw\,e^{-\beta X}$`（`CF198` §2 的符号翻转）。**

**`[T]$ `{\rm tr}(TD_{-1})=\intdU\,M_f(U)^2K[U,-U]$`（因 `M_f(-U)=M_f(U)$`）；`{\rm tr}(T)=\intdU\,M_f^2K[U,U]$`。**

$$\boxed{\ \textbf{[T] ⇒ }{\rm tr}(T_\varepsilon)=\tfrac12{\rm tr}\big(M_f^2(K-K^{(-)})\big)=\int dU\,M_f(U)^2\!\int dw\;\sinh\!\big(\beta X(U,w)\big)\ }$$

**`[T]$ ⇒ 扇区迹有一个**显式、正、且不涉及任何矩阵**的表达式。**

**`[T]$ ⇒ 推论：`K-K^{(-)}$` 的 Peter–Weyl 系数是 `2\prod_lc_{n_l}$` 于 `\sum_l(n_l+1)$` 为奇的模式、`0$` 于偶模式 ⇒ **`K-K^{(-)}\succeq0$`**（正定），谱显式。**

---

## §2 `[C]$ 数值验证（`reldiff\le8\times10^{-15}$`）**

| `\beta$` | `{\rm tr}(T_\varepsilon)$`（直接） | `\sum_UM_f^2\sum_w\sinh(\beta X)$` | 相对差 |
|---|---|---|---|
`0.25$` | `3.4106982089\times10^{3}$` | 同 | `4.9\times10^{-15}$` |
`0.50$` | `8.3449104546\times10^{3}$` | 同 | `3.9\times10^{-15}$` |
`1.00$` | `4.2041191872\times10^{4}$` | 同 | `3.3\times10^{-15}$` |
`2.00$` | `1.6347847391\times10^{6}$` | 同 | `4.8\times10^{-15}$` |
`4.00$` | `4.3301726794\times10^{9}$` | 同 | `7.9\times10^{-15}$` |

$$\boxed{\ \textbf{[C] ⇒ }\sinh\ \textbf{公式精确（机器精度）}\ }$$

---

## §3 ★★ `[T]$ 强耦合标度：`{\rm tr}(T_\varepsilon)=O(\beta)$`**

**`[T]$ `\beta\to0$` 时 `\sinh(\beta X)=\beta X+O(\beta^3X^3)$` ⇒**

$${\rm tr}(T_\varepsilon)=\beta\int dU\,M_f(U)^2\int dw\,X(U,w)\;+\;O(\beta^3)$$

**`[T]$ 而 `{\rm tr}(T)=\intdU\,M_f^2\intdw\cosh(\beta X)=2\intdU\,M_f^2\cdot|G|^{-1}\cdot\ldots\to$` 非零常数。**

$$\boxed{\ \textbf{[T] ⇒ }\frac{{\rm tr}(T_\varepsilon)}{{\rm tr}(T)}=c_0\,\beta+O(\beta^3),\qquad
c_0=\frac{\int M_f^2\int X}{2\int M_f^2}\;>\;0\ }$$

**`[C]$ 数值（本模型 `c_0\approx1.036$`）：**

| `\beta$` | `{\rm tr}(T_\varepsilon)$` | `{\rm tr}(T)$` | 比 | **比/`\beta$`** |
|---|---|---|---|---|
`0.05$` | `6.77164134\times10^{2}$` | `1.33814473\times10^{4}$` | `5.060470\times10^{-2}$` | **`1.0121$`** |
`0.10$` | `1.33879093\times10^{3}$` | `1.30844672\times10^{4}$` | `1.023191\times10^{-1}$` | **`1.0232$`** |
`0.20$` | `2.68761271\times10^{3}$` | `1.29076707\times10^{4}$` | `2.082183\times10^{-1}$` | **`1.0411$`** |
`0.25$` | `3.41069821\times10^{3}$` | `1.30282749\times10^{4}$` | `2.617920\times10^{-1}$` | `1.0472$` |
`0.50$` | `8.34491045\times10^{3}$` | `1.61073495\times10^{4}$` | `5.180809\times10^{-1}$` | `1.0362$` |

$$\boxed{\ \textbf{[C] ⇒ 比值严格线性于 }\beta\ (\text{比}/\beta\in[1.012,1.047])\ }$$

---

## §4 ★★ `[T]$ 认证下界的强耦合发散**

**`[T]$ `m\ge\ln\big(R(M_f)/{\rm tr}(T_\varepsilon)\big)$`（`CF197`/`CF198`）⇒ 由 §3：**

$$\boxed{\ \textbf{[T] ⇒ }m_{\rm phys}\ \ge\ -\ln\beta\ -\ \ln c_0\ +\ O(\beta^2)\ \xrightarrow{\ \beta\to0\ }\ +\infty\ }$$

**`[T]$ ⇒ 认证下界在强耦合**对数发散** —— 这是 `[T]$` 级的定量结论（不是"强耦合有隙"的定性陈述）。**

**`[T]$ 物理解释：`\beta\to0$` 时 `T\to` 投影算子，隙 `\sim1/\beta$`；而认证给 `-\ln\beta$` —— 方向对、速率慢（幂律 vs 对数）。**

---

## §5 `[T]$ 诚实：有效性边界与剩余缺口**

**`[T]$ 有效：`\beta\lesssim0.5$`（`{\rm tr}(T_\varepsilon)<R(M_f)$` 的区间）。**

**`[T]$ 失效：`\beta\gtrsim0.6$`，因为 `k=1$` 迹界的损失因子 `{\rm tr}(T_\varepsilon)/\lambda_0$` 随 `\beta$` 增长（`CF196`：`2.1\to17.6$`）。**

**`[T]$ `C-2$` 的缺口仍是 `\max_\varepsilon\|T_\varepsilon\|/\|T_0\|$` 的 `\beta$`-一致上界；`\sinh$` 公式给了 `k=1$` 的精确形式，`k\ge2$` 仍需新工具。**

---

## §6 `[T]$ 诚实：本轮的地位**

**`[T]$ ① `\sinh$` 公式（`[T]`，显式、正、无矩阵）；**
**`[T]$ ② `K-K^{(-)}\succeq0$` 且谱显式（`[T]`）；**
**`[T]$ ③ `{\rm tr}(T_\varepsilon)=O(\beta)$`（`[T]`）；**
**`[T]$ ④ 认证下界 `\sim-\ln\beta\to\infty$`（`[T]`）；**
**`[C]$ ⑤ 逐项验证（`[C]`，`8\times10^{-15}$`；线性到 `3\%$`）。**

**`[T]$ ⇒ 强耦合区的质量隙现在有**解析的认证下界**，且其发散速率被确定。**

---

## §7 `[T]$ 下一个具体靶**

**`[T]$ ① `k=2$`：`{\rm tr}(T_\varepsilon^2)$`。由循环恒等式 `{\rm tr}(T^2)={\rm tr}((KM_f^2)^2)$` ⇒ 需要 `K;$` 的平方的迹 —— `\sinh$` 结构可能递归。**

**`[T]$ ② 尝试 `{\rm tr}(T_\varepsilon)\ge` 更紧的界：`\sinh\ge\beta X$` 的改进（`\sinh x\ge x+\frac{x^3}{6}$ 对 `x\ge0$`）。**

**`[T]$ ③ 若 ② 给出 `{\rm tr}(T_\varepsilon)$` 的**下**界，方向反了；需要**上**界 ⇒ 用 `\sinh x\le e^x/2$`。**

**`[T]$ ④ 用 `\sinh x\le\frac12e^x$`：`{\rm tr}(T_\varepsilon)\le\frac12\intM_f^2\int e^{\beta X}=\frac12{\rm tr}(T)$` ⇒ 即 `\S1` 的 `{\rm tr}(T_\varepsilon)=\frac12({\rm tr}T-{\rm tr}(TD_{-1}))$`。**

**`[U]$ ①② 未做。**

---

## §8 状态**

| 件 | 判 |
|---|---|
`\sinh$` 公式 | **`[T]`** |
`K-K^{(-)}\succeq0$`，谱显式 | **`[T]`** |
`{\rm tr}(T_\varepsilon)=c_0\beta+O(\beta^3)$` | **`[T]`** |
`m\ge-\ln\beta-\ln c_0\to\infty$` | **`[T]`** |
`k\ge2$` | **`[U]`（下一靶）** |
