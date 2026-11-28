# 第 356 轮：**更正标度** —— `Q$` 在平坦流形附近是**二次**的 ⇒ `m\sim(\beta_s/\beta_t)^{1/2}$`，不是 `\beta_s^{1/3}$`

**goal-c4de6ecc 第 7 轮。**

---

## A. 数值事实（`[T]$`）

**取平坦流形上一点 `\theta_\mu=t_\mu n$`（`\sum t_\mu^2=1$`、`n=e_z$`），横向扰动 `\delta_\mu\perp n$`：**

| `\epsilon$` | `Q$` | `Q/\epsilon^2$` | `Q/\epsilon^4$` |
|---|---|---|---|
`0.3$` | `4.872\times10^{-2}$` | `0.5413$` | `6.01$` |
`0.1$` | `4.960\times10^{-3}$` | `0.4960$` | `49.6$` |
`0.03$` | `4.417\times10^{-4}$` | `0.4908$` | `545$` |
`0.01$` | `4.904\times10^{-5}$` | **`0.4904$`（收敛）** | `4904$` |
`0.003$` | `4.413\times10^{-6}$` | **`0.4903$`** | `54479$` |

$$\boxed{\ Q\ \sim\ \epsilon^2\qquad(\textbf{二次！不是四次})\ }$$

**解析预言（`[T]$`）：**

$$Q\big(t_\mu n+\epsilon\delta_\mu\big)=\frac{\epsilon^2}{8}\sum_{\mu<\nu}\big|t_\mu\delta_\nu-t_\nu\delta_\mu\big|^2+O(\epsilon^3)$$

**数值比 `Q/(\epsilon^2Q_{\rm quad})`：`1.0116\ (\epsilon{=}0.1),\ 1.00012\ (\epsilon{=}0.01),\ 1.0000012\ (\epsilon{=}0.001)$ ⇒ `\to1$` ✓**

**⇒ 第 353/354/355 轮的"四次"只对 `\theta\to0$`（`t=0$`，平坦流形的**退化点**）成立；**在 `t\neq0$` 处 `Q$` 是**二次**的。**

---

## B. 为什么会这样（`[T]$`）

**`Q=\frac18\sum|\theta_\mu\times\theta_\nu|^2`。平坦流形上 `\theta_\mu\times\theta_\nu=0$`。**

**扰动后 `\theta_\mu\times\theta_\nu\approx(t_\mu\delta_\nu-t_\nu\delta_\mu)\times n$`——**一阶**（`\delta$` 的一次）⇒ 平方是**二次**。**

**在 `t=0$` 处，`\theta_\mu\times\theta_\nu=\epsilon^2\delta_\mu\times\delta_\nu$`——**二阶** ⇒ 平方是**四次**（第 350 轮的 Hessian=0 即此）。**

$$\boxed{\ \textbf{四次仅在 } t=0 \textbf{ 这个退化点};\quad t\neq0 \textbf{ 处二次}\ }$$

---

## C. 正确的标度（`[T]$`）

**有效问题：`E=\beta_s\langle Q\rangle+\frac{2}{\beta_t}\langle p^2\rangle$`，`\langle Q\rangle\approx c_h u$`（`u=\langle\delta^2\rangle$`，`c_h=\frac18\sum|t_\mu\hat\delta_\nu-t_\nu\hat\delta_\mu|^2$`）。**

**不确定性 `\langle p^2\rangle\ge\frac{1}{4u}$` ⇒ 最小化 `\beta_sc_hu+\frac{2}{4\beta_tu}$`：**

$$u_*=\sqrt{\frac{1}{2\beta_s\beta_tc_h}},\qquad E_*=\sqrt{\frac{2\beta_sc_h}{\beta_t}}$$

$$\boxed{\ m_{\rm lattice}\ \sim\ \Big(\frac{\beta_s}{\beta_t}\Big)^{1/2}\qquad(\textbf{谐振标度})\ }$$

**⇒ `m_{\rm phys}=m_{\rm lattice}\beta_t/2\sim\frac12(\beta_s\beta_t)^{1/2}$`。**

**沿连续轨迹 `\beta_t\sim2e^{2.69171\beta_s}$`：`m_{\rm phys}\propto e^{1.346\beta_s}$ ⇒ `\to\infty$`。**

$$\boxed{\ \textbf{连续极限平凡（结论不变）；标度由 } \beta_s^{1/3}\ \textbf{更正为 } \beta_s^{1/2}\ }$$

---

## D. 与数据的对照（`[T]$`，`jm=6$`、`\beta_t=2$`）

| `\beta_s$` | `(\beta_s/2)^{1/2}$` | `m_{\rm data}$` | 比 |
|---|---|---|---|
`4$` | `1.414$` | `0.2968$` | `0.210$` |
`6$` | `1.732$` | `0.2358$` | `0.136$` |
`8$` | `2.000$` | `0.6624$` | `0.331$` |
`12$` | `2.449$` | `2.3241$` | `0.949$` |

**⇒ 比从 `0.14$` 升到 `0.95$` ⇒ **渐近未达**（`c_h$` 的常数、以及"谷"都影响）。**

**⚠️ 与 `\beta_s^{1/3}$` 的对照（第 355 轮）：`12^{1/3}=2.289$`，比 `1.015$`——两者在这一点上都能"解释"，**单点无法区分**。**

---

## E. 状态

| 件 | 判 |
|---|---|
**`Q\sim\epsilon^2$` 于平坦流形附近（`t\neq0$`）** | **`[T]$`（数值 + 解析）** |
**`Q\sim\epsilon^4$` 于 `t=0$`** | **`[T]$`（第 350 轮 Hessian=0）** |
**`m\sim(\beta_s/\beta_t)^{1/2}$`** | `[C]$`** |
**第 355 轮的 `\beta_s^{1/3}$`** | **更正** |
**连续极限平凡** | `[C]$`（结论不变）** |

---

## F. goal 四条

| 条目 | 答案 |
|---|---|
**(1)** `W_{\max}(\infty)=6$`、不被 `L^2$` 取到 | **`[T]$`** |
**(2)** 顶本征空间维数 / 二重简并 | `[U]$`** |
**(3)** `K$` 在顶空间是否标量 | **`[T]$`（截断）；极限下否** |
**(4)** `m(\beta_s\to\infty)$` | **`[C]$`：`\sim(\beta_s/\beta_t)^{1/2}$` 增长 ⇒ 连续极限平凡** |

---

## G. 下一手

1. **`c_h$` 对 `t$`、`\hat\delta$` 的依赖**：`c_h=\frac18\sum|t_\mu\hat\delta_\nu-t_\nu\hat\delta_\mu|^2$`——最小化它（最软的横向模式）⇒ 物理隙由最小 `c_h$` 决定。
2. **`t$` 的动力学**：`t$` 沿平坦流形变化时 `Q=0$`，能量只来自 `K$` ⇒ 需算 `K$` 在 `t$` 上的有效势。
3. **第 345 轮简并**仍未解释。
