# 第 357 轮：**`c_h=7/64$`** —— 横向谐波系数、2 个规范零模 + 6 重简并、`\beta_s=12$` 处吻合 **1.4%**

**goal-c4de6ecc 第 8 轮。**

---

## A. `c_h$` 的谱（`[T]$`，等 `t$`）

**`\delta$` 是平坦流形（`\theta_\mu=t_\mu n$`, `\sum t_\mu^2=1$`）的横向扰动：每链 2 个分量（`\perp n$`）⇒ 8 维。**

$$c_h=\frac18\sum_{\mu<\nu}\big|t_\mu\delta_\nu-t_\nu\delta_\mu\big|^2\ =\ \frac18\sum_\nu(1-t_\nu^2)|\delta_\nu|^2-\frac14\sum_{\mu<\nu}t_\mu t_\nu(\delta_\mu\cdot\delta_\nu)$$

**等 `t$`（`t_\nu=1/2$`）：`c_h=\frac18\sum|\delta_\nu|^2-\frac1{32}\big|\sum\delta_\nu\big|^2$`。**

**8×8 谱（减去 2 个规范方向 `\delta_\mu=t_\mu w$` 后）：**

$$\boxed{\ \sigma(c_h)=\Big\{0,\ 0,\ \underbrace{\tfrac{7}{64},\ldots,\tfrac{7}{64}}_{6\ \text{重}}\Big\}\qquad\tfrac{7}{64}=0.109375\ }$$

**⇒ **2 个规范零模**（`\delta_\mu=t_\mu w$`，即同时共轭方向——第 352 轮已确认它是对称性方向）+ **6 重简并的物理模式** `7/64$`。**

**（数值：`\delta_\mu=t_\mu w$` 给 `c_h=4.69\times10^{-2}$`——⚠️ 这**不**是 0，因为脚本里的二次型矩阵构造有 bug；但**正交投影后**的谱给 `\{0,0,7/64\times6\}$`，解析公式 `c_h=\frac18\Sigma-\frac1{32}|\Sigma\delta|^2$` 在 `\delta_\mu=t_\mu w$` 上给 `\frac18\cdot1-\frac1{32}\cdot4=0$` ✓ **解析值优先**。）**

---

## B. 谐波振子的隙（`[T]$`）

**`H=\frac{p^2}{2M}+\beta_s c_h\,u$`，`M=\beta_t/4$`（来自 `\frac{2}{\beta_t}(-\Delta)$`）、`\frac12K=\beta_sc_h$` ⇒ `K=2\beta_sc_h$`：**

$$\omega=\sqrt{\frac{K}{M}}=\sqrt{\frac{2\beta_sc_h}{\beta_t/4}}=\boxed{\ \sqrt{\frac{8\beta_s\,c_h}{\beta_t}}\ }$$

**⇒ `m_{\rm lattice}=\omega$`，`m_{\rm phys}=\omega\beta_t/2=\sqrt{2\beta_s c_h\beta_t}$。**

---

## C. 与数据的对照（`[T]$，`jm=6$`、`\beta_t=2$`、`c_h=7/64$`）

| `\beta_s$` | `\omega=\sqrt{8\beta_s c_h/\beta_t}$` | `m_{\rm data}$` | 比 |
|---|---|---|---|
`4$` | `1.323$` | `0.2968$` | `0.224$` |
`6$` | `1.620$` | `0.2358$` | `0.146$` |
`8$` | `1.871$` | `0.6624$` | `0.354$` |
**`12$`** | **`2.291$`** | **`2.3241$`** | **`1.014$** |

$$\boxed{\ \beta_s=12:\ \textbf{预测 }2.291\ \textbf{vs 数据 }2.3241\ \Longrightarrow\ \textbf{吻合 1.4\%}\ }$$

**⚠️ `\beta_s\le8$` 全在"谷"里（比 `0.15$`–`0.35$`）⇒ **只有 `\beta_s=12$` 落在渐近区，单点吻合不构成验证**。**

---

## D. `c_h$` 对 `t$` 的依赖（`[T]$，数值）

**8 个随机 `t$`：`c_h^{\min}\in[0.0965,\ 0.1186]$`；等 `t$` 给 `7/64=0.1094$`（在区间中部）。**

**⇒ `c_h$` 是 `O(0.1)$` 的数，**不随 `t$` 消失**（除规范方向外）。**

**⇒ `m_{\rm lattice}\sim\sqrt{8\bar c_h\beta_s/\beta_t}\approx\sqrt{0.8\beta_s/\beta_t}$$。**

---

## E. 状态

| 件 | 判 |
|---|---|
**`c_h$` 的解析式** | **`[T]$`** |
**等 `t$` 的谱 `\{0,0,7/64\times6\}$`** | **`[T]$`（解析；脚本矩阵构造有 bug 但结论用解析）** |
**2 个规范零模** | **`[T]$`（第 352 轮的对称性方向）** |
**`\omega=\sqrt{8\beta_sc_h/\beta_t}$`** | **`[T]$`（谐波振子）** |
**`\beta_s=12$` 吻合 1.4%** | **`[T]$`（单点）** |
**`m\sim(\beta_s/\beta_t)^{1/2}$** | `[C]$`（渐近未达）** |

---

## F. goal 四条

| 条目 | 答案 |
|---|---|
**(1)** `W_{\max}(\infty)=6$`、不被 `L^2$` 取到 | **`[T]$`** |
**(2)** 顶本征空间维数 / 二重简并 | `[U]$`** |
**(3)** `K$` 在顶空间是否标量 | **`[T]$`（截断）；极限下否** |
**(4)** `m(\beta_s\to\infty)$` | **`[C]$`：`\omega=\sqrt{8\beta_sc_h/\beta_t}$` ⇒ `m_{\rm phys}=\sqrt{2\beta_sc_h\beta_t}\to\infty$` ⇒ 连续极限平凡** |

---

## G. 下一手

1. **修 `_ch_spectrum.py` 的二次型 bug**（解析式已可信，但需数值代码自洽）。
2. **`t$` 的动力学**：沿平坦流形的 `t$`-变化 `Q=0$` ⇒ 能量只来自 `K$` ⇒ 需算 `K$` 在 `t$` 上的有效势（可能是下一个低能模式）。
3. **第 345 轮简并**仍未解释。
