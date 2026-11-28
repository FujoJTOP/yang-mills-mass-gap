# 第 358 轮：**更正 `c_h=1/8$`**（`7/64$` 是坏矩阵的产物）—— 且 `\omega=\sqrt{\beta_s/\beta_t}$`

**goal-c4de6ecc 第 9 轮。** 修好第 357 轮的矩阵 bug，得到干净的结果。

---

## A. 更正：`c_h=1/8$`，不是 `7/64$`（`[T]$`）

**正确二次型（等 `t$`，`t_\nu=1/2$`）：**

$$c_h=\frac18\sum_{\mu<\nu}\big|t_\mu\delta_\nu-t_\nu\delta_\mu\big|^2=\frac18\sum_\nu(1-t_\nu^2)|\delta_\nu|^2-\frac14\sum_{\mu<\nu}t_\mu t_\nu(\delta_\mu\cdot\delta_\nu)$$

**矩阵元：`A_{(\nu,k)(\nu,k)}=\frac18(1-t_\nu^2)$；`A_{(\mu,k)(\nu,k)}=-\frac18t_\mu t_\nu$。**（第 357 轮用的是错误的 `1/16$` 系数。）

**验证：`\max|\,c_h^{\rm direct}-\delta^TA\delta\,|=4.44\times10^{-16}$` ✓**

**谱（等 `t$`）：**

$$\boxed{\ \sigma(c_h)=\Big\{0,\ 0,\ \underbrace{\tfrac18,\ldots,\tfrac18}_{6\ \text{重}}\Big\}\qquad\tfrac18=0.125\ }$$

**规范零模 `\delta_\mu=t_\mu w$`：`c_h=0.000\times10^{0}$`（三个 `w$` 全精确 0）✓**

$$\boxed{\ \textbf{第 357 轮的 }7/64=0.109375\ \textbf{撤回；正确值 }1/8\ }$$

---

## B. 结果：`\omega=\sqrt{\beta_s/\beta_t}$`（`[T]$`，`\frac18$` 与 `8$` 精确抵消）

$$\omega=\sqrt{\frac{8\beta_s c_h}{\beta_t}}\Big|_{c_h=1/8}=\sqrt{\frac{\beta_s}{\beta_t}}$$

$$\boxed{\ m_{\rm lattice}=\sqrt{\frac{\beta_s}{\beta_t}},\qquad m_{\rm phys}=\omega\frac{\beta_t}{2}=\frac{\sqrt{\beta_s\beta_t}}{2}\ }$$

**⇒ 常数 `1$` 与 `\frac12$` 都是**精确的**（无自由参数）。**

---

## C. 与数据对照（`[T]$`，`jm=6$`、`\beta_t=2$`）

| `\beta_s$` | `\omega=\sqrt{\beta_s/2}$` | `m_{\rm data}$` | 比 |
|---|---|---|---|
`4$` | `1.4142$` | `0.2968$` | `0.210$` |
`6$` | `1.7321$` | `0.2358$` | `0.136$` |
`8$` | `2.0000$` | `0.6624$` | `0.331$` |
**`12$`** | **`2.4495$**` | **`2.3241$**` | **`0.949$**` |

**⇒ 仍只有 `\beta_s=12$` 落在渐近区（5% 吻合）；`\beta_s\le8$` 在"谷"里。**

---

## D. 连续极限

$$m_{\rm phys}=\frac{\sqrt{\beta_s\beta_t}}{2}\ \xrightarrow{\ \beta_t\sim2e^{2.69171\beta_s}\ }\ \frac{\sqrt{2\beta_s}\,e^{1.346\beta_s}}{\sqrt2}\to\infty$$

$$\boxed{\ \textbf{连续极限平凡（质量发散）}\ }$$

---

## E. 状态

| 件 | 判 |
|---|---|
**`c_h=1/8$`（谱 `\{0,0,1/8\times6\}$`）** | **`[T]$`（矩阵验证 `4.4\times10^{-16}$`）** |
**规范零模 `c_h=0$` 精确** | **`[T]$`** |
**第 357 轮的 `7/64$`** | **撤回** |
**`\omega=\sqrt{\beta_s/\beta_t}$`** | **`[T]$`（代数恒等）** |
**`m_{\rm phys}=\frac12\sqrt{\beta_s\beta_t}$** | **`[T]$`** |
**`\beta_s=12$` 吻合 5%** | **`[T]$`（单点）** |
**连续极限平凡** | `[C]$`** |

---

## F. goal 四条

| 条目 | 答案 |
|---|---|
**(1)** `W_{\max}(\infty)=6$`、不被 `L^2$` 取到 | **`[T]$`** |
**(2)** 顶本征空间维数 / 二重简并 | `[U]$`** |
**(3)** `K$` 在顶空间是否标量 | **`[T]$`（截断）；极限下否** |
**(4)** `m(\beta_s\to\infty)$` | **`[T]$`（在横向谐波近似下）：`\frac12\sqrt{\beta_s\beta_t}\to\infty$` ⇒ 连续极限平凡（`[C]$`，因近似未数值验证到渐近）** |

---

## G. 下一手

1. **`t$` 的动力学**（沿平坦流形 `Q=0$`，能量只来自 `K$`）：可能是**比横向谐波更低**的模式 ⇒ 会降低 `m$`。
2. **`K$` 在 `t$` 上的有效势**：`-\ln K$` 与 `h=\frac{2}{\beta_t}\sum j(j+1)$` 的对应。
3. **第 345 轮简并**仍未解释。
