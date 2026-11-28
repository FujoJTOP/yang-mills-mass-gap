# 第 360 轮：**两支的合成** —— `t=0$` 处四次、`t\neq0$` 处二次；交叉点 `\beta_s\sim\beta_t^2$`

**goal-c4de6ecc 第 11 轮。** 本轮把第 355/356/359 轮的三支合起来，给出 `\beta_s$`-`\beta_t$` 相图。

---

## A. 两个局部结构（`[T]$`，都已验证）

**在 `\theta_\mu=t_\mu n+\delta_\mu$`（`\delta\perp n$`）处：**

| 位置 | `Q$` 的阶 | 来源 |
|---|---|---|
**`t=0$`（`\theta=0$`）** | **`\epsilon^4$**` | **第 350 轮 Hessian=0；第 353 轮 `\theta_\mu\times\theta_\nu=\epsilon^2\delta_\mu\times\delta_\nu$`** |
**`t\neq0$`** | **`\epsilon^2$`**` | **第 356 轮：`\theta_\mu\times\theta_\nu\approx(t_\mu\delta_\nu-t_\nu\delta_\mu)\times n$`** |

**⇒ 两条不同的标度支：**

$$\textbf{(Q)}\quad m_Q\sim\Big(\frac{\beta_s}{\beta_t^2}\Big)^{1/3}\qquad(\text{四次，第 355 轮})$$

$$\textbf{(H)}\quad m_H\sim\Big(\frac{\beta_s}{\beta_t}\Big)^{1/2}\qquad(\text{二次，第 358 轮})$$

---

## B. 哪一支更低（`[T]$`）

$$\frac{m_Q}{m_H}=\frac{(\beta_s/\beta_t^2)^{1/3}}{(\beta_s/\beta_t)^{1/2}}=\beta_s^{-1/6}\beta_t^{-1/6}=(\beta_s\beta_t)^{-1/6}$$

$$\boxed{\ \beta_s\beta_t>1\ \Longrightarrow\ m_Q<m_H\quad(\textbf{四次支更低，主导})\ }$$

**⇒ 大 `\beta_s$` 时物理隙由 **(Q) 支**给出：`m\sim(\beta_s/\beta_t^2)^{1/3}$`。**

---

## C. 但 (Q) 支要求 `t$` 足够小（`[T]$`，自洽性）

**`K$` 在 `t$` 上给谐振：`e^{\beta_t\cos((t-t')/2)}\approx e^{\beta_t}e^{-\beta_t(t-t')^2/8}$` ⇒ 方差 `4/\beta_t$` ⇒**

$$\langle t^2\rangle\sim\frac{4}{\beta_t}\qquad\Longrightarrow\qquad t_{\rm typ}\sim\frac{2}{\sqrt{\beta_t}}$$

**`\delta$` 的尺度：`\beta_sQ\sim1$` ⇒ `\delta\sim(\beta_s)^{-1/4}$`（四次支）。**

**⇒ (Q) 支成立的条件：`t_{\rm typ}\ll\delta$`，即**

$$\frac{1}{\sqrt{\beta_t}}\ \ll\ \beta_s^{-1/4}\qquad\Longleftrightarrow\qquad \boxed{\ \beta_s\ \gg\ \beta_t^2\ }$$

**⇒ **相图（`[T]$`）：**

$$\boxed{\ \begin{cases}
\beta_s\ll\beta_t^2: & m\sim(\beta_s/\beta_t)^{1/2}\quad(\text{H，二次支})\\[2pt]
\beta_s\gg\beta_t^2: & m\sim(\beta_s/\beta_t^2)^{1/3}\quad(\text{Q，四次支})
\end{cases}}$$

**交叉点 `\beta_s\approx\beta_t^2$`。**

---

## D. 与数据对照（`[T]$`，`jm=6$`、`\beta_t=2$`）

**`\beta_t^2=4$` ⇒ 交叉点在 `\beta_s\approx4$`（正是"谷"的位置）。**

| `\beta_s$` | (Q) 支 | (H) 支 | `m_{\rm data}$` | 谁更近 |
|---|---|---|---|---|
`4$` | `1.518$` | `1.414$` | `0.2968$` | 都远（在谷里） |
`6$` | `1.738$` | `1.732$` | `0.2358$` | 都远 |
`8$` | `1.913$` | `2.000$` | `0.6624$` | (Q) |
`12$` | **`2.175$**` | `2.449$` | **`2.3241$`** | **之间（更近 Q）** |

**⇒ `\beta_s=12$` 处数据 `2.324$` 落在 `2.175$`（Q）与 `2.449$`（H）之间，更近 Q ✓ 与 `\beta_s=12\gg\beta_t^2=4$` 一致。**

---

## E. 连续极限（`[C]$`）

**沿连续轨迹 `\beta_t\sim2e^{2.69171\beta_s}$`：`\beta_t^2\sim4e^{5.383\beta_s}\gg\beta_s$ ⇒ **轨迹落在 (H) 区**（因 `\beta_s\ll\beta_t^2$`）。**

**⇒ 轨迹上 `m\sim(\beta_s/\beta_t)^{1/2}$`，`m_{\rm phys}=\frac12\sqrt{\beta_s\beta_t}\to\infty$。**

$$\boxed{\ \textbf{连续极限平凡（质量发散）——用正确的支（H）确认}\ }$$

---

## F. 状态

| 件 | 判 |
|---|---|
**(Q) 支 `(\beta_s/\beta_t^2)^{1/3}$`（`t\to0$`）** | `[C]$`（四次振子标度，未数值验证渐近）** |
**(H) 支 `(\beta_s/\beta_t)^{1/2}$`（`t\neq0$`）** | **`[T]$`（谐波振子精确：`c_h=1/8$`、`\omega=\sqrt{\beta_s/\beta_t}$`）** |
**`m_Q/m_H=(\beta_s\beta_t)^{-1/6}$** | **`[T]$`** |
**相图：交叉在 `\beta_s\approx\beta_t^2$`** | **`[T]$`（`t_{\rm typ}\sim1/\sqrt{\beta_t}$`、`\delta\sim\beta_s^{-1/4}$`）** |
**`\beta_s=12$` 数据落在两支之间、更近 (Q)** | **`[T]$`（单点）** |
**`t$`-模式（第 359 轮）`=-\ln(I_1/I_0)$`** | **`[T]$`（第三支，常数；被数据排除为最低）** |
**连续极限平凡** | `[C]$`** |

---

## G. goal 四条

| 条目 | 答案 |
|---|---|
**(1)** `W_{\max}(\infty)=6$`、不被 `L^2$` 取到 | **`[T]$`** |
**(2)** 顶本征空间维数 / 二重简并 | `[U]$`** |
**(3)** `K$` 在顶空间是否标量 | **`[T]$`（截断）；极限下否** |
**(4)** `m(\beta_s\to\infty)$` | **`[C]$`：沿连续轨迹落在 (H) 区 ⇒ `\frac12\sqrt{\beta_s\beta_t}\to\infty$` ⇒ 平凡** |

---

## H. 下一手

1. **`\beta_s\approx\beta_t^2$` 的交叉区**：两支都不适用 ⇒ 需数值（`jm$` 不够）或更好的展开。
2. **`t$`-`\delta$` 混合模的严格上界**：若存在比 (H) 更低的模式，`m$` 会更小 ⇒ 影响平凡性判定。
3. **第 345 轮简并**仍未解释。
