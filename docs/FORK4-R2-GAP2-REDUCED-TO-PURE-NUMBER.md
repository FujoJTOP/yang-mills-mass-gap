# 分叉4 · 第 2 轮：**`(E)$` 不是独立缺口** —— GAP-2 归约为**一条纯数命题**，并给出「可用界」的精确窗口

> 分叉4（goal `goal-433d8102`）。第 1 轮把 GAP-2 拆成 `(E)$`（指数率）+ `(P)$`（前因子）。**本轮证明 `(P)\Rightarrow(E)$`，故 `(E)$` 不是独立缺口；GAP-2 归约为 `(P)$` 一条。**

---

## §1 引理（`(P)\Rightarrow(E)$`，`[T]$`）

**设 `(P)$`：`m_{\rm lattice}(\beta)/a(\beta)\to C\in(0,\infty)$`。**
**由渐近自由 `a(\beta)=c_1\Lambda^{-1}e^{-\beta/(8b_0)}\beta^{b_1/(2b_0^2)}(1+o(1))$：**

$$m_{\rm lattice}\ =\ C\,a\,(1+o(1))\ =\ Cc_1\Lambda^{-1}\,e^{-\beta/(8b_0)}\,\beta^{b_1/(2b_0^2)}\,(1+o(1))$$

**⇒ 直接读出**

$$\boxed{\ c_m=\frac{1}{8b_0}=2.6917102912,\qquad q=\frac{b_1}{2b_0^2}\qquad\textbf{即 } (E)\ \textbf{成立}\ }$$

**⇒ `(E)$` 是 `(P)$` 的**推论**，不是独立条件。**

$$\boxed{\ \textbf{GAP-2}\ \Longleftrightarrow\ (P):\quad \lim_{\beta\to\infty}\frac{m_{\rm lattice}(\beta)}{a(\beta)}\in(0,\infty)\ }$$

**⇒ GAP-2 归约为**一条纯数命题**：`m_{\rm phys}/\Lambda_{\rm YM}=C$` 是有限非零纯数。**
**⇒ 这删掉了第 1 轮 `(E)$` 那一栏（`[U]\to[T]$，给定 `(P)$`）。**

---

## §2 「可用界」的精确窗口（`[T]$`）

**设 `m_{\rm lattice}\ge e^{-c\beta}\beta^{-p}$`。要与 `(P)$` 相容（即要能推出 `m\ge m_0a$`），必须**

$$\boxed{\ c\ \le\ \frac{1}{8b_0}\ =\ 2.6917102912\ }$$

**理由：`a\sim e^{-\beta/(8b_0)}\beta^{q_a}$`。若 `c\gt1/(8b_0)$`，则 `e^{-c\beta}\ll a$` ⇒ 界**弱于** `a$` ⇒ 推不出 `m\ge m_0a$`。**

### 2.1 这解释了**为什么已有的所有严格界都不够**

| 界 | 指数率 `c$` | 有效? |
|---|---|---|
**强耦合簇展开** | **幂律**（`c=0$` 但 `p\gt0$`） | ✗（定理 7：`m\ge c\beta^{-p}\Rightarrow` **平凡**） |
**红外界 `m\ge-\ln\tanh(4\beta_t)$** | `c=8\beta_t$`（`\beta_t$` 固定 ⇒ 太大） | ✗（弱于 `a$`） |
**congruence 界 `m\ge m(K)-\beta\,{\rm range}(V)$** | 负 | ✗（`\beta\gtrsim1$` 即为负） |
**Birkhoff–Hopf `m\ge 2e^{-2N\beta_t}$**（`N=4L^4$`） | **`c=2N$`**（**体积依赖！**） | ✗（`N\to\infty$` 时 `c\to\infty$`） |

$$\boxed{\ \textbf{四个已有界全部落在窗口外。窗口是 } c\le2.6917\ \textbf{且非幂律。}\ }$$

**⇒ 这给出一条**精确的目标**：任何能证 GAP-2 的界，其指数率**必须**是 `1/(8b_0)$`。**
**⇒ 而 `1/(8b_0)$` 恰是**一圈 β-函数系数** ⇒ 界**只能**来自跑动耦合/量纲湮灭。**

### 2.2 反面：太强的界也会失败

**若 `c\lt1/(8b_0)$`（如 `c=1$`），则 `m\ge e^{-\beta}\gg a$` ⇒ 结合非平凡性上界 `m\le Ca$` 会**矛盾** ⇒ 该界**不能成立**（或理论平凡）。**

$$\boxed{\ \textbf{可用窗口是单点 } c=1/(8b_0)\textbf{（加正确幂次 }q\textbf{）};\ \textbf{两侧都失败}\ }$$

---

## §3 双向界的必要性（`[T]$`，结构）

**`(P)$` 是**双向**命题 `\liminf\gt0$` 且 `\limsup\lt\infty$`：**

| 方向 | 数学内容 | 方法 |
|---|---|---|
`\liminf m_{\rm lattice}/a\gt0$` | **上界** `\lambda_2\le 1-c\,a$`（谱隙） | 需要新的正性/谱工具 |
`\limsup m_{\rm lattice}/a\lt\infty$` | **下界** `\lambda_2\ge 1-C\,a$`（非平凡性） | **变分原理**（构造好的试探函数） |

**⚠️ 变分原理给的是 `\lambda_2\ge\inf_\varphi\langle\varphi|T|\varphi\rangle$` ⇒ **只给 `\limsup` 那一侧**（非平凡性）。**
**⇒ 难的一侧是 `\liminf$`（质量隙本身）。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 `(P)\Rightarrow(E)$` ⇒ GAP-2 `\Longleftrightarrow(P)$`** | **`[T]$`** |
**GAP-2 归约为一条纯数命题 `C=m_{\rm phys}/\Lambda$** | **`[T]$`（结构）** |
**§2 可用界的窗口 `c\le1/(8b_0)$` 且非幂律** | **`[T]$`** |
**四个已有界全部在窗口外** | **`[T]$`** |
**§3 双向界结构；`\limsup$` 侧可用变分** | **`[T]$`（结构）** |
**(P) 本身** | **`[U]$`** |
**GAP-2** | **`[U]$`** |

---

## §5 下一手

**由 §3，`(P)$` 的两侧分开攻：**

1. **`\limsup$` 侧（非平凡性，较易）：** 用**变分原理**构造一个规范不变、与真空正交的试探函数 `\varphi$`，算出 `\langle\varphi|T|\varphi\rangle/\langle\varphi|\varphi\rangle\ge1-Ca$`。**这一步是**可算的**，且**不依赖**任何未证命题（变分原理是 `[T]$`）。**
   **⇒ 若能证，就把 `(P)$` 的**上界**侧变成 `[T]$`。**
2. **`\liminf$` 侧（质量隙）：** 需要**谱隙**的界，且指数率必须 `=1/(8b_0)$`。**这是 Clay 的核，本轮不动。**

**⇒ 下一轮：做第 1 条 —— 显式构造试探函数 `\varphi$` 并算 Rayleigh 商。**

**⚠️ 边界：第 1 条只给 `\limsup$`（非平凡性），**不**给质量隙；GAP-2 的 `[U]$` 状态不变。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{GAP-2}\ \Longleftrightarrow\ (P):\ \frac{m_{\rm lattice}}{a}\to C\in(0,\infty)\qquad(\textbf{一条纯数命题})}$$

$$\boxed{\ \textbf{可用界的窗口}:\ m\ge e^{-c\beta}\beta^{-p}\ \text{有效} \iff c=\frac{1}{8b_0}=2.6917102912\ \text{且}\ p=q;\quad \textbf{两侧都失败}}$$

**⇒ 本轮把 GAP-2 从「两条（指数率+前因子）」压成「一条（纯数 `C$`）」，并给出**可用界的精确窗口**——四个已有界（簇展开、红外界、congruence、Birkhoff）**全部**落在窗口外，且**原因可命名**（幂律 / 率太大 / 体积依赖）。**

**⇒ 这是本轮唯一可写下来的数学内容；`(P)$` 仍 `[U]$`。**

$$\boxed{\ \text{Clay 未证。下一手 = 用变分原理攻 }(P)\ \text{的 }\limsup\ \text{侧（非平凡性），这一步不依赖未证命题。}\ }$$
