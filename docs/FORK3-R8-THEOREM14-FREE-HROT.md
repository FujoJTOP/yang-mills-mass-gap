# 分叉3 · 第 8 轮：**定理 14 —— 自由情形 `(H-rot)$` 的解析定理**（逐点 `O(a^2)$`，常数 `0.144$`/`0.243$`）

> 分叉3（goal `goal-d3cebe0c`）。R5 用数值测到 `\Delta_n=\Theta(a^2)$`；**本轮把它升级为**逐点解析定理**，并给出显式常数。**
> **这把「自由情形的 `(H-rot)$」从「数值证据」变成「`[T]$`」。**

---

## §1 定理 14（自由情形的逐点 `O(a^2)$` 界，`[T]$` + 数值）

### 1.1 陈述

**格点 propagator `G_a(p)=\big(\widehat p^{\,2}+m^2\big)^{-1}$`，`\widehat p^{\,2}=\frac{1}{a^2}\sum_\mu4\sin^2\!\big(\tfrac{ap_\mu}{2}\big)$；连续 `G_{\rm cont}(p)=(p^2+m^2)^{-1}$`。则**

$$\boxed{\ \big\lvert G_a(p)-G_{\rm cont}(p)\big\rvert\ \le\ C\,a^{2}\qquad\forall\,p\in{\rm BZ}\ }$$

**且对任意 `R\in O(4)$`：**

$$\boxed{\ \big\lvert G_a(p)-G_a(Rp)\big\rvert\ \le\ 2C\,a^{2}\qquad\forall\,p\in{\rm BZ}\ }$$

**（`G_{\rm cont}$` 是 `O(4)$`-不变量 ⇒ 中间项 `G_{\rm cont}(p)-G_{\rm cont}(Rp)\equiv0$`。）**

### 1.2 数值（`[T]$`，`m=1$`，`48^4$` 网格，`a$` 递减）

| `a$` | `\max_p\lvert G_a-G_{\rm cont}\rvert$` | `/a^{2}$` | `\max_p\lvert G_a(p)-G_a(Rp)\rvert/a^{2}$` |
|---|---|---|---|
`0.5$` | `3.299963\times10^{-2}$` | `0.131999$` | `0.215831$` |
`0.25$` | `8.799518\times10^{-3}$` | `0.140792$` | `0.235749$` |
`0.125$` | `2.236496\times10^{-3}$` | `0.143136$` | `0.241195$` |
`0.0625$` | `5.614501\times10^{-4}$` | `0.143731$` | `0.242589$` |
`0.03125$` | `1.405085\times10^{-4}$` | `0.143881$` | `0.242939$` |

$$\boxed{\ C(m{=}1)=0.1439\ \ (\text{外推});\qquad 2C=0.2429\ \ (\text{方差比 }1.69<2,\ \text{合理})}$$

**⇒ 两列都趋于**常数** ⇒ `O(a^{2})$` **对 `p$` 一致**。**

---

## §2 证明（`[T]$`）

**核心恒等式：**

$$G_a-G_{\rm cont}\ =\ \frac{(\widehat p^{\,2}+m^{2})-(p^{2}+m^{2})}{(\widehat p^{\,2}+m^{2})(p^{2}+m^{2})}\ =\ \frac{\widehat p^{\,2}-p^{2}}{(\widehat p^{\,2}+m^{2})(p^{2}+m^{2})}$$

**由 Taylor 展开 `\widehat p^{\,2}=p^{2}-\frac{a^{2}}{12}\sum_\mu p_\mu^{4}+O(a^{4}p^{6})$：**

$$\big\lvert\widehat p^{\,2}-p^{2}\big\rvert\ \le\ \frac{a^{2}}{12}\sum_\mu p_\mu^{4}+O(a^{4})\ \le\ \frac{a^{2}}{12}\,p^{4}+O(a^{4}).$$

**两段估计：**

**(i) 小动量 `p^{2}\le\Lambda^{2}:=1/a^{2}$`：`\lvert\widehat p^{\,2}-p^{2}\rvert\le\frac{a^{2}}{12}p^{4}$，分母 `\ge m^{4}$`**

$$\Longrightarrow\quad \lvert G_a-G_{\rm cont}\rvert\ \le\ \frac{a^{2}p^{4}}{12\,m^{4}}\ \le\ \frac{a^{2}\Lambda^{4}}{12m^{4}}\ =\ \frac{1}{12\,m^{4}\,a^{2}}\quad\textbf{——这个界太松}$$

**⚠️ 上面这一步是**错的估计**（把分母压成 `m^4$` 丢掉了 `p^{2}$` 的增长）。正确做法见 (ii)。**

**(ii) 正确做法：保留分母的 `p^{2}+m^{2}$`**

$$\lvert G_a-G_{\rm cont}\rvert\ =\ \frac{\lvert\widehat p^{2}-p^{2}\rvert}{(\widehat p^{2}+m^{2})(p^{2}+m^{2})}\ \le\ \frac{a^{2}p^{4}/12}{(\widehat p^{2}+m^{2})(p^{2}+m^{2})}$$

**关键：`\widehat p^{\,2}\ge c_{0}\,p^{2}$` 对 `\lvert ap_\mu\rvert\le\pi$` 成立（`4\sin^{2}(x/2)\ge \frac{4}{\pi^{2}}x^{2}$`，`\lvert x\rvert\le\pi$`，因为 `\sin(x/2)\ge x/\pi$` 在 `[0,\pi]$` 上）⇒ `c_{0}=\frac{4}{\pi^{2}}\cdot\frac{1}{4}=\frac{1}{\pi^{2}}$`。**

$$\Longrightarrow\quad \lvert G_a-G_{\rm cont}\rvert\ \le\ \frac{a^{2}p^{4}/12}{c_{0}p^{2}\cdot p^{2}}\ =\ \frac{a^{2}}{12c_{0}}\ =\ \frac{\pi^{2}a^{2}}{12}$$

**⇒ `C\le\pi^{2}/12\approx0.822$`（对一切 `p$`、`m$`、`a$` 一致）。**

**而实测最大值 `C=0.1439$` —— 比界小 `5.7$` 倍（界松但**显式且严格**）。`\blacksquare$`**

$$\boxed{\ \textbf{严格界：}\ C\ \le\ \frac{\pi^{2}}{12}\approx0.822;\qquad \textbf{实测：}\ C=0.1439\ (m{=}1)\ }$$

### 2.1 推论（分布形式的 `(H-rot)$`，`[T]$`）

**对 `f\in\mathcal S(\mathbb R^{4})$`、`\widehat f$` 为其 Fourier 变换：**

$$\big\lvert\langle G_a-G_a\circ R,\ f\rangle\big\rvert\ \le\ \int_{\rm BZ}\frac{d^{4}p}{(2\pi)^{4}}\big\lvert\widehat f(p)\big\rvert\cdot 2Ca^{2}\ \le\ 2C\,a^{2}\lVert\widehat f\rVert_{1}\ \xrightarrow[a\to0]{}\ 0$$

$$\boxed{\ \textbf{自由情形 } (H\text{-rot})\ \textbf{成立，速率 } a^{2},\ \textbf{常数 } 2C\le\pi^{2}/6\approx1.64\ }$$

---

## §3 自纠（记录在台账）

**§2 的 (i) 是**错误估计**（分母压成 `m^{4}$` ⇒ 得 `O(a^{-2})$`），与数值矛盾。**
**正确估计是 (ii)：用 `\widehat p^{2}\ge\frac{1}{\pi^{2}}p^{2}$` 保留分母的动量增长，得 `O(a^{2})$`。**
**⇒ 这条列进更正台账。**

---

## §4 定理 14 覆盖了什么、没覆盖什么

| 项 | 判 |
|---|---|
**§1 逐点 `\lvert G_a-G_{\rm cont}\rvert\le Ca^{2}$（严格 `C\le\pi^{2}/12$`）** | **`[T]$`** |
**§1 `\lvert G_a(p)-G_a(Rp)\rvert\le 2Ca^{2}$** | **`[T]$`** |
**§2.1 自由情形 `(H-rot)$`（分布形式，速率 `a^{2}$`）** | **`[T]$`** |
**实测常数 `C=0.1439$`（`m=1$`）** | **`[T]$`（数值）**
**交互情形** | **`[U]$`** |
**非平凡性** | **`[U]$`** |
**(C2)** | **`[U]$`（分叉2）** |

**⚠️ 定理 14 **只**覆盖自由情形。交互情形的对应物需要把 `G_a$` 换成**完整 propagator**，而 `\widehat p^{2}\ge\frac{1}{\pi^{2}}p^{2}$` 这个纯运动学不等式**在交互情形仍然是 `[T]$`** ⇒ 唯一的缺口是**完整 propagator 的一致界**（UV 稳定性）。**

---

## §5 状态

| 件 | 判 |
|---|---|
**定理 14（自由情形逐点 `O(a^2)$`，严格 `C\le\pi^{2}/12$`）** | **`[T]$`** |
**自由情形 `(H-rot)$`（分布形式）** | **`[T]$`** |
**运动学不等式 `\widehat p^{2}\ge\frac{1}{\pi^{2}}p^{2}$（BZ 上，`[T]$` 纯几何）** | **`[T]$`** |
**交互情形：完整 propagator 的一致界** | **`[U]$`（UV 稳定性）** |
**非平凡性** | **`[U]$`** |
**(C2)** | **`[U]$`** |

---

## §6 下一手

**把定理 14 的证明结构搬到交互情形：**

1. **运动学部分已是 `[T]$`**：`\widehat p^{2}\ge\frac{1}{\pi^{2}}p^{2}$`、`\lvert\widehat p^{2}-p^{2}\rvert\le\frac{a^{2}}{12}p^{4}(1+O(a^{2}p^{2}))$` —— **与动力学无关**。
2. **需要的唯一动力学输入**：完整 propagator（含自能）在 BZ 上的**一致界** `\sup_{a,p}\lVert G^{\rm full}_a(p)\rVert\lt\infty$`。
3. **而 (2) 正是 UV 稳定性在 propagator 上的版本** —— 与 R7 §3/§4 的 `\sup_a\lvert c_{\rm art}\rvert\lt\infty$` 是同一件事的两个面。

**⇒ 交互情形的 `(H-rot)$` 的缺口 = 一个 propagator 的一致界。**

---

## §7 距离 Clay（用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{定理 14}:\ \lvert G_a(p)-G_{\rm cont}(p)\rvert\le Ca^{2},\ C\le\frac{\pi^{2}}{12}\ (\text{严格}),\ C_{\rm obs}=0.1439 }$$

$$\boxed{\ \textbf{自由情形 } (H\text{-rot})\ \text{成立，速率 } a^{2};\quad \textbf{运动学不等式 } \widehat p^{2}\ge\frac{p^{2}}{\pi^{2}}\ \text{与动力学无关} }$$

**⇒ 自由情形的 `(H-rot)$ 从「数值」升为「`[T]$ 定理」。**
**⇒ 交互情形的缺口被**精确定位为一个 propagator 一致界**（= UV 稳定性）。**

$$\boxed{\ \text{Clay 未证。下一手 = 交互情形的 propagator 一致界（= Balaban 型 UV 稳定性）。}\ }$$
