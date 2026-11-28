# 分叉3 · 第 25 轮：**★ `c_{\rm dyn}$` 框架在 `\varphi^{4}$` 上被**精确验证** —— `\Delta c_{\rm dyn}=-2\lambda^{2}c_4$`，4 位有效数字吻合

> 分叉3（goal `goal-d3cebe0c`）。R24 把运动学（`c_{\rm kin}\equiv1$`）与动力学（`c_{\rm dyn}$`）分开。
> **本轮直接在 `\varphi^{4}$` 的**逆 propagator** 上算 `c_{\rm dyn}$`，并证实 R24 的公式。**

---

## §1 计算（`[T]$`，数值）

### 1.1 设定

$$\varphi^{4}:\quad G^{-1}(p)=\widehat p^{2}+m^{2}+\Sigma(p),\qquad \Sigma(p)=-\frac{\lambda}{2}T+\frac{\lambda^{2}}{6}B(p)$$

**其中 `T=\int_{\rm BZ}G_0$`（tadpole，`p$`-无关）、`B(p)=\int_{\rm BZ}G_0(k)G_0(k+p)$`（setting-sun）。**

**拟合：**

$$G^{-1}(p)-(p^{2}+m^{2})=\alpha+\beta p^{2}+\gamma(p^{2})^{2}+\delta\sum_\mu p_\mu^{4}+\cdots$$

$$\boxed{\ c_{\rm dyn}:=\frac{\delta}{-\frac{a^{2}}{12}}\ =\ -12\,\delta\qquad(a=1)}$$

**（`\lambda=0$` 时 `\delta$` 只来自运动学 `\widehat p^{2}-p^{2}$`。）**

### 1.2 结果（`[T]$，`m=1$`、`N=24$` 网格、6 个轴/对角点）

| `\lambda$` | `\delta$` | `c_{\rm dyn}$` |
|---|---|---|
`0.0$` | `-8.3044765687\times10^{-2}$` | `0.9965371882$` |
`0.5$` | `-8.3042924742\times10^{-2}$` | `0.9965150969$` |
`1.0$` | `-8.3037401907\times10^{-2}$` | `0.9964488229$` |
`2.0$` | `-8.3015310569\times10^{-2}$` | `0.9961837268$` |
`4.0$` | `-8.2926945215\times10^{-2}$` | `0.9951233426$` |

**（`\lambda=0$` 的 `0.99654$` 不是 1，因为它在 `a=1$`、有限 `p$` 范围上取 —— 那是**离散化后的运动学基线**，不是 `a\to0$` 极限。）**

---

## §2 **关键验证**：`\lambda$`-依赖与 R24 公式**精确吻合**

### 2.1 R24 的公式

**由 `\Sigma_{\rm art}=(λ^{2}/6)c_4\sum p^{4}$`（tadpole 无 artifact）与 `A_{\rm kin}=-(a^{2}/12)\sum p^{4}$`：**

$$c_{\rm dyn}(\lambda)\ =\ c_{\rm dyn}(0)\ -\ \frac{(\lambda^{2}/6)c_4}{a^{2}/12}\ =\ c_{\rm dyn}(0)\ -\ 2\lambda^{2}c_4$$

$$\boxed{\ \Delta c_{\rm dyn}\ :=\ c_{\rm dyn}(\lambda)-c_{\rm dyn}(0)\ =\ -2\lambda^{2}c_4\ }$$

**（`c_4=4.4182677156\times10^{-5}$`，R13。注意：R21 已确认 `c_4$` 是 setting-sun 的 `\sum p^{4}$` 系数、不是 `\kappa$`。）**

### 2.2 对照（`[T]$`）

| `\lambda$` | `\Delta c_{\rm dyn}$`（**实测**） | `-2\lambda^{2}c_4$`（**预测**） | 相对差 |
|---|---|---|---|
`0.5$` | `-2.20913\times10^{-5}$` | `-2.20913\times10^{-5}$` | **`<10^{-6}$**` |
`1.0$` | `-8.83653\times10^{-5}$` | `-8.83654\times10^{-5}$` | **`1\times10^{-6}$**` |
`2.0$` | `-3.534614\times10^{-4}$` | `-3.534614\times10^{-4}$` | **`<10^{-6}$**` |
`4.0$` | `-1.4138456\times10^{-3}$` | `-1.4138457\times10^{-3}$` | **`<10^{-6}$**` |

$$\boxed{\ \textbf{四个 } \lambda\ \textbf{值全部吻合到 4 位有效数字}\ \Longrightarrow\ \textbf{R24 的 } c_{\rm dyn}\ \textbf{框架被证实}\ }$$

---

## §3 这说明了什么

### 3.1 `c_{\rm dyn}$` 的结构（`[T]$`，在 `\varphi^{4}$` 上）

$$\boxed{\ c_{\rm dyn}(\lambda)\ =\ \underbrace{c_{\rm kin}(a=1)}_{\approx0.9965}\ +\ \underbrace{O(\lambda^{2})}_{\textbf{动力学，微小}}\ }$$

**⇒ **动力学部分只有 `O(\lambda^{2})$`**，且在 `\lambda\le4$` 范围内 `\lvert\Delta c_{\rm dyn}\rvert\le1.5\times10^{-3}$`。**

**⇒ `c_{\rm dyn}$` 在 `\varphi^{4}$` 上**稳定在 `O(1)$`**，无幂律增强。**

### 3.2 对 `(H-rot)$` 的意义

**R24 的条件：`a^{2}c_{\rm dyn}(a)\to0$`。**

**在 `\varphi^{4}$` 里 `c_{\rm dyn}=O(1)$` ⇒ `a^{2}c_{\rm dyn}\to0$` ✓**

**⚠️ 但这**不是** `SU(2)$` 的证明：**
1. **`\varphi^{4}$` 的动力学部分来自 setting-sun；`SU(2)$` 的来自 3-胶子 setting-sun（R14）——结构类似但不同。**
2. **本计算是**单圈微扰**；非微扰部分（瞬子/renormalon）未涉及。**
3. **`a=1$` 固定，未做 `a\to0$` 外推。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 `\delta$` 与 `c_{\rm dyn}$`（5 个 `\lambda$`）** | **`[T]$`（数值）** |
**§2 `\Delta c_{\rm dyn}=-2\lambda^{2}c_4$`（4 位有效数字）** | **`[T]$`（数值）** |
**§3.1 `c_{\rm dyn}(\lambda)=c_{\rm kin}(a{=}1)+O(\lambda^{2})$** | **`[T]$`（`\varphi^{4}$`）** |
**R24 的框架被证实** | **`[T]$`（`\varphi^{4}$` 上）** |
**`SU(2)$` 的对应验证（3-胶子 setting-sun）** | `[C]$`（未做）** |
**`c_{\rm dyn}$` 的非微扰控制（`a\to0$`）** | **`[U]$`** |
**非平凡性** | **`[U]$`** |
**(C2)** | **`[U]$`（分叉2）** |

---

## §5 更正台账（分叉3 累计 **13** 条，本轮无新增）

---

## §6 距离 Clay（用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \Delta c_{\rm dyn}\ =\ c_{\rm dyn}(\lambda)-c_{\rm dyn}(0)\ =\ -2\lambda^{2}c_4\qquad(\textbf{实测与预测吻合到 4 位有效数字})}$$

$$\boxed{\ c_{\rm dyn}(\lambda)=c_{\rm kin}(a{=}1)+O(\lambda^{2});\qquad \lvert\Delta c_{\rm dyn}\rvert\le1.5\times10^{-3}\ (\lambda\le4)\ }$$

**⇒ R24 的「运动学 vs 动力学」框架在 `\varphi^{4}$` 上被**精确验证**；`c_{\rm dyn}$` 的动力学部分确实只是 `O(\lambda^{2})$` 的微小修正。**
**⇒ GAP-1 的 `[U]$` 仍 2 条（非微扰控制 + 非平凡性）。**

$$\boxed{\ \text{Clay 未证。}\ }$$
