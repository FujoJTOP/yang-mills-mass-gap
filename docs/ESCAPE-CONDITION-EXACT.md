# 二分的推广 + **逃生条件的精确形式**：`\Delta_{\rm eff}(\beta)=\Theta(e^{-c\beta}/\beta)$\n\n> **⚠️ 第 27 轮范围更正**：`\Delta_{\rm eff}$` 需要 `V$` 的**离散谱**才定义，故本文只在**有限体积**有意义。见 `docs/SCOPE-CORRECTION-FINITE-VOLUME.md`。\n

> (C1)+(C2) 攻关第 24 轮（goal `goal-7ad12799`）。
> 第 24 轮（上一轮）证了：`V$` **固定**时，模型类 `T=e^{\beta V/2}K(\beta)e^{\beta V/2}$` 无条件给不出 (C2)。
> 本轮：(a) 把二分**推广到 `V(\beta)=V_0+O(1/\beta)$**（有极限的流动）；(b) 把"唯一逃生口"**精确写成一条定量条件**。

---

## §1 推广：二分对 `V(\beta)=V_0+O(1/\beta)` 仍成立（`[T]$`）

### 定理

**设 `T(\beta)=e^{\beta V(\beta)/2}K(\beta)e^{\beta V(\beta)/2}$，其中**

**(H1')** **`V(\beta)=V_0+O(1/\beta)$`（`V_0$` 有界自伴、`\beta$`-无关）；**

**(H2)** **`K(\beta)$` 对角，`k_i(\beta)=1-\frac{s_i}{2\beta}+O(\beta^{-2})$`。**

**则第 24 轮的二分**仍成立**，用 `V_0$` 的谱：**

$$\textbf{(A)}\quad m(\beta)=\beta\,(v_1^{(0)}-v_2^{(0)})+O(1)\qquad\textbf{(B)}\quad m(\beta)=\frac{\sigma_{(2)}-\sigma_{(1)}}{2\beta}+O(\beta^{-2})$$

### 证明要点

**`\beta(V(\beta)-V_0)=O(1)$` ⇒ `e^{\beta V(\beta)/2}=e^{\beta V_0/2}\cdot U(\beta)$`，`U(\beta)$` 有界且 `U'(\beta)=O(1)$`。**

**⇒ 本征值 `\lambda_j(T(\beta))=e^{\beta v_j^{(0)}}(c_j+O(1/\beta))$ ⇒ `m=\beta(v_1^{(0)}-v_2^{(0)})+O(1)$。** `\blacksquare$`

### 精确 2×2 核验（`[T]$`）

**`V={\rm diag}(v_1,v_2)$`、`K={\rm diag}(k_1,k_2)$`（对易）：`T$` 对角，`m=\beta(v_1-v_2)+\ln(k_1/k_2)$ **精确**。**

| `\beta$` | `m$`（数值） | `\beta(v_1-v_2)+\ln(k_1/k_2)$` | 差 |
|---|---|---|---|
`10$` | `10.1823215568$` | `10.1823215568$` | `0$` |
`100$` | `100.0152674721$` | `100.0152674721$` | `1.4\times10^{-14}$` |

### 一个**数值陷阱**（必须记）

**`\beta(v_1-v_2)\gtrsim700$` 时 `e^{\beta(v_1-v_2)}$` 溢出/下溢 ⇒ **任何直接对角化 `T$` 的做法都会给出垃圾**。**

**⇒ 上一轮我的数值测试显示"`m$` 饱和在 37"，正是这个假象（`\beta\ge50$` 处 `e^{-200}$` 下溢）。**

**⇒ 该情形的 `m$` 必须用**解析式** `\beta\Delta+\ln(k_1/k_2)$` 算。**

---

## §2 **逃生条件的精确形式**（`[T]$`，本轮的核心）

### 设定

**`(C2)` 需要 `m_{\rm lattice}=\Theta(a)$`，`a(\beta)\sim e^{-c\beta}$`，`c=\frac{1}{8b_0}=2.691710$`（SU(2)）。**

**在情形 (A)（`V$` 顶简单）下，设 `V_{\rm eff}(\beta)$` 的顶隙为 `\Delta(\beta):=v_1(\beta)-v_2(\beta)$`。**

$$\boxed{\ m(\beta)\ =\ \beta\,\Delta(\beta)\ +\ O(1)\ }$$

### 判据

| `\Delta(\beta)$` | `m=\beta\Delta$` | `m/a$` | 判 |
|---|---|---|---|
**`\Theta(1)$`** | **`\Theta(\beta)$`** | **`\to\infty$`** | **平凡** ✗ |
**`\Theta(1/\beta)$`** | **`\Theta(1)$`** | **`\to\infty$`** | **平凡** ✗ |
**`\Theta(e^{-c\beta}/\beta)$`** | **`\Theta(e^{-c\beta})$`** | **`=\Theta(1)$`** | **✓ (C2) 成立** |
**`\Theta(e^{-c\beta})$`** | **`\Theta(\beta e^{-c\beta})$`** | **`\Theta(\beta)\to\infty$`** | **平凡** ✗ |
**`o(e^{-c\beta}/\beta)$`** | — | **`\to0$`** | **无隙** ✗ |

$$\boxed{\ \textbf{(C2)}\ \Longleftrightarrow\ \Delta_{\rm eff}(\beta)\ =\ \Theta\Big(\frac{e^{-c\beta}}{\beta}\Big),\qquad c=\frac1{8b_0}\ }$$

**数值示范（`c=2.6917$`）：**

| `\Delta$` | `\beta=2$` 的 `m/a$` | `\beta=5$` 的 `m/a$` |
|---|---|---|
`1$` | `4.3553\times10^{2}$` | `3.4990\times10^{6}$` |
`1/\beta$` | `2.1777\times10^{2}$` | `6.9980\times10^{5}$` |
**`e^{-c\beta}/\beta$`** | **`1.0000000000$`** | **`1.0000000000$`** ✓ |
`e^{-c\beta}$` | `2.0000$` | `5.0000$` |

---

## §3 这条判据意味着什么（诚实）

**它把「(C2) 需要 RG」变成了**一条精确的可检验条件**：**

$$\boxed{\ \textbf{只要能证明（或计算）有效 } V_{\rm eff}\ \textbf{的顶隙按 } e^{-c\beta}/\beta\ \textbf{衰减，}(C2)\ \textbf{就成立}\ }$$

**⚠️ 但它**不**使问题变简单：**

1. **`\Delta_{\rm eff}(\beta)$` 是**有效**作用量的量——它由 RG 决定，本身就是要证的东西；**
2. **"恰好 `e^{-c\beta}/\beta`" 是一个**极强**的要求（任何 `\beta$` 的多项式或指数修正都会破坏它）；**
3. **在有限体积/有限截断下 `\Delta_{\rm eff}$` 是离散的，无法精确匹配。**

**⇒ 这是 (C2) 的**精确靶**，不是解法。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 二分对 `V(\beta)=V_0+O(1/\beta)$ 仍成立** | **`[T]$`** |
**§1 精确 2×2 核验** | **`[T]$`** |
**§1 数值陷阱（`e^{\beta\Delta}$` 溢出）** | **`[T]$`** |
**§2 逃生条件 `\Delta_{\rm eff}=\Theta(e^{-c\beta}/\beta)$**` | **`[T]$`** |
**§2 判据表（五种衰减行为）** | **`[T]$`（数值示范）** |
**`\Delta_{\rm eff}$` 的实际形式** | **`[U]$`（需 RG）** |

---

## §5 下一手

**由 §2，唯一可做的事是：**在某个具体的 RG 方案里计算 `\Delta_{\rm eff}(\beta)$`，看它是否 `\Theta(e^{-c\beta}/\beta)$**。**

**候选：**

1. **Migdal–Kadanoff 的 `V_{\rm eff}$`（第 16 轮已算流）；**
2. **一步严格 blocking 后的有效 plaquette 算符。**

**⇒ 下一轮：在 MK 流（`\beta'=\Theta(\beta^8)$`）下，把 `\Delta_{\rm eff}$` 与 `\beta$` 的关系写出来。**

**（模型限制不变；与分叉 1 的边界见 `docs/FORK-COORDINATION.md`。）**

