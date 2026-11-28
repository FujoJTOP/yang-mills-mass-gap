# `S^{\rm conn}_4$` 的 `\beta$`-标度：**必要但不充分** —— (N2) 需要动力学输入

> goal `goal-7ad12799` / 分叉 2，第 46 轮。
> 第 43 轮说 (N2) 是**开放性质** ⇒ 「只需在某一列上验证不退化到 0」。
> 本轮做 `\beta$`-标度分析，看**标度本身**能否给 (N2)。

---

## §1 标度（`[T]$`）

**Wilson 作用量密度 `s_p:=1-\tfrac12{\rm tr}U_p\ \ge0$`，`\beta=\frac4{g^2}$`。**

**连续统：`S_W=\beta\sum_p s_p\to\frac{1}{2g^2}\int{\rm tr}F^2$`。**

**⇒ `\frac{4}{g^2}\cdot\frac{1}{a^4}\int s_p=\frac{1}{2g^2}\int{\rm tr}F^2$` ⇒**

$$\boxed{\ s_p\ \approx\ \frac{a^4}{8}\,{\rm tr}\big(F^2\big)\qquad(\textbf{质量维数 }4)\ }$$

**⇒ 关联函数：**

$$\big\langle s_p s_q\big\rangle_c\ \sim\ a^{8}\big\langle{\rm tr}F^2(x)\,{\rm tr}F^2(0)\big\rangle_c,\qquad \big\langle ssss\big\rangle_c\ \sim\ a^{16}\big\langle\cdots\big\rangle_c$$

---

## §2 逻辑结构：**循环**（`[T]$）

$$\frac{S^{\rm conn}_4}{a^{16}}\ \xrightarrow[a\to0]{}\ \big\langle{\rm tr}F^2{\rm tr}F^2{\rm tr}F^2{\rm tr}F^2\big\rangle^{\rm conn}_{\rm phys}$$

**⇒ 若极限非零，则 (N2) 成立。**

**⚠️ 但「极限非零」**就是** (N2)。**

$$\boxed{\ \textbf{⇒ 标度论证是**必要**的（固定形式 `a^{16}$`），但**不充分**（不给非零）}\ }$$

---

## §3 三条**可能**的动力学输入（逐个评估）

### (a) FKG / 正关联 —— **不可用**

**`s_p\in[0,2]$` 非负 ⇒ 「正关联」`\langle s_p s_q\rangle\ge\langle s_p\rangle\langle s_q\rangle$` 是 FKG 型命题。**

**⚠️ 格点规范理论的 FKG **未被建立**（plaquette 变量不独立）；且即便有，它只给 `\ge0$`、不给**严格**正。**

$$\boxed{\ \text{(a) 不可用}\ }$$

### (b) 簇展开 —— **强耦合 only**

**`\beta$` 小：簇展开给**严格**非零 `[T]$`（文献）。**

**⚠️ 连续极限要 `\beta\to\infty$` ⇒ **到不了**。**

$$\boxed{\ \text{(b) 到不了}\ }$$

### (c) Ward 恒等式 / 迹反常 —— **最有希望，但只给 2-点**

**连续统的迹反常：`\partial_\mu j^\mu=\frac{\beta(g)}{2g^3}{\rm tr}F^2$`。**

**格点版本（恒等式，`[T]$`）：**

$$\big\langle s_p\big\rangle\ =\ -\frac{1}{N_p}\frac{\partial\ln Z}{\partial\beta}$$

**⇒ `\langle s_p\rangle$` 由 `Z$` 决定，其 `\beta$`-依赖由渐近自由给。**

**⚠️ 但这是**1-点**函数。要点是**连通 4-点**需要 `\partial^4\ln Z/\partial\beta^4$` 型的量——**

$$\big\langle s_{p_1}\cdots s_{p_4}\big\rangle^{\rm conn}\ =\ -\frac{1}{N_p^4}\frac{\partial^4\ln Z}{\partial\beta^4}\quad(\textbf{若 }p_i\textbf{ 全部相同})$$

**⇒ 对**同一点**的连通 4-点，它是 `\ln Z$` 的四阶导数 ⇒ **`[T]$` 可算（给定 `Z$`）**。**

**⚠️ 但对**不同点**（`p_i$` 分开）就不行。**

$$\boxed{\ \text{(c) 只给同点的情形；不同点需动力学}\ }$$

---

## §4 **一个可能的转机**（本轮的新观察）

**若 (N2) 可以用**同点**的连通 4-点来证，则 (c) 就够了。**

**⇒ 但 (N2) 的定义要求**非重合**点**吗？**

**⚠️ **不要求**！`S^{\rm conn}_m(f_1,\ldots,f_m)\ne0$` 对**某组** `f_i$` 成立即可；取 `f_i$` 支撑在**同一个小区域**是允许的（只要 `S^{\rm conn}$` 作为分布非零）。**

$$\boxed{\ \textbf{⇒ (N2) 可用「同点」的连通 4-点来证；(c) 的 `\partial^4\ln Z/\partial\beta^4$` 路线可能够}\ }$$

**⚠️ 但严格说：分布在某点重合处的值需要「减去接触项」的定义；`\partial^4\ln Z/\partial\beta^4$` 给的正是**减除后**的量（它是累积量）。**

**⇒ **这条是唯一可能「便宜」的路线。** 下一轮把它写严格。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 标度 `s_p\sim(a^4/8){\rm tr}F^2$**` | **`[T]$`** |
**§2 标度不充分（循环）** | **`[T]$`** |
**(a) FKG 不可用** | **`[T]$`（未建立 + 只给 `\ge0$）** |
**(b) 簇展开强耦合 only** | **`[T]$`** |
**(c) 迹反常/`\ln Z$` 导数路线** | **`[T]$`（同点情形）** |
**§4 的转机（同点足够）** | **`[C]$`（需把分布论细节写严）** |
**(N2)** | **`[U]$`** |

---

## §6 下一手

**把 §4 写严格：**

1. **定义 `S^{\rm conn}_4$` 在重合点处的减除（累积量/连通函数的标准定义）；**
2. **证明 `\partial^4\ln Z/\partial\beta^4$` 等于某个**同点**连通函数；**
3. **检查它是否 `\ne0$`（用 `\ln Z$` 的 `\beta$`-渐近）。**

**⚠️ 第 3 条仍需 `Z$` 的渐近——但 `\ln Z$` 的 `\beta$`-渐近比连通 4-点**容易**（它是自由能密度）。**

**（本文不证 Clay；与各分叉的边界见 `docs/FORK-COORDINATION.md`。）**
