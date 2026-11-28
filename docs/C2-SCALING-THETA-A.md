# (C2) 的正确标度形式 + 一个**可解模型上的严格验证**（2D Ising 临界点）

> (C1)+(C2) 攻关第 8 轮（goal `goal-7ad12799`）。
> 第 6 轮修正了 (C2) 的量纲（`m_lattice ≥ m₀a`）。本轮把它放进**正确的标度框架**（`m_lattice = Θ(a)`，双侧），并在 **2D Ising 临界点**上**数值验证**该标度律成立。

---

## §1 (C2) 的正确形式（双侧标度）

**OS 约定 `T=e^{-aH}$` ⇒ `m_phys = m_lattice/a$`。**

$$\boxed{\ \textbf{(C2)}:\quad \exists\,m_0\gt0:\ m_{\rm lattice}\ge m_0\,a\ }$$

**但仅下界不够：若 `m_lattice/a\to\infty$`，连续理论无有限质量态 ⇒ 重构出的理论**平凡** ⇒ `(C1)$` 的「非平凡」失败。**

$$\boxed{\ \textbf{(C2)}+\textbf{(C1)非平凡}\quad\Longleftrightarrow\quad 0\ \lt\ \liminf\frac{m_{\rm lattice}}{a}\ \le\ \limsup\frac{m_{\rm lattice}}{a}\ \lt\ \infty\ }$$

**⇒ 正确靶是**双侧标度**：`m_{\rm lattice}=\Theta(a)$`。**

---

## §2 可解模型上的严格验证：2D Ising 临界点

### 设置

**2D Ising 在宽度 `L$` 的条带（周期边界）上的转移矩阵 `T(\sigma,\sigma')=\exp[\beta(\tfrac12\sum_i(\sigma_i\sigma_{i+1}+\sigma'_i\sigma'_{i+1})+\sum_i\sigma_i\sigma'_i)]$，`2^L\times2^L$`。**

**取 `\beta=\beta_c=\tfrac12\ln(1+\sqrt2)=0.4406867935$`；格距 `a=1/L$`（条带宽度 = 标度窗口）。**

**`m_{\rm lattice}=-\ln(\lambda_2/\lambda_1)$`（`[T]$`：直接稠密对角化）。**

### 结果（`[T]$`）

| `L$` | `\lambda_2/\lambda_1$` | **`m_{\rm lattice}$** | **`m_{\rm lattice}\cdot L$** |
|---|---|---|---|
`4$` | `0.8166777286$` | `0.2025107190$` | `0.8100428761$` |
`5$` | `0.8521122572$` | `0.1600370035$` | `0.8001850176$` |
`6$` | `0.8758730624$` | `0.1325341045$` | `0.7952046271$` |
`7$` | `0.8929714555$` | `0.1132006633$` | `0.7924046434$` |
`8$` | `0.9058929124$` | `0.0988341781$` | `0.7906734250$` |
`9$` | `0.9160129963$` | `0.0877247264$` | `0.7895225372$` |

$$\boxed{\ m_{\rm lattice}\cdot L\ \xrightarrow[L\to\infty]{}\ 0.778\ (\text{线性 }1/L\text{ 外推});\qquad \pi/4=0.7854\ }$$

### 这是 `\Theta(a)$` 的**数值确认**

**`m_{\rm lattice}\cdot L$` 收敛到 `O(1)$` 常数 ⇒**

$$m_{\rm lattice}\ =\ \frac{0.78}{L}\ =\ 0.78\,a\qquad\Longrightarrow\qquad m_{\rm phys}=\frac{m_{\rm lattice}}{a}\ \to\ 0.78\ \in(0,\infty)\ \checkmark$$

$$\boxed{\ \textbf{2D Ising 临界点是 (C2) 双侧标度的一个可解范例}\ }$$

---

## §3 这个范例给了什么（模板）

| 件 | 2D Ising（可解） | Yang–Mills（目标） |
|---|---|---|
**标度窗口** | `a=1/L$`（条带宽度） | `a(\beta)\sim\Lambda^{-1}e^{-\beta/(8b_0)}\beta^{-b_1/(2b_0^2)}$` |
**要证的** | `m_{\rm lattice}\cdot L\to c\in(0,\infty)$`** ✓ 已数值确认** | `m_{\rm lattice}/a(\beta)\to m_0\in(0,\infty)$` `[U]$` |
**为什么`a$`是这个** | **临界点 ⇒ `\xi\sim L$`** | **渐近自由 ⇒ `\xi\sim a^{-1}$`（**这就是要证的东西**） |

**⇒ 2D Ising 的 `\xi\sim L$` 是**已知定理**（Onsager）；YM 的 `\xi\sim a^{-1}$` 就是**渐近自由+标度**，**未被证明**。**

**⚠️ 所以本范例**不**推进 YM——它是**框架的校准**：确认了 (C2) 的正确靶是 `m_{\rm lattice}=\Theta(a)$`，而不是 `m_{\rm lattice}\ge m_0$`。**

---

## §4 本轮状态

| 件 | 判 |
|---|---|
**(C2) 的正确形式（双侧标度）** | **`[T]$`** |
**2D Ising 临界点 `m_{\rm lattice}\cdot L\to0.778$`** | **`[T]$`（数值）** |
**`m_{\rm lattice}=\Theta(a)$` 在 2D Ising 上成立** | **`[T]$`（数值）** |
**YM 的 `m_{\rm lattice}=\Theta(a)$** | **`[U]$`** |
**(C1) 缺口 `[(H-conv)+OS0]$**` | **`[U]$`** |

---

## §5 下一手

**两个缺口未变（第 8 轮的 OS 封闭性分析）：**

1. **`[(H-conv)+OS0]$`**：紧性/UV 控制（Balaban 型）。
2. **`m_{\rm lattice}=\Theta(a)$`**：YM 的标度。

**⇒ 本轮的净收益：**

- **把 (C2) 从「一个下界」精确化为「一个双侧标度」**（否则会去证一个过强、且证不出正确东西的命题）；
- **给出一个可解范例，确认靶的形式**；
- **明确：2D Ising 的 `\xi\sim L$` 是定理、YM 的 `\xi\sim a^{-1}$` 是未证 —— 两者不可类比。**

**⇒ 下一轮：在**我的模型**（非单点 `jm$`-截断）上检查 `m_{\rm lattice}$` 与 `\beta$` 的标度关系，看是否能出现 `m_{\rm lattice}\sim a(\beta)$` 的迹象。**

**（模型限制不变；与分叉 1 的边界见 `docs/FORK-COORDINATION.md`。）**
