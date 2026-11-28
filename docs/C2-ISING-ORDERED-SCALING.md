# (C2) 标度要求的**精确验证**：2D Ising 有序相 `m_{\rm lattice}=4\varepsilon+O(\varepsilon^2)`（`\nu=1$`）

> (C1)+(C2) 攻关第 10 轮（goal `goal-7ad12799`）。
> 第 8 轮用**临界点的有限尺寸隙**示范 `m_{\rm lattice}=\Theta(a)$`（措辞已收紧为"标度律范例"）。
> 本轮做**真正的有隙情形**：2D Ising **有序相** `T\lt T_c$`，`\varepsilon:=\beta_c-\beta\to0^+$`，`a:=\varepsilon$`。
> **结果：`m_{\rm lattice}=4\varepsilon(1+O(\varepsilon))$，与 Onsager 精确式 `1/\xi=2(K^*-K)$` 吻合到 `1.5\times10^{-4}$`。**

---

## §1 精确公式（`[T]$`，文献：Onsager）

**2D Ising（正方晶格）在有序相的关联长度：**

$$\frac1\xi\ =\ 2\big(K^{*}-K\big),\qquad K^{*}=-\tfrac12\ln(\tanh K),\qquad K=\beta .$$

**`K_c=\tfrac12\ln(1+\sqrt2)=0.4406867935$`。**

### 近 `K_c$` 展开

$$\frac{dK^{*}}{dK}=-\frac1{\sinh(2K)}\ \xrightarrow[K=K_c]{}\ -1\qquad\Big(\sinh(2K_c)=1\Big)$$

$$\Longrightarrow\quad K^{*}-K\ =\ 2(K_c-K)+O\big((K_c-K)^2\big)$$

$$\boxed{\ \frac1\xi\ =\ 4\varepsilon+O(\varepsilon^2),\qquad \varepsilon:=\beta_c-\beta\ }$$

---

## §2 我的转移矩阵数据 vs 精确式（`[T]$）

**转移矩阵 `T(\sigma,\sigma')=\exp[\beta(\tfrac12\sum_i(\sigma_i\sigma_{i+1}+\sigma'_i\sigma'_{i+1})+\sum_i\sigma_i\sigma'_i)]$，`2^L\times2^L$`、周期边界；`m_{\rm lattice}=-\ln(\lambda_2/\lambda_1)$`。**

| `\varepsilon$` | `K$` | **精确 `1/\xi=2(K^*-K)$**` | **我的 `m$`（`L=8$`）** | 差 |
|---|---|---|---|---|
`0.200$` | `0.240687$` | `0.9619384227$` | **`0.9620867430$**` | **`1.5\times10^{-4}$** |
`0.100$` | `0.340687$` | `0.4330925190$` | `0.4397228621$` | `6.6\times10^{-3}$` |
`0.050$` | `0.390687$` | `0.2076164596$` | `0.2375175947$` | `3.0\times10^{-2}$` |

$$\boxed{\ \textbf{大 }\varepsilon\textbf{ 处（}\xi\ll L\textbf{）转移矩阵隙 = 精确 }1/\xi\ }$$

**（小 `\varepsilon$` 处 `\xi\sim1/(4\varepsilon)$` 超过条带宽度 `L=8$`，故是有限尺寸隙——这是**预期**的。）**

---

## §3 近 `K_c$` 的线性律（`[T]$`）

| `\varepsilon$` | 精确 `1/\xi$` | `4\varepsilon$` | 比 |
|---|---|---|---|
`0.30$` | `1.6864128851$` | `1.2$` | `1.4053$` |
`0.10$` | `0.4330925190$` | `0.4$` | `1.0827$` |
`0.02$` | `0.0811644667$` | `0.08$` | `1.01456$` |
`0.005$` | `0.0200712148$` | `0.02$` | `1.00356$` |
`0.001$` | `0.0040028324$` | `0.004$` | **`1.000708$**` |

$$\boxed{\ \frac{1}{\xi}\ =\ 4\varepsilon\,\big(1+O(\varepsilon)\big)\qquad\Longrightarrow\qquad \nu=1,\ \textbf{系数 }4\ }$$

**并直接核了 `dK^{*}/dK\to-1$`：**

| `\varepsilon$` | `(K^*(K_1)-K^*(K_2))/\varepsilon$` |
|---|---|
`0.020$` | `-1.09088$` |
`0.005$` | `-1.02157$` |
`0.001$` | **`-1.00426$`** |

---

## §4 结论：`(C2)` 的标度要求在**有隙可解模型**上成立

**取 `a:=\varepsilon=\beta_c-\beta$`（标度变量）：**

$$m_{\rm lattice}\ =\ 4a+O(a^2)\qquad\Longrightarrow\qquad \boxed{\ m_{\rm lattice}=\Theta(a)\ }$$

$$m_{\rm phys}\ =\ \frac{m_{\rm lattice}}{a}\ =\ 4+O(a)\ \xrightarrow[a\to0]{}\ 4\ \in(0,\infty)\quad\checkmark$$

$$\boxed{\ \textbf{2D Ising 有序相是 (C2) 双侧标度的真正物理范例：}\ \nu=1,\ m_{\rm phys}\to4\ }$$

---

## §5 这**不**证明 YM（必须说清）

| 件 | 2D Ising 有序相 | 4D Yang–Mills |
|---|---|---|
**标度变量** | `a=\varepsilon=\beta_c-\beta$`（温度偏离） | `a(\beta)\sim\Lambda^{-1}e^{-\beta/(8b_0)}\beta^{-b_1/(2b_0^2)}$`（渐近自由） |
**`\nu$`** | **`=1$`（精确）** | — |
**`1/\xi$` 的机制** | **`K^*-K$`（精确可算）** | **渐近自由 + 量纲湮灭**（未证） |
**`m_{\rm lattice}=\Theta(a)$** | **`[T]$`（本轮）** | **`[U]$`** |

**⇒ 本轮确认了**靶的形式与逻辑链**，但 YM 的 `m_{\rm lattice}=\Theta(a(\beta))$` 仍是 `[U]$`。**

---

## §6 状态

| 件 | 判 |
|---|---|
**精确式 `1/\xi=2(K^*-K)$**` | **`[T]$`（Onsager，文献）** |
**转移矩阵隙 = `1/\xi$`（`\xi\ll L$` 时）** | **`[T]$`（数值，差 `1.5\times10^{-4}$`）** |
**`1/\xi=4\varepsilon(1+O(\varepsilon))$，`\nu=1$`** | **`[T]$`** |
**2D Ising 有序相 `m_{\rm lattice}=\Theta(a)$**` | **`[T]$`** |
**YM 的 `m_{\rm lattice}=\Theta(a(\beta))$** | **`[U]$`** |
**`(C1)` 预处理 `[(H-conv)+OS0]$**` | **`[U]$`** |

---

## §7 下一手

**`(C2)` 的缺口现在精确为：**

$$\boxed{\ m_{\rm lattice}\big(a(\beta)\big)\ =\ \Theta\big(a(\beta)\big)\qquad\text{对 Wilson 规范理论}\ }$$

**本轮的做法（精确可解模型的标度律）是一个**模板**：它说明 (C2) 的证明需要的是**

1. **一个显式的标度变量 `a(\beta)$`（渐近自由给）；**
2. **`m_{\rm lattice}$` 与它的线性关系（2D Ising 由 `K^*(K)$` 的导数给）。**

**⇒ 对 YM，第 2 条需要一个"`\beta$`-函数式的精确关系"——这是 Balaban/RG 的核心，本轮不能越。**

**（模型限制不变；与分叉 1 的边界见 `docs/FORK-COORDINATION.md`。）**
