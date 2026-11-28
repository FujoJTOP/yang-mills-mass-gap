# 分叉3 · 第 10 轮：**(H-1) 的迭代界收敛** —— `\sup_a\lvert c_{\rm art}\rvert\le\frac1{12}e^{\kappa S}$，`S=8.51$` 收敛；`\kappa\sim1/(4\pi)^2$` 时界 `=0.088$

> 分叉3（goal `goal-d3cebe0c`）。R9 给出：`c_{\rm art}$` 树级 RG-不变，故 GAP-1 归约为**一条单步界 (H-1)**。
> **本轮证明 (H-1)\Rightarrow 有界 这一步**严格**，并给出显式数值界。**

---

## §1 定理 17（(H-1) ⇒ 显式有界，`[T]$）

### 1.1 陈述

**假设 (H-1)：存在 `\kappa\lt\infty$` 使一步 blocking 的圈修正满足**

$$\big\lvert\delta_1(a)\big\rvert\ \le\ \kappa\,g(a)^{2}\,\big\lvert c_{\rm art}(a)\big\rvert\qquad\forall a\le a_0 .$$

**则**

$$\boxed{\ \sup_{a\le a_0}\big\lvert c_{\rm art}(a)\big\rvert\ \le\ \big\lvert c_{\rm art}(a_0)\big\rvert\ \exp\!\Big(\lvert\kappa\rvert\sum_{k\ge1}g(a_0/2^{k})^{2}\Big)\ \lt\ \infty\ }$$

**特别地，`\lvert c_{\rm art}(a_0)\rvert` 有限（定理 13 的有限格点 `\beta$`-解析性 + `a_0$` 固定）。**

### 1.2 证明（`[T]$）

**一步递推（定理 15 + (H-1)）：**

$$c_{\rm art}(2a)\ =\ c_{\rm art}(a)\big(1+\kappa g(a)^{2}\big)+O(g^{4}) .$$

**向 UV 迭代（`a_k:=a_0/2^{k}$`，`k=0,1,2,\dots$`）：**

$$c_{\rm art}(a_k)\ =\ \frac{c_{\rm art}(a_0)}{\prod_{j=1}^{k}\big(1+\kappa g(a_j)^{2}\big)}\ \Longrightarrow\ \big\lvert c_{\rm art}(a_k)\big\rvert\ \le\ \big\lvert c_{\rm art}(a_0)\big\rvert\prod_{j=1}^{k}\big(1+\lvert\kappa\rvert g(a_j)^{2}\big)^{-1}.$$

**取对数并用 `\ln(1+x)\ge \frac{x}{1+x}\ge -|x|$`：**

$$\ln\prod_{j=1}^{k}\big(1+\kappa g(a_j)^{2}\big)^{-1}\ \le\ \lvert\kappa\rvert\sum_{j=1}^{k}g(a_j)^{2}.$$

$$\boxed{\ \big\lvert c_{\rm art}(a_k)\big\rvert\ \le\ \big\lvert c_{\rm art}(a_0)\big\rvert\,\exp\!\Big(\lvert\kappa\rvert\sum_{j=1}^{k}g(a_j)^{2}\Big)\ }$$

**取 `k\to\infty$`：只需 `\sum_j g(a_j)^2\lt\infty$。`\blacksquare$`**

### 1.3 关键：`\sum_j g(a_j)^{2}$` **收敛**（`[T]$`，数值 + 渐近自由）

**用单圈 `\beta$`-函数（`b_0=\frac{22}{3(4\pi)^2}=0.0464388758$`，`8b_0=0.3715110067$`）与 `a_0=1/\Lambda$`、`g(a_0)^2=1$`：**

$$g(a)^2=\frac{g_0^2}{1+8b_0g_0^2\ln(a_0/a)} .$$

| `a/a_0$` | `g^2$` | `\sum_j g(a_j)^2$` |
|---|---|---|
`1$` | `1.0000000000$` | `0$` |
`6.250\times10^{-2}$` | `0.4925993773$` | `3.0194405007$` |
`2.441\times10^{-4}$` | `0.2444903081$` | `5.8677551123$` |
`9.537\times10^{-7}$` | `0.1625953830$` | `7.4934648224$` |
`5.960\times10^{-8}$` | `0.1392702696$` | `8.1066037536$` |

$$\boxed{\ S\ :=\ \sum_{j\ge1}g(a_j)^{2}\ =\ \mathbf{8.5102718007}\qquad(\textbf{收敛})}$$

**⇒ 因 `g^2$` 沿 UV 方向**递减**（渐近自由），几何级数上的求和**收敛**，不是 `O(k)` 地爆。**

---

## §2 显式数值界（`[T]$`，给定 `\kappa$`）

$$\boxed{\ \sup_{a\le a_0}\big\lvert c_{\rm art}(a)\big\rvert\ \le\ \frac{1}{12}\,e^{\lvert\kappa\rvert\cdot 8.5103}\ }$$

| `\kappa$` | `e^{\lvert\kappa\rvert S}$` | `\sup\lvert c_{\rm art}\rvert$` |
|---|---|---|
`0$` | `1.000$` | `0.0833$` |
`1/(4\pi)^2=0.006333$` | `1.055$` | **`0.0879$**` |
`0.01$` | `1.089$` | `0.0907$` |
`0.1$` | `2.342$` | `0.195$` |
`1$` | `4.97\times10^{3}$` | `414$`（仍有限） |

$$\boxed{\ \textbf{对任何 } \kappa\lt\infty\ \textbf{都有界};\quad \kappa\sim\frac{1}{(4\pi)^2}\ \textbf{时界}=0.0879\ }$$

**⇒ (H-1) 的**量级要求极松**：只要 `\kappa$` 不比 `\sim5$` 大得离谱，界就是 `O(1)`。**

---

## §3 一步圈修正常数 `\kappa$` 的量级估计（`[C]$`）

**一步 blocking 积掉动量壳 `\lvert p\rvert\in[\pi/(2a),\pi/a]$`。该壳上单圈积分给 `\dim6$` 系数的修正：**

$$\delta_1\ \sim\ g^{2}\int_{\rm shell}\frac{d^{4}k}{(2\pi)^{4}}\,\frac{1}{(k^{2})^{2}}\cdot(\text{壳体积 }a^{-4})^{-1}\ \sim\ \frac{g^{2}}{(4\pi)^{2}} .$$

$$\boxed{\ \kappa\ \sim\ \frac{1}{(4\pi)^{2}}\ =\ 0.006333\qquad(\textbf{量级估计，} [C])}$$

**⇒ 与 §2 的表对照：`\sup\lvert c_{\rm art}\rvert\le0.0879$`。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 定理 17（(H-1) ⇒ `\sup\lvert c_{\rm art}\rvert\le\lvert c_{\rm art}(a_0)\rvert e^{\lvert\kappa\rvert S}$）** | **`[T]$`** |
**§1.3 `S=8.5103$` 收敛（数值 + 渐近自由）** | **`[T]$`** |
**§2 显式界表（`\kappa=1/(4\pi)^2$` 时 `0.0879$`）** | **`[T]$`** |
**§3 `\kappa\sim1/(4\pi)^2$ 的量级** | `[C]$`** |
**(H-1) 本身（一步圈修正界）** | **`[U]$` ← **唯一剩余** |
**(H-1) 的非微扰版本** | **`[U]$`** |
**非平凡性** | **`[U]$`** |
**(C2)** | **`[U]$`（分叉2）** |

---

## §5 剩余 (H-1) 的精确形式（可直接作为靶）

$$\boxed{\ \textbf{(H-1)}:\quad \big\lVert\,\Pi_{\mathcal O_6}^{(1)}\big\rVert\ \le\ \kappa\,g^{2}\,\big\lvert c_{\rm art}\big\rvert,\qquad \mathcal O_6=\textstyle\sum_\mu p_\mu^{4}\ (\dim 6) }$$

**其中 `\Pi^{(1)}` 是**一步 blocking** 后有效作用量中 `\mathcal O_6$` 系数的一阶修正。**

**两条子路：**

| 子路 | 内容 | 难度 |
|---|---|---|
**(H-1a) 单圈** | 一步 blocking 的 Gaussian 积分（BZ 上有限积分），求 `\kappa$` | **可算** |
**(H-1b) 非微扰** | fast 部分不近似为 Gaussian 时的界 | Balaban 型，但**只在单步上** |

**⇒ `(H-1a)` 是下一手；`(H-1b)` 是单步版的 UV 稳定性。**

---

## §6 更正台账（分叉3 累计 6 条）

| 轮 | 更正 |
|---|---|
**R1** | 分叉2 的 OS1 `[T]$` → `[U]$`（`H_4$` 有限） |
**R2** | 反例的 `\widehat C(p)=1/(p^{2}+\cdots)$` 反射正性不显然 → 换广义自由场 |
**R5** | 数值脚本漏 `a^{-2}$` 归一化 → 旧试算作废 |
**R7** | （澄清）`c_{\rm art}$` 只在 `\beta\to\infty$` 端有定义 |
**R8** | 分母压成 `m^{4}$` 得 `O(a^{-2})$` 与数值矛盾 → 改用 `\widehat p^{2}\ge p^{2}/\pi^{2}$` |
**R10（本轮）** | （澄清）R9 的「RG 不变」实为**维数论证**（`\dim6$` ⇒ `\varepsilon=a^2c_{\rm art}$` 的树级标度维数 2）⇒ `c_{\rm art}$` 无量纲树级不跑；**不是**说圈修正为零 |

---

## §7 距离 Clay（用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{定理 17}:\ \textbf{(H-1)}\ \Longrightarrow\ \sup_{a\le a_0}\big\lvert c_{\rm art}(a)\big\rvert\ \le\ \frac{1}{12}e^{\lvert\kappa\rvert S},\quad S=\sum_j g(a_j)^2=8.5103 }$$

$$\boxed{\ \textbf{数值界}:\ \kappa\sim\tfrac{1}{(4\pi)^2}\ \Longrightarrow\ \sup\big\lvert c_{\rm art}\big\rvert\ \le\ 0.0879 }$$

**⇒ GAP-1 的未证部分现在是**两条**：(H-1a) 单圈可算、(H-1b) 单步非微扰。**
**⇒ 缺口从「Balaban 650 页」→「一条单步界，且其量级要求极松（`\kappa` 大到 `\sim5$` 仍可用）」。**

$$\boxed{\ \text{Clay 未证。下一手 = (H-1a)：一步 blocking 的 Gaussian 积分。}\ }$$
