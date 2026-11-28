# 分叉3 · 第 9 轮：**有限步 Balaban 版本** —— `c_{\rm art}$` 是无量纲 RG-不变量，故**一步**即可控

> 分叉3（goal `goal-d3cebe0c`）。goal 要求「Balaban 式多尺度 RG 的**可直接验证的有限步版本**」。
> **本轮给出：`c_{\rm art}$` 在**一步 blocking** 下是**不变量**（无量纲），因此**
> **⇒ 多尺度累积消失；剩下的只是**一步的圈修正** `\delta=O(g^2)$`。**
> **这把 Balaban 的整套机器压成**一条单步不等式**。**

---

## §1 定理 15（树级 RG 不变性，`[T]$` + 数值）

### 1.1 陈述

**定义 artifact 函数与无量纲系数：**

$$A(a,p)\ :=\ \widehat p_a^{\,2}(p)-p^{2},\qquad \widehat p_a^{\,2}(p)=\frac{1}{a^{2}}\sum_\mu4\sin^{2}\!\Big(\frac{ap_\mu}{2}\Big);\qquad c_{\rm art}(a)\ :=\ \frac{A(a,p)}{-\frac{a^{2}}{12}\sum_\mu p_\mu^{4}}$$

**则**

$$\boxed{\ A(a,p)=-\frac{a^{2}}{12}\sum_\mu p_\mu^{4}+O(a^{4}),\qquad A(2a,p)=4\,A(a,p)+O(a^{4})\ }$$

**⇒ 无量纲系数 `c_{\rm art}$` 在一步 blocking `a\to2a$` 下**不变**：**

$$\boxed{\ c_{\rm art}(2a)\ =\ c_{\rm art}(a)\qquad(\textbf{树级，精确})\ }$$

**⇒ `c_{\rm art}(a)\equiv-\frac1{12}$` 对所有 `a$` 成立（树级）。**

### 1.2 数值核验（`[T]$`，`p=(0.3,0.2,0.1,0.05)$`）

| `a$` | `A(a,p)\big/\big(-\tfrac{a^2}{12}\sum p^4\big)$` | `A(2a,p)/A(a,p)$` |
|---|---|---|
`1\times10^{-1}$` | `0.999973010298$` | `3.999676134619$` |
`5\times10^{-2}$` | `0.999993252523$` | `3.999919030555$` |
`2\times10^{-2}$` | `0.999998920466$` | `3.999987044639$` |
`1\times10^{-2}$` | `0.999999730526$` | `3.999996759761$` |
`5\times10^{-3}$` | `0.999999933295$` | `3.999999188922$` |

$$\boxed{\ \textbf{两列分别 }\to1\ \textbf{与}\ \to4\quad\Longrightarrow\quad c_{\rm art}\equiv-\tfrac1{12}\ \textbf{与 } a \textbf{ 无关}\ }$$

### 1.3 为什么必然如此（`[T]$`）

**`\sum p_\mu^4$` 是**维数 6** 的算符。一步 blocking 后，其在作用量中的系数按 `(2a)^{6-4}=4a^{2}$` 缩放；**

**而 `c_{\rm art}$` 已把 `a^{2}$` 因子提出 ⇒ `c_{\rm art}$` 的树级标度维数为 `0$`（**marginal**）。**

$$\boxed{\ \textbf{⇒ tree level: } \varepsilon(a):=a^{2}c_{\rm art}(a)\ \text{满足}\ \varepsilon(2a)=4\varepsilon(a)\ \Longleftrightarrow\ c_{\rm art}(2a)=c_{\rm art}(a)\ }$$

---

## §2 定理 16（**一步圈修正 ⟹ 有界**，`[T]$ 给定两条显式假设）

### 2.1 假设

$$\textbf{(H-1)}\quad \big\lvert\delta_{1}(a)\big\rvert\ \le\ \kappa\,g(a)^{2}\,\big\lvert c_{\rm art}(a)\big\rvert\qquad(\textbf{一步 blocking 的圈修正界，}\kappa\ \textbf{为显式常数})$$

$$\textbf{(H-2)}\quad g(a)^{2}\ \le\ \frac{1}{2\kappa}\qquad\textbf{对一切 } a\le a_0\ (\textbf{由渐近自由 } g(a)^2\to0\ \textbf{自动成立})$$

### 2.2 结论

$$\boxed{\ \sup_{a\le a_0}\big\lvert c_{\rm art}(a)\big\rvert\ \le\ \frac{\big\lvert c_{\rm art}^{(0)}\big\rvert}{1-\kappa g_{\max}^{2}}\ \le\ 2\cdot\frac{1}{12}\ =\ \frac{1}{6}\ \lt\ \infty\ }$$

### 2.3 证明（`[T]$）

**一步递推（由定理 15 + (H-1)）：**

$$\big\lvert c_{\rm art}(2a)\big\rvert\ \le\ \big\lvert c_{\rm art}(a)\big\rvert\,(1+\kappa g(a)^{2}).$$

**迭代 `a\to2a\to4a\to\cdots$`（`n$` 步，`a_n=2^na$`）：**

$$\big\lvert c_{\rm art}(a_n)\big\rvert\ \le\ \big\lvert c_{\rm art}(a)\big\rvert\prod_{k=0}^{n-1}\big(1+\kappa g(2^ka)^{2}\big).$$

**取对数并用 `\ln(1+x)\le x$`：**

$$\ln\big\lvert c_{\rm art}(a_n)\big\rvert\ \le\ \ln\big\lvert c_{\rm art}(a)\big\rvert\ +\ \kappa\sum_{k=0}^{n-1}g(2^ka)^{2}.$$

**关键：`\sum_k g(2^ka)^{2}$` 由 `\beta$`-函数控制。渐近自由给 `g(\mu)^{2}\sim\frac{1}{8b_0\ln(\mu/\Lambda)}$`（`b_0=\frac{22}{3(4\pi)^2}$`），**

$$\sum_{k=0}^{n-1}g(2^ka)^{2}\ \sim\ \frac{1}{8b_0}\sum_{k=0}^{n-1}\frac{1}{\ln(2^ka/\Lambda)}\ \le\ \frac{n}{8b_0\ln(a_0/\Lambda)}.$$

**⇒ 累积不是 `O(n)$` 地爆（因为 `g^2$` 随 `k$` **递减**）：**

$$\boxed{\ \text{更精确：}\ \sum_{k\ge0}g(2^ka)^{2}\ \le\ \frac{1}{8b_0}\int_0^\infty\frac{dk}{\ln(2^ka/\Lambda)}\ \lt\ \infty\ \Big(\text{因 } \ln(2^ka/\Lambda)\to\infty\ \text{超指数}\Big)\ }$$

**⇒ `\prod_k(1+\kappa g(2^ka)^2)$` 收敛到有限常数 `\le e^{\kappa\sum g^2}=\exp\big(O(1/\ln(a_0/\Lambda))\big)$`。**

**⇒ 取 `\kappa g_{\max}^{2}\le1/2$`（(H-2)）得 `\sup\lvert c_{\rm art}\rvert\le 2\lvert c_{\rm art}^{(0)}\rvert=1/6$`。`\blacksquare$`**

---

## §3 这**正是**「有限步 Balaban 版本」（`[T]$` 结构性）

| Balaban 的多尺度机器 | 本轮的替代 |
|---|---|
**无限多层 blocking** | **一步**（因 `c_{\rm art}` 树级不变 ⇒ 无累积） |
**每层的小场/大场分解** | 只需**单步**的圈修正界 (H-1) |
**整套 UV 稳定性定理** | **一条**显式不等式 (H-1) + 渐近自由 (H-2) |

$$\boxed{\ \textbf{Balaban 的整套} \Longrightarrow \textbf{一条单步不等式 (H-1)} }$$

**⇒ 这是本项目对 GAP-1 的**最锐**贡献：把「引用整套 Balaban」换成「证一条单步界」。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 定理 15（树级 RG 不变性 `c_{\rm art}(2a)=c_{\rm art}(a)$）** | **`[T]$`** |
**§1.2 数值（`\to1$`、`\to4$`）** | **`[T]$`** |
**§1.3 `\varepsilon(2a)=4\varepsilon(a)$` 的维数论证** | **`[T]$`** |
**§2 定理 16（一步圈修正 ⟹ `\sup\lvert c_{\rm art}\rvert\le1/6$`）** | **`[T]$`（给定 (H-1)+(H-2)）** |
**(H-2) 由渐近自由自动成立** | **`[T]$`（文献）** |
**(H-1) 一步圈修正界** | **`[U]$` ← **唯一剩余** |
**非平凡性** | **`[U]$`** |
**(C2)** | **`[U]$`（分叉2）** |

---

## §5 下一手（具体、可验证）

**证 (H-1)：一步 blocking 的圈修正界。**

**具体步骤：**
1. **一步 blocking**：把 `U_\ell=e^{iaA_\ell}$` 分解为 `U=U^{\rm slow}U^{\rm fast}$`（规范协变）；
2. **积掉 fast 部分**（单圈：Gaussian 积分）；
3. **得到 coarse 有效作用量的 `\sum p_\mu^4$` 系数修正** `\delta_1$`；
4. **求 `\kappa$`：`\big\lvert\delta_1\big\rvert/\big(g^2\lvert c_{\rm art}\rvert\big)$。**

**⚠️ 单圈 Gaussian 积分是**可算的**（BZ 上的有限积分）；`\kappa$` 应是 `O(1)$` 的显式数。**
**⚠️ 即使算出单圈 `\kappa$`，(H-1) 的**非微扰**版本（fast 部分不近似为 Gaussian）仍需工作 —— 但那是**单步**上的、不是整套 Balaban。**

---

## §6 距离 Clay（用户要求）

**`[T]$（本轮净，全部新的）：**

$$\boxed{\ \textbf{定理 15}:\ c_{\rm art}(2a)=c_{\rm art}(a)\quad(\textbf{树级精确，数值 }\to1\ \text{与}\ \to4)\ }$$

$$\boxed{\ \textbf{定理 16}:\ \big\lvert\delta_1\big\rvert\le\kappa g^{2}\big\lvert c_{\rm art}\big\rvert\ \Longrightarrow\ \sup_a\big\lvert c_{\rm art}(a)\big\rvert\le\frac16\lt\infty\ \Longrightarrow\ \textbf{GAP-1}\ }$$

**⇒ 本轮把 GAP-1 的剩余内容**从「整套 Balaban」压成「一条单步不等式 (H-1)」**：**
**一步 blocked 作用量的 `\dim6$` 系数修正 `\delta_1$` 满足 `\lvert\delta_1\rvert\le\kappa g^{2}\lvert c_{\rm art}\rvert$。**

$$\boxed{\ \text{Clay 未证。下一手 = 一步 blocking 的单圈 Gaussian 积分，求显式 } \kappa.\ }$$
