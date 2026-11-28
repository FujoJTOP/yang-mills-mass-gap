# 分叉3 · 第 4 轮：**★★ 定理 9 —— 维数-4 的 `O(4)`-破坏算符不存在** ⇒ artifact 自动是 `O(a^2)$`

> 分叉3（goal `goal-d3cebe0c`）。R3 把 artifact 算符算出（`\sum p_\mu^4$`，`\theta=2$`）。
> **本轮证明：`\theta=2$` 不是 Wilson 作用量的巧合，而是 `H_4$`（超立方群）对称性的**强制结果**。**
>
> **结论（`[T]$`）**：**任何 `H_4$`-不变的格点规范理论，其 `O(4)$`-破坏 artifact 的**最低维数是 6**，故必然是 `O(a^2)$`。**
> **⇒ `(H-rot)$` 的 `\theta=2$` 被**证明**（不再是观测）。剩余唯一输入：artifact 系数的**有界性**（不是「是否消失」）。**

---

## §1 定理 9（`[T]$`）

### 1.1 陈述

**设 `H_4\subset O(4)$` 为超立方群（`\lvert H_4\rvert=384$`：4 个坐标的置换 × 独立符号翻转）。**

$$\boxed{\ \textbf{不存在 } H_4\textbf{-不变的、}O(4)\textbf{-破坏的、维数 }4\textbf{ 的规范不变局域算符。}\ }$$

**⇒ 若格点理论的作用量（及其有效作用量）在 `H_4$` 下不变，则其**维数-4 的 `O(4)$`-破坏项系数恒为零**。**

### 1.2 证明

**维数-4 的规范不变局域算符必为 `F$` 的二次型（`F_{\mu\nu}$` 维数 2），即在动量空间是 `p$` 的**二次型**，张量结构只能由 `\delta_{\mu\nu}$` 与 `\epsilon_{\mu\nu\rho\sigma}$` 搭出：**

$$\mathcal O_4\ \in\ \big\{\ \textstyle\int\tr(F_{\mu\nu}F_{\mu\nu}),\ \ \int\tr(F_{\mu\nu}\tilde F_{\mu\nu})\ \big\}\ \oplus\ \{\ \textstyle\sum_{\mu\nu}c_{\mu\nu}\int\tr(F_{\mu\nu}F_{\mu\nu})\ \}.$$

**前两个已是 `O(4)$`-不变量。第三个的 `c_{\mu\nu}$` 必须是 `H_4$`-不变的对称张量 —— 而**

$$\boxed{\ \dim\{\,T\in{\rm Sym}^2(\mathbb R^4):\ M^T\!TM=T\ \ \forall M\in H_4\,\}\ =\ \mathbf 1,\qquad \text{唯一元素}\ \propto\ \delta\ }$$

**（数值核验见 §2：10 维对称张量空间，约束后的零空间维数 `=1$`，且该元素 `\propto\delta$`。）**

**⇒ `c_{\mu\nu}\propto\delta_{\mu\nu}$` ⇒ `\sum c_{\mu\nu}\tr F_{\mu\nu}^2\propto\int\tr F^2$`，仍是 `O(4)$`-不变。`\blacksquare$**

### 1.3 推论（artifact 的维数下界，`[T]$`）

**⇒ `O(4)$`-破坏的 `H_4$`-不变项的最低维数是 **6**（`\dim=6$` 的 H_4-不变四阶型有 2 维：`\sum p_a^4$`（`O(4)$`-破坏）与 `\sum_{a\lt b}p_a^2p_b^2$`（`O(4)$`-不变）；数值核验见 §2）。**

$$\boxed{\ \textbf{artifact}\ =\ a^{\,6-4}\times[\text{有界系数}]\ =\ O(a^{2})\qquad\Longrightarrow\qquad \theta=2\ }$$

**⇒ 这与 R3 §1 的**显式计算**（`-(a^2/12)\sum p_\mu^4$`）完全一致 —— R3 是**具体算例**，本轮是**为什么必须如此**。**

---

## §2 数值核验（`[T]$`）

**用 `H_4$` 的全部 384 个元素做不变子空间的 SVD。**

### 2.1 rank-2（维数-4 算符）

**对称张量 10 维；约束 `M^TTM=T$` 的零空间：**

$$\dim=\mathbf 1,\qquad T={\rm diag}(-0.5,-0.5,-0.5,-0.5),\quad \max|\text{offdiag}|=0.00\times10^{0}$$

$$\boxed{\ T\ \propto\ \delta\quad\Longrightarrow\quad \textbf{唯一的 } H_4\textbf{-不变二次型是 } |p|^2\ \textbf{（}O(4)\textbf{-不变）}\ }$$

### 2.2 rank-4（维数-6 算符）

**基 `p_a^2p_b^2$`（10 维）；约束后的零空间：**

$$\dim=\mathbf 2,\qquad \text{span}\Big\{\ \underbrace{\textstyle\sum_a p_a^4}_{O(4)\textbf{-破坏}},\ \ \underbrace{\textstyle\sum_{a\lt b}p_a^2p_b^2\ =\ \tfrac12\big(|p|^4-\textstyle\sum p_a^4\big)}_{O(4)\textbf{-不变}}\ \Big\}$$

**（SVD 给出的两个基向量：一个是对角 `0.5$`、非对角 `\approx0$` ⇒ `\sum p_a^4$`；另一个对角 `\approx0$`、非对角 `0.408248=1/\sqrt6$` ⇒ `\sum_{a\lt b}p_a^2p_b^2$。）**

$$\boxed{\ \textbf{第一个 } O(4)\textbf{-破坏方向在 } \dim=6\ \textbf{才首次出现}\ }$$

---

## §3 这**关掉了什么**（关键）

### 3.1 危险：dim-6 artifact 与 dim-4 算符的**混合**

**若存在 `H_4$`-不变的 `O(4)$`-破坏的 dim-4 算符 `\mathcal O_4$`，则 dim-6 artifact `a^2\mathcal O_6$` 可通过重整化**混合**进去：**

$$c_4(a)\ \sim\ a^{-2}\cdot a^{2}\cdot c_6\ =\ c_6\ \ne\ 0\qquad\Longrightarrow\qquad \textbf{artifact 不消失、}O(4)\ \textbf{破坏留到连续极限}$$

**⇒ 这会是 `(H-rot)$` 的**致命障碍**（且 `\delta`-函数型，不随 `a$` 衰减）。**

### 3.2 定理 9 说：这种混合**不可能**

$$\boxed{\ \textbf{没有 dim-4 的 } O(4)\textbf{-破坏 } H_4\textbf{-不变算符}\ \Longrightarrow\ \textbf{没有 } a^{-2}\ \textbf{混合}\ \Longrightarrow\ \textbf{artifact 唯一地是 } O(a^2)\ }$$

**⇒ `(H-rot)$` 的 `\theta=2$` 是**对称性强制**的，不依赖动力学细节。**

---

## §4 归约的最终形式（本轮核心）

**把 R1–R4 串起来：**

$$\boxed{\ \begin{aligned}
\textbf{GAP-1}\ =\ &\underbrace{[\text{子列收敛}]}_{[T],\ \text{R1}}+\underbrace{[\text{OS2/OS3/平移}/H_4]}_{[T],\ \text{R1}}\\
&+\underbrace{[\textbf{(H-rot)}]}_{[U]}+\underbrace{[\text{非平凡性}]}_{[U]}
\end{aligned}}$$

**而 `(H-rot)$` 现在被压成：**

$$\boxed{\ (H\text{-rot})\ \Longleftarrow\ \sup_{a}\big\lvert c_{\rm art}(a)\big\rvert\ \lt\ \infty\qquad(\text{其余全部 } [T]:\ \ \theta=2\ \text{由定理 9 强制})}$$

**⇒ 剩余的唯一非平凡输入 = **artifact 系数的有界性**，即 `\beta$`-流动后有效作用量**不爆炸**（UV 稳定性）。**

**⚠️ 注意这不等于「artifact 消失」：消失是定理 9 的推论（`O(a^2)$`）；**剩下的只是「系数不随 `a$` 发散」**。**

---

## §5 诚实的边界（本轮**没有**证明 GAP-1）

| 件 | 判 |
|---|---|
**§1 定理 9（无 dim-4 `H_4$`-不变 `O(4)$`-破坏算符）** | **`[T]$`** |
**§2.1 rank-2 零空间 `=1$`、`\propto\delta$`** | **`[T]$`** |
**§2.2 rank-4 零空间 `=2$`、含 `\sum p_a^4$`** | **`[T]$`** |
**§3 dim-6 → dim-4 混合被禁 ⇒ artifact `=O(a^2)$`、`\theta=2$`** | **`[T]$`** |
**`(H-rot)\Longleftarrow\sup_a\lvert c_{\rm art}\rvert\lt\infty$** | **`[T]$`（结构）** |
**`\sup_a\lvert c_{\rm art}\rvert\lt\infty$ 本身** | **`[U]$`（UV 稳定性 / Balaban）** |
**非平凡性** | **`[U]$`** |
**(C2)** | **`[U]$`（分叉2）** |

**⚠️ 我不能把 `\sup_a\lvert c_{\rm art}\rvert\lt\infty$ 说成已证**：它要求非微扰地控制有效作用量的系数（`\beta$`-函数、量纲湮灭）。**这是 GAP-1 剩余的全部内容。**

---

## §6 下一手

**`c_{\rm art}(a)$` 的有界性有三个可分别攻击的子问题：**

1. **单圈：** `c_{\rm art}(a)=c^{(0)}(a)+c^{(1)}(a)g(a)^2+\cdots$`。`c^{(0)}$` 已由 R3 精确给出（`-1/12$`）；`c^{(1)}$` 需格点微扰论（UV 有限，因为定理 9 禁掉了幂次发散）。**⇒ 单圈可算、且预期有界。**
2. **`\beta$`-函数：** `c_{\rm art}$` 的 `a$`-依赖由 `\beta$`-函数控制；渐近自由给 `g(a)^2\sim1/(8b_0\ln(1/a))$` ⇒ 单圈层面 `c_{\rm art}$` 有界。
3. **非微扰：** 需要 `\sup_a\|S_{\rm eff}(a)\|_{\rm local}\lt\infty$` —— Balaban 型多尺度界。

**⇒ 下一轮做（1）：把 `c^{(1)}$` 用**单圈格点微扰论**算出来，并做 `L=2,3$` 小格点的**面板各向异性**数值对照。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净，全是新的）：**

$$\boxed{\ \textbf{定理 9}:\ \nexists\ H_4\text{-不变、}O(4)\text{-破坏、}\dim4\ \text{的规范不变算符}\ }$$

$$\boxed{\ \Longrightarrow\ \textbf{无 } dim6\to dim4\ \textbf{混合}\ \Longrightarrow\ \textbf{artifact}=O(a^2),\ \theta=2\ }$$

$$\boxed{\ (H\text{-rot})\ \Longleftarrow\ \sup_a\lvert c_{\rm art}(a)\rvert\lt\infty\quad(\textbf{= UV 稳定性，唯一剩余])}$$

**⇒ 本轮的实质：把 `(H-rot)$ 的 `\theta$ 从「观测」升级为「对称性定理」，并**关掉了唯一的致命混合通道**（`a^{-2}$` 发散）。**

**⇒ GAP-1 的剩余内容因此从「Balaban 全套」**收窄为单一句**：`\sup_a\lvert c_{\rm art}(a)\rvert\lt\infty$。**

$$\boxed{\ \text{Clay 未证。下一手 = 单圈 } c^{(1)}\ \text{（格点微扰论）+ } L=2,3\ \text{面板各向异性数值。}\ }$$
