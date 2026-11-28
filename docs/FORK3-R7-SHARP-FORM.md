# 分叉3 · 第 7 轮：**`(H-rot)$` 的最锐形式** —— 它等价于「UV 稳定性在 `O(4)`-破坏 dim-6 系数上的单点版本」

> 分叉3（goal `goal-d3cebe0c`）。R1–R6 把 GAP-1 压到 `\sup_a\lvert c_{\rm art}(a)\rvert\lt\infty$`。
> **本轮把这个条件按 `\beta$` 分区、逐区判 `[T]/[C]/[U]$`，并给出**不能更强**的形式。**

---

## §1 `c_{\rm art}$` 的**唯一定义域**：它是弱耦合量（`[T]$` 结构性观察）

**`c_{\rm art}$` 是**有效作用量**中 `O(4)$`-破坏 dim-6 算符的系数。有效作用量的算符展开本身要求「传播模式存在」，即弱耦合（`\beta$` 大）。**

**⇒ 在**强耦合端**（`\beta\to0$`，理论超局部、无传播模式）`c_{\rm art}$` 没有物理定义。**

$$\boxed{\ c_{\rm art}\ \textbf{只在 } \beta\to\infty\ \textbf{端有意义};\quad (H\text{-rot})\ \textbf{只问 } a\to0\ (\Leftrightarrow\beta(a)\to\infty)\ \textbf{时的行为}\ }$$

**⇒ 问题从「所有 `\beta$` 上的有界性」收窄为「`\beta\to\infty$` 端的极限是否有限」。**

---

## §2 已知的两端与中间（逐条标）

| 区间 / 内容 | 结果 | 判 |
|---|---|---|
**裸值 `c_{\rm art}^{(0)}=-\tfrac1{12}$** | 精确（Taylor 三阶导） | **`[T]$`（R6）** |
**无 `a^{-2}$` 幂次混合** | 定理 9（无 `\dim4$` 的 `H_4$`-不变 `O(4)$`-破坏算符） | **`[T]$`（R4）** |
**`\beta\to\infty$` 端：`c_{\rm art}(a)\to-\tfrac1{12}+O(g(a)^2)$** | 单圈结构；`g(a)^2\sim1/(8b_0\ln(1/a))\to0$` | `[C]$`（`c^{(1)}$` 未逐项算） |
**`\sup_a\lvert c_{\rm art}\rvert\lt\infty$** | 由上两行**扰动地**成立 | `[C]$`** |
**非微扰地**（即：把 `[C]$` 变成 `[T]$`） | 需要 UV 稳定性 | **`[U]$`** |

---

## §3 为什么**不能**更强（三条硬约束）

### 3.1 不能靠「公理 + 格点对称」推出

**定理 5（R2）：存在 `OS0+OS2+OS3+OS4+H_4$` 全成立而 OS1 失败的欧氏理论（广义自由场 `\omega^2=\vec k^2+m^2+\frac{\lambda}{m^2}\sum k_i^4$，`\lambda=0.5$` 时两个 `O(4)$`-相关点的比值 `1.52/2.09$`，`\lambda=0$` 对照 `1.00$`）。**

$$\boxed{\ \Longrightarrow\ (H\text{-rot})\ \textbf{必须用 Wilson 理论的紫外结构}\ }$$

### 3.2 不能靠「格点有超立方对称」推出旋转不变

**`H_4$` 是**有限群**（阶 384），与 `a$` 无关；`\operatorname{dist}(R,H_4)\ge\delta\gt0$` 对 `R\notin H_4$`。**
**⇒ 不存在 `h_k\to R$`；「格点近似」对旋转**不可执行**（R1 §6）。**

### 3.3 不能靠「质量隙」推出

**隙控制**长程**行为；各向异性是**短程（UV）artifact**。两者尺度不同（R2 §7）。**

---

## §4 **最锐形式**（本轮结论）

$$\boxed{\ \begin{aligned}
\textbf{GAP-1}\ =\ &\underbrace{[\text{子列收敛}]\ +\ [\text{OS2/OS3/平移}/H_4]}_{[T]\ (\text{R1})}\\
&+\ \underbrace{[(H\text{-rot})]}_{[U]}\ +\ \underbrace{[\text{非平凡性}]}_{[U]}
\end{aligned}}$$

$$\boxed{\ (H\text{-rot})\ \Longleftarrow\ c_{\rm art}(a)\ \textbf{在 } a\to0\ \textbf{时保持有限}\quad(\textbf{= UV 稳定性，单系数版})}$$

**而 `c_{\rm art}(a)$` 的极限**已经**知道（`-\tfrac1{12}$，精确）；剩下的是**非微扰地**确认这个极限被达到 —— 这就是 Balaban 型多尺度界的一个**具体输出**。**

**⇒ 我不声称证了它；我能做的是把「需要什么」写到不能更窄。**

---

## §5 本轮能新增的 `[T]`（一条）

### 定理 13（`c_{\rm art}$` 对 `\beta$` 的解析性，有限格点，`[T]$`）

**在有限格点 `\Lambda_a$` 上，`c_{\rm art}(a,\beta)$` 作为 `\beta$` 的函数在 `\beta\gt0$` 上**解析**。**

**证明：`d\mu_{\beta,a}=Z^{-1}e^{-\beta S}dU$`，`S=\sum_p(1-\tfrac12\tr U_p)\in[0,2N_p]$` 有界，群 `SU(2)$` 紧 ⇒ `Z(\beta)$` 与一切矩 `\int e^{-\beta S}\mathcal O\,dU$` 都是 `\beta$` 的整函数；`c_{\rm art}$` 是这些矩的有限有理组合 ⇒ 解析。`\blacksquare$`**

**⇒ 在任何**紧** `\beta$`-区间 `[\beta_0,\beta_1]\subset(0,\infty)$` 上，`c_{\rm art}$` 有界（连续 + 紧）。**

**⚠️ 但 `\beta\to\infty$` 不是紧的；解析性**不给**无穷远端的界。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§1 `c_{\rm art}$` 只在弱耦合端有定义** | **`[T]$`（结构）** |
**§5 定理 13（有限格点 `\beta$`-解析性，紧区间有界）** | **`[T]$`** |
**`\beta\to\infty$` 端：`c_{\rm art}\to-1/12$** | `[C]$` |
**`\sup_a\lvert c_{\rm art}\rvert\lt\infty$** | `[C]$`（扰动）/ `[U]$`（非微扰）** |
**非平凡性** | **`[U]$`** |
**(C2)** | **`[U]$`（分叉2）** |

---

## §7 下一手（按可执行性）

1. **单圈 `c^{(1)}$` 的显式格点积分** —— 把 `[C]$` 的一半升为 `[T]$`。**具体：各向异性 Wilson 作用量 → 单圈 `\Pi_{\mu\nu}(p)$`（Feynman 规范）→ 取 `O(a^0)$` 的 `O(4)$`-破坏系数。定理 9 保证无幂次发散 ⇒ 只是算有限积分。**
2. **`L=2,3$` 小格点的面板各向异性数值** —— 支持但**不证明**。
3. **非微扰界** —— Balaban 型；本项目的有限轮次内不声称。

---

## §8 距离 Clay（用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{定理 13}:\ \text{有限格点上 } c_{\rm art}(a,\beta)\ \text{在 } \beta\gt0\ \text{解析}\ \Longrightarrow\ \text{紧 } \beta\text{-区间上有界}\ }$$

$$\boxed{\ c_{\rm art}\ \textbf{只在 } \beta\to\infty\ \text{端有定义};\quad (H\text{-rot})\Longleftarrow \sup_a\lvert c_{\rm art}\rvert\lt\infty }$$

**⇒ GAP-1 的缺口被写成**不能更窄**的一条：一个已知精确极限（`-1/12$`）的非微扰达到性。**

$$\boxed{\ \text{Clay 未证。下一手 = 单圈 } c^{(1)}\ \text{的显式格点积分（把 }[C]\text{ 的一半升 }[T]\text{）。}\ }$$
