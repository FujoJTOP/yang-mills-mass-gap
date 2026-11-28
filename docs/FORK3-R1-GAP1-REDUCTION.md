# 分叉3 · 第 1 轮：**GAP-1 的精确归约** —— `(H-conv)` 的**大头是自由的**，真内容只剩「旋转不变性」一条

> 分叉3（goal `goal-d3cebe0c`），唯一责任 = Clay 的 **GAP-1（UV 侧）**。
> 本轮不引用整套 Balaban 定理，而是**把 (H-conv) 拆到底**：哪些是 `[T]`、哪一条是真内容。
>
> **结论（本轮净）**：
> 1. **一致界 + Banach–Alaoglu ⇒ 子列弱-* 收敛**：`[T]`（不需要 Balaban）；
> 2. **OS2 在弱-* 极限下封闭**：`[T]`，**且不需要连续性**（比分叉2 的更强）；
> 3. **平移不变性、`H_4`（超立方）不变性**：`[T]`；
> 4. **`[★ 更正]` OS1（欧氏旋转不变）**不**由格点对称性给出** —— 分叉2 的 `C1-OS-CLOSURE.md §2` 在旋转部分**无效**；
> 5. **⇒ GAP-1 的真内容 = 一条精确陈述 `(H-rot)`**（格点各向异性在 `a→0$` 时消失），加**非平凡性**。
>
> **⇒ 这把「Balaban 650 页」换成了一条**可命名的数学命题**，且指明了它**不是**对称性、而是**普适性/Symanzik** 命题。**

---

## §1 设定（与 `C1C2-CHAIN.md §1` 一致，补足精确性）

**格点：`\Lambda_a = (a\mathbb Z)^4$` 的环面，`L_a$` 为边长，`a|L_a$`，`L_a\to\infty$`、`a/L_a\to0$`。**

**Wilson 测度：**

$$d\mu_{a}\ =\ Z_a^{-1}\exp\Big(-\beta_a\sum_{p}\big(1-\tfrac12\tr U_p\big)\Big)\prod_{\ell\in\Lambda_a}dU_\ell,\qquad \beta_a=\beta(a)\to\infty .$$

**可观测量：固定形状 `\gamma$` 的 Wilson 环 `W_\gamma$`（任意平移），`\gamma$` 取基本 plaquette 与更大环。**

$$\boxed{\ |W_\gamma(U)|\ \le\ 2\qquad\textbf{（SU(2) 基础表示，}\tr U\in[-2,2]\textbf{）}\ }$$

**Schwinger 函数（\underline{直接定义为分布}，绕开插值问题）：对 `f_i\in\mathcal S(\mathbb R^4)$`，**

$$S^{(a)}_m(f_1,\ldots,f_m)\ :=\ \Big\langle\ \prod_{i=1}^m\Big(a^4\!\!\sum_{x_i\in\Lambda_a}\!\!f_i(x_i)\,W_{\gamma_i}(x_i)\Big)\Big\rangle_{\!d\mu_a}$$

**其中 `W_{\gamma_i}(x_i)$` 是把 `\gamma_i$` 平移到格点 `x_i$` 的 Wilson 环。**

**⇒ 这是 `\mathcal S'(\mathbb R^{4m})$` 中的元素，**不需要把格点函数插值到连续点**。**

---

## §2 定理 1（`a$`-一致界，`[T]$`）

**由 `|W_\gamma|\le2$` 与 `\mu_a$` 是概率测度：**

$$\big|S^{(a)}_m(f)\big|\ \le\ 2^m\prod_{i=1}^m\Big(a^4\!\!\sum_{x_i\in\Lambda_a}\!\!|f_i(x_i)|\Big)\ \le\ 2^m\prod_i\|f_i\|_{L^1}(1+o(1)).$$

$$\boxed{\ \|S^{(a)}_m\|_{\mathcal S'}\ \le\ C_m\prod_i\|f_i\|_{L^1}\qquad\textbf{对 } a\ \textbf{一致}\ }$$

**⇒ 这把 OS0 的「temperedness」一项**完全解决了**（`\mu_a$` 是概率测度 + 观测有界）。**

---

## §3 定理 2（紧性 / 子列收敛，`[T]$`）

**`\mathcal S'(\mathbb R^{4m})$` 的有界集弱-* 相对紧（Banach–Alaoglu，`\mathcal S$` 是 Fréchet–Montel 空间）。**

$$\boxed{\ \exists\,a_{n_k}\downarrow0,\ \exists\,S_m\in\mathcal S'(\mathbb R^{4m}):\quad S^{(a_{n_k})}_m\ \xrightarrow{\ \mathcal S'\ }\ S_m\quad\forall m\ }$$

**⇒ **这就是 (H-conv) 在分布意义下的全部内容，`[T]$`。**
**⚠️ 注意：分叉2 的 `(H-conv)` 写成**逐点收敛** `S^{(n)}_m(x_1,\ldots,x_m)\to S_m(x_1,\ldots,x_m)$ —— 那是**更强、且不必要**的要求（它需要插值，而这正是难点）。OS 重构只需要分布收敛。**

---

## §4 定理 3（OS2 在弱-* 极限下封闭，`[T]$，**不需要连续性**）

### 4.1 陈述

**设 `S^{(a)}\to S$` 弱-*，且每个 `S^{(a)}$` 满足 OS2。则 `S$` 满足 OS2。**

### 4.2 证明

**取 `F=(F_1,\ldots,F_m)$`，每个 `F_i$` 是 `\mathcal S(\mathbb R^{4})$` 的元素、支撑在 `t\gt0$` 且 `t\ge\delta\gt0$`。**

**格点化：`F^{(a)}_i(x) := F_i(x)$` 在 `x\in\Lambda_a$` 上取值（`a\lt\delta/2$` 时支撑与 `t=0$` 隔开）。**

**OS2 在格点上（Osterwalder–Seiler 1978，`[T]$` 文献）：**

$$\Big\langle\theta F^{(a)},\,F^{(a)}\Big\rangle_{d\mu_a}\ \ge\ 0\qquad\forall a .$$

**左边按定义展开成有限个 `S^{(a)}_{m+m'}(F^{(a)}\text{-组合})$。由弱-* 收敛，展开的每一项收敛到对应的 `S_{m+m'}(F\text{-组合})$；有限和 ⇒ 左边收敛。**

$$\boxed{\ \big\langle\theta F,F\big\rangle_{S}\ =\ \lim_{a\to0}\big\langle\theta F^{(a)},F^{(a)}\big\rangle_{d\mu_a}\ \ge\ 0\ }\qquad\blacksquare$$

**⇒ **OS2 封闭 `[T]$`。**`

### 4.3 与分叉2 的差别（改进，不是重复）

**分叉2 的 `C1-OS-CLOSURE.md §3` 要求 `S_m$` **连续**（从而三角不等式/积分收敛可控），并因此在 §8 记下一个技术陷阱。**
**本节的论证**不需要**连续性 —— 因为 OS2 的左边对每个**固定**的 `F$` 只是一个**有限和**，弱-* 收敛直接传递正性。**
**⚠️ 这**不**意味着分叉2 错了（他们的结论对），只是**条件可以去掉**。**

---

## §5 定理 4（平移不变性 + `H_4$` 不变性，`[T]$`）

### 5.1 平移 `T(4)$`：**封闭**

**`\mu_a$` 在 `a\mathbb Z^4$` 平移下**精确**不变。对 `t\in\mathbb R^4$` 取 `t_a := a\cdot{\rm round}(t/a)$`，则 `|t_a-t|\le a\sqrt2/2$`、且 `f(\cdot-t_a)\to f(\cdot-t)$` 在 `\mathcal S$` 中。**

$$S_m(f(\cdot-t))=\lim_a S^{(a)}_m(f(\cdot-t_a))=\lim_a S^{(a)}_m(f(\cdot-t))=S_m(f).$$

$$\boxed{\ \textbf{`T(4)$` 不变性封闭}\ }$$

### 5.2 超立方群 `H_4$`：**封闭**

**`H_4 = \{\text{坐标置换}\}\rtimes\{\pm1\}^4$`（**阶 `384$`**）是每个 `\Lambda_a$` 的**精确**对称群。**

$$\boxed{\ \textbf{`H_4$` 不变性封闭}\ }\qquad(\text{与 §5.1 同理，无需逼近})$$

**⇒ 极限在 `H_4\ltimes T(4)$` 下不变（= `E(4)$` 的**离散子群**）。**

---

## §6 **★ 更正：OS1（连续旋转不变）**不**封闭**（`[T]$`）

### 6.1 分叉2 的论证

**`C1-OS-CLOSURE.md §2` 写：**

> 「每个 `S^{(n)}$` 在格点平移/旋转群下不变。**粗格点上的共同子群在 `a_n\to0$` 时趋于满欧氏群 `E(4)$`。**」

### 6.2 为什么这**在旋转部分是错的**

**「粗格点上的共同子群」= `\bigcap_a {\rm Sym}(\Lambda_a) = H_4\ltimes a\mathbb Z^4$`。其**旋转部分恒为 `H_4$`（一个**有限**群，阶 384，与 `a$` 无关）。**

$$\boxed{\ H_4\ \text{是有限的}\ \Longrightarrow\ \operatorname{dist}\big(R,\,H_4\big)\ \ge\ \delta_R\gt0\quad\textbf{对 } R\in O(4)\setminus H_4\ }$$

**⇒ 不存在 `h_k\in H_4$` 使 `h_k\to R$`。**
**⇒ 分叉2 §2 中「取格点近似序列 `(R_k,t_k)\to(R,t)$`」这一步**对旋转无法执行**。**
**（平移部分 `a\mathbb Z^4$` 在 `a\to0$` 时确实稠密于 `\mathbb R^4$` ⇒ §5.1 的平移封闭有效。）**

### 6.3 逻辑缺口的实在性（反例说明）

**`H_4$`-不变 + 连续**不**蕴含 `O(4)$`-不变。例如**

$$g(x)\ =\ |x|^2+\lambda\sum_{i=1}^4 x_i^4$$

**在 `H_4$` 下不变；当 `\lambda\ne0$` 时**不是** `O(4)$`-不变（例如把 `(1,0,0,0)$` 转 `45°$`）。**

$$\boxed{\ \textbf{OS1 不是形式推论；它是关于极限理论的**动力学断言**}\ }$$

### 6.4 状态表（修正分叉2 的 `REVISED-GAP-LIST.md §3`）

| OS 公理 | 分叉2 原判 | **本分叉3 修正** |
|---|---|---|
`OS0$`（temperedness） | `[T]$`（给定 (C2)） | **`[T]$`（§2，**不需要** (C2)）** |
`OS0$`（非重合点解析性） | `[T]$`（给定 (C2)） | `[T]$`（给定 (C2)，引分叉2） |
`OS1$`（平移） | `[T]$` | **`[T]$`（§5.1）** |
`OS1$`（**旋转**） | **`[T]$`** | **`[U]$` —— 分叉2 的论证无效** |
`OS2$` | `[T]$`（+ 连续性） | **`[T]$`（无需连续性，§4）** |
`OS3$` | `[T]$` | **`[T]$`（平凡）** |
`OS4$` | `[T]$`（给定 (C2)） | `[T]$`（给定 (C2)，引分叉2） |

---

## §7 **GAP-1 的精确化归约**（本轮核心）

**由 §2–§6：**

$$\boxed{\ \textbf{GAP-1}\ =\ \underbrace{[\text{子列收敛}]}_{[T],\ \S3}\ +\ \underbrace{[\text{OS2/OS3/平移}/H_4]}_{[T],\ \S4\text{–}\S5}\ +\ \underbrace{[\textbf{(H-rot)}]}_{[U]}\ +\ \underbrace{[\textbf{非平凡性}]}_{[U]}\ }$$

### (H-rot)：精确陈述

$$\boxed{\ \forall m,\ \forall f\in\mathcal S(\mathbb R^{4m}),\ \forall R\in O(4):\quad \Big|S^{(a)}_m(f)-S^{(a)}_m(f\circ R)\Big|\ \xrightarrow[a\to0]{}\ 0\ }$$

**定理：`(H-rot)\Rightarrow` 极限 `S_m$` 是 `O(4)$`-不变的（即 OS1）。**
**证明：`S_m(f\circ R)=\lim_a S^{(a)}_m(f\circ R)=\lim_a S^{(a)}_m(f)=S_m(f)$。`\blacksquare$**

### 非平凡性

**`S\ne S^{\rm free}$`（或至少：极限理论的连通 2-点函数 `\ne0$` 且有质量）。**

---

## §8 **`(H-rot)` 到底是什么**（它**不是**对称性）

**⚠️ 关键：`(H-rot)` **不能**由格点对称性推出（§6）。它是：**

$$\boxed{\ \textbf{「格点破坏 } O(4)\ \textbf{ 的 artifacts 在 } a\to0\ \textbf{ 时消失」}\ }$$

**⇒ 这正是 **Symanzik 的连续极限普适性** / Balaban 的「传播光滑性（propagation of smoothness）」。**

### 一个充分条件（精确）

$$\textbf{(H-art)}:\quad \exists\,\theta\gt0,\ k,\ C_m:\quad \Big|S^{(a)}_m(f)-S^{(a)}_m(f\circ R)\Big|\ \le\ C_m\,a^{\theta}\prod_i\|f_i\|_{C^{k}}$$

**⇒ `(H-art)\Rightarrow(H-rot)`。**

**⚠️ `(H-art)` 的 `a^\theta$` 型界需要**插值**（把格点函数与控制连续位置的 `f\circ R$` 比较）—— 这就是插值/光滑性问题本身。**

### 为什么不能靠「把 `R$` 用 `H_4$` 逼近」

**见 §6.2：`H_4$` 有限。**

### 为什么不能靠「强耦合展开」

**固定 `\beta$`、`a\to0$` 时格点关联长度 `\xi_{\rm lat}=O(1)$` ⇒ 物理关联长度 `a\xi_{\rm lat}\to0$` ⇒ 极限是**超局部（ultralocal）**的 ⇒ **平凡**。⇒ 强耦合区**不能**给出非平凡连续极限，也就**不是** Clay 的设定。**

**⇒ 必须 `\beta_a\to\infty$`（渐近自由）⇒ `(H-rot)` 只能在弱耦合端证 ⇒ **这就是 Balaban。**

---

## §9 外部文献状态（`[C]$`，只读摘要/搜索片段，未逐字核正文）

**检索式（`web_search`，工具 OK）：**
`"Balaban renormalization group lattice gauge theory continuum limit construction mass gap status"`、`"Osterwalder Schrader axioms lattice gauge theory continuum limit Euclidean invariance rotations problem"`。

**返回的要点（作为**外部信息**记录，不作为项目断言的依据）：**

| 要点 | 来源 |
|---|---|
**Balaban 系列建立的是「紫外稳定性」，不构造连续极限族/无穷体积/完整 OS 数据/物理质量隙** | [zenodo record 21403039](https://zenodo.org/records/21403039/files/Yang-Mills%20Existence%20and%20the%20Mass%20Gap.pdf?download=1#21#58#21) |
**「子列连续极限已构造、除连续旋转不变性外的 OS 公理已验证」——与本文 §7 的分解**完全一致** | [zenodo record 18825033](https://zenodo.org/records/18825033#1) |
**有工作声称补上「超立方各向异性在标度极限消失」** | [同上](https://zenodo.org/records/18825033#1) |

**⚠️ 这些都是 Zenodo 预印本，**未经同行评审**，我**不**把它们当作已确立结果；只用来确认「问题被外部独立地按同样方式分解」。项目内的断言仍只依赖本文 §2–§7 的证明。**

**Balaban 原文（需逐字核后再引用）：** T. Balaban, *Renormalization group approach to lattice gauge field theories I/II*, Comm. Math. Phys. **109** (1987) 249; **114** (1988) 193；以及后续 *Comm. Math. Phys.* 系列（1989–1998）。**标注：未逐字核，只据二手描述。**

---

## §10 状态

| 件 | 判 |
|---|---|
**§2 一致界 `|S_m^{(a)}|\le2^m\prod\|f_i\|_1$** | **`[T]$`** |
**§3 Banach–Alaoglu ⇒ 子列弱-* 收敛** | **`[T]$`** |
**§4 OS2 弱-* 封闭（无需连续性）** | **`[T]$`** |
**§5 平移不变、`H_4$` 不变** | **`[T]$`** |
**§6 OS1 旋转部分**不**封闭（更正分叉2）** | **`[T]$`** |
**§7 GAP-1 归约到 `(H-rot)` + 非平凡性** | **`[T]$`** |
**`(H-rot)$` 本身** | **`[U]$`** |
**非平凡性** | **`[U]$`** |
**Balaban 原文逐字核** | 未做 |

---

## §11 下一手

**(H-rot) 的三条候选路线（按可行性）：**

1. **「质量隙 ⇒ 各向异性界」：** 用 `(C2)` 的指数聚类 + 反射正性，试图给出 `S^{(a)}_m(f)-S^{(a)}_m(f\circ R)$` 的 `a$`-界。
   **障碍**：聚类控制的是**长程**行为，各向异性是**短程（UV）** artifact。⇒ 预期**不能**单独成功。
2. **「一步 RG 的显式各向异性估计」：** 做**一次** block-spin，算 block 作用量的各向异性项 `\sum_\mu c_\mu(\beta)\,{\rm tr}\,U_{\mu\nu}$` 是否在 `\beta\to\infty$` 时 `c_\mu$` 相等。
   **这是**可算的**（`[C]$` 级 + 数值核验），且能给出 `(H-art)` 中 `\theta$` 的**候选值**。**← 本轮之后的第一个具体目标。**
3. **「各向异性作用量的严格对应」：** 若 lattice artifact 可写成各向异性作用量 `\Delta S = \sum_\mu \delta_\mu(\beta) S_\mu$`，则 `(H-rot)$` 等价于 `\delta_\mu(\beta(a))\to0$`。**这把 `(H-rot)` 化成一个**标量条件**（各向异性系数的消失），是可攻击的。**

**⇒ 下一轮：做路线 2——一步 block-spin 的各向异性系数 `c_\mu(\beta)$` 的显式计算 + 数值核验。**

---

## §12 距离 Clay（按用户要求）

**`[T]$（本轮净，全是新的）：**

$$\boxed{\ S^{(a)}_m\ \text{有 } a\text{-一致界}\ \Longrightarrow\ \text{子列弱-* 收敛};\quad \text{OS2/OS3/平移}/H_4\ \text{全部封闭}\ }$$

$$\boxed{\ \textbf{更正：OS1 的旋转部分不封闭（}H_4\ \text{有限）、GAP-1 的真内容 = }(H\text{-rot})+\text{非平凡性}\ }$$

**⇒ 本轮把 GAP-1 从「Balaban 型（黑箱）」**精确化为一条可命名的命题 `(H-rot)`**，并**纠正**了分叉2 的 OS1 误判（那条错误让他们把 OS1 从缺口清单里划掉了）。**

**⇒ 缺口清单因此**变长**（诚实的代价），但每一条都**可攻击**：`(H-rot)$`、非平凡性、`(C2)$`。**

$$\boxed{\ \text{Clay 未证。下一手 = 一步 block-spin 的各向异性系数 } c_\mu(\beta)\ \text{的显式计算。}\ }$$
