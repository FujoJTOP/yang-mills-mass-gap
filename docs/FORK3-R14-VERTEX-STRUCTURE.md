# 分叉3 · 第 14 轮：**单圈 artifact 的顶点结构** —— 只有 setting-sun 产生它；U(1) Wilson 的单圈 artifact **为零**

> 分叉3（goal `goal-d3cebe0c`）。R13 在 `\varphi^{4}$` 上算出了单圈 artifact（`c_4=4.42\times10^{-5}$`）。
> **本轮确定**哪一类单圈图能产生 `O(4)$`-破坏 artifact**，并得到一个 `[T]$` 的零结果（U(1) Wilson）。**

---

## §1 定理 20（`[T]$）：tadpole 不产生 artifact

### 1.1 陈述

**四顶点（quartic）tadpole 图给出的自能修正是 `O(4)$`-不变的：**

$$\Pi^{(1)}_{\rm tadpole}\ =\ c_0\sum_{\mu\lt\nu}\theta_{\mu\nu}^{2},\qquad c_0=-\frac{\beta}{4}\big\langle\theta^{2}\big\rangle$$

**而 `\sum_{\mu\lt\nu}\theta_{\mu\nu}^{2}$` 是**格点版 `\sum F_{\mu\nu}^{2}$**（对全部 6 个 pair 求和、无偏好方向）⇒ **`O(4)$`-不变作为算符**。**

**⇒ tadpole **不**贡献 `O(4)$`-破坏 artifact。`\blacksquare$`**

### 1.2 证明要点

**`\langle\theta_{\mu\nu}^{2}\rangle$` 与 `(\mu,\nu)$` 无关：`H_4$` 在 6 个 plaquette 型上**传递**（`\lvert H_4\rvert=384$`、轨道大小 6）、自由 propagator 是 `H_4$`-不变的。**
**⇒ `\Pi^{(1)}=c_0\sum_{\mu\lt\nu}\theta_{\mu\nu}^{2}$`，而该和作用**不区分**任何方向 ⇒ `O(4)$`-不变。∎**

---

## §2 推论（`[T]$）：U(1) Wilson 理论的单圈 artifact **为零**

**U(1) Wilson 作用量 `S=\beta\sum_p(1-\cos\theta_p)$`。`\cos$` 是**偶**函数：**

$$S\ =\ \beta\sum_p\Big[\frac{\theta_p^{2}}{2}-\frac{\theta_p^{4}}{24}+\frac{\theta_p^{6}}{720}-\cdots\Big]$$

$$\boxed{\ \textbf{没有三次顶点}\ \Longrightarrow\ \textbf{单圈只有 tadpole}\ \Longrightarrow\ \textbf{单圈 artifact}=0\ }$$

**⇒ **`O(4)$`-破坏 artifact 在一阶是**非阿贝尔**效应**（需三次顶点 = 交换子项）。**

### 2.1 与 `\varphi^{4}$` 的交叉核对（`[T]$）

**`\varphi^{4}$` 也只有四次顶点，但 R13 算出了非零 `c_4=4.42\times10^{-5}$`。**

**⚠️ 不矛盾**：R13 算的是**bubble（setting-sun 型）** `\int G(k)G(k+p)$` —— 该图**有内动量流过 `p$`**，`O(\lambda^{2})$、`p$`-依赖，因此携带 artifact。**

**⇒ 真正的判据不是「顶点次数」，而是**「图是否有内动量流过外动量 `p$`」**：**

$$\boxed{\ \textbf{tadpole（无内动量流）}:\ O(4)\textbf{-不变};\qquad \textbf{setting-sun（有内动量流）}:\ \textbf{携带 artifact}\ }$$

---

## §3 对 SU(2) 的后果（`[T]$` 结构）

**SU(2) Wilson 作用量**同时有**三次与四次顶点**（来自 `\frac12\tr[U_\mu,U_\nu]` 的交换子项）。**

$$\boxed{\ \textbf{⇒ SU(2) 的单圈 artifact 必须由 } \textbf{3-胶子顶点的 setting-sun 图} \textbf{ 给出}\ }$$

**⇒ 要算 SU(2) 的 `\kappa$`，必须实现格点 3-胶子顶点的动量结构（这是本项目**未做**的那一步）：**

$$\Gamma_{3}^{\mu\nu\rho}(p,q,r)\ \ \text{(lattice 3-gluon vertex)},\qquad \delta\ \propto\ g^{2}\!\int\frac{d^{4}k}{(2\pi)^{4}}D(k)D(k+p)\Gamma_3\Gamma_3$$

**⇒ 这是**可算的**（BZ 上有限积分），但需要显式顶点实现。**

---

## §4 这在 GAP-1 链条上的位置

| 件 | 判 |
|---|---|
**定理 20（tadpole `O(4)$`-不变）** | **`[T]$`** |
**U(1) Wilson 单圈 artifact `=0$`** | **`[T]$`** |
**artifact 需 setting-sun（有内动量流）** | **`[T]$`** |
**`\varphi^{4}$` 单圈 `c_4=4.42\times10^{-5}$`（R13）** | **`[T]$`（数值）** |
**SU(2) 的 `\kappa$`（需 3-胶子顶点 setting-sun）** | `[C]$`（未算） |
**(H-rot) 的非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §5 更正台账（分叉3 累计 8 条，本轮无新增）

**（本轮为结构分析，无自我更正。）**

---

## §6 距离 Clay（用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \Pi^{(1)}_{\rm tadpole}=c_0\sum_{\mu\lt\nu}\theta_{\mu\nu}^{2}\ \textbf{是 } O(4)\textbf{-不变的}\ \Longrightarrow\ \textbf{tadpole 不产生 artifact}\ }$$

$$\boxed{\ \textbf{U(1) Wilson 无三次顶点} \Longrightarrow \textbf{单圈 artifact}=0;\qquad \textbf{artifact 是 setting-sun 效应}\ }$$

**⇒ GAP-1 的剩余缺口不变（`(H-rot)$ 非微扰 + 非平凡性）。**
**⇒ 但「SU(2) 的 `\kappa$` 怎么算」现在**精确**了：**3-胶子顶点的 setting-sun 图**。**

$$\boxed{\ \text{Clay 未证。下一手 = 格点 3-胶子顶点的显式实现 + setting-sun 积分。}\ }$$
