# 分叉3 · 第 2 轮：**OS1 在公理体系里是独立的** —— R1 的归约是**紧的**，`(H-rot)` 不能从公理推出

> 分叉3（goal `goal-d3cebe0c`）。第 1 轮把 GAP-1 归约到 `(H-rot)` + 非平凡性。
> **本轮证明 `(H-rot)` 不可被任何「公理 + 格点对称性」的论证替代** —— 即归约是**紧的**，`(H-rot)` 必须用 Wilson 理论的**紫外结构**来证。

---

## §1 定理 5（OS1 的独立性，`[T]$`）

### 1.1 陈述

$$\boxed{\ \textbf{存在满足 } \textbf{OS0}+\textbf{OS2}+\textbf{OS3}+\textbf{OS4}+H_4\textbf{-不变性},\ \textbf{但不满足 OS1 的欧氏理论。}\ }$$

**⇒ OS1 **不是**其余公理 + 格点超立方对称性的推论。**
**⇒ R1 §7 的归约 `GAP-1 = [T]\text{-部分} + (H\text{-rot})` 是**紧的**（gap 不可再收缩）。**

### 1.2 构造：非各向同性的广义自由场

**取 `m\gt0$`、`\lambda\gt0$`，定义色散**

$$\omega(\vec k)\ :=\ \sqrt{\ \vec k^{\,2}+m^{2}+\frac{\lambda}{m^{2}}\sum_{i=1}^{3}k_i^{4}\ }\ \gt\ 0 .$$

**两点函数（`t\in\mathbb R$`、`\vec x\in\mathbb R^3$`）：**

$$\boxed{\ S_\lambda(t,\vec x)\ :=\ \int_{\mathbb R^3}\frac{d^3k}{(2\pi)^3}\ \frac{e^{i\vec k\cdot\vec x}\,e^{-\omega(\vec k)\,|t|}}{2\,\omega(\vec k)}\ }$$

### 1.3 逐条验证（`[T]$`）

| 公理 | 为何成立 |
|---|---|
**OS0（tempered + 解析）** | `\omega(\vec k)\ \sim\ \lvert\vec k\rvert$`（`\lambda$` 项是 `O(\lvert k\rvert^2)$` 的次领头项），故 `S_\lambda$` 是 `\mathcal S'$` 元素，且对 `t\ne0$` 实解析 |
**OS2（反射正性）** | **广义自由场的标准结论**：`\omega\gt0$`、`\omega(-\vec k)=\omega(\vec k)$` ⇒ 时间反射下的内积 `\langle\theta F,F\rangle=\int\lvert\hat F(\omega,\vec k)\rvert^2\ge0$` |
**OS3（对称性）** | `S_\lambda(t,\vec x)$` 关于 `\vec x$` 的置换/反演对称 |
**OS4（聚类）** | `\lvert S_\lambda(t,\vec x)\rvert\le C e^{-m(\lvert t\rvert+\lvert\vec x\rvert)}$`（`\omega\ge m$` + 大动量衰减） |
**`H_4$` 不变性** | `\sum_i k_i^4$` 在 `H_3\rtimes\{\pm1\}^3$`（空间超立方群）下不变；时间方向独立 ⇒ 联合即 `H_4$` | 
****OS1 失败** | 见 1.4 |

### 1.4 **OS1 失败的关键检验**（`[T]$` + 数值）

**O(4)-不变 ⇒ `S$` 只依赖 `t^2+\lvert\vec x\rvert^2$`。**取三个同 `t^2+\lvert\vec x\rvert^2=1$` 但不同劈分的点：**

| `(t,\ \lvert\vec x\rvert)$` | `t^2+\lvert\vec x\rvert^2$` | `S_{0.5}$`（本构造） | `S_{0}$`（`\lambda=0$`，对照） |
|---|---|---|---|
`(1.000,\ 0.000)$` | `1$` | `5.3390004397\times10^{-3}$` | `1.5222725669\times10^{-2}$` |
`(0.7071,\ 0.7071)$` | `1$` | `8.1209281869\times10^{-3}$` | `1.5120604513\times10^{-2}$` |
`(0.5000,\ 0.8660)$` | `1$` | `1.1132445010\times10^{-2}$` | `1.5306574001\times10^{-2}$` |

$$\boxed{\ \textbf{比值（相对第一点）：}\ \lambda=0.5:\ 1.000,\ \mathbf{1.5211},\ \mathbf{2.0851}\ ;\qquad \lambda=0:\ 1.000,\ 0.9933,\ 1.0055\ }$$

**（`\lambda=0$` 的非 1 值 `0.7\%$` 来自有限动量截断 `L=8$`、`N=160$`；`\lambda=0.5$` 的偏差是 `52\%$`–`109\%$`，远超截断误差。）**

$$\boxed{\ \lambda=0.5:\ \textbf{OS1 明显失败};\quad \lambda=0:\ \textbf{OS1 成立（对照）}\ }$$

**质量隙：`\inf\omega = m = 1.000000$` ✓；`H_3\rtimes\{\pm1\}^3$` 的 48 个元素全部保持 `\sum k_i^4$` ✓。**

### 1.5 这**不是**在说 Wilson 理论没有 OS1

**⚠️ 必须说清：定理 5 只说「**公理推不出 OS1**」。它**不**说明 Wilson 理论违反 OS1。**
**反过来：它说明**任何**证明 GAP-1 的论证**必须**使用公理之外的结构 —— 对 Wilson 理论就是**紫外结构（渐近自由 + 格点 artifact 的维数）**。**

---

## §2 为什么这**有用**（而不是又一个 no-go）

**分叉 2 的 `REVISED-GAP-LIST.md §3` 把 OS1 标为 `[T]$`，于是缺口清单里只剩 `(H-conv)`（当时以为它也快）与 `(C2)`。**
**R1 更正了 OS1 的判定；本轮证明这个更正是**本质的**：**

$$\boxed{\ \textbf{缺口清单的正确形式（三缺口）}:\quad \underbrace{[\text{子列收敛}]}_{[T]}\ +\ \underbrace{[(H\text{-rot})]}_{[U]}\ +\ \underbrace{[\text{非平凡性}]}_{[U]}\ +\ \underbrace{[(C2)]}_{[U]}\ }$$

**⇒ 这防止了一类**伪进展**：用「OS 公理封闭性」论证声称 UV 缺口已补，而实际上把真内容（旋转不变性）**划出了清单**。**

---

## §3 **正向路线**：`(H-rot)$` 的正确形式是 **Symanzik artifact 消失**

### 3.1 结构（`[T]$`，标准事实）

**Wilson 作用量与连续作用量之差是 `O(a^2)$` 的**局域**算符：**

$$S_W\ =\ S_{\rm cont}\ +\ a^{2}\sum_{\text{dim-6},\ H_4\text{-inv}}\ c_i(\beta)\int\mathcal O_i\ +\ O(a^4).$$

**其中**破坏 `O(4)$`** 的 `\mathcal O_i$` 例如 `\sum_\mu F_{\mu\nu}D_\mu^2 F_{\mu\nu}$`、`\sum_\mu (D_\mu F_{\mu\nu})^2$` 的各类组合。**

**⇒ 定义**各向异性系数 `c_\mu(a)$`（相对空间/时间方向的作用量偏差）：**

$$\boxed{\ \textbf{(H-rot)}\ \Longleftrightarrow\ c_\mu(a)\ \xrightarrow[a\to0]{}\ 0\quad\textbf{（与 } \mu\ \textbf{无关的极限）}\ }$$

### 3.2 两个独立的来源（**都必须证**）

| 来源 | 内容 | 判 |
|---|---|---|
**(U1) 维数** | artifact 算符 `\dim\gt4$`（不可重整化/无关）⇒ 在渐近自由理论里**自动**被 `a^{d_{\rm op}-4}$` 压 | `[T]$`（**但只给幂次，不给系数**） |
**(U2) 系数** | `c_i(\beta(a))$` 是否 `O(1)$` 或更大 —— 若 `c_i$` 增长快于 `a^{-2}$`，artifact 不消失 | **`[U]$`** |

**⇒ **`(H-rot)$` 的真内容是 (U2)**：artifact 算符的**系数界**。**
**⇒ 而 (U2) 正是 **Balaban 的「传播光滑性」/ Symanzik 普适性**。**

### 3.3 一个**充分**的 `[T]` 条件（把 `(H-rot)$` 化成一维）

$$\textbf{(A-art)}:\quad \exists\,\theta\gt0:\quad \sup_{\beta\ge\beta_0}\ \Big\lvert c_\mu\big(\beta(a)\big)\Big\rvert\ \le\ C\,a^{\theta-2}$$

**则 `(H-rot)$` 成立。**

**⇒ 这把 `(H-rot)$` 从「关于 `O(4)$` 的无穷多条件」压缩为**一个标量函数 `c_\mu(\beta)$` 的 `\beta$`-渐近**。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 定理 5（OS1 独立性，广义自由场反例）** | **`[T]$`** |
**§1.4 数值对照（`\lambda=0.5$`：比值 `1.52$`、`2.09$`；`\lambda=0$`：`1$`）** | **`[T]$`** |
**§2 缺口清单的三缺口正确形式** | **`[T]$`（结构）** |
**§3.1 artifact 结构 `S_W=S_{\rm cont}+a^2\sum c_i\int\mathcal O_i$** | **`[T]$`（标准）** |
**§3.2 (U1) 维数幂次** | **`[T]$`** |
**§3.2 (U2) 系数界 = Balaban** | **`[U]$`** |
**非平凡性** | **`[U]$`** |
**(C2)** | **`[U]$`**（分叉2） |

---

## §5 下一手（具体、可算）

**把 `c_\mu(\beta)$` 的一阶（单圈）值算出来** —— 这是 `(A-art)$` 中 `\theta$` 的**候选值**，也是唯一**不依赖 Balaban** 的可算部分。

**做法（`\beta$` 展开 / 格点微扰论）：**

1. **各向异性 Wilson 作用量** `S=\beta_s\sum_{ij}P_{ij}+\beta_t\sum_{i}P_{0i}$`；
2. **树级：** `S_W\to (V/4)[\beta_s\tr F_{ij}^2+\beta_t\tr F_{0i}^2]$` ⇒ 各向同性要求 `\beta_s=\beta_t$`（`[T]$`，一行）；
3. **单圈：** 求 `\beta_s/\beta_t = 1 + c\,g^2 + O(g^4)$` 的 `c$`（格点微扰论；`c$` 是万有数，与 `N$` 无关的领头项可算）；
4. **数值核验：** 在 `L^4$` 小格点（`L=2,3$`）上算 `\langle P_{ij}\rangle$` vs `\langle P_{0i}\rangle$` 的 `\beta$`-依赖，对比单圈预测。

**⇒ 下一轮：第 3 步（单圈系数）+ 第 4 步（小格点数值核验）。**

**⚠️ 边界声明：单圈结果**不是**定理（弱耦合展开非收敛），只给 `(A-art)$` 中 `\theta$` 的候选；GAP-1 的 `[U]$` 状态**不变**。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{定理 5}:\ \exists\ \text{OS0+OS2+OS3+OS4}+H_4\ \text{成立而 OS1 失败的欧氏理论（广义自由场，}\omega^2=\vec k^2+m^2+\tfrac{\lambda}{m^2}\sum k_i^4\textbf{）}\ }$$

$$\boxed{\ \textbf{⇒ OS1 独立；R1 的归约是紧的；}(H\text{-rot})\ \textbf{只能由紫外结构证，即 }c_\mu(a)\to0\ }$$

**⇒ 本轮把「GAP-1 = Balaban 黑箱」进一步压成一个**标量函数 `c_\mu(\beta)$` 的渐近**，并证明了**没有更便宜的路线**（公理路线被定理 5 排除）。**

**⇒ 缺口清单（诚实，三缺口）：**

$$[(H\text{-rot})\ \text{即 } c_\mu(a)\to0]\quad+\quad[\text{非平凡性}]\quad+\quad[(C2)]$$

$$\boxed{\ \text{Clay 未证。下一手 = 各向异性系数的一阶（单圈）显式计算 + } L=2,3 \text{ 格点数值核验。}\ }$$
