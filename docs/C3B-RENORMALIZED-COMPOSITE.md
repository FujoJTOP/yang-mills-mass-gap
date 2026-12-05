# 构造性场论 · C3B-RENORMALIZED-COMPOSITE：`tr F²` 的重整化合成场 `Φ_a^{ren}` 与 `Z_a` 的指数归属

> goal `YM-4D-SU2-C-CHAIN`（组 "YM-4D-SU(2) 攻关" 总目标；无数字 goal-id）· 第 9 轮（C-3b 第 8 轮）· 2026-11-29
> 状态: **[T]**（§1 闭式构造的代数结构、§4 规范不变性、§5 `Z` 不进 `\beta(a)`）+ **[C]**（`Z_a` 的 RG 渐近，标准但方案依赖）+ **[U]**（接触项 `q_a` 的显式、方差界、OS 弱紧性/Wilson 圈族）
> 前置: `C3B-GD-EXPONENTIAL-MOMENT.md`（r8）§1/§3.1/§5.5、`C3B-RP-OS-ALGEBRA.md` §2–§4、`C3B-UM-I-III-r2.md` §1.3
> 定位: 只做缺口 (2)「重整化合成场」。**不声称 `(GD)`、`(UM-ii)` 或 C-3b `[T]`。**

---

## §0 结论（五句）

**`[T]` ① 闭式结构。** 取
$$\Phi_a^{\rm ren}(f):=Z_a^{-1}\Big[\sum_P f(x_P)\big((1-q_P)-\rho_a\big)\;-\;q_a\sum_P a^4 f(x_P)^2\Big],\qquad \rho_a:=\mathbb E_{\mu}[1-q_P],$$
`Z_a>0` 是乘性重整化常数，`q_a` 是**二次接触项**（不是线性真空能）。`\rho_a` 在 `\int f=0` 时抵消（r8 §1.2）；**线性的 `c_a\sum f` 项冗余且不改变方差——必须换成 `q_a\sum a^4f^2`**（§1.2）。

**`[C]` ② `Z_a` 的渐近是 `\beta` 的幂，不是 `a` 的幂。** 由 `\gamma_{F^2}\propto -\beta(g)/g = \gamma_1g^2+\cdots`：
$$Z_a=\Big(\frac{\beta(a)}{\beta_0}\Big)^{\gamma_1/(2b_0)}\big(1+O(1/\beta(a))\big),\qquad \frac{\gamma_1}{2b_0}=\begin{cases}1/2,&\gamma_{F^2}=-\beta/g\ \text{(brief 约定)}\\ 1,&\gamma_{F^2}=-2\beta/g\ \text{(trace-anomaly 约定)}\end{cases}$$
即 `Z_a\asymp(\ln(1/a))^{\gamma_1/(2b_0)}`——**对数幂**，比任何 `a` 的幂都温和（§2）。

**`[T]` ③ 与 `\gamma_*`、`q` 不冲突。** `Z_a` 是**场归一化**的乘性常数，**不进 `a(\beta)` 的定义**（U1 的反解只由 `a(\beta)=C_ae^{-\gamma_*\beta}\beta^q` 决定）。`\gamma_*=3\pi^2/11`、`q=51/121` 由两圈流给出，`Z` 的对数幂只进场的归一化/常数 `C`，**不改指数**（§2.3）。若有人把 `Z` 吸收进 `a(\beta)` 才会产生假冲突——正确读法是保留 `Z` 在场侧。**替代方案**：用 trace-anomaly 算子 `(\beta(g)/g)F^2`（RG 不变，`\gamma=0`）可完全去掉 `Z`（§2.4）。

**`[U]` ④ 接触项 `q_a` 与方差界。** 裸 `\mathrm{tr}F^2` 的方差 UV 发散（`\int_{|z|<1}|z|^{-8}z^3dz=\infty`）；`q_a` 必须按 OPE 的接触项选取，使
$$\mathbb E\big|\Phi_a^{\rm ren}(f)\big|^2\ \le\ C\,\|f\|^2_{H^{-4-\epsilon}}\qquad(C\ \text{与}\ a,\beta,L\ \text{无关})$$
成立。**`q_a` 的显式与这条不等式都 `[U]`**；`Z` 只负责对数部分，**消不掉 `a` 的幂次发散**（§3）。

**`[U]` ⑤ 缺口 (3) 剩余。** (2) 完成后，Wilson 圈族的矩界/紧性**不是**同一套 `Z,q_a` 直接给的：圈有界（`|W|\le1`）⇒ 矩界平凡，但 OS 重构要的是**圈族的分离性 + 紧性 + 与场的相容**；另需一张圈的（无）重整化表。单列 `[U]`（§6）。

---

## §1 闭式构造

### 1.1 场与常数

**`[T]`** `\Phi_a^{\rm ren}(f)=Z_a^{-1}[\sum_P f(x_P)((1-q_P)-\rho_a)-q_a\sum_P a^4f(x_P)^2]`，`f\in C_c^\infty(\mathbb R^4;\mathbb R)`、`\int f=0`。`\rho_a,q_a,Z_a` 只依赖 `(a,\beta(a))`，**规范不变**（§4）。

### 1.2 三项的职责（线性 `c_a` 冗余，二次 `q_a` 必需）

**`[T]` (i) `\rho_a\sum f`**：真空能减除（线性）。`\int f=0` 时 `\sum_Pf(x_P)\approx a^{-4}\int f=0` ⇒ **自动消失**。**它不改变方差**（常数平移）。
**`[T]` (ii) 线性 `c_a\sum f`（brief 的写法）**：与 (i) 同类，**冗余**；在 `\int f=0` 下恒为零。**删去。**
**`[U]` (iii) `q_a\sum a^4f^2`**：**二次接触项**。裸场方差 `\int\int f(x)f(y)\,K(x-y)` 在 `x\to y` 处 `K\sim|x-y|^{-8}` 不可积；`q_a` 按 OPE 的 `\delta(x-y)` 型接触项选取（`q_a\sim a^{-4}` 量级）以抵消短距发散。**这是方差界的关键，`[U]`。**

### 1.3 与 r8 的衔接

**`[T]`** r8 的 `\Phi_a(f)=\sum f((1-q)-\rho_a)` 是**裸**场；本文件给它乘 `Z_a^{-1}` 并减接触项——**r8 的结论（裸场方差发散、`(GD)` 只对重整化场说）不变**，本文件只是把"重整化场"写成闭式。

---

## §2 `Z_a` 的渐近与指数归属

### 2.1 反常维与 `Z_a`

**`[C]`** 纯 YM 中 `F^2` 的反常维由 `\beta` 函数给出（约定相关）：`\gamma_{F^2}(g)=\gamma_1g^2+O(g^4)`，`\gamma_1\propto b_0`。由 `\gamma=\beta\,d\ln Z/dg`、`\beta=-b_0g^3+\cdots`：
$$\ln Z_a=\int^{g(a)}\frac{\gamma(g')}{\beta(g')}\,dg'=-\frac{\gamma_1}{b_0}\ln g(a)+O(g^2)\quad\Longrightarrow\quad Z_a\propto g(a)^{-\gamma_1/b_0}=\Big(\frac{\beta(a)}{4}\Big)^{\gamma_1/(2b_0)} .$$
**首项 + 一阶修正**：`Z_a=(\beta(a)/4)^{\gamma_1/(2b_0)}(1+O(1/\beta(a)))`。**约定**：`\gamma_{F^2}=-\beta/g` 给 `\gamma_1=b_0` ⇒ 指数 `1/2`；`\gamma_{F^2}=-2\beta/g`（trace-anomaly 归一）给 `\gamma_1=2b_0` ⇒ 指数 `1`。**两种约定下 `Z_a` 都是 `\beta` 的幂**，差别只在常数指数（`1/2` vs `1`）。

### 2.2 用 `a(\beta)` 表示

**`[T]`** `\beta(a)=\frac{L}{\gamma_*}+\frac{q}{\gamma_*}\ln L-\frac{q}{\gamma_*}\ln\gamma_*+O(\ln L/L)`，`L=\ln(1/(a\Lambda))` ⇒
$$Z_a\asymp\big(\ln(1/a)\big)^{\gamma_1/(2b_0)}\big(1+O(\ln\ln(1/a)/\ln(1/a))\big).$$
**这是 `\ln(1/a)` 的幂（对数幂），不是 `e^{-c\beta}` 或 `a^{\gamma}` 的幂。**

### 2.3 与 `\gamma_*`、`q` 的一致性（`[T]`，关键判定）

**`[T]`** `a(\beta)` 由 U1 的**两圈流**定义，`\gamma_*、q` 只由 `b_0,b_1` 决定；`Z_a` 是**场**的乘性常数，**不出现在 `a(\beta)` 的方程里**。`m_L`（质量）是转移矩阵谱量，与场的归一化无关。**⇒ `Z_a` 的对数幂不改 `\gamma_*`、不改 `q`、不改 `m_L` 的指数**；它只进 `(GD)` 的常数 `C` 与场的相对归一化（`C` 仍与 `a` 无关，因为 `Z_a` 已按定义把对数因子吸收）。**⇒ 与 `\gamma_*`、`q` 无冲突。**
**`[T]` 若误把 `Z` 吸进 `a(\beta)`**：会得到 `a^{\rm eff}=Z a`，其对数幂在反解中只改 `O(\ln\ln L)` 项，仍不改 `\gamma_*、q`——但这是**错的记账**（`a` 是格距、不是场归一化），不要这么做。

### 2.4 替代：RG 不变的 trace-anomaly 算子（`[C]`）

**`[C]`** 若改用 `\mathcal O=(\beta(g)/g)F^2`（trace anomaly 密度，`\gamma_{\mathcal O}=0`），则 `Z\equiv1`，只需真空能/接触项；代价是 `\beta(g)/g` 的 `\beta`-依赖要显式乘进格点算子（仍是规范不变的常数因子）。**这是去掉 `Z` 的干净替代，装配时可二选一。**

---

## §3 方差界与接触项（`[U]`）

**`[T]` 裸场发散**：`\mathbb E|\Phi_a(f)|^2=\int\int f(x)f(y)K_a(x-y)`，`K_a` 在 `|x-y|\lesssim a` 处 `\sim|x-y|^{-8}`（`\mathrm{tr}F^2` 的 `\Delta=4`）⇒ `\int_{|z|<a}|z|^{-8}d^4z=\infty`（对数之外还有 `a^{-4}` 型）。**⇒ 裸场不满足 `E|\Phi|^2\le C`（`a`-一致）。**

**`[U]` 重整化后方差界**：
$$\mathbb E\big|\Phi_a^{\rm ren}(f)\big|^2\ \le\ C\,\|f\|^2_{H^{-4-\epsilon}}\qquad\forall a\le a_0,\ L\ge L(a),\ \int f=0 .$$
**缺的步**：`q_a` 的显式（OPE 接触项，`q_a\sim a^{-4}` 量级）使上式成立。**`Z_a` 只消对数、不消 `a` 的幂次**——`Z_a\asymp(\ln(1/a))^{\gamma_1/(2b_0)}` 是慢变，抵不过 `a^{-4}`；**⇒ 接触项是必需的，不能只靠 `Z`。**

---

## §4 规范不变性与构造 (B)  membership（`[T]`）

**`[T]`** `\rho_a,q_a,Z_a` 只依赖 `(a,\beta(a))`，是**规范不变的数** ⇒ `\Phi_a^{\rm ren}(f)` 仍是 plaquette 的规范不变局部函数（乘常数、减常数）⇒ 仍属构造 (B)、仍满足 RP 的 `\mathrm{supp}f` 条件（`C3B-RP-OS-ALGEBRA.md` §2–§4 原样适用）。**⇒ `(UM-i-c)` 的 `[T]` 不被 `Z,q_a` 破坏。**

---

## §5 对 `(GD)` 的后果（`[T]`，条件于 §3）

**`[T]`** 若 §3 的方差界成立，则 `(GD)` 可对 `\Phi_a^{\rm ren}` 陈述，常数 `C` 与 `a,\beta,L` 无关（`Z_a` 的对数幂已被定义吸收，`q_a` 的 `a`-幂次被接触项抵消）。**`(GD)` 的传递（r8 §2）对 `p_n=4+\epsilon` 原样成立。** **⇒ `Z` 不改变 C-3b 的指数靶，也不改变 `(GD)` 的形状。**

---

## §6 缺口 (3)：Wilson 圈族的剩余内容（`[U]`）

**`[T]`** 圈有界（`|W(C)|\le1`）⇒ 圈的**矩界**平凡；但 OS 重构需要：(a) 圈族在 `S'` 上的**分离性**（足够多的圈分离 gauge-invariant 可观测量）；(b) 圈的**紧性/连续性**（沿 `a_k\to0` 的极限存在）；(c) 圈与场强族的**相容**（同一 OS 代数）。
**`[U]`** (a)–(c) 未做；**圈是否需要重整化**（周长/面积律的减除）另需一张表。**⇒ `Z,q_a` 机制不自动给缺口 (3)。**

---

## §7 状态表

| 件 | 判 | 位置 |
|---|---|---|
| 闭式构造 `\Phi_a^{\rm ren}` | **`[T]`**（代数结构） | §1.1 |
| 线性 `c_a` 冗余、二次 `q_a` 必需 | **`[T]`** / **`[U]`**（`q_a` 显式） | §1.2 |
| `Z_a` 渐近（`\beta` 的幂，对数幂） | **`[C]`**（标准 RG，方案依赖） | §2.1–§2.2 |
| `Z` 不改 `\gamma_*、q`、不改 `m_L` 指数 | **`[T]`** | §2.3 |
| trace-anomaly 替代（去掉 `Z`） | **`[C]`** | §2.4 |
| 重整化后方差界（`H^{-4-\epsilon}`） | **`[U]`** | §3 |
| 规范不变/构造 (B) 保持 | **`[T]`** | §4 |
| `(GD)` 对 `\Phi^{\rm ren}` 的形状 | **`[T]`**（条件于 §3） | §5 |
| Wilson 圈族（缺口 3） | **`[U]`** | §6 |
| **C-3b** | **`[U]`** | —— |

**`[T]` I2/I5 合规**：`Z_a,q_a,\rho_a` 只依赖 `(a,\beta(a))`，不引 `m_L,t_1,\lambda_*`（I2）；`\beta(a)` 用 U1 的两圈式、不含隙量（I3）；本文不用 `e^{24\beta}`、区域/单点 Poincaré、矩型/求和规则、FKG/Chebyshev（I5）；`q_a` 的接触项是 OPE 的**局域减除**，不是矩型/求和规则输入；`(GD)` 未被当作已证输入。

---

## §8 检索 / 工具记录（`AGENTS.md §1`）

| # | 工具 | 目标 / 检索式 | 状态 | 结果 |
|---|---|---|---|---|
| 1 | read | `docs/C3B-GD-EXPONENTIAL-MOMENT.md` | **OK** | 197 行全读（r8：Δ 规则、裸场发散、`H^{-4-\epsilon}`） |
| 2 | read | `docs/C3B-RP-OS-ALGEBRA.md` | **OK** | 151 行全读（构造 (B)、RP 定理） |
| 3 | read | `docs/C3B-UM-I-III-r2.md` | **OK** | 155 行全读（局部范数、识别项） |
| 4 | read | `docs/C3B-U1-U2-BETA-AND-UM.md` | **OK** | 158 行全读（`\beta(a)` 反解） |
| 5 | read | `docs/INDEX-CANONICAL.md` | **OK** | §1–§13（截 830 行）；§8.2 R11 |
| 6 | glob | `docs/C3B-*.md` | **OK** | 命中 **12**（含本文件；另有 `C3B-NT-TRIVIALITY-UPPER.md`、`C3B-M3-UP-STRONG-COUPLING-ANCHOR.md`） |
| 7 | 撤回台账 | `INDEX-CANONICAL.md` §3（#9/#13/#26/#27）、§8.2（R11）、§13（#1）逐条 | **OK** | **0** 条与本文件的 `Z`/接触项/指数归属冲突 |

**`TOOL-FAIL`：0。** 本文件**无数值作业**（纯解析；未调用 辅助证明bot1）。**未改他人文件。**

---

## §9 一句话

**`[T]`**：闭式构造（线性 `c_a` 冗余、二次 `q_a` 必需）；`Z_a\asymp(\ln(1/a))^{\gamma_1/(2b_0)}` 是**对数幂**，只进场归一化、**不改 `\gamma_*、q`、不改 `m_L` 指数**；规范不变性保持。**`[C]`**：`Z` 的 RG 渐近（约定相关）；trace-anomaly 替代。**`[U]`**：接触项 `q_a` 的显式、重整化后方差界、Wilson 圈族。**C-3b 仍 `[U]`。**
