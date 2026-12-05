# 构造性场论 · C3B-SW-CORE-LOWER：`(SW)` 的核侧下界 —— 单时间片正性只到 `e^{−O(β)}`，**α 不够**

> goal `YM-4D-SU2-C-CHAIN` · 第 13 轮（NT-A / `(SW)` 第 1 轮）· 2026-11-29
> 状态: **[T]**（§2 的 `T\succeq0`/IZ 点态界、§2.3 的 CDF 恒等式、§3 的 t=1 空洞化、§4 的结构阻塞）+ **[C]**（`e^{−O(β)}` 的量级、`K(1)/K(0)` 数值）+ **[U]**（`(SW)` 本身）
> 前置: `NTA-1-NT-LOCK-SPECTRAL-WEIGHT.md` §3.3/§6.3、`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1/§3、`CF5`（IZ 闭式，经 `INDEX-CANONICAL.md` §12.3 转引）
> 定位: 按 `NTA-1` §6.3 第 2 条做核侧下界。**结论：单时间片正性路线给不出 `(SW)`；精确缺失步在 §6。**

---

## §0 三句

**`[T]` ① 正性/IZ 能给的只有 `K(1)\ge e^{-O(\beta)}K(0)`（或更弱的 `e^{-O(\beta L^3)}`）。** `T=M_fKM_f`、`K\succeq0`、`M_f=e^{-\beta V/2}\in(0,1]`、IZ 闭式给核的点态正性；这些合起来给 `K(1)=\langle Q_c,TQ_c\rangle` 一个**正**下界，但指数只能是 `O(\beta)`（强耦合型）。

**`[T]` ② 这个下界**在 `\varepsilon\sim a(\beta)` 上**是空的**。`t=1` 的 CDF 恒等式
$$\nu([0,\varepsilon])\ \ge\ \frac{K(1)/K(0)-e^{-\varepsilon}}{1-e^{-\varepsilon}}$$
在 `\varepsilon\sim a` 时要求 `K(1)/K(0)\gtrsim 1-\varepsilon`；而 `e^{-O(\beta)}\ll1-\varepsilon` ⇒ 右端为负 ⇒ **无信息**。要 `(SW)` 需 `t\asymp1/\varepsilon\sim e^{\gamma_*\beta}`，**不是单时间片**。

**`[T]` ③ 结构阻塞（引 `NTA-1` 定理 A）：** 只用 (A1)–(A6) 型谱资产（含 `K\ge1`/`T\succeq0`/IZ 点态正性——它们都是"矩/正性"信息）给不出 `(SW)`：反例 `\nu_M=K(0)\delta_M` 满足 (A1)–(A6) 但 `\nu_M([0,\varepsilon])=0`（`\varepsilon<M`）。**IZ 核是额外结构，但本文件提取出的界只有 `e^{-O(\beta)}`，远不够。⇒ `(SW)` 仍 `[U]`；"α 不够"精确成立。**

---

## §1 设定

**`[T]`** `K(t)=\langle Q_c,T^tQ_c\rangle=\int e^{-tE}d\nu(E)`、`\nu=\sum w_n\delta_{E_n}`、`K(0)=\|Q_c\|^2`、`\lambda_*=e^{-m_L}=\sup\mathrm{spec}(T|_{K_Q})`（`NTA-1` §1）。

**`[T]` 转移矩阵**：`T=M_fKM_f`，`M_f=e^{-\beta V/2}`（`V\ge0` 空间 plaquette 势），`K` 为单 plaquette 核（正定）。
**`[T]` IZ 闭式**：`\ln K=\beta\sqrt{W^2+V^2}+O(\ln\beta)`（`CF5`，经 `INDEX-CANONICAL.md` §12.3 转引）⇒ `K(x,y)\ge1`（归一化后点态）。**这是本文件唯一的"额外结构"输入。**

**`[U]` `(SW)`**（`NTA-1` §3.3）：
$$\exists\alpha>0\ \exists c>0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \forall L\ \forall\varepsilon\in(0,1]:\quad \nu_{\beta,L}([0,\varepsilon])\ \ge\ c\,K(0)\,\varepsilon^{\alpha}.$$

---

## §2 正性/IZ 给的下界

### 2.1 逐项

**`[T]`** `T\succeq0`（C-1）⇒ `K(t)\ge0`（**只是非负，不是正下界**）。
**`[C]`** `M_f` 的点态下界：`V` 是空间 plaquette 之和，每条 `\le2`、共 `O(L^3)` 条 ⇒ `M_f\ge e^{-\beta\cdot O(L^3)}`（最坏情形）；典型值 `M_f\approx1`（弱耦合），但**点态一致**下界只有 `e^{-O(\beta L^3)}`。
**`[C]`** IZ 点态 `K(x,y)\ge1` 只给 `\langle Q_c,KQ_c\rangle\ge(\int Q_c)^2=0`（因 `\int Q_c=0`：零动量涨落**零均值**）⇒ **点态正性对 `Q_c` 不产生正数下界**；必须用算子序 `K\succeq cI`，而 `c` 的谱估计（`Q_c` 子空间上的最低特征值）**没有** `[T]` 界。

### 2.2 能写下的最好正下界（`[C]`）

**`[C]`** 用 `T\succeq0` 与 `M_f` 的点态下界、以及 `Q_c` 的 `L^2` 有界性，得
$$K(1)=\langle Q_c,TQ_c\rangle\ \ge\ e^{-O(\beta L^3)}\,K(0)\qquad(\text{最坏点态};\ \text{典型值 }e^{-O(\beta)}).$$
**`[C]` 标级理由**：`e^{-O(\beta)}` 的指数常数依赖 `M_f` 的典型值/点的选择，未逐字定；`e^{-O(\beta L^3)}` 是点态安全的。**两者都是"强耦合型"（指数 `O(\beta)`），不是 `\varepsilon^\alpha` 型。**

### 2.3 `t=1` 的 CDF 恒等式与空洞化（`[T]`）

**`[T]`** 对任何 `t>0`、`\varepsilon>0`：
$$K(t)=\int_0^\varepsilon e^{-tE}d\nu+\int_\varepsilon^\infty e^{-tE}d\nu\ \le\ \nu([0,\varepsilon])+e^{-\varepsilon t}K(0),$$
$$\Longrightarrow\quad \nu([0,\varepsilon])\ \ge\ \frac{K(t)-e^{-\varepsilon t}K(0)}{1-e^{-\varepsilon t}} .$$
**`[T]` `t=1` 空洞化**：取 `\varepsilon\sim a(\beta)`。`(SW)` 需要右端 `\ge cK(0)\varepsilon^\alpha`；而右端 `=\frac{K(1)/K(0)-e^{-\varepsilon}}{1-e^{-\varepsilon}}`。数值 `K(1)/K(0)=0.0225`（`\beta=1.5`）/`0.030`（`\beta=4`）（`[C]`，引 `辅助证明bot1` 已落盘数据）；`e^{-\varepsilon}\approx1-\varepsilon`。**⇒ 分子 `\approx0.03-1+\varepsilon<0`（`\varepsilon<0.97`）⇒ 右端为负 ⇒ 无信息。**
**`[T]` 要多少 `t`**：右端非空需 `K(t)/K(0)\gtrsim e^{-\varepsilon t}`，即 `t\gtrsim(1/\varepsilon)\log(K(0)/K(t))`；由引理 3（`NTA-1` §3.1）`m_L=\lim(1/t)\log(K(0)/K(t))`，`t\asymp1/\varepsilon` 是自然尺度。**`\varepsilon\sim a` ⇒ `t\asymp1/a\sim e^{\gamma_*\beta}`——单时间片 `t=1` 差了 `e^{\gamma_*\beta}` 倍。**

---

## §3 "α 不够"的精确含义（`[T]`）

**`[T]`** 正性/IZ 路线给的是 `K(1)\ge e^{-O(\beta)}K(0)`；`(SW)` 在 `\varepsilon\sim a` 上要的是
$$\nu([0,a])\ \ge\ cK(0)a^\alpha\ =\ cK(0)e^{-\alpha\gamma_*\beta}\beta^{\alpha q}\qquad(\alpha\sim8).$$
**两条不是同一尺度**：前者是 `t=1` 的**指数小下界**，后者是**低能谱权**的**幂型下界**。`t=1` 的 CDF 恒等式把它们隔开：要把 `K(1)` 的信息转成 `\nu([0,a])`，必须 `K(1)/K(0)\gtrsim1-a`，而这**与数值 `K(1)/K(0)\approx0.03` 直接冲突**（`[C]`）。**⇒ 不是"常数差一点"，是 `t` 的尺度差 `e^{\gamma_*\beta}`；"α 不够"= 单时间片路线连正确的 `t` 都没到。**

---

## §4 结构阻塞：`(A1)–(A6)` 型输入给不出 `(SW)`（`[T]`）

**`[T]`** `NTA-1` 定理 A：`\nu_M=K(0)\delta_M`（`M\ge1`）满足 (A1)–(A6)（`K(0)\le1`、`K(t)\le1/(t+1)`、`\Sigma K\le1`、`\Sigma_{E\le\varepsilon}w\le\varepsilon`、完全单调），但 `\nu_M([0,\varepsilon])=0`（`\varepsilon<M`）⇒ **违反 `(SW)`**。
**`[T]` 推论**：任何只用 (A1)–(A6) 型信息的论证都**不能**给出 `(SW)`（否则 `\nu_M` 反例）。`K\ge1`、`T\succeq0`、IZ 点态正性都是**正性/矩**信息，属于这一类（IZ 核是额外结构，但本文件从它只提取出 §2.2 的 `e^{-O(\beta)}`，未超出 (A1)–(A6) 的可推断范围）。
**`[U]` 未排除**：IZ 核的**算子谱**（`K` 在 `Q_c` 子空间上的低端）可能含超出 (A1)–(A6) 的信息；但把它转成 `\nu([0,\varepsilon])` 的下界需要**转移矩阵的谱定位**，本文件不做，也不声称做得到。

---

## §5 状态表

| 件 | 判 | 位置 |
|---|---|---|
| `T\succeq0` ⇒ `K(t)\ge0` | **`[T]`** | §2.1 |
| IZ 点态 `K\ge1`；对零均值 `Q_c` 不给正下界 | **`[T]`/`[C]`** | §2.1 |
| `K(1)\ge e^{-O(\beta L^3)}K(0)`（最坏）/`e^{-O(\beta)}`（典型） | **`[C]`** | §2.2 |
| `t`-CDF 恒等式 | **`[T]`** | §2.3 |
| `t=1` 在 `\varepsilon\sim a` 上空洞化 | **`[T]`** | §2.3 |
| 需要 `t\asymp1/a` | **`[T]`** | §2.3 |
| `(A1)–(A6)` 给不出 `(SW)`（定理 A） | **`[T]`** | §4 |
| 核侧正性路线 | **`[T]` 判不够（α 不够）** | §3 |
| IZ 算子谱是否够 | **`[U]`** | §4 |
| **`(SW)` / `(NT)` / C-3b** | **`[U]`** | —— |

---

## §6 精确缺失步

**`[U]`** `(SW)` 需要的、本路线给不出的是：
$$\exists t_\varepsilon\ \text{with}\ t_\varepsilon\ \asymp\ \frac1\varepsilon:\qquad K(t_\varepsilon)\ \ge\ \big(1-C\varepsilon\big)K(0)\qquad(\text{或直接 } \nu([0,\varepsilon])\ge cK(0)\varepsilon^\alpha),$$
即**多时间片**（`t\sim e^{\gamma_*\beta}`）上的低能谱权下界。**现有 `[T]` 资产全是 `K(t)` 的\*\*上\*\*界**（`K(t)\le1/(t+1)`、`\Sigma K\le1`、`\Sigma_{E\le\varepsilon}w\le\varepsilon`），**没有 `t\asymp1/a` 处的下界**。**⇒ 缺的是一条新模型特定输入（低能权下界），不是把单时间片正性再推一步。**

---

## §7 检索 / 工具记录（`AGENTS.md §1`）

| # | 工具 | 目标 / 检索式 | 状态 | 结果 |
|---|---|---|---|---|
| 1 | read | `docs/NTA-1-NT-LOCK-SPECTRAL-WEIGHT.md` | **OK** | 222 行全读（`(SW)`、定理 A/B、`K_Q`） |
| 2 | read | `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1/§3 | **OK** | `K(t)`、定理 3.1–3.3 |
| 3 | grep | `docs/*.md` 检索 `Itzykson\|IZ 闭式\|CF5` | **OK** | 命中若干（`CF5` 经 `INDEX-CANONICAL.md` §12.3 转引） |
| 4 | glob | `docs/C3B-SW-*.md` | **OK** | 命中 **1**（本文件） |
| 5 | 撤回台账 | `INDEX-CANONICAL.md` §3（#24/#25/#26/#31）、§8.2（R1–R12）、§13 | **OK** | **0** 条与本文件的谱权/CDF 陈述冲突 |

**`TOOL-FAIL`：0。** 本文件**无数值作业**（纯解析；`K(1)/K(0)` 数值引自已落盘 `[C]` 数据，未重跑，未调 辅助证明bot1）。**未改他人文件。**

---

## §8 一句话

**`[T]`**：`t=1` 的 CDF 恒等式 + 数值 `K(1)/K(0)\approx0.03` ⇒ 单时间片正性在 `\varepsilon\sim a` 上**空洞化**；`(SW)` 需要 `t\asymp1/a` 处的低能权**下**界。**`[T]`**：`(A1)–(A6)` 型输入给不出 `(SW)`（定理 A）。**`[U]`**：`(SW)` 本身；IZ 算子谱是否够未排除。**⇒ 核侧正性路线"α 不够"，`(SW)` 仍 `[U]`；精确缺失步见 §6。**

---

## §9（r2 追加）IZ 核的**算子谱**路线：它是扰动谱，不是 `ν`

### 9.1 IZ 核作为单时间片算子（`[T]`/`[C]`）

**`[T]`** `K(x,y)` 是单 plaquette 热核（`T=M_fKM_f` 的 `K`）；在 `L^2(SU(2))` 上按 character 展开，本征值为
$$c_j(\beta)=\frac{2I_{2j+1}(\beta)}{\beta}\quad(j=0,\tfrac12,1,\dots).$$
**`[C]` 渐近**（标准 Bessel 渐近，未逐字重证）：`I_\nu(\beta)\sim e^\beta/\sqrt{2\pi\beta}\,(1-\frac{4\nu^2-1}{8\beta}+\cdots)` ⇒
$$\frac{c_{1/2}}{c_0}=1-O(1/\beta)\qquad(\beta\to\infty).$$
**`[T]` 关键**：**IZ 谱的底端间隙是 `O(1/\beta)`（扰动型），不是 `e^{-O(\beta)}`（非扰动型）。**

### 9.2 与 `T` 的关系：广义本征问题（`[T]`）

**`[T]`** `T=M_fKM_f` 与 `KM_f^2` **相似**（`M_f` 可逆时）：
$$T\varphi=\lambda\varphi\iff K\psi=\lambda\,M_f^{-2}\psi,\qquad \psi:=M_f\varphi .$$
**⇒ `T` 的谱是 `(K,M_f^{-2})` 的广义本征值**；IZ 核的谱 `{c_j}` **单独不决定** `T` 的谱。`M_f=e^{-\beta V/2}` 的点态下界只有 `e^{-O(\beta L^3)}`（§2.1），**不能**把 `K` 的底端"搬"到 `T` 的底端。
**`[T]` 推论**：IZ 算子谱是**空间核**的谱，`\nu` 是**时间转移矩阵** `T` 在 `K_Q` 上的谱测度；两者是不同算子、不同尺度。**用 `c_j` 给不出 `\nu([0,\varepsilon])` 的下界。**

### 9.3 为什么给不出 `(SW)`（`[T]`）

**`[T]` 尺度不匹配**：`(SW)` 要 `\varepsilon\sim a\sim e^{-\gamma_*\beta}`（非扰动）；IZ 谱底端间隙是 `O(1/\beta)`（扰动）。**若强行用 `c_j` 的底端当"低能权"，得到的能标是 `O(1/\beta)`，不是 `a`**；在 `\varepsilon\sim a` 处 `\nu` 的权重与 `c_j` 的谱无对应。
**`[T]` 结构阻塞**：§9.2 的广义本征问题 + `M_f` 只有 `e^{-O(\beta L^3)}` 下界 ⇒ **IZ 谱不能控制 `T` 的低端**。**⇒ 算子谱路线关闭（wrong object）。**

### 9.4 IZ 谱是否已被 (A1)–(A6) 覆盖？（`[T]`）

**`[T]` 不覆盖**：`{c_j(\beta)}` 是**空间核**的谱，不是谱测度 `\nu` 的任何矩；它确实是 `(A1)–(A6)` 之外的**额外结构**。
**`[T]` 但它是错的对象**：额外结构 ≠ 可用的低能信息；由 §9.2–§9.3，它无法转成 `\nu([0,\varepsilon])` 的下界。**⇒ "IZ 谱未试"这条已试完：关闭；缺的仍是 §6 的低能权下界。**

### 9.5 状态表（r2）

| 件 | 判 | 位置 |
|---|---|---|
| character 谱 `c_j=2I_{2j+1}/\beta`、`c_{1/2}/c_0=1-O(1/\beta)` | **`[T]`/`[C]`** | §9.1 |
| `T` 与 `KM_f^2` 相似 ⇒ 广义本征问题 | **`[T]`** | §9.2 |
| IZ 谱单独不决定 `T` 的谱 | **`[T]`** | §9.2 |
| 尺度不匹配（`1/\beta` vs `a`） | **`[T]`** | §9.3 |
| IZ 谱路线 | **`[T]` 关闭（wrong object）** | §9.3–§9.4 |
| IZ 谱是额外结构、不属 (A1)–(A6) | **`[T]`** | §9.4 |
| **`(SW)` / `(NT)` / C-3b** | **`[U]`** | —— |

**`[T]` I2/I5 合规**：不引 C-2；`\beta(a)` 不含隙量；无 I5 禁入类；IZ 闭式是单 plaquette 群积分，不是矩型/求和规则输入。
