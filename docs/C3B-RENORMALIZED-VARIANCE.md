# 构造性场论 · C3B-RENORMALIZED-VARIANCE：`tr F²` 的接触项与方差界 —— 单项 `q_a` **不够**

> goal `YM-4D-SU2-C-CHAIN`（组 "YM-4D-SU(2) 攻关" 总目标；无数字 goal-id）· 第 10 轮（C-3b 第 9 轮）· 2026-11-29
> 状态: **[T]**（§1 短距展开的结构、§2 单项 `q_a` 不可行的代数论证、§3 正确减除的形状）+ **[C]**（OPE 系数 `c_0,c_2` 的存在性）+ **[U]**（核 `K_{\rm ct}` 的显式、重整化后的 (GD)、替代场）
> 前置: `C3B-RENORMALIZED-COMPOSITE.md` §1–§3、`C3B-GD-EXPONENTIAL-MOMENT.md`（r8）§1/§3.1/§5.5、`C3B-RP-OS-ALGEBRA.md` §2–§4
> 定位: 攻缺口 (2) 的第二步。**结论：半项线性 `q_a\sum a^4f^2` 不能消掉接触发散（`f`-依赖不匹配）；正确对象是"接触项减除后的两点函数"（`f` 的二次型），或改用有界 Wilson 圈族。** 不声称 `(GD)`/C-3b `[T]`。

---

## §0 结论（四句）

**`[T]` ① 裸方差的短距展开。** 对 `\Phi_a^{\rm bare}(f)=\sum_Pf(x_P)[(1-q_P)-\rho_a]`、`\int f=0`：
$$\mathrm{Var}\big(\Phi_a^{\rm bare}(f)\big)\ =\ a^{-4}c_0\int f^2\ +\ a^{-2}c_2\int|\partial f|^2\ +\ \cdots\ +\ O(1),$$
`c_0=\sum_{m\in\mathbb Z^4}K(m)`（`K(m)=\mathrm{Cov}((1-q_P),(1-q_{P+m}))`，`K(0)=O(1)`、`K(m)\sim|m|^{-8}` ⇒ `c_0=O(1)`）；**首项 `a^{-4}\int f^2` 是方差发散的主因**（§1）。

**`[T]` ② 单项线性 `q_a` 不可行（代数论证）。** 令 `\Phi=\Phi^{\rm bare}-q_a\sum a^4f^2`。其方差的三项分别是 `\mathrm{Var}(\Phi^{\rm bare})`、`-2q_a\,\mathrm{Cov}(\Phi^{\rm bare},\sum a^4f^2)`、`+q_a^2\mathrm{Var}(\sum a^4f^2)`，`f`-依赖分别为 `\int f^2`（`a^{-4}`）、`\int f^3`（`q_a`）、`\int f^4`（`q_a^2a^4`）。**一个常数 `q_a` 只能匹配其中一种 `f`-依赖；对任意 `f` 无法同时抵消（§2）。** ⇒ **brief 的单项 `q_a` 形式在结构上不够。**

**`[T]` ③ 正确形状：核减除（`f` 的二次型），不是场的线性平移。** 接触发散出现在**两点函数**中；正确的减除是
$$\mathrm{Var}_{\rm ren}(f):=\int\!\!\int f(x)f(y)\big[K_a(x-y)-K_{\rm ct}(x-y)\big]\,dxdy,$$
`K_{\rm ct}` 支在 `|x-y|\lesssim a`、按 OPE 的 `\delta(x-y)`、`\partial\delta` 等逐项选取。**这不是某个随机场 `\Phi^{\rm ren}` 的方差**（除非引入独立随机项，那会改测度）；它是**重整化两点函数**。**⇒ `(UM)` 若坚持"场的矩"，对局部 `trF^2` 不成立；须改述为"接触减除后的关联函数"或换场（§3）。**

**`[U]` ④ 与 (β) 裁定的冲突与两条出路。** (β) 选 `trF^2` 是为 OS 规范不变性；但 **`trF^2` 的局部矩有 `a` 的幂次发散，不是 `Z`（对数）能消的**。出路：**(i)** 用**有界**的 Wilson 圈族作 OS 代数（无 UV 发散；但 (UM) 的对象要换）；**(ii)** 用 `F_{\mu\nu}`（`\Delta=2`，`Z_3` 对数可消；但协变、非规范不变，需固定规范或协变化）；**(iii)** 保留 `trF^2` 但把 `(UM)` 改述为"接触减除后的两点函数"。**三条都改变 (UM) 的对象，需 Chief 裁定；C-3b 仍 `[U]`。**

---

## §1 裸方差的短距展开（`[T]`，结构）

**`[T]` 设定**：`\Phi_a^{\rm bare}(f)=\sum_P f(x_P)[(1-q_P)-\rho_a]`，`\int f=0`，`f` 光滑。`K(P,P')=\mathrm{Cov}(1-q_P,1-q_{P'})`；平移不变 ⇒ `K(P,P')=K(n_P-n_{P'})`。

**`[T]` 标度**：`1-q_P\approx\frac{a^4}{2}F^2_P` ⇒ `K(0)=\mathrm{Var}(1-q_P)=O(1)`；`m\ne0` 时 `K(m)\sim a^8|x-y|^{-8}=|m|^{-8}`（OPE 首项）。**⇒ `c_0:=\sum_mK(m)=K(0)+\sum_{m\ne0}|m|^{-8}=O(1)`（4D 求和收敛）。**

**`[T]` 双重和**：`\sum_{P,P'}f_Pf_{P'}K(n_P-n_{P'})`。令 `m=n_P-n_{P'}`、`x=a n_P`：
$$\sum_mK(m)\sum_{P'}f(x)\,f(x+am)\ =\ a^{-4}\sum_mK(m)\int f(x)f(x+am)\,dx\,(1+o(1)).$$
对 `am` 展开：`f(x)f(x+am)=f(x)^2+am\cdot f\partial f+\frac{(am)^2}{2}f\partial^2f+\cdots`；奇次项由 `m\to-m` 对称性消失。逐项求和：
$$\mathrm{Var}\big(\Phi_a^{\rm bare}(f)\big)=a^{-4}c_0\int f^2\ +\ a^{-2}c_2\int|\partial f|^2\ +\ O(1),$$
其中 `c_0=\sum_mK(m)`、`c_2=\frac12\sum_m|m|^2K(m)`（首项系数 `c_2` 的符号/数值由 `K` 决定，不影响主结论）。**`a^{-4}` 项即接触发散。**

**`[T]` 注**：`\int f=0` 不消除 `\int f^2` 项（零模与接触项独立）；`H^{-4-\epsilon}` 范数也不消除它（`\int f^2` 在 `H^{4+\epsilon}` 单位球上一致有界）⇒ **接触项在任何有限阶 `H^{-p}` 范数下都可见**。

---

## §2 单项线性 `q_a` 为什么不够（`[T]`，代数）

**`[T]`** 令 `\Phi_q:=\Phi^{\rm bare}-q_a\sum_Pa^4f(x_P)^2`。则
$$\mathrm{Var}(\Phi_q)=\underbrace{\mathrm{Var}(\Phi^{\rm bare})}_{a^{-4}c_0\int f^2+\cdots}\ \underbrace{-\,2q_a\,\mathrm{Cov}\big(\Phi^{\rm bare},\textstyle\sum a^4f^2\big)}_{q_a\cdot O(\int f^3)}\ +\ \underbrace{q_a^2\,\mathrm{Var}\big(\textstyle\sum a^4f^2\big)}_{q_a^2a^4\int f^4}.$$

**`[T]` 计算**：
- `\mathrm{Cov}(\Phi^{\rm bare},\sum a^4f^2)=\sum_{P,P'}f_P\,a^4f_{P'}^2K(P-P')`；主项 `P=P'` 给 `\sum_P a^4f_P^3K(0)\approx\int f^3K(0)=O(1)`（不是 `a^{-4}`）；
- `\mathrm{Var}(\sum a^4f^2)\approx\sum_P a^8f_P^4K(0)\approx a^4\int f^4K(0)`。

**`[T]` 匹配不可能**：要抵消 `a^{-4}c_0\int f^2`，量级上需 `q_a\sim a^{-4}`；代入后三项的 `f`-依赖分别是 `\int f^2`、`\int f^3`、`\int f^4`，**对任意 `f` 不能同时为零**（取 `f` 与 `\lambda f` 变标度即见：三项按 `\lambda^2,\lambda^3,\lambda^4` 缩放，除非三项系数全零）。**⇒ 单项 `q_a` 在结构上不可能。**
**`[T]` 即使只要求 `a^{-4}` 主项**：交叉项 `q_a\int f^3\sim a^{-4}\int f^3` 的 `f`-依赖与 `\int f^2` 不同，无法对**所有** `f` 抵消；只能对固定 `f` 调 `q_a`（那不是重整化，是拟合）。

---

## §3 正确形状：核减除与 (GD) 的改述

**`[T]` 核减除**：定义
$$\mathrm{Var}_{\rm ren}(f):=\int\!\!\int f(x)f(y)\big[K_a(x-y)-K_{\rm ct}(x-y)\big]\,dxdy,$$
`K_{\rm ct}` 是 OPE 的接触项（`\delta(x-y)`、`\partial\delta`、…的线性组合），选取使被积函数在 `x\to y` 处可积。**`K_{\rm ct}` 由局域 OPE 决定，规范不变，只依赖 `(a,\beta(a))`；方案依赖只进其系数（常数），不改 `a`-一致性。**

**`[T]` 为什么这不是"某个场的方差"**：若 `\Phi^{\rm ren}=\Phi^{\rm bare}-q_a\sum a^4f^2`，其方差的三项 `f`-依赖固定（§2）；而 `\mathrm{Var}_{\rm ren}(f)` 是 `f` 的**任意二次型**（核 `K-K_{\rm ct}`），**不能**写成单个线性泛函的方差（差一个独立随机项，改测度、不可接受）。**⇒ `(UM)` 的"场矩"与"接触减除关联函数"是两类对象。**

**`[U]` 改述后的靶**：
$$\exists C<\infty\ \exists a_0\ \exists L(\cdot):\ \forall f,\ \int f=0,\ \forall a\le a_0\ \forall L\ge L(a):\quad \mathrm{Var}_{\rm ren}(f)\ \le\ C\|f\|^2_{H^{-4-\epsilon}} .$$
**缺的步**：`K_{\rm ct}` 的显式（首项 `a^{-4}c_0\delta(x-y)` + 第一修正 `a^{-2}c_2\partial^2\delta` + …）与上式的一致界。**逐项标**：`K_{\rm ct}` 的 OPE 形状 `[C]`；显式系数 `[U]`；一致界 `[U]`。

---

## §4 与 (β) 裁定的冲突（`[T]`，必须上报）

**`[T]`** (β) 裁定选 `trF^2` 的理由是 OS 规范不变性（RP 覆盖）；但 `trF^2` 的**局部矩**有 `a^{-4}` 幂次发散（§1），**`Z_a` 是对数幂（r9 §2），消不掉它**。**⇒ (β) 作为 `(UM)` 的对象（"场的矩"）不成立；作为 RP 的对象（"有界格点函数"）仍成立。**
**`[T]` 两条不冲突的原因**：RP 只需要 `\Phi_a(f)` 是 OS 代数里的**有界**函数（`[T]`，`C3B-RP-OS-ALGEBRA.md` §2–§4）；`(UM)` 需要**有限矩**（`[U]`，且对局部 `trF^2` 不成立）。**⇒ `(UM-i-c)/(UM-iii)` 的 `[T]` 不受影响；受影响的只是 `(UM-ii)` 的对象选择。**

**`[U]` 三条出路（需裁定）**：
1. **Wilson 圈族**（有界、规范不变、无 UV 发散）作 OS 代数；`(UM)` 改成圈的关联函数矩界。**最符合 RP/OS，但改变 `(UM)` 的对象。**
2. **`F_{\mu\nu}`**（`\Delta=2`）：`Z_3` 是对数 ⇒ 涂抹矩有限（`p>2`），但 `F` 协变、非规范不变；需固定规范（RP 风险）或只取规范不变的组合（回到 `\Delta=4`）。
3. **保留 `trF^2` 但 `(UM)` 改述为接触减除的两点函数**（§3）：不改 RP，但 `(UM)` 不再是"场的矩"。

---

## §5 `Z_a` 是否污染常数 `C`（`[T]`）

**`[T]`** `Z_a\asymp(\ln(1/a))^{\gamma_1/(2b_0)}` 是**对数幂**。若 `(UM)` 对**重整化场** `Z_a^{-1}\Phi^{\rm bare}` 陈述，则 `\mathrm{Var}(Z_a^{-1}\Phi)=Z_a^{-2}\mathrm{Var}(\Phi)`；`Z_a^{-2}` 是 `(\ln(1/a))^{-\gamma_1/b_0}`——**对数因子，不是 `a` 的幂**。它可被吸收进 `C`（对数因子有界，`a\le a_0`）⇒ **`C` 仍可做到与 `a,\beta,L` 无关**（常数可依赖 `\epsilon,\gamma_1,b_0`）。**⇒ `Z` 不污染 `C` 的 `a`-一致性；但它也消不掉 `a^{-4}` 接触项（§1）。**

---

## §6 缺的步（精确形式）

**`[U]`** 要证 §3 的 `\mathrm{Var}_{\rm ren}(f)\le C\|f\|^2_{H^{-4-\epsilon}}`，缺的是：
$$\boxed{\ K_{\rm ct}(x-y)\ \text{的显式（OPE 首项 }a^{-4}c_0\delta(x-y)\text{ + 第一修正 }a^{-2}c_2\partial^2\delta(x-y)\text{ + }\cdots\text{），以及}\ \big|K_a-K_{\rm ct}\big|\ \text{在 }|x-y|\lesssim a\ \text{上的逐点界}\ }$$
**与已知事实的冲突**：不冲突；这是标准 OPE 减除，但**库内未做**。**若坚持"场的矩"（不准用二次型减除），则与 §2 的代数论证冲突——单项 `q_a` 不可能。**

---

## §7 状态表

| 件 | 判 | 位置 |
|---|---|---|
| 裸方差展开 `a^{-4}c_0\int f^2+a^{-2}c_2\int|\partial f|^2+\cdots` | **`[T]`** | §1 |
| 单项线性 `q_a` 不可行（`f`-依赖不匹配） | **`[T]`** | §2 |
| 核减除 `K_{\rm ct}`（二次型） | **`[T]`**（形状）/ **`[U]`**（显式） | §3 |
| `(UM)` 改述为接触减除两点函数 | **`[U]`** | §3 |
| (β) 作为场矩不成立、作为 RP 对象成立 | **`[T]`** | §4 |
| 三条出路（Wilson 圈 / `F_{\mu\nu}` / 改述） | **`[U]`**（需裁定） | §4 |
| `Z` 不污染 `C`、也不消 `a^{-4}` | **`[T]`** | §5 |
| **C-3b** | **`[U]`** | —— |

---

## §8 检索 / 工具记录（`AGENTS.md §1`）

| # | 工具 | 目标 / 检索式 | 状态 | 结果 |
|---|---|---|---|---|
| 1 | read | `docs/C3B-RENORMALIZED-COMPOSITE.md` | **OK** | 139 行全读（`Z`/`q_a`/`(GD)` 后果） |
| 2 | read | `docs/C3B-GD-EXPONENTIAL-MOMENT.md` | **OK** | 197 行全读（`\Delta` 规则、`H^{-4-\epsilon}`、裸场发散） |
| 3 | read | `docs/C3B-RP-OS-ALGEBRA.md` | **OK** | 151 行全读（构造 (B)、RP 定理） |
| 4 | read | `docs/INDEX-CANONICAL.md` | **OK** | §1–§13（截 830 行）；§8.2 R11 |
| 5 | glob | `docs/C3B-*.md` | **OK** | 命中 **13**（含本文件） |
| 6 | 撤回台账 | `INDEX-CANONICAL.md` §3（#9/#13/#26/#27）、§8.2（R11）、§13（#1）逐条 | **OK** | **0** 条与本文件的接触项/方差结构冲突 |

**`TOOL-FAIL`：0。** 本文件**无数值作业**（纯解析；未调用 辅助证明bot1）。**未改他人文件。**

---

## §9 I2/I5 合规

**`[T]`** `K_{\rm ct},c_0,c_2` 只依赖 `(a,\beta(a))`，不引 `m_L,t_1,\lambda_*`（I2）；`\beta(a)` 用 U1 的两圈式、不含隙量（I3）；不用 `e^{24\beta}`、区域/单点 Poincaré、矩型/求和规则、FKG/Chebyshev（I5）；`K_{\rm ct}` 是 OPE 局域减除，不是矩型输入；`(GD)` 未被当作已证输入。

---

## §10 一句话

**`[T]`**：裸方差的主发散是 `a^{-4}c_0\int f^2`；单项线性 `q_a` 的方差三项 `f`-依赖为 `\int f^2,\int f^3,\int f^4`，**不能同时抵消** ⇒ brief 的 `q_a` 形式结构上不够。**`[T]`**：正确形状是**核减除**（`f` 的二次型）或 Wilson 圈族；`(β)` 作为场矩不成立、作为 RP 对象仍成立。**`[U]`**：`K_{\rm ct}` 显式、减除后的 (GD)、三条出路。**C-3b 仍 `[U]`；本文件不声称 `(GD)`/`(UM-ii)` 为 `[T]`。**
