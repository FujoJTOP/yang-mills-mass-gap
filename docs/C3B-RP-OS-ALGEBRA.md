# 构造性场论 · C3B-RP-OS-ALGEBRA：`⟨ΘΦ_a(f)Φ_a(f)⟩ ≥ 0` 的**格点证明**与"对所有 `f`"的**更正**

> goal `YM-4D-SU2-C-CHAIN`（组 "YM-4D-SU(2) 攻关" 总目标；无数字 goal-id）· 第 6 轮（C-3b 第 5 轮）· 2026-11-29
> 状态: **[T]**（主定理：规范不变局部构造、`\mathrm{supp}f` 在半个空间时；传递链 R1–R4 全 `[T]`）+ **[C]**（矢量/张量场的指标作用）+ **[U]**（`(UM-ii)`/`(GD)`、与重整化场的识别）
> 前置: `C3B-UM-I-III-r2.md` §1/§2.4/§4、`C3B-UM-I-III-FIRST-INEQUALITIES.md` §4、`CF404-C3-C4-FULL-CHAIN.md` §1/§3、`AUDIT-C3B-INTERFACE.md` §6/§7（G610）
> 定位: 证 `(UM-i-c)`/`(UM-iii)` 的 RP 那条不等式，或给精确缺失步。**结论：对规范不变的局部构造，它是 `[T]`；但"对所有 `f`"的字面版是错的，正确版要求 `\mathrm{supp}f` 在半个空间。**

---

## §0 结论（三句）

**`[T]` ① 更正（字面版为假）。** 目标句「对所有 `f∈C_c^∞`，`\langle\Theta\Phi_a(f)\Phi_a(f)\rangle\ge0`」**不成立**：取 `f=g-\Theta g`（`g` 支撑在 `t>0`），则 `\Theta f=-f`，左边 `=-\langle\Phi_a(f)^2\rangle<0`。**正确版必须把 `f` 限制在半个空间**（`\mathrm{supp}f\subset\{t>\delta\}`）——这正是 OS 形式；见 §1.2、§2。

**`[T]` ② 主定理（规范不变局部构造）。** 取 §3 的构造 (B)（plaquette 基、规范不变、局部），`f\in C_c^\infty(\mathbb R^4;\mathbb R)`、`\mathrm{supp}f\subset\{t>\delta\}`，`a<\delta`。则对**一切** `L`、一切 `\beta`：
$$\big\langle\Theta\,\Phi_a(f)\,\Phi_a(f)\big\rangle_{\mu_{\beta,L}}\ \ge\ 0 .$$
传递链 R1（格点 RP）→ R2（成员性）→ R3（反射协变）→ R4（应用 RP），**每一环 `[T]`**（§3–§4）。

**`[T]` ③ 收口与剩余（**两步，不记一笔**）。** 对构造 (B)：**步 1** `(UM-i-c)` 由 Lemma M 闭合为 `[T]`；**步 2** `(UM-iii)` 由 §4.2 的弱极限步得**条件 `[T]`**（前提是 Schwinger 函数逐点收敛 = `(UM-ii)`）。`(UM)` 的剩余缺口只剩 **`(UM-ii)`/`(GD)`** 与**与重整化场的识别**。**C-3b 仍 `[U]`（因 `(UM-ii)` 未证）。**

---

## §1 这条不等式在格点上对应什么（先分清两件事）

### 1.1 格点 RP 与连续版 RP

**`[T]`** 格点 RP（C-1，`CF404` §1）：`T=M_fKM_f\succeq0`（`M_f` 对角正、`K\succeq0`，Osterwalder–Seiler 1978）。它说的是：对**格点**上、反射面一侧的**格点函数** `F`（有界、可测），
$$\big\langle\Theta F\cdot F\big\rangle_{\mu_{\beta,L}}\ \ge\ 0 .$$
这是 `\mathbb C^{SU(2)^{E_L}}` 上的一个**有限维**不等式；`\mu_{\beta,L}` 是格点测度。

**`[T]`** 连续版 RP 要的是：`a_k\to0` 的极限测度（在 `S'` 上）满足 OS1。**两者不是同一句话**：格点 RP 不能直接搬给连续版；本文件要证的是**格点不等式**（对每个固定 `a`、每个 `L`），它的作用是把 `(UM-iii)` 的条件命题变成 `[T]`（极限版再由弱收敛继承，§4.3）。**这一步不偷偷用紧性**：`(UM-iii)` 的"给定 Schwinger 函数逐点收敛"是显式前提，不是从 RP 推的。

### 1.2 "对所有 `f`"的字面版为假（`[T]`，一行反例）

**`[T]` 反例.** 取任何 `g\in C_c^\infty`、`\mathrm{supp}g\subset\{t>\delta\}`，令 `f:=g-\Theta g`（则 `\mathrm{supp}f` 跨反射面、`\Theta f=-f`）。若 `\Phi_a` 为实值、`\Theta` 的实现是 `\Theta\Phi_a(f)=\Phi_a(\Theta f)`，则
$$\big\langle\Theta\Phi_a(f)\,\Phi_a(f)\big\rangle=\big\langle\Phi_a(-f)\Phi_a(f)\big\rangle=-\big\langle\Phi_a(f)^2\big\rangle\ \le\ 0,$$
且 `\Phi_a(f)\not\equiv0` 时严格负。**⇒ 字面版不成立；正确的靶必须加 `\mathrm{supp}f` 在半个空间（或 `f` 属于"正半边"子空间）。**

**`[T]` 为什么这是 OS 的正确形式**：OS1 是 `\langle\Theta A\,A^*\rangle\ge0` 对 `A` 属于**半边代数** `\mathcal A_+`；不是对全代数的任意元素。`f` 跨面时 `\Phi_a(f)` 不在 `\mathcal A_+`，该式不是 OS 形式。

### 1.3 靶句（G610 量词）

**`[T]`** 本文件证的靶句：
$$\boxed{\ \forall f\in C_c^\infty(\mathbb R^4;\mathbb R)\ \text{with}\ \mathrm{supp}f\subset\{t>\delta\}:\quad \forall a\in(0,\min(a_0,\delta))\ \forall L\ge L(a):\ \big\langle\Theta\Phi_a(f)\Phi_a(f)\big\rangle_{\mu_{\beta(a),L}}\ge0\ }$$
`L(a)=\lceil1/a\rceil` 显式；与 `(U2)` 同量词（`\forall a\le a_0\ \forall L\ge L(a)`），**未混写 `\forall L` 与 `L\ge L(a)`**。

---

## §2 成员性引理（M）：`\Phi_a(f)\in\mathcal A_+`

> **Lemma M.** 设 `\Phi_a(f):=\sum_P f(x_P)\,\varphi_P`，其中 `\varphi_P` 是 plaquette 变量 `U_P` 的**规范不变**局部函数（如 `\varphi_P=(1-q_P)/a^4` 或 `q_P` 的多项式），`f` 实数、`\mathrm{supp}f\subset\{t>\delta\}`、`a<\delta`。则
> **(M1)** `\Phi_a(f)` 规范不变；
> **(M2)** `\Phi_a(f)` 只依赖 `t>0` 的链；
> **(M3)** `\Theta\Phi_a(f)=\Phi_a(\Theta f)`；
> **(M4)** `\Phi_a(f)` 有界（固定 `a`）。

**证明.** (M2)：`f(x_P)\ne0` ⇒ `x_P\in\mathrm{supp}f+B_{a/2}` ⇒ `x_P^0>\delta-a/2`；plaquette 的链的时间坐标 `\ge x_P^0-a/2` ⇒ 最小 `>\delta-a>0`（用 `a<\delta`）。故只依赖 `t>0` 的链。(M1)：`\varphi_P` 是 `U_P` 的迹类函数 ⇒ 规范不变。(M3)：`\varphi_{\theta P}=\varphi_P`（标量）+ 变量替换。(M4)：`|q_P|\le1`、固定 `a` 下 `\varphi_P` 有界、`f` 有紧支 ⇒ 有限和。`\blacksquare`

**`[T]` 标级理由**：`(M1)–(M4)` 是构造 (B) 的**定义性质**（不是关于测度的断言），故 `[T]`。**`[U]` 不在此列**：需要另行证明的是"构造 (B) 确实是 `(UM)` 所要的重整化场"（§4.2），与成员性无关。

**`[T]` 对照：规范固定的对数链场 (A) 不满足 (M1)**（规范固定非局部/非规范不变），故 (A) 不在本定理覆盖内；这正是 §3.1 选 (B) 的理由。

---

## §3 主定理：格点 RP ⇒ 目标不等式

### 3.1 构造 (B)（本定理的对象）

**`[T]`** `\Phi_a(f):=\sum_P f(x_P)\,\varphi_P`，`\varphi_P:=(1-q_P)/a^4`（或任何 `q_P` 的有界多项式；`a^{-4}` 是场强的量纲归一，固定 `a` 下是常数）。**这是 plaquette 基的规范不变局部构造**；`Z_3`/真空减除若为**常数**，不破坏 (M1)–(M4)。

### 3.2 定理

> **Theorem RP.** 在 §2 的 (M1)–(M4) 下，对一切 `L`、一切 `\beta>0`：
> $$\big\langle\Theta\Phi_a(f)\,\Phi_a(f)\big\rangle_{\mu_{\beta,L}}\ \ge\ 0 .$$

**证明（传递链，逐环标级）.**

- **R1 `[T]`（格点 RP）**：对任何有界 `F\in\mathcal A_+`（半边代数），`\langle\Theta F\cdot F\rangle_{\mu_{\beta,L}}\ge0`。由 C-1 的 `T=M_fKM_f\succeq0`（`CF404` §1；Osterwalder–Seiler 1978）——这是 `T\succeq0` 的**直接推论**，不需要任何谱隙/聚类输入。
- **R2 `[T]`（成员性）**：由 Lemma M，`F:=\Phi_a(f)\in\mathcal A_+` 且有界。
- **R3 `[T]`（反射协变）**：`\Theta\Phi_a(f)=\Phi_a(\Theta f)`（M3）；且 `\langle\Theta F\cdot F\rangle=\langle F(\Theta U)F(U)\rangle_{\mu}`（测度的 `\Theta`-不变性：Wilson 作用量与 Haar 测度在反射下不变，`[T]`）。
- **R4 `[T]`（应用）**：把 R2 的 `F` 代入 R1，得 `\langle\Theta\Phi_a(f)\Phi_a(f)\rangle\ge0`。`\blacksquare`

**`[T]` 关键点**：定理**不用** `(C-2*)`、不用 `(GD)`、不用任何聚类/矩界；它只把 C-1 的 `T\succeq0` 用在具体的 `F=\Phi_a(f)` 上。**因此它同时补 `(UM-i-c)` 与 `(UM-iii)` 的成员性半边。**

### 3.3 矢量/张量场（`[C]`）

**`[C]`** 若 `\Phi_a` 是矢量/张量场，`\Theta` 还作用在指标上（`F_{0i}\to-F_{0i}`、`F_{ij}\to F_{ij}`）。RP 仍成立（对每个分量/不变组合逐分量应用，或对不变标量 `\mathrm{tr}F^2` 应用）；本文件只把**标量**情形写成 `[T]`，矢量情形标 `[C]`（标准指标约定，未逐项重写）。

---

## §4 这条定理闭合了什么、没闭合什么

### 4.1 闭合（**两步**，不记一笔）

**`[T]` 步 1（(UM-i-c)）**：对构造 (B)，`\Phi_a(f)\in\mathcal A_+`（Lemma M）⇒ `(UM-i)` 的"OS 相容"点闭合。
**`[T]` 步 2（(UM-iii)，条件形）**：若 `S_n^{(a)}` 沿 `a_k\to0` 逐点收敛，则极限 OS1 由弱收敛继承（`CF404` §3）——前提"`\Phi_a` 属 OS 代数"已由步 1 给出。**⇒ `(UM-iii)` 是"给定 `(UM-ii)` 的极限存在"的条件 `[T]`，不是无条件 `[T]`；两个缺口两步走。**

### 4.2 未闭合（`[U]`）

**`[U]` (UM-ii)/(GD)**：`\mathbb E[e^{\Phi_a(f)}]\le e^{C\|f\|^2_{H^{-1}}}`，`C` 与 `a,\beta,L` 无关。**本定理不给它**（RP 是"半正定"，不是"矩界"）。
**`[U]` 识别**：构造 (B) 是否就是 `(UM)` 所要的**重整化场**（`Z_3`、真空减除、连续极限的两点函数）——这是 `(UM-i-b)` 的内容，仍需证。
**`[U]` (NT)**：非平凡性上界 `m_L\le C\,a`（另一名成员的任务）。

### 4.3 与"格点 RP 不能直接搬"的关系

**`[T]`** 本定理证的是**格点**不等式；连续版的 RP 由 `(UM-ii)` 的极限存在性 + 弱收敛继承（`CF404` §3），**不由本定理单独给出**。**⇒ 没有把格点 RP 直接当连续 RP 用**（§1.1 已逐字分开）。

---

## §5 状态表

| 件 | 判 | 位置 |
|---|---|---|
| 字面版"对所有 `f`" | **`[T]` 假**（反例 `f=g-\Theta g`） | §1.2 |
| Lemma M（(M1)–(M4)，构造 (B)） | **`[T]`** | §2 |
| Theorem RP（半边支撑、构造 (B)） | **`[T]`** | §3.2 |
| 矢量/张量指标作用 | **`[C]`** | §3.3 |
| `(UM-i-c)`（OS 成员性） | **`[T]`**（对 (B)） | §4.1 |
| `(UM-iii)`（极限 OS 正性） | **`[T]`**（条件于 `(UM-ii)` 的极限存在） | §4.1 |
| `(UM-ii)`/`(GD)` | **`[U]`** | §4.2 |
| 与重整化场的识别 | **`[U]`** | §4.2 |
| **C-3b 环** | **`[U]`** | —— |

---

## §6 若缺一步：精确形式

**`[U]`** 本文件的主定理不缺步；缺的是 `(UM)` 的**另一条**：
$$\textbf{(GD)}:\quad \mathbb E_{\mu_{\beta(a),L}}\Big[\exp\big(\Phi_a(f)\big)\Big]\ \le\ \exp\big(C\,\|f\|^2_{H^{-1}}\big)\qquad\forall f,\ \forall a\le a_0,\ \forall L\ge L(a),\quad C\ \text{与}\ a,\beta,L\ \text{无关}.$$
**`[T]` 它与本定理的关系**：RP 给 `\langle\Theta\Phi(f)\Phi(f)\rangle\ge0`（半正定），`(GD)` 给指数矩界；**两者互不蕴含**，共同构成 `(UM)`。**(GD) 的缺失步仍是 §2.3 的二次下界 → plaquette→链变量反解（逆 curl + 大场截断）。**

---

## §7 检索 / 工具记录（`AGENTS.md §1`）

| # | 工具 | 目标 / 检索式 | 状态 | 结果 |
|---|---|---|---|---|
| 1 | read | `docs/C3B-UM-I-III-r2.md` | **OK** | 155 行全读（§1 G610、§2.4 OS 相容、§4.2 条件命题） |
| 2 | read | `docs/C3B-UM-I-III-FIRST-INEQUALITIES.md` | **OK** | 156 行全读（§4 RP 传递） |
| 3 | read | `docs/CF404-C3-C4-FULL-CHAIN.md` | **OK** | 133 行全读；§1 C-1、§3 弱极限 RP |
| 4 | read | `docs/AUDIT-C3B-INTERFACE.md` | **OK** | §6/§7（G610、7 项清单） |
| 5 | read | `docs/INDEX-CANONICAL.md` | **OK** | §1–§13（截 830 行）；§8.2 R11 |
| 6 | glob | `docs/C3B-*.md` | **OK** | 命中 **8**（含本文件） |
| 7 | 撤回台账 | `INDEX-CANONICAL.md` §3（#9/#13/#26/#27）、§8.2（R11）、§13（#1）逐条 | **OK** | **0** 条与本文件的 RP/成员性/反例冲突 |

**`TOOL-FAIL`：0。** 本文件**无数值作业**（纯解析；未调用 辅助证明bot1）。**未改他人文件。**

---

## §8 一句话

**`[T]`**：字面版"对所有 `f`"为假（反例 `f=g-\Theta g`）；正确版（半空间支撑）对规范不变局部构造 (B) **成立**，传递链 R1–R4 全 `[T]`。**`[C]`**：矢量/张量指标作用。**`[U]`**：`(GD)`、与重整化场的识别、`(NT)`。**`(UM-i-c)`/`(UM-iii)` 对 (B) 已闭合；C-3b 仍 `[U]`（只差 `(GD)` 与识别）。**
