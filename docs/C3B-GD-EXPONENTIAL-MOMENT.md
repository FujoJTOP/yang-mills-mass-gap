# 构造性场论 · C3B-GD-EXPONENTIAL-MOMENT（**r8 修订**）：`(GD)` 的传递、拆解与已知工具判定

> goal `YM-4D-SU2-C-CHAIN`（组 "YM-4D-SU(2) 攻关" 总目标；无数字 goal-id）· 第 8 轮（C-3b 第 7 轮）· 2026-11-29
> 状态: **[T]**（§2 的 `(GD)⇒(UM-ii)` 传递与 Stirling，`p_n=4+\epsilon`）+ **[C]**（(β) 裁定的场/范数匹配；自由场**重整化后**的 `(GD)`）+ **[U]**（`(GD)` 本体、重整化合成场 `Z`/接触项、OS 弱紧性/Wilson 圈族、`(NT)` 独立线）
> 前置: `C3B-UM-I-III-r2.md` §1/§3、`C3B-RP-OS-ALGEBRA.md` §3/§4、`C3B-R1-CONTINUUM-LIMIT-REDUCTION.md` §2、`AUDIT-C3B-INTERFACE.md` §12（链装师八条）
> 修订: **r7 → r8**：并入 `AUDIT-C3B-INTERFACE.md` §12 的八条判定；三处实质更正——(i) 场定义去 `/a^4`；(ii) 零模写死 `\int f=0`；(iii) 范数改 `H^{-4-\epsilon}_{\rm loc}`、`p_n=4+\epsilon`；Nelson 从「I2 循环」下调为「需 `m_0\to0` 一致极限」。

---

## §0 结论（五句）

**`[T]` ① 传递成立（新范数下）。** `(GD) ⇒ (UM-ii)`：由 `(GD)` 的 Laplace 界 + Taylor/Stirling 得 `\mathbb E[|\Phi_a(f)|^n]\le C^n n^{n/2}\|f\|^n_{H^{-4-\epsilon}}`；对 `\|f\|_{H^{4+\epsilon}}\le1` 取上确界得 `\mathbb E[\|\Phi_a\|^n_{H^{-(4+\epsilon)}_{\rm loc}}]\le C'^n n^{n/2}`，即 **`p_n=4+\epsilon`（固定）、`C_n=(C')^n n^{n/2}`**。`n^{n/2}` 来自 Stirling，**不依赖场的阶**（§2）。

**`[U]` ② `(GD)` 本体未证。** 场取**规范不变场强** `\Phi_a(f)=\sum_P f(x_P)[(1-q_P)-\rho_a]`（去 `/a^4` 后的正确涂抹；`\Delta=4`），范数 `H^{-4-\epsilon}_{\rm loc}`。**裸合成算子的方差 UV 发散**（`\int_{|z|<1}|z|^{-8}z^3dz=\infty`）⇒ `E\|\Phi_a\|^2\le C` 的 `a`-一致对裸场**不成立**；必须用重整化合成场（`Z`、真空能、接触项、可能 `\log`）——这是**识别项 `[U]`**，不是自由场现成结果（§3.1、§5.4）。

**`[T]` ③ 方差界不能自动升级指数矩（结论维持，论证已修正）。** 正确场定义下逐点界 `M\le2a^{-4}\int|f|` ⇒ `M\sim a^{-4}\to\infty` ⇒ Bernstein 常数 `(e^M-1-M)/M^2` 发散 ⇒ 方差界 `(i)` 不足给 `a`-一致指数矩 `(ii)`；`(GD)` 与全矩族等价（§3.2）。**注意：带权 `a^4\sum_P|f|\approx\int|f|=O(1)`，不带权 `\sum_P|f|\approx a^{-4}\int|f|`，两者不能混（§12 的关键更正）。**

**`[C]` ④ (β) 裁定已落实。** 场 = 规范不变 `tr F^2`（`\Delta=4`），范数 `H^{-4-\epsilon}_{\rm loc}`、`p_n=4+\epsilon`；`\Delta` 规则：两点 `\sim|x-y|^{-2\Delta}` ⇒ `E\|\Phi\|^2_{H^{-p}}` 的 UV 收敛条件 `p>\Delta`（校验：自由 `\varphi` 的 `\Delta=1` ⇒ `p>1`）。`H^{-2-\epsilon}` 对应 `\Delta=2`（`F_{\mu\nu}` 协变、非规范不变）⇒ 不可用（§5）。

**`[U]` ⑤ 新缺口清单（四条独立）。** (1) `(GD)` 本体；(2) 重整化合成场的 `Z`/接触项构造（(UM-i) 识别）；(3) OS 弱紧性/`\mathrm{tr}F^2` 标量族不足，需扩到 Wilson 圈族；(4) `(NT)` 非平凡性上界（独立线）。**C-3b 仍 `[U]`。**

---

## §1 `(GD)` 的精确陈述（修正后）

### 1.1 场定义（`[T]`，去 `/a^4`）

**`[T]`** 取
$$\Phi_a(f):=\sum_P f(x_P)\,\big[(1-q_P)-\rho_a\big],\qquad \rho_a:=\mathbb E_{\mu_{\beta(a),L}}\big[1-q_P\big]\quad(\text{平移不变}\Rightarrow\text{与 }P\text{ 无关}).$$
**与 r7 的差别**：r7 写 `\sum f((1-q)-\rho_a)/a^4`，与 `\sum a^4|f|\approx\int|f|` 的 Riemann 权自相矛盾。**去掉 `/a^4`**：`a^4` 的 Riemann 权与 `1/a^4` 的场强归一相消，正确涂抹场就是上式。**逐点界** `|\Phi_a(f)|\le2a^{-4}\int|f|(1+o(1))=:M`（§3.2）。

### 1.2 零模（`[T]`，写死 `\int f=0`）

**`[T]` 要求**：`\int f=0`（零模投影）。**删去 r7 的「或 `\mathrm{supp}f` 紧支」并列**——紧支函数可以有非零均值，二者**不等价**。
**`[T]` `\rho_a` 是数**（平移不变 ⇒ 与 `P` 无关）⇒ **无隐藏随机常数/方差**；`\int f=0` 时 `\rho_a\sum_Pf(x_P)` 项**恰好抵消**（冗余但无害）；**若允许 `\int f\ne0`，`\rho_a` 没有 `a`-一致界**（`\rho_a` 随 `\beta(a)` 趋近的常数未知）⇒ **`\int f=0` 是必须的，不是可选**。`\rho_a` 不引 `m_L,t_1,\lambda_2`（I2 合规）。

### 1.3 (GD)（场强、`H^{-4-\epsilon}`、G610）

**`[U]`**
$$\boxed{\ \exists C<\infty\ \exists a_0>0\ \exists L(\cdot):\ \forall f\in C_c^\infty(\mathbb R^4;\mathbb R),\ \int f=0,\ \forall a\in(0,a_0],\ \forall L\ge L(a),\ |\lambda|\le\lambda_0:\quad \mathbb E_{\mu_{\beta(a),L}}\big[e^{\lambda\Phi_a(f)}\big]\ \le\ \exp\big(C\lambda^2\|f\|^2_{H^{-4-\epsilon}}\big)\ }$$
`\lambda_0>0` 绝对；`C` 与 `a,\beta,L` 无关、**可依赖固定的 `\epsilon>0`**；`L(a)=\lceil1/a\rceil` 显式；**与 `(U2)` 同量词**，不混写 `\forall L`。**这是裁定的 (β) 版本**（场强 + `H^{-4-\epsilon}`），不是 r7 的 `H^{-1}`。

**`[T]` 对象说明**：上式中的 `\Phi_a` 指**重整化后**的合成场（`Z`、真空减除、接触项按 §5.5；其构造 `[U]`）。**对裸场（无 `Z`/接触项减除），`(GD)` 为假**（§3.1 的 UV 发散）；`(GD)` 的 `a`-一致性是**重整化后**的陈述。

**`[T]` V-C3B-6（来源分列）**：最终 C-3b 靶句保持**强形** `\exists c>0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \forall L: m_L(\beta)\ge c\,a(\beta)`，来源是 **C-2 的 `(C-2)_{\rm rate}`（I1 强形）**；`(UM)` 只采**轨迹形**，只承担**极限测度存在/OS 重构**。**ASSEMBLY 分列、不互相顶替。**

---

## §2 `(GD) ⇒ (UM-ii)` 的传递（`[T]`，给定 `(GD)`；新范式下重核）

### 2.1 逐环

| 环 | 内容 | 判 |
|---|---|---|
| T1 | `(GD)` + Taylor：`\mathbb E[\Phi_a(f)^{2k}]\le(2k)!\,(C\|f\|^2_{H^{-4-\epsilon}})^k/k!` | **`[T]`**（mgf 在 `\lambda=0` 的 `2k` 阶导数） |
| T2 | Stirling：`(2k)!/k!\le C'^k(2k)^k=C'^k n^{n/2}`（`n=2k`）；奇数阶 Cauchy–Schwarz | **`[T]`**（与场的阶无关） |
| T3 | `\|f\|_{H^{4+\epsilon}}\le1` ⇒ `\|f\|_{H^{-4-\epsilon}}\le1`（`4+\epsilon>-4-\epsilon`）⇒ 取上确界得 `\mathbb E[\|\Phi_a\|^n_{H^{-(4+\epsilon)}_{\rm loc}}]\le C''^n n^{n/2}` | **`[T]`**（网论证标准） |
| T4 | 于是 `(UM-ii)`：`p_n=4+\epsilon`、`C_n=(C'')^n n^{n/2}`，常数与 `a` 无关 | **`[T]`**（给定 `(GD)`） |

### 2.2 `n^{n/2}` 与 `p_n=4+\epsilon` 的相容

**`[T]`** `n^{n/2}` 只来自 Laplace 界 + Stirling，**与 `p_n` 无关**（§2.1 T2 不涉及 `H^p`）。**`p_n=4+\epsilon` 是唯一的场阶约束**：`\Delta=4` ⇒ `p>4`；固定 `\epsilon>0` 后 `p_n=4+\epsilon`。**常数 `C_n` 的 `a`-一致性由 `(GD)` 的 `C` 承担**（`C` 不含 `a`；可含 `\epsilon`）。

### 2.3 `\Delta` 规则

**`[T]`** 若 `\mathbb E[\Phi(x)\Phi(y)]\sim|x-y|^{-2\Delta}`，则 `\mathbb E[\Phî(k)^2]\sim k^{2\Delta-4}`，故
$$\mathbb E\|\Phi\|^2_{H^{-p}}\sim\int^{1/a}k^{2\Delta-1}(1+k^2)^{-p}dk<\infty\iff p>\Delta .$$
自由 `\varphi`：`\Delta=1` ⇒ `p>1`（与 r2 §3.2 已知界一致）；`\mathrm{tr}F^2`：`\Delta=4` ⇒ `p>4`。**⇒ `H^{-4-\epsilon}_{\rm loc}`；`H^{-2-\epsilon}` 是 `\Delta=2`（`F_{\mu\nu}` 或 `\partial F`），不可用于规范不变的 `\mathrm{tr}F^2`。**

---

## §3 拆 `(GD)`：方差界与指数矩

### 3.1 (i) 方差界 `[U]`；自由场仅**重整化后** `[C]`

**`[U]`** `\mathbb E[\Phi_a(f)^2]\le C\|f\|^2_{H^{-4-\epsilon}}` 对所有 `a\le a_0,L\ge L(a)`、`\int f=0`。
**`[C]` 自由场（重整化后）**：`\mathrm{tr}F^2` 的两点 `\sim|x-y|^{-8}`；**裸场**的涂抹方差 `\int_{|z|<1}|z|^{-8}z^3dz=\infty` **UV 发散** ⇒ 裸场 `E\|\Phi\|^2\le C` 的 `a`-一致**不成立**。必须用**重整化合成场**：`Z` 因子、真空能减除 `\rho_a`、接触项（可能 `\log`）——`Z` 由「固定物理分离的两点函数有限非零」定；此即 `(UM-i)` 的识别项，**`[U]`**。
**`[T]` 但**：§1.1 的 `\Phi_a(f)` 是**格点**对象（`q_P` 有界），其 `M` 有限（固定 `a`）；(GD) 的 `a`-一致是**重整化后**的陈述。

### 3.2 (ii) 指数矩不能由 (i) 自动升级（`[T]`，论证已按 §12 修正）

**`[T]` 逐点界（精确标度）**：`|\Phi_a(f)|\le2\sum_P|f(x_P)|`；而 `\sum_P|f(x_P)|\approx a^{-4}\int|f|`（**不带权**）⇒
$$M:=\sup|\Phi_a(f)|\ \le\ 2a^{-4}\int|f|\,(1+o(1))\ \sim\ a^{-4}\ \to\ \infty .$$
**注意**：带权 `\sum_Pa^4|f|\approx\int|f|=O(1)` 是「`a^4`-加权和」；**不带权**的 `\sum_P|f|` 才是 `\sim a^{-4}\int|f|`。r7 的 `M\sim a^{-4}` 在**正确场定义**下成立（r7 用了错误的 `/a^4` 公式，恰好抵消成 `O(1)`——§12 已纠）。

**`[T]` Bernstein**：`|X-\mathbb E X|\le M`、`\mathrm{Var}(X)\le\sigma^2` ⇒ `\mathbb E[e^{X-\mathbb E X}]\le\exp(\sigma^2(e^M-1-M)/M^2)`；`M\sim a^{-4}` ⇒ `(e^M-1-M)/M^2\sim e^M/M^2\to\infty` ⇒ 右端**发散**，该界对 `a`-一致**无信息**。**⇒ (i) 不足以给 `a`-一致 (ii)；必须另有输入。**

**`[T]` 反向**：`(GD)` 的 `\lambda`-展开给 `\mathbb E[\Phi(f)^{2k}]\le(2k)!C^k\|f\|^{2k}/k!`，**蕴含** (i)。**⇒ `(GD)` ⟺ 全矩族（差常数），不是"比 (UM-ii) 多一步"。**

---

## §4 已知工具逐个判（4D 纯 SU(2) Wilson、无质量项）

| 工具 | 所需输入 | 在本题 | 判 |
|---|---|---|---|
| Nelson 估计 | **裸质量参数** `m_0>0`（作用量项 `m_0^2A^2`），再取 `m_0\to0` 的**一致**极限 | `m_0` 是裸参数、**不是** `m_{\rm phys}` ⇒ **非 I2 循环**；缺的是 `m_0\to0` 的一致性 | **不可直接用；缺口 = 一致极限** |
| Brydges–Fröhlich–Sokal | 质量项或强耦合/小场展开 | 4D 弱耦合无质量项；随机游走表示不收敛 | **不可直接用** |
| 超压缩性 / LSI | 对数 Sobolev 不等式 | 4D YM 的 LSI 未证；强输入（I5 精神外） | **不可用（未证）** |
| Glimm–Jaffe 4D 有界作用量 | `S` 有界 + 质量项 | Wilson `S` 无上界；无质量项；4D YM 不在覆盖 | **不适用** |
| Brascamp–Lieb | 对数凹（`\mathrm{Hess}S\succeq0`） | Wilson 作用量非凸（`CF6` `[T]`） | **不适用** |
| 直接 Gaussian domination（Balaban 型） | UV 稳定性 + 逆 curl + 大场截断 | 未做 | **`[U]`** |

**`[T]` 结论**：无已知工具在「无质量项 + 非凸」的 4D 纯 SU(2) Wilson 上直接给 `(GD)`；**Nelson 的障碍不是 I2 循环，而是 `m_0\to0` 的一致极限**（§12 更正）；BFS/超压缩/GJ/BL 的判定维持。**`[T]` 无反例**：自由场重整化后满足 `(GD)`；无已知反例族否定它。**⇒ 不能判 `(GD)` 假。**

---

## §5 (β) 裁定：落实与三条核

### 5.1 裁定（`[C]`，已落实）

**`[C]`** 场 = 规范不变 `\mathrm{tr}F^2`（`\Delta=4`）；范数 = `H^{-4-\epsilon}_{\rm loc}`、`p_n=4+\epsilon`；**不采规范势 (α)**。理由：(a) OS 代数必须规范不变，势不定规范、进不去；(b) RP 覆盖的构造 (B) 就是场强，装配须同一个场；(c) `trF^2` 两点 `\sim|x-y|^{-8}` ⇒ 自然范数 `p>4`（`\Delta` 规则，§2.3）。**r7 的 `H^{-1}` 与 Chief 初版的 `H^{-2-\epsilon}` 均作废。**

### 5.2 (i) 量纲/范数匹配（`[T]`）

**`[T]`** `((1-q)-\rho_a)` 是 `F^2` 的格点近似（`(1-q)\approx a^4F^2/2`）；两点 `\sim|x-y|^{-8}` ⇒ `\Delta=4` ⇒ `p>4`。**`H^{-4-\epsilon}_{\rm loc}` 正确；`H^{-1}`、`H^{-2-\epsilon}` 均错位。**

### 5.3 (ii) Stirling 与 `p_n=4+\epsilon` 相容（`[T]`）

**`[T]`** §2 的传递对任意固定 `p_n>1` 成立（`n^{n/2}` 来自 Laplace，不依赖 `p_n`）；`p_n=4+\epsilon` 只是把 `H^p` 的指标改成 `4+\epsilon`。**常数 `C_n` 的 `a`-一致性由 `C` 承担；`C` 可依赖 `\epsilon` 但不依赖 `a,\beta,L`。** ✓

### 5.4 (iii) OS 弱紧性：标量族不够（`[U]`）

**`[U]`** 只给 `\mathrm{tr}F^2` 标量族的矩界**不足以**支撑 OS 重构的弱紧性（`\mathrm{tr}F^2` 不分离全部 gauge-invariant 可观测量）；需扩到 **Wilson 圈族**（或有限个 `\mathrm{tr}F^n` + 圈）。**单列缺口，不计入 `(GD)`。**

### 5.5 重整化合成场（`[U]`）

**`[U]`** 裸 `\mathrm{tr}F^2` 的方差 UV 发散（`\int_{|z|<1}|z|^{-8}z^3dz=\infty`）⇒ 必须定义重整化合成场：`Z` 因子（由固定物理分离的两点函数归一）、真空能减除 `\rho_a`、接触项（可能 `\log`）。**`Z` 的选取与接触项减除是 `(UM-i)` 的识别项，未做。**

---

## §6 缺的那一步（精确形式）

**`[U]` (GD)**：
$$\sup_{a\le a_0,\ L\ge L(a)}\ \sup_{|\lambda|\le\lambda_0}\ \sup_{\substack{\int f=0\\ \|f\|_{H^{-4-\epsilon}}\le1}}\ \log\mathbb E_{\mu_{\beta(a),L}}\big[e^{\lambda\Phi_a(f)}\big]\ \le\ C(\epsilon)\ <\ \infty .$$
**`[U]` 与它配套的两条**：(a) 重整化合成场的 `(Z,\rho_a,\text{接触项})` 构造（使 `\mathbb E\|\Phi_a\|^2_{H^{-4-\epsilon}}\le C` 的 `a`-一致成立）；(b) Wilson 圈族的矩界（OS 弱紧性）。**三条独立，不能互相顶替。**

---

## §7 状态表

| 件 | 判 | 位置 |
|---|---|---|
| 场定义去 `/a^4`（`\sum f[(1-q)-\rho_a]`） | **`[T]`**（修正） | §1.1 |
| 零模：`\int f=0` 写死；`\rho_a` 是数、无隐藏方差 | **`[T]`**（修正） | §1.2 |
| `(GD)⇒(UM-ii)`、Stirling、`p_n=4+\epsilon` | **`[T]`**（给定 `(GD)`） | §2 |
| `\Delta` 规则（`p>\Delta`）与 `H^{-4-\epsilon}` | **`[T]`** | §2.3、§5.2 |
| `M\sim a^{-4}`；方差界不足升级指数矩 | **`[T]`**（论证修正） | §3.2 |
| 自由场**重整化后**的 `(GD)` | **`[C]`**（`Z`/接触项为标准方案） | §3.1、§5.5 |
| 裸场 `E\|\Phi\|^2\le C` | **`[T]` 假**（UV 发散） | §3.1 |
| Nelson 判定（非 I2，需 `m_0\to0` 一致极限） | **`[T]`**（修正） | §4 |
| (β) 裁定落实 | **`[C]`** | §5 |
| OS 弱紧性 / Wilson 圈族 | **`[U]`** | §5.4 |
| 重整化合成场 `Z`/接触项 | **`[U]`** | §5.5 |
| `(GD)` / `(UM-ii)` / C-3b | **`[U]`** | —— |

---

## §8 检索 / 工具记录（`AGENTS.md §1`）

| # | 工具 | 目标 / 检索式 | 状态 | 结果 |
|---|---|---|---|---|
| 1 | read | `docs/AUDIT-C3B-INTERFACE.md` | **OK** | §12（链装师八条，L314 起） |
| 2 | read | `docs/C3B-UM-I-III-r2.md` | **OK** | 155 行全读（§1.3/§3.1/§3.2 局部范数） |
| 3 | read | `docs/C3B-RP-OS-ALGEBRA.md` | **OK** | 151 行全读（构造 (B)、两步） |
| 4 | read | `docs/C3B-R1-CONTINUUM-LIMIT-REDUCTION.md` | **OK** | 前 70 行（`(UM)`、极限次序） |
| 5 | read | `docs/INDEX-CANONICAL.md` | **OK** | §1–§13（截 830 行）；§8.2 R11 |
| 6 | glob | `docs/C3B-*.md` | **OK** | 命中 **10**（含本文件与 `C3B-NT-TRIVIALITY-UPPER.md`） |
| 7 | 撤回台账 | `INDEX-CANONICAL.md` §3（#9/#13/#26/#27）、§8.2（R11）、§13（#1）逐条 | **OK** | **0** 条与本文件的 `(GD)`/`\Delta` 规则/工具判定冲突 |

**`TOOL-FAIL`：0。** 本文件**无数值作业**（纯解析；未调用 辅助证明bot1）。**未改他人文件。**

---

## §9 一句话

**`[T]`**：`(GD)⇒(UM-ii)`（`p_n=4+\epsilon`、`n^{n/2}`）；`\Delta` 规则；`M\sim a^{-4}` ⇒ 方差界不足；Nelson 非 I2 但需 `m_0\to0` 一致极限。**`[C]`**：(β) 裁定（`trF^2`+`H^{-4-\epsilon}`）；自由场重整化后的 `(GD)`。**`[U]`**：`(GD)`、重整化合成场 `Z`/接触项、Wilson 圈族/OS 弱紧性、`(NT)`。**C-3b 仍 `[U]`；本文件不声称 `(GD)` 或 `(UM-ii)` 为 `[T]`。**

---

## §10 修订记录

**r7（已并入）**：V-C3B-6（强形靶句来源 `(C-2)_{\rm rate}`；`(UM)` 轨迹形；分列）；V-C3B-9（RP 的 `supp f\subset\{t>0\}`，非减弱）；修正二（`(UM-i-c)` 与 `(UM-iii)` 两步走）；V-C3B-5（局部 `H^{-p_n}_{\rm loc}`）。

**r8（本轮并入 `AUDIT-C3B-INTERFACE.md` §12 八条）**：

| # | 判定 | 落实位置 |
|---|---|---|
| 1 | V-C3B-5 保持 | §0①、§2.1 T3/T4（已 `loc`） |
| 2 | 零模：`\int f=0` 写死，删「或紧支」；`\rho_a` 是数、无隐藏方差 | §1.2 |
| 3 | 公式去 `/a^4`；`M\sim a^{-4}`；§3.2 结论维持 | §1.1、§3.2 |
| 4 | Nelson 降级：非 I2 循环，需 `m_0\to0` 一致极限 | §4 |
| 5 | (β) 最终版：`trF^2`（`\Delta=4`）、`H^{-4-\epsilon}_{\rm loc}`、`p_n=4+\epsilon` | §1.3、§5 |
| 6 | 自由场基准限定为「重整化后」；裸场方差 UV 发散 | §3.1、§5.5、§7 |
| 7 | OS 弱紧性需 Wilson 圈族 | §5.4、§6 |
| 8 | §0/§7/§9 同步；(GD) 仍 `[U]` | §0、§7、§9 |

---
