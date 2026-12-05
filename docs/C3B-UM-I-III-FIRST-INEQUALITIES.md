# 构造性场论 · C3B-UM-I/II/III：`Φ_a` 的构造、`(UM)` 矩界、极限 OS 正性 —— 三条**第一可核**不等式

> goal `YM-4D-SU2-C-CHAIN`（组 "YM-4D-SU(2) 攻关" 总目标；无数字 goal-id）· 第 4 轮（C-3b 第 3 轮）· 2026-11-29
> 状态: **[T]**（§2.2 的二次下界、§3.2 的自由场基准、§4.1–§4.2 的 RP 传递）+ **[C]**（Gaussian domination ⇒ 矩界）+ **[U]**（相互作用 `(UM)`、OS 相容构造）
> 前置: `C3B-U1-U2-BETA-AND-UM.md` §2、`C3B-R1-CONTINUUM-LIMIT-REDUCTION.md` §2/§3、`C3B-B2-UNIFORM-ESTIMATE.md` §5、`CF404-C3-C4-FULL-CHAIN.md` §1/§3/§5、`AUDIT-C3B-INTERFACE.md` I1–I7
> 定位: 逐条给 `(UM-i)/(UM-ii)/(UM-iii)` 的**第一条可核不等式/构造规格**。**不声称 `(UM)` 已证、不声称 C-3b `[T]`**；`(C-2*)` 与 `C3B-B2` 的 Lemma B/C **不得**当 `(UM)`。

---

## §0 三句

**`[T]` ① (UM-i) 第一可核。** 单链/单 plaquette 的二次下界（§2.2）：对 `U∈SU(2)`、`θ=|log U|∈[0,π]`，
$$1-\tfrac12\mathrm{tr}\,U=2\sin^2\frac\theta2\ \ge\ \frac{2}{\pi^2}\,\theta^2 .$$
它给出 `βS ≥ (4β/\pi^2)Σ_P|log U_P|^2`，是 Gaussian domination 的**唯一**逐点输入；`Φ_a` 的构造/`Z₃`/OS 相容的规格在 §2.3（`[C]/[U]`）。

**`[T]` ② (UM-ii) 第一可核（自由场基准）。** 对协方差 `C_a=(-\Delta_a)^{-1}` 的**自由** Gaussian 场，任意 `p>1` 给
$$\sup_{a\le a_0,\,L}\ \mathbb E\big[\|\Phi_a\|_{H^{-p}}^n\big]\ \le\ \big(C_p\big)^n\,n^{n/2}\qquad\forall n\ge1 .$$
**⇒ `p_n=p`（与 `n` 无关，任意 `>1`）、`C_n=(C_p)^n n^{n/2}`**。这正是 `(UM)` 的 `n`-依赖形状；相互作用情形要把它升级为同一不等式，其充分条件是 §3.3 的 Gaussian domination（`[U]`）。

**`[T]` ③ (UM-iii) 第一可核。** 格点反射正性 `T=M_fKM_f⪰0`（C-1 `[T]`）+ 弱极限保持 RP（`[T]`）⇒ 只要 `Φ_a` 落在 OS 代数内（`[U]`），Schwinger 函数的极限是 OS 正的。**`(UM-iii)` 的唯一未证点是"`Φ_a` 属 OS 代数"这一步。**

---

## §1 记号与 `(UM)` 回顾

**`[T]`** `U_ℓ∈SU(2)`、`q_P=½Re tr U_P`、`S=Σ_P(1−q_P)`、`μ_{β,L}∝e^{-βS}∏dU`；`β=β(a)` 由 `C3B-U1-U2-BETA-AND-UM.md` §1 的 U1 给定；格距 `a`、物理坐标 `x=a n`。`Φ_a` 取值于 `S'(\mathbb R^4;\mathfrak{su}(2)\otimes\mathfrak{su}(2))`。

**`[U]` `(UM)`（同 `C3B-U1-U2` §2.2）**：
$$\forall n\ge1\ \exists p_n\ge0\ \exists C_n<\infty\ \exists a_0>0\ \exists L(\cdot):\ \forall a\le a_0\ \forall L\ge L(a),\quad \mathbb E_{\mu_{\beta(a),L}}\big[\|\Phi_a\|_{H^{-p_n}}^n\big]\le C_n .$$
`p_n,C_n` 与 `a,\beta,L` 无关；先 `L→∞` 再 `a→0`。

---

## §2 (UM-i)：`Φ_a` 的构造、`Z₃` 归一、OS 相容

### 2.1 三条构造候选（规格，不选定）

| 候选 | 定义 | 优点 | 代价 |
|---|---|---|---|
| (A) 对数链场 | `Φ_a(f)=Σ_ℓ a⁴⟨f(x_ℓ),\,(a g(a))^{-1}\log U_ℓ⟩`（固定规范） | 与 Gaussian 图像直接对应 | 非规范不变；需规范固定/`Z₃` |
| (B) 涂抹场强 | `Φ_a=Z_3(a)^{-1/2}\,a^{2}\,\epsilon\text{-}\mathrm{smear}\,F_\mu\nu` | 规范不变；接 C-4a | `F` 的乘法重整定（真空能） |
| (C) 规范不变链框架 | `\Phi_a(f)=` 以 `f` 为权、以 Wilson 线连接的 `\log` 平行移动 | 规范不变、OS 友好 | 构造最重；`Z₃` 难定 |

**`[C]`** 选 (A) 作 `(UM-i)` 的工作构造（最轻、可先证矩界）；(B)/(C) 留作 OS 相容的升级路径。**选哪个不改变 `(UM)` 的量词，只改变 `Z₃` 与常数的定义。**

### 2.2 第一可核不等式（`[T]`，纯群论）

**`[T]` 命题.** 对 `U∈SU(2)`，令 `U=e^{i\theta n\cdot\sigma}`、`\theta\in[0,\pi]`（`\theta=|{\rm log}U|`）。则
$$1-\tfrac12\mathrm{tr}\,U\ =\ 2\sin^2\frac\theta2\ \ge\ \frac{2}{\pi^2}\,\theta^2 .$$

**证明.** `1-\tfrac12\mathrm{tr}U=1-\cos\theta=2\sin^2(\theta/2)`。令 `x=\theta/2∈[0,\pi/2]`；由 `\sin x\ge (2/\pi)x`（`\sin` 在 `[0,\pi/2]` 上凹、端点线性插值）得 `2\sin^2x\ge 2(2x/\pi)^2=8x^2/\pi^2=2\theta^2/\pi^2`。`\blacksquare`

**`[T]` 推论（作用量下界）.** 对每个 plaquette，`U_P=e^{i\theta_P n_P\cdot\sigma}`、`\theta_P=|{\rm log}U_P|`：
$$S=\sum_P(1-q_P)\ \ge\ \frac{2}{\pi^2}\sum_P\theta_P^2\qquad\Longrightarrow\qquad \beta S\ \ge\ \frac{2\beta}{\pi^2}\sum_P|{\rm log}U_P|^2 .$$
这是把 Wilson 测度**下方控制成 Gaussian** 的逐点起点；**`(UM-ii)` 的整个困难在"从 plaquette 变量反解到链变量"这一步（§3.3）。**

### 2.3 构造与 `Z₃` 归一的规格（`[C]/[U]`）

**`[C]` (UM-i-a) 构造**：取候选 (A)。`Φ_a(f):=Σ_ℓ a⁴⟨f(x_ℓ),(a g(a))^{-1}\log U_ℓ⟩`，`g(a)^2=4/\beta(a)`。`f` 取 `C_c^∞`、取值于 `\mathfrak{su}(2)`；固定规范（如 Landau/Coulomb 的格点版本）使 `\log U` 的零模被钉住。

**`[C]` (UM-i-b) `Z₃` 归一**：要求**自由场匹配**——把 `β→∞` 的 Gaussian 近似的两点函数在物理分离 `|x-y|\ge\delta>0` 上与 `∫e^{ik(x-y)}/k^2` 相差 `O(a)`；`Z_3(a)` 是该匹配中唯一的乘性常数。等价的可核条件：`\lim_{a\to0}\langle\Phi_a(f)\Phi_a(g)\rangle` 对 `\mathrm{supp}f\cap\mathrm{supp}g=\varnothing` 存在且非零。

**`[U]` (UM-i-c) OS 相容**：`\Phi_a` 必须落在 OS 代数内（规范不变，或与 `T=M_fKM_f` 的反射分解相容）。候选 (A) 需规范固定，**是否保持 OS 正性未证**；候选 (B)/(C) 是规范不变的，但需 `Z₃` 与乘法重整定。**这是 `(UM-i)` 的唯一 `[U]` 点。**

---

## §3 (UM-ii)：矩界的第一条可核不等式

### 3.1 目标（同 §1）

**`[U]`**：`∀n ∃p_n ∃C_n ∀a≤a_0 ∀L≥L(a)`，`E[‖Φ_a‖^n_{H^{-p_n}}]≤C_n`。

### 3.2 自由场基准（`[T]`）——`p_n`、`C_n` 的 `n`-依赖在这里定死

**`[T]` 设定**：`Φ_a` 为环面 `T⁴_L` 上协方差 `C_a=(-\Delta_a)^{-1}`（零模去掉）的 Gaussian 场；`\Delta_a` 为格点 Laplacian，`\hat k^2\in[0,4d/a^2]`。范数取**局部** `H^{-p}`（等价于以支撑在固定单位盒内的 `f` 取对偶），故 `L\to\infty` 不引入 IR 发散。

**`[T]` 命题（自由场矩界）.** 对每个 `p>1` 存在 `C_p<∞`，使对一切 `a≤a_0`、`L`、`n≥1`：
$$\mathbb E\big[\|\Phi_a\|_{H^{-p}}^n\big]\ \le\ \big(C_p\big)^n\,n^{n/2} .$$

**证明.** (i) **二阶矩**：
$$\mathbb E\|\Phi_a\|_{H^{-p}}^2=\sum_{k\ne0}\frac{(1+\hat k^2)^{-p}}{\hat k^2}\ \le\ C_p ,$$
UV：`\hat k^2\gtrsim k^2` 时被 `\int^{1/a}k^{1-2p}dk` 控制（`p>1` 收敛）；IR：`k\to0` 处被 `\int k\,dk` 控制（有限，与 `L` 无关）。常数与 `a,L` 无关。(ii) **高阶矩**：`\Phi_a` 是 Gaussian，`\|\Phi_a\|_{H^{-p}}` 是 Gaussian 向量的范数；由 Gaussian 矩等价（Fernique/超压缩），`E\|Φ\|^n≤C^n n^{n/2}(E\|Φ\|^2)^{n/2}`。合并即得。`\blacksquare`

**`[T]` 结论**：**(UM-ii) 的 `p_n` 可取为与 `n` 无关的任意 `p>1`；`C_n` 的 `n`-依赖至多 `(C_p)^n n^{n/2}`。** 这就是 `(UM)` 要的 `n`-依赖形状。

**`[T]` 与酸测的一致性**：自由场**满足** `(UM-ii)`（它是 UV 矩界），但**没有质量隙**。⇒ `(UM)` 不是产隙机制；四模型酸测的对象是产隙机制，不是 `(UM)`。两者不冲突。

### 3.3 相互作用情形：Gaussian domination（`[C]` ← `[U]`）

**`[U]` (GD)（待证的第一条不等式）**：
$$\mathbb E_{\mu_{\beta(a),L}}\Big[\exp\big(\Phi_a(f)\big)\Big]\ \le\ \exp\Big(C\,\|f\|_{H^{-1}}^2\Big)\qquad\forall a\le a_0,\ \forall L,\ \forall f,$$
`C` 与 `a,\beta,L` 无关。

**`[C]` (GD) ⇒ (UM-ii)**：由 `\|\Phi_a\|_{H^{-p}}=\sup_{\|f\|_{H^{p}}\le1}\Phi_a(f)`、`H^{p}\hookrightarrow H^{-1}`（`p>-1`）与 Laplace 变换/Chebyshev，得 `E\|Φ_a\|^n_{H^{-p}}≤C'^n_p n^{n/2}`，`p_n=p`。**这一步是标准的；困难全在 (GD)。**

**`[U]` (GD) 的缺失步**：由 §2.2 的逐点下界 + 规范固定的逆 curl 估计只能给 **plaquette 变量**的 Gaussian 控制；要得到 **链变量** `\log U_ℓ` 的控制，需 (i) 规范固定下 `\|A\|_{H^1}≤C\|F\|_{L^2}`（逆 curl，带常数与 `a` 无关），(ii) 大场区域的截断/拼接（Wilson 作用量在 `\theta_P\to\pi` 非凸，`CF6` `[T]`）。**(i)+(ii) 是 Balaban 型 UV 控制的核心，本文件不证。**

---

## §4 (UM-iii)：极限 OS 正性

### 4.1 已有 `[T]`：格点 RP 与弱极限传递

**`[T]`** 格点反射正性（C-1）：`T=M_fKM_f⪰0`、`\langle\Theta F\cdot F\rangle\ge0` 对一切 `β,L`（`CF404` §1；Osterwalder–Seiler）。

**`[T]`** 弱极限保持 RP：`\langle\Theta F\cdot F\rangle` 是 `F` 的连续泛函（`F` 取有界连续/柱函数），弱收敛下极限仍 `\ge0`（`CF404` §3）。

### 4.2 第一可核形式

**`[T]` 命题（条件形式）.** 若 (i) `\Phi_a` 的 Schwinger 函数 `S_n^{(a)}(f_1,…,f_n)=E[\prod\Phi_a(f_j)]` 沿 `a_k→0` 逐点收敛；(ii) 每个 `\Phi_a(f)` 属于格点 OS 代数（即由 `T` 的反射分解下的可观测链生成）；则极限 `S_n` 满足 OS1（反射正性）。

**证明.** `\langle\Theta F\cdot F\rangle_{\mu_a}\ge0`（C-1），`F` 取 `\Phi_a(f)` 的多项式；逐点收敛 + 有界性给极限的 `\ge0`。`\blacksquare`

**`[U]` 缺失点**：`\Phi_a` 属 OS 代数——候选 (A) 需规范固定，**未证**；候选 (B)/(C) 规范不变、更可能满足，但需 `Z₃`/重整定。**⇒ `(UM-iii)` 归结为 `(UM-i-c)`。**

### 4.3 与 C-4a/C-4b 的接口

**`[T]`**：`(UM-ii)+(UM-iii)` ⇒ `C3B-R1` 的 B2-R 假设 `(UM)` 满足 ⇒ 子列 Schwinger 函数存在且 OS 正（B2-R (i)(ii)）。**`[U]`**：`O(4)` 连续旋转（C-4b，另一环）与**非平凡性**（`(NT)`，`C3B-U1-U2` §3）仍需单列；`(UM)` 不给它们。

---

## §5 状态表

| 件 | 判 | 位置 |
|---|---|---|
| `(UM-i)` 第一可核：`1-½tr U≥(2/π²)\|\log U\|^2` | **`[T]`** | §2.2 |
| `(UM-i)` 构造/`Z₃` 归一 | **`[C]`** | §2.3 |
| `(UM-i)` OS 相容 | **`[U]`** | §2.3 |
| `(UM-ii)` 自由场基准（`p_n=p>1`、`C_n=(C_p)^n n^{n/2}`） | **`[T]`** | §3.2 |
| `(UM-ii)` 相互作用矩界（经 (GD)） | **`[C]`**（条件） | §3.3 |
| `(GD)` Gaussian domination | **`[U]`** | §3.3 |
| `(UM-iii)` 极限 RP（条件形式） | **`[T]`** | §4.2 |
| `(UM-iii)` `Φ_a` 属 OS 代数 | **`[U]`** | §4.2 |
| **`(UM)` 整体 / C-3b** | **`[U]`** | —— |

---

## §6 检索 / 工具记录（`AGENTS.md §1`）

| # | 工具 | 目标 / 检索式 | 状态 | 结果 |
|---|---|---|---|---|
| 1 | read | `docs/C3B-U1-U2-BETA-AND-UM.md` | **OK** | 158 行全读（`(UM)` 规格、`(UM-i/ii/iii)` 拆分） |
| 2 | read | `docs/C3B-R1-CONTINUUM-LIMIT-REDUCTION.md` | **OK** | 前 70 行（B2-R、`(UM)`、次序） |
| 3 | read | `docs/CF404-C3-C4-FULL-CHAIN.md` | **OK** | 133 行全读；§1 C-1、§3 弱极限 RP、§5 C-4b |
| 4 | read | `docs/AUDIT-C3B-INTERFACE.md` | **OK** | 113 行全读；I1–I7 |
| 5 | read | `docs/INDEX-CANONICAL.md` | **OK** | §1–§13（截 830 行）；§8.2 R11 |
| 6 | glob | `docs/C3B-*.md` | **OK** | 命中 **6**（`C3B-R1`、`C3B-GAMMA24-LEDGER`、`C3B-EXPPOINT`、`C3B-B2`、`C3B-U1-U2`、本文件） |
| 7 | 撤回台账 | `INDEX-CANONICAL.md` §3（#9/#13/#26/#27）、§8.2（R11）、§13（#1）逐条 | **OK** | **0** 条与本文件的二次下界/自由场基准/RP 传递冲突 |

**`TOOL-FAIL`：0。** 本文件**无数值作业**（纯解析；未调用 辅助证明bot1）。**未改他人文件。**

---

## §7 一句话

**`[T]`**：`1-½tr U≥(2/π²)\|\log U\|^2`；自由场基准 `p_n=p>1`、`C_n=(C_p)^n n^{n/2}`；格点 RP + 弱极限传递。**`[C]`**：`(GD)⇒(UM-ii)` 的标准一步。**`[U]`**：`(GD)` 本身、`Φ_a` 的 OS 相容构造（`(UM-i-c)`）、`(NT)`、C-4b。**C-3b 仍 `[U]`；本文件不声称 `[T]`。**
