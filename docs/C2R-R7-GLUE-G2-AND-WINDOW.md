# C2R-R7：`(G2)` 与拼接 —— `Γ_loc≤C₁Γ` 的精确形式、`ρ` 的组成、窗口表达式

> goal `goal-77d839a8` · C 链第 60 轮 · 2026-11-29
> 状态: **`[T]`**（§1 加权块局部 `C_1=1`；§2 的熵分解结构；§3 的 `β₀` 表达式）· **`[C]`**（§2 的拼接公式；§3 的 `κ` 级数估计；`(G1)` 的 HS 合规待裁）· **`[U]`**（§2 的 `(GLUE-2)` 重叠引理与 `(G1)-unif` 边界一致块 LSI；`β₀` 的精确值）
> 前置: `docs/C2R-R6-GLUE-AND-WINDOW.md`、`docs/C2R-R5-DGBE-SETUP.md`、`docs/GAP-VAR-10-SINGLE-DEFECT-LSI.md`（`ρ₁` 输入；HS 合规待 `docs/AUDIT-THREEFORM-r1.md` 裁）、`docs/CF415-BE-THEOREM.md` §2、`docs/CF421-EXACT-DECOMPOSITION.md`、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4、`docs/INDEX-CANONICAL.md` §3
> 若本文件推翻了某结论: **更正** `docs/C2R-R6-GLUE-AND-WINDOW.md` §1 的 `(G2)[U]`——块局部**加权**形式是 `[T]`（有效 `C_1=1`），真正缺的是 **`(G1)-unif` 边界一致块 LSI** 与 **单位分解重叠**（`(GLUE-2)`，`[U]`）。不改任何 C-2 判级，不改他人文件。
>
> **⚠️ 再更正（`docs/C2R-R9-G3-ACTIVITY-BOUND.md`）：** 本文件 §3 的 `\kappa\le20` 与 `\beta_0\in[2.30,3.00]`/`2.55`–`3.4` **以 R9 为准撤回**：`\kappa\le20` 假（`a_4=11132>8000`）；正确常数是 lattice-tree 增长 `\lambda_\tau\ge11.70`，`\beta_0=\ln\lambda_\tau+O(1)\ge2.46`，**显式上界 `[U]`**。

---

## §0 三句

1. **`(G2)` 的精确形式**：对**块局部**函数（`\nabla f` 支撑在缺陷块 `X_C` 上），**加权**形式 `w(C)\Gamma_C(f)\le\Gamma(f)` 是 `[T]`、`\beta`-、`L`-无关（**有效 `C_1=1`**，归一化由熵分解吸收）；**无权**形式只有 `\Gamma_C\le\Gamma/w(C)`（指数大，不能用）。真正缺的不是 `C_1`，而是 **(i) 边界一致块 LSI**（`(G1)` 要对**任意外部边界条件**一致，GAP-VAR-10 只给了**自由块**）和 **(ii) 单位分解重叠** `(GLUE-2)`。`q=0` 边界是全测地赤道 ⇒ **Neumann**，无边界修正（`GAP-VAR-10`/辅助证明bot1）。
2. **拼接**：`\mathrm{Ent}_\mu(f^2)` 按缺陷集条件化后 =（块内条件熵）+（缺陷集熵）。块内用 `(G1)` 的 `\rho_1`，缺陷集用 `(G3)` 的聚合物气体；`\rho_{\rm glue}\ge c\,(\min(\rho_1,2)/C_{\rm glue})\,(1-\kappa e^{-(\beta-a)})`。**`\rho_1` 的指数小只乘在 `\rho` 上，不移动 `\beta_0`**——窗口由 `(G3)` 的 `\kappa e^{-(\beta-a)}<1` 决定。
3. **窗口（R9 更正）**：`\beta_0=\inf\{\beta:\ \lambda_\tau e^{-\beta+a(\beta)}<1\}\approx\ln\lambda_\tau`；`\lambda_\tau\ge11.70`（枚举）⇒ `\beta_0\ge2.46`；`\lambda_\tau<\infty` ⇒ `\beta_0<\infty`；**显式上界 `[U]`**（`\kappa\le20` 已撤回）。DG-BE 覆盖 `\beta>\beta_0`；`CF415`/`CF407` 覆盖 `\beta<1/12`、`\beta<2/15`；**中间窗 `[2/15,\beta_0)` 仍开**。

---

## §1 `[T]` `(G2)`：块局部形式的精确陈述

**设定**：缺陷块 `X_C=G^{\cup_{P\in C}P}`；`\Gamma(f)=\int|\nabla f|^2d\mu`（全 Gibbs 型）；`\mu_C=\mu(\cdot|\mathcal D=C)`；`w(C)=\mu(\mathcal D=C)`；`\Gamma_C(f)=\int|\nabla_C f|^2d\mu_C`。

**`[T]` 引理 1.1（加权块局部界；有效 `C_1=1`）.** 若 `\nabla f` 支撑在 `X_C` 上，则
$$w(C)\,\Gamma_C(f)=\int_{\mathcal D=C}|\nabla_C f|^2d\mu\ \le\ \int|\nabla f|^2d\mu=\Gamma(f).$$
**证明.** 事件 `\mathcal D=C` 上 `\nabla f=\nabla_C f`（块外为零）；非负性给不等号。∎
**读法**：**加权**形式 `w\Gamma_C\le\Gamma` 的常数是 `1`，`\beta`-与 `L`-无关；**无权**形式只有 `\Gamma_C\le\Gamma/w(C)`（`1/w(C)` 指数大，**不能**用于吸收 `-D\Gamma_{\rm loc}`）。熵分解（§2.1）里 `w(C)` 恰好出现，故用加权形式。
**边界**：`q_P=0` 是 `S^3` 的**全测地**赤道（辅助证明bot1 的数值/解析核对）⇒ 条件测度在边界取 **Neumann**（零法向流），`|\nabla_C f|^2` 在边界无 `\delta` 修正；`[T]`（几何）+`[C]`（反射实现）。

**`[C]/[U]` 注 1.2（真正缺的 `(G2)`）.** 引理 1.1 是**加权恒等式**，不提供 `\rho_1` 的**边界一致性**。拼接需要的是：
> **(G1)-unif** `\exists\rho_1(\beta)>0\ \forall` 外部边界条件 `\partial`、`\forall` 有限 `C`：`\mu(\cdot|\mathcal D=C,\partial)` 在 `X_C` 上满足 `LSI(\rho_1(\beta))`，`\rho_1` **与 `\partial`、`C`、`L` 无关**。
`GAP-VAR-10` 只算**自由块**（无外部条件）；`(G1)-unif` 是 `[U]`。**若 `(G1)-unif` 不成立，`\rho_1` 不能用于拼接**——这是 `(GLUE)` 的第二处硬点。（形式界 `w\Gamma_C\le\Gamma` 已由引理 1.1 给 `[T]`，所以缺的**不是** `C_1`，是 `\rho_1` 的边界一致性。）

---

## §2 `[C]/[U]` 拼接：`\rho` 的组成与 `\beta_0` 的关系

### §2.1 `[T]` 熵分解

对任意 `f`，按缺陷集 `\mathcal D` 条件化：
$$\mathrm{Ent}_\mu(f^2)=\underbrace{\mathbb E_w\big[\mathrm{Ent}_{\mu_C}(f^2)\big]}_{\text{(I) 块内}}+\underbrace{\mathrm{Ent}_w\big(g\big)}_{\text{(II) 缺陷集}},\qquad g(C):=\mathbb E_{\mu_C}[f^2],\ w(C):=\mu(\mathcal D=C).$$
（标准链式法则；`w` 是缺陷集的概率测度。**常数约定**：`\rho_1` 按 `\mathrm{Ent}\le(1/\rho_1)\Gamma` 读；若按 `(2/\rho_1)` 约定只差因子 2，不影响正性与窗口。）**(I)** 用 `(G1)` 的**边界一致**常数 `\rho_1`：`\mathrm{Ent}_{\mu_C}(f^2)\le(1/\rho_1)\Gamma_C(f)`，乘 `w(C)` 后用 §1 的**加权界** `w\Gamma_C\le\Gamma`：`\le(1/\rho_1)\Gamma(f)`——**这里不需要 `C_1`**；唯一要求是 `\rho_1` 对**外部边界条件一致**（`(G1)-unif`，`[U]`）。**(II)** 是**聚合物气体** `w` 的熵，用 `(G3)` 的 KP/谱隙 `\rho_{\rm KP}` 控制，`\le(1/\rho_{\rm KP})\Gamma_w(g)`；`\Gamma_w` 与 `\Gamma` 的比较高引 **单位分解重叠**（下一段）。

### §2.2 `[C]` 拼接公式

若 `(G1)`-**unif**（边界一致）+ 加权块界（`[T]`）+ `(G3)` + 单位分解重叠
> **(GLUE-2)** `[U]`：`\exists C_{\rm ov}<\infty`：对任意单位分解 `\{\chi_i\}`（缺陷块/无缺陷块），`\sum_i\Gamma(\chi_if)\le C_{\rm ov}\Gamma(f)`，且 `C_{\rm ov}` 与 `\beta,L` 无关；
成立，则
$$\boxed{\ \rho_{\rm glue}\ \ge\ \frac{1}{C_{\rm ov}}\cdot\min\{\rho_1(\beta),\,2\}\cdot\big(1-\kappa e^{-(\beta-a(\beta))}\big)\ }$$
其中 `2` 是无缺陷块的曲率（`CF415`），`\kappa e^{-(\beta-a)}` 是 KP 小量（`a` 为聚合物距离参数，`a<\beta-\ln\kappa`）。**存在性**：`\rho_{\rm glue}>0\iff\kappa e^{-(\beta-a)}<1`。
**关键读法**：`\rho_1(\beta)` 的指数小（`\min\{2-\beta,0.282e^{-\beta}\}`）只让 `\rho_{\rm glue}` **变小**，**不改变** `\rho_{\rm glue}>0` 的阈值；窗口 `\beta_0` 由 `(G3)` 的 `\kappa e^{-(\beta-a)}<1` 决定，**与 `\rho_1` 的大小无关**（只要 `\rho_1>0`）。⇒ **`e^{−β}` 小的 `\rho_1` 不移动 `\beta_0`**。

### §2.3 `[U]` 缺件清单

1. **(G1)-unif**：块 LSI 对**任意外部边界条件**一致（`GAP-VAR-10` 只有自由块）。这是 `(G2)` 的**真正内容**——`(G2)` 的**加权形式界**是 `[T]`（§1），但 `\rho_1` 的**边界一致性**是 `[U]`。
2. **(G3)**：聚合物气体的 KP 及其 LSI（下一节）。
3. **(GLUE-2)**：单位分解重叠常数。
⇒ `(G2)` 作为“`\Gamma_{\rm loc}\le C_1\Gamma`”的**形式**不等式**是平凡的**（加权 `C_1=1`）；把它写成非平凡命题的是 **`(G1)`-unif**，不是 `C_1`。

---

## §3 `[T]/[C]` `(G3)` 与窗口表达式

**`[T]` 枚举下界**：`a_n^{1/n}` 到 `n=4` 给 `\kappa\ge10.268`；树加权 `(\sum\tau)^{1/n}` 给 `\lambda_\tau\ge11.699`（`C2R-R9` §3）。**`\kappa\le20` 已撤回**（动物计数 `a_4=11132>8000`）；`\kappa<\infty`、`\lambda_\tau<\infty` 是 Klarner 型 `[C]`，显式值 `[U]`。

**窗口**：
- 粗：`\beta_0\approx\ln\lambda_\tau`；`\lambda_\tau\ge11.70` ⇒ `\beta_0\ge2.46`（**不是** `2.30`）。
- 精确密度：`\lambda_\tau\mu_-(\beta_0)=1`；`\lambda_\tau\ge11.70` 给同样下界；**上界 `[U]`**（原 `2.55`/`3.4` 撤回）。
- **最终窗口表达式**：DG-BE 覆盖
$$\beta\in(0,1/12)\ \text{(CF415)}\ \cup\ (\beta_0(\kappa),\infty),$$
**中间窗** `[1/12,\beta_0(\kappa)]`（用 `CF407` 可推到 `[2/15,\beta_0]`）**无 `[T]` 覆盖**（`C2R-R6` §3 逐条核）。
- **`\beta_0<1.95` 的充分条件**：`\kappa<1/\mu_-(1.95)\approx6.3`；现有估计 `\kappa\gtrsim10` ⇒ **不可得**。

---

## §4 状态

| 件 | 判 |
|---|---|
| 加权 `w\Gamma_C\le\Gamma`（有效 `C_1=1`）；无权 `\Gamma_C\le\Gamma/w` | **`[T]`**（`\beta,L`-无关） |
| `q=0` 全测地 ⇒ Neumann | **`[T]`**（几何）+`[C]`（反射实现） |
| 熵分解（I）+（II） | **`[T]`**（链式法则） |
| `(G1)-unif` 边界一致 | **`[U]`** |
| 拼接公式 `\rho_{\rm glue}` | **`[C]`** |
| `(GLUE-2)` 单位分解重叠 | **`[U]`** |
| `\lambda_\tau\ge11.70` / `\kappa\ge10.27`（枚举）；`\beta_0\ge2.46`；上界 `[U]` | **`[T]`** / `[U]` |
| `\beta_0` 表达式；中间窗无 `[T]` | **`[T]`**（结构）/ `[U]`（精确值） |
| `\rho_1` 小是否移动 `\beta_0` | **不移动**（`[T]`：只乘在 `\rho` 上） |
| DG-BE | **条件命题 + 窗口**（`\beta>\beta_0`） |
| C-2 | **`[U]`**（不变） |

**依赖声明**：`\rho_1` 输入引自 `docs/GAP-VAR-10-SINGLE-DEFECT-LSI.md`（`\rho_1\ge\min\{2-\beta,0.282e^{-\beta}\}`；其 HS 步骤的合规由 `docs/AUDIT-THREEFORM-r1.md` 裁，裁前本条记 `[T]/[C]`，但 §2 的**存在性**只用 `\rho_1>0`，故窗口结论不受 HS 裁决影响）。`\kappa` 界引自 `docs/C2R-R6-GLUE-AND-WINDOW.md` §2。未改他人文件；本轮无数值作业；`TOOL-FAIL` 0。
