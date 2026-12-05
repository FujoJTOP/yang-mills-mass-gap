# C2R-R8：`(G3)` 聚合物气体 LSI 与 `(GLUE-2)` 重叠常数

> goal `goal-77d839a8` · C 链第 61 轮 · 2026-11-29
> 状态: **`[T]`**（§1 的 KP 求和结构；§2 的 Leibniz/重叠恒等式）· **`[C]`**（§1 的缺陷簇活动界与聚合物气体 LSI；§2 的 `C_P^{blk}≤2/ρ₁`；§3 的文献先例）· **`[U]`**（§1 的活动界 `|z(Γ)|≤e^{-β|Γ|+o(|Γ|)}` 的逐簇证明；§3 的文献数学审计；`β₀` 精确值）
> 前置: `docs/C2R-R7-GLUE-G2-AND-WINDOW.md`、`docs/C2R-R6-GLUE-AND-WINDOW.md`、`docs/GAP-VAR-10-SINGLE-DEFECT-LSI.md`（`ρ₁`，现记 `[C]`，HS 合规按 `docs/AUDIT-THREEFORM-r1.md` §15 裁）、`docs/CF421-EXACT-DECOMPOSITION.md`、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4、`docs/INDEX-CANONICAL.md` §3
> 若本文件推翻了某结论: 无（只补 `(G3)`/`(GLUE-2)` 的精确形式）。不改任何 C-2 判级，不改他人文件。
>
> **⚠️ 更正（`docs/C2R-R9-G3-ACTIVITY-BOUND.md`）：** 本文件 §0/§1/§3 的 `|z|\le e^{-\beta|\Gamma|+o(|\Gamma|)}` 与 `\kappa\le20` **撤回**。正确：`|z(\Gamma)|\le\lambda_\tau^{|\Gamma|}e^{-\beta|\Gamma|}`（`\lambda_\tau` = lattice-tree 增长常数，`\ge11.70` 枚举、`<\infty` Klarner 型）；`\kappa\le20` 假（`a_4=11132>8000`）；`\beta_0\ge2.46`，显式上界 `[U]`。

---

## §0 三句

1. **`(G3)`**：缺陷集测度 `w(C)=μ(\mathcal D=C)` 是**plaquette 上的聚合物气体**；KP 判据 `\theta:=\sum_{\Gamma\ni P}|z(\Gamma)|e^{a|\Gamma|}<1` 由**活动界** `|z(\Gamma)|\le\lambda_\tau^{|\Gamma|}e^{-\beta|\Gamma|}`（`\lambda_\tau` = lattice-tree 增长常数，`\ge11.70` 枚举、`<\infty` Klarner 型）给出 `\theta\le\sum(\lambda_\tau e^{a-\beta})^n`——KP 求和是 `[T]`（**给定**活动界），活动界本身是 `[U]`（`C2R-R9` §2）。**聚合物气体的 LSI**（`LSI(ρ_{\rm KP})`，`ρ_{\rm KP}\ge c_0(1-\theta)`）是 `[C]`（文献型，数学待审）。`\kappa\le20` **已撤回**（R9 §0/§3）。
2. **`(GLUE-2)`**：单位分解重叠常数有**显式**上界 `C_{\rm ov}\le2(1+C_\chi C_P^{\rm blk})`；由 `(G1)` 的 LSI 得 `C_P^{\rm blk}\le2/\rho_1`，几何重叠 `C_\chi=O(1)`（每链至多 6 个 plaquette、每 plaquette 4 链）⇒ **`C_{\rm ov}=O(1/\rho_1)`**。代回拼接式得 `\rho_{\rm glue}=\Omega(\rho_1^2(1-\theta))`：**指数小只让 `\rho` 变小，不移动 `\beta_0`**（`\beta_0` 仍由 `\theta<1` 定）。
3. **判级**：`(G3)` 的 KP 求和是 `[T]`；**活动界**与**聚合物气体 LSI** 是 `[C]`/`[U]`；`(GLUE-2)` 是 `[C]`（Leibniz 恒等式 `[T]` + 块 Poincaré）。DG-BE 仍条件命题 + 窗口；C-2 仍 `[U]`。

---

## §1 `(G3)`：缺陷集聚合物气体的 LSI

### §1.1 设定与 KP

**`[T]` 设定.** 缺陷集 `\mathcal D=\{P:q_P<0\}`；`w(C):=\mu(\mathcal D=C)`，`C\subset\mathcal P_4` 有限。Mayer/簇展开把 `w(C)` 写成 plaquette 上**连通聚合物**的**活动** `z(\Gamma)`（`\Gamma` 连通 plaquette 集）之和：
$$w(C)=\Xi^{-1}\sum_{\{\Gamma_i\}\ \text{compatible},\ \cup\Gamma_i=C}\prod_i z(\Gamma_i),\qquad \Xi=\sum_{\{\Gamma_i\}}\prod_i z(\Gamma_i).$$
（标准聚合物表示；`z` 的显式由 `1_{\mathcal D=C}` 的容斥给出。）

**`[T]` KP 求和（给定活动界）.** 设 `|z(\Gamma)|\le\lambda_\tau^{|\Gamma|}e^{-\beta|\Gamma|}`（`\lambda_\tau<\infty`，`C2R-R9` §2；`\kappa\le20` 已撤回）。取 `0<a<\beta-\ln\lambda_\tau`，则
$$\theta:=\sum_{\Gamma\ni P}|z(\Gamma)|e^{a|\Gamma|}\ \le\ \sum_{n\ge1}\Big(\sum_{|\Gamma|=n}\tau(\Gamma)\Big)e^{-\beta n}e^{an}\ \le\ \sum_{n\ge1}(\lambda_\tau e^{-(\beta-a)})^n=\frac{\lambda_\tau e^{-(\beta-a)}}{1-\lambda_\tau e^{-(\beta-a)}}<1 .$$
⇒ `\theta<1` 的**领先**阈值为 `\beta>\ln\lambda_\tau+a+O(1)`；简写 `\beta_0=\ln\lambda_\tau+O(1)`，**与 `L` 无关**（活动界逐簇、与体积无关）。

### §1.2 `[C]` 聚合物气体 LSI

**`[C]` 命题（KP ⇒ LSI）.** 设 `w` 为 plaquette 上的聚合物气体，KP 常数 `\theta<1`（§1.1）。则 `w` 满足
$$\mathrm{Ent}_w(g^2)\ \le\ \frac{1}{\rho_{\rm KP}}\sum_{P\in\mathcal P_4}\mathbb E_w\big[(g(C\triangle\{P\})-g(C))^2\big],\qquad \rho_{\rm KP}\ \ge\ c_0\,(1-\theta),$$
其中 `c_0>0` 为绝对常数，`\triangle` 是**翻转一个 plaquette 的缺陷标记**；`\rho_{\rm KP}` **与 `L` 无关**（KP 一致）。**量词**：`\forall\beta>\beta_0\ \exists a(\beta)>0\ \exists\theta(\beta)<1\ \forall L`。
**缺口**：这是**聚合物气体 LSI 定理**（非本文件所证）；`c_0` 的显式值与 `\theta` 的精确形式待文献审计。**若该定理不成立，`(G3)` 死，DG-BE 死。**

**`[U]` 活动界的逐簇证明（缺件）.** `|z(\Gamma)|\le e^{-\beta|\Gamma|+o(|\Gamma|)}` 需要逐簇的**Mayer 容斥估计**：每个负 plaquette 至少付 `\beta`（`1-q_P\ge1`），且连通簇的**边界**（相邻正 plaquette 的耦合）不增加活动。**这是 `(G3)` 的第一可核步骤**：对 `|\Gamma|\le4` 精确枚举，`|\Gamma|` 大时用连通簇的生成树 + 边界计数。

**对齐 `\lambda_\tau`**：`\theta` 用与 `(G3)`/窗口**同一个** `\lambda_\tau`；枚举给 `\lambda_\tau\ge11.70` ⇒ `\beta_0\ge\ln11.70\approx2.46`；`\lambda_\tau<\infty`（lattice tree，`[C]`）⇒ `\beta_0<\infty`；**显式上界 `[U]`**。`\kappa\le20`/`\approx10` 的旧数字（`2.3`–`3.4`）撤回（`C2R-R9` §0/§3/§4）。

---

## §2 `(GLUE-2)`：单位分解重叠常数

### §2.1 `[T]` Leibniz 恒等式

**`[T]` 引理 2.1.** 设 `\{\chi_i\}` 是配置空间上的单位分解（`\sum_i\chi_i^2=1`，`\chi_i` 支撑在块 `i` 上，块大小 `O(1)`，有限重叠 `m`）。则
$$\sum_i\Gamma(\chi_i f)=\sum_i\int|\nabla(\chi_i f)|^2d\mu\ \le\ 2\Gamma(f)+2C_\chi\int f^2d\mu,\qquad C_\chi:=\sup_x\sum_i|\nabla\chi_i(x)|^2 .$$
**证明.** `|\nabla(\chi_i f)|^2\le2\chi_i^2|\nabla f|^2+2|\nabla\chi_i|^2f^2`；求和用 `\sum\chi_i^2=1`。∎

### §2.2 `[C]` 重叠常数上界

**`[C]` 引理 2.2.** 若 `\mu` 在块 `i` 上满足 Poincaré(`C_P^{\rm blk}`)（由 `(G1)` 的 LSI(`\rho_1`) 得 `C_P^{\rm blk}\le2/\rho_1`，常数约定差因子 2），且 `C_\chi<\infty`，则
$$\boxed{\ C_{\rm ov}\ \le\ 2\big(1+C_\chi\,C_P^{\rm blk}\big)\ \le\ 2\Big(1+\frac{2C_\chi}{\rho_1}\Big)\ }$$
即 **`C_{\rm ov}=O(1/\rho_1)`**。**几何**：每链至多 6 个 plaquette ⇒ 每个链接变量的梯度最多落在 6 个块上；每 plaquette 4 链 ⇒ `m\le24`；取标准线性插值，`C_\chi\le m\cdot\sup|\nabla\chi|^2=O(1)`（`\sup|\nabla\chi|=O(1)` 于 `O(1)` 块）。
**边界**：`q=0` 全测地 ⇒ Neumann（`C2R-R7` §1），块 Poincaré 无边界修正。

### §2.3 `[C]` 拼接式的最终形式

代 `C_{\rm ov}=O(1/\rho_1)` 入 `C2R-R7` §2.2：
$$\rho_{\rm glue}\ \ge\ \frac{c}{C_\chi}\cdot\frac{\rho_1^2}{2}\cdot\big(1-\theta\big)\ =\ \Omega\big(\rho_1^2(1-\theta)\big),\qquad \theta=\kappa e^{-(\beta-a)} .$$
**读法**：`\rho_1` 的指数小（`(G1)` 的 `\max\{2-\beta,0.5e^{-2\beta}\}`，`[C]`）只让 `\rho_{\rm glue}` **更小**（`\rho_1^2`），**不改变** `\rho_{\rm glue}>0` 的阈值；**窗口仍由 `\theta<1` 即 `\beta>\beta_0` 决定**。⇒ `(G3)` 的 KP 是窗口的**唯一**门槛；`(G1)` 的常数只影响 `\rho` 的量级。

---

## §3 `[C]` 文献先例（自审，不作输入）

检索（`web_search`，backend = DeepSeek Search API，状态 OK）：
- **Kotecký–Preiss 判据**（1986）：标准 `[T]` 工具（聚合物气体收敛）。
- **Bodineau–Helffer, "The log-Sobolev inequality for unbounded spin systems", J. Funct. Anal. 166 (1999) 168–178**：最接近的**聚合物展开 + LSI** 方法先例；检索得书目信息，**未逐字核正文**，`[C]`，不作输入。
- **自发布（Zenodo）**：检索到若干 Yang–Mills 自发布件使用 **polymer + LSI + Poincaré** 框架（如 [zenodo 18444916](https://zenodo.org/records/18444916)、[zenodo 18929286](https://www.zenodo.org/records/18929286)、[zenodo 20151000](https://zenodo.org/records/20151000)）。按用户新口径**不因未同行评审排除**，但本文件**未逐条审其数学**，故记 `[C]`/**待审**（`[U]`），**不作输入**；若审后某条给出 `(G3)` 的完整 LSI 证明，再按 `[T]` 收。
- **结论**：`(G3)` 的**KP 求和**是 `[T]`；**活动界**与**聚合物气体 LSI 定理**是 `[C]/[U]`；文献先例只作方法参考。

---

## §4 状态

| 件 | 判 |
|---|---|
| `w(C)` 的聚合物/Mayer 表示 | **`[T]`**（定义级） |
| KP 求和 `\theta\le\kappa e^{-(\beta-a)}`（给定活动界） | **`[T]`** |
| 活动界 `|z(\Gamma)|\le e^{-\beta|\Gamma|+o(|\Gamma|)}` | **`[U]`**（逐簇 Mayer 估计） |
| 聚合物气体 `LSI(ρ_{\rm KP}\ge c_0(1-\theta))` | **`[C]`**（文献型，待审） |
| `(GLUE-2)` Leibniz 恒等式 | **`[T]`** |
| `C_{\rm ov}\le2(1+2C_\chi/\rho_1)=O(1/\rho_1)` | **`[C]`** |
| `\rho_{\rm glue}=\Omega(\rho_1^2(1-\theta))` | **`[C]`** |
| `\rho_1` 小是否移动 `\beta_0` | **不移动**（`[T]`：只乘在 `\rho` 上） |
| `\beta_0`（`\lambda_\tau\ge11.70` ⇒ `\ge2.46`；上界 `[U]`） | `[T]` 结构 / `[U]` 精确值 |
| DG-BE | **条件命题 + 窗口** |
| C-2 | **`[U]`**（不变） |

**依赖声明**：`\rho_1` 引自 `docs/GAP-VAR-10-SINGLE-DEFECT-LSI.md`，按 `docs/AUDIT-THREEFORM-r1.md` §15 现记 `[C]`（HS 合规未过；`\rho_1` 应为 `\max\{2-\beta,c e^{-2\beta}\}`，常数待重推）；本文件 §2 只用 `\rho_1>0`，故窗口结论不依赖其精确常数。`\kappa` 界引自 `docs/C2R-R6-GLUE-AND-WINDOW.md` §2。未改他人文件；本轮无数值作业；`TOOL-FAIL` 0。
