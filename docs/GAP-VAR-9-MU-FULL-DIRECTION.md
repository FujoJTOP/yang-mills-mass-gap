# GAP-VAR-9 · `\mu_{\rm full}\le\mu_{\rm single}` 的方向：精确命题、允许工具逐条判定、以及 DG-BE 第一闸的 2% 窗口

> goal `goal-77d839a8` · 第 61 轮（C 链；接 G155）· 2026-11-29
> 状态: **`[T]`**（§1 分解与判据代数、§4 闸表）+ **`[C]`**（比较命题本身、条件 vMF 路线）+ **`[U]`**（振荡比/最大判据；DG-BE `\Gamma_2` 不等式；C-2 本体）
> 前置: `docs/GAP-VAR-8-DEFECT-DENSITY-EXACT.md` §1–§5、`docs/C2R-R4-DEFECT-GAS-BOCHNER.md`、`docs/C2R-R5-DGBE-SETUP.md`（IR 猎手，`n=6` 与 4D 全链设置）、`docs/CF416-DEFECT-BE.md` §2、`docs/CF425-MONOTONICITY-FAILS.md`、`docs/AUDIT-THREEFORM-r1.md` §14
> 若本文件推翻了某结论：**不改 C-2 判级**；把「闸候选过」收缩为**一个 β 上的一个数**（§1.3）：`c_{def}=1,n=6` 当且仅当 `\max_\beta\beta\mu_{\rm full}(\beta)<1/3`，而 `\mu_{\rm single}` 只给 1.94% 的余量。**比较命题不成立时闸会收紧**（§4 表）；**`CF416` 的 `\mu\le e^{-\beta}` 若对全模型成立，则闸 = `e/3=0.906`，`c_{def}=1` 直接不过**（§4.2）。

---

## §0 交付（逐条回答 Chief 五问）

1. **精确命题（§1.1）**：`P1(\beta,L)`：`\mu_{\rm full}(q_{P_0}<0)\le\mu_{\rm single}(q_{P_0}<0)` 对一切 plaquette `P_0`、一切 `\beta>0`、一切 `L`；等级 **`[U]`**（其充分条件 `[C]`：`\Psi` 单调/振荡比 `\kappa\le\kappa_*`）。
2. **允许工具逐条（§2）**：Ginibre、反射正性、规范不变性、Perron/Gershgorin、PF 全**给不出方向**——它们给的是「关联非负 / 谱界 / 不变性」，比较需要的是**条件测度的单调似然比**（FKG 型，禁区且 `docs/CF425-MONOTONICITY-FAILS.md` 已判 SU(2) 乘积序失效）。阻断点写死在 §2.6。
3. **替代充分条件与可测量（§1.2/§3）**：无需 FKG——只需 **`\Psi` 的振荡比 `\kappa=\sup\Psi/\inf\Psi\le1.019821`**（一个 2% 的数），更弱地只需**一个 β 上的一个数**：`\mu_{\rm full}(1.4925)<0.22334`。给出条件 vMF 路线（可算的条件概率 `P(q_P<0\mid A,M)`，对有效场取上确界）与给 `辅助证明bot1` 的测量单（§3.2）。
4. **方向反了的替代闸（§4）**：`\mathrm{gate}=1.019821/\kappa`（`n=6`，`c_{def}=1` 当且仅当 `\kappa\le1.019821`）；表 `\kappa=1,1.02,1.05,1.1,1.2,1.5,2`。并且：**若 `CF416` 的 `e^{-\beta}` 对全模型成立，闸变成 `e/3=0.906<1` ⇒ 不过**——两个分支给**相反判决**，都在 1.13 倍内（§4.2）。
5. **口径**：本文件只做代数/判据/工具判死；DG-BE 的 `\Gamma_2` 仍是 `[C]`，**C-2 仍 `[U]`**。

---

## §1 精确命题与判据代数

### §1.1 分解（`[T]`）

全模型密度 `\propto\prod_Q e^{-\beta(1-q_Q)}`。对固定 `P_0` 记 `q=q_{P_0}`、`\nu_\beta(q)=p_0(q)e^{-\beta(1-q)}`（`p_0(q)=\frac2\pi\sqrt{1-q^2}`，`docs/GAP-VAR-8-DEFECT-DENSITY-EXACT.md` §1.1）。则 `q_{P_0}` 的全模型边缘密度为

$$\rho_\beta(q)=\frac{\nu_\beta(q)\,\Psi_\beta(q)}{\int_{-1}^{1}\nu_\beta\,\Psi_\beta},\qquad
\Psi_\beta(q):=E\Big[\prod_{Q\ne P_0}e^{-\beta(1-q_Q)}\,\Big|\,q_{P_0}=q\Big],$$

条件测度 = 乘积 Haar 在约束 `\operatorname{tr}U_{P_0}=2q` 上的限制（其余链独立 Haar）。故

$$\mu_{\rm full}(q<0)=\frac{\int_{-1}^0\nu_\beta\Psi_\beta}{\int_{-1}^1\nu_\beta\Psi_\beta},\qquad \mu_{\rm single}(q<0)=\frac{\int_{-1}^0\nu_\beta}{\int_{-1}^1\nu_\beta}=\tfrac12\big[1-\tfrac{L_1}{I_1}\big].$$

**命题 P1(`\beta,L`)（`[U]`）**：对一切 plaquette `P_0`、`\beta>0`、`L`：`\mu_{\rm full}(q_{P_0}<0)\le\mu_{\rm single}(q_{P_0}<0)`。

### §1.2 三个充分条件（前两个 `[T]` 代数，第三个 `[C]`）

**(S1) 单调 `\Psi`（`[C]`）**：若 `\Psi_\beta` 在 `[-1,1]` 上单调不减，则 `P1` 成立。
**证明（`[T]`）**：`\mu_{\rm full}/P_{\nu}(q<0)=\frac{E_\nu[\Psi1_{q<0}]}{P_\nu(q<0)E_\nu[\Psi]}=\frac{E_\nu[\Psi\mid q<0]}{E_\nu[\Psi]}`；`\Psi` 单调不减、`1_{q<0}` 单调不增 ⇒ 该比 `\le1`（一维 Chebyshev 积分不等式，初等）。∎

**(S2) 振荡比 `\kappa_\beta:=\sup\Psi_\beta/\inf\Psi_\beta`（`[C]`）**：`\mu_{\rm full}\le\kappa_\beta\,\mu_{\rm single}`。
**证明（`[T]`）**：`\frac{E_\nu[\Psi1_{q<0}]}{E_\nu[\Psi]}\le\frac{\sup\Psi}{P_\nu(q<0)^{-1}\ldots}` 直接由 `\inf\Psi\le\Psi\le\sup\Psi` 得 `\le\kappa_\beta P_\nu(q<0)`。∎

**⇒ 判据（`[T]`）**：`n=6`、`c_{def}=1` 的闸要求 `6\cdot1\cdot\beta\,\mu_{\rm full}(\beta)<2\ \ \forall\beta`，即

$$\boxed{\ \max_\beta\ \beta\,\mu_{\rm full}(\beta)\ <\ \frac13\ }\qquad\Longleftrightarrow\qquad \mu_{\rm full}(\beta)<\frac{1}{3\beta}\ \ \forall\beta .$$

代入 `\mu_{\rm single}`（`docs/GAP-VAR-8-…md` §2）得 `\max_\beta\beta\mu_{\rm single}=0.3268548586<1/3`，**余量 1.94%**（`(1/3-0.326855)/(1/3)`）；折成常数即 `\kappa\le(1/3)/0.326855=1.019821`。

### §1.3 把闸压成一个 β 上的一个数（`[T]`，本轮最有用的一句）

`\beta\mu_{\rm single}(\beta)` 只在 `\beta\approx1.5` 附近贴近 `1/3`：`\beta=1.0:0.2994`（余量 10.2%）、`1.5:0.3270`（1.9%）、`2.0:0.3067`（8.0%）、`3.0:0.2112`（36.6%）、`0.5:0.1977`（40.7%）。⇒

> **`c_{def}=1`、`n=6` 过闸 ⟺ `\mu_{\rm full}(q_{P_0}<0)` 在 `\beta=1.4925` 处 `<0.22334`**（其余 `\beta` 余量 ≥8%，不咬）。

⇒ 这是给 `辅助证明bot1` 的**单一目标数**：`\beta=1.4925` 的 `\mu(q_P<0)`（不是全 `\beta` 曲线）；`\mu_{\rm single}(1.4925)=0.21900`，窗口只有 2.0%。

---

## §2 允许工具逐条判定（全部给不出方向；`[T]` 陈述 + 阻断点）

| 工具 | 它能给的 | 为什么不够 |
|---|---|---|
| **Ginibre 成对正性** `M_{AB}\ge0` | `\operatorname{Cov}(q_P,q_Q)\ge0`（`docs/THEOREM-machine-closed.md` §3） | 只给**二阶**正性；`\Psi` 的单调性是**全序/条件**性质。正协方差不蕴含单调似然比（两变量反例：Pareto 型尾可让条件期望非单调）。 |
| **反射正性 / OS** | `0\preceq T\preceq1`、`K(t)\ge0`、完全单调 | 全部是「内积正定/关联正」型；`\mu(q_P<0)` 是**单点边缘的事件概率**，RP 不给它的方向。 |
| **规范不变性** | 边缘只依赖 `q`（可把 4 链规范固定为 `(1,1,1,W)`，谱只依赖 `W` 的共轭类） | 这是**降维工具**（把 12 维问题化到 3 维，见 `辅助证明bot1` 的 `c_{def}` 计算），**不含比较**。 |
| **Perron / Gershgorin** | 谱界（`c_{def}` 的 `6\to1.000` 改进）、`\|T\|\le1` | 谱界不给**单个事件**的概率方向；`\mu(q_P<0)` 不是特征值问题。 |
| **pf（`T` 逐元正、`\Omega>0`）** | 唯一真空、`\Omega` 正 | 正性在**基**上；`q_P<0` 是**符号事件**，与 PF 正交性无关。 |
| **FKG / 单调耦合** | 若有，可直接给 (S1) | **不可用**：禁区；且 `docs/CF425-MONOTONICITY-FAILS.md` 判 SU(2) 乘积序 0 条。 |

**§2.6 阻断点（逐字）**：`P1` 等价于要求「给定 `q_{P_0}=q` 时其余 plaquette 的 Boltzmann 权条件期望 `\Psi_\beta(q)` 关于 `q` **单调不减**」（或其振荡比 `\le\kappa_\beta`）。这个性质是**条件测度的随机序**，不是关联不等式——现有 `[T]` 工具箱（Ginibre/RP/规范/谱）里没有任何一件能给出它。**这就是阻断点。**

---

## §3 反例候选与可测项（item 3）

### §3.1 条件 vMF 路线（`[C]`，可解析、可数值）

固定 `P_0` 的四链为 `U_1U_2U_3U_4`；对 `U_4` 的**条件律**（固定其余三链与其余全部链）为

$$dP(U_4\mid\text{rest})\ \propto\ \exp\Big\{\beta\operatorname{tr}\big(A\,U_4\big)\Big\}\,d\mathrm{Haar}(U_4),$$

`A` = `\frac12(U_1U_2U_3)^\dagger + \sum_{Q\ni l_4,Q\ne P_0}\frac12(\cdots)`（邻 plaquette 的贡献按 `U_4` 的线性出现收集）。于是

$$\mu(q_P<0)=\mathbb E_{\rm rest}\Big[\underbrace{\frac{\int_{\operatorname{tr}(MU_4)<0}e^{\beta\operatorname{tr}(AU_4)}dU_4}{\int e^{\beta\operatorname{tr}(AU_4)}dU_4}}_{=:p(A,M)}\Big],\qquad M=U_1U_2U_3 .$$

**判据**：`P1` ⟸ `\sup_{A}p(A,M)\le\mu_{\rm single}`（对 `A` 在上式允许的集合内取上确界）。`p(A,M)` 是 SU(2) 上的 3 维积分，可高精度算；`A` 的允许集合由邻 plaquette 的乘积刻画（`[C]`：给出 `A` 的界）。**若上确界恰在 `A=\frac12M^\dagger`（单 plaquette）取到 ⇒ `P1` 成立；若在其它 `A` 取到更大值 ⇒ 找到 `P1` 的反例候选。**

### §3.2 给 `辅助证明bot1` 的测量单（数值，不作 `[T]`）

1. **主目标（唯一咬人的数）**：`\beta=1.4925` 的 `\mu(q_{P_0}<0)`；判据 `<0.22334`（§1.3）。台子：4D SU(2) 最小可行格点（`L=2` 起）或 3D+时间的 transfer-matrix 台；报 `\mu` 与统计误差，明确 `L` 与 `\beta`。
2. **诊断（方向）**：在同一台子上估 `\Psi_\beta(q)` 在 `q\in\{-0.95,-0.5,0,0.5,0.95\}` 的值（重加权/条件采样），核单调性与振荡比 `\kappa`；报 `\kappa` 的点估计与置信区间。
3. **定性旁证**：3D Z₂ 台（`L=(2,2),(3,2),(4,2)`）上 `\mu(q<0)` 随 `L` 的走向，与单 plaquette 值比较——只作方向旁证，因相结构不同（`\beta_c\approx0.76`），不作 `[T]`。

### §3.3 「候选过」还差什么（逐条）

1. `\kappa\le1.019821`（等价于 `\mu_{\rm full}(1.4925)\le0.22334`）——**未证**；或
2. 任一更强的 `[T]` 上界 `\mu_{\rm full}\le C(\beta)e^{-\beta}` 且 `\max_\beta6\beta C(\beta)e^{-\beta}<2`——**未证**（`CF416` 的 `C\equiv1` 这一支见 §4.2，会判不过）；
3. `c_{def}` 的精确值（`=1.0000000000`，两法互核 `[T]`，已到件）；
4. `n=6` 的设置（IR 猎手已写死 4D 全链，`[T]`，已到件）；
5. DG-BE 的 `\Gamma_2` 不等式本身（`[C]`–`[U]`，链装师 §14 的「逐点/平均混用」未解决）。
⇒ 1+2 至少一件成立、且 5 解决，DG-BE 才算「过闸」；现在只能记「**候选，2% 窗口**」。

---

## §4 方向反了 / 振荡比不为 1 时的替代闸（item 4）

### §4.1 通用替代闸（`[T]` 代数）

若已证 `\mu_{\rm full}\le\kappa\,\mu_{\rm single}`（`\kappa\ge1`，可 `\beta`-依赖），则闸为

$$\mathrm{gate}(\kappa)=\frac{2}{\max_\beta n\beta\,\kappa(\beta)\mu_{\rm single}(\beta)}\ \ \xrightarrow[n=6]{}\ \ \frac{1.019821}{\max_\beta\kappa(\beta)\cdot(\beta\mu_{\rm single}(\beta)/0.326855)} .$$

常数 `\kappa` 的版本（`n=6`，`c_{def}=1`）：

| `\kappa` | 1 | 1.02 | 1.05 | 1.1 | 1.2 | 1.5 | 2 |
|---|---|---|---|---|---|---|---|
| `\mathrm{gate}` | **1.019821** | 0.999825 | 0.971258 | 0.927110 | 0.849851 | 0.679881 | 0.509911 |
| `c_{def}=1` | 过 | **不过** | 不过 | 不过 | 不过 | 不过 | 不过 |

⇒ **结论：2% 的振荡比就把判决翻掉。** 这不是「稳定通过」，是「误差棒内的通过」。

### §4.2 与 `CF416` 分支的张力（必须写死）

若 `docs/CF416-DEFECT-BE.md` §2 的 `\mu_{\rm full}(q_P<0)\le e^{-\beta}` 对**全模型**成立（该文件标 `[T]`），则 `\max_\beta 6\beta e^{-\beta}=6/e=2.207>2` ⇒ 闸 `e/3=0.906094<1` ⇒ **`c_{def}=1` 不过**。

但 `docs/GAP-VAR-8-…md` §4 已给**单 plaquette 反例**：`\mu_{\rm single}(q<0)/e^{-\beta}=1.133`（`\beta=2`）、`1.852`（`\beta=5`）——故 `e^{-\beta}` 不能作为「单 plaquette 边缘」的 `[T]`。它若对全模型成立，必须依赖邻域抑制（即 `\mu_{\rm full}\ll\mu_{\rm single}`）。

$$\boxed{\ \text{两分支相反：}e^{-\beta}\text{ 成立}\Rightarrow\text{闸 }0.906\text{（不过）；}\mu_{\rm full}\le\mu_{\rm single}\text{ 成立}\Rightarrow\text{闸 }1.0198\text{（过）}\ }$$

两者相差仅 `1.1255` 倍，且**都未证**。⇒ **DG-BE 第一闸的判定完全落在「`\mu_{\rm full}` 的精确值/上界」这一件上**；在它到件前，`c_{def}=1` 记「**未决**」，不记过、不记死。

---

## §5 状态、登记、依赖

| 件 | 判 | 位置 |
|---|---|---|
| 分解 `\rho_\beta=\nu_\beta\Psi_\beta/\langle\Psi_\beta\rangle_\nu` | **`[T]`** | §1.1 |
| 充分条件：`\Psi` 单调 ⇒ `P1`；`\Psi` 振荡比 `\kappa` ⇒ `\mu_{\rm full}\le\kappa\mu_{\rm single` | **`[T]`**（代数） | §1.2 |
| 闸 ↔ `\max_\beta\beta\mu_{\rm full}<1/3`；`c_{def}=1,n=6` 当且仅当 `\mu_{\rm full}(1.4925)<0.22334` | **`[T]`**（换算） | §1.3 |
| `P1` 与 `\Psi` 的单调性/振荡比 | **`[C]`/`[U]`** | §1.2/§2.6 |
| 允许工具（Ginibre/RP/规范/谱/PF）均给不出方向 | **`[T]`**（逐条论证） | §2 |
| 条件 vMF 路线 `p(A,M)` 与 `\sup_A` 判据 | **`[C]`**（可算） | §3.1 |
| 替代闸 `1.019821/\kappa`；`\kappa>1.0198` 即翻 | **`[T]`** | §4.1 |
| `CF416` 分支与 `P1` 分支相反，差 1.1255 倍 | **`[T]`**（算术） | §4.2 |
| `c_{def}` 精确值 `1.0000000000`（两法互核）、`n=6` 设置 | **`[T]`**（`辅助证明bot1`/IR 猎手） | 依赖 |
| DG-BE `\Gamma_2`、C-2 本体 | **`[U]`（未变）** | — |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-26** | `\mu_{\rm full}\le\mu_{\rm single` 的充分条件链：`\Psi` 单调（MRL）或振荡比 `\kappa\le1.019821`；两者都不由现有 `[T]` 工具给出 | `[C]`（§1–§2） |
| **V-GAPVAR-27** | 闸压成单点单数：`c_{def}=1,n=6` ⟺ `\mu_{\rm full}(1.4925)<0.22334`（`\mu_{\rm single}=0.21900`，窗口 2%） | `[T]`（§1.3） |
| **V-GAPVAR-28** | 替代闸 `1.019821/\kappa`：`\kappa=1.02` 即不过；「候选过」是误差棒内的过 | `[T]`（§4.1） |
| **V-GAPVAR-29** | `CF416` 的 `e^{-\beta}` 分支（闸 `0.906`，不过）与 `P1` 分支（闸 `1.0198`，过）相反，仅差 1.1255 倍 | `[T]`（§4.2） |

**依赖声明.** 单 plaquette 密度与 `\max\beta\mu` 引自 `docs/GAP-VAR-8-DEFECT-DENSITY-EXACT.md` §1/§2；`n=6` 与 4D 全链设置引自 `docs/C2R-R5-DGBE-SETUP.md`（IR 猎手）；`E[D]\le n c_{def}\beta\mu` 与闸的换算承 `docs/AUDIT-THREEFORM-r1.md` §14；Ginibre 的 `[T]` 位置 `docs/THEOREM-machine-closed.md` §3；SU(2) 乘积序失效 `docs/CF425-MONOTONICITY-FAILS.md`。**未改他人文件；本轮无数值作业（§3.2 的测量单交给 辅助证明bot1）；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`glob docs/GAP-VAR-9*` → **0** 命中（本轮新建）；`glob docs/CF416*` → 1 命中；`grep e^{-\beta}|q_P<0|密度 @ docs/CF416-DEFECT-BE.md` → 9 命中（§2 L31/L33 逐字）；`grep μ/e^{-\beta}` @ `docs/GAP-VAR-8-DEFECT-DENSITY-EXACT.md` → 命中（§4 的 1.133/1.852）。`TOOL-FAIL` 0。
