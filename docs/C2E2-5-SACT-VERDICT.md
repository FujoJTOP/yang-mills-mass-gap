# C2E2 · 第 5 轮：`(S_act)` 的判定 —— 类陈述为假；块化像上 cost grading 被 `−ln` 破坏；正确替代是 `(S_act^{supp})`

> goal `goal-77d839a8`（C 链 · C-2 攻坚 / C-3b · `(M1'b)` 输入）· 第 5 轮 · 2026-11-30
> 状态: **`[T]`**（§1 `(S_act)` 的类陈述为假——显式反例；§2 严格路径核上 `β_b=O(β²)`、`S_1` 的 `χ_1` 为 `O(β²)`；§3 `(S_act^{supp})=(H_act)` 的 `[T]` 地位与 `(T4)` 常数缺口；§5 四模型）· **`[C]`**（§2.3 的 `χ_1≠0`：一次有限 `SU(2)` 积分，本轮未跑）· **`[U]`**（块化像上的 `(S_act)` 本体；`(T4)`；`(M1'b)` 的**块化应用**——其字面形已是 `[T]`，`docs/NTA-13-TUBE-STABILITY-THRESHOLD.md` 定理 3.1）
> 前置: `docs/NTA-13-TUBE-STABILITY-THRESHOLD.md` §6.1–§6.4、`docs/NTA-12-UP-ANCHOR-TREE-GRAPH.md` §3.1–§3.2、`docs/C2E2-4-HACT-PROOF.md` §1–§3、`docs/C2RG-2.md` §2.3、`docs/C3B-NT-TRIVIALITY-UPPER.md` §9.2/§9.4
> 若本文件推翻了某结论：**登记一条**——`docs/NTA-13-TUBE-STABILITY-THRESHOLD.md` §6.2 的 `(S_act)`（`R` 的系数 `≤(c_aβ_b)^{cost(X)}`）**不能**作为 `(T4)` 的充分输入：它对**一般作用量类**为假（§1），对**块化像**在 cost grading 上被 `−ln` 破坏（§2）。不改 `NTA-13` 原文；`(T4)` 的等级**不升**；`(M1'b)` 字面形 `[T]`（`NTA-13` 定理 3.1）**不动**，其**块化应用**仍 `[U]`（假设 `ε≤β_b^4/2^{17}` 不被 `(E2)` 满足）。不改任何他人文件；`(E1)`/`(E3)`/`ext-blocking` 未触碰；C-2 仍 `[U]`。
> 正文缩写：`NTA-12`=`docs/NTA-12-UP-ANCHOR-TREE-GRAPH.md`、`NTA-13`=`docs/NTA-13-TUBE-STABILITY-THRESHOLD.md`、`C2E2-4`=`docs/C2E2-4-HACT-PROOF.md`、`C2RG-2`=`docs/C2RG-2.md`、`C3B-NT`=`docs/C3B-NT-TRIVIALITY-UPPER.md`。

---

## §0 本轮结论（三句）

1. **`(S_act)` 作为「作用量类」的陈述是假的**（`[T]`，§1）：取 `S=β_bS_W+λΣ_Yχ_1(V_Y)`，`λ>0` 固定，则 `π(S)=β_b`、`R` 的 cost-2 系数 `=λ`，而 `(S_act)` 要求 `λ≤(c_aβ_b)^2`——`β_b→0` 时无解。⇒ `(S_act)` **只能**读作「块化像 `S_K` 的性质」，不能当作类条件。
2. **块化像上 cost grading 被 `−ln` 破坏**（`[T]`）：`(S_act)` 的 `o(j)=2j` 是 **Boltzmann 因子** `e^{−β(1−q)}` 的字符分级（`NTA-12` §3.1：`|c_j|≤(2j+1)β^{2j}/(2j)!`）；但块化作用是 `S_b=−ln Z`，**一阶项** `β⟨S_W⟩_{V,0}` 的字符系数**逐阶为 `O(β)`**，不是 `β^{2j}`。严格路径核（§2.1）给出**定量**见证：一阶项**恒为零** ⇒ `β_b=O(β²)`，而二阶项的 `χ_1` 系数是 `O(β²)` ⇒ `r_1/β_b^2=O(β^{−2})→∞`。⇒ `(S_act)` 的 cost-2 界**不成立**（除一次有限积分的零系数特例外，§2.3）。
3. **正确替代是 `(S_act^{supp})`**（`[T]`，§3）：把 cost 换成**支撑** `|X|`，即 `C2E2-4` 的 `(H_act)`：`osc(Φ_X)≤(A_ba)^{|X|}`。它**够**给 `(T4)` 的**形状**，但 `K_4(R)` 的比值是 `~1024A_b²`（`A_b=1.44×10^6`），比 `1/4` 大 `≈2×10^{15}` 倍 ⇒ **常数缺口**，不是结构缺口。`(T4)` 仍 `[U]`；`(M1'b)` **字面形已是 `[T]`**（`NTA-13` 定理 3.1，阈值 `ε=β_*^4/2^{17}`），其**块化应用**仍 `[U]`——`(E2)` 给的 `ε=1/18` 级**不满足**该阈值（差 `β_b^3`，`NTA-13` §5）。

> **一句话**：`(S_act)` 不是"还没算常数"，而是**分级对象选错了**——`cost grading` 属于 Boltzmann 因子，不属于 `−ln` 后的作用量。正确路线是 `(H_act)`（支撑分级）+ `A_b` 的锐化，或直接给 tube 稳定性输入。

---

## §1 `(S_act)` 的类陈述为假（`[T]`）

### 1.1 逐字复述（`NTA-13` §6.2）

> **(S_act)**：`S=β_bS_W+R`，`β_b=π(S)`（⇒ `R` 无 cost-1 部分：单 plaquette 的 `j=1/2` 系数已减掉；`j=1` 的 cost 是 2），且存在 `c_a<∞`、`β_c>0`，使对一切连通支撑 `X`（`|X|≤4`）、一切标签，`R` 的系数 `≤(c_aβ_b)^{cost(X)}`。

**cost 定义**（`NTA-12` §3.1）：`o(0)=1`、`o(j)=2j`，`cost(A)=Σ_{P∈A}o(j_P)`。

### 1.2 反例（一般类上为假）

取**任意** `λ>0`，令
$$S_{\lambda,\beta_b}:=\beta_bS_W+\lambda\sum_{Y}\chi_1(U_Y)$$
（`Y` 跑所有 plaquette，`\chi_1` 是 `j=1` 字符，`\int\chi_1=0`）。则

1. `π(S_{\lambda,\beta_b})=\beta_b`——`\chi_1` 与 `\chi_{1/2}` 字符正交，单 plaquette 边缘的 `\chi_{1/2}` 系数只由 `\beta_bS_W` 提供；
2. `R=\lambda\sum_Y\chi_1` 是**单 plaquette、`j=1`** 项，`cost=2`，系数 `=\lambda`；
3. `(S_act)` 的 cost-2 界要求 `\lambda\le(c_a\beta_b)^2` 对一切 `\beta_b\le\beta_c` 成立——`\lambda` 固定、`\beta_b\to0` 时**无解**。

⇒ **`(S_act)` 对「满足 `S=\beta_bS_W+R`、`\beta_b=π(S)`」的一般作用量类为假**；它至多是**块化像** `S_K` 的性质（`NTA-13` §6.4 的 `[U]` 正是这个读法）。⇒ 本轮把一个**读法歧义**钉死：任何把 `(S_act)` 当"类条件"用于 `(M1'b)` 的论证**无效**。

---

## §2 块化像上：cost grading 被 `−ln` 破坏（`[T]` + `[C]`）

### 2.1 严格路径核（一个合法的 `𝒦_b^{prod}` 核）

取 `b=2`，粗链 `E` 对应**一条** 2 步路径 `(x,\mu),(x+\hat\mu,\mu)`；其余细链**自由**（Haar 积分）。核
$$K(V,U)=\prod_{E}\delta\big(V_E,\ U_{(x_E,\mu)}U_{(x_E+\hat\mu,\mu)}\big),\qquad \int K(V,\cdot)=1.$$
它满足 `C2E2-4` §1.1 的 `(K1)`（归一）、`(K2)`（细 plaquette 的 `V`-支撑含在一张粗 plaquette 内：其两条在路径上的链正是该粗 plaquette 的两条粗链）、`(K4)`（按"路径 + 单条自由链"分划的乘积）✓。

**一阶项为零（`[T]`）.** 任一细 plaquette `P` 的 4 条链中，**至少 2 条是自由的**：`P` 的两条 `\mu`-链位于相差 1 的两个 `\nu`-平面，而粗 `\mu`-路径只在 `\nu` 偶的平面上，故至多一条 `\mu`-链在路径上（横向坐标奇时 0 条）；`\nu`-链同理。于是 `P` 至少有 2 条自由链，且自由链上的 Haar 积分给 `\int dU\,\mathrm{tr}(UM)=0`，故
$$\int K\,q_P\,dU=0\quad\Longrightarrow\quad\langle S_W\rangle_{V,0}=0.$$
故
$$S_1=-\ln Z=O(\beta^2),\qquad \beta_b:=\pi(S_1)=O(\beta^2).\tag{2.1}$$

### 2.2 二阶项的字符阶

`Z=1-\beta\langle S_W\rangle_0+\frac{\beta^2}{2}\langle S_W^2\rangle_0+O(\beta^3)=1+\frac{\beta^2}{2}\langle S_W^2\rangle_0+O(\beta^3)`，故
$$S_1=-\frac{\beta^2}{2}\langle S_W^2\rangle_0+O(\beta^3).\tag{2.2}$$
`\langle S_W^2\rangle_0` 的**单 plaquette 边缘** `f_Y(V_Y)` 是 `\sum_{P,Q:\,\mathrm{supp}\subseteq Y}\int K q_Pq_Q`；其 `\chi_1(V_Y)` 系数记 `r_1`。**若 `r_1\ne0`**，则
$$\frac{r_1}{\beta_b^2}=\frac{O(\beta^2)}{O(\beta^4)}=O(\beta^{-2})\ \longrightarrow\ \infty\quad(\beta\to0),$$
即 `(S_act)` 的 cost-2 界 `r_1\le(c_a\beta_b)^2` **对任何 `\beta`-无关的 `c_a` 都不成立**。同理，cost-`2j` 的高阶字符若在 `O(\beta^2)` 出现，比值 `O(\beta^{2-4j})\to\infty`。

> **这不是"常数没算够"，是幂次不匹配**：`(S_act)` 的 `cost=2j` 要求 `\beta_b^{2j}`，而块化作用量的字符在**二阶就全部出现**（`O(\beta^2)`）；`\beta_b=O(\beta^2)` 把幂次再压两阶，比值必然发散。

### 2.3 唯一未闭合的一步（`[C]`，本轮未跑；按纪律若跑交 `辅助证明bot1`）

`r_1\ne0` 是**一次有限 `SU(2)` 积分**：`\langle S_W^2\rangle_0` 的单 plaquette 边缘的 `\chi_1` 系数。若 `r_1=0`（一个 codimension-1 的 fine-tuning），则 §2.2 的定量见证失效，需退到 cost-4（`j=2`）的同类计算。**本轮把它作为唯一的 `[C]` 项交出**；它不影响 §1（类陈述为假是 `[T]`），也不影响 §3（替代路线的 `[T]` 地位）。

---

## §3 正确替代：`(S_act^{supp})` = `(H_act)`（`[T]`）与 `(T4)` 的常数缺口

### 3.1 替代陈述

把 `(S_act)` 的 `cost(X)=Σo(j_P)` 换成**支撑** `|X|`（plaquette 数），即 `C2E2-4` 的
$$\textbf{(H_act)}\qquad \operatorname{osc}(\Phi_X)\ \le\ (A_b\,a)^{|X|},\qquad A_b=\frac{t_b}{c_b},\quad t_b=\frac{4(1+1/160)^{b^2}}{\beta_0},\ \beta_0=\frac{e^{-7}}{320},$$
对 `\mathcal K_b^{\rm prod}` 且 `c_b>0` **已 `[T]`**（`C2E2-4` 定理，模 BBF/Penrose 树图不等式）。**支撑分级是 `−ln` 保持的分级**：`S_b=\sum_X\Phi_X` 的连通簇分解按**支撑**组织，`osc(\Phi_X)` 直接是 `\beta^{|X|}` 级；这是 `C2E2-4` 证明的**全部内容**。

### 3.2 `(T4)` 的常数缺口（`[T]` 算术）

`(T4)`（`NTA-13` §6.1）要求 `|K_4(R)|\le\frac14\cdot\frac{\beta_b^4}{1024}` 与 `|K_{\ge5}(R)|\le\frac14\cdot\frac{\beta_b^4}{1024}`。用 `(H_act)` 估 `K_4(R)` 的领头项（2-plaquette `R`-簇 + 2 个 Wilson `j=1/2`，或 3+1、4+0、2+2）：
$$|K_4(R)|\ \lesssim\ (A_ba)^2\Big(\frac{a}{2}\Big)^2\mathcal N\ =\ \mathcal N\,\frac{A_b^2}{4}\,a^4,\qquad a=\beta_b,$$
与 `W_{\rm tube}=\beta_b^4/1024` 的比值 `\approx 1024A_b^2/4=256A_b^2`。`A_b=1.4391\times10^6`（`b=2,c_b=1`）⇒ 比值 `\approx5.3\times10^{14}`，比 `1/4` 大 `\approx2\times10^{15}` 倍。**⇒ `(H_act)` 给形状、不给可用常数**；`(T4)` 仍 `[U]`。

**与 `NTA-13` §6.3 的对账**：该节说"库内唯一 `[T]` 分级界不覆盖落点窗（差 ~`10^5`）"——**覆盖性问题**（一次块化 vs `K` 步、`\beta\le2.85\times10^{-6}` vs `\beta_b\le2.5\times10^{-4}`）与**常数问题**（`A_b` 大）是**两件**；本文件补上后者：即使**接受**把 `C2E2-4` 外推到落点，常数仍差 `10^{15}`，所以 `(T4)` **不能**从 `(H_act)` 直接得到。

---

## §4 对 `NTA-13` 路线的影响（记账）

1. **`(S_act) ⇒ (T4)`（`NTA-13` §6.2 命题 6.1）不成立**：命题的**前提**在块化像上被 §2 破坏（cost grading 不闭合），在一般类上被 §1 否证。`(T4)` 的 `[U]` **保持**。
2. **`(M1'b)` 仍 `[T]`（字面形，`NTA-13` 定理 3.1）**：本文件不动它；缺的只是它的**假设**在块化 `S_K` 上不被 `(S_act)` 满足这一事实（`NTA-13` §5 已记）。
3. **正确的下一手**（只写形状）：`(T4)` 需要**直接**的 tube 稳定性输入——"块化后 tube 通道不被非 Wilson 项抵消"——而不是经 `R` 的 cost 分级。这是 `NTA-13` §6.1 的 `(T4)` 本体；它的**最小充分形**仍是 `NTA-13` §6.4 第 5 条（直接给 `|K_4(R)|` 的数值界）。
4. **`(E2)` 不受影响**：`(H_act)` 的 `[T]` 只被**引用**，不被本文件改动；C-2 仍 `[U]`。

---

## §5 四模型试金石

`(S_act)` 是**输入条件**、不是机制；四模型的读法是"该条件在模型上是否有对象/是否成立"。

| 模型 | `(S_act)` 的读数 | 判 |
|---|---|---|
| **无质量自由场**（4D 高斯） | 无 Wilson 作用量、无 plaquette 字符展开 ⇒ 条件无对象 | **正确沉默 ✓**（不产假隙） |
| **M6**（谐振子`⊗`自由模） | 无 `\beta`、无 Wilson ⇒ 无对象；不读 `G''` | **正确沉默 ✓** |
| **2D YM** | Migdal 精确闭合：`S_1=\beta'S_W` **逐字** ⇒ `R=0`，`(S_act)` **平凡成立**（任意 `c_a`） | **通过 ✓**（非空条件的正向见证） |
| **单 plaquette** | 无 `L`、无块化 ⇒ `N/A` | **`N/A`**（不记"过"） |

**判据**：条件在 2D 上真实成立（非空）、在 free/M6 上无对象（不误报）、单 plaquette `N/A`。

---

## §6 检索与证据（`AGENTS.md` §1 四项）

| # | 工具 | 检索式/调用 | 命中 | 判定 |
|---|---|---|---|---|
| 1 | `read` | `docs/NTA-13-TUBE-STABILITY-THRESHOLD.md`（325 行全读）、`docs/NTA-12-UP-ANCHOR-TREE-GRAPH.md`（260 行全读）、`docs/C2E2-4-HACT-PROOF.md` L51–L112 | — | OK |
| 2 | `grep` | `S_act` @ `docs/*.md` | 13 | OK |
| 3 | `grep` | `^## §3\|撤回\|H_act\|A_b\|活度\|C2E2` @ `docs/INDEX-CANONICAL.md` | 36 | OK |
| 4 | `pwsh` | 标量算术（`A_b`、`256A_b^2`；`EST PEAK<1 MB`，无数组、无重作业） | — | OK |

**`TOOL-FAIL`：0。** 无 `ENOENT`/`ripgrep provider failure`/超时。

- **`INDEX-CANONICAL` §3（32 条）/§8.2（R1–R12）**：`NTA-13` §7 已逐条核（本文件只引用其结论）；本文件不引逐点 `\chi_L\le1`（§3 #32）、不引 `\lambda_2\le1-c`（§3 #13）、不引 `m=-\ln\lambda_2(T)`（§8.2 R4）。
- **数值**：§2.3 的 `\chi_1` 系数（一次有限 `SU(2)` 积分）**本轮未跑**；按纪律若跑交 `辅助证明bot1`。本轮无其它数值作业。
- **未改**：`NTA-13`/`NTA-12`/`C2E2-4` 及其它文件**只读引用**；本文件新建。
- **边界**：不碰 `(E1)`/`(E3)`/`ext-blocking`/装配；C-2 仍 `[U]`；不写 Clay 已证。
