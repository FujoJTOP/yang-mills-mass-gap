# 构造性场论 · C3B-UM-OBJECT-A-r1：`(UM-ii)` 的维数 1 规范场 `A` —— 精确句、两步缺口、I8 识别步

> goal `YM-4D-SU2-C-CHAIN`（组 "YM-4D-SU(2) 攻关" 总目标；无数字 goal-id）· 第 11 轮（C-3b 第 10 轮）· 2026-11-29
> 状态: **[T]**（§1 精确句、§2 自由场界复用、§3 的代数、§5 的 `M\sim a^{-1}` 判定）+ **[C]**（`Z_3` 的角色）+ **[U]**（相互作用协方差界、逆 curl + 大场截断、I8 识别步）
> 前置: `C3B-UM-I-III-r2.md` §1.3/§2.2、`C3B-GD-EXPONENTIAL-MOMENT.md`（r8）§1–§5、`C3B-RENORMALIZED-VARIANCE.md`、`C3B-RP-OS-ALGEBRA.md`、`C3B-R1-CONTINUUM-LIMIT-REDUCTION.md` §2/§7
> 定位: 按 **裁定 V-C3B-7** 把 `(UM-ii)` 的场换成维数 1 规范场；`trF^2`/构造 (B) 只作 OS/RP 观测。**`q_a/K_ct` 路线作废，不再使用。** 不声称 `(UM)`/C-3b `[T]`。

---

## §0 结论（五句）

**`[T]` ① 精确句（§1）。** `(UM-ii)` 的场是**归一化**的维数 1 势 `\Phi_a:=(1/g(a))\,(1/a)\log U`（`g^2=4/\beta(a)`；轴向规范固定），范数 `H^{-1-\epsilon}_{\rm loc}`、`p=1+\epsilon`：
$$\forall n\ge1\ \exists C_n<\infty:\quad \forall a\le a_0\ \forall L\ge L(a),\quad \mathbb E_{\mu_{\beta(a),L}}\big[\|\Phi_a\|^n_{H^{-1-\epsilon}_{\rm loc}}\big]\ \le\ C_n .$$
`C_n` 与 `a,\beta,L` 无关；`L(a)=\lceil1/a\rceil` 显式；与靶句同量词。**注意**：brief 的 `A=(1/a)\log U` 是**未归一化**的势，其自由方差 `\sim g(a)^2\to0`、极限为零场；`(UM)` 必须用 `\Phi_a=A/g`（§1.1）。

**`[T]` ② 自由场界复用（§2）。** `\mathbb E|\Phi_a(f)|^2=\sum_k|\hat f|^2/\hat k^2\le C\|f\|^2_{H^{-1}}`（`\hat k^2\ge(4/\pi^2)k^2`），与 `a` 无关；`\Delta=1` ⇒ `p>1` ⇒ `p=1+\epsilon`。**这是 `[T]`，直接复用。**

**`[U]` ③ 相互作用的两步（§3）。** (i) 规范固定协方差界 `|\mathrm{Cov}(\Phi_\mu(x),\Phi_\nu(y))|\le C|x-y|^{-2}`（`a,\beta,L`-一致）；(ii) 由二次下界 + 逆 curl + 大场截断推出 (i)。**两步都 `[U]`；这是 `(UM-ii)` 的全部剩余缺口。**

**`[T]` ④ Bernstein 路线不通（§5）。** `|\Phi_a(f)|\le\pi a^{-1}g(a)^{-1}\int|f|` ⇒ `M\sim a^{-1}/\sqrt{\log(1/a)}\to\infty` ⇒ Bernstein 常数发散。**⇒ 不能走 `(GD)` 式的逐点界路线；必须走 (i) 的直接协方差界（Balaban 型 UV 矩界）。**

**`[U]` ⑤ I8 识别步（§4）。** `A` 的极限（胎紧/子列）与规范不变代数（Wilson 圈/`trF^2`）的极限是**两个对象**；识别步（同一子列、同一理论）单列 `[U]`。`(UM-iii)` 的 RP 只用规范不变代数（C-1），不用 `A` 的规范固定。

---

## §1 `(UM-ii)` 对 `A` 的精确句

### 1.1 场与归一化（`[T]`）

**`[T]`** 格点上 `U_\ell=e^{iaA_\ell^{\rm lat}}`、`A_\ell^{\rm lat}\in\mathfrak{su}(2)`、`A_\ell^{\rm lat}=(1/a)\log U_\ell`。**归一化场**：
$$\Phi_{a,\mu}(x):=\frac1{g(a)}\,A^{\rm lat}_{\mu}(x)=\frac{1}{a\,g(a)}\log U_\mu(x),\qquad g(a)^2=\frac4{\beta(a)} .$$
**理由**：`\Phi_a` 的自由协方差是 `(-\Delta)^{-1}`（`\sim1/k^2`），与 r2 §2.2 的自由场界匹配；未归一化的 `A^{\rm lat}` 的自由方差 `\sim g^2\to0`（极限为零场），不能作 `(UM)` 的场。

### 1.2 规范固定（`[T]`/`[C]`）

**`[T]`** 取**轴向规范**：把生成树上的链固定为 `1`（格点上无 Gribov 副本、逐链可定义）；其余链保留。
**`[C]`** 轴向规范**破坏**格点反射正性（固定是非局部的）——**这正是 I8 的理由**：`(UM-ii)` 的胎紧/极限用 `A`（可破坏 RP），`(UM-iii)` 的 RP 只用规范不变代数（Wilson 圈/`trF^2`，C-1）。**两者不混。**

### 1.3 靶句（G610）

**`[T]`（句法）**
$$\boxed{\ \forall n\ge1\ \exists C_n<\infty:\quad \forall a\in(0,a_0]\ \forall L\ge L(a):\quad \mathbb E_{\mu_{\beta(a),L}}\big[\|\Phi_a\|^n_{H^{-1-\epsilon}_{\rm loc}}\big]\ \le\ C_n\ }$$
`L(a)=\lceil1/a\rceil`；`C_n` 与 `a,\beta,L` 无关（可依赖 `n,\epsilon`）；`p=1+\epsilon` 固定。**与 `(U2)` 同量词，不混写 `\forall L`。**

### 1.4 `Z_3` 的角色（`[C]`）

**`[C]`** 自由场不需要 `Z_3`（涂抹后 `\mathbb E|\Phi_a(f)|^2` 已有限、`a`-一致）。相互作用情形允许一个乘性波函数重整化 `Z_3(a)=1+c\,g(a)^2\log(1/a)+O(g^4)`；它作用在 `\Phi_a` 上只贡献**对数幂**，可吸收进场的归一化与 `C_n`（同 `C3B-RENORMALIZED-COMPOSITE.md` §2 的论证），**不改 `p=1+\epsilon`、不改指数**。**`Z_3` 不进 `\beta(a)` 的定义（U1）。**

---

## §2 自由场界（`[T]`）

**`[T]` 命题.** 对自由 Gaussian 场 `\Phi_a`（协方差 `(-\Delta_a)^{-1}`）、`f\in C_c^\infty`：
$$\mathbb E\big[|\Phi_a(f)|^2\big]=\sum_k\frac{|\hat f(k)|^2}{\hat k^2}\ \le\ \int\frac{|\hat f|^2}{k^2}\,dk\ \le\ C\|f\|^2_{H^{-1}} .$$
**证明**：`\hat k^2=\frac4{a^2}\sum_\mu\sin^2\frac{k_\mu a}2\ge\frac{4}{\pi^2}k^2`（`\sin x\ge2x/\pi`，`x\in[0,\pi/2]`），逐模比较。**`p=1+\epsilon`：`\Delta=1` ⇒ `p>1`；`p=1+\epsilon` 满足。** `\blacksquare`

**`[T]` 高阶矩**：Gaussian ⇒ `\mathbb E[\|\Phi\|^n_{H^{-1-\epsilon}}]\le C^n n^{n/2}`（r2 §3.2 / GD §2）。

---

## §3 相互作用的两步（`[U]`）

### 3.1 第一步：协方差界

**`[U]` (Cov)**：
$$\big|\mathrm{Cov}_{\mu_{\beta(a),L}}\big(\Phi_{a,\mu}(x),\Phi_{a,\nu}(y)\big)\big|\ \le\ C\,|x-y|^{-2}\qquad\forall a\le a_0,\ L\ge L(a),\ x\ne y .$$
**`[T]` 为什么它足够**：由 (Cov) + Schur 检验，`\mathbb E|\Phi_a(f)|^2=\int\int f_\mu(x)f_\nu(y)\mathrm{Cov}_{\mu\nu}(x,y)\le C\int\int|f(x)||f(y)||x-y|^{-2}\le C'\|f\|^2_{H^{-1}}`；高阶矩由 Gaussian 型/超压缩（若 (Cov) 附带 Gaussian domination）或由 Nelson 型估计补齐（§3.3）。**`|x-y|^{-2}` 是量纲 1 场的自然短距幂；4D 中 `\int r^3r^{-2}dr` 在 `r\to0` 收敛 ⇒ 无 `trF^2` 的 `a^{-4}` 接触项。**

### 3.2 第二步：从作用量到 (Cov)

**`[U]` (Derive-Cov)**：由
1. **二次下界** `\beta S\ge(2\beta/\pi^2)\sum_P|\log U_P|^2`（`1-\frac12\mathrm{tr}U=2\sin^2(\theta/2)\ge2\theta^2/\pi^2`，`[T]`，r2 §2.3）；
2. **规范固定逆 curl**：轴向规范下 `\|A^{\rm lat}\|_{H^1}\le C\|F\|_{L^2}`（无零模；常数与 `a` 无关）；
3. **大场截断/拼接**：`\theta_P` 大时用 `e^{-\beta S}` 的指数小与有限邻域拼接（Wilson 作用量在 `\theta_P\to\pi` 非凸，`CF6` `[T]`）；
推出 (Cov)。**三步都未在库内逐字写出；这就是 `(UM-ii)` 的全部缺口。**

### 3.3 若 (Cov) 只对 Gaussian 型测度成立

**`[U]`** 需要 (Cov) 附带一条 Gaussian domination（对 `A` 的 `H^{-1}` 范数）：
$$\mathbb E\big[e^{\lambda\Phi_a(f)}\big]\le\exp\big(C\lambda^2\|f\|^2_{H^{-1}}\big),\qquad|\lambda|\le\lambda_0,$$
才能从二阶矩升到全阶矩。**对 `A` 这是 `(GD)` 的 `H^{-1}` 版本**（不是 `trF^2` 的 `H^{-4-\epsilon}` 版本）；**它与 (Cov) 是同一套 UV 稳定性的两个面，缺一不可。**

---

## §4 I8：两物分离与识别步（逐条 `[T]/[U]`）

**`[T]` I8-a（`A` 的胎紧）**：若 §1.3 的 `(UM-ii)` 成立，则 `A` 的有限维分布紧（有界二阶矩 + Prokhorov/对角线）⇒ 子列极限存在。**（条件于 `(UM-ii)`。）**
**`[T]` I8-b（规范不变代数的紧性）**：Wilson 圈/`trF^2` 有界 ⇒ 有限维分布紧；沿**同一子列**取极限（需与 I8-a 共用子列）。
**`[T]` I8-c（OS 正性）**：规范不变代数的极限由 C-1 的格点 RP + 弱收敛继承 OS1（`C3B-RP-OS-ALGEBRA.md` §3–§4）。**不用 `A` 的规范固定。**
**`[U]` I8-d（识别）**：`A` 的极限测度与规范不变代数的极限是**同一个理论**——即规范不变 Schwinger 函数沿 `A` 的子列收敛到同一族。**这是"识别步"，不是"同一场的矩"，单列 `[U]`。**
**`[U]` I8-e（规范固定无关性）**：`A` 的极限可能依赖轴向规范；物理（规范不变）极限须与规范选择无关。需证规范不变可观测量在 `A`-极限下的期望与规范固定无关。**单列 `[U]`。**

**`[T]` 逻辑关系**：`(UM-ii)`（`A`）+ I8-a ⇒ `A` 极限存在；I8-b,c ⇒ 规范不变代数极限 OS 正；I8-d,e ⇒ 两者是同一物理理论。**四步不能合并；`(UM-iii)` 只由 I8-c 承担，不由 `A` 承担。**

---

## §5 Bernstein 路线不通（`[T]`）

**`[T]`** `|\Phi_a(f)|=\big|\sum_P a^4f(x_P)\frac1{ag(a)}\log U_P\big|\le\frac{\pi}{g(a)}a^3\sum_P|f(x_P)|\le\frac{\pi}{g(a)}a^{-1}\int|f|(1+o(1))\sim a^{-1}g(a)^{-1}\to\infty`。
**⇒ `M\sim a^{-1}/\sqrt{\log(1/a)}`；Bernstein 常数 `(e^M-1-M)/M^2\to\infty`。** **⇒ 逐点界路线（`(GD)` 式）对 `A` 不通；必须走 §3.1 的 (Cov) 直接矩界。**（同 GD 文件 §3.2 的结论，但场换了、幂次从 `a^{-4}` 变为 `a^{-1}/g`。）

---

## §6 缺的那一步（精确形式）

**`[U]`** `(UM-ii)` 对 `A` 的全部剩余 = §3.1 的 (Cov) **加上** §3.3 的 Gaussian domination：
$$\boxed{\ \sup_{a\le a_0,\ L\ge L(a)}\ \sup_{x\ne y}|x-y|^{2}\,\big|\mathrm{Cov}(\Phi_{a,\mu}(x),\Phi_{a,\nu}(y))\big|\ \le\ C\ <\ \infty\ }$$
**与已知事实的冲突**：不冲突；缺的是 `CF6` 已判非凸后的 Gaussian domination/UV 稳定性（Balaban 型）。**注意量纲**：`A` 的 `\Delta=1` ⇒ `H^{-1-\epsilon}`、`p=1+\epsilon`；不是 `trF^2` 的 `H^{-4-\epsilon}`（V-C3B-13 只对 `trF^2` 成立）。

---

## §7 状态表

| 件 | 判 | 位置 |
|---|---|---|
| `\Phi_a=(1/(ag))\log U` 的归一化（未归一会给零场） | **`[T]`** | §1.1 |
| 轴向规范固定（破坏 RP，故 I8 分离） | **`[T]`/`[C]`** | §1.2 |
| `(UM-ii)` 精确句（`p=1+\epsilon`、`L(a)`、常数） | **`[T]`**（句法） | §1.3 |
| `Z_3` 只贡献对数幂、不改指数 | **`[C]`** | §1.4 |
| 自由场界复用 | **`[T]`** | §2 |
| (Cov) 协方差界 | **`[U]`** | §3.1 |
| 二次下界 + 逆 curl + 大场截断 ⇒ (Cov) | **`[U]`** | §3.2 |
| `H^{-1}` 版 Gaussian domination | **`[U]`** | §3.3 |
| I8-a/b/c | **`[T]`**（条件于 `(UM-ii)`/C-1） | §4 |
| I8-d/e（识别、规范无关性） | **`[U]`** | §4 |
| Bernstein 路线 | **`[T]` 不通** | §5 |
| **C-3b** | **`[U]`** | —— |

---

## §8 I2/I5 合规

**`[T]`** `(Cov)`、`Z_3`、`L(a)` 只依赖 `(a,\beta(a))`，不引 `m_L,t_1,\lambda_*`（I2）；`\beta(a)` 用 U1 的两圈式、不含隙量（I3）；不用 `e^{24\beta}`、区域/单点 Poincaré、矩型/求和规则、FKG/Chebyshev（I5）；**不再使用 `q_a/K_ct`**（裁定 V-C3B-7）；`(GD)` 未被当作已证输入；`trF^2` 的 `H^{-4-\epsilon}` 结果只作 OS 观测，不再作 `(UM-ii)` 的对象。

---

## §9 检索 / 工具记录（`AGENTS.md §1`）

| # | 工具 | 目标 / 检索式 | 状态 | 结果 |
|---|---|---|---|---|
| 1 | read | `docs/C3B-UM-I-III-r2.md` | **OK** | 155 行全读（§1.3 局部范数、§2.2 自由场界） |
| 2 | read | `docs/C3B-GD-EXPONENTIAL-MOMENT.md` | **OK** | 197 行全读（`\Delta` 规则、Bernstein、工具判定） |
| 3 | read | `docs/C3B-RENORMALIZED-VARIANCE.md` | **OK** | 134 行全读（`trF^2` 接触项作废的理由） |
| 4 | read | `docs/C3B-RP-OS-ALGEBRA.md` | **OK** | 151 行全读（构造 (B)、RP 两步） |
| 5 | read | `docs/C3B-R1-CONTINUUM-LIMIT-REDUCTION.md` | **OK** | 前 70 行（`(UM)`、B2-R、极限次序） |
| 6 | glob | `docs/C3B-*.md` | **OK** | 命中 **15**（含本文件与 `C3B-M3UP-RHO-NUMERICS.md`、`C3B-NT-TRIVIALITY-UPPER.md`、`C3B-M3-UP-STRONG-COUPLING-ANCHOR.md`） |
| 7 | 撤回台账 | `INDEX-CANONICAL.md` §3（#9/#13/#26/#27）、§8.2（R11）、§13（#1）逐条 | **OK** | **0** 条与本文件的 `A`-对象/I8 冲突 |

**`TOOL-FAIL`：0。** 本文件**无数值作业**（纯解析；未调用 辅助证明bot1）。**未改他人文件。**

---

## §10 一句话

**`[T]`**：`(UM-ii)` 对归一化维数 1 势 `\Phi_a=(1/(ag))\log U` 的精确句（`p=1+\epsilon`、`H^{-1-\epsilon}_{loc}`、`L(a)` 显式）；自由场界复用；Bernstein 路线不通。**`[U]`**：(Cov) 协方差界、逆 curl + 大场截断、`H^{-1}` 版 Gaussian domination、I8-d/e 识别步。**`trF^2` 只作 OS 观测，`q_a/K_ct` 作废。C-3b 仍 `[U]`。**

---

## §11（r11 追加）`(Cov)` 的三步推导、`H^{-1}`-GD 的条件、Bałaban 输入、幂次核对

### 11.1 第一步：二次下界（`[T]`）

**`[T]`** `1-\frac12\mathrm{tr}U=2\sin^2(\theta/2)\ge\frac{2}{\pi^2}\theta^2`（`\theta=|\log U|\in[0,\pi]`）⇒
$$\beta S\ \ge\ \frac{2\beta}{\pi^2}\sum_P|\log U_P|^2 .$$
**`[T]` 它控制的是 plaquette 角 `\theta_P`，不是链变量 `\log U_\ell`**；从 `\theta_P` 到 `\log U_\ell` 需要 §11.2 的逆 curl。**这是三步里唯一已证的一步。**

### 11.2 第二步：轴向规范逆 curl —— **全局版有 `L^2` 因子，必须局部化**（`[C]/[U]`）

**`[C]` 线性/全局版**：轴向规范把生成树链固定、去掉规范零模；但环面上 `d^*d` 的最低非零特征值 `\sim(2\pi/L)^2` ⇒ **全局逆 curl 的常数 `\sim L^2`**，与 `a` 无关但与 `L` 有关。**⇒ 直接对全环面用逆 curl 会给 `(Cov)` 一个 `L`-依赖常数，不可用于 `\forall L`。**

**`[U]` 局部版（正确形状）**：在边长 `O(1)` 的窗口（固定物理尺寸）上做轴向规范 + 局部离散 curl 不等式
$$\|A^{\rm lat}\|_{H^1(B_r)}\ \le\ C_r\,\|F\|_{L^2(B_{2r})}\qquad(C_r\ \text{与}\ a,L\ \text{无关}),$$
窗口外的 IR 部分**由 `H^{-1}` 核本身的自由核控制**（§12.0：`\|f\|^2_{H^{-1}}=c\int\!\!\int f(x)f(y)|x-y|^{-2}`），**不借 C-2**；点态界 `|\mathrm{Cov}|\le C|x-y|^{-2}` 直接给 `\mathbb E|\Phi(f)|^2\le C'\|f\|^2_{H^{-1}}`。**局部化的非线性（`\log` vs 线性 `dA`）与边界项是 `[U]` 的实质内容。**

### 11.3 第三步：大场截断/拼接（`[U]`）

**`[U]`** 把位形空间分成**小场区**（所有 `|\log U_P|\le\varepsilon`）与**大场区**（某个 `|\log U_P|>\varepsilon`）：
- 小场区：`\log U_P` 与线性 curl 的差 `O(\varepsilon^2)`，二次下界 + §11.2 给 `(Cov)`；
- 大场区：`e^{-\beta S}` 在每个大 plaquette 上给 `e^{-c\beta\varepsilon^2}`，但**plaquette 数 `\sim L^4/a^4`** ⇒ 直接求和给体积因子；需**局部拼接**（每个大场团簇独立处理、边界条件用 `(Cov)` 递归），即 Bałaban 型大场/小场分解。
**Wilson 作用量在 `\theta_P\to\pi` 非凸（`CF6` `[T]`）⇒ Brascamp–Lieb 不能直接用于大场区；这正是第三步的难点。**

### 11.4 `H^{-1}` 版 Gaussian domination：精确陈述与条件（`[U]`）

**`[U]` (GD₁)**
$$\exists C<\infty\ \exists\lambda_0>0\ \exists a_0\ \exists L(\cdot):\ \forall f\in C_c^\infty,\ \int f=0,\ \forall a\le a_0\ \forall L\ge L(a),\ |\lambda|\le\lambda_0:\quad \mathbb E_{\mu}\big[e^{\lambda\Phi_a(f)}\big]\ \le\ \exp\big(C\lambda^2\|f\|^2_{H^{-1}}\big).$$

**`[T]` 它不是 (Cov) 的推论**：(Cov) 是二阶矩；指数矩需要全阶矩或强函数不等式。逐点界 `M\sim a^{-1}/g\to\infty`（§5）使 Bernstein 路线失效。**⇒ (Cov) 与 (GD₁) 是同一 UV 稳定性的两个面，不能互推。**
**`[T]` 成功条件**：(i) (Cov)；(ii) 规范固定测度的 Brascamp–Lieb/超压缩型估计；(iii) `\log\leftrightarrow` 线性变换的 Jacobian 控制。**`[T]` BL 路线被 `CF6` 的非凸性挡住**（`\log`-到-链映射非凸）⇒ 缺的输入 = Bałaban 型 Gaussian domination。
**`[U]` 失败模式**：重尾/一级相变使指数矩发散；4D 纯 YM 无已知此类机制 ⇒ 不能判 (GD₁) 假。

### 11.5 与已知 Bałaban/UV 稳定性输入的等价（`[U]`，引用待文献官核）

**`[U]`** `(Cov)+(GD₁)` 合起来 = **规范固定 Wilson 测度的一致 Gaussian 上界**，即 Bałaban UV 稳定性输入的精确形式。**需文献官核的条目（只给作者/定理类型，不猜 arXiv）**：
1. **Bałaban**：格点规范场重正化群系列（大场/小场分解、UV 稳定性）——核其定理是否覆盖 `d=4`、纯 `SU(2)`、无质量项、`\forall L`；
2. **Brydges–Fröhlich–Sokal**：随机游走表示与 Gaussian domination——核其是否给规范固定测度的指数矩；
3. **Brydges–Yau** 与 **Bauerschmidt–Bodineau–Yau**：格点规范测度的 Gaussian domination/LSI 型结果——核适用维度与群；
4. **Osterwalder–Seiler 1978**：RP（已 `[T]`，不重复）；
5. **Balaban–Jaffe 型**：若存在 `4D` 纯 YM 的一致 UV 界。
**引用前必须由文献官核 arXiv/DOI 与「读到摘要/正文」；本文件不写未核编号。**

### 11.6 幂次核对（`[T]`）

**`[T]` 4D 短距可积**：`\int_{|z|<1}|z|^{-2}d^4z=\int_0^1r^3r^{-2}dr=\int_0^1r\,dr<\infty` ⇒ `|x-y|^{-2}` 在 4D 短距可积，`H^{-1}` 是其自然范数。
**`[T]` 与 `trF^2` 的 `a^{-4}` 区分**：`A` 的 `\Delta=1` ⇒ `p=1+\epsilon`；`trF^2` 的 `\Delta=4` ⇒ `p=4+\epsilon`，且裸合成场有 `a^{-4}\int f^2` 接触项（`C3B-RENORMALIZED-VARIANCE.md` §1）。**两者不是同一个场的同一个界；不可互引。**
**`[T]` 格点尺度**：`|x-y|=a` 时自由协方差 `\sim c/a^2`，与 `C|x-y|^{-2}=C/a^2` 同阶 ⇒ 常数 `C` 与 `a` 无关是自洽的。

### 11.7 状态表（r11）

| 件 | 判 | 位置 |
|---|---|---|
| 二次下界（plaquette 角） | **`[T]`** | §11.1 |
| 全局逆 curl 的 `L^2` 因子 | **`[C]`** | §11.2 |
| 局部逆 curl（`a,L`-一致常数） | **`[U]`** | §11.2 |
| 大场截断/拼接（Bałaban 型） | **`[U]`** | §11.3 |
| `(GD₁)` 及其与 (Cov) 的独立性 | **`[U]`** / **`[T]`**（独立性） | §11.4 |
| Bałaban 输入的等价与引用清单 | **`[U]`**（待文献官核） | §11.5 |
| `|x-y|^{-2}` 可积、与 `a^{-4}` 区分 | **`[T]`** | §11.6 |
| **C-3b** | **`[U]`** | —— |

**`[T]` I2/I5 合规**：本 § 只用 `\beta(a)` 的两圈定义（I3），不引 `m_L,t_1,\lambda_*`（I2），无 I5 禁入类；大场截断不是矩型/求和规则输入。

---

## §12（r12 追加）局部逆 curl、边界、大场拼接；I2 判定；GD₁ 的 Bałaban 形式

### 12.0 I2 判定：**不借 C-2**（更正 §11.2）

**`[T]`** `(-\Delta)^{-1}` 在 4D 的核是 `c|x-y|^{-2}`，且
$$\|f\|^2_{H^{-1}}\ =\ c\int\!\!\int f(x)f(y)\,|x-y|^{-2}\,dx\,dy .$$
**⇒ 有点态界 `|\mathrm{Cov}(x,y)|\le C|x-y|^{-2}`（一切 `x\ne y`）就有 `\mathbb E|\Phi_a(f)|^2\le C'\|f\|^2_{H^{-1}}`，不需要任何 IR/聚类输入。** 长距部分的界与短距同属 Gaussian domination 输入（§12.4），**不是 `(C-2)_{\rm rate}`**。
**⇒ §11.2 的「IR 由 C-2 rate 控制」作废（本文件更正）；`(UM-ii)` 的证明不引 C-2，保持 `C3B-R1` §7 的 UV-only 性质；I1 不进入本证明。**

### 12.1 局部线性 curl 不等式（`[C]`）

**`[C]`** 固定 `r>0`、`a<r/4`、环面 `L` 任意。窗口 `B_r`（边长 `2r`）内取**局部轴向规范**（窗口内生成树链固定为 `1`）。对线性 `\mathfrak{su}(2)`-值 1-形式 `A`、`F=dA`：
$$\|A\|_{H^1(B_r)}\ \le\ C_r\,\|F\|_{L^2(B_{2r})},\qquad C_r\ \text{只依赖 }r\ \text{与离散化常数，与 }a,L\ \text{无关}.$$
**`[C]` 依据**：离散 Poincaré + 规范固定（树）的标准估计；本文件不重证。**关键：窗口 `O(1)` ⇒ 无全局环面的 `L^2` 因子（§11.2 的更正）。**

### 12.2 非线性误差与 bootstrap（`[U]`）

**`[T]` 误差形状**：`U=e^{iaA}` ⇒ `A^{\rm lat}=(1/a)\log U=iA+O(aA^2)`；`\log U_P=i a^2F_P+O(a^3A^3)`。故 `A^{\rm lat}-iA=O(aA^2)`、`\log U_P-ia^2F_P=O(a^3A^3)`。
**`[U]` 缺失步（小场 bootstrap）**：存在 `\eta>0` 使在小场区 `\|A\|_{H^1(B_{2r})}\le\eta` 上
$$\big\|A^{\rm lat}-iA\big\|_{H^1(B_r)}\ \le\ C_r\,\eta\,\|A\|_{H^1(B_r)},$$
从而把非线性吸进 `12.1` 的常数（`\eta` 与 `a,L` 无关）。大场区（`\|A\|>\eta`）由 `\beta S\ge c\beta\eta^2` 控制。**这是 Balaban 小场/大场分解的核心；未证。**

### 12.3 边界项与拼接记账（`[C]/[U]`）

**`[C]`** 窗口边界项 `\int_{\partial B_r}A\wedge F` 由离散 trace 定理控制，常数 `C_r`。
**`[U]`** 把环面分成 `O(1)` 窗口 + partition of unity 时，每个窗口的局部规范不同（边界上的规范变换），边界项需逐窗重述并相互抵消/由邻窗控制。**这是记账步，不是新估计；但未逐字写。**

### 12.4 大场拼接：朴素的体积因子不行，需团簇展开（`[U]`）

**`[T]` 为什么朴素联合界失败**：分区数 `M\sim(L/a)^4`；大场窗（某 `|\log U_P|>\epsilon`）单窗权 `\le e^{-c\beta\epsilon^2}`；联合界 `M e^{-c\beta\epsilon^2}` 随 `M`（即 `L`）**发散**，不能给 `L`-一致界。
**`[U]` 正确形状（Balaban 型连通团簇）**：大场区按**连通分量** `\Gamma` 分组；每分量权 `\le e^{-c\beta\epsilon^2|\Gamma|}`，连通分量计数 `\le C^{|\Gamma|}`，分量间由小场区隔开 ⇒ 求和收敛（`\beta` 大时 `e^{-c\beta\epsilon^2}<1/C`）。**缺失的正是这张体积一致团簇展开的收敛性**（几何级数常数）。
**`[T]` 不能用 Brascamp–Lieb**：`\log`-到-链映射非凸（`CF6` `[T]`），BL 的 log-concavity 前提不成立；本路线**不要求凸性**，只用作用量正性与连通性。

### 12.5 `GD₁` 的 Bałaban 形式（`[U]`，引用待文献官核）

**`[U]`** `(GD₁)` 同 §11.4；其充分形式 = **规范固定 Wilson 测度的一致 Gaussian 上界**：
$$\sup_{a\le a_0,\ L\ge L(a)}\ \sup_{\|f\|_{H^{-1}}\le1}\ \log\mathbb E_{\mu}\big[e^{\lambda\Phi_a(f)}\big]\ \le\ C\lambda^2,\qquad|\lambda|\le\lambda_0 .$$
**需文献官核（作者/定理类型，不写未核 arXiv）**：
1. **Bałaban**：格点规范场 RG 系列（大场/小场分解、UV 稳定性）——核 `d=4`、纯 `SU(2)`、无质量项、`\forall L`；
2. **Brydges–Fröhlich–Sokal**：随机游走表示与 Gaussian domination；
3. **Brydges–Yau**、**Bauerschmidt–Bodineau–Yau**：格点规范测度的 Gaussian domination/LSI 型结果；
4. **Osterwalder–Seiler 1978**：RP（已 `[T]`，不重复）。
**引用前由文献官核 arXiv/DOI 与「读到摘要/正文」。**

### 12.6 `(Cov)` 的精确剩余缺口

**`[U]`** `(Cov)` = 12.1（`[C]`）+ 12.2（`[U]`）+ 12.3（`[C]/[U]`）+ 12.4（`[U]`）。**净剩余两条**：
1. **12.2 的小场 bootstrap**（`\|A^{\rm lat}-iA\|_{H^1}\le C_r\eta\|A\|_{H^1}`，`\eta` 与 `a,L` 无关）；
2. **12.4 的体积一致连通团簇展开**（大场分量的几何级数收敛）。
**`(GD₁)`（12.5）另单列**，与 `(Cov)` 并列，不是它的推论。

### 12.7 状态表（r12）

| 件 | 判 | 位置 |
|---|---|---|
| 12.0 不借 C-2（更正 §11.2） | **`[T]`** | §12.0 |
| 12.1 局部线性 curl（无 `L²` 因子） | **`[C]`** | §12.1 |
| 12.2 非线性 bootstrap | **`[U]`** | §12.2 |
| 12.3 边界记账 | **`[C]/[U]`** | §12.3 |
| 12.4 大场连通团簇拼接 | **`[U]`** | §12.4 |
| 12.5 `GD₁` / Bałaban 输入 | **`[U]`** | §12.5 |
| `(Cov)` | **`[U]`**（净剩 12.2+12.4） | §12.6 |
| **C-3b** | **`[U]`** | —— |

**`[T]` I2/I5 合规**：不引 C-2（12.0）；`\beta(a)` 不含隙量（I3）；无 I5 禁入类；团簇展开不是矩型/求和规则输入；`CF6` 的非凸性只用来排除 BL，不作输入。

---

## §13（r13 追加）小场 bootstrap 与大场连通团簇：`(Cov)` 的两条净缺口

### 13.1 小场 bootstrap（`[C]`，两处标准但未逐字重证）

**`[T]` 13.1.1 BCH 误差**：`U_\ell=e^{iaB_\ell}` ⇒ `A^{\rm lat}_\ell=B_\ell`（精确）；plaquette：
$$\log U_P=i a^2\big(dA+[A,A]\big)_{P}+O(a^3\|A\|^3)\quad\Longrightarrow\quad \big\|\log U_P-i a^2(dA)_P\big\|_{L^2}\ \le\ C a^2\|A\|^2_{H^1}+O(a^3\|A\|^3).$$
（`[T]`：BCH + 4D 的 `H^1\hookrightarrow L^4`、`\|[A,A]\|_{L^2}\le C\|A\|^2_{H^1}`。）

**`[C]` 13.1.2 收缩**：由 12.1 的 `(d)^{-1}`：`A=(d)^{-1}(dA)` ⇒
$$\|A\|_{H^1(B_r)}\ \le\ C_r\,a^{-2}\|\log U_P\|_{L^2(B_{2r})}\ +\ C_r\,\|A\|^2_{H^1(B_r)}\ +\ o(\|A\|).$$
若 `\|A\|_{H^1(B_r)}\le\eta`，则 `\|A\|\le C_r a^{-2}\|\log U_P\|+C_r\eta\|A\|+o(\eta)\|A\|`。取 **`\eta=1/(4C_r)`** ⇒ `\|A\|\le 2C_r a^{-2}\|\log U_P\|`。**`\eta` 是纯数，不含 `a,\beta`**；`\beta` 只通过小场概率权 `e^{-\beta S}` 进入。**依据**：离散 Sobolev `H^1\hookrightarrow L^4`（4D，常数与 `a` 无关，标准但本文件未逐字重证）+ 12.1 的 `C_r`。

**`[C]/[U]` 13.1.3 边界**：`B_{2r}` 上的 `\log U_P` 用到 `B_r` 边界外的链；局部规范的边界变换需逐窗记账。**线性部分 `[C]`；非线性边界（规范变换 + `O(A^2)` 项）`[U]` 的记账步。**

**`[C]` 13.1 小结**：bootstrap 本身是标准离散分析（`[C]`）；**若审计要求逐字重证，降为 `[U]`**。两处未重证：离散 Sobolev 的 `a`-一致常数、非线性边界的规范记账。

### 13.2 大场连通团簇（`[C]` 给定活动度 + 计数；接口 `[U]`）

**`[T]` 13.2.1 聚合物定义**：取 `\epsilon>0` 固定；大场 plaquette 集 `\{P:|\log U_P|>\epsilon\}` 的**连通分量** `\gamma`（plaquette 相邻 = 共边）。`w(\gamma)` 为该分量在 Gibbs 权下的活动度（含与外部链的 Haar 积分）。

**`[T]` 13.2.2 活动度界**：`\beta S\ge(2\beta/\pi^2)\sum_P|\log U_P|^2` ⇒
$$|w(\gamma)|\ \le\ e^{-c\beta\epsilon^2|\gamma|},\qquad c>0\ \text{绝对}.$$

**`[T]` 13.2.3 计数**：固定 `P`，含 `P` 的连通 `n`-聚合物数 `\le C^n`（4D 格点动物数；生成树 + 每边 `\le2d` 选择，`C=O(1)`）。

**`[C]` 13.2.4 Kotecký–Preiss 判据**（标准外部定理；出处需文献官核）：取 `a(\gamma)=a_0|\gamma|`。对 `\gamma'` 与 `\gamma` 不相容：
$$\sum_{\gamma'\sim\gamma}|w(\gamma')|e^{a(\gamma')}\ \le\ |\gamma|\cdot K\sum_{n\ge1}\big(C\,e^{a_0}e^{-c\beta\epsilon^2}\big)^n\ =\ |\gamma|\cdot\frac{K}{1-r},\qquad r:=C\,e^{a_0}e^{-c\beta\epsilon^2}.$$
取 `a_0=2K`、要求 `r\le1/2` ⇒ 判据成立（`\sum\le a_0|\gamma|`）。**条件**：`\beta\ge\beta_{\rm lg}(\epsilon):=(1/(c\epsilon^2))\log(4C e^{a_0})`。**⇒ 大场部分的团簇展开在 `\beta\ge\beta_{\rm lg}` 上收敛（`[C]`，给定 13.2.2/13.2.3 与 K–P）。**

**`[U]` 13.2.5 接口（精确缺失步）**：把大场聚合物与小场背景**拼接**——(i) `w(\gamma)` 的 Haar 积分在聚合物边界上与小场区的链耦合，需逐边界因子化；(ii) K–P 给的是 `\log\Xi`（压强），`(Cov)` 要的是**对源求导后的截断关联**，需把源放进 `w(\gamma)` 并重证求导后的可求和性；(iii) 分区 unit 与局部规范在聚合物边界的相容。**三条都未做；这是 13.2 的净缺口。**

### 13.3 `ext-UV`：单列外部输入（不写未核编号）

**`[U]`** `(Cov)+GD₁` 的完整证明需要 **Bałaban 型 UV 稳定性**：对 `d=4`、纯 `SU(2)` Wilson、无质量项、轴向规范、`a\le a_0`、`\beta=\beta(a)` 沿渐近自由轨迹、`L` 一致，给出
$$\big|\mathrm{Cov}(\Phi_\mu(x),\Phi_\nu(y))\big|\le C|x-y|^{-2}\quad\text{或}\quad \mathbb E[e^{\lambda\Phi_a(f)}]\le e^{C\lambda^2\|f\|^2_{H^{-1}}}.$$
**引用需求（交文献官核，作者/定理类型，不写未核 arXiv）**：Bałaban 格点规范 RG 系列（大场/小场、UV 稳定性）；Brydges–Fröhlich–Sokal（Gaussian domination）；Brydges–Yau；Bauerschmidt–Bodineau–Yau；**并核其是否覆盖「无质量项 + `\forall L` + 纯 `SU(2)`」**。**文献官前判：Bałaban 系列只「纲领层部分支持」、定向检索 0 命中 ⇒ `ext-UV` 目前无可用定理，`(UM-ii)` 是外部输入，不写「已证」。**

### 13.4 I2/I5

**`[T]`** 本 § 不引 C-2（13.1–13.2 只用作用量正性与局部几何）；`\beta(a)` 不含隙量（I3）；无 I5 禁入类；K–P/团簇展开不是矩型/求和规则输入；`CF6` 非凸性只用于排除 BL。

### 13.5 状态表（r13）

| 件 | 判 | 位置 |
|---|---|---|
| 13.1.1 BCH 误差 | **`[T]`** | §13.1 |
| 13.1.2 收缩（`\eta=1/(4C_r)`，纯数） | **`[C]`**（标准离散 Sobolev） | §13.1 |
| 13.1.3 边界记账 | **`[C]/[U]`** | §13.1 |
| 13.2.1–13.2.4 大场聚合物的活动度/计数/K–P | **`[T]`/`[C]`** | §13.2 |
| 13.2.5 接口（边界因子化、源求导、规范相容） | **`[U]`** | §13.2 |
| `ext-UV`（Bałaban 型输入） | **`[U]`**（无可用定理） | §13.3 |
| `(Cov)` | **`[U]`**（净剩 13.1.3 记账 + 13.2.5 接口 + `ext-UV`） | —— |
| **C-3b** | **`[U]`** | —— |

---

## §14（r14 追加）边界/接口逐条、Sobolev/K–P 重证、`ext-UV` 的最小充分形式

### 14.1 13.1.2 的离散 Sobolev：`[T]`（插值证明）

**`[T]` 命题**：`d=4`、格距 `a`、`f` 在格点上。则
$$\|f\|_{L^4}\ \le\ C\,\|\nabla_a f\|_{L^2},\qquad C\ \text{与}\ a,L\ \text{无关}.$$
**证明（插值）**：把 `f` 多线性插值成 `\tilde f\in W^{1,2}(\mathbb R^4)`。逐立方体：`\|\tilde f\|^4_{L^4(\text{cube})}\le C a^4\max|f|^4`，而 `\|f\|^4_{L^4}` 是同阶；`\|\nabla\tilde f\|_{L^2}\le C\|\nabla_a f\|_{L^2}`（插值梯度是差商 `/a` 的组合，`a` 抵消）。对 `\tilde f` 用连续 Sobolev `W^{1,2}\hookrightarrow L^4`（`d=4`），常数只依赖 `d`。`\blacksquare`
**`[T]` 结论**：13.1.2 的离散 Sobolev 从 `[C]` 升 `[T]`。**剩余的非线性边界（13.1.3）仍 `[U]`。**

### 14.2 13.2.4 的 K–P：**外部定理** + 假设验证 `[T]`

**`[ext-CE3]`** Kotecký–Preiss 判据本身是**外部标准定理**（CMP 103 (1986) 491–498，DOI 10.1007/BF01211762；正文未逐字核，待文献官）。**本文件不重证 K–P 的树图证明**；只验证其假设：
**`[T]` 验证**：13.2.2 的 `|w(\gamma)|\le e^{-c\beta\epsilon^2|\gamma|}`、13.2.3 的计数 `\le C^n`、取 `a(\gamma)=a_0|\gamma|`、`a_0=2K`、`r=C e^{a_0}e^{-c\beta\epsilon^2}\le1/2` ⇒ `\sum_{\gamma'\sim\gamma}|w(\gamma')|e^{a(\gamma')}\le a_0|\gamma|`。**常数全部显式；`\beta\ge\beta_{\rm lg}(\epsilon)` 显式。** `\blacksquare`
**`[T]` 等级**：K–P 是 `ext-CE3`；**验证是 `[T]`**；`(CE3)` 整体 = `[T]` 模 `ext-CE3`。**不写「已证」。**

### 14.3 13.1.3 边界记账（逐条）

**`[C]` (B1) 线性边界**：对窗口 `B_r`、截断 `\chi`（在 `B_r` 内 `=1`、`B_{2r}` 外 `=0`）：
$$\|\chi A\|_{H^1}\ \le\ C_r\big(\|\chi F\|_{L^2}\ +\ \|\nabla\chi\|_\infty\|A\|_{L^2(B_{2r}\setminus B_r)}\big).$$
边界项 `\|A\|_{L^2(\text{shell})}` 由邻窗内部估计控制；partition of unity 求和给整体界。**标准离散分析 `[C]`。**
**`[U]` (B2) 非线性边界**：`\log`-到-链的非线性在边界上的规范变换（相邻窗口的轴向规范不同）；需逐窗记账 `O(A^2)` 项与规范变换的 Jacobian。**未写。**
**`[U]` (B3) 求和**：`\sum_{\text{windows}}` 的几何因子（重叠度有限 ⇒ 常数倍）；**标准但未逐字写。**

### 14.4 13.2.5 接口（逐条 `[U]`，精确句）

**`[U]` (I1) 边界因子化**：`w(\gamma)` 的 Haar 积分在聚合物边界上与小场背景的链耦合；需写成 `w(\gamma)=w_{\rm int}(\gamma)\cdot w_{\partial}(\gamma)`，并证 `|w_\partial(\gamma)|\le e^{C|\partial\gamma|}`，`|\partial\gamma|\le C|\gamma|`（4D 等周）。**未写。**
**`[U]` (I2) 源求导**：K–P 给 `\log\Xi`；`(Cov)` 需 `\partial^2\log\Xi/\partial J^2`。把源 `J` 放进 `w(\gamma)`，证求导后的级数仍收敛：每阶导数带 `|\gamma|^2` 因子，需 `r<1` 有余量（`r\le1/4` 可吸收 `|\gamma|^2`）。**精确缺失步：带源聚合物的活动度界与 K–P 判据。**
**`[U]` (I3) 规范相容**：聚合物边界的局部规范与分区 unit 的相容；边界上的规范变换对 `w(\gamma)` 的影响。**未写。**

### 14.5 `ext-UV` 的最小充分形式：**可弱化为短距协方差界**

**`[T]` 关键观察**：`(UM-ii)` 只需要 `E|\Phi(f)|^2\le C\|f\|^2_{H^{-1}}`（局部盒）。**若只知短距界**
$$\textbf{(Cov}_{\rm short})\quad |\mathrm{Cov}(\Phi(x),\Phi(y))|\ \le\ C|x-y|^{-2}\qquad\forall\ |x-y|\le R\ (R\ \text{固定}),$$
则对局部盒做边长 `R/2` 的分块 `f=\sum_i f_i`：`E|\Phi(f)|^2=\sum_{i,j}\langle\Phi(f_i),\Phi(f_j)\rangle`，由协方差的正定性/Cauchy–Schwarz `|\langle\Phi(f_i),\Phi(f_j)\rangle|\le (E|\Phi(f_i)|^2)^{1/2}(E|\Phi(f_j)|^2)^{1/2}`，而每块内 `|x-y|\le R` ⇒ 用 `(Cov}_{\rm short})`。**⇒ 长距部分由正定性给出，不需要全距离的 `|x-y|^{-2}` 界。**
**`[U]` 剩余技术步**：分块求和 `\sum_i\|f_i\|_{H^{-1}}\le C_{\rm box}\|f\|_{H^{-1}}`（`C_{\rm box}` 只依赖盒与 `R`，与 `a,L` 无关）；**标准但未逐字写**（`[U]`）。
**`[T]` 结论**：**`ext-UV` 可弱化为 UV-only 的 `(Cov}_{\rm short})`**（短距 `|x-y|\le R` 的自由幂界），**IR 部分由协方差正定性/分块自动给出**；这与 `(UM-ii)` 的 UV-only 性质一致。**但 `(Cov}_{\rm short})` 仍是外部 Bałaban 型输入，不是免费定理。**
**`[U]` 不能进一步弱化**：若 `(Cov}_{\rm short})` 的幂不是 `|x-y|^{-2}`（例如 `|x-y|^{-2+\delta}`），`H^{-1}` 界仍可（更强），但若幂是 `|x-y|^{-2-\delta}`（更弱）则 `H^{-1}` 界需要额外条件；**`-2` 是 4D 量纲 1 场的临界幂。**

### 14.6 状态表（r14）

| 件 | 判 | 位置 |
|---|---|---|
| 14.1 离散 Sobolev（插值） | **`[T]`** | §14.1 |
| 14.2 K–P（外部定理 + 假设验证） | **`[T]` 模 `ext-CE3`** | §14.2 |
| 14.3 (B1) 线性边界 | **`[C]`** | §14.3 |
| 14.3 (B2)(B3) 非线性边界/求和 | **`[U]`** | §14.3 |
| 14.4 (I1)(I2)(I3) 接口 | **`[U]`** | §14.4 |
| 14.5 `(Cov}_{\rm short})` + 正定性 ⇒ `H^{-1}` | **`[T]`**（概念）；分块 `[U]` | §14.5 |
| `ext-UV` 最小充分形式 = `(Cov}_{\rm short})` | **`[U]`**（外部输入，已弱化） | §14.5 |
| **(Cov) / C-3b** | **`[U]`** | —— |

**`[T]` I2/I5 合规**：不引 C-2；`\beta(a)` 不含隙量；无 I5 禁入类；K–P 与分块不是矩型/求和规则输入。

---

## §15（r15 追加）边界/接口逐条收口、分块求和的证明

### 15.1 14.3 (B2)：非线性边界的规范记账

**`[C]` 线性规范变换**：窗口 `U_j,U_k` 的轴向规范在重叠 `U_j\cap U_k` 上差一个规范变换 `g_{jk}`；`A^{(j)}=g_{jk}A^{(k)}g_{jk}^{-1}+g_{jk}dg_{jk}^{-1}`。线性部分 `g^{-1}dg` 由边界链的对数控制：
$$\|g_{jk}dg_{jk}^{-1}\|_{L^2(U_j\cap U_k)}\ \le\ C\|A\|_{L^2(\text{边界壳})}.$$
（标准：`g=e^{i\theta}`、`g^{-1}dg=i d\theta`；`\theta` 是树上的链对数之和。）

**`[U]` 非线性耦合**：`[A,A]` 在边界上与 `g^{-1}dg` 的交叉项 `O(A\cdot g^{-1}dg)` 及 `g^{-1}dg` 的二次项；在小场区由 `\eta` 控制（13.1.2），在大场区需与 15.3 的界面一起处理。**未逐字写。**

### 15.2 14.3 (B3)：窗口求和（吸收论证）

**`[C]`** 取有限重叠 `N` 的覆盖 `\{U_j\}`、从属 partition `\{\chi_j\}`。逐窗估计给出
$$\|\chi_jA\|^2_{H^1}\ \le\ C\big(\|\chi_jF\|^2_{L^2}\ +\ \|A\|^2_{L^2(\partial\text{-shell}_j)}\big).$$
求和：`\sum_j\|\chi_jA\|^2_{H^1}\asymp\|A\|^2_{H^1}`；边界壳的 `L^2` 项是 `\|A\|^2` 在重叠壳上的和，系数可取得 `\le1/2`（取足够宽的窗口/重叠）；**吸收**得
$$\|A\|^2_{H^1}\ \le\ 2C\sum_j\|\chi_jF\|^2_{L^2}\ \le\ 2CN\|F\|^2_{L^2}.$$
常数只依赖覆盖（`N,C`），**与 `a,L` 无关**。`\blacksquare`（标准；`[C]`。）

### 15.3 14.4 (I1)：聚合物边界因子化

**`[T]` 边界计数**：连通 `\gamma`（`n` 个 plaquette）的边界链数 `|\partial\gamma|\le4n`（每 plaquette 4 条链，共享链不重复计）。**⇒ `|\partial\gamma|\le4|\gamma|`。**

**`[U]` 因子化**：把 `w(\gamma)` 写成 `w_{\rm int}(\gamma)\cdot w_\partial(\gamma)`，`w_\partial` 来自与补集共享的边界链。**精确缺失步**：证明
$$|w_\partial(\gamma)|\ \le\ e^{C|\partial\gamma|}\qquad(C\ \text{绝对}),$$
且**退耦误差**（把边界链替换为 Haar 平均）被 `e^{-\beta S_{\rm 小场}}` 控制。**未写。**

### 15.4 14.4 (I2)：源求导与 `r\le1/4` 余量

**`[T]` 解析性框架**：K–P 的解析性可对源 `J` 做——`w_J(\gamma)=w(\gamma)e^{J(f_\gamma)}`，每阶 `J`-导数带 `|f_\gamma|` 因子。**`[T]` 估计**：`\|f_\gamma\|_{L^\infty}\le C|\gamma|`（`f` 有界、每 plaquette `O(1)`）。
**`[U]` 精确缺失步**：一致 `J_0>0` 使 `|J|\le J_0` 时
$$r_J:=C\,e^{a_0}e^{-c\beta\epsilon^2}e^{J_0C}\ \le\ \tfrac14 ,$$
从而 `\partial^2\log\Xi/\partial J^2` 的级数被 `\sum_n n^2 r_J^n<\infty` 控制（`r_J\le1/4` 吸收 `|\gamma|^2`）。**未逐字写；标准但需显式常数。**

### 15.5 14.4 (I3)：规范相容

**`[T]`** 聚合物由 `|\log U_P|>\epsilon` 定义；`|\log U_P|=\theta_P` 在 `U_P\to gU_Pg^{-1}` 下不变 ⇒ **聚合物与 `w(\gamma)` 规范不变**。⇒ 局部规范的选择不影响聚合物/权重。
**`[T]` 归约**：I3 的剩余（场 `A` 在聚合物边界的规范）**归约到 15.1 的 (B2)**，不是独立缺口。**⇒ I3 从 14.4 的 `[U]` 降为 `[T]`（聚合物侧）+ 归约到 B2。**

### 15.6 14.5 的分块求和：`[T]`（对偶证明）

**`[T]` 命题**：设 `\{\chi_j\}` 是固定盒上的 partition of unity、重叠数 `N`、`\|\chi_j\|_{W^{1,\infty}}\le K`。则
$$\sum_j\|\chi_jf\|_{H^{-1}}\ \le\ C_{\rm box}\|f\|_{H^{-1}},\qquad C_{\rm box}=C\sqrt{N}K .$$
**证明（对偶）**：
$$\sum_j\|\chi_jf\|_{H^{-1}}=\sup_{\|h_j\|_{H^1}\le1}\int f\sum_j\chi_jh_j .$$
由有限重叠，`\|\sum_j\chi_jh_j\|^2_{H^1}\le C\sum_j\|\chi_jh_j\|^2_{H^1}\le C K^2\sum_j\|h_j\|^2_{H^1}\le C K^2 N`；故
$$\int f\sum_j\chi_jh_j\ \le\ \|f\|_{H^{-1}}\cdot CK\sqrt{N}. \qquad\blacksquare$$
**⇒ `C_{\rm box}` 只依赖盒/覆盖（`N,K`），与 `a,L` 无关。** **14.5 的分块缺口关闭。**

### 15.7 状态表（r15）

| 件 | 判 | 位置 |
|---|---|---|
| 15.1 (B2) 线性规范变换 | **`[C]`** | §15.1 |
| 15.1 (B2) 非线性边界耦合 | **`[U]`** | §15.1 |
| 15.2 (B3) 窗口求和/吸收 | **`[C]`** | §15.2 |
| 15.3 (I1) `|\partial\gamma|\le4|\gamma|` | **`[T]`** | §15.3 |
| 15.3 (I1) 边界因子化 + 退耦误差 | **`[U]`** | §15.3 |
| 15.4 (I2) 源求导/`r\le1/4` | **`[U]`**（框架 `[T]`） | §15.4 |
| 15.5 (I3) 规范相容 | **`[T]`**（聚合物侧）+ 归约到 B2 | §15.5 |
| 15.6 分块求和 `\sum_i\|f_i\|_{H^{-1}}\le C_{\rm box}\|f\|_{H^{-1}}` | **`[T]`** | §15.6 |
| `(Cov)`（净剩 B2 非线性 + I1 因子化 + I2 求导 + `ext-UV`） | **`[U]`** | —— |
| **C-3b** | **`[U]`** | —— |

**`[T]` I2/I5 合规**：不引 C-2；`\beta(a)` 不含隙量；无 I5 禁入类；K–P/分块不是矩型/求和规则输入。

---

## §16（r16 追加）非线性边界的协变处理、因子化退耦、`J_0` 的显式

### 16.1 15.1 非线性边界：协变形式 + 两条不等式

**`[C]` 协变改写**：把非线性项并入协变导数 `D=d+[A,\cdot]`；`F=D\wedge D`；窗口上的逆 curl 改为 `\Delta_A=(D^*D)^{-1}` 的估计。**好处**：`[A,A]` 与 `g^{-1}dg` 的交叉项被协变结构吸收，不需要逐项展开。
**`[T]` 两条逐点不等式**（4D `H^1\hookrightarrow L^4`）：
$$\|[A,A]\|_{L^2(B_r)}\le C_r\|A\|^2_{H^1(B_r)},\qquad \|A\cdot g^{-1}dg\|_{L^2(\partial B_r)}\le C_r\|A\|_{H^1(B_r)}\|A\|_{H^1(\partial B_r)} .$$
**`[U]` 小场吸收**：取 `\|A\|_{H^1(B_r)}\le\eta`、`\|A\|_{H^1(\partial B_r)}\le\eta`（边界由邻窗小场控制）；则 `\|[A,A]+A g^{-1}dg+(g^{-1}dg)^2\|_{L^2}\le C_r\eta\|A\|_{H^1}+C_r\eta^2`。**`\eta` 取 `1/(8C_r)` 即吸收（13.1.2 的同一常数）。**
**`[U]` 大场接口（精确缺失步）**：若边界链属大场（`|\log U|>\epsilon`），则 `g^{-1}dg` 不受 `\eta` 控制；需**边界规范引理**：把大场聚合物边界的规范固定到小场一侧（或改用协变/规范不变表述）。**未写。**

### 16.2 15.3 因子化与退耦

**`[T]` 乘积结构**：`e^{-\beta S}=\prod_P e^{-\beta(1-q_P)}`；约束 `\prod_{P\in\gamma}1_{\{|\log U_P|>\epsilon\}}\prod_{P\notin\gamma}1_{\{|\log U_P|\le\epsilon\}}` 也是逐 plaquette 乘积。
**`[C]` 链接分配**：把每个链接分配给一个相邻 plaquette（或小场区），使不同连通分量的链接集**不交**；则
$$w(\gamma)=w_{\rm int}(\gamma)\,w_\partial(\gamma)\,e^{O(\beta)|\partial\gamma|},\qquad |w_\partial(\gamma)|\le e^{C|\partial\gamma|}.$$
**`[U]` 退耦误差（精确缺失步）**：分配后 `w_\partial` 的显式定义与
$$\big|w(\gamma)-w_{\rm int}(\gamma)w_\partial(\gamma)\big|\ \le\ e^{-c\beta\epsilon^2|\gamma|}\,e^{-\beta S_{\rm 小场}}$$
的逐项证明（把边界链接替换为 Haar 平均，误差由小场 Boltzmann 权控制）。**未写。**
**`[T]` 计数**：`|\partial\gamma|\le4|\gamma|`（15.3）。

### 16.3 15.4 一致 `J_0` 的显式

**记号**：`C_{\rm an}` = 13.2.3 的动物数常数；`a_0=2K`（13.2.4）；`\epsilon` 固定；`c>0` 是 13.2.2 的绝对常数。

**`[T]` 取**
$$\beta_{\rm lg}:=\frac{1}{c\epsilon^2}\log\big(8C_{\rm an}e^{a_0}\big),\qquad J_0:=\frac{\log2}{C_{\rm an}} .$$
则对一切 `\beta\ge\beta_{\rm lg}`：
$$r_J=C_{\rm an}e^{a_0}e^{-c\beta\epsilon^2}e^{J_0C_{\rm an}}\ \le\ C_{\rm an}e^{a_0}\cdot\frac{1}{8C_{\rm an}e^{a_0}}\cdot2\ =\ \frac14 .$$
**`[T]` 推论**：`|J|\le J_0` 时 `\partial^2\log\Xi/\partial J^2` 的级数被 `\sum_n(C'n^2)(1/4)^n<\infty` 控制 ⇒ 截断关联（`(Cov)`）在 `J=0` 处存在且被 `C''` 界；**`J_0` 与 `\beta,\epsilon` 的显式依赖为 `\log2/C_{\rm an}`（常数），`\beta_{\rm lg}` 含 `\log(8C_{\rm an}e^{a_0})/(c\epsilon^2)`。**
**`[T]` 与 `(GD₁)` 的关系**：把源换成 `\lambda`，同一条 K–P 论证给 `|\lambda|\le\lambda_0:=J_0` 的指数矩上界 `\le e^{C\lambda^2\|f\|^2}`（聚合物活动度乘 `e^{\lambda\|f_\gamma\|}`，`\|f_\gamma\|\le C|\gamma|`）。**⇒ `(GD₁)` 的 `\lambda_0` 可取 `J_0`（绝对常数）。**

### 16.4 状态表（r16）

| 件 | 判 | 位置 |
|---|---|---|
| 16.1 协变改写 | **`[C]`** | §16.1 |
| 16.1 两条逐点不等式 | **`[T]`** | §16.1 |
| 16.1 小场吸收 | **`[U]`**（同一 `\eta`，记账） | §16.1 |
| 16.1 大场边界规范引理 | **`[U]`** | §16.1 |
| 16.2 乘积结构 | **`[T]`** | §16.2 |
| 16.2 链接分配/因子化 | **`[C]`** | §16.2 |
| 16.2 退耦误差不等式 | **`[U]`** | §16.2 |
| 16.3 `\beta_{\rm lg},J_0,r_J\le1/4` 显式 | **`[T]`** | §16.3 |
| 16.3 `(GD₁)` 的 `\lambda_0=J_0` | **`[T]`**（给定 16.2 的接口） | §16.3 |
| `(Cov_short)` / `ext-UV` | **`[U]`**（外部，单列） | —— |
| **C-3b** | **`[U]`** | —— |

**`[T]` I2/I5 合规**：不引 C-2；`\beta(a)` 不含隙量；无 I5 禁入类；团簇/分配不是矩型/求和规则输入。

---

## §17（r17 追加，按 V-C3B-15 审计更正）零模 Sobolev、分块引理、bootstrap 闭合、`i`-约定

### 17.1 14.1 的离散 Sobolev：必须加零模投影（`[T]`）

**`[T]` 反例**：常函数 `f\equiv1` 在环面上 `\nabla_a f=0` 但 `\|f\|_{L^4}=|\Omega|^{1/4}>0` ⇒ **14.1 如所写（一切格点 `f`）为假**。
**`[T]` 更正命题**：设 `\int f=0`（或 `f` 在零模投影下）。则
$$\|f\|_{L^4}\ \le\ C_d\,\|\nabla_a f\|_{L^2},$$
`C_d` 只依赖 `d=4`，**与 `a,L` 无关**。
**证明**：多线性插值 `\tilde f`（周期化）⇒ `\|\tilde f\|_{L^4}\le C\|f\|_{L^4}`、`\|\nabla\tilde f\|_{L^2}\le C\|\nabla_a f\|_{L^2}`；对 `\tilde f` 用 4D 临界 Sobolev（`\int\tilde f=0` 去掉常模）；常数只依赖 `d`。**环面上的临界 Sobolev 对零均值函数一致（`L`-无关）**，因为临界 Sobolev 在 `\mathbb R^4` 上对 `C_c^\infty` 成立、周期化保持常数。`\blacksquare`
**`[T]` 注**：轴向规范的树链固定恰好去掉规范常数模；`\int f=0` 与 15.6 的分块（固定盒）相容。**14.1 从「`[T]` 但需加零模」重述为 `[T]`（带 `\int f=0`）。**

### 17.2 14.5 的更正：正定性单独 **不够**（`[U]`），分块引理单列（`[T]`）

**`[U]` 作废句**：14.5 的「长距部分由协方差正定性自动给出」**作废**——Cauchy–Schwarz 只是 `[T]` 的一步；要压到 `C\|f\|^2_{H^{-1}}` 需要**局部化（分块）引理**，它不是正定性的推论。
**`[T]` 分块引理（15.6 的精确形式）**：设 `\{\chi_j\}` 是**固定盒**上的 partition of unity，重叠数 `N`、`\|\chi_j\|_{W^{1,\infty}}\le K`；`f_j:=\chi_jf`、`f` 紧支于固定盒。则
$$\sum_j\|f_j\|_{H^{-1}}\ \le\ C_{\rm box}\,\|f\|_{H^{-1}},\qquad C_{\rm box}=C\,(1+K)\sqrt{N},$$
`C_{\rm box}` 只依赖**盒、覆盖、重叠度 `N`、梯度界 `K`**，**与 `a,L` 无关**；**对固定紧支 `f`，盒数 `O(1)`**。
**证明**（对偶，§15.6 逐字）：`\sum_j\|f_j\|_{H^{-1}}=\sup_{\|h_j\|_{H^1}\le1}\int f\sum_j\chi_jh_j`；有限重叠给 `\|\sum_j\chi_jh_j\|^2_{H^1}\le C(1+K^2)N`；故 `\le C(1+K)\sqrt{N}\|f\|_{H^{-1}}`。`\blacksquare`
**`[T]` 组合**：`(\mathrm{Cov}_{\rm short})` 给每块 `\mathbb E|\Phi(f_j)|^2\le C\|f_j\|^2_{H^{-1}}`；Cauchy–Schwarz + 17.2 给 `\mathbb E|\Phi(f)|^2\le C'C_{\rm box}^2\|f\|^2_{H^{-1}}`。**⇒ 长距靠分块引理，不靠「正定性自动」。**

### 17.3 13.1.2 的 bootstrap 闭合：**交集定义不够，漏了中场区（`[U]`）**

**`[T]` 审计建议的交集写法**：小场区写成 `S:=\{|\log U_P|\le\epsilon\}\cap\{\|A\|_{H^1}\le\eta\}`，补集进大场/截断——**但补集 `S^c=\{\exists P:|\log U_P|>\epsilon\}\cup\{\|A\|>\eta\}` 的第二部分不是大场**，不能直接交 13.2。
**`[T]` 尺度问题**：`\log U_P` 在光滑场上 `O(a^2)`；条件 `|\log U_P|\le\epsilon`（绝对）给 `a^{-2}\|\log U_P\|_{L^2}\le r^2\epsilon/a^2`，**随 `a\to0` 发散**；要控 `\|A\|` 需 `|\log U_P|\le\epsilon a^2`（即 `|F_P|\le\epsilon`，尺度正确）。此时 13.1.1+12.1 给 `M\le C_rr^2\epsilon+C_rM^2`，取 `M=2C_rr^2\epsilon` 自洽（`\epsilon` 小）⇒ `\|A\|\le\eta`。**`[T]`（小场，给定 `\epsilon` 选小）。**
**`[U]` 中场区（精确缺失步）**：`\epsilon a^2<|\log U_P|<\epsilon_1`（`\epsilon_1` 是 13.2 的绝对大场阈）：**既不在小场 bootstrap 的范围内（`A` 可能大），作用量也不够大**——`e^{-c\beta\epsilon^2a^4}\to1`（`\beta a^4\to0`），13.2 的聚合物活动度不收敛。**这是 Balaban 的 "medium field" 困难；本文件未处理。**
**`[U]` 结论**：13.1.2 的闭合**不能**只靠 `\{|\log U|\le\epsilon\}\cap\{\|A\|\le\eta\}`；交集把中场区漏掉。**闭合步 `[U]`（中场区多尺度/条件化/截断）。**

### 17.3′ 修正后的三分（记录）

| 区 | 条件 | 处理 | 判 |
|---|---|---|---|
| 小场 | `\|F_P\|=|\log U_P|/a^2\le\epsilon` | 13.1.1 + 12.1 收缩 | **`[T]`** |
| 大场 | `|\log U_P|\ge\epsilon_1` | 13.2 聚合物 + K–P | **`[C]` 模 ext-CE3** |
| **中场** | `\epsilon a^2<|\log U_P|<\epsilon_1` | **未处理** | **`[U]`** |

### 17.4 `i`-约定更正（`[T]`）

**`[T]` 审计指出的约定**：物理势应写 `A^{\rm lat}=(1/(ia))\log U`（`U=e^{iaB}\Rightarrow A^{\rm lat}=B` Hermitian）。§1.1 的 `(1/a)\log U=iB` 差一个 `i`。
**`[T]` 影响**：`|i|=1` ⇒ 所有范数/协方差估计逐字不变；只改书写约定。**本文件此后统一 `A^{\rm lat}=(1/(ia))\log U`、`\Phi_a=A^{\rm lat}/g`。**

### 17.5 状态表（r17）

| 件 | 判 | 位置 |
|---|---|---|
| 17.1 离散 Sobolev（带 `\int f=0`） | **`[T]`**（14.1 重述） | §17.1 |
| 17.2 「正定性自动给长距」 | **`[U]` 作废** | §17.2 |
| 17.2 分块引理 `\sum_j\|f_j\|_{H^{-1}}\le C_{\rm box}\|f\|` | **`[T]`**（`C_{\rm box}=C(1+K)\sqrt{N}`） | §17.2 |
| 17.3 bootstrap 闭合（中场区漏掉） | **`[U]`**（小场 `[T]`、大场 `[C]`、中场 `[U]`） | §17.3–17.3′ |
| 17.4 `i`-约定 | **`[T]`** | §17.4 |
| `(Cov_{\rm short})` / `ext-UV` | **`[U]`**（外部，单列） | —— |
| **C-3b** | **`[U]`** | —— |

**`[T]` I2/I5 合规**：不引 C-2；`\beta(a)` 不含隙量；无 I5 禁入类；分块引理不是矩型/求和规则输入。

---

## §18（r18 追加）中场缺口的精确命题、三条闭合路线、并入 `ext-UV` 的判定

### 18.1 中场缺口的精确命题（`[U]`）

**`[T]` 区域**：窗口 `B_r` 上
$$\mathcal M:=\big\{\exists P\in B_r:\ \epsilon a^2<|\log U_P|<\epsilon_1\big\},\qquad \epsilon_1\ \text{固定（13.2 的大场阈）}.$$
**`[T]` 为什么作用量不够**：`\beta S\ge(2\beta/\pi^2)|\log U_P|^2>(2\beta/\pi^2)\epsilon^2a^4`；而 `\beta a^4\to0`（`a\sim e^{-\gamma_*\beta}\beta^q`）⇒ `\beta\epsilon^2a^4\to0` ⇒ **大场活动度 `e^{-c\beta\epsilon^2a^4}\to1`，聚合物展开不收敛**；小场 bootstrap 又要求 `|\log U_P|\le\epsilon a^2`，覆盖不到 `\mathcal M` 的上端。

**`[U]` (MF)（中场 Gaussian 控制，精确所需界）**：存在 `C<\infty`、`\lambda_0>0`（与 `a,\beta,L` 无关）使对条件测度 `\mu(\cdot\mid\mathcal M)`：
$$\mathbb E_{\mu(\cdot\mid\mathcal M)}\big[e^{\lambda\Phi_a(f)}\big]\ \le\ \exp\big(C\lambda^2\|f\|^2_{H^{-1}}\big)\qquad\forall|\lambda|\le\lambda_0,\ \forall f .$$
**等价**：中场条件协方差 `|\mathrm{Cov}_{\mu(\cdot\mid\mathcal M)}(\Phi(x),\Phi(y))|\le C|x-y|^{-2}`。**(MF) 是本 § 要的精确命题；未证。**

### 18.2 三条闭合路线（逐条）

| 路线 | 内容 | 判 |
|---|---|---|
| (a) Balaban 中场多尺度 | 按场强尺度分层；每层有效作用量二次 + 小修正；RG 把中场映到粗尺度的弱场 | **`[U]`**（Bałaban 纲领；库内无逐字版本；文献官判「纲领层部分支持」） |
| (b) 条件化（用 ext-UV） | 对 `\mathcal M` 的边界条件化，用 `(Cov_short)` 控制内部 | **`[U]`**；若 `(Cov_short)` 正是待证的黑箱，则**循环**；若 `(Cov_short)` 作外部输入，则被它吸收（§18.3） |
| (c) 截断/拼接 | 平滑截断中场，余项当大场聚合物 | **`[U]`**；截断改变测度，且余项作用量仍小（`\beta\epsilon^2a^4\to0`），聚合物不收敛 |

**`[T]` 结论**：三条都**不能**在库内闭合；**(c) 明确失败**（作用量不够），(a)(b) 都要外部输入。

### 18.3 能否并入 `ext-UV`：**能，且应并入**

**`[T]` 判定**：中场控制是 **Bałaban UV 稳定性定理的内部一步**（多尺度分解的中场层），不是独立的第五条外部输入。**若把 `(Cov_short)`（或更强的 `(Cov)`）作外部黑箱，中场已被其覆盖**；本文件的 small/large 分解只是证明结构，不是额外假设。
**`[T]` 依赖图记账**：**不要把中场单列为 `ext-MF`**；它属于 `ext-UV` 的内部。**但**本文件不能因此声称 `(Cov)` 已证——`ext-UV` 仍是黑箱，且其**逐字定理在文献中未找到**（文献官：Bałaban 系列「纲领层部分支持」）。
**`[U]` 最小充分形式仍为 §14.5–§17.2 的 `(Cov_short)`**（短距 `|x-y|\le R` + 分块引理），中场在 `(Cov_short)` 的证明内部，不在接口上。

### 18.4 三项核验

**`[T]` 17.1 的 `L`-一致性（重算）**：令 `g(y)=f(Ly)`（`T^4_1`）。`\|g\|_{L^4}=L^{-1}\|f\|_{L^4}`、`\|\nabla g\|_{L^2}=L^{-1}\|\nabla f\|_{L^2}`（`dx=L^4dy`、`\nabla_x=L\nabla_y`）⇒ `R^4` 临界 Sobolev 给 `\|f\|_{L^4}\le C\|\nabla f\|_{L^2}`，**常数 `L`-无关**。零模投影 `\int f=0` 必需（常函数反例）。**`[T]` 维持。**
**`[T]` 17.2 的 `C_{\rm box}`**：固定盒上盒数 `O(1)`、`N,K` 固定 ⇒ `C_{\rm box}=C(1+K)\sqrt N` 与 `a,L` 无关；环面 vs `R^4` 的 `H^{-1}` 范数在 `\int f=0`、固定支撑下等价（IR 零模被去掉），常数 `L`-无关（标准）。**`[T]` 维持。**
**`[T]` 17.4 的 `i`-约定**：`A^{\rm lat}=(1/(ia))\log U`；乘 `i` 是等距 ⇒ 所有范数/协方差逐字不变。**只改书写。`[T]`。**

### 18.5 状态表（r18）

| 件 | 判 | 位置 |
|---|---|---|
| 18.1 中场区域与作用量不足 | **`[T]`** | §18.1 |
| 18.1 `(MF)` 精确命题 | **`[U]`** | §18.1 |
| 18.2 (a) Balaban 多尺度 | **`[U]`** | §18.2 |
| 18.2 (b) 条件化 | **`[U]`**（循环或被 `ext-UV` 吸收） | §18.2 |
| 18.2 (c) 截断/拼接 | **`[U]`**（作用量不足，明确失败） | §18.2 |
| 18.3 中场并入 `ext-UV`（不单列） | **`[T]`**（记账） | §18.3 |
| 18.4 17.1/17.2/17.4 核验 | **`[T]`** | §18.4 |
| `(Cov_short)` / `ext-UV` | **`[U]`**（外部黑箱，文献无逐字定理） | —— |
| **C-3b** | **`[U]`** | —— |

**`[T]` I2/I5 合规**：不引 C-2；`\beta(a)` 不含隙量；无 I5 禁入类；中场多尺度不是矩型/求和规则输入。

---

## §19（r19 追加，按 V-C3B-17 更正）`(Cov_short)+分块` 撤下；`(GD₁)` 作最小充分外部输入

### 19.1 17.2 组合的更正：**点态 `(Cov)` 只控 `|f|`**（`[T]`）

**`[T]` 事实**：`(\mathrm{Cov}_{\rm short})` 是**点态**界 `|\mathrm{Cov}(x,y)|\le C|x-y|^{-2}`；代入
$$\mathbb E|\Phi(f)|^2=\int\!\!\int f(x)f(y)\mathrm{Cov}(x,y)\ \le\ C\int\!\!\int |f(x)||f(y)||x-y|^{-2},$$
右端是**绝对值的核**，不是 `H^{-1}` 的带符号二次型 `\|f\|^2_{H^{-1}}=c\int\!\!\int f f\,|x-y|^{-2}`。**分块引理（17.2）控的是 `\sum_j\|f_j\|_{H^{-1}}`（带符号），且每块只给 `\mathbb E|\Phi(f_j)|^2\le C\|\,|f_j|\,\|^2`——`\|\,|f|\,\|/\|f\|` 无界。**
**`[T]` 方波反例**：`f=\chi(x)\sin(kx_1)`（`\chi` 为尺寸 `R` 的截断）。`\|f\|^2_{H^{-1}}\sim R^4/k^2`；绝对值核 `\sim R^6`；比值 `\sim R^2k^2\to\infty`（`k\to\infty`）。**⇒ 推不出 `\|f\|^2_{H^{-1}}`。**
**`[T]` 结论**：**「`(\mathrm{Cov}_{\rm short})` + 分块」不是最小充分形式，撤下**；分块引理（`[T]` 本身）降为辅助，不上接口。

### 19.2 `(GD₁)`：最小充分外部输入（精确句）

**`[U]` `(GD₁)`**：
$$\exists C<\infty\ \exists\lambda_0>0\ \exists a_0\ \exists L(\cdot):\ \forall f\in C_c^\infty(\mathbb R^4;\mathbb R),\ \int f=0,\ \forall a\le a_0\ \forall L\ge L(a),\ |\lambda|\le\lambda_0:\quad \mathbb E_{\mu}\big[e^{\lambda\Phi_a(f)}\big]\ \le\ \exp\big(C\lambda^2\|f\|^2_{H^{-1}}\big).$$
**`[T]` `(GD₁) ⇒ (Cov)` 与 `H^{-1}` 界**：`\lambda`-展开的 `\lambda^2` 系数给
$$\mathbb E[\Phi_a(f)^2]\ \le\ 2C\|f\|^2_{H^{-1}}\qquad(\text{带符号 }f,\ \int f=0),$$
即 `(GD₁)` **直接**给所要的二次型界（不需要点态/绝对值的中间步）；高阶矩由 `\lambda`-展开给出 `n^{n/2}`（§2）。
**`[T]` `(\mathrm{Cov}_{\rm short})` 的角色**：只用于**大场/点态分析**（13.2／17.3 的局部估计），**不单独上接口**；它推不出 `H^{-1}`（19.1）。
**`[T]` `(GD₁) ⇒ (Cov)` 的方向**：把 `(GD₁)` 在 `\lambda=0` 展开得 `\mathrm{Var}` 的二次型界；**点态 `(Cov)` 不是 `(GD₁)` 的推论，也不是它的充分替代**（反方向不成立）。

### 19.3 18.3 末句的更正：`(MF)` 的「等价点态协方差」不成立

**`[T]` 作废**：18.1 末的「等价点态协方差 `|\mathrm{Cov}_{\mu(\cdot|M)}|\le C|x-y|^{-2}`」**作废**——指数矩/二次型 ⇒ 点态不成立（19.1 的同一理由），点态 ⇒ 二次型也不成立。
**`[U]` `(MF)` 的正确形式**（条件二次型/指数矩）：
$$\sup_{\int f=0,\ \|f\|_{H^{-1}}\le1}\ \mathbb E_{\mu(\cdot\mid\mathcal M)}\big[\Phi_a(f)^2\big]\ \le\ C\qquad(\text{或同形式的条件 }(\mathrm{GD}_1)).$$
**`[T]` `(MF)` 的等级**：仍 `[U]`；但作为条件测度陈述比全测度界强，**不必上接口**；若 `(GD₁)` 作外部黑箱，`(MF)` 在其内部（18.3 的并入判定不变）。

### 19.4 §13/§14 的 Schur 自纠

**`[T]` 更正**：§13.1.2 / §14 里用「点态 `(Cov)` + Schur 检验 ⇒ `H^{-1}`」的写法**不成立**（同一符号问题：Schur 给的是绝对值核的界）。**直接给 `H^{-1}` 界的是 `(GD₁)` 的二次型**；点态 `(Cov)` 只用于局部/大场分析。**`(GD₁)` 的 `[U]` 等级不变。**

### 19.5 `ext-UV` 的最终精确形式

**`[U]` `ext-UV`** = 规范固定 Wilson 测度在 `d=4`、纯 `SU(2)`、无质量项、轴向规范、`\beta=\beta(a)` 沿 AF 轨迹、`L` 一致下的 **Gaussian domination `(GD₁)`**（§19.2 的精确句）。**它是唯一的 UV 外部黑箱**；`(\mathrm{Cov}_{\rm short})`、`(MF)`、分块引理都是它的**内部/辅助**，不再单列接口。**文献官判：Bałaban 系列只「纲领层部分支持」、定向检索 0 命中 ⇒ `ext-UV` 无可逐字引用的定理。**
**`[T]` 依赖图**：I1（C-2 rate）/ `ext-UV`（(GD₁)）/ `ext-CE3`（K–P）/ `ext-blocking`（块化）**四条外部输入分列，不合并**。

### 19.6 状态表（r19）

| 件 | 判 | 位置 |
|---|---|---|
| 19.1 点态 `(Cov)` 只控 `\|f\|` | **`[T]`** | §19.1 |
| 19.1 方波反例 | **`[T]`** | §19.1 |
| 19.1 「`(\mathrm{Cov}_{\rm short})`+分块」最小充分 | **`[T]` 作废** | §19.1 |
| 19.2 `(GD₁)` 精确句 | **`[U]`**（外部） | §19.2 |
| 19.2 `(GD₁)⇒` 二次型/`H^{-1}` | **`[T]`** | §19.2 |
| 19.3 `(MF)` 点态等价 | **`[T]` 作废** | §19.3 |
| 19.3 `(MF)` 条件二次型形式 | **`[U]`** | §19.3 |
| 19.4 Schur 自纠 | **`[T]`** | §19.4 |
| 19.5 `ext-UV` 最终形式 = `(GD₁)` | **`[U]`**（外部，无逐字定理） | §19.5 |
| **C-3b** | **`[U]`** | —— |

**`[T]` I2/I5 合规**：不引 C-2；`\beta(a)` 不含隙量；无 I5 禁入类；`(GD₁)` 不是矩型/求和规则输入（它是指数矩/UV 稳定性）。
