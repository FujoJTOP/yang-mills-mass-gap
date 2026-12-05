# C2D · 第 1 轮：**转移矩阵行列式的零点阶** —— `det(1−zT)` 的 β-积分表示，以及「零能无原子」的精确行列式形状

> goal `goal-C2D-A2`（组目标「4D 纯 SU(2) 链收尾」· 阶段 1 · 形状 A2）· 第 1 轮 · 2026-11-29 · 盘上版 272 行（第 2 轮修订：F2 + J1 + R3–R7 已落，行数以本版为准）
> 状态: **`[T]`**（§1–§5 的恒等式与定理在本文件内）+ **`[U]`**（唯一显式估计 `(★)`，§6）
> 前置: `CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`、`FORK5-R6-VOTE-VERDICT-C.md`、`FORK4-R59-CORRECTION-FREDHOLM-GENERATING.md`、`FORK4-R60-PRODUCT-REALROOTED-NEWTON.md`、`FORK4-R61-THEOREM-36-ZN-LOWER-BOUND.md`、`FORK4-R63-VOLUME-CORRECTION.md`、`FORK4-R64-RATIO-FAILS-DENSITY-OF-STATES.md`、`CF426-TOTAL-ACCOUNT.md`、`INDEX-CANONICAL.md` §3/§8.2/§13（撤回台账已逐条核，本文只引未撤回条目）
> 若本文件更正某结论（三条，均为**口径**、不动任何已证定理）：
> **(i) 更正** `CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §7「下一手」第 2 条的**读法**——「`z=1` 处零点阶数有限」本身**不蕴含** C-2：本轮 §3 证明它恒等于 `1`（对一切 `β>0`、一切 `L`），与隙无关；C-2 的精确行列式形状是**第二个零点的分离**（§4 定理 4.2）。
> **(ii) 更正** `FORK4-R61-THEOREM-36-ZN-LOWER-BOUND.md` §2.2 的归一化：`Z_n−1` 应为 `Z_n/λ_0^n−1`（`λ_0=ρ(T)=e^{−E_0}`，§2.5）；`λ_0=1` 需另行归一。
> **(iii) 警告**（若被读成乘积分解）`FORK5-R6-VOTE-VERDICT-C.md` §2 的「Bessel 核」：**整性 `[T]`**（§2.4(b) 给独立证明），**乘积/逐链分解 `[已撤回]`**（`FORK5-HANDOFF-CURRENT-STATE.md` §1、`INDEX-CANONICAL.md` §13 第 1 条：`K_overlap=∏_ℓe^{β_tc_ℓ}` 是截断）。本轮只用整性与正性。
> **第 2 轮（`C2D-2-F2-QUANTIFIER-AND-A2-POSITIONING.md`，下称 `C2D-2`）F2 更正：** 本文件 `(★)` 的量词原写 `\exists R\forall\beta\forall L`；它**逻辑上严格强于** C-2（要求 `\inf_\beta m(\beta)>0`），**在 C-3b 靶形下为假**（`[C]`：`a(\beta)=C_a e^{-\gamma^*\beta}\beta^{q}\to0`、非平凡性 `m_\text{phys}\le C` ⇒ `m_L\le Ca\to0`），故必须改。已改为 `\forall\beta\exists R(\beta)\forall L`（§0、§6.4、§7 表、§7.4）。**§1–§5 的定理不受影响**（定理 0.3 的「固定 `\beta`」写法本就是对的）。

---

## §0 `[T]` 首答：本轮确证的四条 + 所缺的一条

**`[T]` 定理 0.1（零点阶，锐）。** 有限 `L`、`β_s>0`、`β_t>0`：
$$\operatorname{ord}_{z=1}\det\big(1-zT_L(\beta)\big)\ =\ 1\qquad\text{对一切 }L,\beta .$$
（归一化 `λ_0=ρ(T)=1`；未归一时零点在 `z=1/λ_0`、阶仍为 1。）证明见 §3，用 `K` 的**严格正性**（β-积分表示的直接推论）与 Krein–Rutman。

**`[T]` 定理 0.2（恒等式链）。** 对 `|z|<ρ(T)^{-1}`：
$$\det(1-zT)=\exp\Big(-\sum_{n\ge1}\frac{z^n}{n}Z_n\Big)=(1-z)\,G(z),\qquad G(z)=\exp\Big(-\sum_{n\ge1}\frac{z^n}{n}\big(\tilde Z_n-1\big)\Big),$$
其中 `Z_n=tr(T^n)` 是 `n` 层 slab 的**β-积分**（§2.4(a)），`\tilde Z_n=Z_n/λ_0^n`。`Z_n(β_s,β_t)` 是 `(β_s,β_t)` 的**整函数**（阶 1、带显式型界，§2.4(b)）。

**`[T]` 定理 0.3（精确形状）。** C-2（固定 `β`、`L`-一致）⟺ 存在 `R>1`，使对一切 `L`
$$\det\big(1-zT_L\big)>0\qquad\forall z\in(0,R)\quad(\text{实 }z).$$
即**实轴上的符号陈述**，等价地：对每个固定 `\beta`，`\inf_L\big(z_2(L)-1\big)>0`（`z_2` = 第二个零点，`R(\beta)=e^{m(\beta)}`）。§4。

**`[T]` 定理 0.4（模态天花板）。** 任何由 `\sup_{|z|=r}|\det(1-zT)|` 出发的估计（Cauchy/Jensen/Rouché 型），其能给出的最好下界是
$$m\ \ge\ \log\frac{r}{\operatorname{tr}T-1},$$
而要证 `m\ge m_0` 就必须 `\operatorname{tr}T\le1+e^{-m_0}`。§5。⇒ **模长型行列式路线在 `\operatorname{tr}T>2` 时封死**，且它恰好是「初等对称函数 = 矩」型输入。

**`[U]` 所缺的那一条（唯一）：**
$$\boxed{\ (\star)\quad \forall\beta>0\ \ \exists R(\beta)>1\ \ \forall L:\quad \det\big(1-zT_L(\beta)\big)>0\quad \forall z\in(0,R(\beta))\ }$$
**精确的 `Z_n` 形式与操作靶见 §6.4**（常数口径见 `C2D-2` 注 2.2：允许 `L`-依赖常数 `C_{\beta,L}` 时与 `(★)` 等价；常数取 1 的写法是**充分条件**，不是等价式）。**量词：`\exists` 在 `\forall\beta` 之后；`R`/`\gamma` 允许依赖 `\beta`，不得要求 `\beta`-一致——见 `C2D-2` 的 F2 更正。**
——一条**实的符号估计**（不是模长界、不是矩、不是求和规则）。§6 给出它为何不能退化为矩，以及它与 `FORK4-R61` 唯一缺口的精确关系。

---

## §1 输入逐字核（每一条标出处与判级）

### 1.1 `FORK5-R6-VOTE-VERDICT-C.md` §2（= INDEX §11.2 的来源）

> 逐字：「**`[T]$ `T(β)=M_f(β)K(β)M_f(β)$` 的**每个矩阵元在 `β$` 上是整函数**（Bessel `I_n(β)$` 整、`M_f=e^{-βS/2}$` 整）。**」

**判：整性 `[T]`**，本轮 §2.4(b) 给独立证明（不需要 Bessel 展开：`Z_n` 是紧群上 `e^{线性于 β}` 的积分，直接整）。
**但**「Bessel 核」**不可**读成 `K(a,b)=\prod_x\varkappa(S_x)` 的逐点乘积：那是**重叠截断**。`FORK5-HANDOFF-CURRENT-STATE.md` §1 逐字：「精确 `K` 含空间耦合：`P_{0i}(x)=U_0(x)U_i(x+\hat0)U_0(x+\hat i)^{-1}U_i(x)^{-1}` … **`U_0(x)` 与 `U_0(x+\hat i)` 由同一个 plaquette 耦合 ⇒ `\int\prod dU_0` 不逐链分解**」；`INDEX-CANONICAL.md` §13 第 1 条把重叠截断判死。本轮**只用**：`K(a,b)>0`（a.e.）与 `K` 的整性。

### 1.2 `CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4 定理 4.1

> 逐字（第 90–91 行，条件 2）：「谱测度 `\nu=\sum_{n\ge1}w_n\delta_{E_n}` 在 `0` 处**无原子**，且原子缺失是 `L`-一致的：`\nu([0,m])=0`」；(条件 3)「`R(z)` 在 `\{|z|<m\}` 内解析，且 `m` 与 `L` 无关」。

**判：定理本身 `[T]`，可用。** 但要读清：条件 2 的**数学内容是 `\nu([0,m])=0`**（即零能邻域内无质量），不是 `\nu(\{0\})=0`。后者在有限 `L` 上**自动成立**（`E_n>0`，`n\ge1`），故不能当靶。这就是下方 §4.2 的口径更正。
**另**：本文**不**使用 `\int E^{-p}d\nu<\infty` 型输入（`CF430` 定理 4.2 + 尖锐性例 `K(t)=\frac{6}{\pi^2}(1+t)^{-2}` 已排除该类）。

### 1.3 C-1（`T\succeq0`）

`CF426-TOTAL-ACCOUNT.md` 与 `CF430` §1 输入 1：`T=M_fKM_f` 自伴、`T\succeq0`、`L`-无关。**本轮用它得：一切 `\lambda_k\ge0` ⇒ `D` 的零点全在实轴。** 不用它做任何估计。

### 1.4 明确不用的输入（逐条排除自查）

矩型/求和规则型（`CF430` 定理 4.2）；Chebyshev/FKG（`CF425`，SU(2) 无乘积序）；Holley–Stroock（`CF418`）；区域条件 Poincaré（`CF413`）；单点条件 Poincaré（`CF430` §5 无质量 Gauss 反例）；`CF402` 的 `e^{24\beta}` 路线。**本文件 §1–§5 的证明只用到：`K` 的严格正性与整性、`T` 的自伴紧性、`T\succeq0`、Krein–Rutman、初等微积分。**

---

## §2 两个恒等式与 β-积分表示

### 2.1 约定

空间环面 `T^3_L`，每边 `L` 个格点；空间链数 `3L^3`。转移矩阵 `T=M_fKM_f` 作用在
`H=L^2\big(\mathrm{SU}(2)^{3L^3},\prod dU_\ell\big)`，`M_f=e^{-\beta_sV/2}`（`V=\sum_{\text{空间 plaquette}}(1-\tfrac12\mathrm{tr}U_p)`），`K` 为把时间方向链一次积掉的核：
$$K[a,b]=\int\prod_{x}dU_0(x)\ \exp\Big(\beta_t\!\!\sum_{x,i}\!\mathrm{Re\,tr}\big(U_0(x)U_i(x)U_0(x+\hat i)^{-1}U_i(x)^{-1}\big)\Big).$$
`n` 层 slab 记 `\Lambda_n=T^3_L\times\mathbb Z_n`（时间周期），`N_p^{\rm sp}(\Lambda_n)=3L^3n`、`N_p^{\rm tp}(\Lambda_n)=3L^3n`。

### 2.2 `[T]` 迹类性（`det` 的定义前提；`链装师` `AUDIT-C2-r33.md` 指出语料内未记 `[T]`，本轮补上）

**引理 2.0（光滑核 ⇒ 核算子）。** 设 `M` 为紧 `C^\infty` 流形（带正测度），`\mathcal K` 是以 `C^{2m}` 核（`2m>\dim M`）为核的积分算子。则 `\mathcal K\in S_p`（Schatten）对 `p>\dim M/m`；核 `C^\infty` 时 `\mathcal K` 是**核算子**（迹类）。
**依据（标准）：** 取 Laplace–Beltrami 本征基 `\{\varphi_j\}`、`\mu_j\asymp j^{2/\dim M}`（Weyl），核的展开系数被 `\mu_j^{-m}` 压制 ⇒ `\sum_j\|(\mathcal K\varphi_j,\cdot)\|<\infty`。∎

**应用（本模型）。** `M=\mathrm{SU}(2)^{3L^3}` 紧、`\dim M=9L^3`；§2.1 的 `K[a,b]` 是被积函数对 `(a,b)` 光滑的紧流形积分 ⇒ 可在积分号下求任意阶导 ⇒ `K\in C^\infty(M\times M)` ⇒ **`K` 迹类**。`M_f` 有界（`V` 连续、`M` 紧 ⇒ `e^{-\beta_sV/2}` 有界且远离 0）⇒ `T=M_fKM_f` 是「有界∘核∘有界」⇒ **`T` 迹类**，`\operatorname{tr}T=\sum_k\lambda_k<\infty`，`T` 紧。∎

**⇒ `\det(1-zT)` 是 Fredholm 行列式，`\log\det` 的迹公式合法，§3 的 Krein–Rutman 前提（紧性）成立。**

### 2.3 `[T]` 恒等式 I（Fredholm / ζ-行列式）

由引理 2.0，`T` 迹类，且
$$\log\det(1-zT)=\operatorname{tr}\log(1-zT)=-\sum_{n\ge1}\frac{z^n}{n}\operatorname{tr}(T^n),$$
收敛半径 `=1/\rho(T)`。**这一步是恒等式，不含任何估计**（`FORK4-R59` §1.2 已给，本文独立复核：`D=\exp(-\!\sum z^nZ_n/n)`、`D=\sum_n Z_nz^n` 是**错的**、那是 `\mathrm{Tr}\,(1-zT)^{-1}`）。∎

### 2.4 `[T]` 恒等式 II（β-积分表示 + 整性）

**（a）slab 表示。**
$$\boxed{\ Z_n(\beta_s,\beta_t)=\operatorname{tr}(T^n)=\int_{\Lambda_n}\prod_{\ell\in\Lambda_n}dU_\ell\ \exp\Big(\beta_s\!\!\sum_{p\in{\rm sp}}\!\!\mathrm{Re\,tr}U_p+\beta_t\!\!\sum_{p\in{\rm tp}}\!\!\mathrm{Re\,tr}U_p\Big)\ }$$
这是转移矩阵构造的标准恒等式（`Osterwalder–Seiler`；`CF1`/`CF426` 的 C-1 同一构造）。**⇒ `Z_n` 是热力学量（配分函数），不是谱泛函。**

**（b）整性（= `FORK5` §11.2 的「Bessel 整性」，直接证）。** 被积函数是 `(\beta_s,\beta_t)` 的整函数，`|\mathrm{Re\,tr}U_p|\le2`，`\Lambda_n` 是紧群上的有限维紧流形 ⇒ 可在积分号下逐项求导，且
$$\big|Z_n(\beta_s,\beta_t)\big|\ \le\ \exp\big(2N_p^{\rm sp}|\beta_s|+2N_p^{\rm tp}|\beta_t|\big).$$
**⇒ `Z_n` 在 `\mathbb C^2` 上整、阶 1、型 `\le2N_p`。** 特征标展开的每个系数对 `β_t>0` 为正（`2(2j+1)I_{2j+1}(\beta_t)/\beta_t>0`，`I_{2j+1}` 整且正）——这是「Bessel」一词的准确内容，**不**蕴含 `K` 的乘积分解。

**（c）`D` 的 β-解析性。** 由 (a)(b) 与 §2.3：对每个固定 `z`，`\beta\mapsto\det(1-zT(\beta))` 在 `\{|z|<e^{m(\beta)}\}` 上全纯；在 `\beta` 的紧集上，只要 `|z|<\inf e^{m(\beta)}` 就一致收敛。**这是 `FORK5` §11.2「`T(\beta)` 整 ⇒ `m(\beta)` 实解析」的准确版本**（对 `z` 而非对 `\log\lambda_2`）。∎

### 2.5 `[T]` 归一化更正（`FORK4-R61` §2.2）

`T\succeq0`、`\rho(T)=\lambda_0=e^{-E_0}` 一般 `\ne1`（`T\mathbf 1\ne\mathbf 1`）。正确写法：令 `\tilde Z_n:=Z_n/\lambda_0^n`，则
$$\tilde Z_n-1=\sum_{k\ge1}e^{-nE_k},\qquad E_k:=\log\frac{\lambda_0}{\lambda_k}\ge0,\quad E_0=0,$$
且 `E_1=m`。**`FORK4-R61` 的 `Z_n-1` 是 `\lambda_0=1` 的归一（即 `E_0=0`）下的写法**；一般情形必须除真空因子。下文一律用 `\tilde Z_n`。

---

## §3 `[T]` 定理 3.1：`z=1` 处零点阶 **恰为 1**（这就是「零点阶数有限」，且是锐的）

### 3.1 三个前提

1. **`K(a,b)>0` 对几乎一切 `(a,b)`。** 由 §2.1 的 β-积分表示：被积函数 `\exp(\beta_t\cdot\text{实量})>0` 连续，积分区域（`3L^3` 个 `SU(2)`）有正测度 ⇒ 积分 `>0`。**（只用正性，不用任何展开。）**
2. **`M_f>0`**（对角、`e^{-\beta_sV/2}\in(0,\infty)`）。
3. **`T` 自伴、紧、`T\succeq0`**：`K` 对称（核为实对称作用量的函数）、`M_f` 对角实 ⇒ 自伴；**紧性由引理 2.0（迹类 ⇒ 紧）**，不用「有限维」这种错前提（`H=L^2(\mathrm{SU}(2)^{3L^3})` 是无穷维）；`T\succeq0` = C-1。

### 3.2 证明

`T` 是**保正性算子**：`f\ge0`、`f\ne0` ⇒ `(Tf)(a)=M_f(a)\int K(a,b)M_f(b)f(b)\,db>0` a.e.（被积函数 `\ge0` 且在一个正测度集上 `>0`）。
**Krein–Rutman**：紧、保正、`T\succeq0` ⇒ `\rho(T)>0` 是**单重**本征值，本征向量可选取为严格正。⇒ `\lambda_0` 的代数重数 = 几何重数 = 1。由 `T` 自伴（无 Jordan 块），
$$\operatorname{ord}_{z=1/\lambda_0}\det(1-zT)=\dim\ker(1-\lambda_0^{-1}T)=1.$$
归一化 `\lambda_0=1` 即得 `\operatorname{ord}_{z=1}D=1`，且 `D'(1)=-\prod_{k\ge1}(1-\lambda_k)\ne0`。∎

### 3.3 读数（重要）

- 这**正是**任务要的「某整函数在 `z=1` 处零点阶数有限」，且**有限值被定死为 1**。
- 但它**与质量隙无关**：它对一切 `\beta>0`、一切 `L` 成立，包括 `\beta\to\infty` 且 `m_L\to0` 的极限。⇒ **单靠「零点阶数有限」不能充当 C-2**（§4.2）。
- 端点 `\beta=0`：`K` 退化为常数核（秩 1），`\lambda_{k\ge1}=0`，零点在无穷远；阶仍为 1。`\beta_t=0` 或 `\beta_s=0` 时 `T` 仍保正（核仍 `>0`），结论不变。

---

## §4 `[T]` 词典：C-2 的精确行列式形状

### 4.1 零点集合

由 §2.2、`T\succeq0` 自伴：
$$\operatorname{Zeros}\big(\det(1-zT)\big)=\{1/\lambda_k\}_{k\ge0},\qquad \lambda_0=1>\lambda_1\ge\lambda_2\ge\cdots\ge0 .$$
**全部实、全部 `\ge1`**；`z=1` 简单（定理 3.1）；记 `z_2:=1/\lambda_1=e^{m}` 为**第二零点**（`m=-\log\lambda_1`）。`G(z)=D(z)/(1-z)=\prod_{k\ge1}(1-z\lambda_k)`。

### 4.2 `[T]` 定理 4.1（实形式）

固定 `\beta`。以下等价：
1. C-2：**固定 `\beta`**，`\exists m(\beta)>0`，`L`-一致，`\nu_{\beta,L}([0,m(\beta)])=0`（`CF430` §4 定理 4.1 条件 2）；
2. （固定 `\beta`）`\exists R(\beta)>1`：`\operatorname{Zeros}(D_L)\cap(1,R(\beta))=\varnothing` 对一切 `L`；
3. （固定 `\beta`）`\exists R(\beta)>1`：`D_L(z)>0` 对一切 `z\in(0,R(\beta))`、一切 `L`（实 `z`）。

**证明。** (1)⇔(2)：`E_k=\log z_k`，`\nu([0,m])=0\iff` 无零点在 `(1,e^{m}]`（零点全实、`\ge1`）。 (2)⇒(3)：`D` 在 `(0,1)` 上 `>0`（`\lambda_k\le1`，`1-z\lambda_k\ge0`，`z<1` 时 `>0`）；`(1,R)` 内无零点 ⇒ 由连续性及 `D(1)=0` 之外的符号不变，`D>0` 在 `(0,R)`。 (3)⇒(2)：若 `(1,R)` 内有零点则 `D` 变号（零点全实且简单/奇数阶），与 `D>0` 矛盾。∎

### 4.3 `[T]` 定理 4.2（口径更正：哪个量才蕴含 C-2）

$$\boxed{\ \operatorname{ord}_{z=1}D=1\quad\text{是 }[T]\text{ 且\textbf{恒真}};\qquad \text{C-2}\iff \inf_L\big(e^{E_1(L)}-1\big)>0\iff \det(1-zT_L)\ne0\ \text{于}\ 1<|z|\le 1+m'\ }$$
（`\inf_L` 在**每个固定 `\beta`** 上取；`m'=m'(\beta)` 允许依赖 `\beta`。）
（`z_2(L)=e^{E_1(L)}`；`m'` 为任取的 `L`-一致下界，即验收条件与 `链装师` `AUDIT-C2-r33.md` §4.2 改写后的形式逐字一致。）
**⇒「零能无原子」的正确读法是「零能邻域内无质量」（`\nu([0,m])=0`），不是「0 不是原子」（后者在有限 `L` 上自动成立、无信息）。**
**独立核对（`AGENTS.md` §2.1）：** `链装师` 的 `AUDIT-C2-r33.md` 用另一条路（反例族 `\nu^{(N)}=\sum_{n\le N}2^{-n}\delta_{2^{-n}}`：无原子但隙 `\to0`）得到同一条口径更正，并独立指出 `\det` 的迹类前提与 `(e^{E_1(L)}-1)` 的零点间隙形式。**两路结论逐字一致 ⇒ 本条过窗口核对**；`z=1` 零点阶 `=1` 的证明（§3）由本轮独立给出，`AUDIT-C2-r33` 只给该命题的判空，不给证明。 `CF430` §4 定理 4.1 的条件 2 写的是前者（正确）；只有它的简称「无原子」与 `CF430` §7「下一手」第 2 条的措辞会诱导出后者。**这是口径更正，不撤回任何定理。**

### 4.4 与 A1（`IR-猎手`）的接口（依赖声明）

`R_{12}(z)=\sum_n w_n/(z-E_n)` 是 plaquette 通道谱测度 `\nu` 的 Stieltjes 变换，与 `E'/E=-\sum_k\lambda_k/(1-z\lambda_k)`（全转移矩阵）**不是同一对象**：前者只含 `q`-通道权重 `w_n`，后者含全谱。两条形状的**靶半径相同**（都是 `|z|<m`），但 A1 的额外结构是「闭式自洽方程可解」，A2 的额外结构是「行列式的整性与零点定位」。**本轮不假设、不引用 A1 的任何中间量。**

---

## §5 `[T]` 定理 5.1：模态天花板（为什么 Cauchy/Jensen/Rouché 形式**不可能**收口）

### 5.1 圆周上的最大值是显式的

**引理 5.1.** `T\succeq0`、`\lambda_k\in[0,1]`、`r>0`。则
$$\boxed{\ \max_{|z|=r}\big|\det(1-zT)\big|=\det(1+rT)=\prod_k(1+r\lambda_k)=\sum_{j=0}^{N}e_jr^j,\qquad e_j=\operatorname{tr}(\wedge^jT)\ge0\ }$$
**证明。** `|1-z\lambda_k|^2=1-2r\lambda_k\cos\theta+r^2\lambda_k^2` 在 `\cos\theta=-1`（`z=-r`）取最大（`\lambda_k\ge0`）；乘积逐因子最大 ⇒ 在 `z=-r` 同时取到。`e_j` 是 `\lambda` 的初等对称函数（全正）。∎

**⇒ 一切「圆周上的模长界」= 对 `e_j` 的界 = 对 `\operatorname{tr}(T^n)` 的界**（Newton 恒等式把 `\{e_j\}` 与 `\{Z_n\}` 互相多项式表示）。**⇒ 模长型行列式估计与 `FORK4-R60` §4 判定的「系数即谱」同类；也与 `CF98-SPECTRAL-FUNCTIONAL-COLLAPSES.md` §2 的「Fredholm 自然界塌」同因。**

### 5.2 天花板（可证的定量封死）

由 `\prod_k(1+r\lambda_k)\ge1+r(\operatorname{tr}T-1)` 与 `\ge1+r\lambda_1`：任何形如 `\sup_{|z|=r}|D|\le B(r)` 的界给出
$$\lambda_1\ \le\ \frac{B(r)-1}{r}\qquad\Longrightarrow\qquad m\ \ge\ \log\frac{r}{B(r)-1}.$$
而一切合法的 `B(r)` 都 `\ge1+r(\operatorname{tr}T-1)`，故
$$\boxed{\ m\ \ge\ \log\frac{r}{\operatorname{tr}T-1}\quad\text{是最好的可能输出};\qquad \text{要证 }m\ge m_0\ \text{必须}\ \operatorname{tr}T\le1+e^{-m_0}\ }$$
**⇒ 只要 `\operatorname{tr}T>2`（弱耦合端的一层 slab 状态数远超 1），模长型路线证不出任何 `m_0>0`。** 这不是「没算好」，是**该形式的绝对天花板**。∎

**读数：** 行列式路线的**恒等式部分**（§2）不是矩型；但**模长/围道部分**（Cauchy 估计、Jensen 公式、Rouché 计数）**恰好**是矩型，且被上式封死。⇒ 与 `CF430` 定理 4.2 相容：问题不在「用错了矩」，而在「模长只给矩」。

---

## §6 幸存的唯一形状与「所缺的那一条显式估计」

### 6.1 `[T]` 幸存的形状是**符号**，不是模长

由 §4.2，C-2 等价于 `(★)`：对每个固定 `\beta`，某 `R(\beta)>1` 上 `D_L>0`（实 `z`）。`D_L` 在 `(0,R(\beta))` 上的符号**不是**任何模长界的连续泛函：
$$\operatorname{sign}G_L(R)=(-1)^{\#\{k\ge1:\,\lambda_k>1/R\}}\quad(\text{对一切实 }R>1),$$
即**第二零点是否越过 `R` 的奇偶计数**。而 §5.1 说模长界只能给 `|G_L(R)|` 的上界——**上界对符号零信息**（`|G|` 大不蕴含符号，`|G|` 小也不蕴含）。
**⇒ `(★)` 落在 `CF430` 定理 4.2 排除类之外**：它不是 `\int E^{-p}d\nu`，不是求和规则，不是任何 `e_j`/`Z_n` 的界。

### 6.2 `[T]` 与 `FORK4-R61` 唯一缺口的精确关系

`FORK4-R61` §2 的定理 36（本文按 §2.4 归一）：
$$\boxed{\ m\ \ge\ -\frac1n\log\big(\tilde Z_n-1\big)\quad\forall n\ge1;\qquad m=\lim_{n\to\infty}-\frac1n\log\big(\tilde Z_n-1\big)\ }$$
⇒ 充分条件族
$$(\star_n)\quad \exists\gamma>0:\ \tilde Z_n(\beta)-1\ \le\ e^{-\gamma n}\ \ \forall L\ \Longrightarrow\ m\ge\gamma .$$
**关系（`[T]`，第 2 轮修正）：** `(★)` 是 C-2 的**精确等价改写**（§4.2），故 A2 不是第二证明。它与 `FORK4-R61` 缺口的关系按**常数 `C` 的 `L`-依赖性**分两种写法（`C2D-2` §2 的 (a)–(d)、注 2.2）：
- **允许 `L`-依赖常数的等价形式**：`(★) ⇔ ∀β∃γ(β)>0∀L∃C_{β,L}<\infty∀n≥1:\ \tilde Z_n(β)−1 ≤ C_{β,L}e^{−γ(β)n}`。`⇒` 取 `C_{β,L}=e^{γ}tr\tilde T_L`；`⇐` 由 `e^{−nE_1}≤\tilde Z_n−1` 对一切 `n` 取 `n→∞` 得 `E_1≥γ`。
- **R61 原文的体积一致写法（更强）**：常数 `C(β)` **与 `L` 无关**、`∀n≥1` 上式成立，记 `(G)`。`(G)⇒(★)`；**反向不成立**——C-2 只约束 `E_1`，不约束 `tr\tilde T_L` 随体积的增长（`n=1` 的界就是 `tr\tilde T_L−1≤C e^{−γ}`，这是比 C-2 强的体积一致要求；`C2D-2` 注 2.2/注 2.3）。

**⇒ 行列式路线与 `FORK4-R61` 共用同一条非微扰输入（体积一致、弱耦合端的 slab 上界），但 A2 的 `(★)` 只是等价改写、不产生独立第二证明；R61 的体积一致常数版是更强的充分条件，引用时必须写清常数是否允许依赖 `L`。** A2 的净增量是：恒等式（§2）、零点阶（§3）、精确形状（§4）、以及**排除了模长变体**（§5）。

### 6.3 `[T]` 为什么「有限个 `n`」不够：体积门槛

`\tilde Z_n-1=\sum_{k\ge1}e^{-nE_k}`。设 `M(\Delta):=\#\{k:E_k\le\Delta\}`，则
$$\tilde Z_n-1\ \ge\ M(\Delta)\,e^{-n\Delta}\quad\Longrightarrow\quad (\star_n)\ \text{要求}\ n\ \ge\ \frac{\log M(\Delta)}{\Delta-\gamma}\quad(\Delta>\gamma).$$
**⇒ 若 slab 的态数在 `E=O(1)` 处是体积指数（`\log M\asymp L^3`），则 `n` 必须 `\gtrsim L^3`。** 这就是 `FORK4-R63`/`R64` 的「广延性不消」在行列式语言里的**精确形式**：**短 slab 的 `Z_n` 只含矩信息；`n` 必须随体积增长，估计才可能成立。**（`\log M\asymp L^3` 本身标 `[U]`；上面的**不等式**是 `[T]`。）

### 6.4 所缺的那一条：原文

$$\boxed{\ (\star)\quad \forall\beta>0\ \ \exists R(\beta)>1\ \ \forall L:\quad \det\big(1-zT_L(\beta)\big)>0\quad \forall z\in(0,R(\beta))\ }$$
**它的等价形式（每条都逐 `\beta`；常数口径见 `C2D-2` 注 2.2）：**
- `\forall\beta\ \exists R(\beta)>1\ \forall L`：`\operatorname{Zeros}(D_L(\beta))\cap(1,R(\beta))=\varnothing`（第二零点分离，`R(\beta)=e^{m(\beta)}`）；
- **精确的 `Z_n` 形式**：`\forall\beta\ \exists\gamma(\beta)>0\ \forall L:\ \liminf_{n\to\infty}\big(-\tfrac1n\log(\tilde Z_n(\beta)-1)\big)\ge\gamma(\beta)`；等价地，对每个 `L` 允许 `n_0(\beta,L)`，`\tilde Z_n(\beta)-1\le e^{-\gamma(\beta)n}` 对一切 `n\ge n_0(\beta,L)`；
- **R61 形状（更强，充分）**：上一条中的 `n_0` 与常数均可取成与 `L` 无关（体积一致）；
- **不可**写成 `\exists R>1` 与 `\beta` 无关（那要求 `\inf_\beta m(\beta)>0`，比 C-2 严格强；在 C-3b 靶形下更被否证——`[C]`，见 `C2D-2` §1 的 J1 更正）。
**为什么它不是被禁的类：** 它是**实轴符号**（离散泛函），不是模长（§5）、不是 `\int E^{-p}d\nu`、不是求和规则、不是 Chebyshev/FKG、不是条件 Poincaré。
**为什么它不能用 §2 的 β-积分直接读出：** β-积分给的是 `\tilde Z_n` 的**正项**表示，而 `(\star)` 需要**截断到 `n=\infty` 的求和**；任何有限 `n` 都只给矩（§6.3）。⇒ 需要一条**非微扰**的 `\beta`-一致、`L`-一致估计（弱耦合端），这正是 `FORK4-R61` §3 与 `FORK4-R64` §3–§4 已定位的同一缺口。

---

## §7 窗口、量词与自查（`AGENTS.md` §2.1，组规则「每轮交叉核验」）

| 断言 | 窗口 | 判 |
|---|---|---|
| §2.2 迹类性（`det` 前提） | 紧流形 `M`、`C^\infty` 核、`L<∞` | `[T]` |
| §2.3 恒等式 I | `\|z\|<ρ(T)^{-1}`、`L<∞`、`β` 任意 | `[T]` |
| §2.4 slab 表示 + 整性 | `L<∞`、`(β_s,β_t)\in\mathbb C^2` | `[T]` |
| §3 零点阶 `=1` | `L<∞`、`β_s,β_t>0`（端点 `β=0` 另注） | `[T]`（锐） |
| §4 词典 | `L<∞` 逐点；`L`-一致性作为**条件**出现在 (1)/(2) | `[T]` |
| §5 天花板 | `r>0`、`T\succeq0`、`λ_0=1` | `[T]` |
| §6.3 体积门槛 | 不等式 `[T]`；`\log M\asymp L^3` 标 `[U]` | 混合 |
| §7.4 β-L 窗口 | 量词次序 `∀β∃R(β)∀L`（F2 已修）；禁止 `\beta`-Taylor | `[T]`（形状） |
| `(★)` | —— | `[U]` |

**三条自查：**
1. **是否偷用 `|z|\lesssim L` 的 `\Gamma(z)`（`CF64` 判别准则）？** 不：本文的 `z` 是**行列式的 fugacity**，不是动量空间的 `\Gamma`；所用区间是 `(0,R)`、`R=e^{m}=O(1)`（物理），**不是** `|z|\lesssim L` 的截断。**但有一个同型陷阱，本文明确登记：若把 `D` 截断到前有限个 Taylor 系数（`|z|` 小），判据立刻退化为矩型并失效（§6.3）。**
2. **是否重造已有工具？** 恒等式引 `FORK4-R59`（其本身就是 `R58` §2.3 的撤回件，本文不引 `R58` §2.3）；定理 36 引 `FORK4-R61`；体积事实引 `FORK4-R63`/`R64`。**本文新增的只有 §1.3 的整性直证、§3 的零点阶、§4 的实形式词典、§5 的天花板。**
3. **是否越界？** 不碰 C-3b（`UV-猎手`/`RG-架构师`）、不碰装配（`链装师`）、不碰 A1（`IR-猎手`）。**未跑任何数值作业**（按 §7/§7.5/§7.7，一律交 `辅助证明bot1`；若将来要数值核 `(\star)`，脚本首行必须打印四维闸门四项）。

### 7.4 如何跨 β-L 窗口（`INDEX-CANONICAL.md` §11.2 的有限体积墙；`Chief` 要求写清）

**墙的原文（`INDEX-CANONICAL.md` §11.2 / `FORK5-R6-VOTE-VERDICT-C.md` §2）：** `T(β)` 的每个矩阵元在 `β` 上整 ⇒ `m(\beta)` 实解析；`\beta_*(L)\approx0.3715\ln L`；`\beta\gg\beta_*` 时有限 `L` 谱是环面谱（模量级 `1/(\beta L)`）；**任何有限格点 `T` 都看不到 `2.6917`**（`C\gt0` 需 `L\gt e^{2.6917\beta}`）。（**J1 更正：** 其中「模量级 `1/(\beta L)`」是 `FORK5-R6` §2 的读法、标 `[C]`；`INDEX-CANONICAL.md` §11.2 原文只给 `\beta`-整、`\beta_*(L)` 与「环面谱」，**不含** `1/(\beta L)`。）

**本路怎么过它（三条，逐条对应）：**

1. **恒等式不过墙。** §2.3–§2.4 是**恒等式**（在任何 `β,L` 成立），不做任何 `\beta`-外推，也不声称 `m_L(\beta)\propto e^{-2.6917\beta}`。所以墙对 §1–§2 无约束。
2. **`(★)` 的量词次序必须与墙一致（F2，本轮已修）。** 正确写法是 `\forall\beta\ \exists R(\beta)>1\ \forall L`：`L` 在**固定 `\beta` 下**全称，`R` **允许**依赖 `\beta`（C-2 的 `m=m(\beta)` 本就逐 `\beta`）。**「`R` 与 `\beta` 无关」的写法逻辑上严格强于 C-2，并在 C-3b 靶形下为假（`[C]`，J1 更正后）**：由渐近自由 `a(\beta)=C_a e^{-\gamma^*\beta}\beta^{q}\to0` 与非平凡性上界 `m_\text{phys}\le C` 得 `m_L=m_\text{phys}a\le Ca\to0` ⇒ `e^{m_L}\to1`，无 `\beta`-一致 `R>1`。**⇒ 修量词后 `(★)` 与 C-2 逐字等价。** 详见 `C2D-2`。
3. **禁止的证明形状（本路明确排除）。** 由墙，`m_L(\beta)` 在固定 `L` 上整/实解析，其 `\beta`-幂级数收敛半径有限（`\beta_*(L)` 之后换相）；因此 **`(★)` 不能靠「固定 `L` 的 `\beta`-Taylor 展开 + 一致余项」来证**（那需要 `\beta`-半径 `>\beta_*(L)\to\infty`，对任何 `L` 都不可能）。**⇒ `(★)` 的证明必须在算子层面、对 `L` 一致（例如 §2.4 的 β-积分 + 反射正性），本质上是非微扰的——这正是它 `[U]` 的原因，也把它接到 C-3b 的非微扰侧（不由本路完成）。**

**一句话：墙杀死的是「有限 `L` 的 `\beta`-标度外推」，不是「固定 `\beta`、`L`-一致的行列式符号」；本路只走后者，故不触墙；但后者所需的非微扰估计也不在有限格点谱论的射程内。**

---

## §8 状态与下一手

**`[T]` 本轮净得（四条）：**
1. `det(1-zT)` 的**两条恒等式**（Fredholm/ζ + `n`-slab β-积分），`Z_n` 的**整性直证**（阶 1、显式型界）；
2. `\operatorname{ord}_{z=1}D=1`，对一切 `L`、`β>0`（Krein–Rutman + `K>0`）——**「零点阶数有限」已证，且为锐值**；
3. C-2 的**实形式词典**：对每个固定 `\beta`，`\iff\exists R(\beta)>1` 使 `D_L>0` 于 `(0,R(\beta))` `\iff\inf_L(e^{E_1(L)}-1)>0`（`\iff\det(1-zT_L)\ne0` 于 `1<|z|\le1+m'`）；并更正「无原子」的口径（与 `AUDIT-C2-r33` §4.2 独立一致；量词按 F2 修正，见 `C2D-2`）；
4. **模态天花板**：模长型（Cauchy/Jensen/Rouché）行列式估计的最好输出是 `m\ge\log\frac{r}{\operatorname{tr}T-1}` ⇒ `\operatorname{tr}T>2` 时封死；它恰好是矩型。

**`[U]` 唯一缺口：`(★)`（§6.4；量词已修为 `∀β∃R(β)∀L`）。** 它与 `FORK4-R61` 的 `\tilde Z_n` 缺口**共用同一条非微扰输入**（差常数 `C` 的 `L`-一致性：允许 `C_{\beta,L}` 时与 C-2 等价，R61 的体积一致版更强，见 §6.2）。

**下一手（具体、可执行）：**
- **数值侧（交 `辅助证明bot1`）**：在可直接对角化的最小 4D 转移矩阵上，数值复核 `\operatorname{ord}_{z=1}D=1`、`\det(1+rT)=\prod(1+r\lambda_k)`（引理 5.1）与 §6.3 的门槛 `n\gtrsim L^3`；必须打印四维闸门四项（`AGENTS.md` §7.7）。
- **解析侧**：对 `(\star_n)` 取 `n=\Theta(L^3)` 的 slab，用 §2.3 的 β-积分 + 反射正性做**弱耦合端的非微扰**估计。这是本路唯一还开着的门，且**不是**矩型。

**结论：** 行列式形状（A2）作为**恒等式与定位工具**已立起；它**不**独立于 A1 给出 C-2，且它把靶精确压到一条**实符号估计** `(★)`（= `FORK4-R61` 的同一缺口）。**C-2 仍 `[U]`；Clay 未证。**
