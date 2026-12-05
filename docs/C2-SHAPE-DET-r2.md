# C-2 形状 (ii) · 第 2 轮：`det(1−zT)` 的零点阶、通道行列式与 `t_Q`

> goal `goal-C2D-A2`（组目标「4D 纯 SU(2) 链收尾」· 阶段 2 · 形状 A2/(ii)）· 形状 (ii) 第 2 轮（C2D 线累计第 3 件）· 2026-11-29
> 状态: **`[T]`**（§1–§4 的恒等式、零点阶命题、精确关系、盲性定理、截断方向定理）· **`[U]`**（唯一缺口 `(E_det)` = C-2 本体，§3.5）· **收敛判定见 §0.5：形状 (ii) 与 C-2 精确等价，本文不宣称 C-2 进展、不硬凑 `[T]`**
> 前置: `docs/C2D-1-FREDHOLM-ZERO-ORDER.md`、`docs/C2D-2-F2-QUANTIFIER-AND-A2-POSITIONING.md`、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1–§4/§7、`docs/AUDIT-C2-r33.md` §4-C1/C2/§9.5、`docs/AUDIT-THREEFORM-r1.md` §6、`docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` §1/附录 B、`docs/GAP-VAR-2-CURVATURE-CONSTANT-DICTIONARY.md` §0/§4.1/§4.4（回收结论）、`docs/C2-SHAPE-RESOLVENT-r3.md` §0/§3.4/§5/§6（回收结论）、`docs/new-tools-registry.md` §A3、`docs/YANG-MILLS-CONDITIONAL-REDUCTION.md` §5.3、`docs/FORK4-R58-FREDHOLM-ZEROS-7TH-FORM.md` §2.1/§2.2、`docs/FORK4-R59-CORRECTION-FREDHOLM-GENERATING.md` §1/§2、`docs/C2-SHAPE-RESOLVENT-r2.md` §1（只作独立路交叉核，不引用其推导）、`docs/INDEX-CANONICAL.md` §3（31 条撤回台账逐条核；本文引用项无一被撤回；§13 #1 的重叠截断回避）
> 若本文件更正某结论（四条，均为**口径/符号**，不撤回任何定理）：
> **(i)** 更正 `CF430` §7「下一手」第 2 条作为**等价式**的读法：`z=1` 处零点阶有限**不蕴含** C-2；阶恒为 `1`（全谱，§2.2）或 `0`（通道，§2.3），与 `t_Q` 无关。正确形状是**第一个零点的分离**（§2.4–§2.5）。
> **(ii)** 更正 `C2D-1` §4.2(3)/§6/§6.4 与 `C2D-2` §2(c) 的符号：`D(z)=det(1−zT)` 在 `z=1` 有零点，`D>0` 于 `(0,R)` **不成立**（`z>1` 时 `D<0`）。正确写法：`G(z):=D(z)/(1−z)=∏_{k≥1}(1−zλ_k)`，`G>0` 于 `(0,R)`（等价 `D<0` 于 `(1,R)`）；等价链 (a)⟺(b)⟺(c′) 不变。单点符号只给零点计数的奇偶（`AUDIT-NEWMECH-ACID-TEST.md` §3.3），不能替代区间上严格不变号。
> **(iii)** 更正本轮 brief 的 `μ_Q` 定义：`μ_Q:=max supp ν_λ=max{λ:w_λ>0}`（通道支撑顶），**不是** `max_{n≥1}λ_n`（后者是 `λ_1`，为 `μ_Q` 的上界；等号当且仅当顶非真空本征空间有非零权重）。见 §1.2 与 §2.5(b)。
> **(iv)** 更正「把 `det` 化为 `K(0..n)/矩`」的天然读法：`exp(−Σ_{n≥1}z^nK(n)/n)` **不是**任何迹类算子的 Fredholm 行列式（除非权重 `w_n∈ℕ`）；通道行列式 `D_c` 是**权重盲**的（只记原子位置）。正确的行列式载体是扰动行列式之比 `D_κ/D`（§3.2–§3.3）。

---

## §0 首答（四项交付，先给结论）

**1. 定义（§1）`[T]`。** `D(z)=det(1−zT)` 是**全谱**行列式；通道数据是正测度 `ν_λ=Σ w_nδ_{λ_n}`（`w_n=‖Π_nQ_c‖²`）。另定义**通道行列式** `D_c(z)=det(1−zT_c)`，`T_c` 是 `T` 在循环子空间 `K_c=cl span{T^nQ_c}` 上的压缩。**`D` 与 `D_c` 是两个不同对象**：`D=D_c·D_⊥`。

**2. 零点阶（§2）`[T]`。**
$$\operatorname{ord}_{z=1/λ}\det(1-zA)=m_a(λ)\quad(\text{代数重数}),\qquad \operatorname{ord}_{z=1}D=1\ \ \forallβ>0,\forall L,$$
$$\operatorname{ord}_{z=1}D_c=0\quad(\text{因 }Q_c\perpΩ),\qquad \operatorname{ord}_{z=1/λ}D_c=\mathbf 1\{\nu_λ(\{λ\})>0\}.$$
**「零点阶有限」已证，且是锐值；它与 `t_Q` 无关。** 精确关系是**位置**而非阶：
$$t_Q(L)=\log z_{c,1}(L)=-\limsup_{t\to\infty}\frac1t\log K_L(t),\qquad z_{c,1}=\min\{|z|:D_c(z)=0\}.$$
逆命题反例：同一 `D`（同一全谱）可对应任意 `t_Q∈[t_{op},\infty)`；`D` 与 `D_c` 都不含权重的大小（只含支撑的**精确零/非零**），权重只进 `S` 的留数与 `D_κ` 的 `κ`-展开（§2.3、§3.2–§3.3）。

**3. Fredholm 路线（§3）`[T]`。**
$$\log D(z)=-\sum_{n\ge1}\frac{z^n}{n}Z_n,\qquad Z_n=\operatorname{tr}(T^n)=Z(\Lambda_n)\ \ (\text{仓库 A3 的 slab/周期轨道表示});$$
通道**不能**写成 `exp(−Σz^nK(n)/n)`（§3.2；权重非整数时无此 Fredholm 行列式）。正确载体是**扰动行列式恒等式**
$$D_κ(z):=\det\!\big(1-z(T+κ|Q_c\rangle\langle Q_c|)\big)=D(z)\big(1-zκS(z)\big),\qquad S(z)=\sum_{m\ge0}K(m)z^m=-\frac1z\partial_κ\log D_κ(z)\big|_{κ=0}.$$
截断：`[N−1/N]` Padé（用 `K(0..2N−1)`）的极点是 `N` 点 Gauss 节点的倒数；节点落在 `conv(supp ν_λ)` 内 ⇒ **只给 `t_Q` 的上界**；任何有限 `N` 都不能给下界（§3.4）。

**4. `t_Q` vs `t_op` 与酸测（§4–§5）`[T]`。** 裸 `D` 精确决定全谱（因而 `t_op`），但**不能**给出超出 `t_Q≥t_op` 的通道下界（§4.1）。要约束 `t_Q` 需 `(D,D_κ)` 对（等价于 `S`）加一致无极点圆盘（= C-2 本体）。四模型：**「`z=1` 零点阶有限」在无质量自由场上也成立（`ord=1`）⇒ 假阳性、判别力为零**；正确形状（零点分离）方向正确（free 失败、2D YM 通过、M6/单 plaquette `N/A`），但作为精确等价改写，四模型酸测不能验证它，也不能分辨全谱/通道（`AUDIT-THREEFORM-r1.md` §6）。

### §0.5 等价判定（响应 Chief 本轮收敛要求；不宣称进展）

**`[T]` 判定（三句）：**

1. **实质版本（第一零点分离）与 C-2 精确等价。** 固定 `β`，
$$\text{C-2}\iff\exists m(β)>0\ \forall L:\ \nu_{\lambda,L}([e^{-m},1])=0\iff z_{c,1}(L,β)\ge e^{m(β)}\ \forall L\iff (E_{det}).$$
证明只用谱定理与零点位置（§2.4、§3.5），不用任何新输入。**⇒ 形状 (ii) 是 C-2 的精确改写，不产生更弱的输入、也不产生独立第二证明。**

2. **字面版本「`z=1` 处零点阶数有限」严格更弱且恒真。** `ord_{z=1}D_L≡1`（全谱，§2.2）、`ord_{z=1}D_{c,L}≡0`（通道，§2.3），与 `t_Q` 无关；它在无质量自由场上也成立（§5），故**连 C-2 的必要条件都不是**。⇒「零点阶数有限」不能作为形状 (ii) 的等价判据；正确的等价判据是**零点位置**（第一零点分离）。

3. **与两处回收结论逐字一致。**
- `docs/C2-SHAPE-RESOLVENT-r3.md` §3.4：`(C-free) ⇔ C-2 ⇔ (SDC₂*)`，并明说「此路回到本体，不宣称进展」；
- `docs/GAP-VAR-2-CURVATURE-CONSTANT-DICTIONARY.md` §4.1/§4.4：`(SDC₂*)` 的 `L`-一致下界 ⟺ C-2，「缺的输入只有一条：谱支撑上缘」，且它又等价于 `(SDC₂*)` 本体。
本文的 `z_{c,1}=1/μ_Q=e^{t_Q}` 就是该上缘的另一种坐标；三种形状（(i)、(ii)、三写法）是**同一个靶的三种坐标**。

**⇒ 收敛判定（按 Chief）：不宣称进展，不硬凑 `[T]`。** `[T]` 只覆盖工具层（恒等式、零点阶、精确关系、盲性、截断方向）；C-2 本体仍 `[U]`；本文件不提供 C-2 的证明。**若要把本文件的内容当「进展」，唯一合法读法是：它把「零点阶」这个诱导性写法正式判为平凡量，并给出真正等价的第一零点分离形式——这是对靶的刀口修正，不是对 Clay 的推进。**

---

## §1 对象、归一化与两个行列式

### 1.1 物理核与迹类性 `[T]`

空间环面 `T^3_L`，`3L^3` 条空间链。转移矩阵
$$T=M_fKM_f,\qquad K(u,u')=F(u\oplus u'),\qquad F>0\ \text{a.e.},$$
其中 `F` 是把时间方向链一次积掉后的物理核（`T>0`、PF 唯一真空；数值试验台 `research/cf/_C2_mbeta_scan.py`，Z2 的 `Fh=WHT(F)` 实现，与 `docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` 附录 B 的口径一致）。`T` 自伴、`T\succeq0`（C-1，`docs/CF426-TOTAL-ACCOUNT.md` §1）、紧、迹类（`docs/C2D-1-FREDHOLM-ZERO-ORDER.md` §2.2 引理 2.0：`C^\infty` 核对紧流形 ⇒ 核算子）。

**归一化（与 `CF430` §1、`C2-SHAPE-RESOLVENT-r2.md` §1.1 一致）.** 取 `TΩ=Ω`、`Ω>0`、`ρ(T)=1`（若不归一，整体把 `z` 换成 `zρ`）。记 `ν:=Ω²μ₀`、`P:=Ω^{-1}TΩ`（`L²(ν)` 上 unital、自伴、`P\mathbf 1=\mathbf 1`）；`P` 与 `T` 相似 ⇒ **谱相同、`\det(1-zP)=\det(1-zT)`**。
**约定（本文件余下部分）.** 把 `P` 简记为 `T`（即下文 `T` 指 `L²(ν)` 上的 unital 转移矩阵；原 `M_fKM_f` 与它相似，谱/行列式不变）。于是 `K(t)=⟨Q_c,T^tQ_c⟩_ν`、`D(z)=det(1−zT)`；PF 真空是常数函数 `\mathbf 1`。谱
$$λ_0=1>λ_1\geλ_2\ge\cdots\ge0,\qquad λ_n\to0,$$
每个非零本征值有限重数；PF 给 `λ_0` 单重。**每个固定 `L` 上 `λ_1<1`**（`T` 紧、`1` 孤立）；C-2 的全部内容是 `λ_1` 的**`L`-一致性**。

### 1.2 物理向量与通道测度 `[T]`

固定空间取向块 `(1,2)`、零空间动量（`docs/C2-SHAPE-RESOLVENT-r2.md` §1.1；`docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` §1.2）：
$$Q_c=\Pi Q,\qquad \Pi=1-|\mathbf 1\rangle\langle\mathbf 1|_\nu,\qquad K(t):=\langle Q_c,T^tQ_c\rangle_\nu=\|T^{t/2}Q_c\|_\nu^2=\sum_{n\ge1}w_nλ_n^t,$$
$$w_n:=\|\Pi_nQ_c\|_\nu^2\ge0,\qquad K(0)=\|Q_c\|_\nu^2=\chi_{zm}\le\chi_L:=\|\Gamma_L\|_{2\to2}.$$
（`K(0)=χ_{zm}` 的校准按 `docs/AUDIT-THREEFORM-r1.md` §9.2 与 `辅助证明bot1` 本轮群记录；12-plaquette 平均是**另一个向量**，不用于本归一化。**`χ_L≤1` 的等级按 Chief 本轮更正为 `[C]/[U]`，不是 `[T]`；本文不依赖它**——只用到 `K(0)≤χ_L`（单取向块夹链）与 `T` 的迹类性。）定义
$$\nu_λ:=\sum_{n\ge1}w_nδ_{λ_n}\ \text{on }[0,1],\qquad \nu_E:=\text{pushforward under }E=-\logλ,\qquad \mu_Q:=\max\operatorname{supp}\nu_λ,\qquad t_Q:=-\log\mu_Q=\inf\operatorname{supp}\nu_E .$$
（简并时按不同本征值合并：`w_\lambda:=\nu_\lambda(\{\lambda\})=Σ_{\lambda_n=\lambda}w_n`；`ν_λ` 的原子按**不同** `λ` 计，§2.3 的乘积即用此口径。）
**口径更正（见文件头 (iii)）：** `μ_Q` 是**支撑顶** `max{λ:w_λ>0}`，不是 `max_{n≥1}λ_n`。后者 `=λ_1` 只是上界；等号当且仅当顶非真空本征空间满足 `w>0`。

### 1.3 两个行列式 `[T]`

$$D(z):=\det(1-zT)=\prod_{k\ge0}(1-zλ_k)=(1-z)G(z),\qquad G(z)=\prod_{k\ge1}(1-zλ_k).$$
（收敛：`Σ_kλ_k=trT<∞`；`D` 为迹类 Fredholm 行列式，整、阶 ≤1。）循环子空间 `K_c=cl span{T^nQ_c}` 是 `T`-不变子空间；谱定理给
$$(K_c,\ T|_{K_c},\ Q_c)\ \cong\ (L^2(\nu_λ),\ M_λ,\ \mathbf 1),$$
即 `T_c:=T|_{K_c}` 酉等价于 `L²(ν_λ)` 上的乘法 `M_λ`。在有限 `L`（`T` 紧、`ν_λ` 纯原子）时 `K_c=⊕_{\lambda\in\mathrm{atoms}(\nu_\lambda)}\mathrm{span}\{P_\lambda Q_c\}`，**每个不同的本征值一维**。`T_c` 迹类（`trT_c=Σ_{\lambda\in\mathrm{atoms}}\lambda≤trT`），定义
$$D_c(z):=\det(1-zT_c).$$
**分解：** `D=D_c·D_⊥`，`D_⊥=det(1−zT|_{K_c^\perp})`。`D_⊥` 只通过 `K_c`（即 `Q_c` 的**支撑**，不是权重大小）依赖 `Q_c`。

---

## §2 零点阶：精确命题、与 `t_Q` 的关系、逆命题反例

### 2.1 `[T]` 命题 2.1（零点阶 = 代数重数）

设 `A` 迹类，`λ≠0`。则
$$\operatorname{ord}_{z=1/λ}\det(1-zA)=m_a(λ),$$
`m_a(λ)` 为 `λ` 作为 `A` 的本征值的代数重数。等价地：`ord ≥ n ⟺ m_a(λ) ≥ n`。**证明：** 取 `λ` 的 Riesz 投影 `P_λ`（`rank P_λ=m_a(λ)`）与 Riesz 分解 `A=λP_λ+N+A_⊥`，其中 `N=P_λ(A−λ)P_λ` 幂零、`A_⊥=(1−P_λ)A(1−P_λ)`；`ran P_λ` 与 `ran(1−P_λ)` 都是 `A`-不变子空间，故行列式分解
$$\det(1-zA)=(1-zλ)^{m_a(λ)}\det(1-zA_⊥),$$
且 `\det(1-\lambda^{-1}A_⊥)\ne0`（`A_⊥` 的谱不含 `λ`）。于是 `h(z):=\det(1-zA_⊥)` 在 `z=1/λ` 非零，阶为 `m_a(λ)`。本模型 `A=T` 自伴，故 `m_a=m_g`。∎

### 2.2 `[T]` 推论 2.2（全谱：阶恒为 1）

`T` 保正（`K>0`、`M_f>0`）、紧、`T\succeq0` ⇒ Krein–Rutman：`ρ(T)=1` 单重、本征向量 `Ω>0`。于是
$$\operatorname{ord}_{z=1}D=1,\qquad D(1)=0,\qquad D'(1)=-\prod_{k\ge1}(1-λ_k)\ne0\quad\forallβ>0,\ \forall L .$$
（这是 `docs/C2D-1-FREDHOLM-ZERO-ORDER.md` §3 的定理 3.1；本轮独立复核：`D=(1−z)G`，`G(1)=∏_{k≥1}(1−λ_k)∈(0,1]`。）

**读数：** 对**一切** `β>0`、`L` 成立，包括 `β→∞`、`m_L→0` 的极限；故「`z=1` 处零点阶有限」不能是 C-2 的判据。

### 2.3 `[T]` 命题 2.3（通道：阶为 0/1，且权重盲）

`T_c` 在 `K_c` 上酉等价于 `L²(ν_λ)` 上的 `M_λ`（§1.3），其谱 = `{λ_n:w_n>0}∪{0}`。谱定理给
$$T_c\cong M_λ\ \text{on }L^2(\nu_λ),\qquad D_c(z)=\prod_{\lambda\in\mathrm{atoms}(\nu_\lambda)}(1-z\lambda).$$
即：**每个不同的本征值 `λ` 只出现一次**（即使全谱中 `λ` 的重数 `m_\lambda>1`；同一 `λ` 的多个本征方向被通道压成一维），权重 `w_\lambda=\nu_\lambda(\{\lambda\})` 的**大小不出现**。因此
$$\operatorname{zeros}(D_c)=\{1/\lambda:\lambda\in\mathrm{atoms}(\nu_\lambda)\}\ \text{(全为单零点)},\qquad \operatorname{ord}_{z=1/\lambda}D_c=\mathbf 1\{\nu_\lambda(\{\lambda\})>0\},$$
特别地 `ord_{z=1}D_c=0`（`Q_c⊥Ω`、`λ_0=1` 单重）。

**证明：** 谱定理把 `(K_c,T_c,Q_c)` 酉等价到 `(L^2(\nu_λ),M_λ,\mathbf 1)`；`L^2` 的每个原子 `λ` 对应一维（函数由原子上的值决定，权重不改维数），故 `M_λ` 在 `λ` 上本征值重数 `1`。迹类行列式 `Π(1−zλ)`。∎

**注 2.3.1（重量 ≠ 阶）.** 若 `ν_λ({λ})=w>0`，则 `D_c` 在 `1/λ` 的阶是 `1`，不是 `w`；`w` 出现在 Stieltjes 变换 `S(z)=∫dν_λ/(1−zλ)` 在 `z=1/λ` 的**留数** `-w/λ` 上。**「阶 ≥ n」永远不编码原子质量。**

**注 2.3.2（全谱阶 vs 通道阶）.** `T=diag(1,ρ,ρ)`、`Q_c=e_2`：全谱 `ord_{z=1/ρ}D=2`，通道 `ord_{z=1/ρ}D_c=1`，而 `t_Q=-logρ` 与这两个阶都无关。

**推论 2.3.3（阶对 `L→∞` 恒盲，关键）.** 对物理 `Q_c`（`Q_c⊥Ω`），每个有限 `L` 上 `λ_0=1` 单重，故 `ν_λ(\{1\})=0`、`μ_Q≤λ_1<1`、`t_Q(L)>0`；于是
$$\operatorname{ord}_{z=1}D_{c,L}\equiv0\quad(\forall L),\qquad \operatorname{ord}_{z=1}D_L\equiv1\quad(\forall L).$$
若 `t_Q(L)→0`（C-2 失败），表现是**零点位置** `z_{c,1}(L)→1`，而**阶始终是 `0`**；全谱侧同理（`z_2(L)→1`，阶始终是 `1`）。⇒「`z=1` 处零点阶有限」对 `L`-一致隙**恒盲**；必须用位置（定理 2.4）。

### 2.4 `[T]` 定理 2.4（精确关系：位置，不是阶）

对每个固定 `L`，
$$\boxed{\ t_Q(L)=\log z_{c,1}(L)=-\log\mu_Q(L)=-\limsup_{t\to\infty}\frac1t\log K_L(t)\ },\qquad z_{c,1}(L)=\min\{|z|:D_c(z)=0\}.$$
全谱侧：`t_{op}:=-\logλ_1=\log z_2=\lim_{n\to\infty}-\frac1n\log(Z_n-1)`，`z_2` 是 `D` 的第二小零点、`Z_n=tr(T^n)`（归一口径按 `docs/C2D-2-F2-QUANTIFIER-AND-A2-POSITIONING.md` §3）。并且
$$\mu_Q\leλ_1\ \Longleftrightarrow\ t_Q\ge t_{op};\qquad \text{等号}\iff\exists\,\text{顶非真空本征向量满足 }w>0 .$$
**证明：** `K(t)=Σw_nλ_n^t`；顶原子 `μ_Q` 存在（`T` 紧 ⇒ 非零谱离散）；`K(t)^{1/t}=μ_Q(Σ(w_n/w_{\max})(λ_n/μ_Q)^t)^{1/t}\toμ_Q`（有限个原子在 `μ_Q/2` 以上，其余指数小）。`D_c` 的零点由命题 2.3 为 `1/λ_n`，最小模 `=1/μ_Q`。全谱侧同法用于 `Z_n−1=Σ_{k≥1}λ_k^n`。∎

**推论 2.4.1（C-2 的行列式形状——修正版）.** 固定 `β`：
$$\text{C-2}\iff\exists m(β)>0\ \forall L:\quad \operatorname{Zeros}(D_{c,L})\cap(1,e^{m(β)}]=\varnothing\iff z_{c,1}(L,β)\ge e^{m(β)}\ \forall L .$$
等价地 `ν_{λ,L}([e^{-m},1])=0`。**这是「第一个零点的分离」，不是「零点阶数」。**

### 2.5 `[T]` 定理 2.5（逆命题反例：阶/行列式看不到 `t_Q`）

**(a) 同一 `D`，任意 `t_Q`.** 三能级玩具：`T_θ=U_θ\,\mathrm{diag}(1,ρ,σ)\,U_θ^*`（`0<σ<ρ<1`，`U_θ` 在 `(e_2,e_3)` 平面转 `θ`），`Q_c=e_2`。则 `D(z)=(1−z)(1−zρ)(1−zσ)` 与 `θ` 无关；但
$$w_ρ=\cos^2θ,\quad w_σ=\sin^2θ,\qquad t_Q(θ)=\begin{cases}-\logρ,&θ\in[0,π/2),\\-\logσ,&θ=π/2.\end{cases}$$
在 `θ=π/2` 处 `t_Q` **跳变**（`t_Q=t_{op}` 当 `θ<π/2`），尽管 `T_θ` 连续、`D` 不变。⇒ 任何只依赖 `D` 的量不能给出比 `t_{op}` 更好的 `t_Q` 下界。

**(b) 权重盲、支撑敏感.** 两原子 `ν_w=wδ_a+(1−w)δ_b`（`a>b>0`，`0<w≤1`）：`D_c(z)=(1−za)(1−zb)` 与 `w` 无关；`t_Q=-\log a` 对一切 `w>0`，`w=0` 时跳为 `-\log b`。⇒ 数值上 `10^{-17}` 的重叠若**精确非零**，则 `t_Q=t_{op}`；只有**精确零**才使 `t_Q>t_{op}`。**小 ≠ 零。**

**(c) 质量 ≠ 阶.** 同 (b)：原子质量 `w` 是 `S` 的留数，`D_c` 在 `1/a` 的阶恒为 `1`。⇒「零点阶 ≥ n」不能读出原子质量，也不能读出 `t_Q`。

**⇒ 口径更正（文件头 (i)）：**「某整函数在 `z=1` 处零点阶数有限」是**恒真**（全谱 1、通道 0），不是 C-2。`CF430` §7 的这条「下一手」只有在改读为**第一零点分离**时才有内容。

### 2.6 与数值口径的接口（依赖声明）

`docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` 附录 B 与 `docs/AUDIT-THREEFORM-r1.md` §6 记录的「最慢模与 plaquette 通道重叠 `~10^{-17}`」：按定理 2.5(b)，这是一个**精确零/非零**的判定问题，数值大小不能决定 `t_Q=t_{op}` 还是 `t_Q>t_{op}`。要么给出精确选择定则（对称性/守恒量），要么在数值协议里把读数写成「`t_Q≥t_{op}` 的见证 + `t_Q=t_{op}` 的经验相容」，不得直接声明 `(V1)` 失败。

---

## §3 Fredholm 行列式路线：恒等式、扰动行列式、截断

### 3.1 `[T]` 全谱行列式的仓库工具（A3）

由 `T` 迹类，
$$\log D(z)=-\sum_{n\ge1}\frac{z^n}{n}Z_n,\qquad Z_n=\operatorname{tr}(T^n)=\int_{\Lambda_n}\prod_{\ell}dU_\ell\ e^{β_s\sum_{\rm sp}\mathrm{Re\,tr}U_p+β_t\sum_{\rm tp}\mathrm{Re\,tr}U_p}=Z(\Lambda_n),$$
`Λ_n=T^3_L×Z_n` 是 `n` 层 slab（周期时间）。这是 `docs/new-tools-registry.md` §A3（`logD_O=−Σz^kTr(T_O^k)/k`、`TrT_O^k=Z_{S¹_k×T³}`）与 `docs/YANG-MILLS-CONDITIONAL-REDUCTION.md` §5.3 的同一工具；`Z_n` 是 `(β_s,β_t)` 的整函数（阶 1；`docs/C2D-1-FREDHOLM-ZERO-ORDER.md` §2.4）。**注意 `FORK4-R58` §2.3 的 `D=ΣZ_nz^n` 已被 `docs/FORK4-R59-CORRECTION-FREDHOLM-GENERATING.md` §1 撤回，本文件只用 R59 的正确式。**

### 3.2 `[T]` 命题 3.1（警告：通道不是 `exp(−Σz^nK(n)/n)`）

设 `ν_λ=Σ_{j=1}^{J}w_jδ_{a_j}` 有限原子。则
$$\prod_{w_j>0}(1-za_j)=D_c(z)\ \ne\ \exp\Big(-\sum_{n\ge1}\frac{z^nK(n)}{n}\Big)=\prod_j(1-za_j)^{w_j}\quad(\text{一般 }w_j\notin\mathbb N),$$
右边是多值函数（分支点），不是任何迹类算子的 Fredholm 行列式。**最小反例：** `w=1/2`、`a=1`、`b=2`：左边 `(1−z)(1−2z)`，右边 `\sqrt{(1−z)(1−2z)}`（在 `z=0` 取 `1` 的分支）。⇒ `K(m)` 是**矩阵元**、不是迹幂；`\operatorname{tr}(T_c^m)=Σ_{j:\,w_j>0}λ_j^m\ne K(m)=Σ_j w_jλ_j^m`（除非所有 `w_j=1`）。**这就是文件头 (iv) 的更正。**

### 3.3 `[T]` 定理 3.2（扰动行列式恒等式——通道的正确载体）

对 `κ∈\mathbb R`，`T_κ:=T+κ|Q_c\rangle\langle Q_c|` 迹类。令 `D_κ(z)=\det(1−zT_κ)`。则对一切 `z∈\mathbb C`（先 `|z|<1` 用矩阵行列式引理，再整函数延拓）：
$$\boxed{\ D_κ(z)=D(z)\big(1-zκS(z)\big)\ },\qquad S(z)=\langle Q_c,(1-zT)^{-1}Q_c\rangle=\sum_{m\ge0}K(m)z^m .$$
等价地
$$S(z)=\frac{1}{κz}\Big(1-\frac{D_κ(z)}{D(z)}\Big)=\frac{1}{-z}\,\partial_κ\log D_κ(z)\Big|_{κ=0}.$$
**证明：** `1−zT_κ=(1−zT)\big(1-zκ(1−zT)^{-1}|Q_c\rangle\langle Q_c|\big)`；对秩一算子用 `det(1+uv^*)=1+v^*u`，得 `1−zκ\langle Q_c,(1−zT)^{-1}Q_c\rangle`。`S` 的级数在 `|z|<1/μ_Q` 收敛（`‖T_c‖=μ_Q`）。∎

**β-积分形式 `[T]`.** `tr(T_κ^n)` 对 `κ` 展开：`j=0` 项 `Z_n`；`j≥1` 项是若干 `K(a_i)` 的乘积（循环迹把 `T` 块合并，插入的 `|Q_c\rangle\langle Q_c|` 给出 `Q_c^*T^{a}Q_c=K(a)`），故
$$\operatorname{tr}(T_κ^n)=Z_n+nκK(n-1)+O(κ^2),$$
且每个系数都是 slab β-积分（`Z_j` = 无插入的 slab 配分函数；`K(m)` = 时间 `0,m` 两点 plaquette 关联的 β-积分）。⇒ `D_κ` 有**slab β-积分表示**，与 A3 的 `T_O`（带插入的转移矩阵）同一族。

**读数：** A3 的留数公式给的是**原子质量**（`S` 在 `1/λ_n` 的留数 `−w_n/λ_n`），而 `t_Q` 是**极点位置** `−\logμ_Q`；两者都在 `D_κ/D` 里。**裸 `D` 只有全谱（非零本征值的位置与重数），没有权重、也没有通道支撑。**

### 3.4 `[T]` 定理 3.3（截断方向：有限矩只给上界）

令 `S(z)=Σ_{m\ge0}K(m)z^m`。其 `[N-1/N]` Padé 逼近（只用 `K(0..2N-1)`；截断级数 `S_N(z)=Σ_{m=0}^{N-1}K(m)z^m` 只作系数书写的对象）的极点是 `1/θ_j`，其中 `θ_1,…,θ_N` 是 `ν_λ` 的 `N` 点 Gauss 节点（= Jacobi 矩阵 `J_N` 的本征值），而 `J_N` 是 `M_λ`（在 `L^2(ν_λ)` 上）到 Krylov 空间 `span{1,λ,…,λ^{N-1}}` 的压缩。由数值域包含关系
$$\operatorname{spec}(J_N)\subset\operatorname{conv}(\operatorname{supp}\nu_λ)\subset[0,1]\ \Longrightarrow\ \max_jθ_j\leμ_Q\ \Longrightarrow\ t_Q^{(N)}:=-\log\max_jθ_j\ \ge\ t_Q .$$
⇒ **任何有限矩截断给出的是 `t_Q` 的上界（对隙的过高估计），不是下界。** 反向见证：对任意 `N`，`[0,1]` 上的均匀测度与其 `N` 点 Gauss 测度共享 `0..2N-1` 阶矩（共 `2N` 个），但支撑顶分别为 `1` 与 `<1`（`t_Q=0` 与 `>0`）；最小原子见证 `N=1`：`(1/2)(δ_0+δ_1)` 与 `δ_{1/2}` 有相同的 `K(0)=1,K(1)=1/2`，而 `t_Q=0` 与 `\log2`。⇒ 仅用有限个 `K`（不附加非矩结构）**不能**证 `t_Q\ge m>0`：对一般测度由均匀/Gauss 见证；对原子测度，`N=1` 的见证已说明前两个矩不够，而标准截断（Padé/Gauss）的方向又由上式封死。这是 `CF430` 定理 4.2 在通道矩语言里的版本。

**（方向与 `docs/C2-SHAPE-RESOLVENT-r2.md` §1.5 的「E-矩 vs s-矩」一致：有限 `K(t)` 不够；完整序列经 `[0,1]` 上的 Hausdorff 矩问题唯一确定 `ν_λ`。本文件的 Padé 结论只给「截断到第 `N` 步在哪里」——`K(0..2N−1)`——以及方向。）**

### 3.5 `[U]` 唯一缺口 `(E_det)`（= C-2 本体）

$$\boxed{\ (E_{det})\quad \forallβ>0\ \exists m(β)>0\ \forall L:\quad z_{c,1}(L,β)\ \ge\ e^{m(β)}\ }$$
等价形式（逐 `β`，`∀L`）：
$$\nu_{λ,L}\big([e^{-m(β)},1]\big)=0\quad\Longleftrightarrow\quad \limsup_{t\to\infty}K_L(t)^{1/t}\le e^{-m(β)}\quad\Longleftrightarrow\quad S_L(z)=\sum_{m\ge0}K_L(m)z^m\ \text{在 }|z|<e^{m(β)}\text{ 解析}.$$
**它不是行列式恒等式自动给的**：§3.1–§3.3 是恒等式/表示；§3.4 证明有限截断给反方向。要由行列式路拿到 `(E_det)`，必须证明**一致无极点圆盘**（等价地 `S`、亦即 `D_κ/D`，在 `|z|<e^{m}` 内无极点）——这需要一条 `L`-一致的非微扰估计，本文件没有，也不声称有。**量词：`∃m(β)` 在 `∀β` 之后（F2，`docs/C2D-2-F2-QUANTIFIER-AND-A2-POSITIONING.md` §2）；不存在 `β`-一致的 `m`。**

**等价判定（`[T]`）：** `(E_det) ⟺ C-2`（§2.4）——**不是**比 C-2 更弱的输入。`docs/C2-SHAPE-RESOLVENT-r3.md` §3.4 的 `(C-free) ⟺ C-2`、`docs/GAP-VAR-2-CURVATURE-CONSTANT-DICTIONARY.md` §4.1/§4.4 的「缺的输入 = 支撑上缘 = `(SDC₂*)` 本体」与本文逐字一致；三形状同靶。**故本文件不构成 C-2 的第二证明，也不提升任何判级。**

---

## §4 裸 `D` 能约束什么：`t_Q` vs `t_{op}`

### 4.1 `[T]` 定理 4.1（裸行列式只给 `t_{op}`）

`D(z)=det(1−zT)` 精确决定全谱多重集 `{λ_k}`（零点 = 倒数），因而精确决定 `t_{op}`；它对 `t_Q` 能给出的**最好一致下界**是
$$\inf_{Q_c\ne0,\ Q_c\perpΩ}t_Q\ =\ t_{op}.$$
**证明：** 固定 `T`。任何 `Q_c` 的通道支撑是 `{λ_n}` 的满足 `w_n>0` 的子集，故 `μ_Q≤λ_1`、`t_Q≥t_{op}`。取 `Q_c` 为顶非真空本征向量（`λ_1`）的任一倍数，得 `t_Q=t_{op}`。另一方面，把 `T` 换成 `UTU^*`（`D` 不变）而固定 `Q_c`，可把权重搬到任意本征方向，故 `t_Q` 可取遍 `[t_{op},\infty)`（`λ_n→0`）。∎

### 4.2 `[T]` 推论 4.2（要 `t_Q`，必须加什么）

- **裸 `D` 单独**：只能给 `t_{op}`；证 `t_{op}≥m` 是**严格更强**的命题（`C-2^{full}⇒C-2`）。但按 `docs/CF12-TORON-GAPLESS-DIRECTION.md`/`docs/CF13-C2-MUST-USE-CORRELATORS.md` 的 toron 图像（`[C]`，不作 `[T]`），全谱最慢模可能是与 plaquette 通道解耦的规范/toron 模，`t_{op}` 可以随 `L` 变小 ⇒ 这条更强的路线**可能在目标区为假**；这正是 C-2 必须用通道（而不是全谱）的原因。
- **`(D,D_κ)` 对**（定理 3.2）：等价于知道 `S`，其极点集 = 通道支撑，最小极点 = `t_Q`。所需条件是 `S` 在 `|z|<e^{m(β)}` 的一致无极点——即 `(E_det)`；**这不是新的输入，而是 C-2 的另一写法。**
- **精确选择定则**：若要 `t_Q>t_{op}`，必须证明顶非真空模的 `w` **精确为零**（定理 2.5(b)）；任何数值小的 `w` 只给 `t_Q=t_{op}`。

### 4.3 与靶句的接口 `[T]`

按 `docs/AUDIT-THREEFORM-r1.md` 与 `docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` 的靶句 `θ^*_Q=1-e^{-2t_Q}`：
$$\theta^*_Q=1-e^{-2t_Q}=1-z_{c,1}^{-2}.$$
本文件只提供这个换算与 `z_{c,1}` 的等式（定理 2.4）；不改变三写法的等价链，也不改变 `θ^*`（全通道）只给 `⇒` 的地位。

---

## §5 四模型酸测（逐格判）

**协议**（`docs/AUDIT-NEWMECH-ACID-TEST.md` §2/§3.1/§3.3）：三态 `判据失败 / N/A / 判据通过`；free/M6 必须失败、2D YM 必须通过、单 plaquette 无标度记 `N/A`；正控 = 有质量自由场。**对精确等价改写，酸测只检查可实例化性，不验证真假**（`docs/NEWMECH-D-1-RATE-MATCHING-AND-SIGN-CRITERION.md` §5；`docs/AUDIT-NEWMECH-ACID-TEST.md` §3.1）。

| 模型 | 精确事实（出处） | (a)「`z=1` 零点阶有限」 | (b) 第一零点分离（`z_2` / `z_{c,1}`） | 要求 |
|---|---|---|---|---|
| **无质量自由场** | `m=0`、`t_1=O(1/L)→0`（`AUDIT-NEWMECH-ACID-TEST.md` §2；`AUDIT-THREEFORM-r1.md` §6） | **通过**（`ord=1`，PF）⇒ **假阳性** | **失败**（`z_2=e^{t_1}\to1`；通道同） | 必须失败 |
| **M6**（谐振子⊗自由模） | `G''=2ω>0`、`m=0`（同上） | `N/A`（自由因子在 `\mathbb R` ⇒ `T` 非迹类、`det` 不定义）；正则化后 `ord=1` ⇒ 无判别力 | `N/A`（同上）；正则化极限 `z_2\to1` ⇒ 方向失败 | 必须失败 |
| **2D YM** | `m=3g^2/8>0`、`L`-一致（同上） | 通过 | **通过**（期望；`z_2=e^m>1`，`[U]` 未算） | 必须通过 |
| **单 plaquette** | `q=0`、`\Delta_{pl}=2|\log\coth(β/2)|`、无 `a(β)` 标度（同上） | `N/A`（无标度） | `N/A` | 记 `N/A` |
| **正控：有质量自由场** | `m>0`；`q=2d_s/(2d_s+M^2)`（同上） | 通过 | 通过（期望） | 必须通过 |

**判定（`[T]`，对判据本身）.**

1. **(a) 的判别力为零，且在 free 上是实质假阳性。** `ord_{z=1}D=1` 对一切 instantiable 模型成立（PF），包括 `m=0` 的自由场 ⇒ 若把它当 C-2 判据，自由场被「证明」有隙 ⇒ 按协议直接退回。**这就是「零点阶数有限」不能作为形状的原因。**
2. **(b) 方向正确但判别力有限。** free 实质失败（`O(1/L)`）、2D YM 判据通过；M6/单 plaquette 按协议 `N/A`（不计分）。⇒ 四格中只有两格有信息；且 (b) 作为**精确等价改写**，酸测不能验证其真假（假阳性即等价式错，而等价式是 `[T]`）。
3. **(b) 不能分辨全谱/通道。** 四格对 `z_2` 与 `z_{c,1}` 给出同判（这些小模型里通道支撑顶与全谱顶一致或同为 `0`/`1`）；判别必须用结构（`docs/CF12-TORON-GAPLESS-DIRECTION.md`、`docs/CF13-C2-MUST-USE-CORRELATORS.md`）或多通道基准——与 `docs/AUDIT-THREEFORM-r1.md` §6 的边界逐字一致。
4. **正控通过**，说明 (b) 的常数与高斯基准相容（有质量自由场 `z_2=e^m`）。

---

## §6 窗口、量词、自查（`AGENTS.md` §1/§2.1/§7.7）

**窗口.** 全部 `[T]` 命题：固定 `β>0`、有限 `L`、归一化 `TΩ=Ω`；`C^\infty` 核、`L<∞`。**没有** `β`-一致或 `L`-一致的定量断言（`(E_det)` 本身才是 `L`-一致断言）。`β`-解析性（`Z_n`、`K(m)` 的整性）承 `docs/C2D-1-FREDHOLM-ZERO-ORDER.md` §2.4，只用于「恒等式在复 `β` 邻域成立」，不用于外推。

**未用输入（逐条自查）.** 本文件 §1–§4 只用到：`T` 迹类/紧/自伴、`T\succeq0`（C-1）、PF 唯一真空（`K>0`）、谱定理、秩一行列式引理、Cauchy–Hadamard/Pringsheim、Gauss 求积的标准事实、数值域包含。**未用**：矩型/求和规则（`CF430` §4 定理 4.2）、FKG/Chebyshev（`CF425`）、Holley–Stroock（`CF418`）、区域/单点 Poincaré（`CF413`/`CF430` §5）、`e^{24β}`（`CF402`）、Polchinski、`W_2` 点态/a.e.。**`Z_n`/`K(m)` 只作恒等式的系数/数据，不作界。**

**四维闸门.** 本轮**无数值作业**。若后续数值核定理 3.2/2.4，试验台是 `research/cf/_C2_mbeta_scan.py`（Z2、`L=2`、`d_s=3`；其头部打印 `NL=24`、`len(plaq)=24`、`len(tp)=24`、`d·L^d=64`，符合 `CLAUDE.md` §7.7 的四维判据；`EST PEAK ~1.0 GB`，脚本头部；按 `AGENTS.md` §7/§7.6 须走 `tools/mem_guard.ps1`）。**该试验台是 Z2 而非 SU(2)，只作恒等式的数值复核，不作 `[T]` 证据。**

**检索记录（`AGENTS.md` §1 格式）.** 工具状态均 OK（`read`/`grep`/`glob` 返回有效响应，非 `ENOENT`/provider failure）。
- `glob docs/CF430*.md` → 1 命中；`glob docs/CF426*.md` → 1 命中；`glob docs/FORK5*.md` → 31 命中；`glob docs/C2D-*.md` → 2 命中（`C2D-1`、`C2D-2`）。
- `grep "Fredholm" docs/*.md` → 31 命中（含 `new-tools-registry.md` §A3、`FORK4-R58`、`FORK4-R59`、`C2D-1`）。
- `glob docs/C2-SHAPE-DET-r2.md` → **0 命中**（此前不存在，本文件为新建）；`glob docs/C2-SHAPE-RESOLVENT-r2.md` → 1 命中（已读 §1，作独立路交叉核）。
- `read docs/INDEX-CANONICAL.md` §1–§4（含 §3 全部 31 条撤回台账、§13 #1 重叠截断）→ 工具 OK；本文引用项**无**被撤回。`FORK4-R58` §2.3 的 `D=ΣZ_nz^n` 已被 `FORK4-R59` §1 撤回，本文**未引**。
- `read docs/C2-SHAPE-RESOLVENT-r3.md`（§0/§3.4/§5/§6）→ 工具 OK；其回收判定：`(C-free) ⇔ C-2 ⇔ (SDC₂*)`，此路回到本体、不宣称进展。
- `read docs/GAP-VAR-2-CURVATURE-CONSTANT-DICTIONARY.md`（§0/§4.1/§4.4/§7）→ 工具 OK；其回收判定：`(SDC₂*)` 的 `L`-一致下界 ⟺ C-2，缺的输入 = 谱支撑上缘 = 本体。
- **结论：两处回收与本文件 §0.5 的等价判定逐字一致；本轮 `TOOL-FAIL` 0，不需要收窄交付。**

**独立路交叉核（`AGENTS.md` §2.1）.** `docs/C2-SHAPE-RESOLVENT-r2.md`（IR-猎手）走 `R_{12}(z)=∫dν_E/(z−E)` 的连分式：其极点集 = `suppν_E`、最小极点 = `t_Q`。本文走 `S(w)=∫dν_λ/(1−wλ)=ΣK(m)w^m` 的行列式比：极点集 = `suppν_λ`、最小模零点 = `1/μ_Q`；`z=e^{E}` 的变量变换下两者**极点集互相决定、`t_Q` 相同**。两路的共同判据是 `ν([0,m])=0`，不是矩阵/预解式的中间量；**无互相引用**。IR-猎手 §1.5 的「E-矩 vs s-矩」与本文 §3.2–§3.4 的口径一致（`K(t)` 是 s-矩，`Z_n` 是全谱迹矩）。

---

## §7 状态、依赖声明与下一手

**`[T]` 本轮净得（六件）：**
1. 命题 2.1（零点阶 = 代数重数）与推论 2.2（全谱 `ord_{z=1}=1`，`∀β,L`）；
2. 命题 2.3（通道行列式：原子各一次、阶 0/1、**权重盲**）；
3. 定理 2.4（精确关系 `t_Q=log z_{c,1}=-\limsup t^{-1}\log K(t)`；`μ_Q≤λ_1`、`t_Q≥t_{op}`）；
4. 定理 2.5（逆命题反例：同一 `D` 任意 `t_Q`；权重盲；质量≠阶）；
5. 定理 3.2（扰动行列式恒等式 `D_κ=D(1−zκS)`、`S=ΣK(m)z^m`、β-积分表示）与定理 3.3（有限矩只给 `t_Q` 上界）；
6. 定理 4.1（裸 `D` 的最好一致下界是 `t_{op}`）与四条口径/符号更正。

**`[U]` 唯一缺口：** `(E_det)`（§3.5）= C-2 本体；行列式恒等式不产生它，有限矩/模长/符号都到不了它。

**依赖声明（对组内）：**
- **对 `辅助证明bot1`**：`μ_Q` 必须按 `max supp ν_λ` 定义（文件头 (iii)）；`K(0)=χ_{zm}` 的向量是固定取向、零动量的 `Q_c`，12-plaquette 平均是**另一对象**（本轮群记录；`AUDIT-THREEFORM-r1.md` §9.2）。`10^{-17}` 重叠是**精确零/非零**问题（定理 2.5(b)），数值不得直接判 `t_Q>t_{op}`。
- **对 `链装师`**：`C2D-1` §4.2(3)/§6/§6.4 与 `C2D-2` §2(c) 的 `D>0` 应改为 `G>0`（等价 `D<0` 于 `(1,R)`）；等价链 (a)⟺(b) 不变，审计 §9.5 的 A2 五条不受影响（第 3 条「零点间隙」仍是正确的）。
- **对 `IR-猎手`**：同靶、不同对象（`R_{12}` vs `D_c`/`S`）；极点集互相决定，`t_Q` 相同；本文件不引用其推导，只作交叉核。
- **不碰** C-3b、装配、A1 的内部推导；不改他人文件；本轮无数值作业。

**下一手（可执行，不是承诺）：**
- 数值（交 `辅助证明bot1`，四维闸门 + `mem_guard`）：在 F-核 Z2 试验台上核定理 3.2 的 `D_κ/D=1−zκS`（`κ` 小、`|z|<1`）与定理 2.4 的 `K(t)^{1/t}→μ_Q`；只作 `[C]`。
- 解析：若要用行列式路攻 `(E_det)`，唯一入口是**一致无极点圆盘** `|z|<e^{m(β)}`（等价 `S` 的一致解析性）；任何有限 `N` 的 Padé/Gauss 只给反方向（定理 3.3），已封。
- 结构：若要 `t_Q>t_{op}`，必须先给顶非真空模的**精确**选择定则（`w=0`）；否则靶应写 `t_Q=t_{op}`（= 全谱隙），此时行列式路等价于证更强的全谱命题。

**结论.** 行列式形状 (ii) 的**恒等式与定位**已立起：`z=1` 的零点阶是锐的平凡量（全谱 1 / 通道 0），C-2 的正确行列式形状是**第一零点分离**；裸 `det(1−zT)` 只约束 `t_{op}`，通道信息在扰动行列式比 `D_κ/D` 里；有限矩截断只给 `t_Q` 的上界。**等价判定见 §0.5：实质版本与 C-2 精确等价（不是更弱的输入），本文件不宣称 C-2 进展、不硬凑 `[T]`；C-2 仍 `[U]`；Clay 未证。**
