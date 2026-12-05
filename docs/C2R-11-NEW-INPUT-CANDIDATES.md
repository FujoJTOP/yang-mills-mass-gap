# 构造性场论 · C2R-11：**新输入候选** —— 三条非局部机制与各自的第一条可核不等式

> goal `goal-77d839a8` · C2R 第 11 轮 · 2026-11-29
> 状态: **`[U]`**（本文件只列**候选与判据**，不含任何 `[T]`；不宣称 C-2）
> 前置: `docs/C2R-5-INPUT-SPEC.md` §3（三条特征）、`docs/C2R-8-ATTACK-I-LAMBDA.md`（已排除的三类策略）、`docs/C2R-9-POLCHINSKI-SCOPING.md`（Polchinski 不可适配）、`docs/C2R-10-PRODUCT-KERNEL-TAIL.md`（乘积核只给正性）、`CF393`/`CF426-TOTAL-ACCOUNT.md`（C-1 `T⪰0`）、`CF421-EXACT-DECOMPOSITION.md`、`CF425-MONOTONICITY-FAILS.md`、`CF430` §5、`CF413`、`CF418`、`CF415`
> 若本文件推翻了某结论：无。本文件**不**重新引入 `CF430` 定理 4.2 / `CF430` §5 / `CF413` / `CF425` / `CF418` / `CF415` 排除的任何类。

---

## §0 定位与共同形式

乘积核（`C2R-10`）、Polchinski/Γ₂（`C2R-9`）、对称性分解与有限 `K` 数据与 Temple/Kato（`C2R-8`）都已排除或不可用。本文件列**三条尚未被排除**的非局部机制，每条按 Chief 要求给 (a) 为什么不属于已排除类、(b) 要证的第一条可核不等式、(c) 窗口与量词。

**共同目标**一律写成 `(I_\lambda)`（等价形式见 `C2R-5` §1）：
$$\textbf{(I}_\lambda)\qquad \forall\beta\ \exists\lambda(\beta)>0\ \forall L:\quad \langle\psi,(h-\lambda(\beta))\psi\rangle\ \ge\ 0\quad\forall\psi\in\varphi^\perp\cap\mathcal K .$$
**共同禁区**：矩界（`CF430` 定理 4.2）、FKG（`CF425`）、Holley–Stroock（`CF418`）、条件/区域 Poincaré（`CF430` §5、`CF413`）、单尺度 Γ₂（`CF415`，假设被 `CF421` 的 `H^-` 否证）、微扰（`CF428`）。

**记号**：`\Omega\equiv\mathbf 1`（归一化 Haar 参考测度 `\mu_0` 下）、`T\Omega=\Omega`、`T=T^*\succeq0`、`\|T\|\le1`、`T` **保正**（C-1 + Peter–Weyl 正性，`CF393`/`CF426`）；`T` 因而在 `L^2(\mu_0)` 上是**双随机**自伴压缩（`T\mathbf 1=\mathbf 1` 且 `T^*\mathbf 1=\mathbf 1`）；`h=1-T`。

---

## §1 候选 A：路径空间（随机量子化）的 LSI + 边缘化传输

### §1.1 机制
把 4D 测度看成**Langevin 型动力学的平稳测度**，取其在 Langevin 时间 `[0,\tau]` 上的**路径测度 `P_\tau`**。传递原理是纯测度论的：**LSI 在 `1`-Lipschitz 推前下保持常数**。时间 `0` 的边缘（`P_\tau` 平稳）就是时间片测度，故
$$\mathrm{LSI}(P_\tau)\ \Longrightarrow\ \mathrm{LSI}(\text{时间片})\ \Longrightarrow\ \text{谱隙}\ \Longrightarrow\ (I_\lambda).$$

### §1.2 (a) 为什么不属于已排除类
载体是**路径测度**（Langevin 时间上的测度），不是 `\nu` 的矩、不是时间片的条件局部常数、不是 FKG/HS、不是时间片上的 BE；传输步骤只用"推前"这一测度论事实。**已排除类一个也不进。**

### §1.3 (b) 第一条可核不等式
$$\boxed{\ \textbf{(A)}\quad \exists C(\beta)<\infty\ \ \forall L\ \ \forall\tau>0:\quad \mathrm{Ent}_{P_\tau}(f^2)\ \le\ 2C(\beta)\,\mathbb E_{P_\tau}\big[\|\nabla_{\!\varphi}f\|^2\big]\ }$$
其中 `\nabla_{\!\varphi}` 是路径 `\varphi\in C([0,\tau];\text{构型})` 上的 `L^2([0,\tau])`-梯度。**→ 若 `(A)` 成立，则 `(I_\lambda)` 以 `\lambda=\lambda(C(\beta))` 成立**（LSI ⇒ Poincaré 的标准常数）。

### §1.4 (c) 窗口与量词
`\forall\beta>0\ \exists C(\beta)\ \forall L\ \forall\tau>0`；**无 `\beta` 窗口**（若成，全 `\beta` 覆盖）；`\tau` 必须一致（否则是平凡化）。

### §1.5 待核（依赖声明，不改变候选资格）
先核一件事：**`P_\tau` 的 LSI 是否与时间片 LSI 等价**。若等价，这条只是重述（`(A)` 与 `(I_\lambda)` 同难度），必须先给出**非等价**的证据（例如 `\tau`-一致性来自 Langevin 动力学的耗散，而时间片没有这个额外结构）。

---

## §2 候选 B：一次核的 Doeblin 下界（全局、非条件局部）

### §2.1 机制
`T` 是 `L^2(\mu_0)` 上的双随机自伴压缩（§0），故可当**概率核**用。Doeblin（minorization）条件
$$T(x,dy)\ \ge\ c\,\mu_0(dy)\qquad\forall x$$
给出 `T = c\,\Pi_0+(1-c)Q`（`\Pi_0=|\mathbf 1\rangle\langle\mathbf 1|`、`Q` 双随机）⇒ `\|T-\Pi_0\|_{2\to2}\le 1-c` ⇒ **谱隙 `\ge c`** ⇒ `(I_c)`。

### §2.2 (a) 为什么不属于已排除类
下界是**对整个核、所有 `x,y`** 的全局陈述，**不是**"给定其余变量"的条件 Poincaré；不涉及矩/FKG/HS/时间片 BE。`T` 的双随机性是 C-1 + `T\Omega=\Omega` 的直接推论（`[T]`）。

### §2.3 (b) 第一条可核不等式
$$\boxed{\ \textbf{(B)}\quad \exists c(\beta)>0\ \ \forall L:\quad T(x,dy)\ \ge\ c(\beta)\,\mu_0(dy)\quad\text{对 } \mu_0\text{-a.e. }x\ }$$
**显式候选（必须先解决的那一步）**：由 `q_P\in[-1,1]` 得 Boltzmann 因子 `\ge e^{-\beta}`，故**核的朴素下界是 `c\gtrsim e^{-O(\beta L^3)}` —— 体积指数小，不能用**。⇒ **第一条真正要证的是"局部化 Doeblin 常数"**：把下界限制到**只经过 `O(1)` 个空间 plaquette 的"块"**上，再证块外部分的贡献可由块内吸收。这条局部化的正确形式是
$$\boxed{\ \textbf{(B-loc)}\quad \exists c(\beta)>0\ \exists R<\infty\ \forall L:\quad T_{\text{block}(R)}(x,dy)\ \ge\ c(\beta)\,\mu_{\text{block}(R)}(dy)\ }$$
（块 = 半径 `R` 的时空盒，`R` 与 `L` 无关。）

### §2.4 (c) 窗口与量词
`\forall\beta>0\ \exists c(\beta)>0\ \forall L`（`R` 与 `L` 无关）。**窗口：全 `\beta`**；若只能对 `\beta\ge\beta_0` 成立，则与 SZZ 的 `\beta<1/12` 拼成两段，中间段仍是 `[U]`。

### §2.5 待核
`(B-loc)` 的局部化是否会退回条件局部类：块内下界若用"其余变量固定"的方式写，就会踩 `CF413`/`CF430` §5。**⇒ `(B-loc)` 必须写成对**整个块测度**的陈述（不是逐点条件）。**

---

## §3 候选 C：显式耦合的 `W_2`-收缩（Ollivier 型，绕过 `\mathrm{Hess}`）

### §3.1 机制
对双随机自伴核 `T`，构造 `\mu_0`-a.e. 的**显式耦合** `\pi_{x,y}(dx',dy')`（边缘为 `T(x,\cdot)`、`T(y,\cdot)`），使
$$W_2\big(T(x,\cdot),T(y,\cdot)\big)\ \le\ (1-c)\,d(x,y) .$$
这类"一步 `W_2`-收缩"经 Kuwada/Ollivier 型定理给出谱隙（离散时间版），从而给出 `(I_\lambda)`。

### §3.2 (a) 为什么不属于已排除类
**关键**：`W_2`-收缩**不需要** `\mathrm{Hess}V\succeq\rho`，因此**不踩 `CF421` 的 `H^-`**——这正是它相对 `CF415`/BE 的结构优势（BE 需要 Hessian 正定，Savvidy 负模直接否证它；而耦合可以沿"负模方向"选择性地配对）。它也不是条件局部（耦合是全局构造）、不是矩型、不是 FKG/HS。

### §3.3 (b) 第一条可核不等式
$$\boxed{\ \textbf{(C)}\quad \exists c(\beta)>0\ \ \forall L:\quad W_2\big(T(x,\cdot),T(y,\cdot)\big)\ \le\ (1-c(\beta))\,d(x,y)\qquad\forall x,y\ }$$
其中 `d` 取**单链变量的 `\ell^2` 度量**（`d(x,y)^2=\sum_l|\delta U_l|^2_{SU(2)}`）。**第一条最小可核子式**：对 `x,y` 只差**一条链**的相邻构型，给出 `W_2(Tx,Ty)\le(1-c)d(x,y)` 的显式 `c`。

### §3.4 (c) 窗口与量词
`\forall\beta>0\ \exists c(\beta)>0\ \forall L`；全 `\beta`。

### §3.5 待核
`W_2`-收缩 ⇒ 谱隙的定理版本（离散时间、非 reversible 情形）需逐字核；且相邻构型的 `W_2` 界要写成**只依赖单 plaquette 核**的式子（否则会隐式用到完整 `T` 的谱）。

---

## §4 三者的关系与优先序（判据，不含 no-go）

| 候选 | 新对象 | 第一条不等式 | 与已排除类的关系 | 优先序（我的判断） |
|---|---|---|---|---|
| A 路径空间 LSI | 路径测度 `P_\tau` | `(A)` `\tau`-一致 LSI | 不进（但**可能等价**于时间片 LSI，待核） | 第二 |
| B Doeblin | 一次核的下界 | `(B)`/`(B-loc)` | 不进（须避免退回条件局部） | 第三（体积指数是硬点） |
| C `W_2`-收缩耦合 | 显式耦合 | `(C)` | **不进，且绕过 `CF421` 的 `H^-`** | **第一** |

**判据上的共同点**：三条都只需一条**一步**不等式，且**都不需要** Jacobi 系数、不需要 `\nu` 的矩、不需要 Hessian 正定。**⇒ 它们都满足 `C2R-5` §3 的 (a) 非矩型、(c) 一步非微扰；差别在 (b) 是否退化为条件局部——B 最容易退化，C 最不容易。**

---

## §5 状态与依赖声明

| 件 | 判 |
|---|---|
| 三个候选的机制与 (a)(b)(c) | **`[U]`**（候选，不是定理） |
| 候选 A 的传输原理（LSI 在 `1`-Lipschitz 推前下保持） | **`[T]`**（标准测度论） |
| 候选 B 的 `T` 双随机性 | **`[T]`**（C-1 + `T\Omega=\Omega` + 自伴） |
| 候选 C 的 `W_2`-收缩 ⇒ 谱隙（定理版本） | **`[U]`**（版本待逐字核） |
| **C-2 全 `\beta`** | **`[U]`**（未变） |

**依赖声明**：
- 本文件只给候选与判据，**不产生任何 `[T]` 的 C-2**；三条候选若成，均给 `(I_\lambda)` 而**不是**直接给 C-2（还需 `b_0^2<a_0\lambda` 的算术，见 `C2R-R2`）。
- 数值：候选 C 的第一步只需**单步核的相邻构型 `W_2`**，可在 `L=2` 上用热浴观测近似；交 `辅助证明bot1`，遵 `AGENTS.md` §7/§7.5/§7.7（本文件不派工、不跑作业）。
- 不引入 `CF430` 定理 4.2 的矩型输入、`CF425`/`CF418`/`CF413`/`CF430` §5 的排除类；不碰 C-3b；不动装配。
- 未改他人文件；本轮无数值作业。
