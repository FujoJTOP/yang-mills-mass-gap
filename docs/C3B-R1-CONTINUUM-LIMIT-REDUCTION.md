# C3B 第 1 轮：**连续极限（C-3b）的约化** —— (UM) 是唯一的测度输入；B1 的精确判据是「标度匹配」，不是「指数 `<2.6917`」

> goal `goal-77d839a8` · 第 1 轮（C3B 线）· 2026-11-29
> 状态: 约化定理 `[T]`（本文件内完整证明）；两个输入 `[U]`（(UM) 与 (B1)）；OS1（`O(4)` 恢复）单列 `[U]`
> 前置: `CF426-TOTAL-ACCOUNT.md` §2 缺口 (B)、`CF405-CONTINUUM-GAP-QUANTIFIED.md`、`CF404-C3-C4-FULL-CHAIN.md` §1–§5、`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4、`CF406-EXACT-CONDITIONAL-POINCARNE.md` §5、`C2-BRIDGE-TO-CONTINUUM.md`、`C1-OS-CLOSURE.md`（含其第 38 轮更正）
> **若本文件推翻了某结论：更正** `CF405-CONTINUUM-GAP-QUANTIFIED.md` §2 与 §7 的**判据读法**「指数须 `<2.6917`」——该文的算术（`c_req=3π²/11`、`-21.3`）**保留为 `[T]`**，但其作为 B1 靶的推论不成立。精确判据见本文件 §8。另**更正** `CF426-TOTAL-ACCOUNT.md` §2「B 完全依赖 A 的速率」读法中的一处：B2 的**胎紧/极限存在性**并不依赖 B1（见 §6、§9）。

---

## §0 本轮的两个交付

**`[T]` 交付 1（B2 的完整引理，本文件 §3–§6 证明）**

> **定理 B2-R（约化）。** 设 `\mu_a` 为间距 `a` 的无穷体积格点测度（存在性/唯一性/OS 正由 `CF404-C3-C4-FULL-CHAIN.md` §3 的 C-3a `[T]` 给出），`\Phi_a` 为重整化场。若
> $$\textbf{(UM)}:\qquad \forall n\ge1\ \exists p_n\ge0\ \exists C_n<\infty:\quad \sup_{a\in(0,a_0]}\ \mathbb E_{\mu_a}\big[\|\Phi_a\|_{H^{-p_n}}^{\,n}\big]\ \le\ C_n,$$
> 则存在子列 `a_k\downarrow0` 与 Schwinger 函数族 `\{S_n\}`，使
> `[T]` (i) `S_n^{(a_k)}\to S_n` 在 `\mathcal S(\mathbb R^4)^{\otimes n}` 的稠密族上逐点收敛，并由 `(UM)` 连续延拓到全空间；
> `[T]` (ii) `S` 满足 OS2（反射正性）、OS0（缓增性）、超立方群与平移不变；
> `[T]` (iii) 若再有 **(B1)**（§8 的标度匹配形式），则 `S` 的 2-点函数满足 `|S_2(x)|\le C e^{-m_*|x|}`，`m_*>0`；
> **不给** (iv) `O(4)` 不变性 —— 单列 `[U]`（依据 `C1-OS-CLOSURE.md` 第 38 轮更正：OS1 不由其余公理 + 超立方对称性推出）。

**`[T]` 交付 2（B1 的显式条件，§8）**

$$\boxed{\ \textbf{(B1)}:\quad \exists m_*\gt0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \forall L:\quad m_{\beta,L}\ \ge\ m_*\,a(\beta)\ }$$
$$a(\beta)\ =\ \Lambda^{-1}e^{-c_{\rm req}\beta}\,(2c_{\rm req}\beta)^{51/121}(1+O(1/\beta)),\qquad c_{\rm req}=\frac{3\pi^2}{11}=2.691710291206 .$$

**`[T]` 关键更正：任何纯指数界 `m\ge ce^{-\gamma\beta}` 都不能充当 B1。**（详见 §8）
- `\gamma\gt c_{\rm req}`：`m_{\rm phys}\to0`（即 `CF405` 的 `-21.3` 情形）；
- `\gamma=c_{\rm req}`：`m_{\rm phys}\ge c\Lambda(2c_{\rm req}\beta)^{-51/121}\to0`（**慢幂次**，仍失败）；
- `\gamma\lt c_{\rm req}`：`m_{\rm phys}\to\infty`，于是（在极限存在且 2-点函数有极限的前提下）**极限 2-点函数在 `x\ne0` 上恒为 0**，即连续理论退化为接触项 —— 证明它等于证明平凡性。

⇒ B1 的正确形状是**与 `a(\beta)` 的次指数因子逐项匹配**，不是指数不等式。

---

## §1 约定、`\beta(a)` 的显式选取、数值核对

**`[T]` 格点：** `\Lambda_a=(a\mathbb Z)^4`，环面 `(a\mathbb Z/L\mathbb Z)^4`；链变量 `U_\ell\in SU(2)`；Wilson 作用量
$$S_\beta[U]=\beta\sum_P\Big(1-\tfrac12\,\mathrm{tr}\,U_P\Big),\qquad \beta=\frac{4}{g^2},\qquad d\mu_{\beta,L}=\frac1{Z}e^{-S_\beta}\prod_\ell dU_\ell .$$
**`[T]` 维度：** `d_s=3` ⇒ 时空 `4` 维（`CLAUDE.md` §7.7）；本文件是解析约化，无格点数值作业。

**`[T]` 单圈标度（`CF405-CONTINUUM-GAP-QUANTIFIED.md` §1，转引 `CF314`）：**
$$a(\beta)\ \propto\ e^{-c_{\rm req}\beta},\qquad c_{\rm req}=\frac{3\pi^2}{11}=2.691710291206 .$$
**`[T]` 两圈的幂次（外部标准输入，本文件只用其形式）：** 取 `b_0=11/(24\pi^2)`（`SU(2)`，`\beta=4/g^2`），`b_1/(2b_0^2)=51/121=0.4214876033`（`INDEX-CANONICAL.md` §3 第 7 条已把错值 `4.485` 撤回，正确值即此；原始计算见 `ROUND347-GENERALIZATION-AUDIT-BETA-AND-E8-CORRECTION.md`）。则 `1/(2b_0g^2)=c_{\rm req}\beta`，故
$$a(\beta)\ =\ \Lambda^{-1}\,e^{-c_{\rm req}\beta}\,\big(b_0g^2\big)^{-51/121}(1+O(1/\beta))\ =\ \Lambda^{-1}e^{-c_{\rm req}\beta}(2c_{\rm req}\beta)^{51/121}(1+O(1/\beta)).\tag{1.1}$$

**`[C]` 显式反解（本轮的 `\beta(a)` 选取）：** 由 (1.1) 取对数并迭代一次，
$$\boxed{\ \beta(a)\ =\ \frac{11}{3\pi^2}\ln\frac1{a\Lambda}\ +\ \frac{17}{11\pi^2}\ln\ln\frac1{a\Lambda}\ +\ O(1)\ } \tag{1.2}$$
（系数核对：`(1/c_{\rm req})\cdot(51/121)=(11/(3\pi^2))(51/121)=17/(11\pi^2)`。）

**`[T]` 数值核对（本文件自行执行，独立于被引文件的数字）：**
`pwsh` 工具状态 OK；`3\pi^2/11=2.691710291206`（与 `INDEX-CANONICAL.md` §3bis 的 `2.691710291206` 逐位一致）；`2c_{\rm req}=5.383420582412`；`2c_{\rm req}-4=1.383420582412`；`51/121=0.4214876033`；`17/(11\pi^2)=0.1565872838`。

**`[T]` 大场熵-作用量边界（后文 §6 用）：** 单个 plaquette 的 `\theta_P\equiv\arccos(\tfrac12\mathrm{tr}U_P)` 取 `O(1)` 值的代价是 `e^{-2\beta}`，而 `e^{-2\beta}=(a\Lambda)^{2c_{\rm req}}`、体积因子 `a^{-4}`，故
$$a^{-4}e^{-2\beta}\ =\ (a\Lambda)^{-4}(a\Lambda)^{2c_{\rm req}}\ =\ (a\Lambda)^{\,2c_{\rm req}-4}\ \longrightarrow 0\quad(2c_{\rm req}-4=1.38342\gt0).\tag{1.3}$$
⇒ 大场**在零阶矩层面**被压住；**这不等于**逐点 `1/|x-y|^4` 型短程界（后者是 §6 的 `(UV)`）。

---

## §2 唯一的测度输入 `(UM)`，及其量词序

**`[T]` 记号。** 固定 $a$，由 `CF404-C3-C4-FULL-CHAIN.md` §3（C-3a）取 `L\to\infty` 的极限测度 `\mu_a`（存在、唯一、OS 正；这是 `[T]`，不依赖本文件任何假设）。设 `\Phi_a` 为**重整化场**：一个取值于 `\mathcal S'(\mathbb R^4;\mathfrak{su}(2)\otimes\mathfrak{su}(2))` 的随机分布，其 Schwinger 函数 `S_n^{(a)}(f_1,\dots,f_n)=\mathbb E_{\mu_a}[\Phi_a(f_1)\cdots\Phi_a(f_n)]` 就是被期望收敛到连续 YM Schwinger 函数的那个族。**本轮的定理对 `\Phi_a` 的构造方式无要求**，只要求它是一个 `\mathcal S'`-值随机变量；具体归一化（含 `Z_3`）在 §6 讨论。

**`[U]` 假设 `(UM)`（唯一的测度输入）：**
$$\forall n\ge1\ \ \exists p_n\ge0\ \ \exists C_n\lt\infty:\qquad \sup_{0\lt a\le a_0}\ \mathbb E_{\mu_a}\Big[\big\|\Phi_a\big\|_{H^{-p_n}}^{\,n}\Big]\ \le\ C_n.\tag{UM}$$

**量词序（必须如此读，不许换序）：** `p_n,C_n` 先取定，**之后**对一切 `a\le a_0` 一致。禁止读成「对每个 `a` 存在 `C(a)`」。这是 `CF426-TOTAL-ACCOUNT.md` §2 所说「一致估计」的唯一可检验形式。

**`[T]` 与 `GAP1-PRECISE-FORM.md` §5 的关系：** 那里为 GAP-1（UV）写的是**指数型**有效红外界 `\langle e^{i(f,\Phi_a)}\rangle\le e^{-c_0\|f\|^2}`。**B2 不需要那么强**：`(UM)` 只是一致矩界。⇒ B2 比 GAP-1 的紧性要求**严格更弱**，两者不可互换引用。

**`[T]` `(UM)` 实际要控制的对象：** 由 `\Phi_a(f)=\langle\Phi_a,f\rangle` 与 `\|f\|_{H^{p_n}}` 的对偶，
$$|S_2^{(a)}(f,g)|\ \le\ \mathbb E\big[|\Phi_a(f)|\,|\Phi_a(g)|\big]\ \le\ C_2^{1/2}\|f\|_{H^{p_2}}\|g\|_{H^{p_2}}.\tag{2.1}$$
⇒ `(UM)` 的 `n=2` 就是「2-点函数在 `H^{-p_2}` 内一致有界」；`n` 越大控制越高阶 Schwinger 函数。

---

## §3 引理 1：`(UM)` ⇒ 胎紧（完整证明）

**引理 1 `[T]`.** 若 `(UM)`（`n=2` 足够）成立，则 `\{\mu_a\}` 在 `\mathcal S'` 的弱-* 拓扑下胎紧。

**证明.**
(1) **紧集。** 对 `R\gt0` 令 `B_R=\{\varphi\in\mathcal S':\|\varphi\|_{H^{-p_2}}\le R\}`。因 `\mathcal S\hookrightarrow H^{p_2}` 连续且像稠密，其转置给出 `H^{-p_2}=(\!H^{p_2}\!)'\hookrightarrow\mathcal S'`，且 `H^{-p_2}` 的弱-* 拓扑**细于** `\mathcal S'` 的弱-* 拓扑（`H^{p_2}` 上的检验函数比 `\mathcal S` 多）。由 Banach–Alaoglu，`B_R` 在弱-* 下紧于 `H^{-p_2}`；紧性在更粗拓扑下保持 ⇒ `B_R` 紧于 `\mathcal S'`。∎

(2) **质量估计。** 由 Markov 不等式与 `(UM)`：`\mu_a(B_R^{\complement})\le R^{-2}\mathbb E\|\Phi_a\|^2_{H^{-p_2}}\le C_2R^{-2}`。

(3) 给定 `\varepsilon`，取 `R_\varepsilon=(2C_2/\varepsilon)^{1/2}`，则 `\sup_a\mu_a(B_{R_\varepsilon})\ge1-\varepsilon/2`。⇒ 胎紧。∎

(4) `\mathcal S'` 是核 Fréchet 空间的对偶，因而是可度量化完备空间，Prokhorov 适用 ⇒ 存在子列 `\mu_{a_k}\Rightarrow\mu`。∎

**`[T]` 注 1.1（胎紧本身不够用）：** 弱收敛只给**有界连续**泛函的收敛；`\varphi\mapsto\varphi(f)` 连续但无界，`\varphi\mapsto\varphi(f)\varphi(g)` 更甚。⇒ 要把 OS 形式传到极限，必须另有**一致可积性**。这就是 §4 与 `(UM)` 的高阶矩（`n\ge3`）的用处。

---

## §4 引理 2：`(UM)` ⇒ Schwinger 函数子列 + OS2 传递（完整证明）

**引理 2 `[T]`.** 设 `(UM)` 成立。则存在子列 `a_k\downarrow0`，使对每个 `n` 与每个 `(f_1,\dots,f_n)\in\mathcal S^n`，`S_n^{(a_k)}(f_1,\dots,f_n)` 收敛；且极限族 `\{S_n\}` 满足：
(i) 多重线性、被 `C_n\prod\|f_i\|_{H^{p_n}}` 控制（特别 `n=2` 时 `|S_2(f,g)|\le C_2^{1/2}\|f\|\|g\|`）；
(ii) OS2（反射正性）；
(iii) 超立方群与平移不变。

**证明.**
(a) **可数稠密闭包 + 对角化。** 取 `\mathcal D\subset\mathcal S(\mathbb R^4;\mathfrak{su}(2)\otimes\mathfrak{su}(2))` 为可数稠密子集（例如紧支集光滑、有理系数、有理格点上的多项式）。对每个 `n` 与每个 `n`-元组 `(f_{j_1},\dots,f_{j_n})\in\mathcal D^n`，数列 `S_n^{(a)}(\cdot)` 由 `(UM)` 一致有界，故有收敛子列；这些 `n`-元组只有可数多个，用标准对角化取到**同一**子列 `a_k`，使一切 `n`、一切 `\mathcal D`-元组收敛。记极限为 `S_n`。

(b) **延拓。** 由 (2.1) 型的 `n`-线性控制，`S_n` 在 `\mathcal D^n` 上一致连续 ⇒ 唯一延拓为 `\mathcal S^n` 上的连续 `n`-线性泛函，且控制常数 `C_n` 保持。⇒ (i) 与 OS0（缓增性：`S_n` 是 `\mathcal S^{\otimes n}` 上的连续泛函，即阶 `\le p_n` 的 tempered 分布；这正是 `C1-OS-CLOSURE.md` §5 所要求的「`a`-一致增长界」）。

(c) **OS2。** 固定有限族 `f_1,\dots,f_m\in\mathcal D` 支撑在 `x_0\gt0`、系数 `c_i`，令
$$Q_a=\sum_{i,j}\bar c_ic_j\,S^{(a)}_{2}(\theta f_i,f_j)\ \ge\ 0$$
（最后一步是 `CF404-C3-C4-FULL-CHAIN.md` §1 的 C-1：`T=M_fKM_f\succeq0`，`[T]`，全 `\beta`/全 `L`）。由 (a) 的逐点收敛，`Q_a\to Q=\sum\bar c_ic_jS_2(\theta f_i,f_j)\ge0`。对 `\mathcal D` 的任意有限族成立；再由 (b) 的连续性把 `Q\ge0` 延拓到全部检验函数。**一般 `n`（多重插入）同理由 `S_n` 的收敛与 C-1 在格点上的 OS 正性逐项取极限得到**（有限和，无交换极限问题）。∎

(d) **对称性。** `S_n^{(a)}` 在 `a\mathbb Z^4` 的超立方群与平移下不变；对固定的 `\mathcal D`-元组，取 `a_k\to0` 后极限保持该不变性（离散群在 `\mathcal S` 上的作用是强连续的）。∎

**`[T]` 注 2.1（本引理**不**需要胎紧）：** 引理 2 只用 `(UM)` 的**一致有界性**与 C-1；它甚至不要求 `\mu_{a_k}` 有弱极限。胎紧（引理 1）是给「极限测度存在」这条更强的路线用的；两条路线都不需要 `O(4)` 不变性。

---

## §5 引理 3：衰减率传递，以及 `\gamma` 判据的精确形式

**引理 3 `[T]`.** 设 `S^{(a)}_2` 的零动量 plaquette 通道满足
$$\big|K^{(a)}(t)\big|\le C\,e^{-m_a t},\qquad t=0,1,2,\dots\ \text{（格点步）},\tag{5.1}$$
（这正是 `CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1 的 `K(t)=\sum w_n\lambda_n^t` 加 `CF426` §2 的 (C-2) 形式，`[T]` 在 C-1+求和规则下给 `K\ge0`，指数型上界是 (C-2) 的输入）。则对子列极限：
$$\big|K(x_0)\big|\le C\,e^{-\liminf_a (m_a/a)\,|x_0|}\qquad(x_0=a t\ \text{物理时间}).\tag{5.2}$$

**证明.** `m_a t=m_a\,|x_0|/a=(m_a/a)|x_0|`；在固定 `x_0` 上取 `a\to0`，`e^{-(m_a/a)|x_0|}` 的 liminf 给出界。∎

**推论 3.1 `[T]`（三种指数的命运）。** 设 `m_a\ge c\,e^{-\gamma\beta(a)}`。
- `\gamma\gt c_{\rm req}`：`m_a/a\to0` ⇒ (5.2) 给 **零**信息（这正是 `CF405` 的 `-21.3`：`m_{\rm phys}\gtrsim ce^{-21.3\beta}\to0`）。
- `\gamma=c_{\rm req}`：由 (1.1)，`m_a/a\ \ge\ c\Lambda(2c_{\rm req}\beta)^{-51/121}\to0$（慢幂次）⇒ 仍**没有**正下界。
- `\gamma\lt c_{\rm req}`：`m_a/a\to\infty` ⇒ 对每个固定 `x_0\ne0`，`e^{-(m_a/a)|x_0|}\to0`，故由 (5.2)
$$\boxed{\ K(x_0)=0\quad\forall x_0\ne0\ }$$
即极限 2-点函数是**接触项**，连续理论**平凡**。

**`[T]` 推论 3.2（唯一可用的形状）。** 由 (5.2)，`m_*\gt0` 的充分必要形式（在「`m_a/a` 有正 liminf」这一层）是
$$m_a\ \ge\ m_*\,a(\beta)\quad\Longleftrightarrow\quad \liminf_{\beta\to\infty}\frac{m_{\beta,L}}{a(\beta)}\ \gt\ 0,\tag{5.3}$$
即 §8 的 (B1)。**它同时要求 `a(\beta)` 的次指数因子 `(2c_{\rm req}\beta)^{51/121}` 被匹配**；只匹配指数 `c_{\rm req}` 会给 `\beta^{-51/121}` 的缓慢衰减（推论 3.1 第二行）。

**`[T]` 注 3.3.** 推论 3.1 第三行用到的唯一事实是 (5.1) 对**一切** `t` 成立且 `m_a` 与 `L` 无关。若 (C-2) 的指数界只在 `|x-y|\ll L` 成立，则须把 `x_0` 固定后再取 `L\to\infty`（与 C-3a 的次序一致），结论不变。

---

## §6 引理 4：`(UM)` 的充分分解 —— `(UV)` + `Z_3`

**`[U]` 假设 `(UV)`（短程逐点界；Balaban 型 UV 稳定性的 2-点层）。** 存在 `C_{uv}\lt\infty`，使对一切 `a,\beta`、一切 plaquette 对 `P,P'`（格点坐标 `n,m`），
$$\Big|\mathrm{Cov}\big(\theta_P,\theta_{P'}\big)\Big|\ \le\ C_{uv}\,g^2\,|n-m|^{-4},\qquad \theta_P=\arccos\big(\tfrac12\mathrm{tr}\,U_P\big),\quad |n-m|\ge1.\tag{UV}$$

**`[T]` `(UV)` 的弱化地位。** `|n-m|=1` 时 `(UV)` 就是局部方差界 `\mathrm{Var}(\theta_P)\le Cg^2`：由 `1-\cos\theta\ge c\theta^2`（`|\theta|\le\pi/2`）与 `1-\cos\theta\ge1`（`|\theta|\gt\pi/2`）得
$$\mathbb E[\theta_P^2]\ \le\ \tilde C\,\mathbb E[1-\cos\theta_P]\ =\ \tilde C\,\Big\langle 1-\tfrac12\mathrm{tr}\,U_P\Big\rangle\ \le\ Cg^2,$$
其中 `\langle1-\tfrac12\mathrm{tr}U_P\rangle\le\min(1,c/\beta)` 是 plaquette 界（`CF426-TOTAL-ACCOUNT.md` §1 的工具层；本文件只用大 `\beta` 端 `O(1/\beta)=O(g^2)`）。⇒ `(UV)` 只比已有的 `[T]` 多要求**多项式衰减** `|n-m|^{-4}`，这是场强 2-点函数的正则短程行为。

**引理 4 `[T]`（在 `(UV)` 下）：** 设 `\Phi_a(f):=(a^2/g)\sum_P f(x_P)\,\theta_P\,\varepsilon_{\mu\nu}`（分片常数插值；张量指标逐分量相同）。则对一切 `f\in C_c^\infty`、一切 `a`，
$$\mathbb E\big|\Phi_a(f)\big|^2\ \le\ C\,C_{uv}\,\ln\!\frac{1}{a}\,\|f\|_\infty\|f\|_{L^1}\ +\ C'\|f\|_\infty^2.\tag{6.1}$$
故取 `Z_3(a):=\max\{1,\ \ln(1/(a\Lambda))/\ln(1/(a_0\Lambda))\}`、`\Phi_a^{\rm ren}:=Z_3(a)^{-1/2}\Phi_a`，得
$$\sup_a\ \mathbb E\big|\Phi_a^{\rm ren}(f)\big|^2\ \le\ C''\|f\|_\infty\|f\|_{L^1}\ \le\ C_{p}\|f\|^2_{H^{p}}\quad(p\gt2).\tag{6.2}$$

**证明.**
(1) `\mathbb E|\Phi_a(f)|^2=(a^4/g^2)\sum_{P,P'}f_P\overline{f_{P'}}\,\mathrm{Cov}(\theta_P,\theta_{P'})`。
(2) 由 `(UV)`：`\le a^4C_{uv}\sum_{n,m}|f_n||f_m||n-m|^{-4}`。
(3) 内和：固定 `n`，`\sum_{m\ne n}|f_m||n-m|^{-4}\le\|f\|_\infty\sum_{0\lt|m-n|\le R/a}|m-n|^{-4}`，其中 `R={\rm diam\,supp}f`。在 `\mathbb Z^4` 上 `\sum_{0\lt|k|\le K}|k|^{-4}\le 4\pi^2\ln(eK)`（逐壳 `|k|\in[j,j+1)` 有 `O(j^3)` 个点，壳和 `\le Cj^{-1}`，调和和）。⇒ 内和 `\le C\|f\|_\infty\ln(eR/a)`。
(4) 再乘 `\sum_n|f_n|\le a^{-4}\|f\|_{L^1}+o(a^{-4})`：得 `C\,a^4C_{uv}\|f\|_\infty\ln(1/a)\cdot a^{-4}\|f\|_{L^1}`，即 (6.1)。零距离项 `n=m` 另计，贡献 `a^4C_{uv}g^{-2}\cdot g^2\sum_n|f_n|^2\le C'\|f\|_\infty^2`。
(5) `Z_3` 的定义消去 `\ln(1/a)` ⇒ (6.2)。∎

**`[T]` 注 4.1（这解释了 UV 重整化的来源）：** (6.1) 的 `\ln(1/a)` 就是场强 2-点函数的对数发散；`Z_3` 即标准的波函数重整化，其**一圈对数系数**（反常维数）是外部标准量，本文件**不**需要它 —— 引理 4 只证明「存在一个使矩一致的归一化序列」。

**`[U]` 注 4.2（从 `n=2` 到 `(UM)` 的 `n\ge3`）：** 引理 4 只给 `n=2`。要得到 `(UM)` 的全部 `n`，需要**指数矩**（Gaussian domination 型）或等价的逐阶图界。这是 `(UV)` 的「高阶版」，也正是 `FORK4-R181-BALABAN-MAY-COVER-HUV.md` 与 `FORK4-R184-LITERATURE-CONSISTENT-UV-NOT-MASSGAP.md` 所指的 Balaban 层面。⇒ `(UM)` 的**内容** = `(UV)` + 高阶指数矩 + `Z_3`；**它不包含任何 IR/质量信息**。

---

## §7 标定：现有 `[T]` 资产**不能**给出 `(UM)`

**`[T]` 命题 7.1（求和规则只控制零动量）。** 记 `C(x)=\mathrm{Cov}(q_0,q_x)`（`q_P=\tfrac12\mathrm{tr}U_P`），`\hat C(p)=\sum_xe^{ipx}C(x)`。`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §2 的求和规则是
$$\hat C(0)=\sum_xC(x)\ \le\ \chi_L\ \le\ 1.\tag{7.1}$$
而任何物理尺度光滑化的 2-点量是 `\sum_{x,y}f(x)f(y)C(x-y)=\frac1{(2\pi)^4}\int|\hat f(p)|^2\hat C(p)\,dp`，它需要 `\hat C` 在 `\hat f` 支撑处的值。**`(7.1)` 只给 `p=0` 一个标量约束**；另一个 `[T]` 标量约束是 `\mathrm{Var}(q_0)=C(0)=\frac1{(2\pi)^4}\int\hat C\le1`。两个标量约束与 `\sup_p\hat C(p)` 任意大**相容**（例如把 `\hat C` 的总质量搬到任意一个非零壳层上）。⇒ **求和规则机器给不出 `(UM)`。** ∎

**`[T]` 命题 7.2（未归一化场胎紧但退化）。** 取 `\Phi^{q}_a(f)=a^4\sum_Pf(x_P)(q_P-\langle q_P\rangle)`。则 `|\Phi^q_a(f)|\le2a^4\sum_P|f|\le2\|f\|_{L^1}+o(1)` ⇒ 矩一致有界、胎紧 `[T]`。但 `\langle q_P\rangle\to1`（`CF430` §6 的 `\langle q\rangle` 随 `\beta` 单调上升；`CF405` §4 的 `\mathrm{Var}(q_0)\to0` 同向）⇒ `\Phi^q_a\to0`，极限退化。⇒ **有界观测量的胎紧是免费的，但给出的是零场。**

**`[T]` 命题 7.3（`q` 与 `\theta` 不同阶）。** `(UM)` 需要的是 `\theta`（物理场强 `\propto\theta/(ga^2)`）的矩；而 `[T]` 资产（(C-2)、求和规则、`\mathrm{Var}(q_0)`）都是 `q=\cos\theta` 的泛函。`q-\langle q\rangle\approx-\tfrac12\theta^2+O(\theta^4)` 是 `\theta` 的**二次**函数 ⇒ `\mathrm{Cov}(q,q')` 只控制 `\theta` 的**四阶**连通量，**不含**`\mathrm{Cov}(\theta,\theta')` 的信息。⇒ `(UM)` 不在已引 `[T]` 资产的推论集内。∎

**`[T]` 结论（§7）：** `(UM)` 是**独立输入**，其内容纯 UV，不含质量。这也是 §0 更正「B 完全依赖 A 的速率」的依据：B2 的胎紧只需 `(UM)`（`n=2` 甚至够），**不需要 B1**。

---

## §8 B1 的显式条件陈述（并更正 `CF405` 的判据读法）

**`[T]` 命题 8.1（判据）。** 记 `c_{\rm req}=3\pi^2/11`、`a(\beta)` 如 (1.1)。下列三条等价：
$$\text{(a) } \exists m_*\gt0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \forall L:\ m_{\beta,L}\ge m_*a(\beta);$$
$$\text{(b) } \liminf_{\beta\to\infty,\ L\to\infty}\ \frac{m_{\beta,L}}{a(\beta)}\ \gt\ 0;$$
$$\text{(c) } \exists m_*\gt0:\ \liminf_{\beta\to\infty}\ \big(m_{\beta,L}\,e^{c_{\rm req}\beta}\,(2c_{\rm req}\beta)^{-51/121}\big)\ \ge\ m_*/\Lambda\quad\text{对一切 }L\ \text{一致}.$$
**证明.** (a)⇔(b) 是定义；(b)⇔(c) 代入 (1.1)。∎

**`[T]` 命题 8.2（纯指数界全部不合格）。** 设 `m_{\beta,L}\ge ce^{-\gamma\beta}`（`c\gt0`，`\beta\ge\beta_0`，`L` 任意）。则：
1. `\gamma\gt c_{\rm req}` ⇒ `m_{\rm phys}=m/a\le$ 无正下界（`m_{\rm phys}\gtrsim ce^{-(\gamma-c_{\rm req})\beta}\to0`）；
2. `\gamma=c_{\rm req}` ⇒ `m_{\rm phys}\ge c\Lambda(2c_{\rm req}\beta)^{-51/121}\to0`；
3. `\gamma\lt c_{\rm req}` ⇒ `m_{\rm phys}\ge ce^{(c_{\rm req}-\gamma)\beta}(2c_{\rm req}\beta)^{-51/121}\to\infty`，且由 (5.2) 极限 2-点函数在 `x\ne0` 上为 `0`。

**⇒ `CF405-CONTINUUM-GAP-QUANTIFIED.md` §2 的判据「指数 `<2.6917`」必须替换为 (a)/(c)。** 那里第 1 行的算术（`m_{\rm phys}\ge ce^{-21.3\beta}`）保留为 `[T]`；被更正的是「把 `\gamma` 压到 `<c_{\rm req}` 就能解决 C-3b」这一步推论：它在 `\gamma<c_{\rm req}` 时给出的是**平凡极限**，在 `\gamma=c_{\rm req}` 时给的是**零下界**，两者都不行。

**`[T]` 命题 8.3（为什么 (a) 才是“物理上正确”的形式）。** 物理预期是 `m_{\rm phys}\to m_{\rm phys}^{\rm cont}\in(0,\infty)`，即 `m_{\beta,L}=m^{\rm cont}_{\rm phys}\,a(\beta)(1+o(1))`。故 (a) 不是一个人为加码的条件，而是**唯一与 `a(\beta)` 的完整（含两圈幂次）标度相容的形状**。

**`[U]` 因此 B1 的精确形式（交给 RG-架构师）：** 证明 (c)，即
$$\boxed{\ \exists\beta_0\ \exists c_*\gt0\ \forall\beta\ge\beta_0\ \forall L:\quad \frac{m_{\beta,L}}{a(\beta)}\ \ge\ c_*\ }$$
**其中 `a(\beta)` 必须用 (1.1) 的完整式（含 `(2c_{\rm req}\beta)^{51/121}`），不许只留 `e^{-c_{\rm req}\beta}`。** 若只能给指数，则必须同时给**幂次匹配**：`m_{\beta,L}\ge c\,e^{-c_{\rm req}\beta}\beta^{51/121}\,(1-o(1))`。

---

## §9 残余 = 哪一条命题，需要什么量词序

**`[T]` B2 的残余只有一条（其余全 `[T]`）：**
$$\textbf{(UM)}\ :\quad \forall n\ \exists p_n,C_n\ \forall a\le a_0\ \forall f_1,\dots,f_n\in\mathcal S:\quad \mathbb E_{\mu_a}\Big[\prod_{i=1}^n|\Phi_a(f_i)|\Big]\ \le\ C_n\prod_i\|f_i\|_{H^{p_n}}.$$
**它需要什么：** 见 §6 —— `(UV)`（`|x-y|^{-4}` 型短程逐点界，2-点层）+ 高阶指数矩（Gaussian domination 层）+ `Z_3` 归一化。**量词序：`C_n` 与 `p_n` 先于 `a` 取定，对一切 `a` 一致；不许 `C_n=C_n(a)`。**
**它不需要：** B1、C-2、质量隙、`L`-一致聚类。⇒ B2 与「质量」是**正交**的两件事；`CF426-TOTAL-ACCOUNT.md` §2 的「A 先于 B」只在**隙的传递**（§5）上成立，在**极限存在性**上不成立。

**`[T]` B1 的残余（§8）：** (c)，含两圈幂次匹配。它与 `CF405` §1 的算术相容，与 §2 的「`<2.6917`」判据**不相容**（`[T]` 更正）。

**`[U]` 第三件（不在 B2 内，但连续极限需要）：** `O(4)` 恢复。依 `C1-OS-CLOSURE.md` 第 38 轮更正，它**不**由 OS2+OS3+OS4+超立方对称性推出；`FORK3-R2-OS1-INDEPENDENCE.md` 定理 5 给出反例。⇒ 它是独立输入（Symanzik/`c_\mu(a)\to0`）。

**接口。**
- 与 **RG-架构师**：只交换 §8 的 (c) 与 `c_{\rm req}=2.691710291206`、`51/121=0.4214876033`、`(1.2)` 的系数 `17/(11\pi^2)`。
- 与 **文献官**：需要核 Balaban 系列是否给出 `(UV)` 的 **`|x-y|^{-4}` 逐点形式**与**高阶指数矩**（`FORK4-R181-BALABAN-MAY-COVER-HUV.md` 的 ① 就是这件事的 2-点版）。
- 与 **数值执手**：本轮无格点作业（纯解析）；§1 的算术自查已用 `pwsh` 执行（工具 OK）。

---

## §10 状态表

| 件 | 判 | 依据 |
|---|---|---|
`(1.1)` 的两圈标度形式 | `[C]`（外部标准 + `[T]` 的单圈） | §1 |
`(1.2)` 显式 `\beta(a)` | `[C]` | §1 |
`(UM)` ⇒ 胎紧 | **`[T]`** | 引理 1 |
`(UM)` ⇒ Schwinger 子列 + OS2 + OS0 | **`[T]`** | 引理 2 |
`(\text{B1})` ⇒ 隙传递；三种指数的命运 | **`[T]`** | 引理 3、命题 8.1–8.3 |
`(UV)` + `Z_3` ⇒ `(UM)` 的 `n=2` 层 | **`[T]`** | 引理 4 |
`(UM)` 的 `n\ge3`（指数矩） | **`[U]`** | 注 4.2 |
`(UM)` 本身 | **`[U]`** | §2、§9 |
`(UV)` | **`[U]`** | §6 |
`O(4)` 恢复 | **`[U]`**（不在 B2 内） | `C1-OS-CLOSURE.md` 第 38 轮更正 |
`(\text{B1})` 的 (c) | **`[U]`**（RG-架构师） | §8 |

**`[T]` 一句话：** B2 = `(UM)`；B1 = 标度匹配 `m_{\beta,L}\ge m_*a(\beta)`。两者正交，各自只需一条显式命题；`CF405` 的「`<2.6917`」判据已在此更正。
