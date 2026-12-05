# NTA-12 · `(R'')` 的无条件化：融合规则 + 单根 KP + 树图不等式 ⇒ `K(1) ≥ β⁴/2048`（Wilson，`∀L`）

> goal `goal-77d839a8`（C-3b · NT-A）· 第 84 轮 · 2026-11-30
> 状态: **`[T]`**（§3 字符系数界与融合/最小阶引理；§4 单根 KP 判据；§5 外源归一化、绝对收敛、前导项与余项）+ **`[T]` 模树图不等式**（§5 定理 5.2：`docs/C2E2-4-HACT-PROOF.md` §1.3 的 BBF/Penrose 树图不等式；标准组合恒等式，该文件已核到两处一致表述）+ **`[U]`**（`(M1'b)` 块化锚的扰动稳定性、`(M2c')` 落点、`(V)`、`(NT)`、C-3b）
> 前置: `docs/C3B-M3-UP-STRONG-COUPLING-ANCHOR.md`（§1 推论 1.2、§9.4、§10、§11.1–§11.5）、`docs/AUDIT-C3B-INTERFACE.md`（§13.2、§17、§18）、`docs/C2E2-4-HACT-PROOF.md`（§1.3、§1.4）、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`（§1、§3.3）、`docs/REFS-C3B-KP.md`（§9）、`docs/NTA-11-BG1-SPLIT-FLOW-STABILITY-WEIGHT.md`（§2.1、§3、§5、§7）、`docs/C3B-NT-TRIVIALITY-UPPER.md`（§9.3、§9.5）
> 若本文件推翻了某结论：**更正** `docs/NTA-11-BG1-SPLIT-FLOW-STABILITY-WEIGHT.md` §2.1/§7 的 `(UP) [U]`（只引 §9.4、未消费 §10–§11；Wilson 版 `(R'')` 本文件已证）；**登记** `docs/C3B-M3-UP-STRONG-COUPLING-ANCHOR.md` §11.5 的等级可从「`[T]` 模 K–P/B–Z」升为「`[T]` 模树图不等式」（Wilson 版；不改该文件）；**登记** `docs/AUDIT-C3B-INTERFACE.md` §13.2-1 的「相容 = 无公共 plaquette」应为「无公共**链**」（Haar 积分按链因子化；只改计数常数，不改结论），§13.2-6 的 `(CE1)` 偶覆盖已由本文件 §3 的融合规则落实。
> 撤回台账核验: 已查 `docs/INDEX-CANONICAL.md` §3 与 §8.2；不引 `χ_L≤1` 逐点版（§3 #32）、`λ₂≤1−c` 常数版（§3 #13）、`m=−lnλ₂(T)` 为物理质量（§8.2 R4）。**不引入新外部输入**：唯一未自证的是树图不等式（标准组合恒等式）。
> **不宣称**: `(M1'b)`、`(M2c')`、`(V)`、`(NT)`、C-3b、Clay 全未证；本文件只填 `(R'')` 这一格。

---

## §0 三句

1. **`(R'')` 不是 `[U]`——NTA-11 的 `(UP) [U]` 是陈旧口径。** `docs/C3B-M3-UP-STRONG-COUPLING-ANCHOR.md` §10–§11 已把 `(R'')` 归约到一张体积一致的 hopping 展开 `(CE)`，并把 `(CE1)(CE2)(CE4)` 证掉、`(CE3)` 压在 K–P/B–Z 上；`docs/AUDIT-C3B-INTERFACE.md` §13.2-1/§13.2-4/§17/§18 接受该链并核过 B–Z `(5)(6)`。NTA-11 §2.1 只引 §9.4，没有消费 §10–§11。
2. **本文件把外部输入从 `ext-CE3`（K–P/B–Z）降到树图不等式。** 用 `docs/C2E2-4-HACT-PROOF.md` §1.4 的单根 KP 归纳（不引 K–P 定理）+ 本文件 §3 的融合/最小阶引理，得 Wilson 版
   $$\boxed{\ \exists\beta_*>0\ \forall L\ge2\ \forall\beta\in(0,\beta_*]:\quad K(1)\ \ge\ \frac{\beta^4}{2048}\ }$$
   即 `(R'')` 以 `n₀=4`、`c=1/2048`、`β₁=β_*/2` 成立（§5 定理 5.2）。
3. **本文件不证块化锚。** 块化路线的 `(UP)` 还要 `(M1'b)`（`S` 在 `β_bS_W` 的 `ε`-邻域内时 tube 系数保持正）；`(R'')` 只覆盖 Wilson 作用量。`(M1'b)` 仍是 `[U]`（§6）。

---

## §1 `(R'')` 的逐字形式、窗口、量词、归一化

### 1.1 对象与归一化

4D 环面 `Λ_L=T_L^3×T_{L_t}`（`L≥2`），各向同性 `β_s=β_t=β`，Wilson 作用量 `S_W=Σ_P(1-q_P)`、`q_P=\tfrac12\mathrm{Re\,tr}\,U_P∈[-1,1]`、测度 `μ_β∝e^{-βS_W}`。取 12-平面空间 plaquette 的零动量关联（`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1 逐字）：
$$K(t):=\sum_{\vec y\in T_L^3}\mathrm{Cov}_{\mu_\beta}\big(q_{(0,\vec0)},\,q_{(t,\vec y)}\big).$$
**归一化**：`K(1)` 是**零动量**关联（不是体积平均），`K(0)` 是同一归一化；比值 `ρ(β)=K(1)/K(0)` 与归一化无关。`K(0)≤1` 是 `[T]`（`docs/CF430` §3 定理 3.3：`Var_μ(q_P)≤K(0)≤1`）。

### 1.2 `(R'')` 的逐字量词与常数

$$\textbf{(R'')}\quad \exists\beta_1\in(0,\beta_*)\ \exists c>0\ \exists n_0<\infty\ \forall\beta\in[\beta_1,\beta_*]\ \forall L:\quad K(1)\ \ge\ c\,\beta^{n_0}.$$
出处：`docs/C3B-M3-UP-STRONG-COUPLING-ANCHOR.md` §9.4（该文件记「唯一实质缺口」）与 `docs/NTA-11-BG1-SPLIT-FLOW-STABILITY-WEIGHT.md` §2.1。**`β_*` 指哪个量（必须写死）**：在 `(R'')` 里 `β_*` 是**强耦合簇展开半径**（B–Z/K–P 判据成立的 `β` 上端，`docs/REFS-C3B-KP.md` §5 与 `docs/AUDIT-C3B-INTERFACE.md` §17.3/§18.2）；**不是**块化流的落点 `β^{(K)}`、也不是 `(M2c')` 的落点窗上端。`docs/C3B-NT-TRIVIALITY-UPPER.md` §9.5 的「两个 `β_*` 不是同一个量」正是此账；本文件 §6.3 复述。

**`n₀` 允许依赖什么**：`n₀=4`，与 `β`、`L`、`β_*` 都无关（本文件 §3 的融合引理给出最小阶 4；不是「零点阶有限」的一般论证）。
**`c` 允许依赖什么**：`c=1/2048` 只依赖 §3 的通用常数与 §5 的余项选择；与 `β,L` 无关。
**`L`-一致性要求什么**：动物计数（§4.1）与 Haar 积分界（§3.1）都对 `L` 一致；环面上的缠绕只增不减计数（§4.1 的抬升论证），故 `c,β_*` 与 `L` 无关。`L=2` 是最小非退化空间格点；`L<2` 不在本文件。

### 1.3 结论的用途

由 `docs/C3B-M3-UP-STRONG-COUPLING-ANCHOR.md` §1 推论 1.2（`[T]`）：`m_L(β)≤−log(K(1)/K(0))`。故 `(R'')` 给
$$m_L(\beta)\ \le\ 4\log\frac1\beta+\log 2048\qquad(\beta\in[\beta_1,\beta_*],\ \forall L),$$
即 `(M3-up)` 的 Wilson 版以 `C₀=4\log(1/\beta_1)+\log2048` 成立（模本文件 §5 的树图不等式）。

---

## §2 现有链的三处口径更正（先登记，后使用）

### 2.1 `(CE1)` 的一般句：偶覆盖 → 融合规则

`docs/C3B-M3-UP-STRONG-COUPLING-ANCHOR.md` §10.2 `(CE1)` 写「每条链被覆盖次数为偶」。**这只对 `j=1/2` 成立**（`docs/AUDIT-C3B-INTERFACE.md` §13.2-6 的反例：同一链上 3 个 `j=1` 给 `1⊗1⊗1∋0`，覆盖数为奇但非零）。正确的一般判据是**融合规则**：对每条链，其上各 plaquette 标签（含插入 `q_0,q_1` 的 `1/2`）的张量积含平凡表示。本文件 §3 用融合规则重写聚合物定义；`j=1/2` 时它退化为偶载。

### 2.2 字符系数界：显示式须替换

`docs/C3B-M3-UP-STRONG-COUPLING-ANCHOR.md` §11.3 显示的 `|c_j|≤(2j+1)\beta^{2j}e^{\beta}/(2j+1)!` 对 `j=1/2` 为假。**正确**（`docs/AUDIT-C3B-INTERFACE.md` §13.2-5 逐字核过）：
$$c_j(\beta)=e^{-\beta}\sum_{m\ge2j}\frac{\beta^m}{m!}\int q^m\chi_j,\qquad \left|\int q^m\chi_j\right|\le 2j+1\ \Longrightarrow\ |c_j|\le\frac{(2j+1)\beta^{2j}}{(2j)!}\quad(j\ge\tfrac12),$$
且 `c_0=1-\beta+O(\beta^2)`。本文件 §3 的代价函数 `o(j)` 按此界定义。

### 2.3 相容关系：共 plaquette → 共链

`docs/AUDIT-C3B-INTERFACE.md` §13.2-1 与 `docs/REFS-C3B-KP.md` §4 R1 写「相容 = 无公共 plaquette」。**Haar 积分是按链因子化的**：两个 plaquette 集只要共一条链，其链积分就耦合；而两个不同 plaquette 可以共链而不共 plaquette。正确的聚合物不相容关系是**共链**（`docs/C2E2-4-HACT-PROOF.md` §1.2 逐字：`A\nsim A'\iff A\cap A'\ne\varnothing`（共享细链））。本文件 §4 用共链；这只改计数常数（4D 中每链 6 个 plaquette、每 plaquette 20 个共链邻 plaquette），不改任何结论。

### 2.4 `K(0)` 的常数

用 `K(0)≤1`（`[T]`，`docs/CF430` §3 定理 3.3），不用不在 `(CE)` 内的 `K(0)≤1/2`。`ρ≥β^4/2048` 与 `C₀` 的 `\log2048` 都按 `K(0)≤1` 记账（`docs/AUDIT-C3B-INTERFACE.md` §13.2-8 同一口径）。

---

## §3 字符展开、代价函数与融合/最小阶引理

### 3.1 字符展开（`[T]`）

对每个 plaquette，
$$e^{-\beta(1-q_P)}=\sum_{j\in\{0,\frac12,1,\dots\}}c_j(\beta)\chi_j(U_P),\qquad \chi_0=1,\ \chi_{1/2}=2q_P,\ \int\chi_j\chi_{j'}=\delta_{jj'}.$$
记 `t_P:=e^{-\beta(1-q_P)}-1`，`b_0:=c_0-1`、`b_j:=c_j`（`j\ge1/2`）。由 §2.2：
$$|b_0|\le C\beta,\qquad |b_j|\le C\beta^{2j}\quad(j\ge\tfrac12),$$
`C<\infty` 为通用常数（例如 `C=4.5`，`\beta\le1`；`docs/AUDIT-C3B-INTERFACE.md` §13.2-5 的 `C=9/2`）。

**代价函数**：`o(0):=1`、`o(j):=2j`（`j\ge1/2`）。对有限标签集 `A`（每个 plaquette 一个标签），
$$\mathrm{cost}(A):=\sum_{P\in A}o(j_P),\qquad |w(A)|\le (C\beta)^{\mathrm{cost}(A)},$$
其中 `w(A):=\big(\prod_{P\in A}b_{j_P}\big)\int\prod_{P\in A}\chi_{j_P}\,dU`（`|\chi_j|\le2j+1` 的因子吸收进 `C`：`(2j+1)\beta^{2j}\le C'\beta^{o(j)}`）。

### 3.2 引理 3.1（融合/最小阶；`[T]`）

**引理 3.1.** 设 `A` 是有限 plaquette 集、每点带标签 `j_P`，且 `A` **连通**（共链图连通）；`P_0,P_1` 是两个**不共链**的空间 plaquette（插入点），`q_0=\tfrac12\chi_{1/2}(U_{P_0})`、`q_1=\tfrac12\chi_{1/2}(U_{P_1})`。若
$$I(A):=\int q_0\,q_1\prod_{P\in A}\chi_{j_P}(U_P)\,dU\ \ne\ 0,$$
则 `cost(A)≥4`。进一步，`cost(A)=4` **当且仅当** `P_0,P_1\notin A`、`A` 恰为「`P_0` 的 4 条边对应的 4 个时间 plaquette」、且四者全带 `j=1/2`（最小 tube）。

**证明.**
（i）**`P_0\notin A` 的情形**：`q_0` 在 `P_0` 的每条链上是单个 `j=1/2`。链积分非零要求该链上其余标签的积 `X` 满足 `1/2\otimes X\ni0`，即 `X\ni1/2`。`A` 中任一 plaquette `P\ne P_0` 与 `P_0` 至多共一条链；`P` 的标签 `j_P` 在它自己的 4 条链上是同一个表示。若 `j_P=1/2`，它给该链贡献 `1/2`，代价 `o=1`；若 `j_P\ge1`，`j_P` 不含 `1/2`（半整数 `j` 中只有 `j=1/2` 本身含 `1/2`；`1` 与再一个 `1/2` 的组合虽含 `1/2`，代价 `2+1>1`）。故 `P_0` 的 4 条链各需至少一个 `j=1/2` 的 `A`-plaquette，且不同链不能由同一 `P\ne P_0` 覆盖（至多共一条链）。于是 `cost(A)≥4`，等号要求恰 4 个 `j=1/2` 的 plaquette，每个覆盖 `P_0` 的一条链。
（ii）**`P_0\in A` 的情形**：局部函数是 `q_0\cdot\chi_{j_{P_0}}`，它按 `\chi_{1/2}\chi_j=\sum_{j'=|j-1/2|}^{j+1/2}\chi_{j'}` 分解；代价 `o(j_{P_0})≥1`。若分解出的局域标签 `j'=1/2`（只可能来自 `j_{P_0}=0`，代价 1），则每条链上其余标签须含 `1/2`，又需 4 个 `j=1/2` 的 `A`-plaquette，总代价 `≥1+4=5`。若 `j'=0` 或 `1`（来自 `j_{P_0}=1/2`，代价 1），则 `q_0` 分别被吸收为平凡或变成伴随；`j'=0` 不传播，链上第一个非平凡传播必须重新引入 `1/2`，仍至少需 4 条链的 `1/2` 载体，总代价 `≥1+4=5`；`j'=1` 的每条链需另一个 `1` 或两个 `1/2`，代价每链 `≥2`，总 `≥1+8=9`。若 `j'\ge3/2`，代价更大。故 `P_0\in A` 时 `cost≥5`；`P_1\in A` 对称。
（iii）**等号**：由（i）（ii），`cost=4` 只能是（i）的等号：`P_0,P_1\notin A`，恰 4 个 `j=1/2` 的 `A`-plaquette。**连通性在此不可去**：若 `A` 不连通，「覆盖 `P_0` 的 4 个」与「覆盖 `P_1` 的 4 个」可以是两组不同的 plaquette（总代价 8），故 `cost=4` + 连通性迫使同一组 4 个同时服务两端。于是每个 plaquette 必须各覆盖 `P_0` 的一条链与 `P_1` 的对应链，即它同时共 `P_0` 与 `P_1` 的一条链——这唯一地是时间 plaquette（`P_0` 的边 `e` 与 `P_1` 的同一空间边 `e` 之间的 `(e,4)` 面）。4 条边给出 4 个时间 plaquette，即 tube。∎

**注 3.1a（连通性不可去）.** 不连通的 `A={P_0,P_1}`、两端都取 `j=1/2` 的 `\chi_0` 分项给 `I(A)=(\tfrac12\int\chi_{1/2}^2)^2=\tfrac14\ne0`、`cost=2<4`。这是引理 3.1 必须假设连通的原因；在 §5 的连通簇展开中，`\{P_0\}` 与 `\{P_1\}` 相容（不共链）⇒ 该两块集合的 `\varphi^T=0`，故不出现。

**推论 3.2.** 在 §5 的簇展开中，`K(1)` 的 `cost<4` 项精确为零；`cost=4` 的唯一非零并集是 tube；其余项 `cost≥5`。

---

## §4 单根 KP 判据（`[T]`）

### 4.1 聚合物气与计数

**聚合物**：有限的**连通**标签集 `A`（连通 = 共链图连通），权重 `w(A)` 如 §3.1；两个聚合物 `A\nsim B` 当且仅当它们共一条链。`a(A):=|A|`（plaquette 数）。**计数引理**：固定 plaquette 集 `A`，与 `A` 不相容的、大小 `n` 的连通标签集个数 `≤20|A|\,C_{\rm an}^{\,n-1}`，其中 `20` 来自 4D：每条链有 `2(d-1)=6` 个 plaquette，每 plaquette 4 条链，故共链邻 plaquette 数 `4\cdot(6-1)=20`；`C_{\rm an}<\infty` 是格点动物常数。**`L`-一致性**：把连通集的一棵生成树抬到万有覆盖 `\mathbb Z^4`（树无环，抬升单射），得 `C_{\rm an}` 与环面 `L` 无关（缠绕只增不减计数）；故计数对一切 `L≥2` 一致。

### 4.2 引理 4.1（KP 判据；`[T]`）

**引理 4.1.** 存在显式 `β_{\rm KP}>0`，使对一切 `β≤β_{\rm KP}`、一切聚合物 `A`：
$$\sum_{A'\nsim A}|w(A')|\,e^{|A'|}\ \le\ |A|.$$
**证明.** 由 §3.1 的 `|w(A')|≤(Cβ)^{|A'|}` 与 §4.1 的计数，
$$\sum_{A'\nsim A}|w(A')|e^{|A'|}\ \le\ 20|A|\sum_{n\ge1}\big(C_{\rm an}Ce\beta\big)^n\ \le\ 20|A|\cdot\frac{C_{\rm an}Ce\beta}{1-C_{\rm an}Ce\beta}.$$
取 `β_{\rm KP}:=1/(40C_{\rm an}Ce)`，右端 `≤20|A|\cdot(1/40)/(1-1/40)\le|A|`。∎

### 4.3 单根树界（引用 `docs/C2E2-4-HACT-PROOF.md` §1.4）

`docs/C2E2-4-HACT-PROOF.md` §1.4 的**引理 C**（其证明只用 §1.3 的树图不等式 + 归纳，不用 K–P 定理）：若 `(KP)` 成立，则对每个聚合物 `A_0`，
$$\sum_{\Gamma\ni A_0}\big|\varphi^T(\Gamma)\big|\prod_{A\in\Gamma\setminus A_0}|w(A)|\ \le\ e^{a(A_0)}-1.$$
这里 `\varphi^T` 是硬核聚合物气的 Ursell 系数（`docs/C2E2-4` §1.2 逐字）。本文件的 `(KP)` 是引理 4.1 的 `a(A)=|A|` 版本，逐字匹配。

**唯一外部输入**：`docs/C2E2-4` §1.3 的树图不等式（BBF/Penrose；标准组合恒等式，两处一致表述已核，DOI 未逐字核）。除此之外本文件自足。

---

## §5 `(R'')` 的证明

### 5.1 源、归一化与簇展开

令
$$\Xi(z_0,z_1):=\int e^{z_0q_0+z_1q_1}\prod_P e^{-\beta(1-q_P)}\,dU,\qquad K(1)=\frac{\partial^2}{\partial z_0\partial z_1}\log\Xi\Big|_{z=0}.$$
把每个 plaquette 的 Boltzmann 因子按 §3.1 展开成标签；`\Xi(z)` 是「连通标签聚合物」气（相容 = 不共链）的配分函数：
$$\Xi(z)=\sum_{\text{相容聚合物集}}\prod_{A}W_A(z),\qquad W_A(z):=\int e^{z_0q_0+z_1q_1}\prod_{P\in A}b_{j_P}\chi_{j_P}(U_P)\,dU,$$
空集给 `W_\varnothing(z)=\int e^{z_0q_0+z_1q_1}dU`。归一化活动度
$$J_A(z):=\frac{W_A(z)}{W_\varnothing(z)},\qquad |J_A(z)|\le (C_z\beta)^{|A|}\quad(|z_0|,|z_1|\le2),$$
`C_z<\infty` 吸收 `e^{|z_0|+|z_1|}` 与 `|W_\varnothing(z)|\ge e^{-|z_0|-|z_1|}` 的下界。标准聚合物气簇展开（空集归一为 1）：
$$\log\frac{\Xi(z)}{W_\varnothing(z)}=\sum_{\Gamma}\varphi^T(\Gamma)\prod_{A\in\Gamma}J_A(z),\tag{5.1}$$
`\Gamma` 遍历非空的相容聚合物集（连通簇），`\varphi^T` 是硬核 Ursell 系数。于是
$$K(1)=\frac{\partial^2}{\partial z_0\partial z_1}\log W_\varnothing\Big|_0+\sum_{\Gamma}\varphi^T(\Gamma)\,\frac{\partial^2}{\partial z_0\partial z_1}\Big(\prod_{A\in\Gamma}J_A(z)\Big)\Big|_0.\tag{5.2}$$
第一项为零：`P_0,P_1` 不共链 ⇒ `W_\varnothing(z)=f(z_0)f(z_1)`、`f(z)=\int e^{zq}dU`、`f'(0)=\int q\,dU=0`，故 `\partial^2\log W_\varnothing|_0=0`。

### 5.2 引理 5.1（一致绝对收敛；`[T]` 模树图不等式）

**引理 5.1.** 存在 `β_0>0`，使对一切 `β\leβ_0`、`|z_0|,|z_1|\le2`：
(a) 式 (5.1) 绝对收敛，且对每个聚合物 `A_0`，
$$\sum_{\Gamma\ni A_0}\big|\varphi^T(\Gamma)\big|\prod_{A\in\Gamma\setminus A_0}|J_A(z)|\ \le\ e^{|A_0|}-1;\tag{5.3}$$
(b) 式 (5.2) 的级数绝对收敛；把其中并集 `A=\bigcup_{A\in\Gamma}A` 的 `\mathrm{cost}(A)\ge5` 部分记作 `R`，则
$$|R|\ \le\ C_0\Big(\frac{\beta}{\beta_0}\Big)^5\qquad(\beta\le\beta_0),\qquad C_0<\infty\ \text{只依赖 }\beta_0\ \text{与通用常数}.$$
**证明.** (a) 由 `|J_A(z)|\le(C_zβ)^{|A|}`，§4.1 的计数与引理 4.1 的同一算术给 KP 判据 `\sum_{A'\nsim A}|J_{A'}(z)|e^{|A'|}\le|A|`，只要 `β\leβ_0`（`β_0` 按 `C_z` 缩小一个显式常数倍）。再由 `docs/C2E2-4` §1.4 引理 C 得 (5.3)。
(b) 式 (5.2) 每项是 `\varphi^T(\Gamma)` 乘 `\prod J_A(z)` 在 `z=0` 的两阶导数。Cauchy 估计（`|z_i|\le2`）每阶导数只多一个常数因子；乘积法则给 `n^2` 项（`n=\#\Gamma`），`n^2\le e^{|A|}`。故每项被 `C^{n}\prod(eC_zβ)^{|A|}` 控制；对 `(eC_zβ)` 再用一次 (a) 的 KP+树界即得绝对收敛。`\mathrm{cost}\ge5` 部分把 `|J_A(z)|` 的 `(Cβ)^{\mathrm{cost}}` 代入，在 `β_0` 处绝对收敛给出常数 `C_0`，再用 `(\beta/\beta_0)^{\mathrm{cost}}`（`\mathrm{cost}\ge5`）提出 `(\beta/\beta_0)^5`。∎

### 5.3 前导项（`[T]`，引用 §11.2 与审计）

最小 tube 的权重是 `docs/C3B-M3-UP-STRONG-COUPLING-ANCHOR.md` §11.2 的闭式（`\mathcal N_{\rm cube}=1/16`，`docs/AUDIT-C3B-INTERFACE.md` §13.2-3 独立核过）：
$$W_{\rm tube}^{01}=\frac14\,c_{1/2}(\beta)^4\,\mathcal N_{\rm cube}=\frac{\beta^4}{1024}+O(\beta^5),\qquad c_{1/2}(\beta)=\frac{\beta}{2}+O(\beta^3)\ (\text{含 }e^{-\beta}).$$
在式 (5.1) 中 tube 是**单个**连通聚合物（它的 4 个 plaquette 两两共链，任何 `\ge2` 块的划分都有共链对 ⇒ 不是相容集），故 `\Gamma=\{\text{tube}\}`、`\varphi^T=1`；且 `W_\varnothing(0)=1`、`W_\varnothing'(0)=0`，故
$$\frac{\partial^2}{\partial z_0\partial z_1}J_{\rm tube}\Big|_0=W_{\rm tube}^{01}.$$
这是式 (5.2) 的前导项，符号为**正**。

### 5.4 余项与 `(R'')`（`[T]` 模树图不等式）

由 §5.2(b)，式 (5.2) 中除 `\Gamma=\{\text{tube}\}` 外，按并集 `A` 分组；连通簇的并集 `A` 连通（每个聚合物连通、簇的共链图连通 ⇒ 并集共链图连通），故引理 3.1 适用。由引理 3.1，`\mathrm{cost}(A)<4` 的并集权重为零，`\mathrm{cost}=4` 唯一是 tube，其余 `\mathrm{cost}\ge5`。故（把 `W_{\rm tube}^{01}` 的 `O(\beta^5)` 也并入 `C`）
$$\big|K(1)-W_{\rm tube}^{01}\big|\ \le\ C_0\Big(\frac{\beta}{\beta_0}\Big)^5\ =\ \frac{C_0}{\beta_0^5}\,\beta^5\ \le\ C\,\beta^5,\qquad C:=\frac{C_0}{\beta_0^5}.$$
取 `β_*` 足够小使 `Cβ_*≤1/2048`（例如 `β_*=min(β_0,1/(2048C))`；非空），则对 `β\leβ_*`：
$$K(1)\ \ge\ \frac{\beta^4}{1024}-C\beta^5\ \ge\ \frac{\beta^4}{1024}-\frac{\beta^4}{2048}\ =\ \frac{\beta^4}{2048}.$$

### 5.5 定理 5.2（`(R'')`；`[T]` 模树图不等式）

**定理 5.2.** 对 4D 纯 `SU(2)` Wilson 理论（`β_s=β_t=β`、`L≥2`、任意 `L_t`），存在显式 `β_*>0`，使
$$\forall L\ \forall\beta\in(0,\beta_*]:\quad K(1)\ \ge\ \frac{\beta^4}{2048}.$$
因此 `(R'')` 成立：`β_1=β_*/2`、`n_0=4`、`c=1/2048`，`∀β\in[\beta_1,\beta_*]\ \forall L`。
**证明.** §5.1–§5.4。**唯一未自证输入**：`docs/C2E2-4-HACT-PROOF.md` §1.3 的树图不等式。∎

**推论 5.3.** `m_L(\beta)\le4\log(1/\beta)+\log2048`（`\beta\in[\beta_1,\beta_*]`，`∀L`），故 `(M3-up)` 的 Wilson 版成立，`C_0=4\log(1/\beta_1)+\log2048`。

---

## §6 与 `(M3-up)`、块化 `(UP)`、`(M2c')` 的关系

### 6.1 Wilson 版 `(M3-up)`：已填

`docs/C3B-M3-UP-STRONG-COUPLING-ANCHOR.md` §3.2 的 `(R)⇒(M3-up)` 与 §1 推论 1.2 都 `[T]`；本文件把 `(R'')` 填掉 ⇒ 该文件的 `(M3-up)` 从「`[T]` 模 K–P」升为「`[T]` 模树图不等式」（Wilson 版）。

### 6.2 块化 `(UP)`：还缺 `(M1'b)`

块化路线用的是 `ν_b`（作用量 `S_K` 在 `β_bS_W` 的 `ε`-邻域），不是 Wilson 本身。`docs/NTA-11` §2.1 的 `(UP)` 需要
$$\textbf{(M1'b)}\quad \exists\beta_*\ \exists\varepsilon>0\ \exists c>0:\quad \|S-\beta_*S_W\|_{\rm loc}\le\varepsilon\ \Longrightarrow\ K(1)(S)\ \ge\ c\,\beta_*^{\,4}\quad(\forall L).$$
**精确阈值**：本文件 §5.3 的 tube 系数是 `β_*^4/1024`；一般 `S` 的字符系数可扰动 `O(\varepsilon)`，故 `(M1'b)` 至少要求 `\varepsilon\le c\beta_*^4/C_{\rm tube}`（`C_{\rm tube}` 是 tube 积分对作用量扰动的 Lipschitz 常数）。这不是本文件的内容，仍 `[U]`。**因此 NTA-11 的 `(UP)` 不能因本文件被读成「已证」**：Wilson 版 `(R'')` 已证，块化版 `(UP)` = `(R'')` + `(M1'b)`。

### 6.3 两个 `β_*` 不得混用

`(R'')` 的 `β_*`（簇展开半径，本文件可取 `10^{-5}` 以下）与 `(M2c')` 的落点窗上端不是同一个量（`docs/C3B-NT-TRIVIALITY-UPPER.md` §9.5、`docs/AUDIT-C3B-INTERFACE.md` §13.3-1）。块化流单圈步长 `8b_0\ln2=0.2575` 比本文件的窗宽大 `10^3`–`10^4` 倍 ⇒ `(M2c')` 的「首次跨越须在强耦合段显著减速」仍 `[U]`，与本文件无关。

### 6.4 精确缺失清单（若要再降外部输入）

1. **树图不等式**（唯一未自证）：BBF/Penrose 组合恒等式；若项目要零外部输入，需给出其证明（纯组合，非物理输入）。
2. **`(M1'b)`**：块化锚的扰动稳定性；本文件只给 Wilson。
3. **`(M2c')`**：流落点；与本文件无关。
4. **`(NT)` 的下半**：C-2/I1 强形；本文件不碰。

---

## §7 四模型试金石

| 模型 | 已知精确事实 | 本工具的读数 | 判 |
|---|---|---|---|
| **无质量自由场**（4D 高斯） | `m=0`；无紧致 plaquette 变量、无 Wilson 耦合、无字符展开 | 定理 5.2 的前提（`SU(2)` Wilson 测度）不成立 ⇒ **不适用**；不产假隙 | **正确沉默 ✓**（不是「失效后仍给界」） |
| **2D YM** | `m=3g^2/8>0`、`L`-一致；Migdal 精确闭合 | 同一强耦合展开适用；`K(1)≥cβ^4` 是真下界（2D 的 `K(1)~e^{-O(β)}`），不产假隙 | **通过 ✓** |
| **M6**（谐振子`⊗`自由模） | `G''=2ω>0` 而 `m=0`；无 Wilson 作用量/无字符展开 | 前提不成立 ⇒ 不适用；不读 `G''` | **正确沉默 ✓** |
| **单 plaquette**（0 维） | 无 `L`、无时间方向 | `K(1)` 无定义；量词空 | **`N/A`（不得记「过」）** |

**判据**：本工具只证强耦合窗内 `K(1)` 的**下界**（即 `m` 的上界），从不声称 `m>0` ⇒ 在自由场/M6 上不可能误报隙；在 2D YM 上给真下界。合格。

---

## §8 状态表

| 件 | 判 |
|---|---|
| §3 字符系数界 `|c_j|≤(2j+1)\beta^{2j}/(2j)!` | `[T]`（`docs/AUDIT-C3B-INTERFACE.md` §13.2-5 逐字核） |
| §3 引理 3.1 融合/最小阶（`cost≥4`；等号=tube） | `[T]`（本文件证明） |
| §4 引理 4.1 单根 KP 判据 | `[T]`（本文件证明；计数 `L`-一致） |
| §4 单根树界（`docs/C2E2-4` §1.4 引理 C） | `[T]` 模树图不等式 |
| §5 引理 5.1 一致绝对收敛 | `[T]` 模树图不等式 |
| §5 前导项 `W_{\rm tube}^{01}=\beta^4/1024+O(\beta^5)` | `[T]`（§11.2 + 审计 §13.2-3/§13.2-4） |
| §5 定理 5.2 `(R'')`（Wilson，`n_0=4`、`c=1/2048`） | **`[T]` 模树图不等式** |
| §6 `(M1'b)` 块化锚扰动稳定性 | **`[U]`** |
| §6 `(M2c')` 落点 | **`[U]`** |
| `(V)`、`(NT)`、C-3b、Clay | `[U]` / `[U]` / `[U]` / 未证 |

---

## §9 检索记录（`AGENTS.md` §1 四项）

| # | 工具 | 检索式 / 目标 | 命中 | 状态 |
|---|---|---|---|---|
| 1 | `read` | `docs/C3B-M3-UP-STRONG-COUPLING-ANCHOR.md`（全 390 行） | 全 | OK |
| 2 | `read` | `docs/NTA-11-BG1-SPLIT-FLOW-STABILITY-WEIGHT.md`（全 206 行） | 全 | OK |
| 3 | `read` | `docs/REFS-C3B-KP.md`（全 175 行） | 全 | OK |
| 4 | `read` | `docs/C2E2-4-HACT-PROOF.md` L1–L140 | 段落 | OK |
| 5 | `read` | `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` L1–L80 | 段落 | OK |
| 6 | `grep` | `CE3\|两点关联\|two-point\|截断关联` @ `docs/*.md` | 126 | OK（截断显示） |
| 7 | `read` | `docs/AUDIT-C3B-INTERFACE.md` §13、§17、§18（L400–L459、L750–L826） | 段落 | OK |
| 8 | `pwsh` | `Get-Item` 文件时间戳 | 5 行 | OK |

`TOOL-FAIL` **0**；无 `ENOENT`/provider failure/超时。未做数值作业（未调 `辅助证明bot1`）；未改他人文件。

---

## §10 证据与更正登记

**读过的关键逐字段**：`docs/C3B-M3-UP` §9.4（L211–214，`(R'')` 逐字）、§10.1（L249–255，`(CE)⇒(R'')`）、§11.1（L324–334，`N_cube=1/16`）、§11.2（L336–342，`K(1)=β^4/1024+O(β^5)`）、§11.3–§11.4（L344–369，`(CE2)`/`(CE3)`）、§11.5（L371–376）；`docs/AUDIT-C3B-INTERFACE.md` §13.2-1/5/6/7/8（L415–440）、§17（L750–786）、§18（L790–826）；`docs/C2E2-4-HACT-PROOF.md` §1.3（L51–62）、§1.4（L64–84）；`docs/CF430` §1（L27–44）、§3.3（L76–79）；`docs/NTA-11` §2.1（L56–59）、§3（L72–88）、§5（L108–137）、§7（L164–171）；`docs/C3B-NT-TRIVIALITY-UPPER.md` §9.3（L209–214）、§9.5（L221–228）。

**更正/登记（不改他人文件）**：
1. `docs/NTA-11` §2.1/§7 的 `(UP) [U]`：Wilson 版 `(R'')` 已是 `[T]` 模树图不等式（本文件定理 5.2）；块化版仍缺 `(M1'b)`。
2. `docs/C3B-M3-UP` §11.5 的等级：Wilson 版从「`[T]` 模 K–P/B–Z」升为「`[T]` 模树图不等式」；`(M3-up)` 同。
3. `docs/AUDIT-C3B-INTERFACE.md` §13.2-1 的「共 plaquette」应为「共链」；§13.2-6 的 `(CE1)` 偶覆盖已由 §3.2 融合规则落实；§17 的 `C_z=2C` 可由 §5.1 的归一化活动度 `J_A=W_A/W_\varnothing` 与 `|W_\varnothing(z)|≥e^{-|z_0|-|z_1|}` 直接实现（`e^{|z|}` 吸收进 `C_z`），不需要 `n(γ)` 逐项记账。
4. `docs/FORK-COORDINATION.md` 追加一条（第 84 轮，仅本文件与上述登记）。

**未改**：`ASSEMBLY-*`、`C2*`、`CF*`、`ROUND*`、`C3B-*`、`GAMMA-*` 全部只读引用；本文件新建。

**等级一句话**：`(R'')`（Wilson）=`[T]` 模标准树图不等式；`(M1'b)`/`(M2c')`/`(NT)`/C-3b 仍 `[U]`；不写 Clay 已证。
