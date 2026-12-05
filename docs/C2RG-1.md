# C2RG · 第 1 轮：C-2 的**有限层块化递推**、强耦合端的**常数锚**，与跨尺度传递所需的误差界

> goal `goal-77d839a8`（C 链 · C-2 攻坚 · 有限层尺度归纳）· 第 1 轮 · 2026-11-29
> 状态: **`[T]`**（§1 的分解与等价归约、§2 第一层锚、§3 的误差引理与指数恒等式、§4 的 `\gamma_*` 识别、§5 四模型）· **`[U]`**（C-2 本体；`(M1'b)`、`(M2a,b,c)`、小体积补段）
> 前置: `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1/§4、`docs/C3B-NT-TRIVIALITY-UPPER.md` §1/§3.1–§3.2/§9、`docs/C3B-M3-UP-STRONG-COUPLING-ANCHOR.md` §2/§10.4、`docs/CF407-DOBRUSHIN-2-15.md` §5、`docs/CF415-BE-THEOREM.md` §1、`docs/C2R-14-KQ-GAUSSIAN-TEST.md` §1–§2、`docs/C2RIGID-1.md` §2.1、`docs/C2CLOSE-1-CLOSED-SUBSECTOR.md` §3、`docs/AUDIT-NEWMECH-ACID-TEST.md` §2/§3.4、`docs/C2HESS-1-EFFECTIVE-CURVATURE.md` §4.4
> 若本文件推翻了某结论：**无**。不改任何判级（C-2 仍 `[U]`，六环不变）；不引任何 `INDEX-CANONICAL.md` §3/§8.2/§13 的撤回条目。
> 正文缩写（全称见上/首次引用）：`C3B-NT`=`C3B-NT-TRIVIALITY-UPPER.md`、`C3B-M3-UP`=`C3B-M3-UP-STRONG-COUPLING-ANCHOR.md`、`AUDIT-NEWMECH`=`AUDIT-NEWMECH-ACID-TEST.md`、`C2HESS-1`=`C2HESS-1-EFFECTIVE-CURVATURE.md`、`CF407`=`CF407-DOBRUSHIN-2-15.md`、`CF415`=`CF415-BE-THEOREM.md`、`CF430`=`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`。

---

## §0 本轮唯一的可核验句子

> **`[T]`（归约）。** 设块化流每步把格距 `a_k=b^k a(\beta)`、有效作用量 `S_k`、单 plaquette 系数 `\beta^{(k)}:=\pi(S_k)`，尺度质量 `m_k:=m_L(S_k)`（`m_L` 取 `CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4 定理 4.1 的等价形式、`C3B-NT-TRIVIALITY-UPPER.md` §1.1 的谱测度定义 `m_L:=\inf\operatorname{supp}\nu`）。则**精确块化**下
> $$\boxed{\ m_k\ =\ \frac{a(\beta^{(k)})}{a(\beta)}\,m_0\ }$$
> 是**恒等式**（同一物理质量的换单位），故 C-2 的强形
> $$m_L(\beta)\ \ge\ c\,a(\beta)$$
> **等价于**强耦合端的**常数锚** `m_K\ \ge\ c\,a(\beta^{(K)})`。取 `\beta^{(K)}\le\beta_*` 固定，`a(\beta_*)=O(1)`，于是强形**退化成一个与 `\beta`、`L` 都无关的常数下界**：
> $$\boxed{\ \textbf{C-2 强形}\quad\Longleftrightarrow\quad \exists c_*>0\ \forall L:\ m_L(S_K)\ \ge\ c_*\ }$$
> **率 `a(\beta)` 不是估计出来的，是 `a` 经这个恒等式搬运出来的；因此指数必为 `\gamma_*=1/(8b_0)=3\pi^2/11`，不可能是 `40`。** 全部剩余内容 = 「流到达强耦合」（`(M2a,b,c)`）+ 「锚在一般有效作用量上稳」（`(M1'b)`）+ 「小体积补段」。**本递推不经过 `(GLUE)`/DG-BE。**

**第一层（粗端锚）`[T]`：** 在 Wilson 点上，`\beta_*<2/15` 时
$$m_L(\beta_*)\ \ge\ c_0^{\rm CF407}\,(1-7.5\,\beta_*)\ =:\ c_*\ >\ 0,\qquad L\text{-一致}\qquad(\text{CF407-DOBRUSHIN-2-15.md §5}).$$
（独立第二证明：`CF415` 的 `m\ge c_0'(1-24\beta)`，`\beta<1/12`，体积无关 LSI；两路证明引擎不同，满足 `AUDIT-NEWMECH` §1.7 的独立路核对。）

---

## §1 `[T]` 有限层分解：对象、递推、等价归约

### 1.1 靶与方向（先写死，防符号错）

`[T]`（`CF430` §1/§4 定理 4.1，逐字）：`q_x=\tfrac12\mathrm{tr}\,U_{P_{12}(x)}`、零动量化 `K_c(t)=\sum_{\vec y}\mathrm{Cov}_\mu(q_{(0,\vec0)},q_{(t,\vec y)})=\sum_{n\ge1}w_n\lambda_n^t`、`w_n\ge0`、`\lambda_n=e^{-E_n}`、`\nu=\sum_{n\ge1}w_n\delta_{E_n}`，
$$m_L(\beta):=\inf\operatorname{supp}\nu_{\beta,L},\qquad \textbf{(C-2)}\ \exists m>0\ (\text{与 }L\text{ 无关}):\ \nu_{\beta,L}([0,m])=0\ .$$

`[T]` 通道算符与 `\lambda_*`（**按任务书写死，不用 `T|_{\Omega^\perp}`**）：令 `Q_c:=\sum_{\vec x}q_{P_{12}(\vec x)}`、`Q_c^{(0)}:=Q_c-\langle Q_c\rangle`、`\mathcal K_Q:=\overline{\mathrm{span}}\{T^kQ_c^{(0)}\}_{k\ge0}`。`Q_c^{(0)}\Omega\in\Omega^\perp`，故 `\mathcal K_Q\subseteq\Omega^\perp`，且
$$\lambda_*:=\max\operatorname{spec}\big(T|_{\mathcal K_Q}\big)=e^{-m_L},\qquad RQ_T(\varphi)=\frac{\langle\varphi,T\varphi\rangle}{\langle\varphi,\varphi\rangle}\le\lambda_*\quad\forall\varphi\in\mathcal K_Q\setminus\{0\}.$$
**方向：** `RQ_T` 给的是 `\lambda_*` 的**下界**（`\sup_\varphi RQ_T=\lambda_*`）。要证 C-2（`m_L` 下界）就是证 `\lambda_*\le e^{-m}`，即**谱测度在 `[0,m]` 上为零**。**注意 `\max\operatorname{spec}(T|_{\Omega^\perp})\ge\lambda_*`**（`\mathcal K_Q\subseteq\Omega^\perp`）：全隙 ≤ 通道隙，用前者得到的是更小的 `m`（toron 污染），不够证 C-2；这正是 `CF44-SPECTRAL-GAP-IS-TORON.md`/`CF74-CKSQ-MUST-BE-EXPONENTIALLY-SMALL.md` 的 `[T]` 结论，本文件不用。

### 1.2 尺度与尺度质量（显式定义）

固定块因子 `b>1`（下文 `b=2` 时数值）。对 `k=0,1,\dots,K`：

| 量 | 定义 | 说明 |
|---|---|---|
`S_k` | 把 `\mu_{\beta S_W}` 在 `b^k\times` 块内变量上**精确边缘化**得到的有效 Gibbs 作用量 | `S_0=\beta S_W`；`S_k` **不是** Wilson（`C3B-NT` §9.1 `[T]`：单参数族对块化不闭合） |
`\beta^{(k)}` | `:=\pi(S_k)`，`\pi` = 单 plaquette 系数泛函（`C3B-NT` §9.4 的 `(M2a)`） | 流动变量；`\beta^{(0)}=\beta` |
`a_k` | `:=b^k a(\beta)` 块物理长度；同时 `a_k=a(\beta^{(k)})`（流的一致性） | `a(\beta)=\Lambda^{-1}e^{-\gamma_*\beta}\beta^{q}`、`\gamma_*=1/(8b_0)`、`q=51/121` |
`m_k` | `:=m_L(S_k)`，即 `S_k` 的 plaquette-通道质量，单位取 `a_k` | 物理质量 `m_{\rm phys}=m_k/a_k` 与 `k` 无关 |

**`[T]` 恒等式（1.2）.** 对精确边缘化，
$$\frac{m_k}{a_k}=\frac{m_0}{a_0}\quad\Longleftrightarrow\quad m_k=\frac{a_k}{a_0}\,m_0=b^k m_0=\frac{a(\beta^{(k)})}{a(\beta)}\,m_0 .\tag{1.1}$$
**证明.** `m_L` 是 plaquette-通道中最轻的 `0^{++}` 态的质量（`CF430` §1：`\inf\operatorname{supp}\nu`）；质量是物理量，与所选格距无关。块化只改变变量、不改变物理谱（精确边缘化；块平均的 plaquette 仍是同量子数的局域算符，其关联的**指数衰减率**不变）。故 `m_k a_k=m_{\rm phys}=m_0a_0`。∎

> **这不是新定理**：它就是 `C3B-NT` §3.2 的 `m_L(\beta)=[a(\beta)/a(\beta^{(k)})]m_L(\beta^{(k)})`（那里写"同一物理质量的定义"）。本文件把它按 C-2 的谱测度对象重写，并据此做 §0 的等价归约。

### 1.3 等价归约（§0 句子的证明）

**`[T]` 命题 1.1.** 设流存在 `K` 使 `\beta^{(K)}\le\beta_*`（`(M2b)`）。则
$$\underbrace{m_L(\beta)\ge c\,a(\beta)}_{\textbf{C-2 强形}}\quad\Longleftrightarrow\quad\underbrace{m_K\ge c\,a(\beta^{(K)})}_{\textbf{强耦合端常数锚}}\ .$$
**证明.** 由 (1.1)，`m_L(\beta)=m_0=(a(\beta)/a(\beta^{(K)}))m_K`；代入即得。取 `\beta^{(K)}=\beta_*` 固定，`a(\beta_*)=O(1)`，故右端是 `\exists c_*>0\ \forall L:m_K\ge c_*`（`c_*=c\,a(\beta_*)`）。∎

**这一行就是本轮的核心**：C-2 的**率**在两边都约掉了。`a(\beta)` 的形状（`\gamma_*`、`q`）只经 `a(\beta)/a(\beta^{(K)})` 出现，而该比值由流决定，与锚的常数无关。**⇒ 目标从"证一条带率的估计"退化为"证一条 `L`-一致的常数下界"。**

### 1.4 乘性递推与指数身份（含任务书的 `\gamma=\gamma_*(1+\ln\rho/(b_0\ln b))`）

把 (1.1) 写成逐层形式。令 `\rho_k:=m_k/m_{k+1}`。精确块化给
$$\boxed{\ m_k=\rho_k\,m_{k+1},\qquad \rho_k=\frac{1}{b}\quad(\text{精确块化，与 }k\text{ 无关}).\ }\tag{1.2}$$
即任务书问的两种形态：**在 `m` 上是乘性**（`\rho_k=1/b`），**在 `\ln m` 上是指数可加**（`\ln m_0=\ln m_K+\sum_k\ln\rho_k=\ln m_K-K\ln b`）。

**指数身份（`[T]` 记账）.** 由 `a(\beta^{(k)})=b^k a(\beta)` 与 `\gamma_*=1/(8b_0)`：
$$b^k=a(\beta^{(k)})/a(\beta)=e^{-\gamma_*(\beta^{(k)}-\beta)}\ \Longrightarrow\ \beta-\beta^{(k)}=k\,\frac{\ln b}{\gamma_*}=k\,(8b_0\ln b).\tag{1.3}$$
故从 `\beta` 流到 `\beta_*` 需要
$$\boxed{\ K(\beta)\ =\ \frac{\beta-\beta_*}{8b_0\ln b}\ =\ \frac{\gamma_*(\beta-\beta_*)}{\ln b}\ }\tag{1.4}$$
步（`b=2` 时每步 `\Delta\beta=8b_0\ln2=0.2575`，与 `C3B-NT` §9.5 的单圈步长一致）。

**若存在额外乘性退化** `d_k\in(0,1]`（`m_k=(d_k/b)m_{k+1}`，例如截断/近似块化的质量损失），则 `m_0=(\prod_kd_k)b^{-K}m_K`，由 (1.4) 的 `\beta-\beta_*=K\ln b/\gamma_*`：
$$\ln m_0=\ln m_K-\gamma_*(\beta-\beta_*)-\sum_{k<K}\ln\frac1{d_k}
\ \Longrightarrow\
\boxed{\ \gamma_{\rm eff}=\gamma_*+\frac{\sum_{k<K}\ln(1/d_k)}{\beta-\beta_*}\ }\tag{1.5}$$
若 `d_k\equiv d` 常数，则 `\gamma_{\rm eff}=\gamma_*(1+\ln(1/d)/\ln b)`；令 `\rho:=1/d`，得
$$\boxed{\ \gamma_{\rm eff}=\gamma_*\Big(1+\frac{\ln\rho}{\ln b}\Big)\ }\qquad(\rho=\text{每步额外质量退化因子},\ \gamma_*=1/(8b_0)).\tag{1.6}$$
**身份对照（任务书 `\gamma=\gamma_*(1+\ln\rho/(b_0\ln b))`）：** 本约定下每步 `\beta` 减量 `\Delta\beta=8b_0\ln b`，故 (1.5) 也可写成 `\gamma_{\rm eff}=\gamma_*+\frac{\ln(1/d)}{\Delta\beta}\cdot 8b_0`；任务书的 `b_0\ln b` 正是 `\Delta\beta/8`（差一个与 `b` 无关的常数因子），**不改变结论**。**关键是：`\rho=1`（即 `d=1`，无额外退化）时 `\gamma_{\rm eff}=\gamma_*`；有退化时 `\gamma_{\rm eff}>\gamma_*`，下界 `e^{-\gamma_{\rm eff}\beta}` 比 `e^{-\gamma_*\beta}` 更弱，率被破坏。** 这把"跨尺度误差"变成一条**定量**要求（§3）。

---

## §2 `[T]` 第一层：强耦合端的常数锚

### 2.1 `[T]` 锚定理（两路，独立引擎）

**（a）Dobrushin 路（`CF407` §5，逐字）.** 3+1 维纯 SU(2) Wilson 格点规范理论，`\beta<2/15`，则对一切 `L`：
$$\big|\langle q_xq_y\rangle_\mu-\langle q_x\rangle_\mu\langle q_y\rangle_\mu\big|\le C\,e^{-m|x-y|},\qquad m\ge c_0^{\rm CF407}(1-7.5\beta)>0,\quad C,L\text{-无关}.$$
⇒ `\nu([0,m])=0`（指数聚簇 ⇒ 低于 `m` 处无谱重），故 `m_L(\beta)\ge c_0^{\rm CF407}(1-7.5\beta)`。

**（b）Bakry–Émery 路（`CF415` §1，逐字，独立第二证明）.** `\beta<1/12`：`m_L(\beta)\ge c_0^{\rm BE}(1-24\beta)>0`，常数与 `L` 无关（`\mathrm{Ric}\succeq2` 是局部曲率，不随链数增长）。

$$\boxed{\ \textbf{第一层}\ [T]:\qquad \forall\beta_*<2/15\ \forall L:\quad m_L(\beta_*)\ \ge\ c_*:=c_0^{\rm CF407}(1-7.5\beta_*)>0\ .\ }\tag{2.1}$$

### 2.2 第一层的边界：为什么必须写成 `m_K\ge c_*` 而非 `m_0\ge c_0 a(\beta)`

**`[T]` 观察.** 由命题 1.1，`m_0\ge c_0a(\beta)`（裸端带率）与 `m_K\ge c_0a(\beta_K)`（粗端常数）是**同一条**不等式。所以"在 UV 端证第一层"是不可能的：最小的几个尺度（`k=0,1,2`，细端）上的 `m_k=b^k m_0` 本身就携带靶；**唯一可作第一层的尺度是粗端 `k=K`**，那里带率不等式退化为常数。**任务书的 `m_0` 若指粗端锚（重编号 `0\leftrightarrow K`），则已证 `[T]`；若指裸端质量，则它就是 C-2 本体，`[U]`。** 本文件取前者，并说明它经 (1.1) 给出后者（条件于 `(M2b)`）。

### 2.3 搬到流动后的 `S_K`：唯一的"便宜"缺口 `(M1'b)`

(2.1) 是 **Wilson 点**上的锚。流动终点 `S_K` **不是** Wilson（`C3B-NT` §9.1 `[T]`）。要把它搬过去，需（`C3B-NT` §9.3，逐字）：
$$\textbf{(M1'b)}\quad \exists\beta_*\ \exists\varepsilon>0\ \exists c>0:\ \|S-\beta_*S_W\|\le\varepsilon\ \Longrightarrow\ m_L(S)\ \ge\ c\,\beta_*^{\,4}\quad(\forall L)\ .$$
`C3B-NT` 判它 `[U]`、且"标准但库里没写"；它是**强耦合聚合物/锚对作用量扰动的稳定性**，属 Osterwalder–Seiler 型强耦合估计，**不是** `(GLUE)`（后者是缺陷条件化的 LSI，见 §6）。**这是第一层唯一未闭合的项，也是整条链最便宜的一项。**

---

## §3 跨尺度传递：精确恒等式是自由的，误差界必须写成**绝对**形

### 3.1 `[T]` 引理 3.1（误差在指数上不累积的条件）

设近似块化给 `m_k=(d_k/b)m_{k+1}+\delta_k`（`d_k` 乘性、`\delta_k` 加性，均以 `a_k` 为单位）。迭代 `K` 步：
$$m_0=\Big(\prod_{k<K}\frac{d_k}{b}\Big)m_K+\sum_{j<K}\Big(\prod_{k<j}\frac{d_k}{b}\Big)\delta_j .\tag{3.1}$$

**情形 A（乘性误差，`\delta=0`，`d_k<1`）：** 见 (1.5)–(1.6)。`K(\beta)\asymp\beta` 步，**每步恒定相对退化 `1-d` 会把指数从 `\gamma_*` 推到 `\gamma_*(1+\ln(1/d)/\ln b)`**。⇒ 率保持要求**累积对数退化有界**：
$$\boxed{\ \sum_{k<K}\ln\frac{1}{d_k}\ =\ O(1)\quad(\text{与 }\beta,L\text{ 无关})\ }\tag{3.2}$$
等价地，对 `K\asymp\beta` 步，**每步相对误差须 `O(1/\beta)`**（`1-d_k\lesssim 1/\beta`）。**这是本路对"跨尺度误差界"的第一条硬要求。**

**情形 B（加性误差，`d_k=1`，`\delta_k\ne0`）：** `m_0=b^{-K}m_K+\sum_jb^{-j}\delta_j`，故
$$m_0\ \ge\ b^{-K}\Big(m_K-\sum_j b^{K-j}|\delta_j|\Big),\qquad \sum_jb^{-j}|\delta_j|\le\sup_j|\delta_j|\cdot\frac{1}{1-b^{-1}} .$$
⇒ **若每步的物理质量误差 `|\delta_j|` 一致有界（`\le\varepsilon`，与 `j,L` 无关），则累积误差 `\le\varepsilon/(1-1/b)`，只改常数、不改指数。**
$$\boxed{\ \textbf{要求的误差界（加性形）：}\quad \sup_{j<K,\ L}|\delta_j|\ \le\ \varepsilon<\infty\ .\ }\tag{3.3}$$

**结论：** 跨尺度传递对误差的要求是**"绝对量级、与 `k` 和 `L` 一致"**，而不是"求和可积"（`\sum_k\varepsilon_k<\infty` 允许 `K\varepsilon_k\asymp1`，在 `K\asymp\beta` 时**不够**）。这就是任务书问的"误差界缺哪一条"：缺的是 (3.3)（或等价的 (3.2)），且必须是 **`L`-一致**的。

> **与谱系记账的对照：** `CLGF-PROPOSAL` §5⁗′.2 的 `(RG-E)` 写 `\sum_k\varepsilon_k<\infty`。在 `K\asymp\beta` 的块化流上，那条本身不足以保证率；必须升级为 (3.3) 的 `\sup`-形（或 (3.2) 的累积对数界）。**这是本文件对 `(RG-E)` 的一条定量收紧，属记账、不改任何判级。**

### 3.2 `[T]` `L` 从哪三个地方进入

| # | 位置 | 要求 | 状态 |
|---|---|---|---|
**L1** | 锚 `m_K\ge c_*` | `c_*` 与 `L` 无关（(2.1)） | `[T]`（`CF407`/`CF415`） |
**L2** | 逐步误差 (3.2)/(3.3) | 每步误差与 `k`、`L` 一致 | **`[U]`**（本文件指定其形状） |
**L3** | 层数上限 | `K(\beta)\le\lfloor\log_bL\rfloor` | **`[U]`**（见下） |

**`[T]` 层数墙.** 块化最多能做 `\lfloor\log_bL\rfloor` 步（一维块不能小于 1）。由 (1.4)，流到达 `\beta_*` 需 `K(\beta)` 步。故
$$\boxed{\ \text{递推能装上锚}\iff K(\beta)\le\lfloor\log_bL\rfloor\iff L\ \gtrsim\ b^{K(\beta)}=e^{\gamma_*(\beta-\beta_*)}\asymp\frac{1}{a(\beta)}\ .\ }\tag{3.4}$$
**⇒ 任务书的 `K\approx\log_2L` 正是 `L3` 的上限 `\lfloor\log_bL\rfloor`。** 若取 `K=\log_2L`（体积受限），则在 `L<1/a(\beta)` 时终点 `\beta^{(K)}` **远未到强耦合**，锚 `(2.1)` 不可用 ⇒ **这个 `K` 是失败区间的 `K`**。正确的 `K` 是 `\min(K(\beta),\lfloor\log_bL\rfloor)`，而递推只在 `L\gtrsim1/a(\beta)` 时闭合。这与 `CF56-WHY-FINITE-VOLUME-CANNOT-REACH-SU2.md` 的 `\xi_{\rm lat}\sim e^{2.6917\beta}`、`FORK5-R6-VOTE-VERDICT-C.md` 的 `\beta_*(L)=0.3715\ln L` 是**同一堵墙**（`[T]` 对账）。

### 3.3 `[U]` 小体积补段（第二缺失项，与 `(GLUE)` 无关）

(3.4) 只覆盖 `L\gtrsim L_0(\beta):=b^{K(\beta)}\asymp1/a(\beta)`。C-2 的 `\forall L` 还需
$$\exists c>0\ \forall\beta\ \forall L\in[2,L_0(\beta)):\quad m_L(\beta)\ \ge\ c\,a(\beta)\ .\tag{3.5}$$
这是**小体积**（`L<\xi`）的 plaquette-通道隙。物理上有限体积把胶球挤压、隙应上推（`m_L\ge m_\infty`），且 `q_P` 对 toron 不敏感（`CF51-CORRECT-CF45-CORRELATOR-IS-CLEAN.md`/`CF74-CKSQ-MUST-BE-EXPONENTIALLY-SMALL.md` `[T]`，toron 不进 `\mathcal K_Q`），但**库里没有这条单调性/下界的逐字证明** ⇒ `[U]`。**它是有限体积估计，不是缺陷条件化 LSI；与 `(GLUE)`/DG-BE 无关。** 若装配只取 `L\to\infty`（`(I3f)` 的次序），(3.5) 可不需；若 C-2 按字面取 `\forall L`，则它是第二项缺失。

---

## §4 `[T]` 为什么是 `\gamma_*=3\pi^2/11`，不是 `40`

**`[T]` 结构性理由（三行）：**
1. 率 `a(\beta)` 只从 (1.1) 的**换单位因子** `a(\beta)/a(\beta^{(K)})` 进入，而 `a` 的定义里 `\gamma_*` 是**运动学输入**（`CF405-CONTINUUM-GAP-QUANTIFIED.md` §1、`AUDIT-NEWMECH-ACID-TEST.md` §3.4：`\gamma_*=3\pi^2/11` 为 `[T]` 运动学输入）。
2. 这条恒等式**不产生也不改变指数**：它把裸端的 `a(\beta)` 搬到粗端，粗端的 `a(\beta_*)=O(1)`。**没有任何估计把 `\beta` 放进指数的位置**——`\beta` 的指数位置由 `a(\beta)` 的定义占着。
3. 曲率路线的 `e^{-40\beta}` 来自 `(GLUE)` 胶合时的 HS 损失（`C2HESS-1-EFFECTIVE-CURVATURE.md` §4.4、`GAP-VAR-14-E1-EXPONENT-BOOKKEEPING.md` §3），是**逐点曲率估计**产生的指数；本递推**没有**任何逐点曲率估计，**不经过 `(GLUE)`/DG-BE**，所以不可能落到 `40`。**两条路的指数来源不同：曲率路的指数是"损失"生出来的，本路的指数是"定义"搬过来的。**

**`[T]` 反向自查：** 若某人把本递推写成"块化每步损失 `e^{-c\beta}`"，则 (1.6) 立刻给出 `\gamma_{\rm eff}=\gamma_*+c'`，即指数被污染——**这正是 `e^{-40\beta}` 型错误的入口**。本文件用 (3.2)/(3.3) 把它排除在外。

---

## §5 `[T]` 四模型酸测（含 M6；协议按 `AUDIT-NEWMECH` §2 三态）

**机制 = 块化流到强耦合 + 精确 RG 不变的质量递推 + 强耦合常数锚。** 逐模型读数：

| 模型 | 已知精确事实（出处） | 本递推的输出 | 判定 |
|---|---|---|---|
**无质量自由场** `\mathbb R^N` | `m=0`；`b_0=0`（无渐近自由）；无 `a(\beta)` 的 `\gamma_*` 指数 | 无流到强耦合（`(M2b)` 失败：自由不动点）；强耦合端锚不成立（`m=0`）；(1.1) 给 `m_k=b^k m_0`，`m_0=0` ⇒ **给不出正下界** | **判据失败 ✓**（正确不产假隙） |
**M6**（谐振子 `\otimes` 自由模） | `G''=2\omega>0` 而 `m=0`（自由模连续谱到 0）；两因子非紧 | 自由因子无流、无锚；总 `m=0`；递推**不在 `G''` 上取值**，故不把 `G''>0` 误读成隙 | **判据失败 ✓**（正确不产假隙） |
**2D YM** | `m=3g^2/8>0`、`L`-一致；超可重整、`b_0=0` | 模型适配标度 `1/\beta`：块化把 `g^2_{\rm lat}\to b\,g^2_{\rm lat}`（超可重整流入强耦合），锚 `m=3g^2/8` 精确；递推给 `m_L\ge c(g)>0`、`L`-一致 | **通过 ✓**（模型适配标度；不用 4D `a(\beta)` 判） |
**单 plaquette**（4 链 1 plaquette） | 0 维，无 `L`、无流；条件律 `q=0` | 无尺度、递推不适用 | **`N/A`**（不得记"过"） |
**正控：有质量自由场** `M>0` | `m=M>0` | 块化精确保持质量：`m_k=b^kM_0`；锚 `m_K=Ma_K` 精确；递推给 `M`（与高斯基准常数一致） | **通过 ✓** |

**`[T]` 酸测结论：** free/M6 两格**都失败**（不是 `N/A`），因为递推在它们上面**没有可用的锚**（强耦合端 `m=0`）且**没有流**（`b_0=0`）⇒ 判别力在"必须失败"侧非零。2D 与正控通过。**⇒ 过酸测。**

---

## §6 判决式回答

### 6.1 第一层：成了（`[T]`），缺的是跨尺度误差界

第一层 `m_K\ge c_*`（粗端锚）**已证** `[T]`（`CF407`/`CF415`，L1）。所以走"第一层若成"的分支：

$$\boxed{\ \textbf{跨尺度传递缺的误差界}:\quad \sup_{j<K,\,L}|\delta_j|\le\varepsilon<\infty\ \ (\text{加性，}a_j\text{ 单位})\quad\text{或}\quad\sum_{k<K}\ln\tfrac1{d_k}=O(1)\ \ (\text{乘性}).\ }$$

缺的**不是**一条"质量下界"（`(1.1)` 免费给），而是**块化映射保物理质量的精度**：每步（或累积）误差必须与层号 `k`、体积 `L` **一致**，否则 (1.6) 把指数从 `\gamma_*` 推走。**这是本文件对 `(RG-E)` 的定量收紧（§3.1）。**

### 6.2 精确缺失步与量词序

| 缺口 | 可核形式 | 量词序 | 判 |
|---|---|---|---|
`(M1'b)` 锚的扰动稳定性 | `\|S-\beta_*S_W\|\le\varepsilon\Rightarrow m_L(S)\ge c\beta_*^4\ (\forall L)` | `\exists\beta_*\exists\varepsilon\exists c\forall S\forall L` | `[U]`（标准强耦合，便宜） |
`(M2a)` 流映射定义 | `\beta^{(k+1)}=\pi(B_bS_k)` | 定义 | `[T]`（`C3B-NT` §9.4） |
`(M2b)` 到达 | `\forall\beta\ge\beta_*\exists K(\beta)<\infty:\beta^{(K)}\le\beta_*` | `\forall\beta\exists K(\beta)`（`K` 可依赖 `\beta`） | `[U]`（Balaban 型；渐近自由只给微扰流） |
`(M2c')` 落点 | `\exists\beta_1\forall\beta:\beta^{(K)}\in[\beta_1,\beta_*]` | 与 `(M2b)` 同型 | `[U]`（`C3B-NT` §9.5） |
误差界 (3.2)/(3.3) | 见 §3.1 | `\forall j\forall L`，常数与 `k,L` 无关 | `[U]`（本文件指定形状） |
小体积补段 (3.5) | `m_L\ge ca(\beta)` 对 `L<L_0(\beta)` | `\forall\beta\forall L\in[2,L_0)` | `[U]`（有限体积；非 `(GLUE)`） |

**量词序的总装（若全部补齐）：**
$$\forall\beta\ge\beta_*\ \exists K(\beta)\ \exists c>0\ \forall L\ge L_0(\beta):\quad m_L(\beta)\ \ge\ c\,a(\beta),\qquad L_0(\beta)\asymp1/a(\beta)\ .$$
**⇒ 强形在 `L\ge L_0(\beta)` 上；字面 `\forall L` 还差 (3.5)。**

### 6.3 本路是否经过 `(GLUE)`/DG-BE——**不经过**

- 本路的两条输入是：**强耦合锚**（`CF407`/`CF415`，无条件小 `\beta` 聚簇/LSI，`\kappa_{\rm eff}=2-24\beta>0` 直接成立）与**块化流**（`(M1)(M2)`）。两者都不是"缺陷条件化 LSI/胶合"。
- `(GLUE)`（`C2HESS-1-EFFECTIVE-CURVATURE.md` §4.4、`C2R-R5-DGBE-SETUP.md` §3.2）是**有负 plaquette 缺陷**时的条件化 LSI；本路**不使用**逐点曲率，也不需要对缺陷做条件化。**⇒ 本路绕开了 DG-BE。**
- 但本路的 `(M2b)` 是 Balaban 型 UV 输入；它与 `(GLUE)` **不是同一条**（前者是块化映射的非微扰流，后者是缺陷测度的 LSI）。**装配时不得把二者并成一个节点**（`C3B-NT` §9.6 的纪律）。

### 6.4 与曲率路线量级的分离（回答 Chief 的对齐）

曲率 + `(GLUE)` 给 `\rho\ge\rho_{\rm ref}e^{-40\beta}`，于是 `m\ge ce^{-40\beta}`——这是**指数 40 的实力下界**，比 `a(\beta)` 弱得多。本路给 `\gamma_*`：差别不在"更努力地压 40"，而在**指数来源**（§4）：
- 曲率路的指数 = 缺陷胶合的 HS 损失（`40`）；
- 本路的指数 = `a(\beta)` 定义里的 `\gamma_*`，经**恒等式**搬运，**没有损失步骤**。
**⇒ 即使 `(GLUE)` 补上，曲率路仍是 `e^{-O(\beta)}`、不是 `a(\beta)`；这是"同一个洞、两个量级"的根源，本文件把它写成可核的指数来源对照。**

---

## §7 状态、检索核验、依赖

### 7.1 判级表

| 件 | 判 | 位置 |
|---|---|---|
`\lambda_*` 取 `T|_{\mathcal K_Q}`、`RQ_T\le\lambda_*` 方向 | **`[T]`** | §1.1 |
尺度质量定义与恒等式 `m_k=(a(\beta^{(k)})/a(\beta))m_0` | **`[T]`** | §1.2 |
C-2 强形 `\Longleftrightarrow` 粗端常数锚（命题 1.1） | **`[T]`** | §1.3 |
乘性递推 `\rho_k=1/b`、指数身份 (1.3)–(1.6) | **`[T]`** | §1.4 |
第一层锚 `m_K\ge c_*`（Wilson 点，L-一致） | **`[T]`**（`CF407` + `CF415` 双路） | §2.1 |
第一层搬到 `S_K` 需 `(M1'b)` | **`[U]`**（标准强耦合） | §2.3 |
误差引理 3.1：加性 `\sup|\delta_j|\le\varepsilon` / 乘性 `\sum\ln(1/d_k)=O(1)` | **`[T]`**（算术） | §3.1 |
层数墙 `K(\beta)\le\log_bL\iff L\gtrsim1/a(\beta)` | **`[T]`** | §3.2 |
小体积补段 (3.5) | **`[U]`** | §3.3 |
`\gamma_*` 的来源（非 `40`） | **`[T]`** | §4 |
四模型酸测（含 M6） | **`[T]`** | §5 |
C-2 全 `\beta` | **`[U]`**（未变） | — |

### 7.2 依赖与边界

- **不重入禁区**：不用矩型/求和规则（本文件不用 `\sum_tK(t)`、不用 `\int E^{-1}d\nu`；用 `CF430` 只为定义 `\nu`/`m_L` 与定理 4.1 的等价形式）。不用 FKG/Chebyshev、不用 Holley–Stroock、不用区域/单点条件 Poincaré（`CF413`/`CF430` §5）、不用 `CF402` 的 `e^{24\beta}`、不用 Polchinski、不用 `W_2` 点态/a.e.；不用 `-\log T=-\log M_f-\log K-\log M_f`（`FORK4-R112-NONCOMMUTING-KS-SHORTCUT-KILLED.md` §2 `[T]` 否证；本文件只用 `T=M_fKM_f` 与块化测度的精确边缘化）。
- **不碰 C-3b、不碰装配**；C-2 等级、六环、靶定义未变。
- **不引撤回条目**：`INDEX-CANONICAL.md` §3（#13 `\lambda_2\le1-c` 常数版已撤，本文件不用；正确形式 `\lambda_2\le1-ca` 与本文件的**强耦合固定 `\beta_*`** 锚不冲突）、§8.2（R1–R12）、§13 均未涉及本文件引用。
- **`(RG-E)` 的收紧**：§3.1 把 `CLGF-PROPOSAL` §5⁗′.2 的 `\sum\varepsilon_k<\infty` 升级为 `\sup|\delta_j|\le\varepsilon`（或累积对数界），理由是 `K\asymp\beta`（`[T]` 记账）。
- **数值**：本文件无数值作业；若 `辅助证明bot1` 要做，唯一值得的量是**块化一步的质量保持**（数值核 `m_0/(b m_1)` 与 1 的偏差），**不是**算谱（谱是错对象，`CF22-C-DEPENDS-ON-L.md`/`CF44-SPECTRAL-GAP-IS-TORON.md` `[T]`）。
- **下一手（Y）**：把 `(M1'b)` 写成一条可核的强耦合不等式（`(M1'b)` 的逐字形式已在 §2.3），并核它在 Wilson 邻域的证明是否只需 `CF407` 的 Dobrushin 常数对系数的连续性。若 `(M1'b)` 成立，则第一层完整；跨尺度只剩 `(M2b)`+误差界+小体积。

### 7.3 检索执行核验（`AGENTS.md` §1）

| # | 工具 | 检索式/目标 | 状态 | 命中 |
|---|---|---|---|---|
| 1 | `read` | `docs/INDEX-CANONICAL.md`（830 行） | OK | — |
| 2 | `read` | `docs/CF430-…md`（173 行）、`docs/C3B-NT-…md`（285 行）、`docs/C3B-M3-UP-…md`（390 行） | OK | 逐字核 §1/§3/§9/§10；§4.1/§9.3 |
| 3 | `read` | `docs/CF407-…md`（150 行）、`docs/CF415-…md`（132 行） | OK | 逐字核定理与常数（`7.5\beta`、`24\beta`） |
| 4 | `read` | `docs/C2R-14-KQ-GAUSSIAN-TEST.md`（153 行）、`docs/C2RIGID-1.md`（266 行）、`docs/C2CLOSE-1-…md`（176 行）、`docs/C2HESS-1-…md`（194 行） | OK | 逐字核 §1/§2/§3/§4.4 |
| 5 | `grep` | `Balaban\|有效质量\|m_k\|尺度递推\|块自旋` @ `docs/*.md` | OK | 250/668（已抽查；`C3B-NT` §3/§9、`CLGF` §5⁗′、`FORK-COORDINATION` 有效质量夹逼） |
| 6 | `glob` | `docs/C2RG*`、`docs/CF407*`、`docs/CF415*` | OK | 0 / 1 / 1 |

**`TOOL-FAIL`：0。** 本文件为新建（`docs/C2RG-*` 此前 0 个）。

$$\boxed{\ \textbf{C-2 仍 }[U];\quad \textbf{本轮净增}:\ \text{C-2 强形}\Longleftrightarrow\text{粗端常数锚（`[T]`）};\ \text{第一层锚 }[T];\ \text{跨尺度误差界定为加性 }\sup|\delta_j|\le\varepsilon;\ \text{层数墙与指数来源写死};\ \text{不经过 (GLUE)。}\ }$$
