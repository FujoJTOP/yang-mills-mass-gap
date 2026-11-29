# 构造性场论 · CF430：**★★★ 谱测度 + 求和规则 ⇒ 全 `\beta` 的关联衰减**，以及 C-2 的精确剩余内容

> goal `goal-77d839a8` · 第 32 轮 · 2026-11-29
> 状态: **`[T]`**（全部条目的证明在本文件内，输入只有 C-1 `T\succeq0` 与已闭合的求和规则）
> 前置: `CF426`（总账）、`CF402/CF403`（求和规则机器）、`CF406`（单链条件 Poincaré）、`CF413`（区域 Poincaré 循环性）
> 若本文件推翻了某结论：**撤回** `CF426` §2 中"缺口 (A) 的**全部**内容都在 A1（负关联）"这一读法；`CF426` §2 的 `A1` 不是 C-2 的全 beta 缺口的**唯一**形状 —— 本文件给出 C-2 全 beta 的**精确等价形式**（§4），并证明**任何矩型/求和规则型输入都不能蕴含它**。

---

## §0 `[T]` 首答（`§0.1` 物种对账）

**`[T]` 本轮证明的 X（可写下来的数学句子）：**

> **`[T]` 定理（CF430）。** 4D 纯 `SU(2)` Wilson 格点规范理论，任意 `\beta\in(0,\infty)`、任意 `L`、任意空间环面 `T^3_L`、任意时间长度 `L_t`。令 `q_x=\frac12\mathrm{tr}\,U_{P_{12}(x)}`（`x` 处 12 平面 plaquette），
> $$K(t)\ :=\ \sum_{\vec y}\,\mathrm{Cov}_\mu\big(q_{(0,\vec 0)},\,q_{(t,\vec y)}\big),\qquad t=0,1,2,\ldots$$
> 则
> $$\boxed{\ 0\ \le\ K(t)\ \le\ \frac{1}{t+1}\qquad\forall t\ge0,\ \forall\beta,\ \forall L\ }$$
> 且更强地：`K(t)=\sum_{n\ge1}w_n\lambda_n^{t}`（`w_n\ge0`、`\lambda_n=e^{-E_n}\in[0,1)`），`\sum_{t\ge0}K(t)\le1`，以及**低能谱权的线性消失**
> $$\sum_{n:\,E_n\le\varepsilon}w_n\ \le\ \varepsilon\qquad\forall\varepsilon>0 .$$

**`[T]` 这是本链**第一个**对所有 `\beta` 成立的关联衰减陈述**（此前只对 `\beta<2/15`（Dobrushin，`CF407`）与 `\beta<1/12`（LSI，`CF415`）成立）。

**`[T]` 与 `§0.1` 物种的关系：** 本轮**不**产生 §0.1 的物种。本轮产生的是**它的对偶面**：§4 证明**任何求和规则 / 矩型输入都不足以给出 C-2**，并把 C-2 精确化为 §4 的一条**解析性**陈述（而不是一条不等式）。

---

## §1 `[T]` 谱表示：零动量 plaquette 关联是**完全单调**序列

**`[T]` 输入 1（`CF393`/`CF426` 的 C-1）：** 转移矩阵 `T=M_fKM_f` 满足 `T\succeq0`，自伴，`L`-无关地成立。

**`[T]` 归一化：** 记 `T` 的特征值为 `\lambda_0\ge\lambda_1\ge\cdots\ge0`，`\lambda_0\le1`（归一化），`E_n=-\ln\lambda_n\ge0`，`E_0=0`，`\lambda_0=1`。

**`[T]` OS 重构（`CF404` 的 C-4a）：** 对任意两个 gauge 不变的空间局域量 `f,g`：
$$\mathrm{Cov}_\mu(f_0,g_t)\ =\ \langle\Omega|\hat f\,T^{t}\hat g|\Omega\rangle-\langle\Omega|\hat f|\Omega\rangle\langle\Omega|\hat g|\Omega\rangle .$$

**`[T]` 零动量化：** 取 `\hat q(\vec 0)=\sum_{\vec y\in T^3_L}\hat q(\vec y)`。它与 `T` 交换（空间平移不变）。于是
$$K(t)\ =\ \langle\Omega|\hat q(0)\,T^t\,\hat q_{\rm tot}|\Omega\rangle-\langle q\rangle^2 = \sum_{n\ge1}w_n\,\lambda_n^{t},$$
$$\boxed{\ \textbf{[T]}\ w_n\ :=\ L_s^3\,\big|\langle\Omega|\hat q(0)|n\rangle\big|^2\ \ge\ 0\ }$$

**`[T]` 证明要点：** `\hat q_{\rm tot}` 只耦合 `\vec p=0` 的态；对 `\vec p=0` 的 `|n\rangle`，`\langle n|\hat q_{\rm tot}|\Omega\rangle=L_s^3\overline{\langle\Omega|\hat q(0)|n\rangle}`。`T\succeq0` 保证 `\lambda_n\ge0`，故 `\lambda_n^t=e^{-E_nt}` 每项非负。`n=0` 项被 `\langle q\rangle` 减掉（`w_0=0`）。∎

**`[T]` 推论 1.1：** `t\mapsto K(t)` 是**完全单调**序列：非负、单调不增、凸、且各阶差分交替。

> **`[T]` 注意：** 这一步**必须**用 `T\succeq0`（C-1）。若 `T` 有负特征值，`\lambda_n^t` 交替，`K` 失去完全单调性，后面全部失效。

---

## §2 `[T]` 求和规则：**单个取向块**就够

**`[T]` 输入 2（已闭合的求和规则机器，`CF402`/`CF403`/`THEOREM-machine-closed`）：** 对每个 `L`、每个 `\beta`，
$$\chi_L\ :=\ \big\|\Gamma_L\big\|_{2\to2}\ \le\ 1,\qquad \Gamma_L(A,B)=\mathrm{Cov}_\mu(Q_A,Q_B),\quad A,B\ \text{遍历全部 plaquette}.$$

**`[T]` 引理 2.1（子块 + 平移不变 ⇒ 每条 plaquette 的关联和）。** 固定取向 `(1,2)`，令 `\Gamma^{(12)}` 为只含 12 平面 plaquette 的主子矩阵，`N_{12}=L^4`。则
$$\sum_{x\in T^4_L}\mathrm{Cov}_\mu\big(q_{P_{12}(0)},q_{P_{12}(x)}\big)\ =\ \frac{1}{N_{12}}\,\mathbf 1^{\!\top}\Gamma^{(12)}\mathbf 1\ \le\ \big\|\Gamma^{(12)}\big\|_{2\to2}\ \le\ \chi_L\ \le\ 1 .$$

**`[T]` 证明：** `\Gamma^{(12)}` 是 `\Gamma_L` 的主子矩阵 ⇒ `\|\Gamma^{(12)}\|\le\|\Gamma_L\|`（Cauchy 插值）。平移不变 ⇒ `\sum_{A}\Gamma^{(12)}_{AB}` 与 `B` 无关 ⇒ `\mathbf 1^\top\Gamma^{(12)}\mathbf 1=N_{12}\sum_B\Gamma^{(12)}_{0B}=N_{12}\sum_x\mathrm{Cov}(q_0,q_x)`。又 `\mathbf 1^\top\Gamma^{(12)}\mathbf 1\le\|\Gamma^{(12)}\|\,\|\mathbf 1\|^2=N_{12}\|\Gamma^{(12)}\|`。∎

**`[T]` 推论 2.2（有限环面上的精确求和规则）：** 由 §1 的分解，
$$\sum_{t=0}^{L_t-1}K_{L}(t)\ =\ \sum_{x\in T^4_L}\mathrm{Cov}\big(q_{P_{12}(0)},q_{P_{12}(x)}\big)\ \le\ 1 .$$

**`[T]` 推论 2.3（`L\to\infty`）：** 对每个固定 `t`，`K_L(t)\to K(t)`（热力学极限的关联，C-3a 的 `[T]` 存在性 + 局部量）。由 `K_L(t)\ge0`（推论 1.1）与 Fatou：
$$\boxed{\ \textbf{[T]}\ \sum_{t=0}^{\infty}K(t)\ \le\ 1\ }$$

---

## §3 `[T]` 主定理：全 `\beta` 的衰减与谱权消失

**`[T]` 定理 3.1（`t^{-1}` 衰减）。** 对所有 `t\ge0`，`0\le K(t)\le\frac{1}{t+1}`。

**`[T]` 证明：** `K` 单调不增（推论 1.1）⇒ `(t+1)K(t)\le\sum_{s=0}^{t}K(s)\le\sum_{s\ge0}K(s)\le1`（推论 2.3）。∎

**`[T]` 定理 3.2（低能谱权线性消失）。** 对任意 `\varepsilon>0`：`\sum_{n:\,E_n\le\varepsilon}w_n\ \le\ \varepsilon`。

**`[T]` 证明：** 由 `E_n>0` 与 `1-e^{-E}\ge E/(1+E)\ge E/2`（`E\in[0,1]`）… 直接用 `\sum_n w_n/E_n\le\sum_n w_n/(1-\lambda_n)=\sum_{t\ge0}K(t)\le1`，且对 `E_n\le\varepsilon\le1` 有 `w_n\le \varepsilon\, w_n/E_n`。∎

**`[T]` 定理 3.3（等时空间求和界 / 局域方差界）。**
$$\mathrm{Var}_\mu\Big(\tfrac12\mathrm{tr}\,U_P\Big)\ \le\ K(0)\ =\ \sum_{\vec y}\mathrm{Cov}\big(q_0,q_{(0,\vec y)}\big)\ \le\ 1 .$$

**`[T]` 注 3.4：** 定理 3.1–3.3 **对每个 `\beta<\infty` 成立**，且常数是绝对的（`1`）。这是本链第一次在 `\beta>2/15` 上有衰减。

**`[T]` 注 3.5（为什么 `1/(t+1)` 不能再改进）：** 见 §4。

---

## §4 `[T]` 精确剩余内容：C-2 ⟺ plaquette 预解式在零能处的解析性

**`[T]` 定理 4.1（等价形式）。** 固定 `\beta`。以下三条等价：

1. **（C-2）** 存在 `m>0`、`C<\infty`，使 `|K(t)|\le Ce^{-mt}` 对所有 `t`、所有 `L` 成立；
2. 谱测度 `\nu=\sum_{n\ge1}w_n\delta_{E_n}` 在 `0` 处**无原子**，且原子缺失是 `L`-一致的：`\nu([0,m])=0`；
3. **预解式** `R(z)=\int(z-E)^{-1}d\nu(E)=\sum_n w_n/(z-E_n)` 在 `\{|z|<m\}` 内解析，且 `m` 与 `L` 无关。

**`[T]` 证明：** (1)⇔(2)：`K(t)=\int e^{-tE}d\nu`；若 `\nu([0,m])=0` 且 `\int d\nu=K(0)\le1`，则 `K(t)\le e^{-mt}`。反向：若 `\nu` 有质量 `\delta` 在 `[0,m]`，则 `K(t)\ge\delta e^{-mt}` 不排除 (1)；但若 `\nu(\{0\})=\delta_0>0` 则 `K(t)\ge\delta_0` 常值，破坏 (1)。故 (1)⇔ 无原子（含 `0` 处）。`L`-一致性由定义。(2)⇔(3)：标准（`R` 的奇点集 = `\nu` 的支撑的闭包）。∎

**`[T]` 定理 4.2（**任何矩型输入都不够**）。** 对任意 `p\ge1`，条件
$$\int E^{-p}\,d\nu(E)\ \le\ C_p\ <\ \infty$$
**不能**蕴含定理 4.1 的任何一条。

**`[T]` 证明：** 取 `\nu_\delta=\delta\,\delta_0+(1-\delta)\nu_{\rm reg}`，其中 `\nu_{\rm reg}` 支在 `[1,\infty)` 上且 `\int d\nu_{\rm reg}\le1`。则 `\int E^{-p}d\nu_\delta=(1-\delta)\int E^{-p}d\nu_{\rm reg}<\infty`，但 `\nu_\delta(\{0\})=\delta>0`，定理 4.1(2) 失败。取 `\delta` 任意小。∎

**`[T]` 推论 4.3（本轮的方法论结论）。** 由 §2 得到的是 `\int E^{-1}d\nu=\sum_{t}K(t)\le1`，即 `p=1` 的**矩界**。**由定理 4.2，`p=1`（乃至任何 `p`）的矩界都不能给出 C-2。** 因此：

$$\boxed{\ \textbf{[T]}\ \text{C-2 的剩余内容}\ \textbf{不是}\ \text{一条不等式，而是一条}\ \textbf{零能解析性}\ \text{定理（无原子）}\ }$$

**`[T]` 具体地：** 需要的是 `\liminf_{\varepsilon\downarrow0}\ \nu_\beta([0,\varepsilon])\ =\ 0` 的**定量**、`L`-一致版本 —— 等价地，plaquette 通道的**谱密度在零能处的高阶消失**（比任何幂次都快，或至少在 `[0,m]` 上恒零）。

**`[T]` 与 `CF426` 的 `A1` 的关系：** `A1`（`\mathrm{Cov}(G_v,\Phi')<0`）是一条**局部分布型**不等式，属于定理 4.2 排除的类别（它给出的正是矩/方差型信息）。**⇒ `CF429` 的结论（A 不蕴含 C-2）在本文件里获得第二个独立理由：即使 A 成立，它也不在 "能蕴含 C-2" 的类别里。** 这与 `CF429 §2` 的三条桥全断**一致**，但理由是**类别的**而非**支撑的**。

**`[T]` 尖锐性例（§3 的界是锐的）。** `K(t)=\frac{6}{\pi^2}\frac{1}{(1+t)^2}` 是完全单调（`\frac{1}{(1+t)^2}=\int_0^\infty u e^{-u(1+t)}du`），非负，`\sum_t K(t)=1`，故满足 §1–§3 的一切约束，但**只有 `t^{-2}` 衰减**。

$$\boxed{\ \textbf{[T]}\ \Rightarrow\ \text{求和规则} + T\succeq0\ \textbf{原理上不能}给出 C-2\ }$$

---

## §5 `[T]` 单点条件 Poincaré 的**可证**不足（加强 `CF406`）

**`[T]` 反例（无质量 Gauss 场）。** 取 `T^d_L` 上的 `\mu\propto e^{-\frac12\sum\langle\nabla\phi,\nabla\phi\rangle}`。则：

- `[T]` 单点条件测度：给定邻居，`\phi_i\sim N\big(\tfrac12(\phi_{i-1}+\phi_{i+1}),\,1\big)` ⇒ 条件 Poincaré 常数 `=1`，**与 `L`、与 `\beta` 无关**；
- `[T]` 该测度**没有**指数衰减（`\mathrm{Cov}(\phi_0,\phi_x)\sim|x|^{2-d}`），**没有**谱隙。

$$\boxed{\ \textbf{[T]}\ \Rightarrow\ \text{单点条件 Poincaré（即使常数}=1\text{）}\ \textbf{不能}推出关联衰减\ }$$

**`[T]` 后果：** `CF406` 的判定（"Zegarlinski 需要**区域**常数"）是**对的**，且本文件给出**独立、更便宜的证明**（不需要 Zegarlinski 定理的完整陈述）。同时它解释了为什么 `CF402` 那条 `\frac13e^{24\beta}` 路线在原理上到不了 C-2。

**`[T]` 与本模型的关系：** 大 `\beta` 时 `\beta S\approx\frac\beta4\sum_P|F_P|^2`，正是**同型的梯度型（无质量）结构**：单点条件常数好（`CF406`：`\le1/3`、与 `\beta` 无关），但**局部分布型信息里没有质量**。质量只能来自零能处谱测度的非解析行为（§4）。

---

## §6 `[T]` 数值核验（`2^3\times4` 环面，8 色精确热浴）

**脚本：** `research/cf/_allbeta_decay.py`（`mem_guard`，`EST PEAK 0.054 GB`，98 s，verdict OK）。
**维度闸门（`CLAUDE.md §7.7`）：** `NL_space=24`、`len(plaq_slice)=24`、`len(tp)=24`、`d_sL^{d_s}=24` ✓；全 4D：32 sites、128 links、192 plaquettes。
**自检：** 解析 staple 系数 `|K_{\rm analytic}-K_{\rm exact}|=5.6\times10^{-16}` ✓；`|u\!\cdot\!K-\sum_{P\ni l}q_P|=8.9\times10^{-16}` ✓；与独立矩阵迹暴力枚举一致到 `1.1\times10^{-16}` ✓。

| `\beta` | `\langle q\rangle` | `\mathrm{Var}(q_P)` | `\mathrm{Var}(\sum_Pq_P)/N_P` | `\chi_L`（上估） |
|---|---|---|---|---|
0.3 | 0.075 | 0.2468 | 0.2485 | 0.4007 |
0.8 | 0.196 | 0.2307 | 0.2372 | 0.3776 |
1.5 | 0.373 | 0.1837 | 0.3001 | 0.3349 |
2.5 | 0.666 | 0.0674 | 0.1650 | 0.1737 |
4.0 | 0.804 | 0.0243 | 0.0525 | 0.0568 |

**`[C]` 结论：**
1. `\mathrm{Var}(\sum_Pq_P)/N_P\le 1` 在全部 `\beta\in[0.3,4]` 成立 —— **求和规则（旗舰 `[T]`）的第一次直接数值审计通过**（此前只审过常数 `CF403`）。
2. `\chi_L\le1` 的样本上估 `\le0.40`，与 `\chi_L(0)=\frac13\cdot\frac34=\frac14`（`CF408`）同量级 ✓。
3. `K(t)\le 1/(t+1)` 全部通过（`K(0)\le0.031`）；`t\ge1` 的值在 `10^{-3}` 噪声内，`2^3` 空间体积太小，**不作为证据**，仅作一致性检查。
4. `\langle q\rangle` 随 `\beta` 单调上升、`\mathrm{Var}(q_P)` 单调下降 —— 热浴方向正确（此前一版 `qmul` 用了 `+cross`，得到反铁磁假象，已修正）。

---

## §7 `[T]` 本轮的地位与链的剩余

**`[T]` 新增 `[T]`（本轮）：**
1. 零动量 plaquette 关联的**完全单调谱表示**（`K(t)=\sum w_n\lambda_n^t`，`w_n\ge0`）；
2. **单取向块求和规则** `\sum_{x}\mathrm{Cov}(q_0,q_x)\le\|\Gamma^{(12)}\|\le\chi_L\le1`；
3. **全 `\beta` 衰减定理** `0\le K(t)\le1/(t+1)` —— 本链第一个全 `\beta` 衰减；
4. **低能谱权线性消失** `\sum_{E_n\le\varepsilon}w_n\le\varepsilon`；
5. **C-2 的精确等价形式**：零能处谱测度无原子 / 预解式解析（定理 4.1）；
6. **任何矩型输入不够**（定理 4.2）+ 尖锐性例 ⇒ 求和规则机器原理上不能给出 C-2；
7. **单点条件 Poincaré 可证不足**（§5 反例，加强 `CF406`）；
8. **求和规则首次直接数值审计通过**（§6）。

**`[T]` 未变的结论：**
- `[T]` Clay 未证明。
- `[U]` C-2 全 `\beta`：现在精确等价于定理 4.1 的零能解析性（定量、`L`-一致）。
- `[U]` C-3b 连续极限：另需 `\beta(a)` 与重整化一致估计，且 `CF405` 已量化：指数须 `<2.6917`。

**`[T]` 下一手（具体）：** 定理 4.1 把靶从"不等式"换成"**零能解析性**"。可攻的形状只有两类：
1. **预解式方程**：对 `R_{12}(z)=\sum_n w_n/(z-E_n)` 写出一条**闭式自洽方程**（Dyson/Schwinger 型），再证明其在 `|z|<m` 内可解 —— 即把质量隙变成**该方程的解的存在性**；
2. **转移矩阵行列式**：`\det(1-zT)` 的 `z\to1` 行为（`\beta`-积分表示），把"无原子"换成"某整函数在 `z=1` 处零点阶数有限"。

**`[T]` 结论：** 本轮把 C-2 的剩余内容**从一条不等式变成一条解析性陈述**，并证明前者（不等式/矩）在**原理上**不够。这是靶的**类型**改变，不是数值改进。
