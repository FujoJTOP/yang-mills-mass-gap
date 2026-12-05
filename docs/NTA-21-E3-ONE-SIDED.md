# NTA-21 · `(E3-dyn)≤`（单边 `m_A ≤ m_L`）：变分方向的固定、单原子判据、与"链只需要定性重叠"

> goal `goal-77d839a8`（C 链 · C-2 · `(E3-dyn)` 单边形）· 第 93 轮 · 2026-11-30
> 状态: **`[T]`**（§1 自由夹与两支形状；§2 min-max/压缩与"`A` 必须是什么"；§3 测度支配与**单原子最小形**；§4 单边归约、链的弱化与稳健性；§6 四模型）· **`[U]`**（`(E3-q)`、`(no-lower)`、`(E3-dyn)`、`(E3-dyn)≤` 本身；`D-1` 的数学证明）
> 前置: `docs/NTA-11-BG1-SPLIT-FLOW-STABILITY-WEIGHT.md` §1.1/§1.2/§1.3/§3/§4；`docs/C2RG-E3-r3.md` §1.1–§1.5/§2.1–§2.3/§3.4；`docs/C2E3-1.md` §0.1–§0.3/§1.2–§1.4/§2.1–§2.2/§5.4；`docs/NTA-16-E3DYN-LANDING.md` §2.1–§2.3/§3/§4.1；`docs/NTA-1-NT-LOCK-SPECTRAL-WEIGHT.md` 定理 A；`docs/C2RG-2.md` §1.3
> **重叠登记（先写，`AGENTS.md` §6.1.3）**: 本文件与 `docs/NTA-16-E3DYN-LANDING.md`（第 1 轮，同 goal）**同题**。该文件 §2.2（Rayleigh 恒等式 `m_A\le b^{-k}(-\ln RQ)`）、§2.3（变分路线 ⟺ 重叠，不绕开）、§3（两支充分条件 + 能级刻画）、§4.1（缺口 `w_*^{(K)}>0`）本文件**只引用、不重推**。本文件的增量：**§1.2/§1.3**（自由夹与两支的精确形状）、**§2**（压缩方向 + "`A` 必须是什么" + 哪一半是压缩可达的）、**§3.2**（测度支配的**单原子最小形**，与 `\forall n` 形的严格强弱）、**§4.1–§4.5**（单边归约、链的**定性化**、稳健性、上半免费）、**§5**（两处口径/指数更正）。判级冲突时以本文件 §5 的登记为准、不改其正文。
> 若本文件推翻了某结论：**登记更正** `docs/NTA-16-E3DYN-LANDING.md` §2.3 的盒子式 `m_A\le m_L\iff\lambda_A\ge\lambda_*`（应为 `\lambda_A\ge\lambda_*^{\,b^k}`；其证明行与 §3 的能级形式正确，只有这一处指数）；**登记口径** `docs/C2RG-E3-r3.md` 定理 1.2 的 (⇐) 方向需要 `D-1` 或 `(no-lower)`（§5.1）。均不改他人正文。
> 撤回台账核验: 已查 `docs/INDEX-CANONICAL.md` §3（#1–#32）与 §8.2；**不引** #13（`\lambda_2\le1-c` 常数版）、#32（逐点 `\chi_L\le1`）、`FORK1` 的 `m_{\rm phys}` 方向结论（§2.5）。
> **编号冲撞登记**: `docs/` 现有两个 `NTA-16-*`（`NTA-16-M2C-SPLIT-AND-LABEL.md` 第 89 轮、`NTA-16-E3DYN-LANDING.md` 第 1 轮）⇒ 引用一律连全名（同 `INDEX-CANONICAL` §4 的 `ROUND` 规则）。
> **不宣称**: `(E3-q)`、`(no-lower)`、`(E3-dyn)`、`(E3-dyn)≤`、`(E3)`、`(BG1)`、`(NT)`、`(SW_{sc})`、`I1`、C-2 **全未证**；本文件不交任一环。

---

## §0 三句

1. **`[T]` 自由夹（§1.2）.** 对任何中心化可观测量 `A`（`\langle\Omega|A|\Omega\rangle=0`）：`m_A\ge E_1^{\rm glob}`、`m_L\ge E_1^{\rm glob}`（`E_1^{\rm glob}=\min\operatorname{spec}(T|_{\Omega^\perp})`）。因此 `m_A\le m_L` 与 `m_A=m_L` **只在 `D-1`（`m_L=E_1^{\rm glob}`）下等价**；一般情形 `m_A\le m_L` 严格更弱，其精确形状是两支（§1.3）：
   $$\textbf{(B1)}\ m_A=m_L\iff \nu_A(\{m_L\})>0\ (=(E3\text{-}q));\qquad \textbf{(B2)}\ m_A<m_L\iff A\ \text{看见比}\ Q_c\ \text{底端更轻的态}.$$
2. **`[T]` 变分方向是固定的（§2）.** 压缩（子空间限制）**只能**给 `m_A\ge m_L`：`K_A\subseteq K_Q\Rightarrow m_A\ge m_L`，且 `K_A\subseteq K_Q\iff A\Omega\in K_Q\iff\exists f:\ A\Omega=f(T)Q_c\Omega` —— 这就是"`A` 必须是什么"。反方向 `m_A\le m_L` **没有压缩型证明**：它需要 `K_A` 中一个 `RQ\ge\lambda_*^{\,b^k}` 的向量，最尖的见证是 `P_{K_A}G`（非零 ⟺ 重叠）。**⇒ 两半都不是压缩白送的；"免费"只在 `D-1` 下对上半成立（推论 4.5）。**
3. **`[U]` 交付（§4/§6）.** 链要的**下半 `I1`** 精确只需要一条**定性**输入
   $$\textbf{(E3-q)}\qquad \forall\beta\ge\beta_0\ \forall L:\quad w^{(K(\beta))}_*:=\nu_{A_K}(\{m_L\})>0$$
   （单点、`k=K` 单尺度、**不需要** `(HT)` 的定量一致界）。定理 4.1 给 `(E3-q)\Rightarrow m_A\le m_L`，故 `NTA-11` 定理 3.1(a) 的假设由 `m_A\le m_L` 可弱化为 `(E3-q)`；`D-1` 下二者等价（定理 4.2）。上半 `(NT)` 在 `D-1` 下免费（推论 4.5）。**两半的输入不同，且都不在正性工具箱内。**

---

## §1 对象与自由夹（`[T]`）

### 1.1 定义（逐字承 `NTA-11` §1.1/§1.2、`NTA-16-E3DYN-LANDING` §2.1，不另立）

`T=M_f\mathcal K M_f\succeq0`、`T\Omega=\Omega`、`\|\Omega\|=1`，核严格正；谱分解 `T=\sum_{n\ge0}e^{-E_n}|n\rangle\langle n|`、`0=E_0<E_1\le E_2\le\cdots`，记 `E_1^{\rm glob}:=E_1`（`E_1` 单纯，Perron–Frobenius）。

- **细通道**：`Q_c=\sum_x\big(\tfrac12\operatorname{tr}U_{P_{12}(x)}-\langle\cdot\rangle\big)`；`\mathcal K_Q:=\overline{\operatorname{span}}\{T^nQ_c\Omega\}_{n\ge0}`；
  $$\lambda_*:=\max\operatorname{spec}\big(T|_{\mathcal K_Q}\big)=e^{-m_L},\qquad \nu:=\text{KL 测度 of }t\mapsto\langle Q_c(0)Q_c(t)\rangle_c,\qquad m_L:=\inf\operatorname{supp}\nu .$$
- **粗通道**（块化拉回）：`A:=A_K=\sum_x\big(\tfrac12\operatorname{tr}W_{b^K\times b^K}(x)-\langle\cdot\rangle\big)`（乘积型块化下逐字等于 `b^K\times b^K` 圈，一般块化是其求和——`NTA-11` §1.1）；`\nu_A` 为其 KL 测度（**细**时间单位）、`m_A:=\inf\operatorname{supp}\nu_A`；
  $$\mathcal K_A:=\overline{\operatorname{span}}\{T^{b^kn}A\Omega\}_{n\ge0},\qquad \lambda_A:=\max\operatorname{spec}\big(T^{b^k}|_{\mathcal K_A}\big)=e^{-b^km_A}.$$
- **底端态** `G`：`\nu` 的底端原子对应的态（`E=m_L`，可能简并）；记 `w_*:=\nu_A(\{m_L\})=\sum_{n:E_n=m_L}\big|\langle n|A|\Omega\rangle\big|^2`。
- 运动学恒等式（`NTA-11` 引理 1.2，`[T]`）：`\tilde m=b^Km_A`，`\tilde m:=` 粗 theory 的 `q'`-通道底端（**粗**时间单位）。**`m_A` 与 `m_L` 是同一谱上两个通道的底端，`NTA-11` 注 1.3 已 `[T]` 判二者无普遍序；本文件不推翻它，只给两支的精确形状。**

### 1.2 引理 1.1（自由夹，`[T]`）

`\nu,\nu_A` 的支撑都含于 `\{E_n\}_{n\ge1}`（中心化 ⇒ 无真空原子 ⇒ 无 `E_0=0` 原子；KL 表示是 `T` 的谱测度）。故
$$\boxed{\ m_A\ \ge\ E_1^{\rm glob},\qquad m_L\ \ge\ E_1^{\rm glob},\qquad m_A,m_L\in\{E_n\}\ (\text{有限 }L\ \text{时为离散，底端可达}).\ }$$
**证明.** `\nu_A` 是 `A\Omega` 关于 `T` 的谱测度 ⇒ `\operatorname{supp}\nu_A\subseteq\operatorname{spec}(T)=\{e^{-E_n}\}\cup\{e^{0}\}`；中心化去掉真空道；`t\mapsto e^{-E}` 单调 ⇒ 底端对应最小能量。`m_L` 同理。∎

### 1.3 推论 1.2（`m_A\le m_L` 的两支形状，`[T]`）

由引理 1.1 与 `m_A,m_L\in\{E_n\}`：
$$\boxed{\ m_A\le m_L\iff \underbrace{\big[m_A=m_L\big]}_{\textbf{(B1)}\iff \nu_A(\{m_L\})>0\ \iff\ w_*>0\ (=(E3\text{-}q))}\quad\vee\quad \underbrace{\big[E_1^{\rm glob}\le m_A<m_L\big]}_{\textbf{(B2)}:\ A\ \text{看见比}\ Q_c\ \text{底端更轻的态}}\ }$$
**证明.** `m_A\ge E_1^{\rm glob}`（引理 1.1）；`m_A\le m_L` 且 `m_A\ne m_L` ⇒ `m_A<m_L`，此时 `m_A\ge E_1^{\rm glob}`。`(B1)`：`m_A=m_L` ⟺ `m_L\in\operatorname{supp}\nu_A` ⟺ `\nu_A(\{m_L\})>0`（`m_L` 是离散谱点，`\nu_A` 为其原子和）。∎

**注 1.3（两支都非空，`[T]` 记账）.** `NTA-11` §4.1 的两个玩具见证（`T=\operatorname{diag}(e^{-E_1},e^{-E_2})`）分别实现 `m_A>m_L`（`A` 奇、`q` 偶）与 `m_A<m_L`（`q` 奇、`A` 偶）⇒ 本推论的两支与"上半/下半"都不空转。`(B2)` 正是 `NTA-16-E3DYN-LANDING` §3 的"充分条件 2（`A` 看得更低）"，也是 `NTA-11` 注 1.3 说 `docs/C2RG-2.md` R2-3 未覆盖的那一支。

---

## §2 min-max / 压缩：哪一半是"变分免费"的（`[T]`）

### 2.1 引理 2.1（压缩只能抬底端）

设 `\mathcal K\subseteq\mathcal K_Q` 为闭子空间且 `T`-不变（⇒ `T^{b^k}`-不变）。则
$$\lambda(\mathcal K):=\max\operatorname{spec}\big(T^{b^k}|_{\mathcal K}\big)\ \le\ \max\operatorname{spec}\big(T^{b^k}|_{\mathcal K_Q}\big)=\lambda_*^{\,b^k}.$$
**证明.** `T^{b^k}|_{\mathcal K}` 是 `T^{b^k}|_{\mathcal K_Q}` 在不变子空间上的限制；自伴算子限制的谱含于原谱。∎

**推论 2.2（`m_A\ge m_L` 的变分来源，`[T]`）.** `\mathcal K_A\subseteq\mathcal K_Q\ \Longrightarrow\ \lambda_A\le\lambda_*^{\,b^k}\iff m_A\ge m_L.` 对称地 `\mathcal K_Q\subseteq\mathcal K_A\Rightarrow m_L\ge m_A\Rightarrow (E3\text{-dyn})\le`.

### 2.2 "`A` 必须是什么"（`[T]`，逐字判据）

$$\boxed{\ \mathcal K_A\subseteq\mathcal K_Q\iff A\Omega\in\mathcal K_Q\iff \exists f\in L^2(\nu):\ A\Omega=f(T)\,Q_c\Omega\ }$$
**证明.** `\mathcal K_A` 是含 `A\Omega` 的最小 `T`-不变闭子空间 ⇒ 第一个 `\iff`；`\mathcal K_Q\cong L^2(\nu)`（`f\mapsto f(T)Q_c\Omega` 等距，`T|_{\mathcal K_Q}` 为乘 `e^{-E}`——`docs/C3B-NTB-r2.md` §10.5，经 `NTA-11` §1.1 引用）⇒ 第二个 `\iff`。∎

**判（`[U]`）.** 对**实际的**块化圈 `A`，`A\Omega\in\mathcal K_Q` **未证、也无理由预期**：`A=b^{4K}A_0+\text{(higher twist)}`（`C2RG-E3-r3` §1.4）是**不同算符的和**，不是 `Q_c` 的 `T`-函数；`\mathcal K_Q` 只有一个 UV 算符的循环子空间。⇒ **"`A` 是子空间限制"不是白给的结构，它本身是一条新输入。**

### 2.3 反方向没有压缩型证明（`[T]`）

压缩永远给 `\max\operatorname{spec}(T^{b^k}|_{\mathcal K})\le\lambda_*^{\,b^k}` ⇒ `m\ge m_L` 方向。要证 `m_A\le m_L` 须证 `\lambda_A\ge\lambda_*^{\,b^k}`，其**唯一**一般下界是 Rayleigh：
$$\lambda_A\ \ge\ \frac{\langle\psi,T^{b^k}\psi\rangle}{\langle\psi,\psi\rangle}\qquad\forall\psi\in\mathcal K_A\setminus\{0\},$$
故必须**造出** `\psi\in\mathcal K_A` 使 `RQ(\psi)\ge\lambda_*^{\,b^k}`。最尖的见证是 `\psi=P_{\mathcal K_A}G`：`RQ=\lambda_*^{\,b^k}` **精确**，且
$$P_{\mathcal K_A}G\ne0\iff\langle G|A|\Omega\rangle\ne0\iff w_*>0 .$$
⇒ **`(E3-dyn)≤` 的"变分路线"与"重叠路线"是同一件事**（`NTA-16-E3DYN-LANDING` §2.3 已 `[T]` 判此点，本文件引用）；且自态 `\psi=A\Omega` 的界 `m_A\le b^{-k}(-\ln RQ(A\Omega))` 比 `m_L` 大 `b^k` 倍（因 `-\ln RQ\asymp\tilde m=b^km_A`），**不能用**。

**⇒ 对任务书第一问的回答**：min-max/压缩白送的**只有** `m_A\ge m_L` 这一边（=**上半 = `(NT)` 方向**，`NTA-11` §3 的记法 `m_L\le m_A\Rightarrow m_L\le C_sb^{-K}`），且它还需要 `\mathcal K_A\subseteq\mathcal K_Q`（§2.2，`[U]`）或 `D-1`（§4.5）。**下半 `I1` 方向永不由压缩给出。**

---

## §3 测度支配：`m_A\le m_L` 的判据（`[T]`）与可证性裁决（`[U]`）

### 3.1 命题 3.1（支配 ⇒ `m_A\le m_L`，`[T]`）

若 `\nu_A\ge c^2\nu`（`[0,\infty)` 上的正测度序），则 `\operatorname{supp}\nu_A\supseteq\operatorname{supp}\nu`，故 `m_A\le m_L`。
**证明.** 正测度序 ⇒ 支撑包含（`\nu(B)=0\Rightarrow\nu_A(B)=0`）。∎

### 3.2 命题 3.2（**单原子最小形**，`[T]`）

$$\boxed{\ \nu_A(\{m_L\})>0\ \Longrightarrow\ m_A\le m_L\ }\qquad(\text{即 }(E3\text{-}q)\Rightarrow(E3\text{-dyn})\le)$$
且它**严格弱于**命题 3.1：`\nu_A\ge c^2\nu` ⇒ `\nu_A(\{m_L\})\ge c^2\nu(\{m_L\})=c^2w_{\rm bot}>0`（`w_{\rm bot}>0` 是 `m_L` 的定义所含）；反之不成立——单原子只约束 `E=m_L` 一项，对谱的其余部分无约束。
**⇒ 任务书第二问的"`\forall n` 支配形"是严格过强的一档；链要的是单原子形。**

### 3.3 命题 3.3（支配的算子形式，`[T]`）

$$\nu_A\ \ge\ c^2\nu\quad\Longleftrightarrow\quad \forall g:[0,1]\to[0,\infty)\ \text{Borel}:\quad \langle A\Omega\,|\,g(T)\,|A\Omega\rangle\ \ge\ c^2\,\langle Q_c\Omega\,|\,g(T)\,|Q_c\Omega\rangle .$$
（正测度的 Riesz 刻画；`g(T)` 遍历 `T` 的谱投影的正锥。）这是可核验的形状：右端是**两个关联函数族**的比较，不需要知道本征矢。

### 3.4 可证性裁决（`[U]`；逐条给"缺什么"）

1. **`\forall n` 形不可及、也不需要.** 它要求**所有**谱权比，比 `(E3-q)` 强一档；`docs/C2E3-1.md` §0.3 的 **E3-R3** 已逐字判："`m_k` 是 `\inf\operatorname{supp}\nu`，是**支撑**陈述；**非零权即可**，量的大小不进任何不等式。"
2. **单原子形 = `(E3-q)`，它需要的是**一条重叠**，不是正性：**反射正性只给** `w_n\ge0`（`C2E3-1` §2.1(i) 逐字："RP 给 `w^{(K)}_n=|\langle\Omega|\bar W|n\rangle|^2\ge0`"），给不出 `>0`。反例族 `\nu=w\delta_m+(1-w)\delta_{m+\Delta}`（`w\in[0,1]`）满足全部 RP/TI 结构约束；`\nu_M=K(0)\delta_M`（`NTA-1` 定理 A）亦然。⇒ **任何只用 RP+TI+正性/完全单调性的论证对单原子下界结构性失明**（这是"方法盲"，不是"命题假"）。
3. **唯一可算重叠的区**：强耦合粗端，`\big|\langle\Omega|\bar W|1_K\rangle\big|^2=1+O(\beta^{(K)})\ \ge\ \tfrac12`（`C2E3-1` §2.2 的目标式，路线 `[U]`）。细端是"波函数重叠"问题，库内无工具，且经验上危险（`(V1)` 的重叠 `\sim10^{-17}`，`C2E3-1` §2.2 引 `GAP-VAR-1` §3.2 与 `docs/CF44-SPECTRAL-GAP-IS-TORON`）。
4. **"哪个不动点"**：高斯不动点上本判据**成立而理论无隙**（`m_A=m_L=0`）⇒ 本判据与 `(E3)` 一样是**搬运件、隙中性**（`C2RG-E3-r3` §3.4：其酸测口径是"沉默通过"）；强耦合不动点上字符展开可用，但**粗端 `a_k=O(1)` 处 `O(a_k^2)` 控制丢失**（`C2RG-E3-r3` §2.3 第 1 条）；细端没有可控不动点（4D 无非平凡 UV 不动点可算）。⇒ **没有哪个不动点能把 `(E3-q)` 变成可算。**

**判：`(E3-q)` `[U]`；缺的是"粗端最小面积簇唯一 + 簇展开收敛"（`docs/C2E3-1.md` §2.2/§5.4 的具名路线，其 (b) 一步是有限组合问题，(a) 一步消费簇展开收敛）。**

---

## §4 单边归约与链的**定性化**（`[T]`）

### 4.1 定理 4.1（`(E3-q)\Rightarrow(E3\text{-dyn})\le`，无条件，`[T]`）

若 `w_*=\nu_A(\{m_L\})>0`，则 `m_L\in\operatorname{supp}\nu_A` ⇒ `m_A=\inf\operatorname{supp}\nu_A\le m_L`。∎
**不需要 `D-1`，不需要定量下界，不需要 `b^k` 的任何算术。**

### 4.2 定理 4.2（`D-1` 下的等价链，`[T]`）

$$\textbf{(D-1)}\quad m_L=E_1^{\rm glob}\qquad\big(\iff \nu(\{E_1^{\rm glob}\})>0\big).$$
在 `D-1` 下：`(E3\text{-dyn})\le\ \Longrightarrow\ m_A=m_L\ \Longrightarrow\ \nu_A(\{m_L\})>0\ \Longrightarrow\ (E3\text{-}q)`（第一步用引理 1.1 的 `m_A\ge E_1^{\rm glob}=m_L`）。故
$$\boxed{\ \textbf{(D-1)}\ \Longrightarrow\ \Big[(E3\text{-}q)\iff (E3\text{-dyn})\le\iff(E3\text{-dyn})\Big]\ }\qquad[T].$$
无 `D-1` 时只有 `(E3\text{-}q)\Rightarrow(E3\text{-dyn})\le`；反向失败于 `(B2)` 支。

### 4.3 推论 4.3（`NTA-11` 定理 3.1(a) 的假设弱化，`[T]`）

`NTA-11` 定理 3.1(a) 的证明是 `\tilde m=b^Km_A\le b^Km_L`（用 `m_A\le m_L`）与 `(DOWN)` 的 `\tilde m\ge c_s`。由定理 4.1，假设 `m_A\le m_L` 可换成 `(E3-q)`：
$$\boxed{\ (E3\text{-}q)\ \wedge\ (DOWN)\ \Longrightarrow\ m_L\ \ge\ c_s\,b^{-K}\qquad(\text{下半 }=I1\ \text{方向})\ }$$
**⇒ 链要的定量常数 `c_s=c_0(1-9(\beta_b+\varepsilon))` 来自 `(DOWN)`（`docs/C2RG-2.md` §1.3，`[T]`），与重叠的大小无关；重叠只需 `>0`。** 这正是 `C2E3-1` §0.3 E3-R3 的"定量不必要"，本文件把它接到块化链上。

### 4.4 命题 4.4（稳健性：近似够，`[T]`）

有限 `L` 下谱离散、`m_L=E_{j_0}`、`m_A\in\{E_n\}`。若 `m_A>m_L` 则 `m_A\ge E_+:=\min\{E_n:E_n>m_L\}>m_L`。故
$$m_A\ \le\ m_L+\delta\ \text{ with }\ \delta<E_+-m_L\quad\Longrightarrow\quad m_A=m_L\quad\Longrightarrow\quad (E3\text{-}q).$$
（`E_+>m_L` 因 `E_1` 单纯、谱离散。）⇒ **一个"近似"的上界足矣**；`NTA-16-E3DYN-LANDING` §2.2 的自态界差 `b^k` 倍，达不到 `\delta<E_+-m_L`。

**`[C]` 弱化（登记，不证）**：`(E3-q)` 是点态陈述；若 `w_*(\beta)` 与 `m_A,m_L` 在 `\beta` 上解析（有限 `L` 可期），则只需在一个稠密集上验 `w_*>0`。**缺的一步**：`m_A(\beta),m_L(\beta)` 在谱交叉处的连续性（`[C]`，本文件不证）。

### 4.5 推论 4.5（上半 `(NT)` 在 `D-1` 下免费，`[T]`）

`D-1` + 引理 1.1 ⇒ `m_L\le m_A` 无条件成立 ⇒ `NTA-11` 定理 3.1(b) 的假设 `m_L\le m_A` 是**空的**：
$$\boxed{\ \textbf{(D-1)}\ \wedge\ (UP)\ \wedge\ (flow)\ \wedge\ (stability)\ \Longrightarrow\ m_L\ \le\ C_s\,b^{-K}\qquad(\text{上半 }=(NT)\ \text{方向})\ }$$
其中 `(UP)` 取 Wilson 版 `[T]`（`docs/NTA-12-UP-ANCHOR-TREE-GRAPH.md`：`K(1)\ge\beta^4/2048\Rightarrow\tilde m\le C_s`，模树图不等式），`(stability)` 取 `docs/C2BLK-2.md` §1 定理 1（`[T]` 模 `(E2)` 继承输入）。⇒ **C-3b 的块化链不需要第三腿 `(E3-dyn)`；第三腿只服务下半 `I1`（= C-2 方向）。**
并且 `NTA-11` 定理 3.1(d) 的"至少一半"升级为：**上半无条件（`D-1` 下）、下半 ⟺ `(E3-q)`。**

### 4.6 交付表（逐条对任务书四问）

| 任务书 | 答案 | 判 |
|---|---|---|
**1) min-max 给哪一边** | 压缩（子空间限制）**只**给 `m_A\ge m_L`：`\mathcal K_A\subseteq\mathcal K_Q\Rightarrow m_A\ge m_L`。**`A` 必须是什么**：`A\Omega\in\mathcal K_Q`，即 `A\Omega=f(T)Q_c\Omega`（`A` 是 `T` 作用于 `Q_c\Omega` 的函数）。这是**上半 = `(NT)` 方向**。 | `[T]` 引理 2.1/推论 2.2/§2.2；`\mathcal K_A\subseteq\mathcal K_Q` 本身 `[U]` |
**2) 支配充分条件** | `\nu_A\ge c^2\nu\Rightarrow m_A\le m_L`（命题 3.1，算子形式 3.3）；**单原子最小形** `\nu_A(\{m_L\})>0` 就够（命题 3.2），`\forall n` 形严格过强。可证性：RP 只给 `\ge0`（盲，§3.4-2）；`\forall n` 不可及也不需要；可算区只有强耦合粗端（§3.4-3）；高斯不动点上判据成立但无隙 ⇒ 搬运件（§3.4-4）。 | `[T]` 判据；`(E3-q)` `[U]` |
**3) 其它一边的结构命题** | `[T]`：引理 1.1（自由夹）、推论 1.2（两支）、引理 2.1（压缩）、命题 3.1–3.3（支配/单原子/算子形）、定理 4.1（单边归约）、定理 4.2（`D-1` 下等价）、命题 4.4（稳健性）、推论 4.5（上半免费）。 | 全 `[T]`（条件已标注） |
**4) 只拿到 `m_A\ge m_L` 时是哪一半** | **上半 = `(NT)` 方向**（`m_L\le C_sb^{-K}`，推论 4.5）。**另一边** `m_A\le m_L`（下半 = `I1` 方向，`m_L\ge c_sb^{-K}`）的输入：`(E3-q)`，量词 `\forall\beta\ge\beta_0\ \forall L:\ w^{(K(\beta))}_*>0` —— **定性、无 `\exists\theta_*`，故 `(HT)` 的定量一致界不是必需**。持有：`docs/C2RG-E3-r3.md` §1.5/§4（`(HT)` 是更强的定量形）、`docs/C2E3-1.md` §2.2/§5.4（最小面积簇唯一 + 簇展开）、`docs/NTA-16-E3DYN-LANDING.md` §4.1（同一缺口）。 | 输入 `[U]` |

---

## §5 两处更正登记（不改他人正文）

### 5.1 口径：`E_1` 的两种用法与 `D-1`

| 文件 | `E_1` 的用法 | 后果 |
|---|---|---|
`docs/NTA-11-BG1-SPLIT-FLOW-STABILITY-WEIGHT.md` 注 1.3 | `E_1` = **全局**底（"`m_A\ge E_1`、`m_L\ge E_1`，但二者无普遍序"） | 正确，且与本文件引理 1.1 一致 |
`docs/C2RG-E3-r3.md` §1.1/§1.3 | `E_1:=m_L`，并断言"所有 `E_n\ge E_1`" | 该断言 = `D-1`，不是恒真 |
`docs/NTA-16-E3DYN-LANDING.md` §3 充分条件 1 | "共享底端 `\Rightarrow E^{(A)}_1=E^{(Q)}_1`" | 从 `\langle G|A|\Omega\rangle\ne0` 直接得的是 `E^{(A)}_1\le E^{(Q)}_1`；等号需 `D-1` 或 `(no-lower)` |

**⇒ 登记**：`C2RG-E3-r3` 定理 1.2 的 (⇐) 方向（`(E3\text{-}q)\Rightarrow(E3\text{-dyn})`）与 `NTA-16-E3DYN-LANDING` §3 的"共享底端 ⇒ 相等"都需要 `D-1`（或 `(no-lower)`）。**对本文件与链无损失**：定理 4.1 只用 `(⇐)` 的 `\le` 半边，而那半边不需要任何口径。`D-1` 本身 `[U]`（数学上未证），但它是项目把 `m_L` 读作质量隙的定义性前提，且已被上述两处**隐式使用**——本文件只把它显式化。

### 5.2 指数：`NTA-16-E3DYN-LANDING` §2.3 的盒子式

该文件 §2.1 定义 `\lambda_A=e^{-b^km_A}`、`\lambda_*=e^{-m_L}`；§2.3 盒子写 `m_A\le m_L\iff\lambda_A\ge\lambda_*`，但其证明行写的是 `m_A\le m_L\iff e^{-b^km_A}\ge e^{-b^km_L}`，而 `e^{-b^km_L}=\lambda_*^{\,b^k}`。故正确式为
$$\boxed{\ m_A\le m_L\iff\lambda_A\ \ge\ \lambda_*^{\,b^k}\iff E^{(A)}_1\le E^{(Q)}_1\ }$$
（第三个形式该文件 §3 已写对。）`b^k\ge2`、`0<\lambda_*<1` ⇒ `\lambda_*^{\,b^k}<\lambda_*` ⇒ 原盒子式**过弱**（`\lambda_A\ge\lambda_*` 可在 `m_A>m_L` 时成立）。**这是本文件唯一的实质更正。**

---

## §6 四模型试金石（含 M6）

**被测机制 = 压缩引理 2.1 + 单原子判据 3.2 + 单边归约 4.1。** 三者都是**搬运件**（它们不能造隙），故酸测口径是 `C2RG-E3-r3` §3.4 的"**沉默通过**"：在无隙模型上必须**成立**且读 `0=0`，不得报假隙。

| 模型 | 精确事实 | 本机制的读数 | 判 |
|---|---|---|---|
**无质量自由场**（4D 高斯） | `m=0`；`F^2` 与两粒子阈非零重叠；`\lambda_*=\lambda_A=1` | 引理 1.1：`0\ge0`；定理 4.1：`(E3\text{-}q)` 成立 ⇒ `0\le0`；压缩：`1\le1` | **正确沉默 ✓**（不产假隙；`D-1` 在此平凡） |
**M6**（谐振子 `\otimes` 自由模） | `G''=2\omega>0` 而 `m=0` | 两端都退到 `0`，`0=0`；机制**不读** `G''` | **正确沉默 ✓** |
**2D YM** | `m=3g^2/8>0`、`L`-一致；Migdal 精确闭合 | `A` **逐字**等于粗 plaquette（同算符）⇒ `\nu_A=c^2\nu` ⇒ `m_A=m_L`，命题 3.1 以 `c` 成立、两支并成一支 | **通过 ✓（`[T]`，唯一精确正向见证）** |
**单 plaquette**（0 维） | 无 `L`、无 `k`、无块化 | `\mathcal K_A`、`b^k` 无定义 ⇒ 命题空真 | **`N/A`（不得记"过"）** |

**非空转性**：`NTA-11` §4.1 的两个玩具见证分别实现 `m_A>m_L` 与 `m_A<m_L`（注 1.3）⇒ 压缩方向与两支判据都在**通道比较**这一层有判别力；**判别真空性（是否 `m>0`）的负担全在锚 `c_0`**（`(DOWN)`，`docs/C2RG-2.md` §1.3，`[T]`）——与 `(E3)` 同一范畴（`C2RG-E3-r3` §3.4）。

---

## §7 检索记录（`AGENTS.md` §1 四项）

| # | 工具 | 检索式 / 目标 | 状态 | 命中 |
|---|---|---|---|---|
| 1 | `read` | `docs/INDEX-CANONICAL.md` §3（#1–#32）、§2.5 | **OK** | 逐条读；无 `(E3)`/`m_A`/`c_b` 条目 |
| 2 | `read` | `docs/NTA-11-…md`（全 207 行） | **OK** | §1.1/§1.2/§1.3/§3/§4 逐字 |
| 3 | `read` | `docs/C2RG-E3-r3.md`（L1–L250） | **OK** | 定理 1.2、§1.5 `(HT)`、§2.3、§3.4 |
| 4 | `read` | `docs/C2E3-1.md`（全 199 行） | **OK** | §0.2/§0.3 E3-R3、§1.4、§2.1–§2.2、§5.4 |
| 5 | `read` | `docs/NTA-16-E3DYN-LANDING.md`（全 155 行） | **OK** | §2.1–§2.3、§3、§4.1（重叠登记与 §5.2 更正的对象） |
| 6 | `glob` | `docs/NTA-*.md` | **OK** | **22** 个文件（含两个 `NTA-16-*`） |
| 7 | `grep` | `单边\|m_A\s*≤\s*m_L\|m_A\\le m_L` @ `docs/*.md` | **OK** | **42**（显示 42，全列；相关者 = `NTA-11`、`NTA-16-E3DYN-LANDING`，其余为无关的"单边"用词） |
| 8 | `grep` | `NTA-16-E3DYN\|E3-ONE-SIDED\|NTA-21\|NTA-18\|NTA-19\|NTA-20\|NTA-22\|NTA-23` @ `docs/FORK-COORDINATION.md` | **OK** | **0** ⇒ `NTA-16-E3DYN-LANDING` 尚未入台账，本文件 §8 的条目一并登记 |

**`TOOL-FAIL`：0**；无 `ENOENT`、`ripgrep provider failure`、超时。**无自跑数值**（全部为标量/闭式算术：`b^k\ge2`、`\lambda_*^{\,b^k}<\lambda_*`、`E_+>m_L`）。**未改任何他人文件**（只读引用）。**未发群消息、未 @ 人。**

---

## §8 台账条目（待主会话追加）

```markdown
**第 93 轮（NTA-21 · `goal-77d839a8`）**：`docs/NTA-21-E3-ONE-SIDED.md` 新建（单边通道比较 `m_A ≤ m_L`，(E3-dyn)≤ 形）。
- `[T]` 自由夹：`m_A ≥ E_1^glob`、`m_L ≥ E_1^glob`；`m_A ≤ m_L` 的两支形状（§1.2–§1.3）：(B1) `m_A=m_L ⟺ ν_A({m_L})>0 = (E3-q)`；(B2) `A` 看见比 `Q_c` 底端更轻的态。
- `[T]` 压缩：`K_A ⊆ K_Q ⇒ m_A ≥ m_L`；`K_A ⊆ K_Q ⟺ AΩ ∈ K_Q ⟺ ∃f: AΩ=f(T)Q_cΩ`（"A 必须是什么"，§2.1–§2.2）；压缩方向只给 `≥`，反方向无压缩型证明（§2.3）。
- `[T]` 测度支配：`ν_A ≥ c²ν ⇒ m_A ≤ m_L`（含算子形式）；**单原子最小形** `ν_A({m_L})>0 ⇒ m_A ≤ m_L`；`∀n` 支配形严格过强（§3.1–§3.2）。
- `[T]` 单边归约：`(E3-q) ⇒ (E3-dyn)≤`（§4.1，无条件）；`D-1`（`m_L=E_1^glob`）下 `(E3-q) ⟺ (E3-dyn)≤ ⟺ (E3-dyn)`（§4.2）。
- `[T]` 链的弱化：`NTA-11` 定理 3.1(a) 的假设由 `m_A≤m_L` 弱化为 `(E3-q)` ⇒ **下半 I1 只要定性 `w_*^{(K)}>0`，`(HT)` 的定量一致界不是必需**（§4.3）；`D-1` 下 `NTA-11` 定理 3.1(b) 的假设为空 ⇒ **上半 (NT) 免费**（§4.5）；定理 3.1(d) 升级为"上半无条件、下半 ⟺ (E3-q)"。
- `[T]` 稳健性：`m_A ≤ m_L+δ` 且 `δ<E_+−m_L` ⇒ `(E3-q)`（§4.4）。
- **更正 ①**：`docs/NTA-16-E3DYN-LANDING.md` §2.3 的 `m_A≤m_L ⟺ λ_A≥λ_*` 应为 `λ_A ≥ λ_*^{b^k}`（该文件 §2.1 的定义与证明行给的是后者；§3 的能级形式正确）。
- **口径 ②**：`E_1` 两义（`NTA-11` 注 1.3 用全局底；`C2RG-E3-r3` §1.1 用 `E_1:=m_L`）；`C2RG-E3-r3` 定理 1.2 (⇐) 与 `NTA-16-E3DYN-LANDING` §3 充分条件 1 需 `D-1` 或 `(no-lower)`。对链无损失（定理 4.1 只用 `≤` 半边）。
- **重叠登记**：与 `docs/NTA-16-E3DYN-LANDING.md` 同题，其 §2.2/§2.3/§3/§4.1 只引用；本文件增量为 §1.2/§1.3、§2、§3.2、§4、§5。
- **编号冲撞**：`docs/` 有两个 `NTA-16-*` ⇒ 引用连全名。
- `[U]`：`(E3-q)`、`(no-lower)`、`(E3-dyn)`、`(E3-dyn)≤`、`D-1`、`(HT)`；C-2 全 β 未变。
```

---

## §9 证据

`read`：`docs/INDEX-CANONICAL.md`（L1–L160）、`docs/NTA-11-BG1-SPLIT-FLOW-STABILITY-WEIGHT.md`（全 207 行）、`docs/C2RG-E3-r3.md`（L1–L250）、`docs/C2E3-1.md`（全 199 行）、`docs/NTA-16-E3DYN-LANDING.md`（全 155 行）。`glob`：`docs/NTA-*.md`。`grep`：见 §7。**无数值作业、无后台作业、未改他人文件。** 本文件新建；`(E3-q)`/`(no-lower)`/`(E3-dyn)`/`(E3-dyn)≤` 全 `[U]`，不写 `[T]`。
