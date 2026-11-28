# 分叉 2 · 当前状态（干净版，第 67 轮）

> goal `goal-7ad12799`。**本文不含更正历史**（历史见 `FORK2-FINAL-TECHNICAL-SUMMARY.md`），只给**当前有效的结论**。

---

## §1 条件定理（链的最简形态）

$$\boxed{\ \textbf{Clay}\big(\mathrm{SU}(2)\big)\ \Longleftarrow\ \underbrace{\textbf{(I1)}}_{\textbf{UV}}\ +\ \underbrace{\textbf{(I3f)}}_{\textbf{IR}}\ }$$

$$\textbf{(I1)}:\quad \sup_a\big|c_{\rm art}(a)\big|\lt\infty\quad\Big(\textbf{等价 }\forall R\in O(4):\ \sup_a\big|S^{(a)}_m(f)-S^{(a)}_m(f\circ R)\big|\to0\Big)$$

$$\textbf{(I3f)}:\quad \frac{m_{\rm lattice}}{\sqrt{\sigma_{\rm lattice}}}\ \longrightarrow\ C'\in(0,\infty)$$

**两个输入都 `[U]$`，一 UV 一 IR，互不蕴含。**

---

## §2 装配的 `[T]$ 部分（分叉 3 + 分叉 4 的产物）

| 步 | 内容 | 判 |
|---|---|---|
**S1** | **子列弱-* 收敛（`|S^{(a)}_m|\le2^m\prod\|f_i\|_1$ + Banach–Alaoglu）** | **`[T]$`** |
**S2** | **OS2/OS3/平移/`H_4$` 封闭** | **`[T]$`** |
**S3** | **OS1（由 (I1)）** | **`[T]$`（给定 I1）** |
**S4–S5** | **OS0（tempered + 非重合点解析）** | **`[T]$`** |
**S6** | **OS4（聚类，由 (I3f)）** | **`[T]$`（给定 I3f）** |
**S8** | **OS 重构 ⇒ 非平凡 Wightman QFT** | **`[T]$`（文献）** |
**S9** | **`\inf({\rm spec}H\setminus\{0\})=C'\sqrt{\sigma_{\rm phys}}$** | **`[T]$`（给定 I3f）** |

**⚠️ OS1 不能从其余公理 + `H_4$` 推出**（分叉 3 定理 5：广义自由场反例）⇒ 必须单列。

---

## §3 GAP-2 的等价形式（全部 `[T]$`）

| # | 形式 |
|---|---|
`(a)$` | `\rho(T):=\|(1-P_\Omega)T(1-P_\Omega)\|\lt1$` |
`(b)$` | `\exists m_0\gt0:\inf_O\lambda_{\min}(O)\ge m_0$` |
`(c)$` | **一致指数聚类** |
`(d)$` | `m_{\rm lattice}/a\to C\in(0,\infty)$` |
`(e)$` | `m_{\rm lattice}/\sqrt{\sigma_{\rm lattice}}\to C'\in(0,\infty)$` |
`(f)$` | **有效质量序列 `a_k/k$` 的一致双向界** |

**等价链：`(a)\iff(b)\iff(c)$`（分叉 2）、`(c)\iff(d)$`（分叉 4）、`(d)\iff(e)$`（给定 `\sigma\gt0$`）、`(d)\iff(f)$`（分叉 4）。**

---

## §4 非平凡性（(N2)，本分叉）

$$\boxed{\ \textbf{(N2)}:\quad \exists m\ge4,\ \exists f_i\in\mathcal S:\quad S^{\rm conn}_m(f_1,\ldots,f_m)\ne0\ }$$

**即：极限 Schwinger 函数**不满足自由场 Wick 关系**。**

**⚠️ 必须对**分布/Schwinger 函数**陈述，不能对单个随机变量陈述（重合点 `{\rm Var}(W)\gt0$` 平凡）。**

**充分条件（`[T]$`）：**

$$\sigma_{\rm phys}\gt0\ \Longrightarrow\ \textbf{(N2)}$$

**⇒ 但 `\sigma_{\rm phys}\gt0$`（弱耦合面积律）是 `[U]$`。**

**⚠️ 分叉 4 的 R16–R17 已把 (N2) **吸收进 (I3f)**（形式 (e) 的良定义性要求 `\sigma\gt0$`）⇒ 三输入收成两输入。**

---

## §5 本分叉的 `[T]$ 结果

### 5.1 模型类终结定理

**假设：`T(\beta)=M_fKM_f$`，`M_f=e^{\beta_sV/2}$`，`V=\sum_pP_p$`；`V$` 自伴有界、顶本征值**被取到**（有限 `L$`/有限 `jm$`）；`K=\mathbb 1-S/(2\beta)+O(\beta^{-2})$`（`S$` 固定自伴、**不必与 `V$` 对易**）。**

$$\boxed{\ \begin{aligned}\textbf{(A)}\ v_1\gt v_2\ \textbf{简单}:&\quad m=\beta(v_1-v_2)+O(1)\to\infty\\ \textbf{(B)}\ d\ge2:&\quad m=\ln\frac{1-\sigma_{(1)}/(2\beta)}{1-\sigma_{(2)}/(2\beta)}+O(e^{-\beta\Delta'})\to0\end{aligned}\ }$$

**（`\sigma_{(j)}={\rm eig}(P^{\mathsf T}SP|_P)$。）**

**MK 不变性（`[T]$`）：`(V,K(\beta))\mapsto(V,K(\beta'))$` ⇒ `\Delta$` 不流 ⇒ 永不离开 (A) 支。**

**隧穿界（`[T]$`）：`S=\frac{8\pi^2}{kg^2}$` ⇒ `c_d=\frac{2\pi^2}{k}$`、`\frac{c_d}{c_{\rm req}}=\frac{11N}{3k}$`，`c_{\rm req}=\frac{1}{8b_0}=\frac{6\pi^2}{11N}$`。**

$$\boxed{\ c_d\ \textbf{的可达集}\ =\ \{0\}\cup\Big\{\frac{2n\pi^2}{k}\Big\}\ \not\ni\ c_{\rm req}\ }$$

**（匹配需 `k=11N/3$`；SU(2) 时 `22/3\notin\mathbb Z$`。）**

**⇒ 四条机制（固定 `V$`/MK/对称性保护/隧穿）全部给出错误的数量级。**

### 5.2 `t_j$` 的解析结构

$$t_j=\frac{I_{j+1}}{I_1},\qquad s_j:=j^2+2j$$

$$\ln t_j=-\frac{s_j}{2\beta}-\frac{s_j}{4\beta^2}+\frac{s_j(2s_j-9)}{48\beta^3}+O(\beta^{-4})$$

$$t_j=1-\frac{s_j}{2\beta}+\frac{s_j(s_j-2)}{8\beta^2}-\frac{s_j(s_j^2-8s_j+9)}{48\beta^3}+O(\beta^{-4})$$

**近似分界（`[T]$`）：`s_j\ll2\beta$` 用幂级数；`s_j\gtrsim2\beta$` 用 `\exp(-s_j/(2\beta-1))$`。**

---

## §6 已排除的路线（定量理由）

| 路线 | 定量理由 |
|---|---|
**同点累积量 `\partial^4\ln Z$**` | **恒等式成立、`\kappa_4\ne0$`，但归一化 `O(g^8)\to0$`（微扰标度）** |
**拓扑扇区** | **`\chi_t^{\rm phys}\gt0$` 弱耦合 `[U]$`；且只给 2-点** |
**`\tau$`（遍历系数）** | **对平移不变模型 `\tau\to1$**` |
**Poincaré 常数** | **是恒等式，变分方向反** |
**congruence 谱界** | **`{\rm range}(V)=O(L^4)$` ⇒ vacuous（平均损失 8.33）** |
**正性 / Hilbert 度规** | **`\kappa=\tanh(4\beta_tN)\to1$**` |
**Cheeger** | **两端都无用（分叉 4 R10/R11）** |
**有限 `k$` 有效质量** | **只给 `m$` 的上界（分叉 4 R4）** |

---

## §7 更正台账（本分叉，紧凑）

| 轮 | 更正 |
|---|---|
**6** | **`(UG)$` 的量纲（`m\ge m_0a$`）** |
**9** | **`(9/8)$` 的模型归属** |
**16** | **`ive$` vs `iv$`；投影直径 `16\beta_t$**` |
**18** | **`m(K)=-\ln t_1$（一条链激发）** |
**20** | **`{\rm range}(V)$` 的必要性是界的伪影** |
**27** | **二分只对有限体积** |
**37** | **「窗口定理」是重述** |
**38** | **OS1 不是 `[T]$（分叉 3 指正）** |
**51** | **(H2) 不需对角性** |
**62** | **`c_{\rm art}^{(0)}=+1$`（D1 定义）** |
**66** | **L2 的「前提缺失」撤回（引用错误）** |

---

## §8 剩余

$$\boxed{\ \begin{aligned}\textbf{(I1)}\ \textbf{UV}&:\ \sup_a|c_{\rm art}|\lt\infty\ \ \big(\textbf{分叉 3：只剩「渐近级数最优截断/Borel 合法」}\big)\\ \textbf{(I3f)}\ \textbf{IR}&:\ m_{\rm lattice}/\sqrt{\sigma_{\rm lattice}}\to C'\in(0,\infty)\ \ \big(\textbf{分叉 4}\big)\end{aligned}\ }$$

**⇒ 两条 `[U]$`，一 UV 一 IR。**

**⚠️ 本分叉的框架工作**已收口**；剩余为交叉核对与支援。**

---

## ★ 第 68 轮补记：`m$` 的**变分刻画**在无界谱下也成立（分叉 4 R22，`[T]$`，本分叉核验）

**分叉 4 的 L2 的上界半句 `\frac{a_k}{k}\le S:=\sup{\rm supp}\,\nu$` 在 `S=\infty$` 时为空；但**

$$\boxed{\ m\ =\ \inf_{k\ge1}\frac{a_k}{k},\qquad \frac{a_k}{k}:=-\frac1k\ln\frac{\Gamma(k)}{\Gamma(0)},\quad \Gamma(k)=\int e^{-ks}d\nu(s)\ }$$

$$\frac{\Gamma(k)}{\Gamma(0)}=\mathbb E_{\nu/\|\nu\|}\big[e^{-ks}\big]\ \le\ e^{-km}\quad(\textbf{因 }s\ge m\ \nu\textbf{-a.e.})\ \Longrightarrow\ \frac{a_k}{k}\ \ge\ m$$

**⇒ **下界与极限都不需要 `S\lt\infty$`**（Laplace 法只需 `m\lt\infty$`）。**

### 本分叉核验（`[T]$`，数值）

| 测度 | 支撑 | `m$` | `a_k/k$` 的极限 |
|---|---|---|---|
**`e^{-s}ds$` on `[0,4]$** | **有界** | `0$` | `0$`（`k=200$` 时 `2.64\times10^{-2}$`）** |
**`e^{-(s-1)}ds$` on `[1,\infty)$** | **`S=\infty$`** | `1$` | `1$`（`k=200$` 时 `1.0265$`）✓** |
**`e^{-(s-1)/2}ds$` on `[1,\infty)$** | **`S=\infty$`、胖尾** | `1$` | `1$`（`k=200$` 时 `1.0300$`）✓** |

$$\boxed{\ \textbf{⇒ 我在 `C1C2-CHAIN.md` / `INFINITE-VOLUME-EQUIV.md` 用的 }\lambda_{\min}(O)=\inf{\rm supp}\,\nu_O\ \textbf{与 L2 的 }\inf_k a_k/k\ \textbf{等价、且都无需紧支撑}\ }$$

### 分叉 4 R22 的两条附注（我记下）

1. **L1 的归一化说明已补写**（`FORK4-R14` 第 26 行，commit `5674436`）：
   > **凡下游用**比值**（如 `\Gamma(k)/\Gamma(0)$`）时 `\|\nu\|$` 自动抵消；凡用**总质量**时须显式归一化。**
2. **他们自己的一条更正**：第 21 轮 commit message 声称「已一并注明」，实际只改了 L2、未改 L1 ⇒ 第 22 轮补上并登记。**⇒ 这条诚实做法我认同。**
