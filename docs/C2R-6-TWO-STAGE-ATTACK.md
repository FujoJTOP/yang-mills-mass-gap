# 构造性场论 · C2R-6：**两段式攻击** —— 单态界的精确式、一条四关联函数判据、与提升步的结构

> goal `goal-77d839a8` · C2R 第 6 轮 · 2026-11-29
> 状态: **`[T]`**（§1–§3：`a_1` 的显式式、`\delta_1\le a_1`、新必要条件 `b_0^2<a_0a_1`、Stage 1 非判别器）+ **`[U]`**（§4：Stage 2 的缺口位置；§5 四模型表）
> 前置: `docs/C2R-5-INPUT-SPEC.md`（两段式规格）、`docs/C2R-3-THREE-NUMBER-CRITERION.md`（三数判据与割线界）、`docs/C2R-R2-TAIL-STURM-BRIDGE.md`（尾 Sturm、`(E*)\iff b_0^2<a_0\delta_1`）、`docs/C2R-4-DATA-NECESSARY-CONDITIONS.md`（`(N1)(N2)`）、`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1
> 若本文件推翻了某结论：**更正** `docs/C2R-5-INPUT-SPEC.md` §5 的隐含读法——**Stage 1（单态界）不是判别器**（§3 给出证明），全部内容在 Stage 2；规格本身（要一条非局部、一步、余一维的输入）不变。

---

## §0 本轮的三句话

1. **Stage 1 精确可算**：`e_1\propto(h-a_0)\varphi` 的 Rayleigh 商 `a_1=\langle e_1,he_1\rangle` 是 `K(0),K(1),K(2),K(3)` 的**显式有理函数**（§1），且 `\delta_1\le a_1`（Rayleigh 变分）⇒ **任何 `(I_\lambda)` 的 `\lambda` 都满足 `\lambda\le a_1`**。
2. **Stage 1 不是判别器**（`[T]`）：只要 `b_0^2>0` 就有 `a_1>0`，故"单态界 `a_1\ge\lambda`"对**任何**方差非零、三阶矩有限的测度都成立，**包括自由场与 `M6`** ⇒ 它不能区分有隙/无隙。
3. **唯一新增的可判据**：`(E*)` ⟹ **`b_0^2<a_0\,a_1`**，只用 `K(0..3)`（**不需要谱**）；若此式失败，`(E*)` 在该 `(\beta,L)` 上死。Stage 2 的缺口见 §4。

---

## §1 `[T]` Stage 1 的精确式

**记号**（承 `C2R-2` §2）：`h=1-T`、`\varphi=\hat q(0)|\Omega\rangle-\langle q\rangle|\Omega\rangle`、`m_k:=\langle\varphi,h^k\varphi\rangle=\sum_{j=0}^k\binom{k}{j}(-1)^jK(j)`、`m_0=K(0)`。

$$m_1=K(0)-K(1),\quad m_2=K(0)-2K(1)+K(2),\quad m_3=K(0)-3K(1)+3K(2)-K(3).$$

**引理 1.1（`[T]`，`a_1` 的显式式）.** 令 `e_1:=\dfrac{(h-a_0)\varphi}{\|(h-a_0)\varphi\|}`，`a_1:=\langle e_1,he_1\rangle`。则
$$\boxed{\ a_1\ =\ \frac{m_3-2a_0m_2+a_0^2m_1}{m_2-a_0^2m_0}\ =\ \frac{m_3-2a_0m_2+a_0^2m_1}{b_0^2\,K(0)}\ } \tag{1.1}$$
**证明.** `[h,h-a_0]=0` ⇒ `h(h-a_0)\varphi=(h-a_0)h\varphi`，故
$$\langle e_1,he_1\rangle=\frac{\langle(h-a_0)\varphi,(h-a_0)h\varphi\rangle}{\|(h-a_0)\varphi\|^2}=\frac{\langle\varphi,(h-a_0)^2h\varphi\rangle}{m_2-2a_0m_1+a_0^2m_0}=\frac{m_3-2a_0m_2+a_0^2m_1}{m_2-a_0^2m_0}. \square$$
**⇒ `a_1` 只依赖 `K(0),K(1),K(2),K(3)`**（四个两点函数），不需要谱、不需要 `\lambda_1`。

**定理 1.2（`[T]`，`\lambda` 的天花板）.** `\delta_1=\min\operatorname{spec}(J_1)\le\langle e_1,J_1e_1\rangle=a_1`。故对任何使 `(I_\lambda)`（即 `\delta_1\ge\lambda`）成立的 `\lambda`，必有
$$\boxed{\ \lambda\ \le\ a_1\ } \tag{1.2}$$
**证明.** Rayleigh 商 ≥ 谱的下确界。∎

**数值自检（`[T]`，精确有理算术）.** 取 `C2R-R2` §5 的 B7（两原子 `\hat\nu=0.85\,\delta_{0.01}+0.15\,\delta_{0.65}`）：`a_0=0.106`、`b_0^2=0.052224`、`m_3=0.0411946`，
$$a_1=\frac{0.0411946-2(0.106)(0.06346)+(0.106)^2(0.106)}{0.052224}=0.55400 ,$$
与该文件的 `\delta_1=0.554` **精确一致**（两原子时 `J_1` 是 `1\times1`，`\delta_1=a_1`，`(1.2)` 取等）。**⇒ 公式与约定都核过。**

---

## §2 `[T]` 新必要条件：`b_0^2<a_0a_1`（只用四个关联函数）

**定理 2.1（`[T]`）.** `(E*)`（等价地 `b_0^2<a_0\delta_1`，`C2R-R2`）⟹
$$\boxed{\ b_0^2\ <\ a_0\,a_1\ } \tag{2.1}$$
**证明.** `(E*)` 要求存在 `0<\rho<\rho'` 使 `b_0^2<(a_0-\rho)(\rho'-\rho)` 且 `\rho'\le\delta_1`。由 `(1.2)`，`\rho'\le\delta_1\le a_1`，故 `b_0^2<(a_0-\rho)(a_1-\rho)` 对某 `\rho>0`；右端 `<(a_0)(a_1)`（因 `\rho>0` 且 `a_0\ge\rho`、`a_1\ge\rho'`），取 `\rho\downarrow0` 即得 `(2.1)`。∎

**注 2.2（与 `(N1)/(N2)` 的关系；`(N1)` 不是无条件必要条件 —— 按 `docs/AUDIT-C2-r33.md` §17 的 V-C6-1 更正）.** `C2R-4` 的 `(N1) b_0^2<a_0^2/4` **只在 `\rho'=2\rho` 这个归一化子族里**是必要条件；`(E*)` 允许任意 `\rho'<\delta_1`。**反例 B7**：`(E*)` 成立（`b_0^2=0.052224<a_0\delta_1=0.058724`），但 `b_0^2>a_0^2/4=0.002809` ⇒ `(N1)` 失败。**⇒ 无条件快速否证应改用 `(2.1) b_0^2<a_0a_1`**（只用 `K(0..3)`）；`(N1)` 降为子族筛查；`(N2)` 不依赖归一化、保留。

**⇒ 新的数值判据（比 `(N1)(N2)` 更便宜）**：只需 `K(0),K(1),K(2),K(3)` 算 `a_0,b_0^2,a_1`，检查 `(2.1)`。**不需要转移矩阵谱、不需要 `\lambda_1`。**

---

## §3 `[T]` Stage 1 **不是判别器**（这是本轮最重要的一条）

**定理 3.1（`[T]`）.** 设 `b_0^2>0`（即 `\hat\nu` 非单原子）。则 `a_1>0`，从而"单态界" `a_1\ge\lambda` 对**某个** `\lambda>0` 成立。

**证明.** `a_1=\langle e_1,J_1e_1\rangle`，`e_1` 是单位向量、`J_1\succeq0` 且 `e_1` 不是 `J_1` 的零向量（`\|e_1\|=1`）⇒ `a_1\ge0`。若 `a_1=0` 则 `J_1e_1=0`（因 `J_1\succeq0` 且 `\langle e_1,J_1e_1\rangle=0`），于是 `J` 在 `\mathrm{span}\{e_0,e_1\}` 上的矩阵是 `\begin{pmatrix}a_0&b_0\\ b_0&a_1\end{pmatrix}` 且 `J_1e_1=0` 迫使 `\langle e_1,Je_1\rangle=0`、`\|J^{1/2}e_1\|=0` ⇒ `Je_1=0` ⇒ `b_0=0`，矛盾。∎

**⇒ 任何"有正方差"的理论（自由无质量场、`M6`、`2D YM`、单 plaquette）都满足 Stage 1。** 因为 `a_1` 是**一个**态的 Rayleigh 商，它不可能"检测到隙"；`\lambda\le a_1` 只是 `(1.2)` 的上界，不是 C-2 的证据。

**⇒ 更正 `C2R-5` §5 的隐含读法**：两段式里 **Stage 1 只是必要条件的计算**（`\lambda` 的天花板 + `(2.1)` 的判据）；**判定力全部在 Stage 2**。

---

## §4 `[U]` Stage 2：提升步的确切位置与三条允许结构的实际产出

**目标**：对某个 `\lambda\in(0,a_1]` 证 `(I_\lambda)`，即 `J_1=P_{\ge1}JP_{\ge1}\succeq\lambda`。

**引理 4.1（`[T]`，交错给的必要条件）.** `(I_\lambda)` ⟹ `t_2\ge\lambda`（**至多一个耦合能级低于 `\lambda`**）。
**证明.** `J_1` 是余一维压缩，Cauchy 交错 `t_1\le\mu_1\le t_2`，`\mu_1=\delta_1`。`\delta_1\ge\lambda` 且 `\delta_1\le t_2` ⇒ `t_2\ge\lambda`。∎

**注 4.2（反向不成立）.** `t_2\ge\lambda` 只给 `\mu_1\in[t_1,t_2]`，**不能**推出 `\mu_1\ge\lambda`。所以"至多一个低能级"是 `(I_\lambda)` 的**必要非充分**条件；`(I_\lambda)` 本身仍是 `\delta_1\ge\lambda`。**⇒ 计数化不是等价重写，Stage 2 的难度没有被这一步降下来。**

**三条允许结构各自能给出什么（逐条，`[T]` 层面）**：
1. **`K` 的乘积核谱**（`T=M_fKM_f`，`K` = 空间 plaquette 上单核之积、Peter–Weyl 系数 `\ge0`）：给 `T\succeq0`、`\|T\|\le1`、`\mathrm{supp}\,\hat\nu\subseteq[0,1]`，以及 `J` 的正性（`a_n\in[0,1]`、`b_n\le\frac12`）。**给不出** `\mu_1` 的下界——它只约束"每个系数在区间内"，不约束"谱不靠近 0"（Gershgorin 在此是空的：需要 `a_n\ge\lambda+b_{n-1}+b_n`，而 `a_n\le1`、`b\ge0`）。
2. **时间反演/反射交换**：**此路作废**（`docs/C2R-7-GAP-TWO-SECTORS.md` 定理 1.1/1.2）。反线性 `\Theta` 只给实结构（反线性算符无本征分解）；任何**酉** `\eta` 若满足 `\eta\varphi=\varphi` 则 `T^n\varphi\in\mathcal K_+` ⇒ `\mathcal K\subseteq\mathcal K_+`（**没有 `-` 扇区**）。**⇒ 不存在两宇称扇区，「合计至多两个、少一格」的诊断随之作废**（按 `docs/AUDIT-C2-r33.md` §17 的 V-C6-2 更正）。
3. **`J_1` 压缩窗口** `\mathrm{spec}(J_1)\subset[t_1,t_2]`：只给窗口（上界 `t_2`、下界 `t_1`），**不含下界信息**（`t_1` 正是要证的）。

**还差的那一步（写死）**：
$$\boxed{\ \textbf{(Gap)}:\quad \exists\lambda(\beta)>0\ \forall L:\ \langle\psi,(h-\lambda)\psi\rangle\ge0\ \ \forall\psi\in\varphi^\perp\cap\mathcal K\ }$$
——即 `(I_\lambda)` **本身**（**没有**扇区化；见 `docs/C2R-7-GAP-TWO-SECTORS.md` §1–§2：任何固定 `\varphi` 的（反）酉对称都不分裂 Krylov 空间）。三条允许结构全部用尽：乘积核谱只给系数区间（Gershgorin 空）、对称性被 V-C6-2 封死、压缩窗口只给夹逼。**本轮到此为止，`(I_\lambda)` 未证。**

---

## §5 四模型试金石（`CLAUDE.md` §1.1）

| 模型 | 真隙 | Stage 1（`a_1\ge\lambda`） | Stage 2（`(I_\lambda)`/`(Gap)`） | 判 |
|---|---|---|---|---|
| 自由无质量场 | `0` | **成立**（`b_0^2>0`、三阶矩有限 ⇒ 定理 3.1） | **失败**（`\mathrm{supp}\,\hat\nu\ni0` 连续 ⇒ `\mu_1=0`） | Stage 1 假阳性、Stage 2 正确 ✓ |
| `M6`（谐振子⊗自由模） | `0` | **成立**（同上） | **失败**（自由模给连续谱到 0） | 同上 ✓ |
| 紧 `U(1)` 4D（Coulomb） | `0`（`[C]`） | **成立** | **失败** | 同上 ✓ |
| `2D YM` | `>0`（每 `\beta`；`[C]`） | 成立 | 应成立（`[C]`） | 正确 ✓ |
| 单 plaquette | `>0`（每 `\beta`） | 成立 | 成立（有限原子，两原子时取等） | 正确 ✓ |

**⇒ 酸测结论：Stage 1 在三个"真隙为 0"的模型上全部通过 ⇒ 它是假阳性发生器；只有 Stage 2 有判别力。** 这与 `C2R-5` §6 第 5 条（四模型上必须失败）一致：**该要求是对 Stage 2 提的，不是对 Stage 1 提的**；`C2R-5` §5 把两段并列时未区分，本文件更正。

---

## §6 状态、数值规格与依赖声明

| 件 | 判 |
|---|---|
| `a_1` 的显式式 `(1.1)`（只用 `K(0..3)`） | **`[T]`**（§1；B7 自检精确） |
| `\delta_1\le a_1` 与 `\lambda\le a_1`（`(1.2)`） | **`[T]`**（§1 定理 1.2） |
| 新必要条件 `b_0^2<a_0a_1`（`(2.1)`，不需谱） | **`[T]`**（§2） |
| Stage 1 非判别器（`a_1>0` ⟸ `b_0^2>0`） | **`[T]`**（§3） |
| 交错必要条件 `t_2\ge\lambda` 与反向不成立 | **`[T]`**（§4 引理 4.1、注 4.2） |
| `(Gap)` = `(I_\lambda)`（**无**扇区化，V-C6-2 更正后） | **`[U]`**（§4，唯一缺口） |
| **C-2 全 `\beta`** | **`[U]`**（未变） |

**数值规格（交 `辅助证明bot1`；本文件不跑作业）**：
- 量：`K(0),K(1),K(2),K(3)`；导出 `a_0=1-K(1)/K(0)`、`b_0^2=(K(0)-2K(1)+K(2))/K(0)-a_0^2`、`a_1` 按 `(1.1)` 用 `m_1,m_2,m_3`。
- 判据：`b_0^2<a_0a_1`（`(2.1)`）。**失败 ⇒ `(E*)` 在该 `(\beta,L)` 上死**（比 `(N1)(N2)` 更便宜：不需要 `\lambda_1`）。
- 另报 `\lambda` 的天花板 `a_1` 与 `b_0^2/(a_0a_1)` 的 `L`-依赖。
- 网格：`\beta\in\{0.3,0.8,1.5,2.5,4.0\}`，`L=2,3`；`AGENTS.md` §7/§7.5/§7.7（`EST PEAK`、`mem_guard -MaxMB 2048 -TimeoutSec 240`、四维闸门四项）。

**依赖声明**：
- `(1.1)` 的 `m_k` 与 `C2R-2` §2 同源；`a_0,b_0^2` 与 `C2R-2` 推论 3.3 同源；`(E*)\iff b_0^2<a_0\delta_1` 与 `\rho_*` 以 `docs/C2R-R2-TAIL-STURM-BRIDGE.md` 为准。
- 本文件**不**使用矩型输入作隙的来源；`(2.1)` 是**必要条件**（限制判据射程），`a_1` 是数据。
- 与 `docs/C2D-2-F2-QUANTIFIER-AND-A2-POSITIONING.md`：`a_1` 含 `K(3)`，`\det` 不给这个量 ⇒ A2 不能核 `a_1`；但 `a_0` 系数可由 A2 的零点侧核（`E_1,E_2`）。
- 未改他人文件；本轮无数值作业。
