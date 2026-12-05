# 构造性场论 · C3B-UM-I-III-r2：`(UM-i)` 第一条可核不等式 + **G610 量词纪律**

> goal `YM-4D-SU2-C-CHAIN`（组 "YM-4D-SU(2) 攻关" 总目标；无数字 goal-id）· 第 5 轮（C-3b 第 4 轮）· 2026-11-29
> 状态: **[T]**（§2.2 自由场良定义界、§3.2 自由场 `n` 阶矩、§4.2 条件 RP 传递、§2.3 二次下界）+ **[C]**（`Z₃` 一圈归一）+ **[U]**（相互作用 `(UM-i/ii/iii)`）
> 前置: `C3B-UM-I-III-FIRST-INEQUALITIES.md`（r1，§2–§4）、`C3B-U1-U2-BETA-AND-UM.md` §1–§2、`C3B-R1-CONTINUUM-LIMIT-REDUCTION.md` §2、`AUDIT-C3B-INTERFACE.md` §6/§7（G610）、`CF404-C3-C4-FULL-CHAIN.md` §1/§3/§5
> 定位: 按 **G610** 把 C-3b 的最终靶句量词与 `(U2)` 对齐；给 `(UM-i)` 的第一条可核不等式。**不升 C-3b、不声称 `(UM)`。**

---

## §0 三句

**`[T]` ① G610 量词已对齐。** 最终 C-3b 靶句（轨迹形，与 `(U2)` 同量词）写成
$$\exists c>0\ \exists a_0>0\ \exists L(\cdot):\ \forall a\le a_0\ \forall L\ge L(a):\quad m_L(\beta(a))\ \ge\ c\cdot a(\beta(a))\ \big(=c\,a\big),$$
`L(a)` **显式**（取 `L(a):=\lceil1/a\rceil`，物理体积 `\asymp1`，`L(a)→∞`）。**不**与 `∀\beta\forall L` 形混写（§1.2）。

**`[T]` ② `(UM-i)` 第一条可核不等式（自由场良定义界）。** 对自由 Gaussian 场 `Φ_a`（协方差 `(-\Delta_a)^{-1}`），
$$\mathbb E_{\rm free}\big[|\Phi_a(f)|^2\big]=\sum_k\frac{|\hat f(k)|^2}{\hat k^2}\ \le\ C\,\|f\|_{H^{-1}}^2\qquad\forall a\le a_0,$$
即 `f\mapsto\Phi_a(f)` 是 `H^{-1}\to L^2(\Omega)` 的有界映射——**这是"`\Phi_a` 是 `S'`-值随机变量"的第一条可核不等式**。相互作用版 = `(GD)` 的 `n=2` 情形，`[U]`。

**`[T]` ③ 另两条第一可核（详见 `C3B-UM-I-III-FIRST-INEQUALITIES.md` r1）。** `(UM-ii)`：自由场 `p_n=p>1`、`C_n=(C_p)^n n^{n/2}`；`(UM-iii)`：格点 RP + 弱极限 ⇒ 条件 RP 传递。两者的相互作用版仍 `[U]`（§3.3 的 `(GD)` 与 §4.2 的 OS 成员性）。

---

## §1 G610 量词纪律（新硬约束）

### 1.1 靶句（轨迹形，本文件采用）

**`[T]`** 设 `β(a)` 为 `C3B-U1-U2-BETA-AND-UM.md` §1 的 U1（`β=L/\gamma_*+(q/\gamma_*)\ln L-(q/\gamma_*)\ln\gamma_*+O(\ln L/L)`，`L=\ln(1/(a\Lambda))`），`L(a):=\lceil1/a\rceil`。C-3b 的最终句写成：
$$\boxed{\ \exists c>0\ \exists a_0>0\ \exists L(\cdot):\quad \forall a\in(0,a_0]\ \forall L\ge L(a):\quad m_L(\beta(a))\ \ge\ c\,a\ }$$
`c`、`a_0` 与 `a,\beta,L` 无关；`L(a)` 在句中**显式**；次序 `\lim_{a\to0}\lim_{L\to\infty}`（`INDEX-CANONICAL.md` §8.2 R11）。

### 1.2 与 `∀β∀L` 形的关系（不得混写）

**`[T]`** 强形 `\exists c\,\exists\beta_0\,\forall\beta\ge\beta_0\,\forall L: m_L(\beta)\ge c\,a(\beta)` **蕴含**本文的轨迹形（取 `\beta=\beta(a)`、`L\ge L(a)`）；**反之不成立**（需要 `m_L` 关于 `\beta` 的单调性/更强一致界，本库未证）。**⇒ 本文件只声称轨迹形；若装配最终要强形，需另证单调性，不能把本文的证明句直接写成 `∀\beta`。**

### 1.3 `(UM)` 的量词（与靶句同形）

**`[U]`**
$$\forall n\ge1\ \exists p_n\ge0\ \exists C_n<\infty:\quad \forall a\le a_0\ \forall L\ge L(a),\quad \mathbb E_{\mu_{\beta(a),L}}\big[\|\Phi_a\|_{H^{-p_n}_{\rm loc}}^n\big]\ \le\ C_n .$$
`p_n,C_n` 与 `a,\beta,L` 无关（`p_n=p`、`C_n=(C_p)^n n^{n/2}` 见 §3.2）；**`L(a)` 与靶句同一个**——这是 G610 要求的"同量词"。**范数必须是局部的 `H^{-p}_{\rm loc}`（V-C3B-5）：全局范数 `\mathbb E\|\Phi_a\|^2_{H^{-p}}\approx cL^{2p+2}` 随 `L` 发散，不能用于一致矩界。**

---

## §2 (UM-i)：构造、`Z₃` 归一、OS 相容

### 2.1 构造（三条候选，工作构造选规范不变的场强）

| 候选 | 定义 | 判 |
|---|---|---|
| (A) 对数链场 | `Σ a⁴⟨f,(ag)^{-1}\log U⟩`（固定规范） | `[C]`：最轻，但需规范固定 |
| (B) 涂抹场强 | `Z_3(a)^{-1/2}a^{2}\,\epsilon\text{-smear}\,F_{\mu\nu}` | `[C]`：规范不变，接 C-4a |
| (C) 规范不变链框架 | 以 Wilson 线连接的 `\log` 平行移动 | `[U]`：最重，OS 最友好 |

**`[C]`** `(UM-i)` 的工作构造取 (B)（规范不变、与 OS 代数相容性最好）；(A) 只在 §2.2 的自由场计算中作标定。

### 2.2 第一条可核不等式（`[T]`，自由场精确计算）

**`[T]` 命题（良定义界）.** 取自由 Gaussian 场 `Φ_a`（协方差 `(-\Delta_a)^{-1}`、零模投影、局部 `H^{-p}` 范数，`p>1`）。则对一切 `f\in C_c^\infty`、`a\le a_0`：
$$\mathbb E\big[|\Phi_a(f)|^2\big]=\sum_{k}\frac{|\hat f(k)|^2}{\hat k^2}\ \le\ \frac{1}{c_0}\int\frac{|\hat f(k)|^2}{k^2}\,dk\ \le\ C\,\|f\|_{H^{-1}}^2 .$$

**证明.** 格点 Laplacian 符号满足 `\hat k^2\ge c_0 k^2`（`k\to0` 时 `\hat k^2=k^2+O(k^4)`；`k\sim\pi/a` 时 `\hat k^2\sim4d/a^2\ge c_0k^2`）。故逐模比较；`\int|f̂|^2/k^2=\|f\|^2_{H^{-1}}`。`\blacksquare`

**`[T]` 推论（`(UM-i)` 的"第一条"）**：`\Phi_a` 是 `H^{-1}\to L^2(\Omega)` 的有界线性映射 ⇒ 对每个 `f`，`\Phi_a(f)` 是良定义随机变量 ⇒ `\Phi_a` 是 `S'`-值随机变量（取可数稠密 `\{f_j\}` + 对角线）。**这是 `(UM-i)` 的第一条可核不等式；相互作用版把它升级为 `(GD)` 的 `n=2`，仍 `[U]`。**

### 2.3 `Z₃` 归一（`[C]`）与二次下界（`[T]`）

**`[C]` `Z₃` 的定义**：要求自由场匹配——对 `\mathrm{supp}f\cap\mathrm{supp}g=\varnothing`、`|x-y|\ge\delta>0`，
$$\big|\langle\Phi_a(f)\Phi_a(g)\rangle-\langle\Phi_a^{\rm free}(f)\Phi_a^{\rm free}(g)\rangle\big|\ \le\ C_\delta\,a\,\|f\|\,\|g\| .$$
`Z_3(a)` 是该匹配中唯一的乘性常数；一圈值 `Z_3=1+O(g^2)` 属微扰输入 `[C]`，本文件不用它作 `[T]`。

**`[T]` 二次下界（r1 §2.2 重述）**：`U=e^{i\theta n\cdot\sigma}`、`\theta\in[0,\pi]` ⇒ `1-\frac12\mathrm{tr}U=2\sin^2(\theta/2)\ge(2/\pi^2)\theta^2`；故 `\beta S\ge(2\beta/\pi^2)\sum_P|\log U_P|^2`。这是 `(GD)` 的逐点起点，**但 plaquette→链变量的反解未做（§3.3）**。

### 2.4 OS 相容（`[U]`，唯一未证点）

**`[U]`** 需证 `\Phi_a(f)` 属于格点 OS 代数（由 `T=M_fKM_f` 的反射分解生成），即 `\langle\Theta F\cdot F\rangle_{\mu}\ge0` 对 `F` 取 `\Phi_a(f)` 的多项式成立。构造 (B)/(C) 是规范不变的、**推测**满足；未证。**⇒ `(UM-i)` 的唯一 `[U]` 点就是这一条。**

---

## §3 (UM-ii)：矩界

### 3.1 目标

**`[U]`** §1.3 的 `\forall n` 矩界，范数为**局部** `H^{-p_n}_{\rm loc}`（**V-C3B-5**：全局范数 `\mathbb E\|\Phi_a\|^2_{H^{-p}}\approx cL^{2p+2}` 随 `L` 发散，不能用于一致矩界；§2.2 已写"局部"，此处补齐）。

### 3.2 自由场基准（`[T]`，r1 §3.2）

**`[T]`** 对自由 Gaussian 场、任意 `p>1`：`\sup_{a\le a_0}\mathbb E[\|\Phi_a\|^n_{H^{-p}_{\rm loc}}]\le(C_p)^n n^{n/2}`。**⇒ `p_n=p`（与 `n` 无关）、`C_n=(C_p)^n n^{n/2}`**——`n`-依赖在此定死；范数为局部（V-C3B-5）。

### 3.3 相互作用：`(GD)`（`[U]`）

**`[U]`** `(GD)`：`\mathbb E_{\mu_{\beta(a),L}}[e^{\Phi_a(f)}]\le e^{C\|f\|^2_{H^{-1}}}`，`C` 与 `a,\beta,L` 无关。**`[C]`** `(GD)\Rightarrow(UM-ii)`（Laplace/Chebyshev，`p_n=p`）。**缺的是 §2.3 的 plaquette→链变量反解（逆 curl + 大场截断），未证。**

---

## §4 (UM-iii)：极限 OS 正性

### 4.1 已有 `[T]`

格点 RP `T=M_fKM_f\succeq0`（C-1）；弱极限保持 RP（`\langle\Theta F\cdot F\rangle` 连续）。

### 4.2 条件命题（`[T]`）与未证点（`[U]`）

**`[T]`** 若 `S_n^{(a)}` 沿 `a_k\to0` 逐点收敛且 `\Phi_a` 属 OS 代数，则极限满足 OS1。**`[U]`** `\Phi_a` 属 OS 代数 = §2.4 的 `(UM-i-c)`。**⇒ `(UM-iii)` 归结为 `(UM-i)`。**

---

## §5 对 7 项复核清单的逐条证据（`AUDIT-C3B-INTERFACE.md`）

| # | 清单项 | 本文件的证据 | 判 |
|---|---|---|---|
| 1 | 靶形逐字 + 量词 | §1.1 的轨迹形 `\exists c\exists a_0\exists L(\cdot)\forall a\le a_0\forall L\ge L(a)`；`(UM)` 同量词（§1.3）；**未混写 `∀β`**（§1.2） | **`[T]`**（句法） |
| 2 | 靶点 `(γ_*,−q)`，不用「指数 `<2.6917`」 | §1.1 用 `m_L\ge c\,a`，`a=\Lambda^{-1}e^{-\gamma_*\beta}\beta^{q}`；全文无「`<2.6917`」判据 | **`[T]`** |
| 3 | `β(a)` 显式、不含隙量 | 引 `C3B-U1-U2` §1：`\beta=L/\gamma_*+(q/\gamma_*)\ln L-(q/\gamma_*)\ln\gamma_*+O(\ln L/L)`；无 `m_L,t_1,\lambda_2` | **`[T]`** |
| 4 | 量词/常数不依赖 `a` | §1.3：`p_n,C_n` 与 `a,\beta,L` 无关；`L(a)=\lceil1/a\rceil` 显式 | **`[T]`**（句法）；`[U]`（矩界本身） |
| 5 | 无循环 | C-2 只以 `(C-2)_{\rm rate}` 形式进入（I1）；本文不用 `(C-2*)` 推 `(UM)`；不假设 `(UM)` | **`[T]`** |
| 6 | A 先于 B | `CF426-TOTAL-ACCOUNT.md` §2(B) 逐字；本文不反向 | **`[T]`** |
| 7 | 装配级 | C-3b 仍 `[U]`；本文只交 `(UM-i)` 第一条不等式与量词纪律，不升环 | **`[T]`**（不升格） |

**`[T]` I5 合规**：本文不用 `e^{24\beta}`、区域/单点条件 Poincaré、矩型/求和规则、FKG/Chebyshev 作输入；**I2**：不借 C-2 的估计；**I3**：`β(a)` 不含隙量；**I1**：C-2 只以 rate 进入。

---

## §6 下一步具体要证的式子（逐条）

1. **`(UM-i)/(UM-iii)` 的未证点（同一条）**：证
$$\big\langle\Theta\,\Phi_a(f)\,\Phi_a(f)\big\rangle_{\mu_{\beta(a),L}}\ \ge\ 0\qquad\forall f,\ \forall a\le a_0,\ \forall L\ge L(a),$$
其中 `\Phi_a` 取 §2.1 的候选 (B)（规范不变）。**这一条同时关闭 `(UM-i-c)` 与 `(UM-iii)`。**
2. **`(UM-ii)` 的未证点**：证
$$\mathbb E_{\mu_{\beta(a),L}}\big[e^{\Phi_a(f)}\big]\ \le\ \exp\big(C\|f\|^2_{H^{-1}}\big)\qquad\forall f,\ a\le a_0,\ L\ge L(a),$$
`C` 与 `a,\beta,L` 无关。**由它 + §3.2 的自由场矩等价得 `p_n=p`、`C_n=(C_p)^n n^{n/2}`。**
3. **`Z₃` 的可核归一**：证 §2.3 的匹配不等式（`O(a)` 误差、分离支撑）。
4. **`(U3)` 非平凡性**（另一名成员）：证 `\exists C\ \forall a\le a_0\ \forall L\ge L(a): m_L(\beta(a))\le C\,a`。

---

## §7 检索 / 工具记录（`AGENTS.md §1`）

| # | 工具 | 目标 / 检索式 | 状态 | 结果 |
|---|---|---|---|---|
| 1 | read | `docs/C3B-UM-I-III-FIRST-INEQUALITIES.md` | **OK** | 156 行全读（r1 的 §2–§4：二次下界、自由场基准、RP 传递） |
| 2 | read | `docs/C3B-U1-U2-BETA-AND-UM.md` | **OK** | 158 行全读（U1、`(UM)` 规格、`(NT)`） |
| 3 | read | `docs/C3B-R1-CONTINUUM-LIMIT-REDUCTION.md` | **OK** | 前 70 行（B2-R、`(UM)`、极限次序） |
| 4 | read | `docs/AUDIT-C3B-INTERFACE.md` | **OK** | §6/§7（G610 量词纪律、7 项清单） |
| 5 | read | `docs/CF404-C3-C4-FULL-CHAIN.md` | **OK** | 133 行全读；§1 C-1、§3 弱极限 RP、§5 C-4b |
| 6 | read | `docs/INDEX-CANONICAL.md` | **OK** | §1–§13（截 830 行）；§8.2 R11 |
| 7 | glob | `docs/C3B-*.md` | **OK** | 命中 **7**（`C3B-R1`、`C3B-GAMMA24-LEDGER`、`C3B-EXPPOINT`、`C3B-B2`、`C3B-U1-U2`、`C3B-UM-I-III-FIRST-INEQUALITIES`、本文件） |
| 8 | 撤回台账 | `INDEX-CANONICAL.md` §3（#9/#13/#26/#27）、§8.2（R11）、§13（#1）逐条 | **OK** | **0** 条与本文件的良定义界/RP/量词陈述冲突 |

**`TOOL-FAIL`：0。** 本文件**无数值作业**（纯解析；未调用 辅助证明bot1）。**未改他人文件。**

---

## §8 一句话

**`[T]`**：G610 靶句（轨迹形、同量词）；`(UM-i)` 的自由场良定义界 `E|\Phi_a(f)|^2\le C\|f\|^2_{H^{-1}}`；自由场 `n` 阶矩（`p_n=p>1`、`C_n=(C_p)^n n^{n/2}`）；条件 RP 传递。**`[C]`**：`Z₃` 归一。**`[U]`**：`(GD)`、OS 成员性、`(NT)`、C-4b。**C-3b 仍 `[U]`。**
