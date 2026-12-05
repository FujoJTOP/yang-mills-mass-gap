# 构造性场论 · C2R-10：**乘积核能给出什么** —— 尾 Sturm 的截面只是否证器

> goal `goal-77d839a8` · C2R 第 10 轮 · 2026-11-29
> 状态: **`[T]`**（§1–§2：乘积结构的可用结论、小 `n` 精确式与矩计数）+ **`[U]`**（§3–§4：尾 Sturm 本身；本文件**不宣称**任何 `[T]` 的 C-2）
> 前置: `docs/C2R-6-TWO-STAGE-ATTACK.md`（`a_1` 的显式式）、`docs/C2R-8-ATTACK-I-LAMBDA.md` §2（有限数据不可能）、`docs/C2R-R2-TAIL-STURM-BRIDGE.md`（尾 Sturm 与二次型恒等式）、`docs/C2R-5-INPUT-SPEC.md` §5、`CF393`/`CF426-TOTAL-ACCOUNT.md`（`T\succeq0` 与 Peter–Weyl 正性）、`CF425-MONOTONICITY-FAILS.md`、`CF430` §1
> 若本文件推翻了某结论：**更正** `docs/C2R-5-INPUT-SPEC.md` §5(i) 与 `docs/C2R-9-POLCHINSKI-SCOPING.md` §2 里「`K` 的**谱结构**」这一读法——乘积核给的是**正性**，**不是**谱（§1.2 说明为什么 `K` 不是张量积）。

---

## §0 三句话

1. **乘积结构只能给正性**（`[T]`，§1）：`K` 的核在积分内逐点相乘，但相邻空间 plaquette 在**链变量上重叠** ⇒ `K` **不是**张量积、谱**不显式**。**本文只用** `K\succeq0`（Peter–Weyl `c_r(\beta)\ge0`）、`T=M_fKM_f\succeq0`、`\|T\|\le1`、`T` **保正**（Perron–Frobenius ⇒ `\lambda_0=1` 单重）这一组。**这一组不穷尽**（V-C10-1）：`T` 的核其实是**严格正核**（每个 Boltzmann 因子 `>0`，故 `T(x,y)>0` a.e.），另有**光滑性 / `\beta`-解析性 / 迹类 / 平移与反射不变**。本文只用前者，故结论强度只到「经这一组未找到桥」；更全的结构未用。
2. **小 `n` 精确式**（`[T]`，§2）：`a_0,b_0^2,a_1,b_1^2` 用 `K(0..4)` 显式写出；一般地 `a_n` 需 `m_{2n+1}`、`b_n` 需 `m_{2n+2}` ⇒ 尾 Sturm 的第 `n` 条需 `K(0..2n+2)`。
3. **截面只是否证器**（`[T]`，§3）：截面 `n\le N` 成立 ⇒ 有限截面的底 `t_1^{(N+2)}\ge\lambda`，而 `t_1^{(N)}\downarrow t_1$` ⇒ 这**不给** `t_1$` 的**下界**（V-C10-2 更正：截面成立**不**推出 `t_1\le t_1^{(N+2)}`，后者是谱包含的一般事实）；由 `docs/C2R-8-ATTACK-I-LAMBDA.md` 定理 2.1，**任何固定 `N` 的截面都不能升级为证明**。**⇒ 经「正性 + PF + 收缩」这一组，本文未找到通向尾 Sturm 的桥；要把结论升为「乘积核结构不可能给出它」，须先补注 1.3 使其覆盖严格正核（§1.2 末，开放）。**

---

## §1 `[T]` 乘积结构到底给了什么

### §1.1 给了的

`T=M_fKM_f`，`K` 的积分核是**单 plaquette Boltzmann 因子在积分内的逐点乘积**、每个因子的 Peter–Weyl 系数 `c_r(\beta)\ge0`（`CF393`/`CF426` 的 `T\succeq0` 来源）。由此得到：

- `K\succeq0`、`M_f\ge0` ⇒ `T\succeq0`；`\|T\|\le1`；`\mathrm{supp}\,\hat\nu\subseteq[0,1]` ⇒ `a_n\in[0,1]$、`b_n\le\frac12$。
- `T` **保正**（`f\ge0\Rightarrow Tf\ge0`）+ `T\Omega=\Omega`、`\Omega>0` ⇒ Perron–Frobenius：`\lambda_0=1` 单重、`\Omega` 可取严格正。**这已经是 `CF430` §1 的归一化**，不含 `\lambda_1` 的信息。

### §1.2 **没给**的：`K` 不是张量积

$$\boxed{\ \textbf{[T]}\quad K\ \text{的谱不是乘积、不显式}\ }$$
理由：单 plaquette 因子作用在**共享的链变量**上（相邻 plaquette 交于一条链），因此 `K` 是多个**重叠**局部算子的复合，**不是** `\bigotimes_P K_P`。把 `K` 当张量积会踩 `INDEX-CANONICAL.md` §13 #1 的 `K_{\rm overlap}` 截断同类错误（那边错在把重叠算子的核当逐点乘积求谱）。**⇒ 任何"用 `K` 的谱算 `\lambda_1`"的路线在此不成立。**

**注 1.3（保正性为什么不约束 Jacobi 系数）.** 对**任意**满足 `a_n\in[0,1]$、`b_n\in(0,\frac12]$ 的 Jacobi 序列，取 `\mathcal H=L^2(\hat\nu)`、`T=` 乘 `(1-t)`、`\varphi=\mathbf 1$：`T` 保正、`T\succeq0$、`\|T\|\le1$，且该通道的 Jacobi 数据正是给序列。**⇒ 保正性 + 正性 + 收缩性**这一组性质**不排除任何合法 Jacobi 序列**；乘积结构的具体内容只能通过**完整算子**（而非 `\hat\nu`）起作用，而尾 Sturm 是 `\hat\nu` 的性质。

> **注 1.3′（V-C10-1 的范围限制）.** 上述乘子算子「乘 `(1-t)`」的核是**对角（`\delta`）核**，**不是严格正核** ⇒ 注 1.3 只证明「正性 + PF + 收缩」这四条**不排除**任何合法 Jacobi 序列，**没有**覆盖严格正核/光滑核/迹类/平移不变这些更强结构。**把它们也纳入并给出同型反例是开放的**；在补上之前，本文件不得把结论写成「乘积核结构不可能」。


---

## §2 `[T]` 小 `n` 精确式与矩计数

记 `m_k=\sum_{j=0}^k\binom kj(-1)^jK(j)`（承 `C2R-2` §2；`K(0)` 一律取链条量 `K_{\rm zm}`，`AUDIT-C2-r33.md` §18 裁定）：
$$m_0=K_0,\quad m_1=K_0-K_1,\quad m_2=K_0-2K_1+K_2,\quad m_3=K_0-3K_1+3K_2-K_3,\quad m_4=K_0-4K_1+6K_2-4K_3+K_4 .$$

**定理 2.1（`[T]`，前四级）.** 令 `u=h-a_0$、`a_0=m_1/m_0$、`b_0^2=m_2/m_0-a_0^2$。则
$$a_1=\frac{m_3-2a_0m_2+a_0^2m_1}{m_2-a_0^2m_0}\qquad(\text{承 }C2R\text{-}6\ \S1),$$
$$b_1^2=\frac{\langle\varphi,u^4\varphi\rangle-2(a_1-a_0)\langle\varphi,u^3\varphi\rangle+(a_1-a_0)^2\,b_0^2m_0}{b_0^2\,m_0},$$
其中
$$\langle\varphi,u^3\varphi\rangle=m_3-3a_0m_2+3a_0^2m_1-a_0^3m_0,$$
$$\langle\varphi,u^4\varphi\rangle=m_4-4a_0m_3+6a_0^2m_2-4a_0^3m_1+a_0^4m_0 .$$
**证明.** `e_1=u\varphi/\|u\varphi\|`、`\|u\varphi\|^2=b_0^2m_0`；`b_1^2=\|(h-a_1)e_1\|^2=\langle u\varphi,(u-(a_1-a_0))^2u\varphi\rangle/\|u\varphi\|^2$，展开 `(u-c)^2=u^2-2cu+c^2$（`c=a_1-a_0$）并逐项取 `\langle\varphi,\cdot\varphi\rangle$。∎

**推论 2.2（`[T]`，矩计数）.** `a_n` 只依赖 `m_{2n+1}$、`b_n` 只依赖 `m_{2n+2}$；故**尾 Sturm 的第 `n` 条** `a_n-b_n-b_{n+1}\ge\lambda$ 需要 `K(0),\ldots,K(2n+2)$；**前 `N` 条**需要 `K(0),\ldots,K(2N+2)$。

**推论 2.3（`[T]`，AUDIT §18 的 V-C8 与之相符）.** `b_1^2` 含 `m_4$ ⇒ 需 `K(0..4)`（`C2R-8` 注 3.3 已按此更正 `K(0..5)\to K(0..4)`）。

---

## §3 `[T]` 截面为什么只是否证器

尾 Sturm `a_n-b_n-b_{n+1}\ge\lambda\ (\forall n\ge1)$ 经二次型恒等式等价于 `J_1\succeq\lambda$（`C2R-R2` 引理 3.1）。只验证 `n\le N$ 时，得到的是**有限截面**
$$P_{N+2}\,J\,P_{N+2}\ \succeq\ \lambda\,P_{N+2}\qquad\Longleftrightarrow\qquad t_1^{(N+2)}\ \ge\ \lambda .$$
而有限截面的最小特征值**单调下降**到 `t_1$：`t_1^{(1)}\ge t_1^{(2)}\ge\cdots\ge t_1$。**但截面成立并不推出 `t_1\le t_1^{(N+2)}$**（后者是谱包含的一般事实，与截面成立无关）——正确表述（V-C10-2）：**截面成立时，对 `t_1` 无下界**；截面**失败**时仍有否证力（见下框）。

$$\boxed{\ \textbf{[T]}\quad\text{截面失败}\ (t_1^{(N+2)}<\lambda)\ \Longrightarrow\ t_1<\lambda\ (\text{否证});\qquad \text{截面成立}\ \not\Longrightarrow\ t_1\ge\lambda\ }$$

**再用 `docs/C2R-8-ATTACK-I-LAMBDA.md` 定理 2.1**：对每个固定 `N$，存在与 `\hat\nu` 共享 `K(0..2N+2)` 的测度、其 `t_1=0$。**⇒ 截面检验在任何固定 `N` 上都不可能是证明；`N$ 与 `L,\beta$ 的关系也无法"选得够大"——唯一有用的极限是 `N\to\infty`，即原问题。**

---

## §4 `[U]` 剩下的那一条不等式（与 `C2R-5`/`C2R-8` 一致）

$$\boxed{\ \textbf{(T}_\lambda)\quad \forall\beta\ \exists\lambda(\beta)>0\ \forall L:\quad a_n-b_n-b_{n+1}\ \ge\ \lambda(\beta)\quad \forall n\ge1\ }$$
等价三形式（`C2R-5` §1）：`J_1\succeq\lambda$（或 `(I_\lambda)$：`\langle\psi,(h-\lambda)\psi\rangle\ge0\ \forall\psi\in\varphi^\perp\cap\mathcal K$）。

**乘积核路线给不出它的原因（本文的结论）**：乘积结构是 `T` 在**全空间**的正面性质（正性、保正、收缩），而 `(T_\lambda)$ 是 `\hat\nu$（**一个通道**）的谱性质；两者之间没有已证的桥（§1.2、注 1.3）。要证 `(T_\lambda)$，需要的仍是 `C2R-5` §3 的三条：非矩型、非条件局部、一步余一维非微扰。

---

## §5 状态与依赖声明

| 件 | 判 |
|---|---|
| `K` 只给正性、不是张量积、谱不显式 | **`[T]`**（§1；含 `INDEX-CANONICAL` §13 #1 型陷阱的避让） |
| 保正性/正性/收缩不排除任何合法 Jacobi 序列 | **`[T]`**（注 1.3） |
| `a_0,b_0^2,a_1,b_1^2` 的显式式（`K(0..4)`） | **`[T]`**（§2） |
| 矩计数：`a_n$←`m_{2n+1}$、`b_n$←`m_{2n+2}$ | **`[T]`**（推论 2.2） |
| 截面 ⇒ 只是否证器（`t_1^{(N)}\downarrow t_1$） | **`[T]`**（§3） |
| **`(T_\lambda)$/`(I_\lambda)$ 的 `L`-一致版** | **`[U]`**（§4，唯一缺口） |
| **C-2 全 `\beta`** | **`[U]`**（未变；链装师核过前不得升 `[T]`） |

**依赖声明**：
- 本文件**不**产生 `[T]` 的 C-2；§1–§3 是结构事实与精确式，用途是（a）否证器、（b）阻止"用 `K` 的谱"这条误路。
- `K(0)` 一律取 `K_{\rm zm}=\sum_y\mathrm{Cov}`（`AUDIT-C2-r33.md` §18 的 C-K0-1）；`\mathrm{Var}(q_P)` 是不同量。
- **更正登记（不改他人文件）**：`docs/C2R-5-INPUT-SPEC.md` §5(i) 与 `docs/C2R-9-POLCHINSKI-SCOPING.md` §2 的「`K` 的**谱**结构」按 §1.2 改为「`K` 的**正性**；谱不显式」；已在 `FORK-COORDINATION.md` 追加更正登记。
- `C2R-9` 的 P-1/P-2/P-3 已按 `AUDIT-C2-r33.md` §20 修：susceptibility **是**判据的假设（Thm 1.1 的双向性）、`(G2-flow)` 的复合公式已删改为形状转写并标 `[C]`、`\chi_L\le1` 改为**蕴含** `p=1` 矩界。
- **范围（`docs/AUDIT-C2-r33.md` §21 的 V-C10-1）**：本文只用了「`K\succeq0`、`T\succeq0`、`\|T\|\le1`、保正」这一组；**这不是全部结构**（`T` 的核是严格正核、光滑、`\beta`-解析、迹类、平移/反射不变均未用）。结论因此只到「**经这一组**未找到桥」，不得写成「乘积核结构不可能」；升为后者须先补注 1.3 覆盖严格正核（开放）。
- **范围（V-C10-2）**：固定 `N` 的截面成立时正确表述是「**对 `t_1` 无下界**」，不是「给上界」；截面**失败** ⇒ 否证仍成立。
- 未改他人文件；本轮无数值作业。
