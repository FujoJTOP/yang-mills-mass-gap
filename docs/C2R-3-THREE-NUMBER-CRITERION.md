# 构造性场论 · C2R-3：**三数判据** —— `(L1_{\rho'})` 的精确割线界，与 `(E*)` 只弱一个因子

> goal `goal-77d839a8` · C2R 第 3 轮 · 2026-11-29
> 状态: **`[T]`**（§1–§4：割线精确界、三数判据、必要条件的定量形式、`\beta=0` 锚点退化）+ **`[U]`**（§5：唯一剩余估计 `(S)` 的 `L`-一致版本）
> 前置: `docs/C2R-2-C2-CLOSURE-REDUCTION.md`（`(E*)`/(L1) 的原始形式）、`docs/C2R-1-RESOLVENT-SELF-CONSISTENCY.md`（形式 II、等价定理；其 `(E_\rho)` 已由横幅撤回）、`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 定理 3.2（低能谱权）、`CF421-EXACT-DECOMPOSITION.md`、`CF428-A-IS-SECOND-ORDER.md`
> 若本文件推翻了某结论：**更正自己** `docs/C2R-2-C2-CLOSURE-REDUCTION.md` §5 的「`(E*)` 严格弱于 C-2、不再循环」——正确说法是**只弱一个因子** `K(0)/(1+K(0))`（**sharp 版**；`\beta=0.3/1.5/2.5/4.0` 给 `0.198/0.155/0.063/0.0237`；更弱的方便界 `K(0)/(1+2K(0))` 见 §3.1），仍**要求 level-0 隙**（§3）；**更正**同文件 §6.1 的 `\beta=0` 锚点：该处 `\mathcal K=\mathbb C\varphi`，条件空洞，**不作非空性证据**（§4）。`CF430` 定理 4.1/4.2 与本轮靶不变。

---

## §0 本轮的三句话

1. **`\delta_1` 被三个数钉住。** 精确割线界（定理 1.1）
   $$t_1+\frac{w_1}{K(0)}(t_2-t_1)\ \le\ \delta_1\ \le\ t_1+\frac{w_1}{K(0)}(1-t_1),$$
   左右两端的差距只在 `t_2` 与 `1` 之间。**⇒ `(L1_{\rho'})` 不再需要整条 deflated 测度，只需 `(E_1,E_2,w_1)`。**
2. **判据化为一条显式标量不等式 `(S)`**（§2），全部量可算，无矩界、无 `\Gamma(z)`、无 `|z|\lesssim L`。
3. **诚实结论**：`(E*)` **不能绕过 C-2**。结合 `CF430` 定理 3.2，`(E*)` 蕴含 `t_1\gtrsim\rho'K(0)/(1+K(0))`，即仍是一个（弱化的）level-0 隙。弱化因子是 `K(0)/(1+K(0))`，不是无穷小。C-2 仍 `[U]`。

---

## §1 `[T]` 割线（secular）精确界

**记号（承 `C2R-2` §2）.** `\hat\nu:=\hat\nu_h/K(0)` 是概率测度，原子 `t_n=1-\lambda_n`（权重 `\pi_n:=w_n/K(0)`），`t_1\le t_2\le\cdots\uparrow1`。`J` 为 `(\hat\nu,h,\varphi)` 的 Jacobi 矩阵，`J_1=P_{e_0^\perp}JP_{e_0^\perp}`（`e_0` = `L^2(\hat\nu)` 中的常函数 `1`），`\delta_1:=\min\operatorname{spec}(J_1)`。

**引理 1.0（`[T]`，割线方程）.** 设 `\{g_n\}` 为 `J` 的正交归一特征向量，`c_n:=\langle e_0,g_n\rangle_{L^2(\hat\nu)}`。则 `|c_n|^2=\pi_n`，且 `J_1` 的特征值 `\mu` 满足
$$\sum_{n\ge1}\frac{|c_n|^2}{t_n-\mu}\ =\ 0 , \tag{1.1}$$
`\delta_1` 是 `(1.1)` 在 `(t_1,t_2)` 内的唯一根（`c_1=0` 的分枝只作技术完备性；本设定下 `c_1>0`，见注 1.0′）。
**证明.** 设 `J_1h=\mu h`、`h\in e_0^\perp`、`h\neq0`。则 `PJh=\mu h`，即 `Jh=\mu h+\langle e_0,Jh\rangle e_0`。取 `\langle g_n,\cdot\rangle`：`(t_n-\mu)\langle g_n,h\rangle=\langle e_0,Jh\rangle c_n`。用 `0=\langle e_0,h\rangle=\sum_nc_n\langle g_n,h\rangle` 与 `\langle e_0,Jh\rangle\neq0`（否则 `Jh=\mu h` ⇒ `h` 是 `J` 的特征向量且 ⊥ `e_0`，则 `\mu=t_n` 且 `c_n=0`，退化情形）得 `(1.1)`。`f(\mu):=\sum_n|c_n|^2/(t_n-\mu)` 在 `(t_1,t_2)` 上严格增，`f(t_1^+)=-\infty`、`f(t_2^-)=+\infty` ⇒ 唯一根。`|c_n|^2=\pi_n` 由 `e_0\equiv1` 直接算（`g_n=\mathbf 1_{\{t_n\}}/\sqrt{\pi_n}`）。∎

**注 1.0′（通道约定，`[T]`；按 `docs/AUDIT-C2-r33.md` §14.1）.** `\{t_n\}` **只枚举 `w_n>0` 的原子**，即 `\hat q(0)` 的 Krylov 空间 `\mathcal K=\overline{\mathrm{span}}\{T^n\varphi\}` **内**的耦合能级。`\varphi` 对 `\mathcal K` 循环 ⇒ 全部 `|c_n|^2=\pi_n>0` ⇒ **`c_1\neq0` 恒成立**，「`c_1=0` 则 `\delta_1=t_1`」的分枝在本设定下不出现（保留只为数学完备性）。同理 **`E_1,E_2` 是 `\hat q(0)` 通道内前两个耦合能级**，**不是**转移矩阵的最低两个能量。

**定理 1.1（`[T]`，精确割线界）.** 记 `\kappa_1:=\dfrac{w_1}{K(0)}=|c_1|^2`。则
$$\boxed{\ t_1+\kappa_1\,(t_2-t_1)\ \le\ \delta_1\ \le\ t_1+\kappa_1\,(1-t_1)\ } \tag{1.2}$$
**证明.** 在 `(1.1)` 中令 `\mu=\delta_1\in(t_1,t_2)`，分离 `n=1`：
$$\frac{\kappa_1}{\delta_1-t_1}=\sum_{n\ge2}\frac{|c_n|^2}{t_n-\delta_1},\qquad \sum_{n\ge2}|c_n|^2=1-\kappa_1 .$$
**上界用 `t_n\ge t_2`**：右端 `\le(1-\kappa_1)/(t_2-\delta_1)`，整理得 `\delta_1\ge t_1+\kappa_1(t_2-t_1)`。
**下界用 `t_n\le1`**：右端 `\ge(1-\kappa_1)/(1-\delta_1)`，整理得 `\delta_1\le t_1+\kappa_1(1-t_1)`。∎

**注 1.2.** `(1.2)` 的两端只差 `\kappa_1(1-t_2)\le1-t_2`。且 `\kappa_1=0\iff c_1=0\iff\delta_1=t_1`（下界取等）。

---

## §2 `[T]` 三数判据：`(L1_{\rho'})` 的充分与必要形式

由 `(1.2)` 与 `C2R-2` 引理 4.1（`(L1_{\rho'})\iff\delta_1\ge\rho'`）：

**推论 2.1（充分，`[T]`）.** `(L1_{\rho'})` 由下式保证：
$$\textbf{(S)}\qquad t_1+\kappa_1\,(t_2-t_1)\ \ge\ \rho' ,$$
即（用 `t_n=1-e^{-E_n}`、`\kappa_1=w_1/K(0)`）
$$\boxed{\ \textbf{(S)}\quad\big(1-e^{-E_1}\big)\ +\ \frac{w_1}{K(0)}\,\big(e^{-E_1}-e^{-E_2}\big)\ \ge\ \rho'\ } \tag{2.1}$$
**⇒ `(E*)` 的全部解析内容 = 三个数 `(E_1,E_2,w_1)` 的一条不等式**，外加 `K(0)` 与两条算术 `(ii)(iii)`（后者只是 `K(0),K(1),K(2)` 的函数）。

**推论 2.2（必要，`[T]`）.** `(L1_{\rho'})` 蕴含
$$t_1+\kappa_1\,(1-t_1)\ \ge\ \rho' . \tag{2.2}$$
**⇒ `(S)` 与 `(2.2)` 夹住判据；两者的差只由 `1-t_2` 控制。**

**注 2.3（"三数"不是比喻）.** `E_1,E_2` 是最低两个能量，`w_1=L_s^3|\langle\Omega|\hat q(0)|1\rangle|^2` 是**最轻态的 plaquette 谱权**（`CF430` §1 第 38 行）。`\kappa_1=|\langle e_0,g_1\rangle|^2` 是它的归一化版本。**判据不再提到 `\nu_1`、不再提到 `J_1` 的谱。**

---

## §3 `[T]` 必要条件的定量形式：`(E*)` 只弱一个因子

**定理 3.1（`[T]`）.** `(E*)`（即 `(L1_{\rho'})` + `(ii)(iii)`）蕴含
$$t_1\ +\ \frac{(1-t_1)\big(-\ln(1-t_1)\big)}{K(0)}\ \ge\ \rho' . \tag{3.1}$$
特别地，当 `t_1\le\frac12` 时 **`t_1\ \ge\ \dfrac{\rho'K(0)}{1+K(0)}`（sharp 的简单界**：由 `(1-t_1)(-\ln(1-t_1))\le t_1`（即 `-\ln u\le(1-u)/u`，`u=1-t_1`）代入 `(3.1)` 得 `\rho'\le t_1(1+1/K(0))`）；`\dfrac{\rho'K(0)}{1+K(0)+\rho'K(0)}` 与 `\dfrac{\rho'K(0)}{1+2K(0)}` 均为**更弱**版本。
**证明.** 由 `(1.2)` 的右半 + `(2.2)`：`\rho'\le t_1+\kappa_1(1-t_1)`。又 `CF430` 定理 3.2（低能谱权，`\sum_{E_n\le\varepsilon}w_n\le\varepsilon`，取 `\varepsilon=E_1`）给 `w_1\le E_1=-\ln(1-t_1)`，故 `\kappa_1\le-\ln(1-t_1)/K(0)`，代入即得 `(3.1)`。再用 `-\ln(1-t_1)\ge t_1` 与 `1-t_1\ge\frac12` 整理。∎

**⇒ 更正（对自己，`[T]`）.** `docs/C2R-2-C2-CLOSURE-REDUCTION.md` §5 写的「`(E*)` 严格弱于 C-2、不再循环」**只对了一半**：它确实严格弱（`\delta_1>t_1` 允许 `t_1` 不必大于 `\rho'`），但由 `(3.1)`，它**仍要求一个 level-0 隙** `t_1\gtrsim\rho'K(0)/(1+2K(0))`。**弱化因子是 `K(0)/(1+2K(0))`，不是无穷小**：

| `\beta` | 数据来源 | 弱化因子（sharp）`K_{\rm zm}(0)/(1+K_{\rm zm}(0))` |
|---|---|---|
| `0.3` | `K_{\rm zm}(0)` | `0.199` |
| `1.5` | `K_{\rm zm}(0)` | `0.171` |
| `2.5` | `K_{\rm zm}(0)` | `0.074` |
| `4.0` | `K_{\rm zm}(0)` | `0.029` |

（数值按 `docs/AUDIT-C2-r33.md` §18 的 C-K0-1 裁定重算：**`K(0)` 一律取链条量 `K_{\rm zm}(0)=\sum_y\mathrm{Cov}(q_{(0,0)},q_{(t,y)})`**（`CF430` §1 的 `K(t)` 定义）；`\mathrm{Var}(q_P)` 含所有动量、是**不同**的量。`CF430` §6 表本身没错（表头就是 `\mathrm{Var}$）；错的是本表旧版误用 `\mathrm{Var}$ 作分母。本文全部 `a_0,b_0^2,a_1,(S),(2.1)` 统一用 `K_{\rm zm}$。`[C]` 数值（`2^3\times4` 热浴）。）

**注 3.2（审计口径，必须写清）.** 定理 3.1 用到 `CF430` 定理 3.2（一条矩型输入）——但**只用来推出"判据的适用范围"这一必要条件**，即`(E*)` 需要多大的 level-0 隙。**它不作为隙的来源**，故不违反 a-i（「不得把 `\sum_tK(t)\le1`、`K(0)\le1` 当作隙的来源」）；它恰恰是在**限制** `(E*)` 能给出什么。

---

## §4 `[T]` 更正：`\beta=0` 锚点是退化的

`C2R-2` §6.1 拿 `\beta=0` 作"判据非空"的证据，**这是错的（不是结论错，是证据无效）**：
`\beta=0` 时 `K(1)=0`（`q_0,q_1` 在 Haar 下独立），而 `T\succeq0` ⇒ `\langle\varphi,T\varphi\rangle=0\Rightarrow T\varphi=0` ⇒ `T^n\varphi=0`（`n\ge1`）⇒
$$\mathcal K=\overline{\mathrm{span}}\{T^n\varphi\}=\mathbb C\varphi\quad(\text{一维}).$$
于是 `\varphi^\perp\cap\mathcal K=\{0\}`，`(L1_{\rho'})` 的条件是**空集上的全称命题**，自动成立而无内容。`(ii)` 同样退化（`a_0=1,b_0^2=0`）。

**⇒ 非空性不能用 `\beta=0` 论证。** 唯一有效的检查是**数值**：算 `\delta_1`（或 `(S)` 的左端）在 `\beta>0` 上是否为正且 `L`-一致（§6）。在此之前的正确表述是：**`(E*)` 是一个 `[T]` 的充分判据，其在 `\beta>0` 上是否成立为 `[U]`。**

---

## §5 `[U]` 唯一剩余估计：`(S)` 的 `L`-一致版本

**`[U]`（唯一缺口，形式写死）.** 对每个固定 `\beta>0`，存在 `0<\rho<\rho'<1`，使对**一切** `L`：
$$\textbf{(S)}\quad \big(1-e^{-E_1^{(L)}}\big)+\frac{w_1^{(L)}}{K(0)^{(L)}}\big(e^{-E_1^{(L)}}-e^{-E_2^{(L)}}\big)\ \ge\ \rho' ,$$
并配 `(ii)\ b_0^{2}<\big(a_0-\rho\big)\big(\rho'-\rho\big)`、`(iii)\ a_0>\rho`（二者是 `K(0),K(1),K(2)` 的算术）。

- **量词**：`\forall\beta>0\ \exists\rho(\beta)<\rho'(\beta)\ \forall L`。`\rho,\rho'` **可依赖 `\beta`**（C-2 的 `m` 允许依赖 `\beta`，`CF430` 定理 4.1 以「固定 `\beta`」开头），**不要求 `\beta`-一致**。
- **`L`-一致性**：`(S)` 的 `L`-一致性全在 `E_1^{(L)},E_2^{(L)},w_1^{(L)}` 上；`K(0)^{(L)},a_0^{(L)},b_0^{2(L)}` 由 `K(0..2)` 给出、逐 `L` 可算。
- **禁区**：`(S)` 不含任何空间动量变量（不触 `\Gamma^*`）；不含 `\int E^{-p}d\nu`（不触 `M^*` 的 a-i），除 §3 的**必要**条件外不使用矩型输入。

---

## §6 数值规格（交 `辅助证明bot1`，本轮不自行运行）

**要算的量**（每个 `(\beta,L)` 一行）：

| 量 | 定义 | 用途 |
|---|---|---|
| `K(0)` | `\mathrm{Var}_\mu(\tfrac12\mathrm{tr}U_{P_{12}})` | `a_0,b_0^2` 与 `\kappa_1` 的分母 |
| `K(1)`,`K(2)` | `\mathrm{Cov}(q_{P_{12}(0)},q_{P_{12}(t)})`，`t=1,2` | `a_0=1-K(1)/K(0)`、`b_0^2=\frac{K(0)-2K(1)+K(2)}{K(0)}-a_0^2` |
| `\lambda_1,\lambda_2` | `T` 在 `\hat q(0)` 通道的次高、第三高特征值 | `E_i=-\ln\lambda_i` |
| `w_1` | `L_s^3|\langle\Omega|\hat q(0)|1\rangle|^2` | `\kappa_1=w_1/K(0)` |
| `\delta_1` | `J_1` 的最低特征值（由 `(1.1)` 或直接三对角对角化） | 校核 `(1.2)` 的两端 |

**输出判据**：(a) `(1.2)` 是否成立（数值校核，容差 `10^{-6}`）；(b) `(S)` 左端是否 `>0` 且随 `L` 稳定；(c) `(ii)(iii)` 是否可满足（取 `\rho'=2\rho`）。

**`\beta` 列表**：`0.3, 0.8, 1.5, 2.5, 4.0`（与 `CF430` §6 表对齐，便于交叉核）；可选 `6.0`。
**`L` 列表**：`d_s=3` 空间、`L=2` 优先（`AGENTS.md` §7.3 允许的战场：`P_2\le8\times10^4` 维、`jm\le4` trivial rep `4.2\times10^5` 维稀疏）；`L=3` 只作热浴测量（不算 `eigsh`）。
**脚本路径**：`research/cf/_c2r3_three_numbers.py`（新建；`eigsh` 复用 `research/unconditional/w7/_eigsh_fromdump.py`，热浴复用 `research/cf/_allbeta_decay.py` 的 8 色精确热浴）。
**内存/时间**：入口打印 `EST PEAK`（`AGENTS.md` §7.1），峰值 `\le3$ GB（`§7.2`），经 `tools/mem_guard.ps1 -MaxMB 2048 -TimeoutSec 240` 运行（`§7.6`），`pwsh` 的 `timeoutMs\le240000`（`§7.5`）；**一次只跑一个作业**。
**四维闸门（`CLAUDE.md` §7.7，脚本第一行输出四项）**：`NL_space=d_sL^{d_s}=3L^3`（`L=2` 给 `24`）、`len(plaq)=\binom{3}{2}L^{3}=24$、`len(tp)=3L^3=24$、`d\cdot L^d=4L^4=64`；用 `research/cf/_dimcheck.py` 的 `dimcheck(L, plaq, tp, d_s=3)`，不符即 `raise`。

---

## §7 状态表与依赖声明

| 件 | 判 |
|---|---|
| 割线方程 `(1.1)` 与精确界 `(1.2)` | **`[T]`**（§1） |
| 三数判据 `(S)`/(2.1)（充分）与 `(2.2)`（必要） | **`[T]`**（§2） |
| `(E*)` 只弱因子 `K(0)/(1+K(0))`（sharp）、仍要求 level-0 隙 | **`[T]`**（§3；更正 `C2R-2` §5） |
| `\beta=0` 锚点退化（`\mathcal K=\mathbb C\varphi`） | **`[T]`**（§4；更正 `C2R-2` §6.1） |
| `(S)` 的 `L`-一致版本 | **`[U]`**（§5，唯一缺口） |
| **C-2 全 `\beta`** | **`[U]`**（未变；链装师核过前不得升 `[T]`） |

**依赖声明**：
- `(S)` 的分子 `w_1` 与 `CF430` §1 的 `w_n` 同一对象（第 38 行逐字）；`E_n=-\ln\lambda_n` 同第 31 行。
- §3 的定理 3.1 只用 `CF430` 定理 3.2 作**必要条件**推导（§3 注 3.2），不作隙的来源；`(S)` 本身不用任何矩型输入。
- 与 `docs/C2D-2-F2-QUANTIFIER-AND-A2-POSITIONING.md` 的接口：`\det` 只给 `\{E_n\}`、不给 `\{w_n\}`，故 A2 **不能**验证 `(S)`（`w_1` 是通道权重）；但 `E_1,E_2` 可由 A2 的零点读出，**这一半可以交叉核**。
- 未改他人文件；`docs/C2R-1-RESOLVENT-SELF-CONSISTENCY.md` 只加了横幅（不改定理）。

**证据**：本轮无数值作业（§6 是规格，交 `辅助证明bot1`）；`TOOL-FAIL` 见群内汇报。
