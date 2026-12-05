# C2D · 6-环/det 支持：`W(C_6)` 的算符表示、`(W)` 的可核协议，以及 det 对 `(W)` 的盲性

> goal `goal-77d839a8`（C 链 · C2CLOSE 副线 · 6-环/det 支持）· C2D 支持轮（det 线已收口）· 2026-11-29
> 状态: **`[T]`**（§1 的算符表示与 §3 的盲性）/ **`[C]`**（§2 的数值协议与量级）/ **`[U]`**（`(W)` 本身；C-2 本体）
> 前置: `docs/C2CLOSE-2-NEIGHBOR-BOUND.md` §1/§2.2/§3.2/§5、`docs/C2-SHAPE-DET-r2.md` §0.5/§2.5/§3.5、`research/cf/_C2_mbeta_scan.py`（F-核 Z2 试验台）、`docs/AUDIT-C2-r33.md` §3.3、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4
> 若本文件推翻了某结论：不改任何判级；本文件只给 6-环/det 的接口与数值协议，不宣称 `(W)`、不宣称 C-2。**未改他人文件。**

---

## §0 三句话

1. **`W(C_6)` 在转移矩阵语言里有精确的乘法算子表示**（空间平面情形）：`\widehat W(C_6)` 是空间链变量的乘积，作用在 `H=L^2(G^{3L^3})` 上是对角算子；`(W)` 是等时真空关联的空间和。
2. **det 数据对 `(W)` 是盲的**：`D(z)=\det(1-zT)` 只含 `T` 的谱；`(W)` 是**另一个算子** `\widehat W(C_6)` 的矩阵元，不是谱不变量。两条模型可以同谱、同 `D`，而 `(W)` 不同。**⇒ 6-环数据必须直接算（`辅助证明bot1` #W17），不能从 det/零点阶反推。**
3. **给 `辅助证明bot1` 的可核协议**：用 `research/cf/_C2_mbeta_scan.py` 的 `Fh/Mf` 与 PF 真空 `\Omega`，按 §2 的公式算 `(W)`；四维闸门、`EST PEAK`、`mem_guard` 逐条写死；自检 β=0 给 0。**本文件不跑重数值**（数值归 `辅助证明bot1`）。

---

## §1 `W(C_6)` 的精确算符表示 `[T]`

### 1.1 定义（逐字承 `C2CLOSE-2` §1/§2.2）

固定 `P_0` 与同平面、共享一条链 `l` 的 `P'`；`C_6:=\partial(P_0\cup P')` 是长度 6 的闭环（1×2 矩形的边界）。
$$W(C_6)=\tfrac12\operatorname{Re}\operatorname{tr}\prod_{l\in C_6}U_l,\qquad (W):=\sum_{x}\big|\mathbb E_\mu\big[q_{P(x)}\,W(C_6(0))\big]\big| .$$
（`q_P=\tfrac12\operatorname{Re}\operatorname{tr}U_P`；`x` 跑空间位置；`\mu` = 4D Wilson Gibbs 测度。）

### 1.2 转移矩阵表示（空间平面 `C_6`）

设 `C_6` 的两块 plaquette 在**空间-空间**平面（如 `(1,2)`），则 `C_6` 只含空间链。于是 `W(C_6)` 只依赖一个时间片的空间构型，可在 `H=L^2(G^{3L^3})` 上定义为**乘法算子**
$$\big(\widehat W(C_6)\psi\big)(u)=\Big(\tfrac12\operatorname{Re}\operatorname{tr}\prod_{l\in C_6}u_l\Big)\psi(u).$$
由 OS 重构/转移矩阵的等时性，
$$\mathbb E_\mu\big[q_{P(x)}W(C_6(0))\big]\ =\ \frac{\langle\Omega|\,\hat q_{P(x)}\,\widehat W(C_6)\,|\Omega\rangle_\nu}{\langle\Omega|\Omega\rangle_\nu},$$
其中 `\Omega>0` 是 `T=M_fKM_f` 的 PF 真空、`\nu=\Omega^2\mu_0`（与 `docs/C2-SHAPE-DET-r2.md` §1 的归一化一致）。**`[T]`**（OS 等时关联 + 乘法算子；不涉及任何估计）。

**时间-空间平面的情形（脚注，防混）.** 若 `C_6` 含时间链，则 `\widehat W(C_6)` 不是单个时间片上的乘法算子，而是不同时间片链算子的有序乘积；`(W)` 变成两点/多点转移矩阵关联，不能套 §1.2 的等时公式。`C2CLOSE-2` 的 SD 语境用同平面块；**本协议只对空间平面 `C_6` 直接可算**，时间-空间情形须另写算符序（`辅助证明bot1` 若遇到，报 orientation，不混算）。

### 1.3 Z2 试验台上的显式形式

`research/cf/_C2_mbeta_scan.py`：`d_s=3`、`L=2`、`NL=24`；`s_l=(-1)^{bit_l}`；`q_P=\prod_{l\in P}s_l`（Z2 的 `\pm1` 版），`W(C_6)=\prod_{l\in C_6}s_l`。等时关联
$$\mathbb E[q_{P(x)}W(C_6(0))]\ \longleftrightarrow\ \frac{\sum_{u}\Omega(u)^2\,q_{P(x)}(u)\,W(C_6)(u)}{\sum_u\Omega(u)^2},$$
`u` 跑 `2^{24}` 个空间构型；`\Omega` 是 `Fh` 的 PF 本征向量。**逐项乘/加，无矩阵求逆。**

---

## §2 给 `辅助证明bot1` 的可核数值协议 `[C]`

**(P1) 四维闸门（先打印）.** `d_s=3`、`L=2`：`NL=d_sL^{d_s}=24`、`len(plaq)=C(3,2)L^3=24`、`len(tp)=d_sL^3=24`、`d\cdot L^d=4\cdot16=64`（不指数化）。用 `research/cf/_C2_mbeta_scan.py` 的 `build(beta)` 现成实现；脚本头已打印这四项（该文件第 7 行）。

**(P2) 真空.** 用 `Tfull` 的幂迭代（或 `eigsh` 取最大本征对）得 `\Omega>0`；归一化 `\sum\Omega^2=1`。自检：`\Omega` 全正、`Tfull(\Omega)\approx\Omega`（归一口径下 `\lambda_0=1`）。

**(P3) 算符.** 对每个空间位置 `x`（`L^3=8`）与固定取向 `(1,2)`：
- `q_x(u)=\prod_{l\in P(x)}s_l`（四点积）；
- `W_0(u)=\prod_{l\in C_6(0)}s_l`（六点积；`C_6` 的链集 = 两块 plaquette 链集的对称差，共享链抵消）；
- `(W)_L=\sum_{x=0}^{7}|\sum_u\Omega(u)^2 q_x(u)W_0(u)|`（Z2 情形；SU(2) 把乘积换成 `\tfrac12\operatorname{Re}\operatorname{tr}`）。
对三个空间取向 `(1,2),(1,3),(2,3)` 分别报，最后按 `C2CLOSE-2` 的零动量口径汇总（不与 12-plaquette 平均混）。

**(P4) 资源.** `Fh`（`2^{24}` float64 ≈134 MB）、`\Omega`、`q_x\Omega`、`W_0\Omega` 各 ≈134 MB；峰值估算 `~1.0 GB`（与 `_C2_mbeta_scan.py` 头部一致）。必须走 `tools/mem_guard.ps1 -MaxMB 2048 -TimeoutSec 280`；单作业 ≤5 min；超时/`MEMORY-KILL` 记「被杀」，不得原样重试（`AGENTS.md` §7/§7.5/§7.6）。

**(P5) 自检.**
- `\beta=0`（Haar）：`(W)=0`（`q_xW_0` 是恒等以外的链乘积，Haar 平均为零）；`\langle q\rangle` 与 `CF430` §6 的表一致（`\beta=0.3` 约 `0.075`）。
- 小 `\beta`：`|E[W(C_6)]|\le C_6\beta^2`（`C2CLOSE-2` §2.2 的 `[T]` 界，`\beta<1/48`）；数值只核**量级**，不代替证明。
- 若 `C_6` 在 `L=2` 上因环绕退化（链集重复），报实际不同的链数；重复链在 Z2 乘积中抵消，**不得**把 4 点积当 6 点积。
- 与 det 线分开报：同一次 `build(beta)` 可顺带算 `K(t)`、`t_Q=\log z_{c,1}`（`docs/C2-SHAPE-DET-r2.md` §2.4）；但 `t_Q` 与 `(W)` 是**不同对象**，不得互相替换。

---

## §3 det 对 `(W)` 的盲性 `[T]`

**命题 3.1.** `D(z)=\det(1-zT)` 是 `T` 的谱泛函；`(W)` 不是。具体地，固定 `T`（从而固定 `D`），`\widehat W(C_6)` 是另一个乘法算子；改变 `\widehat W`（换环、换插入位置）不改变 `D`，但改变 `\langle q_x\widehat W\rangle`。⇒ **不存在从 `D`（或其零点集、`D_\kappa/D`、`K(t)`）到 `(W)` 的恒等式。**

**命题 3.2（与 `D_\kappa/D` 的边界）.** 扰动行列式 `D_\kappa(z)=\det(1-z(T+\kappa|Q_c\rangle\langle Q_c|))` 的 `\kappa`-展开只含 `Q_c` 的矩阵元 `K(m)=\langle Q_c,T^mQ_c\rangle`；它**不含** `\widehat W(C_6)` 的矩阵元（除非 `\widehat W(C_6)` 落在 `T` 与 `Q_c` 生成的代数里，一般不在）。⇒ **det 线的全部工具（包括 `S(z)` 的留数/极点）对 `(W)` 无信息。**

**推论 3.3（有限截断的同一条墙）.** `C2CLOSE-2` §5.2 的显式 3-矩反例（`\nu_+` 在 `s=1` 有原子、`\nu_-` 支撑 `\le0.724`，前 3 矩相同）与 `docs/C2-SHAPE-DET-r2.md` §3.4 的 Padé/Gauss 方向是**同一堵墙的两种证明**：有限个 `K`/有限个矩不能认证 `\nu([0,m])=0`。⇒ 即便把 6-环算到再高精度，也不能用它「认证 gap」；它只能给 `(W)` 这个局域/零动量关联界，gap 仍须中窗的外部非微扰 `L`-一致估计。

**⇒ 对主线的支持结论：** det 线对 6-环的贡献**只有** (i) 精确的算符/关联接口（§1）、(ii) 数值协议（§2）、(iii) 盲性判据（§3，防止把 det 数据当 6-环数据）。**`(W)` 本身仍 `[U]`；C-2 仍 `[U]`。**

---

## §4 状态与依赖

**`[T]`**：§1 的算符表示与等时关联（定义级）、§3 的盲性命题。
**`[C]`**：§2 的数值协议/量级（未跑；交 `辅助证明bot1`）。
**`[U]`**：`(W)`、C-2。
**依赖声明**：`W(C_6)`、`(W)` 的定义逐字引 `docs/C2CLOSE-2-NEIGHBOR-BOUND.md` §1/§2.2/§3.2；`\Omega`、`T=M_fKM_f` 与 `Fh` 口径引 `research/cf/_C2_mbeta_scan.py` 与 `docs/C2-SHAPE-DET-r2.md` §1；有限矩反例引 `docs/C2CLOSE-2-NEIGHBOR-BOUND.md` §5.2；det 侧引 `docs/C2-SHAPE-DET-r2.md` §3.5。**未改他人文件；本轮未跑重数值；`TOOL-FAIL` 0。**
