# 构造性场论 · C2R-2：**C-2 收口的精确缩减** —— 从「自能界」到「余一维一步收缩」

> goal `goal-77d839a8` · C2R 第 2 轮 · 2026-11-29
> 状态: **`[T]`**（§1–§6：F1 更正、方差恒等式、修正判据与等价、严格弱性、`β=0` 锚点、尖锐族失败）+ **`[U]`**（§7：唯一剩余估计 `(L1_{ρ'})` 的 `L`-一致版本）
> 前置: `docs/C2R-1-RESOLVENT-SELF-CONSISTENCY.md`（方程与形式 II）、`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1–§4、`CF393`/`CF426-TOTAL-ACCOUNT.md`（C-1 `T⪰0`）、`CF402-C2-PROVED.md`/`CF403-AUDIT-PASSED.md`（求和规则）、`CF421-EXACT-DECOMPOSITION.md`、`CF428-A-IS-SECOND-ORDER.md`、`docs/AUDIT-C2-r33.md` §9.5/§11.2（F4 裁定、`ν_*` 的 Stieltjes 直接证）
> 若本文件推翻了某结论：**更正自己** `docs/C2R-1-RESOLVENT-SELF-CONSISTENCY.md` §1.3 的 `dim H<∞` 理由（F1，见 §1）；**改写**同文件 §4.2/§5.1 的判据 `(E_ρ)` 为 §4 的 `(E*)`（把「`dist(0,supp ν_1)>ρ`」换成可独立验证的「余一维一步收缩」）；`CF430` 定理 4.1/4.2 与本文件的靶不变。

---

## §0 本轮的三句话（不宣称 C-2）

1. **`(E_ρ)` 的困难被定位到一个不该有的地方。** 原判据的第一条写在**能量变量**：`\operatorname{dist}(0,\operatorname{supp}\nu_1)>\rho`；它**不能**与 h 变量的 `\delta_1>\rho`（`\delta_1:=\min\operatorname{spec}(J_1)`）混同——`t=1-e^{-E}` 是非线性双射、deflation 不与它交换（`docs/AUDIT-C2-r33.md` §13.1 三原子反例：`\operatorname{dist}_E=0.551979` vs `\delta_1=0.390462`）。真正的问题是 `C2R-1` 从未给这一条独立验证信息 ⇒ **不构成新把手**。**改成「`(L1_{ρ'})`：`T` 在 `φ^⊥` 上的一步收缩」后，判据是**新**判据、不是 `(E_ρ)` 的等价重述；但 `(E*)` **整体仍蕴含 C-2**（不是「弱于 C-2」），且由 `docs/C2R-3-THREE-NUMBER-CRITERION.md` 定理 3.1 仍需 level-0 隙 `t_1\gtrsim\rho'K(0)/(1+K(0))`（sharp 因子）。**
2. **剩余的唯一估计被钉成一条显式二次型不等式**（§4 的 `(L1_{ρ'})`），只含 `T` 与 `φ`，不含任何矩界、不含 `Γ(z)`、不含 `|z|\lesssim L`。这是可以拿 `CF421` 的 `Hess` 分解与 `CF395` 的符号去攻的对象。
3. **`β=0` 处判据成立但退化**：`a_0=1`、`b_0^2=0`，且 `K(1)=0\Rightarrow T\varphi=0\Rightarrow\mathcal K=\mathbb C\varphi` ⇒ `(L1)` 是**空集上的全称命题** ⇒ **不作非空性证据**（§6.1 已按 `AUDIT §13` 更正）。`C-2` 仍 `[U]`，本轮**不**产生 `[T]` 的 C-2。

---

## §1 `[T]` F1 更正：`ν({0})=0` 的两条正确理由（原文的 `dim H<∞` 是错的）

`H=L^2\!\big(SU(2)^{N_l}\big)`，`N_l=3L^3`，**无穷维**。更正为：

**(i) 求和规则路线（承重）.** `CF430` §2 推论 2.2/2.3（`[T]`）给 `\sum_{t\ge0}K(t)\le1<\infty`，故 `K(t)\to0`。又 `K(t)=\int e^{-tE}d\nu\to\nu(\{0\})`（控制收敛：`e^{-tE}\downarrow{\bf 1}_{\{E=0\}}`，`\int d\nu=K(0)<\infty`）。⇒ `\nu(\{0\})=0`。

**(ii) 紧性路线（给离散性）.** `K` 是 `G^{N_l}` 上连续核的积分算子 ⇒ Hilbert–Schmidt ⇒ 紧；`M_f` 有界乘子 ⇒ `T=M_fKM_f` 紧。`T\succeq0`、`\|T\|\le1` ⇒ 非零谱 `\lambda_n\downarrow0`、`E_n\uparrow\infty`。故 `\nu` 是 `[0,\infty)` 内离散测度、在 `0` 处不积累。

**结论不变**：`\nu(\{0\})=0` 恒真（且由求和规则即可得），故它**不能**当 C-2 的靶 —— `CF430` §4 的尖锐性例（`d\nu\propto Ee^{-E}dE`，无任何原子、无隙）仍然是这条的理由。

---

## §2 `[T]` 形式 II 的精确数据（只用 `K(0),K(1),K(2)`）

`h:=1-T\succeq0`（因 `0\preceq T\preceq1`），`\varphi=\hat q(0)|\Omega\rangle-\langle q\rangle|\Omega\rangle`，`K(0)=\|\varphi\|^2`，`\hat\nu_h` 为 `h` 关于 `\varphi` 的谱测度（`\mathrm{supp}\,\hat\nu_h\subseteq[0,1]`，总质量 `K(0)`）。

$$m_s:=\int t^s\,d\hat\nu_h(t)=\sum_{j=0}^{s}\binom{s}{j}(-1)^jK(j),\qquad
a_0:=\frac{m_1}{m_0}=1-\frac{K(1)}{K(0)},\qquad b_0^2:=\frac{m_2}{m_0}-a_0^2 .$$

`\hat\nu_h` 的原子为 `t_n=1-\lambda_n`（权重 `w_n`），`0<t_1\le t_2\le\cdots\uparrow1`。设 `J` 为 `(\hat\nu_h,h,\varphi)` 的 Jacobi 矩阵，`J_1` 为删去第一行/列所得的余一维压缩，`\hat\nu_{h,1}` 为 `J_1` 关于 `e_1` 的谱测度（质量 1），

$$\delta_1:=\operatorname{dist}\big(0,\operatorname{supp}\hat\nu_{h,1}\big)=\min\operatorname{spec}(J_1),\qquad
\Sigma(z):=b_0^2\int\frac{d\hat\nu_{h,1}(t)}{z-t},\qquad F(z):=z-a_0-\Sigma(z)=\frac{K(0)}{\mathcal R_h(z)} .$$

`F` 的零点 `=\hat\nu_h` 的原子（即 `t_n`）；`F` 在实轴上（`\notin\operatorname{supp}\hat\nu_{h,1}` 处）严格增，`F'\ge1`，`F(0)=-m_0/m_{-1}<0`（`m_{-1}=\sum_tK(t)`）。

---

## §3 `[T]` 精确方差恒等式与 `b_0^2` 的上界

**定理 3.1.** `t` 取值于 `[0,1]`，设 `a_0=\mathbb E t`、`b_0^2=\operatorname{Var}t`。则**精确**
$$\boxed{\ b_0^2\;=\;a_0(1-a_0)\;-\;\mathbb E\big[t(1-t)\big]\ }$$
**证明.** `\mathbb E[t(1-t)]=a_0-\mathbb E[t^2]=a_0-(b_0^2+a_0^2)`；代入得 `a_0(1-a_0)-\mathbb E[t(1-t)]=a_0-a_0^2-a_0+b_0^2+a_0^2=b_0^2`。∎

**推论 3.2（`[T]`）.** `0\le b_0^2\le a_0(1-a_0)\le\frac14`；`b_0^2=a_0(1-a_0)` **当且仅当** `\hat\nu_h` 支撑在 `\{0,1\}` 上。

**推论 3.3（`[T]`，形式 II 可算）.** `a_0=\dfrac{K(0)-K(1)}{K(0)}`、`b_0^2=\dfrac{K(0)-2K(1)+K(2)}{K(0)}-a_0^2` —— **只用三个两点函数**。数值审计交 `辅助证明bot1`（`AGENTS.md` §7/§7.5）。

---

## §4 `[T]` 修正判据 `(E*)`：把「自能界」换成「余一维一步收缩」

**定义 `(L1_\lambda)`.** 对 `\lambda\in[0,1]`，称 `(L1_\lambda)` 成立，若对每个 `L`
$$\boxed{\ \textbf{(L1}_\lambda)\qquad \big\langle\psi,\,T_L\psi\big\rangle\ \le\ (1-\lambda)\,\|\psi\|^2\qquad \forall\,\psi\in\mathcal K_L,\ \langle\psi,\varphi_L\rangle=0\ }$$
其中 `\mathcal K_L=\overline{\mathrm{span}}\{T_L^n\varphi_L:n\ge0\}`。

**引理 4.1（`[T]`，等价刻画）.** `(L1_\lambda)\iff h\succeq\lambda\ \text{在}\ \varphi^\perp\cap\mathcal K\iff \operatorname{spec}(J_1)\subseteq[\lambda,\infty)\iff\delta_1\ge\lambda`。
**证明.** `h=1-T`，故 `(L1_\lambda)\iff\langle\psi,h\psi\rangle\ge\lambda\|\psi\|^2` 于 `\varphi^\perp`。在 Lanczos 基下 `h\mapsto J`、`\varphi\mapsto e_0`、`\varphi^\perp\mapsto\{x:x_0=0\}\cong\ell^2(\{1,2,\dots\})`，该二次型即 `P_{\ge1}JP_{\ge1}`，其谱 `=\operatorname{spec}(J_1)`。∎

**定理 4.2（`[T]`，修正判据 `(E*)`）.** **固定 `\beta`**；若存在 `0<\rho(\beta)<\rho'(\beta)<1`（**两者均可依赖 `\beta`，不要求 `\beta`-一致**）使对一切 `L`：
$$\textbf{(E*)}\qquad
\text{(i)}\ (L1_{\rho'})\ \text{成立};\qquad
\text{(ii)}\ b_0^2\ <\ \big(a_0-\rho\big)\big(\rho'-\rho\big);\qquad
\text{(iii)}\ a_0>\rho ,$$
则 `t_1>\rho` 对一切 `L`，即 `R_{12}` 在 `|z|<\rho` 内全纯且 `L`-一致，**隙 `m\ge-\ln(1-\rho)\ge\rho`**。

**证明.** (i) + 引理 4.1 ⇒ `\delta_1\ge\rho'` ⇒ `\Sigma` 在 `|z|<\rho'` 全纯；对 `|z|\le\rho`：
$$|\Sigma(z)|=b_0^2\Big|\int\frac{d\hat\nu_{h,1}(t)}{z-t}\Big|\le b_0^2\int\frac{d\hat\nu_{h,1}(t)}{t-|z|}\le\frac{b_0^2}{\rho'-\rho}\ \overset{\text{(ii)}}{<}\ a_0-\rho .$$
于是 `|F(z)|\ge a_0-|z|-|\Sigma(z)|\ge(a_0-\rho)-\frac{b_0^2}{\rho'-\rho}>0`（用 (ii)(iii)），`F` 在 `|z|\le\rho` 无零点 ⇒ `\hat\nu_h` 在 `[0,\rho]` 无原子 ⇒ `t_1>\rho`。`E_1=-\ln(1-t_1)>-\ln(1-\rho)\ge\rho`。∎

**注 4.3.** `(ii)` 与 `(iii)` 是**纯算术**，输入只有 `a_0,b_0^2`（三个两点函数，推论 3.3）。**全部解析内容压缩进 (i) 一条**。

---

## §5 `[T]` `(E*)` 是 h 变量的新判据——**不是** `(E_\rho)` 的等价重述

**定理 5.1（Cauchy 交错，`[T]`）.** `t_1\le\delta_1\le t_2`。
**证明.** `J_1=P_{\ge1}JP_{\ge1}` 是余一维压缩；对有限截面用 Cauchy 交错 `t^{(n)}_k\le\mu^{(n)}_k\le t^{(n)}_{k+1}`，取 `n\to\infty`（两谱都只在 `1` 处积累，因 `E_n\to\infty`，§1(ii)）。∎

**推论 5.2（`[T]`）.** `(L1_{\rho'})` **与** `t_1\le\rho'` **相容**：判据 `(E*)` 在 `t_1\le\rho<\rho'` 的情形下仍可成立。**⇒ `(E*)` 与 C-2 相容**，但它是**新**判据、**不是 `(E_\rho)` 的等价重述**（注 5.3）；且由 `docs/C2R-3-THREE-NUMBER-CRITERION.md` 定理 3.1，**它仍要求 level-0 隙** `t_1\gtrsim\rho'K(0)/(1+2K(0))`，弱化因子非无穷小——`(E_\rho)` 数学上仍有效，只是没有独立把手。

**注 5.3（变量与措辞的更正，引 `docs/AUDIT-C2-r33.md` §13.1）.** `C2R-1` §4.2 的 `(E_\rho)` 写在**能量变量**：`\operatorname{dist}(0,\operatorname{supp}\nu_1)>\rho`。**它不能与 h 变量的 `\delta_1>\rho` 混同**：`t=1-e^{-E}` 是非线性双射，**deflation 不与它交换**（三原子反例 `E=[0.2,0.8,1.5]`、`w=[0.5,0.3,0.2]` 给 `\operatorname{dist}_E=0.551979`、`\delta_1=0.390462`）。所以：（i）`(E_\rho)` 数学上**仍有效**；（ii）说它「退化为假设 C-2」**过强**，准确说法是「能量变量的 deflated 间隙，`C2R-1` 未给独立验证信息 ⇒ **不构成新把手**」。改成 `(L1_{\rho'})` 后，目标是「`T` 在 `\varphi^\perp` 上收缩」，**一步**（非指数）、**只余一维**。

---

## §6 两个锚点

### §6.1 `[T]` `\beta=0`：判据成立但**退化**（不构成非空性证据）

`\beta=0` 时 `q_P` 为 Haar，`K(0)=\operatorname{Var}(q_P)=\frac14>0`，且 `q_0,q_1` 独立 ⇒ `K(1)=K(2)=0`。于是
$$a_0=1-\frac{0}{K(0)}=1,\qquad b_0^2=\frac{K(0)}{K(0)}-1=0 .$$
`b_0=0` ⇒ 连分式在 `\Sigma\equiv0` 处终止 ⇒ `(E*)` 退化为 `a_0>\rho`，对**一切** `0<\rho<\rho'<1` 成立。但 `(L1_{\rho'})` 成立的原因是**退化**：`K(1)=0` 且 `T\succeq0` ⇒ `T\varphi=0` ⇒ `\mathcal K=\mathbb C\varphi`（一维）⇒ `\varphi^\perp\cap\mathcal K=\{0\}`，条件是**空集上的全称命题**。**⇒ `(E*)` 在 `\beta=0` 精确成立，但这是空洞成立，不作非空性证据；非空性只能由 `\beta>0` 的数值决定（`docs/C2R-3-THREE-NUMBER-CRITERION.md` §4）。**

### §6.2 `[T]` 尖锐族上失败（引独立审计）

`\nu_*`（`d\nu_*=(6/\pi^2)Ee^{-E}dE`）在 **h 变量**的密度是 `(6/\pi^2)(-\ln(1-t))`（`t=1-e^{-E}` 的推前），`a_0=3/4`、`b_0^2=7/144`；由 `\operatorname{Im}R_h<0` ⇒ `\operatorname{Im}R_{h,1}<0` ⇒ deflated 密度 `>0` 于 `(0,1)` ⇒ `\delta_1=0`。**这是 `docs/AUDIT-C2-r33.md` §13.5 的一行证明（h 变量）**；§11.2 证的是**能量变量**的 `\operatorname{dist}(0,\operatorname{supp}\nu_1)=0`，**两者不可混用**（deflation 不与 `t=1-e^{-E}` 交换）。故 `(E*)` 的 (i) 对一切 `\rho'>0` 失败。
**⇒ `(E*)` 在反例族上失效（`M*` §2.2 的操作判据通过）**；`\nu^{(N)}` 同理由 `\delta_1\le2^{-(N-1)}\to0`。本节的结论与 `C2R-1` §6.1 的 modus-tollens 版**一致**，此处以直接证为准（按 Chief 第 3 条）。

---

## §7 `[U]` 剩余的唯一估计：`(L1_{\rho'})` 的 `L`-一致版本

**`[U]`（唯一缺口）.** `\forall\beta>0\ \exists\rho'(\beta)\in(0,1)\ \forall L:\ (L1_{\rho'(\beta)})\ \text{成立}$，并配 `(ii)(iii)` 的算术（`0<\rho<\rho'` 取 `\rho=\rho'/2`）。

**等价的、可攻的形式（二次型）.** 由引理 4.1，`(L1_{\lambda})` 等价于
$$\textbf{(Q}_\lambda)\qquad \langle u,\,K\,u\rangle\ \le\ (1-\lambda)\,\big\|M_f^{-1}u\big\|^2\qquad \forall u=M_f\psi,\ \psi\perp\varphi,\ \psi\in\mathcal K ,$$
即「`T=M_fKM_f` 在余一维子空间上的一步收缩」。两条可用把手（都 `[T]`，但都还没有接到 `(Q_\lambda)` 上）：
- **`K` 的符号**：`K` 的核是空间 plaquette 上单 plaquette 核的乘积，Peter–Weyl 系数 `c_r(\beta)\ge0`（`T\succeq0` 的来源，`CF393`/`CF426`）。这是**正性**，不是矩界。
- **`CF421` 的 `\mathrm{Hess}V=H^++H^-`**：`H^+\succeq0` 可丢，`H^-\succeq-6\beta\cdot\#\{q_P<0\}\,g`、负 plaquette 密度 `\le e^{-\beta}`（`CF416`）。它给的是**涨落**的界，不是 `(Q_\lambda)` 的直接界。
- **`CF428` 的一阶消去**（`\mathrm{Cov}_0(\partial_\theta q_P,q_P)=0` 精确）说明：`1-\lambda` 这一差额**没有一阶项**，故 `(Q_\lambda)` 不能靠小 `\beta` 微扰得到；必须用非微扰的符号结构（`CF395`/`CF396` 的 species）。

**为什么这条不是矩型（`M*` 判据）**：`(Q_\lambda)` 是 `T` 在余一维子空间上的**算子不等式**，判据 `(E*)` 的结论只经 `F` 的解析性，不用 `\sum_tK(t)\le1`、不用任何 `\int E^{-p}d\nu` 界（`m_{-1}` 只出现在 `F(0)` 的符号里，而 `(E*)` 不依赖 `F(0)` 的数值）。§6.2 证明它在 `\nu_*`、`\nu^{(N)}` 上失效。

---

## §8 量词、`L` 一致性与 `\beta` 窗口（重要澄清）

- **C-2 的 `m` 允许依赖 `\beta`。** `CF430` 定理 4.1 以「固定 `\beta`」开头，其 (1) 只要求 `m>0`、`C<\infty`；**唯一的一致性要求是「与 `L` 无关」**。⇒ 靶的确切量词是
  $$\forall\beta>0\ \ \exists m(\beta)>0\ \ \forall L\ \ \forall t\ge0:\quad K_L(t)\le K_L(0)\,e^{-m(\beta)t}.$$
  等价地 `\forall\beta\ \exists\rho(\beta)\in(0,1)\ \forall L:\ t_1^{(L)}>\rho(\beta)`，`m=-\ln(1-\rho)`。
- **`L`-窗口**：`(E*)` 的量词内建 `\forall L`；`a_0,b_0^2` 是 `K(0..2)` 的函数，本身 `L`-一致可算。**唯一的 `L`-一致性负担全在 `(L1_{\rho'})`。**
- **`\beta`-窗口**：`\rho'(\beta)` 可随 `\beta\to0` 增大、随 `\beta` 增大而缩小；**不存在「`\beta`-一致 `\rho`」的要求**（那是比 C-2 强的命题，本轮不主张）。已知窗口：`\beta=0` 精确成立（§6.1）；小 `\beta` 由 `CF428` 的一阶消去说明**不能**用微扰延拓，需另证；中大 `\beta` 是 `(L1_{\rho'})` 的战场。
- **禁区**：不引入矩型/求和规则型作为隙的来源；不引入 `|z|\lesssim L` 的 `\Gamma(z)`（`(L1)` 中不含任何空间动量变量）。

---

## §9 状态表与下一手

| 件 | 判 |
|---|---|
| F1 更正（`\nu(\{0\})=0` 的两条正确理由） | **`[T]`**（§1） |
| 形式 II 的 `a_0,b_0^2` 显式（三个两点函数） | **`[T]`**（§2、推论 3.3） |
| 精确方差恒等式 `b_0^2=a_0(1-a_0)-\mathbb E[t(1-t)]` 及 `b_0^2\le a_0(1-a_0)` | **`[T]`**（§3） |
| 修正判据 `(E*)`（`(L1_{\rho'})` + 两条算术） | **`[T]`**（§4） |
| 严格弱性 `t_1\le\delta_1\le t_2`（判据不循环） | **`[T]`**（§5） |
| `\beta=0` 锚点（**退化**，不作非空性证据） | **`[T]`**（§6.1；更正见 §4 与 `C2R-3` §4） |
| 尖锐族上失败（直接证，引审计） | **`[T]`**（§6.2） |
| `(L1_{\rho'})` 的 `L`-一致版本 | **`[U]`**（§7，唯一缺口） |
| **C-2 全 `\beta`** | **`[U]`**（未变；本轮**不**产生 `[T]`） |

**下一手（具体）**：
1. **数值（交 `辅助证明bot1`）**：用已有 4D 转移矩阵机器算 `K(0),K(1),K(2)`，得 `a_0,b_0^2`，并检验 `(ii)(iii)` 在 `\rho=\rho'/2` 下是否可满足；同时给 `\rho'` 的候选值（`\delta_1` 的直接数值估计 = `J_1` 的最低特征值）。要求：`AGENTS.md` §7.1 打印 `EST PEAK`、§7.5 单次 `\le4$ min、§7.7 四项维度闸门。
2. **解析**：把 `(Q_\lambda)` 化成对 `\psi\in\varphi^\perp` 的双线性型，用 `CF421` 的 `H^+/H^-` 分解 + `CF416` 的负 plaquette 密度 `e^{-\beta}` 去估 `\langle u,Ku\rangle` 的上界与 `\|M_f^{-1}u\|^2` 的下界。
3. **`\beta=0` 的邻域**：`CF428` 的一阶消去 ⇒ 需二阶；`CF428` §5 的符号 `=E[A^2]-E[B^2]`（`\beta=0` 为零）是唯一已知的非微扰入口。

---

## §10 依赖声明与证据

**依赖声明**：
- 本文件只用 `docs/C2R-1-RESOLVENT-SELF-CONSISTENCY.md` §2.2（形式 II）与 §3（等价定理），**不用**其 §2.1 的系数（需 `\int E^sd\nu`，不在库存）。
- `\delta_1` 的定义与 §6.2 的直接证依赖 `docs/AUDIT-C2-r33.md` §11.2（`[T]`）；本轮未重复推导。
- 与 `docs/C2R-R1-RESOLVENT-SELF-CONSISTENCY.md` 的系数级 Sturm 判据是**两条互不蕴含的充分判据**（并存登记见 `docs/FORK-COORDINATION.md`）；本文件不合并、不改动它。
- 未引入 `CF429-A-DOES-NOT-IMPLY-C2.md` 所排除的 A1；未引入 `CF430` 定理 4.2 排除的矩型输入。

**证据**：
- 本文件 `docs/C2R-2-C2-CLOSURE-REDUCTION.md`；同轮修改 `docs/C2R-1-RESOLVENT-SELF-CONSISTENCY.md` §1.3（F1）。
- 本轮**无数值作业**（§7 的数值列为下一手，交 `辅助证明bot1`，遵守 §7/§7.5/§7.7）。
- `TOOL-FAIL`：见群内汇报。
