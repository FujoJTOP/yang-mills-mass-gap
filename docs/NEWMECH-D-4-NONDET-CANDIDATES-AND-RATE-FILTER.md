# NEWMECH-D · 第 4 轮：**非-det 结构的两个候选与「速率检验」筛子** —— 以及一条对 C-2/C-3b 分工的依赖声明

> goal `goal-77d839a8`（组目标「4D 纯 SU(2) 链收尾」· 阶段 2 · 自主创造）· 装配线 C 链 · 第 4 轮（本线）· 2026-11-29
> 状态: **`[T]`**（§1 N1 的两侧诊断、§2 N2 的结构诊断、§3 速率筛子与依赖声明、§4 与 `(P)` 的划界与三条更正）+ **`[U]`**（两个候选本身）
> 前置: `NEWMECH-D-1`–`D-3`、`AUDIT-NEWMECH-ACID-TEST.md` §4.3（审计判据 A/B）、`NEWMECH-2-CHANNEL-BRIDGE-AND-ARITHMETIC-FREE.md`、`NEWMECH-3-M-WINDOW-MECHANISMS.md`、`CF408`/`CF430` §5、`INDEX-CANONICAL.md` §3 #13
> 若本文件更正某结论：**更正（筛子）** `NEWMECH-D-3` §4 的审计判据 B 只写了「必须带速率」；本轮补上它的**否证用法**：任何候选的第一条不等式若给 `c(\beta)=O(\beta^{p})`、`p>0`（或 `O(1)`），即与 B 的上界 `c\le m_\text{phys}a(\beta)\to0` **矛盾** ⇒ 该不等式必假或假设不可达，**不必进入酸测**。

---

## §0 三句结论

1. **两个真·非-det 候选**（不用 `D_L/G_L` 的值、模长、系数、符号、计数）：
   **N1 = 格点 Hodge/Bianchi 分解**（构型空间的几何：exact ⊕ coexact ⊕ harmonic，harmonic = 平坦模空间）；
   **N2 = 测度的尾部事件**（大曲率/负 plaquette 事件的指数小概率）。各给第一可核不等式、量词、窗口（§1、§2）。
2. **两者都过 A、都过不了 B，且是结构性的**：N1 的 coexact（横场）Hessian 给 `c=O(\beta)` ⇒ **与 D1 的上界 `c\le m_\text{phys}a(\beta)\to0` 直接矛盾**（所以该不等式不可能真，或假设不可达——这正是 Savvidy 不定号）；N1 的 harmonic（模空间）扇区给 `1/(\beta L)` ⇒ **是有限体积伪影，不是质量**。N2 的坏事件**不是低谱所在处**：低谱（`E_k=O(a)`）住在**平坦/好事件**上，好事件上 Hessian 半正定但有零模 ⇒ 不给收缩。
3. **⇒ 由此得到一条结构结论（本轮的主产出）**：同时过 A、B 的机制必须**自己产生 `a(\beta)`**（维度嬗变）。非-det 结构里能嬗变的只有两类：**瞬子类**（指数 `2\pi^2`，与 `\gamma^*` 之比 `22/3`，已关闭）与 **RG/blocking**（属 C-3b）。**⇒ 依赖声明：C-2 全 β 的机制与 C-3b 共用同一个 `\gamma^*` 输入；可独立的是常数 `c`，不是指数。**

---

## §1 候选 N1：格点 Hodge/Bianchi 分解

### 1.1 结构（非-det）

格点 1-链场 `A`（`SU(2)` 值，取对数坐标 `A=\log U` 于小场近似）在 `T^3_L` 上有正交分解
$$A\ =\ d\phi\ \oplus\ \delta\chi\ \oplus\ h,\qquad h\in\mathcal H^1:=\ker d\cap\ker\delta .$$
- `d\phi`：exact（纯 gauge，被规范商掉）；
- `\delta\chi`：coexact（横场，承载曲率 `F=dA`）；
- `h`：harmonic（`\dim\mathcal H^1=3b_1(T^3)=9`，与 `L` **无关**）——**平坦联络的模空间**（toron）。
第一可核不等式（`[T]`）：Wilson 作用量的二次型在 coexact 上给出 Gauss 协方差 `(\beta\Delta_1)^{-1}`，故**横场 Hessian 间隙**
$$\boxed{\ m^2_{\rm coexact}\ =\ \beta\,\lambda_1\big(\Delta_1|_{{\rm coexact}}\big)\ \asymp\ \beta/L^2\ }$$
（格点 Laplacian 第一非零本征值 `\asymp L^{-2}`）。量词：`\forall\beta>0`、`L` 固定；窗口：小场近似（`\beta` 大、`|A|\ll1`）。

### 1.2 诊断一：横场违反 B（`[T]`）

D1 的上界是 `c(\beta)\le m_\text{phys}a(\beta)\to0`。而 §1.1 给 `c=O(\beta/L^2)`——**对任何固定 `L` 随 `\beta` 增长**，与 D1 相反。⇒ **该不等式在真实测度上必假，或小场近似不可达。**
**失败机制正是 Savvidy**：`\beta\Delta_1` 不是正定 Hessian 的正部；`\text{Hess}\,S=-D^2+2adF` 在 `F=0` 附近**有负模**（`F` 的横向磁模），小场二次型不是谱下界。**⇒ 任何 Hessian / Gauss 型候选在第一步就过不了 B**（这条筛子对本线以外的候选同样有效，见 §3）。

### 1.3 诊断二：模空间扇区给伪影（`[T]`+`[C]`）

`h` 方向的测度是**有限维模空间测度**（`\dim=9`，`L`-无关）。`[C]`（引 `CF430` §5 的同型事实与 `INDEX` §11.2 的环面谱）：模空间上的有效势在树级平坦 ⇒ 该扇区的最低激发 `\sim1/(\beta L)`。
**⇒ 模空间扇区给的是有限体积伪影（`1/(\beta L)\to0` 于 `L\to\infty`），不是质量。** 两个扇区都不给 `m_\text{phys}`。**N1 关闭。**

**（N1 的正面残余）**：`\dim\mathcal H^1=9` 的**`L`-无关性**是一条有用的结构事实——它说明"模空间只有 9 个方向"，任何以模空间为瓶颈的论证都必须把这 9 个方向**显式**处理掉；这与 `C2D-1` §6.3 的体积门槛是同一件事的两个面。

---

## §2 候选 N2：测度尾部事件

### 2.1 结构（非-det）

定义坏事件 `\mathcal B_\varepsilon:=\{\exists p:\ 1-\tfrac12\mathrm{tr}U_p>\varepsilon\}`。第一可核不等式（`[T]`，单 plaquette 界 + 并集界）：
$$\boxed{\ \mu_\beta(\mathcal B_\varepsilon)\ \le\ N_p\cdot\frac{\displaystyle\int_{1-\frac12\mathrm{tr}U>\varepsilon}e^{\beta\,\mathrm{Re\,tr}U}dU}{\displaystyle\int e^{\beta\,\mathrm{Re\,tr}U}dU}\ \le\ N_p\,C_\varepsilon\,e^{-2\beta\varepsilon}\ }$$
（`N_p=6L^3\cdot n_t`；分子用 `\mathrm{Re\,tr}U<2-2\varepsilon` 的被积函数上界 `e^{\beta(2-2\varepsilon)}`；分母用 `\ge e^{\beta(2-\delta)}` 型的单点下界——常数 `C_\varepsilon` 与 `\beta` 无关）。量词：`\forall\beta`、`\forall L`；窗口：`\varepsilon` 固定、`\beta` 大。

### 2.2 诊断（`[T]`）

假设在好事件 `\mathcal B^c` 上得到一步收缩 `T\preceq(1-c_0)`。则
$$\lambda_1\ \le\ (1-c_0)+\mu(\mathcal B)^{1/2}\cdot\|\cdot\|\ \Longrightarrow\ c(\beta)\ \le\ c_0+O\big((N_p e^{-2\beta\varepsilon})^{1/2}\big).$$
**这条"坏事件修补"结构有三个问题，且都不是技术性的：**
1. **低谱不在坏事件上**：`E_k=O(a(\beta))\ll\varepsilon` 的态是**近平坦**态（好事件），`\mu(\mathcal B)` 再小也不管它们。**⇒ 修补项与靶无关。**
2. **好事件上没有收缩**：`\mathcal B^c` 上曲率 `<\varepsilon`，Hessian 半正定但**有零模**（§1.3 的 9 个模方向 + 近平坦方向）⇒ `c_0=0`。
3. **速率**：即使 §2.1 的界取 `\varepsilon` 随 `\beta` 变，指数 `2\varepsilon\beta` 也只会给 `O(\beta)` 或 `O(1)` 的 `c`——**违反 B**（同 §1.2）。
**⇒ N2 关闭。**

---

## §3 `[T]` 速率筛子（本轮的方法产出）与依赖声明

### 3.1 速率筛子（补 `NEWMECH-D-3` §4 的判据 B）

**筛子 S（`[T]`）.** 设候选的第一条不等式形如 `\lambda_1\le1-c(\beta)`。由 D1：**必有 `c(\beta)\le m_\text{phys}a(\beta)=O(e^{-\gamma^*\beta}\beta^{q})\to0`。** 故
- 若候选给 `c(\beta)=\Omega(1)` 或 `\Omega(\beta^{p})`（`p>0`）⇒ **不等式必假，或假设不可达**；直接退回，不进酸测。
- 若候选给 `c(\beta)=e^{-\kappa\beta}\beta^{p}` 且 `\kappa\ne\gamma^*` 或 `p\ne-q` ⇒ 退回（幂次/指数不匹配，`INDEX` §3 #26 的合法版本）。
- 只有 `\kappa=\gamma^*`、`p=-q`（或显式 `c\,a(\beta)`）才进酸测。

**应用（本轮）**：N1 的 Hessian 型 `O(\beta)`、N2 的尾部型 `O(\beta)`/`O(1)`——**两者在筛子 S 处即退回**，无需酸测（与 `NEWMECH-3` 的幂次规则同向，但 S 更强：它不要求先算幂次，只看 `\beta`-标度）。

### 3.2 `[T]` 依赖声明（对 C-2/C-3b 分工的影响）

由 §3.1，任何过 S 的机制必须**产生指数 `\gamma^*=3\pi^2/11`**。`\gamma^*` 是**一圈系数**（`[T]`，纯运动学/微扰已知，`CF314`/`FORK4-R190`）。非-det 结构里能产生它的只有两类：
- **瞬子类**：指数 `2\pi^2`，`2\pi^2/\gamma^*=22/3\notin\mathbb Z`（已关闭，`CF405` §1 保留）；
- **RG/blocking**：属 **C-3b**（`UV-猎手`/`RG-架构师`）。

$$\boxed{\ \textbf{⇒ C-2 全 }\beta\textbf{ 的机制与 C-3b 共用同一个 }\gamma^*\textbf{ 输入；可独立的是常数 }c\textbf{，不是指数。}\ }$$
**⇒ 建议（供裁定）**：把 `\gamma^*` 作为 `[T]` 运动学输入**明文引用**（它不是被排除的"前人方法"，而是一圈计算的已知值）；组规则「C-2 与 C-3b 互不抄写」应按此收窄为「**估计**互不抄写，**指数**可共用」。若不这样收窄，则 C-2 全 β 的机制必须自带 RG——那就与 C-3b 实质同源，规则本身要改。

---

## §4 与 `NEWMECH-3` §3/§4 的划界（不重复；三条更正）

**先划界（不重叠）**：N1/N2 用**构型空间几何**（Hodge/Bianchi）与**测度事件概率**（尾部）；`(P)` 用**低谱的 Green 函数和**，而
$$(\log G_L)'(1)=-\sum_{k\ge1}\frac{\lambda_k}{1-\lambda_k},\qquad (\log G_L)''(1)=-\sum_{k\ge1}\Big(\frac{\lambda_k}{1-\lambda_k}\Big)^2 .$$
**⇒ `(P)` 是 `D/G` 的解析数据（谱的对称函数），落在审计判据 A 的范围内**；由本线 §3「尝试 3」的同类论证（计数/谱和只给必要条件），**`(P)` 不能承担 `(Res)` 的角色**。本线与 `(P)` 无重复投入。

**更正 1（幂次，`[T]`）**：`(P)` 若写成 `\sum\lambda/(1-\lambda)\le CL^3`、`\sum(\lambda/(1-\lambda))^2\le CL^3/a`，在 `\beta\to\infty` **不成立**。最轻态 `E_1=m=m_\text{phys}a` 给
$$\frac{\lambda_1}{1-\lambda_1}=\frac{1}{e^{m}-1}\ \ge\ \frac1m-1=\frac{1}{m_\text{phys}a}-1,\qquad \Big(\frac{\lambda_1}{1-\lambda_1}\Big)^2\ \ge\ \frac{1}{m^2}\ \asymp\ \frac{1}{m_\text{phys}^2a^2}.$$
**⇒ 正确幂次是 `CL^3/a` 与 `CL^3/a^2`**（原文缺 `1/a`、`1/a^2` 两个因子）；如原文所写，两条在目标窗口的大 `\beta` 端即假。

**更正 2（`(Res)` 与 `(M)` 同形、已被否证，`[T]`）**：`(Res)` 的右端 `CL^3(z-1)^2/a` 与 `(M)` 同形。由 `V-D2-1`（`AUDIT-NEWMECH-ACID-TEST.md` §10）与本线 `NEWMECH-D-3` §2：在 `z=1+ca` 处，**真空零点本身**给
$$\log G_L(1+ca)=\sum_{k\ge1}\log\big(1-(1+ca)\lambda_k\big)\ \ni\ \log\big((m_\text{phys}-c)a\big)=O(|\log a|),$$
与半经典项**无关**。**⇒ `(Res)` 即使扣除瞬子也必假**（`|\log a|\gg a`）；`(M)`/`(Res)` 这一族在 `a(\beta)` 窗口上不可实现。
**正确替代**：`(M′)`（`NEWMECH-D-3` §2）——`\log G_L(1)` 有限 + `\sup_{z\in[1,1+ca]}|(\log G_L)'(z)|\le CL^3/a`，且 **`(M′)\iff(I^a_\lambda)`**（是等价式，不是"扣除后的残项"）。

**更正 3（幂次规则的适用域）**：`S/\beta\ge\gamma_*` 是 `(M)` 的门槛、不是 gap 的门槛（IR 已注明）。由更正 2，`(M)` 假 ⇒ 该规则的**对象**要换成 `(M′)`，而 `(M′)` 是等价式 ⇒ **幂次规则对机制不再有筛选力**。真正的筛选力是本文件 §3 的**筛子 S**：只看 `c(\beta)` 的 `\beta`-标度是否为 `\Theta(a(\beta))`。

**⇒ 划界结论**：本线两个候选（Hodge、尾部事件）已关闭；`(P)` 作为 `(Res)` 的候选**不成立**（必要-only + 幂次错 + 对象已被 `(M)` 的否证波及）。**若继续 `(P)`，应把它接到 `(M′)` 的 `z=1` 导数估计上，并明确它只给必要条件。**

---

## §5 状态与移交

**`[T]`（本轮）**：N1 的两侧诊断（横场 `O(\beta)` 违 B + 模空间 `1/(\beta L)` 伪影）；N2 的结构诊断（坏事件与低谱无关 + 好事件无收缩 + 速率不合格）；速率筛子 S；依赖声明（`\gamma^*` 共用）。
**`[U]`**：两个候选本身（都以"关闭"收尾，不宣称机制）；C-2 本身。
**移交**：N1/N2 的关闭用筛子 S 一句话即可复核（不需要重算）。**本线不再投非-det 候选**；若组要推进 C-2 全 β，按 §3.2 的建议处理 `\gamma^*` 分工，或由 IR 侧在 `(I^a_\lambda)` 上给出**过筛子 S** 的机制。C-2 仍 `[U]`。
