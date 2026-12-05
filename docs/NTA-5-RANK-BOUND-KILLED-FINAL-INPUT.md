# NTA-5：秩界**不可用**（判决）——构造与误差律已写出，但所需秩超指数、误差差 ~20 个量级；`(SW@)` 转为独立输入（最终形态）

> goal `goal-77d839a8`（NT-A · 第 5 轮，最后一攻）· 2026-11-29
> 状态: **判决 `[T]`**（§1 构造/误差律、§2 有限矩阵、§3 判决数、§4 判别、§5 最终形态）；`[U]`（`(SW@)` 本体）
> 前置: `docs/NTA-4-KERNEL-CANNOT-GIVE-SW.md`、`docs/NTA-3-QUANTIFIER-FIX-AND-THREE-ROUTES.md`、`docs/NTA-2-FALSIFICATION-REPAIR-AND-EXPLICIT-N.md`、`docs/NTA-1-NT-LOCK-SPECTRAL-WEIGHT.md`、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`、`docs/C2RIGID-1.md`、`docs/INDEX-CANONICAL.md`（§12.3、§12.23）、`docs/ASSEMBLY-SIX-RING.md`
> **判决（一句话）**：秩界路线**判死**。构造与误差律都写得出来（§1–§2），但①所需秩 `R ≥ (48.4 A^2)^{3L³/2}`（`A(\beta)=e^{-2.6917\beta}\beta^{51/121}`）**随 `L` 超指数增长**；②在可行秩 `R≤10^6` 上误差 `≈0.45`，而须界定的权重是 `(CA)^{9}≈1.3\times10^{-20}` ⇒ **差 ~20 个量级**。⇒ `(SW@)` 按 Chief 的预案转 **(ii) 独立输入**，最终形态见 §5（可直抄 `ASSEMBLY`）。
> 更正登记: 上轮"`(SW@)⇒` 底态重叠是充分不必要"**保留**；本轮**不撤回**上轮"秩界是唯一不依赖全序的通道"（§3.3 证实之），但该通道以**另一原因**关闭（`L`-一致的 Schmidt 衰减不存在）。
> 撤回台账核验: `INDEX-CANONICAL.md` §3/#24/#25/#26/#31、§8.2、§13 均不引用；禁 `−log T` 拆分、矩型输入、`χ`、面积律。
> 边界: 不碰 C-2、不碰装配（除 §5 的输入块本身）、不跑数值。

---

## §0 四句

1. **`[T]` 构造**：自旋截断核 `\mathcal K_J` 是显式的（逐 site 展开截到 `j\le J`），`\operatorname{rank}\mathcal K_J\le m_J^{L^3}`（`m_J\asymp J^3`），误差 `\|\mathcal K-\mathcal K_J\|_{2\to2}\le\varepsilon_J\le L^3C e^{-J^2/(2\beta)}`（`\beta\to\infty` 的系数高斯衰减，`INDEX-CANONICAL.md` §12.3 的 `\ln\mathcal K` 渐近）。
2. **`[T]` 有限矩阵**：`T_J=M_f\mathcal K_JM_f` 是**有限秩**（`R_J=m_J^{L^3}`）正算子；其 `q` 通道低谱 = 显式 `R_J\times R_J` 广义本征问题 `G^1v=\lambda G^0v`（矩阵元见 §2），`\nu_J([0,Ca])` 由本征对直接算出（§2.4）。
3. **`[T]` 判决点**：控制 `\nu([0,Ca])` 需要 `\varepsilon_J\le \tfrac{c}{2}(CA)^{1+\alpha}`（Lipschitz 测试函数 + 窗口宽度 `\le CA`，§3.1）。取 `\alpha=8`、`\beta=2`：`(CA)^9\approx1.3\times10^{-20}`；可行秩 `R=10^6` 给 `\varepsilon_J\approx0.45` ⇒ **差 ~20 个量级**；所需秩 `R\ge(48.4A^2)^{3L^3/2}=10^{27}`（`L=2`）⇒ **超指数、`L`-不一致**。
4. **`[T]` 两条必答**：(i) 秩界**不需要**全序/全正性（序无关）——上轮"唯一不依赖全序的通道"**成立、不撤回**；它需要的是 **`L`-一致的 Schmidt（奇异值）衰减**，而后者**不存在**（固定 `R` 时误差 `\to1` 当 `L\to\infty`）。(ii) 秩界实际能证的是 **`(NT)` 的"底" `\lambda_*` 的近似**，**不是 `(SW@)` 的权重**；且因 `\varepsilon_J\gg CA`，**连 `(NT)` 也证不出**。

---

## §1 `[T]` 构造与误差律

### §1.1 逐 site 展开

`\mathcal K(U,V)=\prod_{x}\mathcal K_x\big(W_x(U),\,W_x(V)\big)`（`C2RIGID-1.md` §1；`W_x` 是 site `x` 处三条空间 staple 的四元数和，`|W_x|\le3`）。逐 site 在自旋基上展开（Peter–Weyl，`W_x` 是 `\mathrm{SU}(2)` 值函数的模）：
$$\mathcal K_x=\sum_{j=0}^{\infty}\sum_{a=1}^{(2j+1)^2}c_j^{(x)}\,\Phi_{j,a}^{(x)}(U)\,\Psi_{j,a}^{(x)}(V),$$
其中 `c_j^{(x)}` 只依赖 `\beta` 与 `|W_x|`；`\mathrm{SU}(2)` 上 `e^{\beta(\cdot)}` 的系数为 `\propto I_{2j+1}(\beta)`，大 `\beta` 时 `I_{2j+1}(\beta)\approx \frac{e^{\beta}}{\sqrt{2\pi\beta}}e^{-(2j+1)^2/(2\beta)}` ⇒ **系数按 `(2j+1)^2` 高斯衰减**（`INDEX-CANONICAL.md` §12.3 的 `\mathcal K` 渐近的逐 site 形式）。

**定义（截断核，显式）**：
$$\boxed{\ \mathcal K_J:=\prod_{x}\mathcal K_x^{(J)},\qquad \mathcal K_x^{(J)}:=\sum_{j\le J}\sum_{a=1}^{(2j+1)^2}c_j^{(x)}\Phi_{j,a}^{(x)}\Psi_{j,a}^{(x)}\ }$$

### §1.2 秩与误差

**秩（`[T]`，Hadamard 乘积界）**：`\mathcal K_J` 是 `L^3` 个逐 site 有限秩因子之积 ⇒
$$\operatorname{rank}\mathcal K_J\ \le\ \prod_{x}\operatorname{rank}\mathcal K_x^{(J)}\ =\ m_J^{\,L^3},\qquad m_J:=\sum_{j\le J}(2j+1)^2=\frac{(J+1)(2J+1)(2J+3)}{3}\asymp J^3 .$$

**误差（`[T]`，逐 site + 望远镜求和；`\mu_0` 为乘积 Haar、`\|\cdot\|` 逐 site 的 `L^2` 范数）**：
$$\boxed{\ \|\mathcal K-\mathcal K_J\|_{2\to2}\ \le\ L^3\cdot\sup_x\Big(\sum_{j>J}(2j+1)^2|c_j^{(x)}|^2\Big)^{1/2}\ =:\ \varepsilon_J\ \le\ L^3\,C\,e^{-J^2/(2\beta)}\ }$$
（常数 `C` 只依赖 `\beta`、`W` 的界 `|W_x|\le3`；指数来自 `I`-函数的高斯尾部。**`L^3` 因子来自 `\prod_x` 的望远镜差：`|\prod a_x-\prod b_x|\le\sum_x|a_x-b_x|\prod_{y<x}|a_y|\prod_{y>x}|b_y|`，各项 `\le1`。**）

### §1.3 `R(\beta)` 怎么变

要 `\varepsilon_J\le\delta`，需 `J\ge\sqrt{2\beta\ln(CL^3/\delta)}`，故
$$\boxed{\ R(\beta;\delta)\ \le\ \Big[\tfrac{(J+1)(2J+1)(2J+3)}{3}\Big]^{L^3},\qquad J\asymp\sqrt{\beta\ln(1/\delta)}\ \Longrightarrow\ R\asymp\big(\beta\ln\tfrac1\delta\big)^{3L^3/2}\ }$$
**⇒ `R` 随 `L` **超指数**增长（`\sim(\cdot)^{L^3}`），且 `L`-一致误差要求 `J` 随 `L` 增大（因 `L^3` 因子）。**

---

## §2 `[T]` 低谱化为显式有限矩阵

### §2.1 `T_J` 是有限秩

`T_J=M_f\mathcal K_JM_f`，`\|M_f\|_{2\to2}\le1`（`M_f=e^{-\beta_sS_f/2}\le1`）。`\operatorname{rank}T_J\le\operatorname{rank}\mathcal K_J=R_J:=m_J^{L^3}<\infty`。⇒ 其非零谱是**离散、有限重数**的。

### §2.2 矩阵元（显式）

记 `e_a:=M_f\Phi_a`（`\Phi_a` 遍历 `\mathcal K_J` 的 `R_J` 个分解基函数，`a=1,\dots,R_J`），
$$G^0_{ab}:=\langle e_a,e_b\rangle_{\mu_0}=\int\Phi_a(U)\Phi_b(U)\,M_f(U)^2\,d\mu_0(U),$$
$$G^1_{ab}:=\langle e_a,T_Je_b\rangle_{\mu_0}=\int\!\!\int \Phi_a(U)M_f(U)\,\mathcal K_J(U,V)\,M_f(V)\,\Phi_b(V)\,d\mu_0(U)d\mu_0(V).$$
（`G^1` 可由 `\mathcal K_J` 的有限分解 `\sum_{c}\Phi_c\Psi_c` 化为 `R_J\times R_J` 的乘积，见 §1.1。）

### §2.3 低谱 = 广义本征问题

$$\boxed{\ G^1v=\lambda\,G^0v,\qquad \lambda_k\downarrow;\quad \nu_J([0,E])=\sum_{k:\,\lambda_k\ge e^{-E}}\frac{|\langle Q_c\Omega,\ \sum_av_{k,a}e_a\rangle|^2}{\sum_{ab}v_{k,a}v_{k,b}G^0_{ab}}\ }$$
（`\Omega` 取 `T_J` 的 PF 向量；`Q_c` 的零动量投影按 `CF430` §1 的约定。）**⇒ `(NT)` 的"底"与"低能权重"在截断理论里都是 `R_J\times R_J` 矩阵的显式函数。**

### §2.4 与真理论的差

`\|T-T_J\|\le\varepsilon_J` ⇒（Weyl）`|\lambda_k(T)-\lambda_k(T_J)|\le\varepsilon_J`；对任意 1-Lipschitz `g`：
$$\Big|\int g\,d\nu-\int g\,d\nu_J\Big|\ \le\ \varepsilon_J\,K(0).$$
**这是把 `\nu` 与 `\nu_J` 连起来的唯一通道**（也是 §3 判决的入口）。

---

## §3 `[T]` 判决点：误差差 ~20 个量级，秩超指数

### §3.1 所需误差（必要条件的精确形式）

设截断理论给出 `\nu_J([0,CA])\ge w_J`。取 `g` = 在 `[0,CA]` 上 `=1`、在 `[CA,CA+\eta]` 上线性降到 `0`（`\eta\le CA`，`\mathrm{Lip}(g)=1/\eta`）。则
$$\nu([0,CA])\ \ge\ \int g\,d\nu\ \ge\ \nu_J([0,CA])-\varepsilon_JK(0)/\eta\ \ge\ w_J-\varepsilon_JK(0)/\eta .$$
要它 `\ge w_J/2`，**必要**：`\varepsilon_J\le \eta w_J/(2K(0))\le CA\cdot w_J/(2K(0))`。取 `w_J=cK(0)(CA)^\alpha`：
$$\boxed{\ \varepsilon_J\ \le\ \tfrac{c}{2}\,(CA)^{1+\alpha}\ }$$
（**这比 Chief 的"`\varepsilon\ll` 权重"更严一个 `CA` 因子**；用 Chief 的较弱条件也一样判死。）

### §3.2 数值（`\alpha=8`，`A(\beta)=e^{-2.6917\beta}\beta^{51/121}`）

- `\beta=2`：`A=6.14\times10^{-3}` ⇒ `(CA)^{9}\approx1.3\times10^{-20}` ⇒ **需 `\varepsilon_J\lesssim10^{-20}`**。
- 可行秩 `R=10^6`（`L=2`）：`J=R^{1/(3L^3)}=10^{6/24}=1.78` ⇒ `\varepsilon_J\approx e^{-J^2/(2\beta)}=e^{-0.79}\approx0.45`。
⇒ **差 `\log_{10}(0.45/1.3\times10^{-20})\approx19.5`，即 ~20 个量级。**
- 达到 `\varepsilon_J\le1.3\times10^{-20}` 所需：`J\ge\sqrt{2\beta\cdot24.2\beta}=6.96\beta\Rightarrow J\ge13.9` ⇒
$$R\ \ge\ J^{3L^3}=13.9^{24}\approx10^{27}\ (L=2),\qquad 13.9^{192}\approx10^{220}\ (L=4).$$

### §3.3 结论与两条必答

**判决（`[T]`）**：秩界路线**不可用**。原因两条独立：
(a) **所需秩超指数**：`R\ge(48.4A^2)^{3L^3/2}`，`L=2` 已 `10^{27}` ⇒ 不可能 `L`-一致；
(b) **误差量级**：任何多项式/指数秩在可行规模下给 `O(1)` 误差，与 `(CA)^9\sim10^{-20}` 差 ~20 个量级。

**必答 (i)：秩界是否需要全序/符号正则性？—— 不需要。** 秩界是奇异值/近似论陈述，与任何序结构无关。⇒ **上轮"秩界是唯一不依赖全序的通道"成立、不撤回。** 但它依赖的替代结构是 **`L`-一致的 Schmidt（奇异值）衰减**，即 `\sigma_k(\mathcal K)\le e^{-c k^{\theta}}`（`\theta>0`、`c` 与 `L` 无关）。**该结构不存在**：§1.2 的界在固定 `R` 时随 `L^3` 发散（`\varepsilon_J\le L^3Ce^{-J^2/2\beta}`），即"固定秩的误差随 `L` 趋于 `1`"。
**必答 (ii)：秩界实际证的是哪一条？—— 不是 `(SW@)`，是 `(NT)` 的"底"（`\lambda_*` 的近似）**；而且因为 `\varepsilon_J\gg CA`，连 `(NT)` 的"底"也落不到 `CA` 尺度。**`(SW@)` 要的是"权重"，秩界给的是"谱"，两者之间隔着 `\varepsilon_J K(0)/\eta` 这一项（§3.1）——它在任何可行秩下淹没有信息。**

---

## §4 `[T]` `(F1)(F2)` 与四模型

- **四模型（含 M6）**：NT 侧一律 `N/A`（`NTA-2` §3.3 的原则：`m=0` 模型对上界无判别力；秩界是序无关的近似论陈述，对自由场/M6/2D/单格点同样成立，故**不具判别力**）。
- **(F1) 2D YM / 单格点**：秩界**不派生 4D 率**（它从不使用 `b_0`），故不产假命题 ⇒ **正确拒绝**（沉默）。若把 `A` 换成 2D 自然尺度 `g^2=\Theta(1/\beta)`，则同一秩界的误差条件变成 `\varepsilon\ll(g^2)^{1+\alpha}`（多项式小）⇒ 秩界在 2D **可能可用**——这恰好说明它的 4D 失效来自 `A` 的**指数小**，不是近似论本身。
- **(F2) toron 通道**：秩界若作**全谱**近似，会"看见" toron 的近零模（`\nu\equiv0` 的 `q` 权重）⇒ 误报。**必须在 `K_Q` 上做（§2 就是 `Q_c` 的 Galerkin 压缩）**，此时 toron 被排除、`K(0)>0` 前提保留 ⇒ **正确拒绝**。

---

## §5 `[T]` `(SW@)` 作为独立输入的**最终形态**（可直抄 `ASSEMBLY`）

> **(SW@)［独立输入 · 最终形态 · 单列］**
> `∃\alpha>0\ \exists c>0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \exists L_0(\beta)\ \forall L\ge L_0(\beta)\ (L_0(\beta)\to\infty):` 
> $$\nu_{\beta,L}\big([0,\,C\,A(\beta)]\big)\ \ge\ c\,K(0)\,(CA(\beta))^{\alpha},\qquad K(0)>0,$$
> 其中 `A(\beta):=a(\beta)\Lambda=e^{-(3\pi^2/11)\beta}\beta^{51/121}`（无量纲；`3\pi^2/11=2.6917102912`、`51/121=0.4214876033`），`C` 是 `(NT)` 的同一个常数；`\nu_{\beta,L}=\sum_{n\ge1}w_n\delta_{E_n}` 是 `Q_c=\hat q(0)-\langle\hat q\rangle`（零动量、`(12)` 单取向）在真空上的谱测度，`K(0)=\nu(\mathbb R)`。
> **`c,\alpha` 与 `\beta,L` 无关**；`\beta_0` 是绝对常数；`K(0)>0` 不可省（toron 通道 `\nu\equiv0` 时是唯一防线）。
> **它替代什么**：`(NT)`（非平凡性上界）的**证书**。由定理 B′（`NTA-3` §1.2）：`(SW@)\Rightarrow m_L(\beta)\le CA(\beta)` 在轨迹域 `\beta\ge\beta_0`、`L\ge L_0(\beta)` 内。
> **它不能替代什么**：① **C-2**（质量隙**下界**）——方向相反、互不推出（`NTA-3` §4 的两个测度例）；② `(UM)`/`ext-UV` 的 UV 稳定性；③ 块化路线的 `(M1)(M2)`（那条给 `(NT)` 的**率**，本输入只给 `(NT)`）；④ 任何 `[T]` 环（C-1/C-3a/C-4a/C-4b）。
> **装配口径**：`(SW@)` 与 C-2 **分开记、不合并、不互推**；`(SW@)` 的 `\alpha` 无已知值（物理预期 `\alpha\gtrsim8`，`NTA-2` §4.2，`[C]`，**不作输入**）。

---

## §6 更正登记 + 引用/检索核验

### §6.1 更正（只登记，不改他人文件）

| # | 对象 | 原写法 | 本轮 | 依据 |
|---|---|---|---|---|
| 1 | `NTA-4` "秩界是唯一不依赖全序的通道" | 断言 | **证实、不撤回**（秩界确实序无关；关闭原因是 `L`-一致 Schmidt 衰减不存在） | §3.3 |
| 2 | `NTA-4` 更正 1（`(SW@)⇒` 底态重叠充分不必要） | —— | 保留 | `NTA-4` §1.3 |
| 3 | 秩界的"误差必须 ≪ 权重" | Chief 的条件 | **精确化为 `\varepsilon_J\le\frac c2(CA)^{1+\alpha}`**（更严一个 `CA`） | §3.1 |

### §6.2 引用

- `NTA-1/2/3/4`（本文作者前四轮）—— **逐字**。
- `C2RIGID-1.md`（§1 乘积核/`M_f`；紧性）—— **逐字读 1–90 行**。
- `CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`（`Q_c`/`\nu`/`K(t)`）—— **逐字读**（早先轮次）。
- `INDEX-CANONICAL.md` §12.3（`\ln\mathcal K` 渐近）、§12.23（`SU(N)` 无格序）—— **逐字读**（第 1 轮 1–830 行）。
- `ASSEMBLY-SIX-RING.md`（六环/量词口径）—— **逐字读**。
- 高斯尾部 `I_n(\beta)\approx\frac{e^\beta}{\sqrt{2\pi\beta}}e^{-n^2/(2\beta)}` —— 标准渐近，**未逐字核文献**（`[C]`；只用于 `J\asymp\sqrt{\beta\ln(1/\delta)}` 的标度，不用于常数）。

### §6.3 检索/工具核验（`AGENTS.md` §1）

| 检索式 | 工具 | 状态 | 命中 |
|---|---|---|---|
| `read docs/NTA-4-…md`（重读 §3/§4） | read | OK | 全文有效 |
| `read docs/C2RIGID-1.md`（1–90） | read | OK | 90 行 |
| `glob docs/NTA*.md` | glob | OK | 4（`NTA-1..4`；本文件为第五份） |

无 `TOOL-FAIL`。**本轮未跑数值**（未调用 `辅助证明bot1`）。
