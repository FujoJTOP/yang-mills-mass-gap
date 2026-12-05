# 构造性场论 · NEWMECH-1：**Birkhoff–Hilbert 机制** —— 严格正核 ⇒ 射影收缩 ⇒ `L²` 谱隙

> goal `goal-77d839a8` · 第 19 轮 · 2026-11-29
> 状态: **`[U]`**（本文件给一条**自主构造的 `[T]` 桥**：射影收缩 ⇒ `(I_λ)`；判据本身 `(B)` 仍 `[U]`。不宣称 C-2，不宣称 `(I_λ)`）
> 前置: `docs/C2R-10-PRODUCT-KERNEL-TAIL.md`（V-C10-1：核的**严格正性**与光滑性**未被使用**）、`docs/C2R-13-NONSYNC-COUPLING.md`（`T` 的 Gibbs 核、PF 相似核 `P`）、`docs/C2R-15-SECOND-ORDER-COMPENSATION.md`（`q_P` 与平坦方向）、`docs/C2R-16-FLAT-DIRECTIONS-ORTHOGONAL.md`（a.e. 与点态的等价，只作对照）
> 输入类核查: 本机制的**唯一输入**是「`p(x,y)>0` 且射影直径有限」——**不属于**矩型/求和规则、FKG/Chebyshev、Holley–Stroock、区域/单点条件 Poincaré、`CF402` 的 `e^{24β}`、Polchinski、`W₂` 点态/a.e.。**因此它是一条全新的输入类。**
> 若本文件推翻了某结论：无。

---

## §0 三句结论

1. **新桥（`[T]`）**：对**严格正**核 `p(x,y)>0`，定义**射影直径**
   $$\Delta:=\sup_{x,y,x',y'}\log\frac{p(x,y)\,p(x',y')}{p(x,y')\,p(x',y)}\ \in[0,\infty].$$
   若 `\Delta<\infty`，则**Birkhoff 收缩系数** `\kappa:=\tanh(\Delta/4)<1` 满足
   $$\mathrm{osc}(P^nf)\ \le\ \kappa^n\,\mathrm{osc}(f)\qquad\Longrightarrow\qquad \lambda_2(P)\ \le\ \kappa\qquad\Longrightarrow\qquad (I_\lambda)\ \text{以}\ \lambda=1-\kappa .$$
   端点：`\Delta=0`（`p` 秩一）⇒ `\kappa=0`（一步混合）；`\Delta=\infty` ⇒ 无结论。**证明只用 `p>0` 与 `\mathrm{Var}\le\tfrac14\mathrm{osc}^2`，与谱/矩/序/曲率都无关。**
2. **第一可核不等式**：
   $$\textbf{(B)}\qquad \forall\beta\ \exists\Delta_*(\beta)<\infty\ \forall L:\quad \Delta_L(\beta)\ \le\ \Delta_*(\beta).$$
   `[T]`：`(B) ⇒ (I_\lambda)` 以 `\lambda(\beta)=1-\tanh(\Delta_*(\beta)/4)>0`，**`L`-一致**，量词 `\forall\beta\exists\lambda(\beta)>0\forall L`。**⇒ `(I_\lambda)` 的 `L`-一致版被归约为一条纯**射影几何**估计。**
3. **`(B)` 在**全核**上不成立（`[T]`，§3）：对 Gibbs 核算得 `\Delta_L=\beta\,\|\Phi\|_{\rm proj}`，而 `\Phi` 是**广延**的（`\sim L^3` 个时间-plaquette）⇒ `\Delta_L\asymp\beta L^3` ⇒ `\kappa=\tanh(\Delta/4)\to1` **指数快** ⇒ Birkhoff 在全空间上撞**体积墙**（与 Doeblin 同址，但**显式可算**）。⇒ 需要**局部化**：§4 给出两条修复与它们各自的第一可核不等式。

---

## §1 机制与桥（`[T]`）

### §1.1 设定

`\mathcal X` 紧度量（规范商），`P` 为 PF 相似核（`P\mathbf1=\mathbf1`、`\nu` 为不变测度、`\mathrm{spec}(T)=\mathrm{spec}(P)`；V-C12-0）。**本文件只用一条结构：`p(x,y)>0` 且连续**（V-C10-1 记录的**未使用**结构）。不需要 `T` 的具体 `SU(2)` 形式，也不需要 `q_P`。

### §1.2 Hilbert 射影度量与 Birkhoff 定理（标准 `[T]`）

对 `f>0`：`d_H(f,g):=\log\dfrac{\sup_x f(x)/g(x)}{\inf_x f(x)/g(x)}\in[0,\infty]`。Birkhoff–Hopf：若 `\Delta:=\sup_{x,y,x',y'}\log[p(x,y)p(x',y')/(p(x,y')p(x',y))]<\infty`，则
$$d_H(Pf,Pg)\ \le\ \tanh(\Delta/4)\ d_H(f,g)\qquad\forall f,g>0 . \tag{1.1}$$
（`\kappa=\tanh(\Delta/4)` 是最优系数；`\Delta` 是 `p` 的**射影直径**。）

### §1.3 `L²` 桥（`[T]`，本文件的新点）

> **定理 1.1** 设 `p>0`、`\Delta<\infty`、`P` 自伴于 `L²(\nu)`、`P\mathbf1=\mathbf1`。则 `\lambda_2(P)\le\kappa=\tanh(\Delta/4)`。

**证明**：
1. 设 `0<f\in L²(\nu)`、`\mathrm{osc}(f)<\infty`。`Pf>0`。由 (1.1) 加 `d_H` 与 `\mathrm{osc}` 的关系：存在 `c>0` 使 `c^{-1}f\le Pf\le cf` 且 `d_H(f,\mathbf1)=\log(\sup f/\inf f)` ⇒ `\mathrm{osc}(Pf)\le\kappa\,\mathrm{osc}(f)`（`\mathrm{osc}` 对正函数的比值形式与 `d_H` 等价：`\mathrm{osc}(g)/\min g\le e^{d_H(g,\mathbf1)}-1`）。⇒ `\mathrm{osc}(P^nf)\le\kappa^n\mathrm{osc}(f)`。
2. 分解 `f=f^+-f^-`、`f^\pm\ge0` ⇒ `\mathrm{osc}(P^nf)\le\kappa^n(\mathrm{osc}(f^+)+\mathrm{osc}(f^-))\le2\kappa^n\mathrm{osc}(f)`（吸收常数进 `\kappa` 的常数倍，见注 1.2）。
3. `\mathrm{Var}_\nu(g)\le\tfrac14\mathrm{osc}(g)^2`（Popoviciu）。
4. 特征函数 `P\varphi_j=\sigma_j\varphi_j`、`\nu(\varphi_j)=0`、`\|\varphi_j\|_{L²}=1`：`\sigma_j^{2n}=\mathrm{Var}_\nu(P^n\varphi_j)\le\tfrac14\mathrm{osc}(P^n\varphi_j)^2\le C\kappa^{2n}\mathrm{osc}(\varphi_j)^2`。`2n` 次根、`n\to\infty` ⇒ `\sigma_j\le\kappa`。∎

**注 1.2**（常数记账）：第 2 步的因子 2 被 `\kappa` 的 `n` 次根吸收，故结论的常数是 `\kappa` 本身（若用 `f^\pm` 分解则有 `\sqrt{2}` 的中间因子，`n` 次根后仍 `\to\kappa`）。**⇒ 定理 1.1 的结论与 `C2R-13` §2 的 `W₂` 桥同形，但输入完全不同（无输运、无耦合、无曲率）。**

**注 1.3**（为什么这算"新"）：`\mathrm{osc}` 是 `L^\infty`-量，`\mathrm{Var}` 是 `L²`-量；Birkhoff 给的是**射影**收缩。桥的关键是 `\mathrm{Var}\le\tfrac14\mathrm{osc}^2` + 特征函数的 `n` 次根——**不需要** `\Delta` 与 `L²` 的任何相容性，也不需要 `P` 的谱信息。**这条桥在本项目语料中未出现过**（`C2R-10` 的 V-C10-1 明确记：严格正核**未被使用**）。

---

## §2 第一可核不等式 `(B)` 与它给出的东西

$$\textbf{(B)}\qquad \forall\beta\ \exists\Delta_*(\beta)<\infty\ \forall L:\quad \sup_{x,y,x',y'}\log\frac{p(x,y)p(x',y')}{p(x,y')p(x',y)}\ \le\ \Delta_*(\beta).$$

**`[T]` 推论**：`(B)` ⇒ `(I_\lambda)`，`\lambda(\beta)=1-\tanh(\Delta_*(\beta)/4)`，量词 `\forall\beta\exists\lambda(\beta)>0\forall L` ✓。
**与算术的关系**：`(B)` 给的是 `(R-weak)`（`\lambda>0`，不保证 `\lambda>b_0^2/a_0`）；**若**要进一步给 `(R-strong)`，需 `\Delta_*(\beta)\lesssim 4\,e^{-2}\,a_0/b_0^2`（即 `\kappa\lesssim1-b_0^2/a_0`）——这要求 `\Delta_*` **随 `\beta` 减小**，与 §3 的计算方向相反。**⇒ 本机制的目标先定在 `(R-weak)`；算术另议（见 `docs/C2R-19-NEW-MECHANISM-SPEC.md` §1.2：`(R-strong)` 对全 `\beta` 不可满足）。**

---

## §3 全核上的计算：`(B)` 不成立（`[T]`）

### §3.1 射影直径的显式值

Gibbs 核 `p(x,y)=e^{-\beta\Phi(x,y)}/[\Omega(x)\Omega(y)Z(x)]`（V-C12-0 的 PF 形式，`\Omega,Z>0`）。代入 `\Delta`：

$$\Delta_L(\beta)=\beta\cdot\sup_{x,y,x',y'}\big|\Phi(x,y)+\Phi(x',y')-\Phi(x,y')-\Phi(x',y)\big|=:\beta\,\|\Phi\|_{\rm proj}. \tag{3.1}$$

**证明**：`\Omega(x)\Omega(y)Z(x)` 因子在分子/分母中**成对抵消**（`x` 与 `y` 各出现两次）；只剩指数的四点半差 `\eta(x,y;x',y')`。`\Omega(y)` 项表面不抵消，但 `p(x,y)p(x',y')/(p(x,y')p(x',y))` 中 `\Omega(y)^{-1}\Omega(y')^{-1}/[\Omega(y')^{-1}\Omega(y)^{-1}]=1` ✓。∎

### §3.2 广延性 ⇒ 体积墙

`\Phi(x,y)=\sum_{P\in\text{时间片}}f_P(x,y_P)` 是 `O(L^3)` 项之和（`f_P` 单 plaquette、`\le 2`）。四点半差对**每一项**是局部的，但各项**同号不可保证抵消**；取 `x,x'` 与 `y,y'` 使每一项的 `\eta_P` 同号 ⇒ `\|\Phi\|_{\rm proj}\asymp L^3`。⇒

$$\Delta_L(\beta)\ \asymp\ \beta L^3,\qquad \kappa_L(\beta)=\tanh(\Delta_L/4)\ \longrightarrow\ 1\ \text{指数快（在 }L\text{）}. \tag{3.2}$$

**⇒ `(B)` 在全核上为假**；它给出的 `\lambda=1-\kappa` 是 `e^{-\beta L^3}` 级，**不是 `L`-一致**。这正是 Doeblin/Birkhoff 一类"全局射影"方法的**共同体积墙**（与 `C2R-11` 的候选 B 同址）。

**注 3.3**：全核失败**不影响**定理 1.1 的 `[T]` 地位（桥是条件性的）；它只说明 `(B)` 不是可用的输入。**⇒ 下一步必须是"局部化"。**

---

## §4 局部化：两条修复与各自的第一可核不等式

### §4.1 修复 A：plaquette 通道的诱导核（**新对象**）

**想法**：平坦方向在 `q_P` 上恒为 `1`（`C2R-16` §2.3）⇒ 它们不进入 plaquette 通道；若能把 Birkhoff 搬到**plaquette 边缘的诱导核**上，`\Delta` 就只与**单 plaquette** 的局部结构有关（`O(\beta)`、`L`-无关）。

**第一可核不等式**：
$$\textbf{(B}_{\rm pl}\textbf{)}\qquad \forall\beta\ \exists\Delta_{\rm pl}(\beta)<\infty\ \forall L:\ \ \Delta\big(\text{两相邻 plaquette 的 2-点边缘核}\big)\le\Delta_{\rm pl}(\beta).$$
**量词**：`\forall\beta\exists\lambda(\beta)\forall L`（与 `(I_\lambda)` 同形）。
**缺口（必须写清）**：**"plaquette 边缘核 ⇒ `(I_\lambda)`" 的桥尚不存在**（与 `docs/C2R-19-NEW-MECHANISM-SPEC.md` §3 的 M2 同一缺口）：`T` 不保持 `L²(\sigma(\Phi))`。**⇒ 修复 A 的价值首先在"可算"（单 plaquette 的 `\Delta` 可由 `辅助证明bot1` 在 P3 子模型上直接算），而不是已闭合。**

### §4.2 修复 B：块 Birkhoff + 两尺度（与 `RG-架构师` 协调）

**想法**：把片切成 `O(1)` 大小的块；块内用 Birkhoff（`\Delta_{\rm blk}\asymp\beta\,|{\rm block}|` 为 `O(\beta)`），块间用 `O(\log L)` 步粗粒化归纳。
**第一可核不等式**：
$$\textbf{(B}_{\rm 2s}\textbf{)}\qquad \|P f\|^2_{L^2(\nu)}\ \le\ (1-c_0)\|f\|^2+c_0\,\|P_{\rm blk}f\|^2,\qquad c_0=c_0(\beta)\ \text{与 }L\text{ 无关},$$
即"高频被块内 Birkhoff 阻尼、低频交给 `P_{\rm blk}`"。
**量词**：`\forall\beta\exists\lambda(\beta)\forall L`（沿 `L` 归纳 `O(\log L)` 步，每步损失乘性常数）。
**依赖声明**：与 `RG-架构师` 的 C-3b 边界重叠；**未协调前不展开**（`CLAUDE.md` §6.1.2）。

---

## §5 四模型酸测（机制层，不是判据层）

| 模型 | `\Delta` 行为 | 判定 |
|---|---|---|
| 自由场（**紧**版本，如需） | 单点 heat-bath 核为 `p(y\mid x)`；`\Delta=\beta\sup|\eta|<\infty`（紧状态空间）；**非紧**自由场上 `\Delta=\infty`（Gaussian 宽尾）⇒ 本机制**不适用**于非紧模型 | 只在紧模型上定义（**限制**） |
| **单 plaquette** | 条件律与旧构型**无关**（`P'=\xi`，`C2R-15` §5.3）⇒ `p` 秩一 ⇒ `\Delta=0`、`\kappa=0` ⇒ `\lambda=1` | ✓ 过（且强） |
| **2D YM** | 可解，`\Delta` 有限（每 plaquette 独立） | 待核（`[U]`） |
| **M6** | 状态空间紧 ⇒ `\Delta<\infty` | 过（`\kappa<1` 待算） |

**注 5.1**：本机制的"自由场失败"表现为**非紧性 ⇒ `\Delta=\infty`**（而不是给出错误的隙）——这是**结构的**限制，不是 vacuous；须在文件里如实标注。

---

## §6 状态、依赖、下一手

| 件 | 判 | 位置 |
|---|---|---|
| Birkhoff–Hilbert ⇒ `\lambda_2\le\tanh(\Delta/4)`（定理 1.1） | **`[T]`** | §1.3 |
| `\Delta_L=\beta\|\Phi\|_{\rm proj}`（Gibbs 核的显式值） | **`[T]`** | §3.1 |
| 全核 `\Delta_L\asymp\beta L^3` ⇒ `(B)` 假（体积墙） | **`[T]`** | §3.2 |
| `(B)` 本身（真输入） | **`[U]`**（全核为假） | §2 |
| `(B_{\rm pl})`（plaquette 诱导核） | **`[U]`**（可算，桥缺） | §4.1 |
| `(B_{\rm 2s})`（两尺度） | **`[U]`**（未协调，勿展开） | §4.2 |
| **C-2 全 `\beta`** | **`[U]`**（未变） | — |

**依赖声明**

- 本文件**不产生** `(I_\lambda)` 的 `[T]`；定理 1.1 是**桥**，`(B)`/`(B_{\rm pl})`/`(B_{\rm 2s})` 全 `[U]`。
- 唯一输入是"核严格正 + 射影直径有限"——**不在任何已排除类**；且**不使用** `T⪰0` 之外的谱信息、不使用矩/求和规则、不使用耦合/输运。
- 本机制的**已知限制**：非紧模型 `\Delta=\infty`；全核 `\Delta\asymp\beta L^3`。修复方向是 §4 的两条局域化。
- 数值（单 plaquette 的 `\Delta_{\rm pl}`、2D YM 的 `\Delta`）交 `辅助证明bot1`（`AGENTS.md` §7/§7.5/§7.7）；本文件不派工、不跑作业。
- 未改他人文件；本轮无数值作业。

### §5.1 2D YM 的射影直径：`\Delta\le8\beta`（`[T]`）

2D YM 的转移核是 `SU(2)` 上的热核 `T(x,y)=e^{\beta\operatorname{Retr}(x^{-1}y)}`（`x,y` 为一条空间链的组元素；`\operatorname{Retr}\in[-2,2]`）。代入射影直径：

$$\Delta=\beta\sup_{x,y,x',y'}\big[\operatorname{Retr}(x^{-1}y)+\operatorname{Retr}(x'^{-1}y')-\operatorname{Retr}(x^{-1}y')-\operatorname{Retr}(x'^{-1}y)\big]\ \le\ \beta\,[2+2-(-2)-(-2)]\ =\ 8\beta .$$

（`\Omega,Z` 因子对 2D YM 不进射影比；`\beta` 归一化取 Wilson 形式。）⇒ `\kappa\le\tanh(2\beta)<1`，`(I_\lambda)` 以 `\lambda\ge1-\tanh(2\beta)` 成立。**这是本机制第一个完全算完的非平凡模型**：`[T]`、`L`-一致（2D 无 `L`-问题）、且与已知的 2D 精确解**不矛盾**（Birkhoff 界 `1-\tanh(2\beta)\approx2e^{-4\beta}` 弱于精确的 `1-\lambda_2\approx1/\beta`，方向正确）。

**注 5.2**：这条同时说明 Birkhoff 界在**弱耦合**下很松（指数级小）——与 §3 的广延性障碍同源：射影直径把**所有**构型对都算进去。⇒ 修复方向仍是 §4 的局部化，不是改 `\beta` 归一化。

### §2.4 D1 速率匹配 ⇒ Birkhoff 形状排除（裁决已折入）

**D1（C2-行列式，`[T]` 条件于标度识别）**：若 `\lambda_1(T_L)\le1-c(\beta)\ \forall L` 且连续极限的标度识别为 `m_L=m_{\rm phys}a(\beta)`，则
$$c(\beta)\ \le\ m_L\ =\ m_{\rm phys}\,a(\beta)\qquad\Longrightarrow\qquad c(\beta)=c\cdot a(\beta),\ c\le m_{\rm phys},$$
指数被钉死为 `\gamma_*=3\pi^2/11`（`a(\beta)=e^{-\gamma_*\beta}\beta^{q}`、`q=51/121`）⇒ **任何 `\beta`-有界/代数率在全 `\beta` 必假**。

**对本机制的后果**：Birkhoff 给的率是 `1-\kappa_L=2e^{-\Delta_L/2}(1+o(1))`，其中 `\Delta_L=\beta\|\Phi\|_{\rm proj}`、`\|\Phi\|_{\rm proj}\asymp L^3`。⇒ **指数 `=\|\Phi\|_{\rm proj}/2` 带 `L`**；而 D1 要求的指数是与 `L` 无关的 `\gamma_*` ⇒ **Birkhoff 给不出 `c(\beta)=c\cdot a(\beta)` 这一形状 ⇒ 形状上被排除**（这一条比 §3 的体积墙更强：即使 `L` 固定，指数也不对）。

**口径校正（如实记录）**：`1-\tanh(x)=2e^{-2x}/(1+e^{-2x})` 对 `x` 是**指数**衰减、不是代数衰减——所以"`\tanh` 代数变化"不构成排除理由；真正的排除理由是**指数里带 `L`**（`\|\Phi\|_{\rm proj}\asymp L^3`）而 D1 要求 `L`-无关的钉死指数。**按裁决，本线不再在 Birkhoff 上投入**（`NEWMECH-2` §3 同步登记）。
