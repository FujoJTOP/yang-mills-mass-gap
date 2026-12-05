# NEWMECH-14 · 换架构：从"对所有 `f` 的不等式"到 unital 化算子 `P` 上的条件方差

> goal `goal-77d839a8` · 第 32 轮 · 2026-11-29
> 状态: **`[U]`**（C-2 未变）。本文件是**架构切换**：`T` 在 4D 不 unital（`T\mathbf 1\ne\mathbf 1`，`V-C12-0`），这使**全部**依赖"正性 + 单射"的工具（Kadison–Schwarz、Jensen、`\Gamma`/`\Gamma_2`、Bakry–Émery）在 `T` 上失效；而 `P=\Omega^{-1}T\Omega` **是 unital 的**且同谱。⇒ 把整套正性工具搬到 `P` 上，靶形随之变成
> $$ \textbf{(CV)}\qquad \forall\beta\ \exists\theta>0\ \exists t_0<\infty\ \forall L\ \forall t\ge t_0:\quad E_\nu\big[\Gamma_P(f_t)\big]\ \ge\ \theta\,E_\nu[f_t^2],\qquad \Gamma_P(f):=P(f^2)-(Pf)^2\ \ge0, $$
> 即**条件方差的间隙**。这是本路第一次把靶写成"一个**显式条件律**的方差"，而 `docs/C2R-13-NONSYNC-COUPLING.md` 引理 3.1 的 vMF 条件律是**现成的**。不宣称 `[T]` 机制。
> 前置: `docs/C2R-13-NONSYNC-COUPLING.md` §1.1（`P=\Omega^{-1}T\Omega`、`P\mathbf 1=\mathbf 1`、`\nu=|\Omega|^2\mu_0`、`\mathrm{spec}(P)=\mathrm{spec}(T)`、4D `T\mathbf 1\ne\mathbf 1`）与 引理 3.1（vMF 条件律 `U_*(x)\cdot\nu_{\beta|M_l|}`）、`docs/NEWMECH-13-SD-BRIDGE.md`（`(SD_0)`、§2.0 的符号更正）、`docs/AUDIT-NEWMECH-ACID-TEST.md` §19/§20（封条 A、筛子 S 曲率语言、V-NM12-2/3）
> 若本文件推翻了某结论：无。

---

## §0 三句结论

1. **统一的失败原因是 unital 性**：`T\mathbf 1\ne\mathbf 1`（4D，`V-C12-0`）。Kadison–Schwarz `(Tf)^2\le T(f^2)`、Jensen、离散 `\Gamma` 判据、BE 都需要 `T\mathbf 1=\mathbf 1`。⇒ 此前所有"正性 ⇒ 收缩 ⇒ 隙"的候选在 4D 全部失效**不是各自的技术问题，是同一条公理的缺失**。
2. **修法是把工具搬到 `P`**：`P=\Omega^{-1}T\Omega` 是 unital（`P\mathbf 1=\mathbf 1`）、保正（PF）、`\nu`-自伴、`\mathrm{spec}(P)=\mathrm{spec}(T)`。于是 `\Gamma_P(f):=P(f^2)-(Pf)^2\ \ge0`（Kadison–Schwarz，`[T]`）**首次**给出一个适用于本模型的非负对象。代价：`\langle Q,T^tQ\rangle_{\mu_0}=\langle\Omega Q,P^t(Q/\Omega)\rangle_\nu` 变成**双侧**矩阵元。
3. **靶形**：`(SD_0)` 在 `P` 图下等价于 `E_\nu[\Gamma_P(f_t)]\ge\theta E_\nu[f_t^2]`——**条件方差的间隙**。它与 C-2 等价（靶、非输入），但**所需的输入类型换了**：不再是"对所有 `f` 成立的 Poincaré"，而是"**一条轨道**在**显式条件律**下的方差"。而 vMF 条件律（`C2R-13` 引理 3.1）是现成的 ⇒ 这是本路第一个"输入对象显式已知"的靶形。

---

## §1 第一可核不等式（`[T]`）

**设定.** `T=M_fKM_f` 保正；`\mathbf 1` 是 `T` 在 `\mu_0` 上的 PF 本征向量（乘 1 得 1 者）；`\Omega` 为 PF 本征函数，`P:=\Omega^{-1}T\Omega`，`P\mathbf 1=\mathbf 1`；`\nu:=|\Omega|^2\mu_0` 为概率测度；`P` 在 `L^2(\nu)` 上自伴、保正、`\mathrm{spec}(P)\subset[0,1]`、`\mathrm{spec}(P)=\mathrm{spec}(T)`。

**Kadison–Schwarz（`[T]`）.** 对 `P` 保正、unital、`\nu`-自伴：
$$ \big(Pf\big)^2\ \le\ P\big(f^2\big)\qquad\forall f\in L^2(\nu),\ f\ \text{实}. $$
（证明：对每个 `x`，`\mathrm d\nu_x:=\mathrm d\nu(\cdot)P(x,\cdot)` 是概率测度 ⇒ `(P f)^2(x)\le \int f^2\mathrm d\nu_x = P(f^2)(x)`。）∎

**耗散恒等式（`[T]`）.** 由 `P` 的 `\nu`-自伴：
$$ E_\nu[f^2]-E_\nu[(Pf)^2]\ =\ E_\nu\big[\Gamma_P(f)\big],\qquad \Gamma_P(f):=P(f^2)-(Pf)^2\ \ge0 . $$
（左端 `=E_\nu[f^2]-E_\nu[f\,P^2f]` 展开即得；非负性由 KS。）∎

**靶形 `(CV)`（与 `(SD_0)` 等价，`[T]`）**
$$ \textbf{(CV)}\qquad \forall\beta\ \exists\theta(\beta)>0\ \exists t_0<\infty\ \forall L\ \forall t\ge t_0:\quad E_\nu\big[\Gamma_P(f_t)\big]\ \ge\ \theta(\beta)\,E_\nu\big[f_t^2\big],\qquad f_t:=P^{t/2}g,\ g:=\Omega Q . $$
**等价性**：`E_\nu[\Gamma_P(f_t)]=E_\nu[f_t^2]-E_\nu[(Pf_t)^2]`，而 `E_\nu[(Pf_t)^2]` 是 `P`-轨道的 `L^2` 范数平方，其比值正是 `(SD_0)` 的 `1-r_P(t)`；`\mathrm{spec}(P)=\mathrm{spec}(T)` ⇒ 与 `(SD_0)`（从而与 C-2）等价。∎

---

## §2 为什么这是"换架构"而不是"再弱化一步"

| 维度 | 之前各轮 | 本文件 |
|---|---|---|
| 工具前提 | `T\mathbf 1=\mathbf 1`（4D 不成立） | `P\mathbf 1=\mathbf 1`（成立，`[T]`） |
| 所需输入 | "对所有 `f` 的不等式"（Poincaré/`\Gamma_2`/Dirichlet 型） | **一条轨道** `f_t` 在**条件律**下的**方差** |
| 输入是否显式已知 | 否（Poincaré 常数无显式式） | **是**：vMF 条件律（`C2R-13` 引理 3.1） |
| 方向 | 部分轮次方向反 | 方差 `\Gamma_P\ge0`，要求其**下界** ⇒ 隙侧 |
| 与封条 A | — | `\Gamma_P` 是**条件方差**（非线性泛函），不是固定核算术平均 ⇒ **不撞 A** |

**关键点**：`\Gamma_P(f)(x)=P(f^2)(x)-(Pf)(x)^2=\mathrm{Var}_{\nu_x}(f)`，其中 `\nu_x:=P(x,\cdot)` 是**一步条件律**。所以 `(CV)` 说的是：**在轨道 `f_t` 上，一步条件律的方差不能太小**。这是一个**由测度本身决定**的量，而 `C2R-13` 引理 3.1 已给出 `\nu_x` 的闭式（方向 `M/|M|`、浓度 `(\beta/2)|M|` 的 vMF）。

---

## §3 第一条真正可核的下界（骨架，`[C]`）

由 vMF 条件律，对任意只在一条链上有依赖的 `f`：
$$ \mathrm{Var}_{\nu_x}(f)\ \ge\ \big(1-\mathbb E_{\rm vMF}[\cos\Theta]\big)\cdot\big(\text{local gradient of }f\big)^2, $$
其中 `\mathbb E_{\rm vMF}[\cos\Theta]=` vMF 的序参（浓度 `\kappa=(\beta/2)|M_l|`，`\mathbb E[\cos\Theta]=1-1/\kappa+O(\kappa^{-2})`）。⇒ 当 `|M_l|` 大（`\beta` 大、ordering 强）时方差**小**——这与 `H^-`（`q_P<0`）处 `q_{\rm lin}>1` 是同一现象的两面。⇒ `(CV)` 的真值取决于 `f_t` 在**多链联合**上的涨落（单链方差不够），这与单点条件 Poincaré 的失败（`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §5 的无质量 Gauss 反例）一致：**单点信息不足，必须是多链联合**。

⇒ **第一条可核形式（本文件唯一的开靶）**
$$ \textbf{(CV-m)}\qquad \forall\beta\ \exists\theta>0\ \exists t_0<\infty\ \forall L\ \forall t\ge t_0:\quad E_\nu\Big[\mathrm{Var}_{\nu_x}\big(f_t\big)\Big]\ \ge\ \theta\,E_\nu[f_t^2], $$
即"`f_t` 的一步条件方差平均不为小"。它是 `(CV)` 的原形，其**优点**是 `\mathrm{Var}_{\nu_x}` 有 vMF 闭式；其**缺点**（必须写明）是它只在 `f_t` 于**单链涨落**时可核，而 `f_t` 是全局量 ⇒ 需要多链（簇）版本的 vMF 方差。**这一条尚未做，是本文件之后的唯一入口。**

---

## §4 与 A/D/R/S 四道、`G1''`、酸测

| 项 | 判 |
|---|---|
| 封条 A（信息量） | `\Gamma_P` 是条件方差（非线性、非平均泛函）⇒ **不在"单个固定核算术平均"内** ✓ |
| 筛子 D（方向） | 要 `\Gamma_P` 的**下界** ⇒ `P` 轨道的 `L^2` 范数衰减 ⇒ **隙侧** ✓；在 `\nu^{(N)}`/free/M6 上失败（`\theta\to0`）⇒ 判别力非零 ✓ |
| 筛子 R（定义域） | 无 `\beta`-窗、非级数截断 ✓ |
| 筛子 S（速率） | `\theta=1-e^{-t_1}=O(a(\beta))`（一阶形式）⇒ 与 D1 相容 ✓；`\Omega(1)` 被拒 |
| `G1''` | `(CV)` 与 C-2 等价 ⇒ **只能作靶、不能作输入**（已写明） |
| 酸测 | free：`\theta=O(1/L^2)\to0` 失败 ✓；M6：`t_1=0\Rightarrow\theta=0` 失败 ✓；2D YM：`\theta>0` 判据通过（4D 标度错配记 `N/A`）；单 plaquette `N/A` |
| C-3b | `\gamma_*` 可共用；`\beta(a)`/`\Sigma\eta` 不借 |

---

## §5 状态与下一手

| 件 | 判 | 位置 |
|---|---|---|
| `P` unital、PF、`\nu`-自伴、同谱 | **`[T]`**（引 `C2R-13` §1.1） | §1 |
| Kadison–Schwarz `(Pf)^2\le P(f^2)` | **`[T]`** | §1 |
| 耗散恒等式 `E[f^2]-E[(Pf)^2]=E[\Gamma_P]` | **`[T]`** | §1 |
| `(CV)` ⟺ `(SD_0)` ⟺ C-2（靶、非输入） | **`[T]`** | §1 |
| 单链 vMF 方差下界 | **`[C]`**（闭式已知，联合版未做） | §3 |
| `(CV-m)`（多链联合条件方差） | **`[U]`** | §3 |
| C-2 全 `\beta` | **`[U]`（未变）** | — |

**依赖声明.** `P` 的 unital 性与同谱逐字引自 `docs/C2R-13-NONSYNC-COUPLING.md` §1.1；KS 的"`P` 保正 + unital"两条缺一不可，4D 的 `T` 缺 unital、故此前全部正性工具失效——这是本文件的主判定。本文件不产生 `[T]` 机制；`(CV)` 与 C-2 等价，因此**没有**把靶变弱，只把**输入类型**换成显式条件律。未改他人文件；本轮无数值作业。

**下一手（唯一入口）**：`(CV-m)` 的**多链联合版本**——用两链/簇条件律的方差（vMF 的联合密度）替代单链，并把 `f_t` 在这些链上的涨落写成可算量。若联合版的常数仍是 `O(1/\text{cluster})` 型退化，则条件方差路线与 `(SC_R)` 的 `\delta=O(1/L)` 墙同构（`docs/NEWMECH-8-SC-R-TRUNCATED.md`），届时按筛子 R 记死。
