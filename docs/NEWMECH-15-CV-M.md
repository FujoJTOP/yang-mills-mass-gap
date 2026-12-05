# NEWMECH-15 · `(CV-m)`：多链联合条件方差、簇标度、与 vMF 闭式

> goal `goal-77d839a8` · 第 33 轮 · 2026-11-29
> 状态: **`[U]`**（C-2 未变）。本文件：① `(CV-m)` 的精确形式与 `\theta(\beta)` 形状（`\theta=1-e^{-2t_1}=O(a)`，与 D1 相容）；② **`[T]` 投影下界**：`\Gamma_P(f)\ge\mathrm{Var}_{\nu_{x,C}}(E[f|Y_C])`（全方差律，单簇）；③ **`[T]` 标度计算**：逐链求和**不合法**（依赖坐标的反例），可用的只是单链/单簇投影 ⇒ 单链版 `\theta\lesssim1/(\beta\cdot3L^3)`（`1/L^3` 退化）、簇版 `\lesssim R^3/(\beta L^3)` ⇒ 要 `L`-一致必须 `R\asymp L`，即 `(SC_R)` 的 `R\to\ell` 墙同构 ⇒ **按筛子 R 记**；④ vMF 闭式组合（`\kappa_l=(\beta/2)|M_l|`、`\mathrm{Var}_{\rm vMF}(\cos\Theta)=1-L(\kappa)^2`）。
> 前置: `docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md`（`P` unital、`\Gamma_P(f)=P(f^2)-(Pf)^2=\mathrm{Var}_{P(x,\cdot)}(f)`、耗散恒等式）、`docs/C2R-13-NONSYNC-COUPLING.md` 引理 3.1（vMF 条件律：方向 `M/|M|`、浓度 `(\beta/2)|M_l|`）、`docs/C2R-14-KQ-GAUSSIAN-TEST.md`（`H^-` 处 `q_{\rm lin}>1`）、`docs/NEWMECH-8-SC-R-TRUNCATED.md`（`\delta=O(1/L)` 墙）、`docs/AUDIT-NEWMECH-ACID-TEST.md` §19/§20
> 若本文件推翻了某结论：无（本文件把 `docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md` §3 的"多链联合"从"逐链求和"更正为**单簇投影 + 嵌套**，记 V-NM15-1）。

---

## §0 三句结论

1. **`(CV-m)` 的精确形式**：`P` 的一步条件律 `\nu_x:=P(x,\cdot)` 是**新时间片上的 Gibbs 测度**（不是乘积），故
   $$ \textbf{(CV-m)}\qquad \forall\beta\ \exists\theta(\beta)>0\ \exists t_0<\infty\ \forall L\ \forall t\ge t_0:\quad E_\nu\big[\mathrm{Var}_{\nu_x}(f_t)\big]\ \ge\ \theta(\beta)\,E_\nu[f_t^2], $$
   `f_t=P^{t/2}(\Omega Q)`，`\theta` 的**正确形状**是 `\theta=1-e^{-2t_1}\approx2t_1=O(a(\beta))`（取 `f=\varphi_1` 取等），与 D1 相容。
2. **逐链求和非法（V-NM15-1）**：`\mathrm{Var}(f)\ge\sum_l\mathrm{Var}_{\nu_{x,l}}(E[f|Y_l])` 只在**乘积**坐标下成立；`\nu_x` 是相互作用测度，反例 `f=Y_1+Y_2`（`Y_2=Y_1`）给左右 `4\sigma^2` vs `8\sigma^2`。可用的只有**单簇投影** `\mathrm{Var}_{\nu_x}(f)\ge\mathrm{Var}_{\nu_{x,C}}(E[f|Y_C])`（全方差律）。
3. **标度（`[T]`）**：vMF 给 `\mathrm{Var}_{\nu_{x,l}}(g)\lesssim(1/\kappa_l)\mathrm{Lip}_l(g)^2`，`\kappa_l=(\beta/2)|M_l|`。于是单链版 `\theta\lesssim 1/(\beta\cdot3L^3)`（**`1/L^3` 退化**）；簇 `R` 版 `\theta\lesssim R^3/(\beta L^3)`；要 `L`-一致必须 `R\asymp L`——这正是 `(SC_R)` 的 `R\to\ell\sim\xi\log L` 墙 ⇒ **按筛子 R 记**。`L^3` 亏损的**全部来源是依赖性**（乘积情形给 `1/\beta`、`L`-无关）：墙就是相互作用本身。

---

## §1 `(CV-m)` 的精确陈述

**设定（承 `docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md` §1）.** `P=\Omega^{-1}T\Omega` unital、保正、`\nu`-自伴、`\mathrm{spec}(P)=\mathrm{spec}(T)`；`\Gamma_P(f)=P(f^2)-(Pf)^2=\mathrm{Var}_{\nu_x}(f)\ge0`（Kadison–Schwarz）；`E_\nu[f^2]-E_\nu[(Pf)^2]=E_\nu[\Gamma_P(f)]`；`g:=\Omega Q`，`f_t:=P^{t/2}g`，`E_\nu[f_t^2]=K(t)`（同谱）。

**量词与形状**：`\forall\beta\ \exists\theta(\beta)\in(0,1)\ \exists t_0(\beta)<\infty\ \forall L\ \forall t\ge t_0`。`\theta` 与 `L` 无关、可与 `\beta` 指数小。**由 `f=\varphi_1`（`P` 的最低模，`\lambda_1=e^{-t_1}`）取等：`E_\nu[\Gamma_P(\varphi_1)]/\|\varphi_1\|^2=1-\lambda_1^2=1-e^{-2t_1}`** ⇒ `\theta_{\max}=1-e^{-2t_1}\approx2t_1=O(a(\beta))`。⇒ 与 D1 的 `t_1\le m_{\rm phys}a` 相容；筛子 S 下 `\theta=\Omega(1)`/`\Omega(\beta^p)` 仍拒。

**等价性**（承 `NEWMECH-14` §1）：`(CV-m)` ⟺ C-2 ⇒ 它是**靶**、不是输入（`G1''`）。

---

## §2 `[T]`：唯一合法的下界机器是"单簇投影"

**命题 2.1（全方差律，`[T]`）.** 对任意子簇 `C`（切片上的链集合）：
$$ \mathrm{Var}_{\nu_x}(f)\ \ge\ \mathrm{Var}_{\nu_{x,C}}\Big(E_{\nu_x}\big[f\,\big|\,Y_C\big]\Big), $$
`\nu_{x,C}` 为 `Y_C` 在 `\nu_x` 下的边缘律。**证明**：`\mathrm{Var}(f)=E[\mathrm{Var}(f|Y_C)]+\mathrm{Var}(E[f|Y_C])\ge\mathrm{Var}(E[f|Y_C])`。∎

**命题 2.2（逐链求和非法，`[T]`，V-NM15-1）.** `\mathrm{Var}_{\nu_x}(f)\ \ge\ \sum_l\mathrm{Var}(E[f|Y_l])` **不成立**。反例：两坐标 `Y_2=Y_1`（完全相关）、`Y_1` 方差 `\sigma^2`、`f=Y_1+Y_2`：`\mathrm{Var}(f)=4\sigma^2`，而 `\sum_l\mathrm{Var}(E[f|Y_l])=4\sigma^2+4\sigma^2=8\sigma^2`。∎
⇒ **`(CV-m)` 里的"多链"只能是"单簇 + 嵌套"**：`\Gamma_P(f)\ge\max_C\mathrm{Var}_{\nu_{x,C}}(E[f|Y_C])`，而不同 `C` 的项**不可相加**。

---

## §3 `[T]`：簇标度与退化率

**vMF 方差界（`[T]`，引 `docs/C2R-13-NONSYNC-COUPLING.md` 引理 3.1）.** 单链条件律 `\nu_{x,l}=U_*(x)\cdot\nu_{\beta|M_l|}`（vMF，浓度 `\kappa_l:=(\beta/2)|M_l|`）。对任意只依赖 `y_l` 的函数 `g`：
$$ \mathrm{Var}_{\nu_{x,l}}(g)\ \le\ \mathrm{Lip}_l(g)^2\cdot\mathrm{Var}_{\rm vMF(\kappa_l)}(\Theta),\qquad \mathrm{Var}_{\rm vMF(\kappa)}(\Theta)\ \asymp\ \begin{cases}1/\kappa,&\kappa\gg1,\\ 1/3,&\kappa\ll1,\end{cases} $$
（大 `\kappa` 即大 `\beta|M_l|`；`\mathrm{Var}(\cos\Theta)=1-L(\kappa)^2`，`L(\kappa)=\coth\kappa-1/\kappa`。）

**标度（`[T]`）.** 设 `f_t` 的逐链 Lipschitz 常数在切片上均匀（`\mathrm{Lip}_l(f_t)\approx\|f_t\|\cdot(3L^3)^{-1/2}`，即"离域"情形，也是零动量通道的最低模所处的标度）。取单簇 `C`，`|C|=R^3`：
$$ E_\nu\big[\Gamma_P(f_t)\big]\ \lesssim\ \sum_{l\in C}\frac{\mathrm{Lip}_l(f_t)^2}{\kappa_l}\ \approx\ \frac{R^3}{3L^3}\cdot\frac{\|f_t\|^2}{\kappa_{\rm typ}},\qquad \kappa_{\rm typ}\asymp\beta\ (|M_l|=O(1)\ \text{典型}). $$
⇒ `\theta\lesssim R^3/(\beta L^3)`。三种读数：
- `R=1`（单链）：**`\theta\lesssim1/(\beta\cdot3L^3)`** ⇒ `1/L^3` 退化；
- 中间 `R`：`\theta\lesssim R^3/(\beta L^3)`；
- **要 `L`-一致（`\theta` 与 `L` 无关）⇒ 必须 `R\asymp L`**，即簇覆盖整个切片 ⇒ 与 `docs/NEWMECH-8-SC-R-TRUNCATED.md` 的 `R\to\ell\sim\xi\log L>L` 墙**同构**。

**关键读数（本轮的结构判定）.** 若 `\nu_x` 是**乘积**（无相互作用），命题 2.2 的求和就合法，得 `\theta\lesssim1/(\beta\cdot3L^3)\times3L^3=1/\beta`——**`L`-无关**。⇒ **`L^3` 亏损的全部来源是 `\nu_x` 的依赖性（= 相互作用）**。**墙不是估计松，是理论非平凡的那部分本身**。这是一条可判定的判定：任何"局部方差 ⇒ 隙"的架构都必须付 `\#\{\text{依赖的链}\}` 这笔账，而依赖在热力学极限里是广延的。

---

## §4 vMF 的显式组合（单链 → 多链）

**(a) 单链（`[T]`）.** `g_l(y_l):=E_{\nu_x}[f_t|Y_l]`，`y_l=U_*(x)\exp(i\Theta\hat n)`：
$$ \mathrm{Var}_{\nu_{x,l}}(g_l)=\int\big[g_l-L(\kappa_l)\text{-部分}\big]^2d\nu_{\rm vMF}, $$
一阶展开 `g_l= a_0+a_1\cos\Theta+\dots` 给 `\mathrm{Var}\approx a_1^2\,\mathrm{Var}(\cos\Theta)+O(a_1a_2)`，`\mathrm{Var}(\cos\Theta)=1-L(\kappa_l)^2`。**这就是 §3 里 `1/\kappa_l` 的出处。**

**(b) 簇（`[C]`）.** 簇的联合律仍带簇内 plaquette 相互作用 ⇒ 只能用**簇内的**条件律乘积近似（`\prod_{l\in C}\nu_{x,l}`）作**下界**的候选，但这一步正是命题 2.2 的失效点；合法做法是把簇取得足够小使簇内依赖可忽略（`|C|\ll\xi^3`），此时 `\theta\lesssim R^3/(\beta L^3)` 成立。

**(c) `|M_l|` 大 ⇒ 方差小（与 `H^-` 同源，但方向对我们有利）.** `q_{\rm lin}>1` 发生在 `H^-` 构型（存在 `q_P<0`，`docs/C2R-14-KQ-GAUSSIAN-TEST.md` §4）：那里 `|M_l|` 小 ⇒ `\kappa_l` 小 ⇒ `\mathrm{Var}_{\rm vMF}\approx1/3`（**大**）。⇒ **`q_{\rm lin}` 的坏集对 `(CV-m)` 是"好集"**；`(CV-m)` 的困难不在 `H^-`，而在**典型构型**（`|M_l|=O(1)`、`\kappa_{\rm typ}\asymp\beta\gg1`，vMF 高度集中 ⇒ 单链方差 `\sim1/\beta` 很小）。

---

## §5 四道、酸测、状态、下一手

| 项 | 判 |
|---|---|
| 封条 A（信息量） | `\Gamma_P` 是条件方差（非线性）；但 §3 显示**合法的**下界机器（单簇投影）在 `L` 上退化 ⇒ 与 A 不冲突、被**标度**判死（不是信息量问题） |
| 筛子 D（方向） | 要 `\Gamma_P` 的下界 ⇒ 隙侧 ✓；判别力非零（free 上 `\theta\to0`、M6 上 `\theta=0`）✓ |
| 筛子 R（定义域） | 无 `\beta`-窗 ✓；但 §3 的 `R\asymp L` 与 `(SC_R)` 墙同构 ⇒ **该子路线按 R 记** |
| 筛子 S（速率） | `\theta=1-e^{-2t_1}=O(a)` ✓；`\Omega(1)` 拒 |
| 酸测 | free：`\theta=O(1/L^2)\to0` 失败 ✓；M6：`t_1=0\Rightarrow\theta=0` 失败 ✓；2D：`\theta>0` 判据通过（4D 标度错配 `N/A`）；单 plaquette `N/A` |
| `G1''` | `(CV-m)` ⟺ C-2 ⇒ **只能作靶** |

| 件 | 判 | 位置 |
|---|---|---|
| `(CV-m)` 陈述 + `\theta=1-e^{-2t_1}=O(a)` | **`[T]`** | §1 |
| 全方差律投影下界 | **`[T]`** | §2 |
| 逐链求和非法（反例） | **`[T]`** | §2 |
| 标度 `\theta\lesssim R^3/(\beta L^3)`、`R\asymp L` 墙 | **`[T]`**（条件于"离域"标度） | §3 |
| vMF 单链显式组合 | **`[T]`**（引理 3.1 的闭式） | §4(a) |
| 簇内依赖的处理 | **`[C]`** | §4(b) |
| `(CV-m)` 的真值 | **`[U]`** | — |
| C-2 全 `\beta` | **`[U]`（未变）** | — |

**依赖声明.** `P` 的 unital/同谱与 vMF 条件律逐字引自 `docs/C2R-13-NONSYNC-COUPLING.md` §1.1 与 引理 3.1；`\Gamma_P` 与耗散恒等式引自 `docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md` §1。本文件**不产生** `[T]` 机制：它把"局部条件方差 ⇒ 隙"这条架构**定量关闭**（`1/L^3` → 簇 `R^3/L^3` → `R\asymp L`），并把亏损来源钉在"依赖性 = 相互作用"上。未改他人文件；本轮无数值作业。

**下一手（两条，择一）**
1. **非局部方差**：把 `\Gamma_P` 换成**跨整片的**方差量（如 `\mathrm{Var}(f_t)` 在 `P`-不变子空间上的投影），此时 §3 的 `R^3/L^3` 预因子变 1，但所需的就是 `(SD_0)` 本身——即回到靶（见 `docs/NEWMECH-16-GLOBAL-ARCH.md`）。
2. **保留 `(CV-m)` 但换问题**：用它作**判别器**而非证明器——若某个候选机制宣称隙，先检查它是否隐含 `\theta\gtrsim R^3/(\beta L^3)` 型主张；若是，按 §3 直接判死。

### §5bis 判别器 `(D_R)`（筛子 R 的定量加强，`[T]`）

$$ \textbf{(D_R)}\qquad \text{任何只经"至多 }R^3\text{ 条链的局部条件方差"给出的下界，其相对常数必 } \lesssim\ \frac{R^3}{\beta L^3}. $$
**用法（可判定）**：候选若宣称"局部方差 ⇒ `L`-一致隙"，则它必然隐含 `\theta\gtrsim R^3/(\beta L^3)` 的**反向**主张（把 `R` 取到 `L`）或对 `\beta` 有额外增益；前者按 §3 直接判死，后者需显式写出 `\beta`-增益来源（不许是"隙"本身）。**与筛子 R 的分工**：R 管"定义域/是否退化成级数截断"，`(D_R)` 管"局部性带来的 `L^3` 亏损"，S 管"`\beta` 端速率形状"。三者互不替代。
