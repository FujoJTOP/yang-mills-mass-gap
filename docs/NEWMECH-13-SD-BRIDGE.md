# NEWMECH-13 · SD 桥：轨道 Dirichlet 型、三项分解、与 D1 的相容性

> goal `goal-77d839a8` · 第 31 轮 · 2026-11-29
> 状态: **`[U]`**（C-2 未变）。本文件：① **`(SD_0)`（轨道 Dirichlet 型）**：`\forall\beta\ \exists\theta>0\ \exists t_0<\infty\ \forall L\ \forall t\ge t_0:\ K(t)-K(t+1)\ge\theta K(t)`，与 C-2 **精确等价**，且 **`t_0(\beta)` 可取任意有限值**（`1-r(t)` 单调**降**到 `1-\mu`）⇒ "弱化 `t`"免费；真正的弱化只能是"只对轨道 `f_t=T^{t/2}Q`"。② **精确三项分解（`[T]`）**：`1-T=(1-M_f)+M_f(1-K)M_f+(M_f-M_f^2)`，三项全 `\succeq0` ⇒ 新不等式 `K(t)-K(t+1)\ \ge\ E_{\mu_0}[(1-f^2)f_t^2]`；逐项校准（`C2R-14` 的 `q_{\rm lin}=1`、`O(1/L^2)`）。③ **D1 相容性**：一阶形式的常数是 `\theta=O(a(\beta))`（**不是** `O(a^2)`，那是曲率形式的），与筛子 S 的冲突只有一种情形。④ 更正 `NEWMECH-12` §4.2 的桥方向（V-NM13-1）。
> 前置: `docs/C2R-13-NONSYNC-COUPLING.md` §1.1（`T=M_fKM_f`、`P=\Omega^{-1}T\Omega`、`\nu=|\Omega|^2\mu_0`、`\mathrm{spec}(T)=\mathrm{spec}(P)`、4D `T\mathbf 1\ne\mathbf 1`）、`docs/C2R-14-KQ-GAUSSIAN-TEST.md`（`q_{\rm lin}`、真空 `q_{\rm lin}=1`、`1-q=O(\pi^2/L^2)`、`H^-` 处 `q_{\rm lin}>1`）、`docs/NEWMECH-12-SD-CONTRACTION.md`、`docs/AUDIT-NEWMECH-ACID-TEST.md` §19（封条 A、A/D/R/S 四道）
> 若本文件推翻了某结论：**撤回** `docs/NEWMECH-12-SD-CONTRACTION.md` §4.2 的桥链 `\mathcal C_2\ge c_1E[(\nabla f)^2]`——方向错（见 V-NM13-1），正确的桥是 `\langle f,(1-T)f\rangle\ge c_1E[(\nabla f)^2]`；**撤回** `docs/NEWMECH-12-SD-CONTRACTION.md` 的 `t_1\ge\sqrt c`——正确是 `t_1\ge\operatorname{arcosh}(1+c/2)`，且 `\operatorname{arcosh}(1+c/2)<\sqrt c`（V-NM12-2）；**本文件 §2.2 的不等式与 §3bis 的挤压撤回无条件版**，改条件形式（V-NM12-3，见 §2.0）。

---

## §2.0 更正（V-NM12-3，`[T]` 级）

`NEWMECH-12` §4.2 写的三项分解**代数错**（右端多出 `(M_f-1)(M_f+T)`）。正确形式有两条，**都精确**：
$$ 1-T\ =\ \big(1-M_f^2\big)\ +\ M_f(1-K)M_f\ =\ (1-M_f)\ +\ M_f(1-K)M_f\ +\ M_{f(1-f)}, $$
**交叉项是 `M_{f(1-f)}`（乘以 `f(1-f)`），不含 `K`。**

**符号问题（§2.2 撤回的原因）.** 上面两式要变成"三项全正"进而合并，需 `K\preceq\mathbf 1` **且** `f\le1`。但 `docs/C2R-13-NONSYNC-COUPLING.md` §1.1 的 `M_f` 是 PF 相似因子 `f=\Omega>0`，其归一化只由 `T=M_fKM_f` 这个**算子等式**固定（`f^2=K^{-1}\mathbf 1`），**并不保证 `f\le1`**；`f(1-f)` 在 `f>1` 处为负 ⇒ 交叉项符号不定、**不能丢**。
在 `P` 图下更清楚：`P=KM_h`（`h=\Omega^2=K^{-1}\mathbf 1`），`P\mathbf 1=\mathbf 1`，于是
$$ 1-P\ =\ (1-K)\ +\ K(1-M_h), $$
第二项 `\succeq0` 当且仅当 `h\le1`；若 `h=K^{-1}\mathbf 1\ge1`（这正是"`K` 是压缩"所提示的方向），第二项**为负**，得到的是**上界** `1-P\preceq1-K`，不是下界。

⇒ **判定**：三项/两项分解在本项目里**给不出无条件的下界**；`NEWMECH-13` §2.2 的盒子不等式与 §3bis 的挤压**一律改条件形式**（条件 `f\le1`，等价于 `K^{-1}\mathbf 1\le1`）。这条条件本身是**可判定的**：它等价于"`K` 不是 `\mathbf 1` 方向的扩张"，即 `E_{\mu_0}[Kf]\le E[f]` 对 `f=\mathbf 1`。


---

## §0 三句结论

1. **`(SD_0)` 与 C-2 精确等价，且 `t_0(\beta)` 无关紧要.** `r(t)=K(t+1)/K(t)\uparrow\mu` ⇒ `1-r(t)\downarrow1-\mu`。故"只对 `t\ge t_0`"与"全 `t`"等价（取 `t\to\infty` 即得 `\theta\le1-\mu`）⇒ **弱化必须在 `f` 的类上，不在 `t` 上**。
2. **三项分解是精确的且三项全正**：`1-T=(1-M_f)+M_f(1-K)M_f+(M_f-M_f^2)`（用 `0\preceq M_f\preceq1`、`0\preceq K\preceq1`），于是
   $$ K(t)-K(t+1)\ \ge\ E_{\mu_0}\big[(1-f^2)\,f_t^2\big],\qquad f_t:=T^{t/2}Q, $$
   这是本条路线**唯一**新的 `[T]` 不等式（2D 上 `M_f\equiv1` ⇒ 退化为 `0\ge0`，与 `V-C12-0` 一致 ⇒ 校准正确）。
3. **与 D1 的相容性**：`(SD_0)` 的常数是 `\theta=1-e^{-t_1}=O(a(\beta))`；`O(a^2)` 是 `NEWMECH-12` 曲率形式的常数。两者都与 D1 相容（它们是**不同常数**的上界）。与筛子 S 冲突的只有 `\theta=\Omega(1)` 或 `\Omega(\beta^p)` 一种情形。**`\theta=O(a^2)` 不与 D1 冲突，只是比所需弱**（够 unscaled C-2，不够 `(RG\text{-}1)`）。

---

## §1 `(SD_0)`：精确陈述、等价性、第一可核不等式

**设定.** `T` 在 `L^2(\mathcal X,\mu_0)` 上自伴、`0\preceq T\preceq1`（C-1 给 `T\succeq0`）、`T\Omega=\Omega`；`Q` = plaquette 可观测；`K(t):=\langle Q,T^tQ\rangle_{\mu_0}=\|T^{t/2}Q\|^2`；`\mu:=e^{-t_1}=\max_n\lambda_n`。

$$ \textbf{(SD}_0)\qquad \forall\beta\ \exists\theta(\beta)\in(0,1)\ \exists t_0(\beta)<\infty\ \forall L\ \forall t\ge t_0:\quad K(t)-K(t+1)\ \ge\ \theta(\beta)\,K(t). $$

**第一可核形式（等价写法，供闸核对）**
$$ \forall\beta\ \exists\theta>0\ \exists t_0<\infty\ \forall L\ \forall t\ge t_0:\quad \big\|(1-T)^{1/2}T^{t/2}Q\big\|^2\ \ge\ \theta\,\big\|T^{t/2}Q\big\|^2 . $$

**等价定理（`[T]`）.** `(SD_0)` ⟺ C-2。且 `t_0(\beta)` 可换成**任何**有限值（等价性不依赖它）。
**证明.** 令 `r(t):=K(t+1)/K(t)`，则 `(K(t)-K(t+1))/K(t)=1-r(t)`。由 `w_n\ge0`，`r(t)=\mathbb E_{\nu_t}[\lambda]`（`d\nu_t\propto\lambda^td\nu`）随 `t` 单调增且 `r(t)\to\mu`（`docs/NEWMECH-11-ONE-SIDED-DEFECT-GAS.md` §2）⇒ `1-r(t)\downarrow1-\mu`。故：(i) 隙 `\mu<1` ⇒ 取 `\theta=1-\mu` 得全 `t` 成立；(ii) 若 `t\ge t_0` 上成立，令 `t\to\infty` 得 `\theta\le1-\mu` ⇒ `\mu\le1-\theta<1` ⇒ `t_1\ge-\log(1-\theta)\ge\theta>0`。∎

**两条性质（必须写明）.**
- **作输入即循环**：`(SD_0)` 与 C-2 等价 ⇒ 按 `G1''`/G1 它**不能作输入**，只能作靶。
- **作靶则胜过 Gibbs Poincaré**：它只对**一条轨道** `f_t=T^{t/2}Q` 量化，而 Gibbs Poincaré 要对**所有** `f` 量化；后者**严格强于** C-2（按 `docs/AUDIT-NEWMECH-ACID-TEST.md` §3.1 判据 A 属"更强分支"、不得作输入）。⇒ `(SD_0)` 是本路唯一合法的靶形。

---

## §2 三项分解：精确形式、逐项可核形式、校准

### §2.1 恒等式（`[T]`，纯代数）

设 `T=M_fKM_f`（`docs/C2R-13-NONSYNC-COUPLING.md` §1.1），`M_f` = 乘以 `f`，且 `0\prec M_f\preceq\mathbf 1`（`f=e^{-V/2}`、`V\ge0`）、`0\preceq K\preceq\mathbf 1`（`K` 为 heat 核、`K\mathbf 1=\mathbf 1`）。则
$$ 1-T\ =\ \underbrace{(1-M_f)}_{\mathcal D_1}+\underbrace{M_f(1-K)M_f}_{\mathcal D_2}+\underbrace{(M_f-M_f^2)}_{\mathcal D_3}, $$
（验证：`(1-M_f)+M_f^2-M_fKM_f+M_f-M_f^2=1-M_fKM_f`），且三项都 `\succeq0`（分别用 `M_f\preceq1`、`K\preceq1`、`0\preceq M_f\preceq1`）。于是对任意 `g`：
$$ \langle g,(1-T)g\rangle\ =\ E_{\mu_0}[(1-f)g^2]+E_{\mu_0}\big[(M_fg)(1-K)(M_fg)\big]+E_{\mu_0}[f(1-f)g^2]\ \ge\ E_{\mu_0}\big[(1-f^2)g^2\big], $$
最后一步因前两项与第三项合并为 `E[(1-f)g^2]+E[f(1-f)g^2]=E[(1-f^2)g^2]`。∎

### §2.2 取 `g=f_t` 得新不等式（`[T]`）

$$ \boxed{\ \forall\beta\ \forall L\ \forall t:\quad K(t)-K(t+1)\ \ge\ E_{\mu_0}\big[(1-f^2)\,f_t^2\big]\ } $$
**校准①**：2D YM 的 `M_f\equiv1`（`docs/C2R-13-NONSYNC-COUPLING.md` §1.1 的 `V-C12-0`）⇒ 右端 `=0`、退化为 `K(t)\ge K(t+1)`（即完全单调性）⇒ 2D 上无信息、4D 上才可能有信息，与 `V-C12-0` 的"`M_f\ne1` 是 4D 特征"一致 ✓。
**校准②（关键，见 §3）**：若右端能有相对常数 `\theta=\Omega(1)`，则 `t_1\gtrsim1` 对**全 `\beta`**；而 D1 给 `t_1\le m_{\rm phys}a(\beta)\to0` ⇒ **强分支在大 `\beta` 必假**。⇒ 右端必然只有 `O(a(\beta))` 的相对大小，这不是估计松，是 D1 的硬约束。

### §2.3 逐项可核形式与"哪一项是缺口"

| 项 | 可核形式 | 常数/校准 | 判 |
|---|---|---|---|
| `\mathcal D_1` | `E_{\mu_0}[(1-f)g^2]` | `1-f\le1`，但在真空（`V=0`）点态为 `0` ⇒ 无点态下界 | 点态失效（= `C2R-14` 真空 `q_{\rm lin}=1`） |
| `\mathcal D_3` | `E_{\mu_0}[f(1-f)g^2]` | 同 `\mathcal D_1`，且多一个 `f\le1` | 同上 |
| `\mathcal D_2` | `E_{\mu_0}[(M_fg)(1-K)(M_fg)]` | `K` 的谱隙在 `\mathbf 1^\perp` 上 `=O(\pi^2/L^2)`（`docs/C2R-14-KQ-GAUSSIAN-TEST.md` §3：下一模给 `1-q=O(\pi^2/L^2)`） | **`L`-非一致**（自由隙） |

⇒ **缺口是 `\mathcal D_2` 的常数**：它有 `\mathbf 1` 的零模（`K\mathbf 1=\mathbf 1`），去掉零模后的常数就是自由场的 `O(1/L^2)`。而 `\mathcal D_1+\mathcal D_3` 没有统一下界（真空点态为零）。**两项失败的原因是不同性质的**：`\mathcal D_2` 是"常数太小且随 `L` 退化"，`\mathcal D_1+\mathcal D_3` 是"点态无下界、只能平均"。

---

## §3 弱化版 `(SD-bridge)_w`：只沿轨道、只要平均

**`(SD-bridge)_w`（本轮的可投入靶形）**
$$ \forall\beta\ \exists\theta(\beta)>0\ \exists t_0(\beta)<\infty\ \forall L\ \forall t\ge t_0:\quad E_{\mu_0}\big[(1-f^2)\,f_t^2\big]\ \ge\ \theta(\beta)\,K(t). $$
由 §2.2，它**蕴含** `(SD_0)` ⇒ 蕴含 C-2。三条性质：
- **不是 Poincaré 型**：它只涉及**一个函数** `f_t` 与**一个乘子** `(1-f^2)` 的**二点相关**，不对所有 `f` 量化 ⇒ 不落"更强分支"。
- **不需要 `L`-一致常数**：`\theta` 与 `L` 无关即可（`\theta` 可 `\beta`-小）。
- **`t_0` 仍任意**（§1）⇒ 可直接取 `t_0=0` 或 `t_0=O(1/\theta)`，无瞬态问题。

**为什么它是"精确缺口"而不是"再弱化一点就好"**：若 `E_{\mu_0}[1-f^2]` 有正下界（它是**单个 plaquette 的 Haar 平均**，`1-\big(\int e^{-\beta(1-q_P)}dU\big)^{n_P}`，可算）且 `f_t^2` 与该乘子"不相关"，则 `(SD-bridge)_w` 会以 `\theta=\Omega(1)` 成立 ⇒ 撞 §2.2 校准②（与 D1 矛盾）。⇒ **`(SD-bridge)_w` 的真值只可能在 `\theta=O(a(\beta))` 分支**，即 `f_t^2` 的重量必须几乎全部落在 `(1-f^2)` 极小处（`V\lesssim a(\beta)`，近真空）。这是该靶形的**结构预测**，也是下一轮的第一个可判定检验（V-NM13-2）。

---

## §3bis 挤压与"一个数决定"（`[T]`，条件于 §2.1 前提）

令
$$ \rho(t)\ :=\ \frac{E_{\mu_0}[(1-f^2)f_t^2]}{K(t)}\ \in[0,1]. $$
由 §2.2 与 `K(t)-K(t+1)=(1-r(t))K(t)`：
$$ \boxed{\ 0\ \le\ \rho(t)\ \le\ 1-r(t)\ \le\ 1-\mu\ =\ 1-e^{-t_1}\ }\qquad\forall t,\beta,L . $$
三条同时成立：
1. **下界 ⇒ 隙**：若 `\exists\theta>0\ \forall t\ge t_0:\rho(t)\ge\theta`，则 `t_1\ge-\log(1-\theta)\ge\theta`（即 `(SD_0)`）。
2. **D1 形状直接给 `(RG\text{-}1)`**：若 `\rho(t)\ge c\,a(\beta)`，则 `t_1\ge c\,a(\beta)`——**这正是 `(RG\text{-}1)` 的形状**（不是弱化版）⇒ `(SD-bridge)_w` 若以物理常数成立，同时给 C-2 与 C-3b 的速率形。
3. **上界是硬的**：`\rho(t)\le1-e^{-t_1}`。在 D1 标度下大 `\beta` 处 `1-e^{-t_1}\approx a(\beta)` ⇒ **`\rho(t)\lesssim a(\beta)` 必须有**；任何"`\rho=\Omega(1)`"的**证明**都自相矛盾（V-NM13-2）——只可能是前提错。

**判决性检验（一个数；数值交 `辅助证明bot1`，遵 `AGENTS.md` §7/§7.5/§7.7 与四维闸门）**：量
$$ \hat\rho(t)\ :=\ \frac{\langle(1-f^2)\,f_t^2\rangle_{\mu_0}}{\langle f_t^2\rangle_{\mu_0}},\qquad t=1,2,3;\quad \beta=0.3,\ 1.5,\ 2.5,\ 4.0, $$
（`f=e^{-V/2}`、`V` = 空间 plaquette 作用量，`\mu_0` = 时间片乘积 Haar，`f_t=T^{t/2}Q`）。两种结果都改变状态：
- `\hat\rho(t)=O(a(\beta))`（随 `\beta` 指数下降）⇒ `M_fKM_f` 图景**自洽**，`(SD-bridge)_w` 的常数档位被钉死，只剩证明；
- `\hat\rho(t)=\Omega(1)`（对 `\beta` 不降）⇒ **`K\preceq\mathbf 1` 或 `M_f\preceq\mathbf 1` 必有一条不成立** ⇒ 这是对 `T=M_fKM_f`（`W_2`/Gaussian 全线）的结构否证，并一并解释 `q_{\rm lin}=1`（真空）与 `H^-`（`q_{\rm lin}>1`）为何"恰好"集体失效。

这是本路目前**唯一**一次单点判决：一个可测量的数把"欠一条证明"与"前提错"分开。

---

## §4 与 D1 的相容性、与筛子 S 的冲突边界

| 形式 | 常数 | D1（`t_1\le m_{\rm phys}a`）给出的形状 | 备注 |
|---|---|---|---|
| `(SD_0)`（一阶/Dirichlet） | `\theta=1-e^{-t_1}` | **`\theta=O(a(\beta))`** | 本文件的路 |
| `(SDC_2^*)`（二阶/曲率，`NEWMECH-12`） | `c=2\cosh t_1-2` | **`c=O(a(\beta)^2)`** | 不是同一个常数 |
| 任何候选 | `\theta=\Omega(1)` 或 `\Omega(\beta^p)` | 与 D1 矛盾 | **筛子 S 拒** |
| 任何候选 | `\theta=O(a^2)` | 与 D1 **相容**（`a^2\ll a`） | 但比所需弱：够 unscaled C-2、不够 `(RG\text{-}1)` |
| 任何候选 | `\theta\asymp a`，常数 `\le m_{\rm phys}` | D1 的**精确形状** | 目标 |

⇒ **回答 Chief 点 3**：`(SD-bridge)` 若只能给 `\theta\sim a`，与 D1 **不冲突**（这正是 `(RG\text{-}1)` 的形状）；只有给 `\Omega(1)`/`\Omega(\beta^p)` 才撞筛子 S；`O(a^2)` 不撞 S，但不满足 `(RG\text{-}1)`（仍满足 stage-2 的 unscaled `(I_\lambda)`）。**上一轮把 `c=O(a^2)` 写成"筛子 S 的曲率语言形状"是对的（曲率形式），但不能搬到一阶形式**（V-NM13-3）。

---

## §5 与 A/D/R/S 四道封条、`G1''`、C-3b 的关系

| 封条/工具 | `(SD_0)`/`(SD-bridge)_w` 的位置 |
|---|---|
| **A（信息量）** | 盲性定理只封"单个固定核的算术平均"；`(SD_0)` 是**算子/Dirichlet 型**陈述、`(SD-bridge)_w` 是**乘积测度下的二点相关**，都不是固定核平均 ⇒ **不撞 A** ✓ |
| **D（方向）** | 它给 `K(t)-K(t+1)` 的**下界** ⇒ 等价地给 `K` 的**衰减率下界** = **隙侧** ✓；在 `\nu^{(N)}`/free/M6 上**失败**（`\theta\to0`）⇒ 判别力非零 ✓ |
| **R（定义域）** | 不是收敛级数截断、无 `\beta`-窗 ⇒ 过 R ✓（但其中的估计不得退化成曲面级数截断） |
| **S（速率形状）** | `\theta=O(a)` 与 D1 相容 ✓；`\Omega(1)` 才被拒（§4） |
| `G1''` | 作**靶**不受约束；作**输入**是隙等价 ⇒ 只能作靶（§1 已写明） |
| C-3b | `\gamma_*` 可共用；`\beta(a)`、`\Sigma\eta`、Borel 参数**不借** |

---

## §6 状态、依赖、下一手

| 件 | 判 | 位置 |
|---|---|---|
| `(SD_0)` ⟺ C-2；`t_0(\beta)` 任意（`1-r(t)\downarrow1-\mu`） | **`[T]`** | §1 |
| 三项分解恒等式 + 三项全正 | **`[T]`** | §2.1 |
| `K(t)-K(t+1)\ge E_{\mu_0}[(1-f^2)f_t^2]` | **`[T]`** | §2.2 |
| 2D 退化（`M_f\equiv1` ⇒ 右端 `=0`）校准 | **`[T]`** | §2.2 |
| `\mathcal D_2` 的常数 `=O(\pi^2/L^2)`（自由隙） | **`[T]`**（引 `C2R-14` §3） | §2.3 |
| `(SD-bridge)_w` 的等价强度与"非 Poincaré" | **`[T]`** | §3 |
| `(SD-bridge)_w` 的真值 | **`[U]`**（本轮唯一未证件） | §3 |
| D1 相容表（`\theta=O(a)` vs `c=O(a^2)`） | **`[T]`** | §4 |
| C-2 全 `\beta` | **`[U]`（未变）** | — |

**依赖声明.** 三项分解的成立依赖 `T=M_fKM_f` 与 `0\prec M_f\preceq\mathbf 1`、`0\preceq K\preceq\mathbf 1`（`[C]`：`M_f\preceq1` 由 `V\ge0`；`K\preceq1` 由 heat 核 `K\mathbf 1=\mathbf 1` 且自伴）。若 `K` 不 `\preceq1`，则 `\mathcal D_2` 与合并步失效——这是第一个要核的结构前提。本文件不产生 `[T]` 机制；C-2 仍 `[U]`。未改他人文件；本轮无数值作业。

**下一手（具体三条）**
1. **核结构前提**：`K\preceq\mathbf 1` 与 `K\mathbf 1=\mathbf 1` 在 `docs/C2R-13-NONSYNC-COUPLING.md` §1.1 的核里是否成立（若 `K` 只是 `T` 的"部分因子"、不满足 `K\mathbf 1=\mathbf 1`，则 `\mathcal D_2` 的零模消失、常数不再由 `L` 控制——这会**改善** `\mathcal D_2`）。
2. **检验 V-NM13-2（数值，交 `辅助证明bot1`）**：量 `\varrho(t):=E_{\mu_0}[(1-f^2)f_t^2]/\|f_t\|^2` 与 `t_1` 的比。预测：`\varrho=O(a(\beta))`。若量到 `\varrho=\Omega(1)`，则 `K\preceq\mathbf 1` 或 `M_f\preceq\mathbf 1` 必有一条不对。
3. **`\mathcal D_1+\mathcal D_3` 的平均下界**：只需 `E_{\mu_0}[(1-f^2)f_t^2]\ge\theta\|f_t\|^2`，即"`f_t^2` 的重量落在 `V\gtrsim\theta` 上的比例 `\ge\theta`"。这是一条**单事件**估计，比 Poincaré 弱得多，也是本路唯一还没被结构性关闭的入口。
