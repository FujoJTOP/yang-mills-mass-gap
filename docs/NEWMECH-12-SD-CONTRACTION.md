# NEWMECH-12 · SD 不等式 + 严格收缩：地板引理与曲率形式

> goal `goal-77d839a8` · 第 30 轮 · 2026-11-29
> 状态: **`[U]`**（C-2 未变）。本文件：① **地板引理（`[T]`）**：Chief 要的第一阶形状 `K(t+1)\le\rho K(t)+c` 在 `c>0` 常数时**判别力为 0**（只给 `\nu(\{0\})\le c/(1-\rho)`），唯一有用版本是 `c=0`，而那正是 C-2；② **曲率形式 `(SDC_2^*)`（`[T]`）**：`K(t+1)+K(t-1)-2K(t)\ge c(\beta)K(t)` 与 C-2 **精确等价**，且 `\mathcal C_2(t)=\|(1-T)T^{(t-1)/2}Q\|^2\ge0`——**方向天然对齐**（第一个）；③ 缺的那一条：把 CF395/CF396 的 **Gibbs/Langevin Dirichlet 型**（`\beta`-方向）转成**转移矩阵 Dirichlet 型**（`t`-方向），这是精确缺口。不宣称 `[T]` 机制。
> 前置: `docs/CF395-IBP-RESPONSE-BOUND.md`（IBP-1、物种符号、`1/\beta` 界）、`docs/CF396-DELTA-FROM-SPECIES.md`（IBP-2、`\beta\mathrm{Var}(\mathcal G_v)` 恒等式）、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4 定理 4.1、`docs/NEWMECH-11-ONE-SIDED-DEFECT-GAS.md`（方向引理）、`docs/AUDIT-NEWMECH-ACID-TEST.md` §17（筛子 R、G1″）
> 若本文件推翻了某结论：无（但记 **V-NM12-1**：把"严格收缩"写成第一阶 + 常数加项，在本项目里**不作靶**，依据 §2）。

---

## §0 三句结论

1. **地板引理（`[T]`）**：`K(t+1)\le\rho K(t)+c`（`\rho<1`、`c\ge0` 常数、`L`-一致）⇒ 迭代给 `K(t)\le\rho^tK(0)+c/(1-\rho)` ⇒ `\nu(\{0\})\le c/(1-\rho)`。**`c>0` 时不排除零能原子**（见证：`\nu=\delta_0` 满足它，取 `c=\delta_0(1-\rho)`）⇒ 判别力 0（筛子 D）。⇒ 该形状只有 `c=0` 有用，而 `c=0` 就是 C-2 本身。
2. **曲率形式（`[T]`，等价）**：
   $$ \textbf{(SDC}_2^*)\qquad \forall\beta\ \exists c(\beta)>0\ \forall L\ \forall t\ge1:\quad K(t+1)+K(t-1)-2K(t)\ \ge\ c(\beta)\,K(t). $$
   它与 C-2 **精确等价**（§3）。且 `\mathcal C_2(t):=K(t+1)+K(t-1)-2K(t)=\|(1-T)T^{(t-1)/2}Q\|^2`，其中 `Q` 是 plaquette 可观测、`K(t)=\|T^{t/2}Q\|^2` ⇒ 要的是**一个拟范数（Dirichlet 型）对 `L^2` 范数的一致下界**。这是本轮唯一**方向对齐**的形状：受约束的是**二阶差分**，不是 `K` 本身（故不撞 `NEWMECH-11` 的方向引理）。
3. **缺的那一条**：`(SDC_2^*)` 的左端是**转移矩阵的 Dirichlet 型**；CF395/CF396 的 IBP 恒等式给的是**Gibbs 测度的 Dirichlet 型**（`\beta`-方向，`\mathrm{Cov}(\partial_\theta S,\cdot)` 就是 `(1/\beta)\partial_\beta` 型）。两者之间的桥是把 `T=M_fKM_f` 的 `1-T` 用 `\partial_\theta` 表达并**双向比较**——现有语料没有这一条。

---

## §1 现有恒等式（逐字，`[T]`）

- **IBP-1（`docs/CF395-IBP-RESPONSE-BOUND.md` §1）**：单链角 `\theta`，`\mu\propto e^{-\beta S-\Phi}`、`\Phi=-2\ln\sin\theta`、`\Phi'=-2\cot\theta`，
  $$ E_\mu[\partial_\theta g]\ =\ \beta\,\mathrm{Cov}_\mu(\partial_\theta S,\,g)\ +\ \mathrm{Cov}_\mu(\Phi',\,g). $$
- **物种符号（同文件 §2，`[T]`，引自 `CF393`）**：`\mathrm{Cov}_\mu(\Phi',q_P)\le0`；配合 `\partial_\theta q_P=-\sin\theta\le0`、`\partial_\theta S\ge0` ⇒ `|\mathrm{Cov}(\partial_\theta S,q_P)|\le1/\beta`（`L`-无关、全 `\beta`）。
- **IBP-2（`docs/CF396-DELTA-FROM-SPECIES.md` §1–§2）**：全局方向 `v=(1,\dots,1)`、`\mathcal G_v=\langle v,\nabla S\rangle`，
  $$ \beta\,\mathrm{Cov}(\mathcal G_v,g)=E[(\nabla g)\cdot v]-\mathrm{Cov}(\Phi'_v,g),\qquad \beta\,\mathrm{Var}(\mathcal G_v)=E[H^S_{vv}]+|\mathrm{Cov}(\Phi'_v,\mathcal G_v)|. $$
- **关键观察（本文件新增）**：以上两条的右端都是 `\mathrm{Cov}(\partial_\theta S,\cdot)`／`\mathrm{Cov}(\mathcal G_v,\cdot)`，而 `\partial_\beta\mu=-\mu S` ⇒ 这类量就是 **`(1/\beta)\partial_\beta`-型（响应/热力学方向）**。它们约束**改变 `\beta`** 时量怎么动，**不**约束**沿 `t` 衰减**。这是"SD 给收缩"这条路遇到的第一个结构事实，也是 §4 缺口的来源。

---

## §2 第一阶形状与地板引理 `[T]`

**陈述（第一阶形状，Chief 的形状）.** `\exists\rho(\beta)<1\ \exists c(\beta)\ge0\ \forall L\ \forall t:\ K(t+1)\le\rho K(t)+c`。

**地板引理.** 若上式成立（`c` 与 `t,L` 无关），则
$$ K(t)\ \le\ \rho^tK(0)+\frac{c}{1-\rho}\quad\Longrightarrow\quad \nu(\{0\})=\lim_tK(t)\ \le\ \frac{c}{1-\rho}. $$
**证明.** 迭代；由完全单调性 `K` 单调不增，故 `\lim K(t)=\nu(\{0\})` 存在且 `\le` 右端。∎

**推论（V-NM12-1，`[T]`）.** ① `c>0` 时 `\nu(\{0\})\le c/(1-\rho)` 允许**任意** `\nu(\{0\})\le c/(1-\rho)`，故该形状**不排除零能原子**；见证 `\nu=\delta_0`（`K\equiv1`）满足它（取 `c=\delta_0(1-\rho)`）⇒ **判别力 0**（筛子 D）。② 要它给出 C-2，必须 `c=0`；而 `c=0` 时它等价于几何衰减 `K(t)\le K(0)\rho^t`，即 C-2 的定理 4.1(1) 形式。⇒ **"第一阶 + 常数加项"不是较弱的目标，而是"要么空、要么就是目标"。**

**⇒ 结论：`\rho<1` 的严格收缩必须以"加项 `=0`"或"加项与 `K(t-1)` 成比例"的形式出现；后者的正确载体是二阶差分（§3）。**

---

## §3 曲率形式 `(SDC_2^*)`：等价定理与判别力

### §3.1 陈述与等价

$$ \textbf{(SDC}_2^*)\qquad \forall\beta\ \exists c(\beta)>0\ \forall L\ \forall t\ge1:\quad \mathcal C_2(t):=K(t+1)+K(t-1)-2K(t)\ \ge\ c(\beta)\,K(t). $$

**定理（`[T]`）.** `(SDC}_2^*)` ⟺ C-2（即 `t_1:=\inf\operatorname{supp}\nu>0` 且 `L`-一致）。更精确地：`(SDC}_2^*)` 成立时 `t_1\ge\sqrt{c}`；反之 `c:=2\cosh t_1-2\ge t_1^2` 可取。

**(⇐) 证明.** 谱表示 `K(t)=\sum_nw_n\lambda_n^t`、`\lambda_n=e^{-E_n}`：
$$ \mathcal C_2(t)=\sum_nw_n\lambda_n^t\big(2\cosh E_n-2\big)\ \ge\ \big(2\cosh t_1-2\big)K(t), $$
用了 `E_n\ge t_1` 与 `2\cosh` 在 `[0,\infty)` 上增。取 `c=2\cosh t_1-2`（`\ge t_1^2`）。∎

**(⇒) 证明（反证）.** 设 `(SDC}_2^*)` 成立而 `t_1=0`。取 `\varepsilon>0`。拆 `\mathcal C_2(t)`：
- `E_n\le\varepsilon`：`4\sinh^2(E_n/2)\le\varepsilon^2\cosh\varepsilon` ⇒ 贡献 `\le\varepsilon^2\cosh\varepsilon\,K(t)`；
- `E_n>\varepsilon`：`4\sinh^2(E_n/2)\le e^{E_n}` 且 `e^{-tE_n}\le e^{-t\varepsilon}` ⇒ 贡献 `\le e^{-(t-2)\varepsilon}K(0)`。

故 `\mathcal C_2(t)\le\varepsilon^2\cosh\varepsilon\,K(t)+e^{-(t-2)\varepsilon}K(0)`。又 `t_1=0` ⇒（`K(t)\ge e^{-t\delta}\nu([0,\delta])`）`-(1/t)\log K(t)\to0`，即 `\forall\delta>0\ \exists T:K(t)\ge e^{-\delta t}`（`t\ge T`）。取 `\delta=\varepsilon/2`：
$$ \frac{\mathcal C_2(t)}{K(t)}\ \le\ \varepsilon^2\cosh\varepsilon\ +\ K(0)\,e^{2\varepsilon}\,e^{-t\varepsilon/2}\ \xrightarrow[t\to\infty]{}\ \varepsilon^2\cosh\varepsilon . $$
故 `c\le\varepsilon^2\cosh\varepsilon` 对一切小 `\varepsilon` 成立 ⇒ `c\le0`，矛盾。∎

### §3.2 正性与方向（为什么这个形状对）

$$ \mathcal C_2(t)=\langle Q,\,T^{t-1}(1-T)^2Q\rangle=\big\|(1-T)T^{(t-1)/2}Q\big\|^2\ \ge0,\qquad K(t)=\big\|T^{t/2}Q\big\|^2, $$
（用 `T\succeq0`，即 C-1）。于是 `(SDC}_2^*)` 就是
$$ \big\|(1-T)T^{(t-1)/2}Q\big\|\ \ge\ \sqrt{c(\beta)}\ \big\|T^{t/2}Q\big\|\qquad\forall t, $$
即**一个拟范数（Dirichlet 型）对 `L^2` 范数的 `t`-一致下界**。三个特征：
- **方向对齐**：要的是**正量 `\mathcal C_2`** 的下界；`\mathcal C_2=\|\cdot\|^2` 自动非负。`docs/NEWMECH-11-ONE-SIDED-DEFECT-GAS.md` 的方向引理只排除"对 `K` 本身的下界"（那给的是 `t_1` 的上界）；`\mathcal C_2` 是**差分**，不受该引理限制。
- **不是矩型输入**：它约束的是 `2\cosh E-2` 的 `\nu_t`-平均的**一致下界**，不是固定 `p` 的矩 `\int E^{-p}d\nu\le C`；故 `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 定理 4.2 的重整化见证（`\nu_\delta=\delta\delta_0+(1-\delta)\nu_{\rm reg}`）**违反** `(SDC}_2^*)`（原子使 `t_1=0`，由 §3.1(⇒)）⇒ 它不在被排除的类别里（正因为它是**等价强度**）。
- **形状（供筛子 S 用）**：由 `c=2\cosh t_1-2\approx t_1^2` 与 D1 的 `t_1\le m_{\rm phys}a(\beta)`，得
  $$ c(\beta)\ =\ O\big(a(\beta)^2\big)\ =\ O\big(e^{-2\gamma_*\beta}\big). $$
  ⇒ **筛子 S 在曲率语言下变成 `c(\beta)=O(a(\beta)^2)`**：给 `c=\Omega(1)` 或 `\Omega(\beta^p)` 的候选仍直接拒；给 `c\sim a(\beta)`（即 `t_1\sim\sqrt{a}`）也与 D1 矛盾。这是本文件给筛子 S 的**语言转换**（新增，可直接用）。

### §3.3 四模型酸测（判别力不为零）

| 模型 | `t_1` | 机制应给的 `c` | 判定 |
|---|---|---|---|
| 无质量自由场（非紧） | `O(1/L^2)` | `c=2\cosh t_1-2=O(1/L^4)\to0` | **失败 ✓**（任何 `L`-一致 `c>0` 在 free 上为假） |
| M6（紧、`m=0`） | `0` | `c=0` | **失败 ✓** |
| 2D YM（`t_1=3g^2/8`） | `>0` | `c>0` | **判据通过**（按 `docs/AUDIT-NEWMECH-ACID-TEST.md` §16 口径，用 4D `a(\beta)` 记 `N/A`、不计分） |
| 单 plaquette | 无标度 | — | `N/A` |

⇒ 与 `NEWMECH-10`/`NEWMECH-11` 的两条候选不同：**这一条在 free 与 M6 上的"失败"是实质的**（`c>0` 被否证），不是空过。判别力不为零。

---

## §4 SD/IBP 如何供给 `(SDC_2^*)`：接法与缺的那一条

### §4.1 两个 Dirichlet 型

- **转移矩阵（`t`-方向）**：`\mathcal C_2(t)=\|(1-T)T^{(t-1)/2}Q\|^2`（§3.2）。要的是它 `\ge cK(t)`。
- **Gibbs/Langevin（`\beta`-方向）**：由 IBP-2，`\beta\mathrm{Var}(\mathcal G_v)=E[H^S_{vv}]+|\mathrm{Cov}(\Phi'_v,\mathcal G_v)|`，即 `\mathrm{Var}(\mathcal G_v)` 是**物种符号转正后的 Dirichlet 型**；IBP-1 给单链版本 `|\mathrm{Cov}(\partial_\theta S,q_P)|\le1/\beta`。

### §4.2 接法（骨架，`[C]`）

用 `T=M_fKM_f`（`docs/C2R-13-NONSYNC-COUPLING.md` §1.1）与 `K` 的核表示：
$$ 1-T\ =\ 1-M_fKM_f\ =\ \underbrace{(1-M_f)}_{局部}+\underbrace{M_f(1-K)M_f}_{核}+\underbrace{(M_f-1)M_fK M_f}_{\text{交叉}}, $$
再把 `1-K` 用 `\partial_\theta`（`K` 的 Gaussian 核 ⇒ `1-K` 是 Laplacian 的谱函数）表达，把 `1-M_f` 用 `\partial_\theta S` 表达。目标形状：
$$\text{（V-NM13-1 更正：本行原写 } \mathcal C_2\ge c_1E[(\nabla f_t)^2]\text{ 是\textbf{方向错}的——因 }1-T\preceq1 \text{ 给 } \mathcal C_2=\langle g,(1-T)^2g\rangle\le\langle g,(1-T)g\rangle\text{，故 Dirichlet 型的下界\textbf{不能}下推给 } \mathcal C_2\text{。）}$$
正确的桥是**一阶** Dirichlet 型（见 `docs/NEWMECH-13-SD-BRIDGE.md` §2）：
$$ K(t)-K(t+1)=\big\langle f_t,(1-T)f_t\big\rangle\ \ge\ c_1(\beta)\,\underbrace{E_\mu\!\big[(\nabla f_t)^2\big]}_{\text{Gibbs Dirichlet 型}}\ \ge\ c_2(\beta)\,\|f_t\|^2,\qquad f_t:=T^{t/2}Q . $$
第一步（把 `\mathcal C_2` 从下方控住）是 **`[C]`**：`M_f`、`K` 的显式结构在库内是有的（`C2R-13` §1.1、`C2R-14` 的 Gauss 核 `q_{\rm lin}`），但没有写成分解后逐项的界。第二步（Gibbs Dirichlet 型 `\ge` `L^2`）就是 **Gibbs 测度的 Poincaré 不等式**。

### §4.3 缺的那一条（精确）

$$ \textbf{(SD\text{-}bridge)}\qquad \exists\theta(\beta)>0\ \forall L\ \forall f\in L^2_0\ \text{在 plaquette 通道}:\quad E_\mu\big[(\nabla f)^2\big]\ \ge\ \theta(\beta)\,\|f\|^2_{L^2(\mu)}. $$
- 这条**不是**被排除的"区域/单点条件 Poincaré"（`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §5 的结论是**局部**条件常数不能 `L`-一致；这里是**全局**比较，且右端是 `L`-无关的小常数 `\theta(\beta)`）。
- 但它**严格强于** C-2（Gibbs Poincaré ⇒ 转移矩阵隙，反向不成立）⇒ 它不能作"输入"，只能作**等价/更强**分支 ⇒ 按 `docs/AUDIT-NEWMECH-ACID-TEST.md` §3.1 判据 A，必须**点名**这一点。
- 因此 §4.2 的接法若走"Gibbs Poincaré"这一步，就落进"更强分支"⇒ **不作本轮靶**。真正需要的是**弱化版**：只要求 `(\nabla f_t)^2` 的 Gibbs 积分沿 `T`-轨道 `f_t=T^{t/2}Q` 有下界（不是所有 `f`）。这条弱化版在语料里**没有**，是精确缺口。

---

## §5 与方向引理、筛子 S/D/R、G1″ 的关系

| 对象 | 关系 |
|---|---|
| `NEWMECH-11` 方向引理 | 只约束"对 `K` 的下界"；`(SDC_2^*)` 约束**二阶差分**的下界 ⇒ 不被它覆盖（§3.2） |
| `NEWMECH-11` 筛子 D | 判据是"主不等式在 `\nu^{(N)}` 上自动成立"；`(SDC_2^*)` 在 `\nu^{(N)}`（`t_1\to0`）上**失败** ⇒ **通过筛子 D** ✓ |
| 筛子 S | 曲率语言下的形状是 `c=O(a(\beta)^2)`（§3.2 新增）；给 `\Omega(1)`/`\Omega(\beta^p)` 仍直接拒 |
| 筛子 R | `(SDC_2^*)` 不是收敛幂级数截断，不撞 R；但 §4.2 若退化成"曲面级数截断"则撞 |
| `G1″` | 机制主命题不受 `G1′` 约束；但 `(SD\text{-}bridge)` 若作**输入**则是隙等价（§4.3）⇒ 只能作靶、不能作输入 |
| C-3b 边界 | `c=O(a^2)` 用到 `\gamma_*`（可共用）；`\beta(a)`/`\Sigma\eta` 不借 |

---

## §6 状态、依赖、下一手

| 件 | 判 | 位置 |
|---|---|---|
| 地板引理（第一阶 + 常数加项判别力 0） | **`[T]`** | §2 |
| `(SDC_2^*)` ⟺ C-2 | **`[T]`** | §3.1 |
| `\mathcal C_2=\|(1-T)T^{(t-1)/2}Q\|^2` 与方向对齐 | **`[T]`** | §3.2 |
| 筛子 S 的曲率语言形状 `c=O(a^2)` | **`[T]`** | §3.2 |
| 四模型酸测（free/M6 实质失败、2D 判据通过） | **`[T]`** | §3.3 |
| §4.2 接法（`1-T` 的三项分解） | **`[C]`** | §4.2 |
| `(SD\text{-}bridge)` 弱化版（沿 `T`-轨道的 Gibbs Dirichlet 下界） | **`[U]`**（精确缺口） | §4.3 |
| C-2 全 `\beta` | **`[U]`（未变）** | — |

**依赖声明.** 本文件不产生 `[T]` 机制；`(SDC_2^*)` 是 C-2 的**等价重述**（"残余 = 靶"），其价值是**形状**：受约束对象从 `K`（下界无用）换成 `\mathcal C_2`（`\|\cdot\|^2`，方向对齐），且把筛子 S 翻成 `c=O(a^2)`。IBP 的两条恒等式逐字引自 `docs/CF395-IBP-RESPONSE-BOUND.md`、`docs/CF396-DELTA-FROM-SPECIES.md`，方向判断（β-方向 vs t-方向）是本文件新增。未改他人文件；本轮无数值作业。

**下一手（具体两条）**
1. **弱化 `(SD\text{-}bridge)`**：只对 `f_t=T^{t/2}Q` 这一条轨道要求 `E_\mu[(\nabla f_t)^2]\ge\theta\|f_t\|^2`，并对 `t\ge t_0(\beta)` 而非全 `t`。若这一版成立，它**不**强于 C-2（可能严格弱），可以作为一步。
2. **`1-T` 的三项分解逐项估**（§4.2）：`(1-M_f)`、`M_f(1-K)M_f`、交叉项。库内 `M_f`、`K` 的显式结构已就位（`docs/C2R-13-NONSYNC-COUPLING.md` §1.1、`docs/C2R-14-KQ-GAUSSIAN-TEST.md`），缺的是逐项界——这是本路唯一还没有被结构性关闭的入口。
