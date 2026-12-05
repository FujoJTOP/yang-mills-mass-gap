# GAP-VAR-21 · `(AB)` 的环境加权：Z2 精确 logistic 公式、bench 标定（`(AB)` 在 3D Z2 上余量 `e^{7β}`）、以及目标形式的更正

> goal `goal-77d839a8` · 第 73 轮（C 链；接 G349/G356）· 2026-11-29
> 状态: **`[T]`**（§1 Z2 环境公式与三条推论；§2 bench 标定；§3 目标形式与 KP 阈值算术）+ **`[U]`**（§4 环境加权 Peierls 不等式；`(AB)` 本体；大 `|B|` 饱和问题）
> 前置: `docs/GAP-VAR-20-AB-JOINT-CONDITIONAL.md`、`docs/GAP-VAR-19-ONEEDGE-G1UNIF-JC-DIRECTION.md`、`docs/C2R-R14-MID2-CANCELLATION.md`、`research/cf/_rb_1.out`（辅助证明bot1 的 `R_B` 表）
> 若本文件推翻了某结论：**更正** 群内对 `R_B` 数据的读法——`R_B≈e^{8(|B|−1)β}` **不否证 `(AB)`**（它只否证"乘积/树界常数 `O(1)`"）；同时**更正** `(AB)` 的目标形式：常数允许 `poly(β)`，指数级常数才是不允许的。**不改他人文件；六环与 C-2 判级不变。**

---

## §0 三句

1. **Z2 环境公式（`[T]`，精确）**：固定除共享链 `u` 外的全部链，`q_P=c_Pu`、`q_Q=c_Qu`（`c_P,c_Q\in\{\pm1\}`），则条件权重 `\propto e^{\beta C u}`，`C:=\sum_{P'\ni u}c_{P'}`，且
   $$\boxed{\ p:=\nu(\eta_P\mid\mathrm{env})=\frac{1}{1+e^{2\beta c_PC}},\qquad \nu(\eta_P\eta_Q\mid\mathrm{env})=p\cdot\mathbf 1\{c_P=c_Q\},\qquad \operatorname{Cov}_{\rm cond}=c_Pc_Q\,p(1-p)\ }$$
   第三条即 辅助证明bot1 的精确式，前两条把它**闭合**：`p` 是环境变量 `c_PC` 的显式函数。
2. **bench 标定（`[T]`）**：由 `research/cf/_rb_1.out` 的 `\mu_1` 与 `R_B` 反解联合指数 `e_B:=-(1/\beta)\ln\mu(\eta_B)`，得 **`e_B/\beta\approx 8`（`|B|=2`）、`\approx 15`（`|B|=3,4`），与 `|B|` 几乎无关**。而 `(AB)` 的右端指数是 `|B|` ⇒ **bench 上 `(AB)` 的余量是 `e^{(e_B-\beta|B|)}\approx e^{6\beta}`（`|B|=2`）、`e^{11\beta}`（`|B|=4`）**：`(AB)` 在 3D Z2 上**不可能被检验**。`R_B\approx e^{8(|B|-1)\beta}` 只反映 `\mu_1` 本身是 `e^{-8\beta}`，只否证"乘积/树界常数 `O(1)`"（`\beta=3` 需 `c_2\gtrsim10^8`）。
3. **目标形式更正（`[T]`）**：`(AB)` 需要的常数只需**多项式**：`\mu(\eta_B)\le(C\beta^{1/2})^{|B|}e^{-\beta|B|}`（KP 阈值只移 `O(\ln\beta)`）；指数级常数才是致命的（§3 表）。

---

## §1 Z2 精确环境公式（`[T]`）

**模型.** 链比特 `u_l\in\{\pm1\}`，plaquette `q_P=\prod_{l\in P}u_l`，缺陷 `\eta_P=\mathbf 1\{q_P=-1\}`，Gibbs 权 `e^{\beta\sum_P q_P}`。固定除 `u` 外的链：`q_P=c_Pu`（`c_P` = 该 plaquette 其余三链之积），含 `u` 的 6 个 plaquette 给条件权 `e^{\beta u C}`，`C=\sum_{P'\ni u}c_{P'}\in\{-6,-4,\dots,6\}`。

**推导.** `\nu(u=\pm1)\propto e^{\pm\beta C}`；`\eta_P=\mathbf 1\{u=-c_P\}` ⇒
$$\nu(\eta_P)=\frac{e^{-\beta c_PC}}{e^{\beta C}+e^{-\beta C}}=\frac1{1+e^{2\beta c_PC}},\qquad
\nu(\eta_P\eta_Q)=\begin{cases}p,&c_P=c_Q\ (\eta_P\equiv\eta_Q),\\ 0,&c_P=-c_Q\ (\eta_Q\equiv1-\eta_P).\end{cases}$$
⇒ `\operatorname{Cov}_{\rm cond}=c_Pc_Qp(1-p)`。∎

**三条推论（都可核）：**

- **`(i)` 两个分支不是同一个集合.** `p\to1`（缺陷几乎必然）⟺ `c_PC\le-1`，即**反齐**（`c_P` 与多数 staple 反号）。`\operatorname{Cov}_{\rm cond}\approx-\tfrac14`（实测到的 `-0.25`）⟺ `p\approx\tfrac12` ⟺ `c_PC\approx0`，即**平衡**环境。⇒ "负协方差分支强"与"缺陷几乎必然"是两件不同的事；前者不威胁 `(AB)`，后者才是 `(AB)` 的唯一天敌。
- **`(ii)` 联合条件概率只有两种值.** `\nu(\eta_P\eta_Q\mid\mathrm{env})\in\{0,p\}`。⇒ `\mu(\eta_P\eta_Q)=E[p\,\mathbf 1\{c_P=c_Q\}]`；正关联的全部来源是 `c_P=c_Q` 与 `p` 大的环境**同时**出现。
- **`(iii)` 最坏环境与 SU(2) 的反齐环境同构.** 令 `c_P=c_Q=c`、四个其余 staple 全取 `-c` ⇒ `C=-2c`、`c_PC=-2` ⇒ `p\to1`，且 `c_P=c_Q` ⇒ 联合 `\to1`。这与 `docs/GAP-VAR-20-…md` §3 的 `M=-2A_P` 反齐环境**逐一对应**（`-2A_P` ↔ `C=-2c`）。⇒ 两个模型的"坏环境"是同一件事，Z2 给了它的精确概率。

---

## §2 bench 标定（`[T]`，数据取自 `research/cf/_rb_1.out`）

用 `\mu_1`（六个 plaquette 逐位相同）与 `R_B` 中位数反解 `e_B=-(1/\beta)\ln\mu(\eta_B)`：

| `\beta` | `\ln\mu_1` | `e_2/\beta` | `e_3/\beta` | `e_4/\beta` |
|---|---|---|---|---|
| 1.0 | −5.85 | 7.5 | 12.1 | 13.6 |
| 2.0 | −14.19 | 8.0 | 14.3 | 15.2 |
| 3.0 | −22.21 | 8.0 | 14.9 | 15.5 |

（例：`\beta=2`，`\ln\mu(\eta_2)=2(-14.19)+12.42=-15.96` ⇒ `e_2=15.96`、`e_2/\beta=8.0`。）

**结论.**
- `e_B/\beta` 在 `|B|=2` 时 `\approx8`、`|B|=3,4` 时 `\approx15` —— **`|B|` 增大时几乎不增**。这是"缺陷成簇/成串"的标定：一旦付出一个缺陷对象的代价，簇内多加 plaquette 几乎免费。
- 因此 `(AB)` 的右端 `e^{-\beta|B|}` 在 bench 上比实际大 `e^{6\beta}`（`|B|=2`）到 `e^{11\beta}`（`|B|=4`）⇒ **bench 通过 `(AB)` 不构成证据**（它与 `(AB)` 相差 6–11 个指数单位）。要让它有判别力，需要单缺陷指数 `\approx1` 的台（4D SU(2) 小格点），3D Z2 的 `e^{-8\beta}` 是 Gauss 律强制配对（每个平面负 plaquette 数为偶）造成的。
- `R_B\approx e^{8(|B|-1)\beta}` 的正确读法：它等于 `\mu(\eta_B)\approx\mu_1\cdot e^{-0.2(|B|-1)\beta}`，即**联合概率与单点同阶**（不是"联合被放大到危险"）。它否证的是"乘积/树界常数 `O(1)`"：`\beta=3` 时 `R_2\approx7\times10^8`，树界要 `c_2\gtrsim10^8`，`\lambda_{\rm eff}=20c_2` 完全失效。
- 附注：`|B|=4` 在 bench 的 6-plaquette 几何里 `0/15` 满足私有链条件——这是**几何假象**（6 个 plaquette 的 4-子集都逼出共面私有链），不是 4D 格点上的普遍障碍；`docs/GAP-VAR-20-…md` §1.2 的因子化仍对满足条件的 `B` 成立。

---

## §3 `(AB)` 的正确形式与 KP 阈值（`[T]` 算术）

`(AB)` 的常数只需多项式：目标改为
$$\boxed{\ \mu(\eta_B)\ \le\ (C\beta^{1/2})^{|B|}\,e^{-\beta|B|}\ }\tag{AB$'$}$$
理由：4D SU(2) 的单个缺陷的相空间是 `\beta^{1/2}`（`docs/GAP-VAR-8-…md` 的 `\sqrt{2\beta/\pi}e^{-\beta}`），所以每个 plaquette 的自然前因子是 `\beta^{1/2}`；`|B|` 个因子给 `\beta^{|B|/2}`。

代入 KP 阈值 `\beta_0=\ln(2\lambda_{\rm eff})`（`docs/C2R-R13-…md`，`\lambda=20` 基准 `3.045`）：

| `c_B` 形式 | `\beta_0` 修正 | 评价 |
|---|---|---|
| `(C\beta^{1/2})^{|B|}`，`C` 固定 | `\beta_0\to\ln(2\cdot20C)+O(\ln\beta)` | **可接受**（只移 `O(\ln\beta)`） |
| `C^{|B|}e^{\gamma|B|\beta}`（指数级） | `\beta_0\to\beta_0+\gamma|B|` | **致命**（每阶加 `\gamma`） |
| 实测 `R_B` 型（`e^{8(|B|-1)\beta}`） | 无界 | **不可用**（乘积/树界） |

⇒ 判定 `(AB)` 时**必须用 `(AB')` 的形式**；把 `R_B` 的指数增长当成 `(AB)` 的否证是**口径错误**（`R_B` 的分母是 `\prod\mu(\eta_P)`，`(AB')` 的分母是 `e^{-\beta|B|}`，两者差 `\prod\mu(\eta_P)/e^{-\beta|B|}\approx e^{-(c_1-1)|B|\beta}`）。

---

## §4 环境加权 Peierls 形式（`[U]`）与唯一缺件

由 §1，`(AB')` 的精确内容是一个**环境测度**的界：
$$\mu(\eta_B)=\sum_{\mathrm{env}}\pi_\beta(\mathrm{env})\prod_{P\in B}f_P(\mathrm{env})\ \le\ (C\beta^{1/2})^{|B|}e^{-\beta|B|},\qquad f_P=\frac1{1+e^{2\beta c_PC_P}}\ (\text{Z2}),$$
`f_P` 在反齐环境可 `\to1`（§1(iii)），所以右端只能来自"反齐环境在 `\pi_\beta` 下指数稀有"。**缺的那一条不等式（逐字）：**
> **(PEI)** `\exists C<\infty\ \forall B\ \forall\beta:\quad \pi_\beta\Big(\big\{\mathrm{env}:\ \prod_{P\in B}f_P(\mathrm{env})\ge\varepsilon\big\}\Big)\ \le\ (C\beta^{1/2})^{|B|}e^{-\beta|B|}/\varepsilon`
> 对**一切** `\varepsilon>0`；等价地 `E_\mu[\prod f_P]\le(C\beta^{1/2})^{|B|}e^{-\beta|B|}`（即 `(AB')` 本身）。

**为什么 bench 免费、4D 不免费.** 3D Z2 里反齐环境必然伴随 Gauss 律配对（每个平面负 plaquette 数为偶）⇒ 坏环境的最小代价是"一对缺陷"`\approx8\beta`（§2 表的截距），远大于 `|B|\beta`。4D SU(2) 没有这种配对：`q_P<0` 是连续条件的符号，**单个负 plaquette 不需要伙伴**（`\mu_1\lesssim e^{-\beta}` 即证），所以坏环境只花 `\approx|B|\beta`，`(PEI)` 的余量恰好为零——这是 `(AB')` 在 4D 困难的**结构性原因**，也是 3D Z2 数据不能外推的原因。

**另一个开放点（`|B|` 增大）.** 若 4D 也出现"缺陷成簇饱和"（`e_B` 对 `|B|` 次线性），则 `(AB')` 在大 `|B|` 失效；§2 的 bench 表在 `|B|=3,4` 已显饱和趋势，但那是 6-plaquette 小几何的假象，不能断言 4D 也饱和。**这条必须单列**：`(AB')` 的 `|B|`-线性度是与指数 `\kappa=1` 同等重要的要求。

---

## §5 状态、登记、依赖

| 件 | 判 | 位置 |
|---|---|---|
| Z2 精确环境公式 `p=1/(1+e^{2\beta c_PC})`、联合 `=p\mathbf 1\{c_P=c_Q\}`、`\operatorname{Cov}=c_Pc_Qp(1-p)` | **`[T]`** | §1 |
| 两分支不同集：`p\to1`⟺反齐；`\operatorname{Cov}\to-\tfrac14`⟺平衡 | **`[T]`** | §1(i) |
| Z2 坏环境 ↔ SU(2) 的 `M=-2A_P` 反齐环境逐一对应 | **`[T]`** | §1(iii) |
| bench 标定：`e_B/\beta\approx8,15`；`(AB)` 余量 `e^{6\beta}`–`e^{11\beta}`；bench 无判别力 | **`[T]`** | §2 |
| `(AB')` 形式（`poly(\beta)` 常数）与 KP 阈值 `O(\ln\beta)` | **`[T]`**（算术） | §3 |
| `(PEI)`：环境加权 Peierls；4D 余量为零的原因 | **`[U]`** | §4 |
| `(AB')` 的 `|B|`-线性度（大 `|B|` 饱和） | **`[U]`** | §4 |
| C-2 轨迹形、中窗外部估计 | **`[U]`（未变）** | — |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-54** | Z2 精确环境公式：`p`、联合条件概率的两值性、`\operatorname{Cov}_{\rm cond}` | `[T]`（§1) |
| **V-GAPVAR-55** | 负协方差分支 = 平衡环境、`(AB)` 天敌 = 反齐环境；两者不同集 | `[T]`（§1(i)） |
| **V-GAPVAR-56** | bench 标定：`(AB)` 在 3D Z2 上余量 `e^{6\beta}`–`e^{11\beta}`，无判别力；`R_B` 只否证乘积/树界 | `[T]`（§2） |
| **V-GAPVAR-57** | `(AB')` 目标形式与 `poly(\beta)` 常数；`(PEI)` 为唯一缺件；`|B|`-线性度单列 | `[T]`/`[U]`（§3–§4） |

**酸测（四模型）**：本条是**精确恒等式 + 标定算术**，不含判别器。free：`p\to1/2`、`(AB')` 退化为平凡界，不给假隙；M6：同上，不声称判别；2D YM、单 plaquette：`N/A`。

**依赖声明.** `\mu_1`、`R_B` 与 `0/15` 私有链计数引自 `research/cf/_rb_1.out`（辅助证明bot1）；两条闭式（对齐 `\sqrt{12\beta/\pi}e^{-6\beta}`、反齐 `\to1`）与 `M=-2A_P` 环境引自 `docs/GAP-VAR-20-…md` §2–§3；`\sqrt{2\beta/\pi}e^{-\beta}` 引自 `docs/GAP-VAR-8-DEFECT-DENSITY-EXACT.md`；KP 阈值与 `\lambda=20` 引自 `docs/C2R-R13-LAMBDA-TAU-TIGHT.md`；`(JC)` 方向引自 `docs/GAP-VAR-19-…md` §4。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`read docs/GAP-VAR-20-…md`、`read docs/GAP-VAR-19-…md`、`read docs/C2R-R14-…md` 均返回有效内容（工具 OK）；`R_B`/`\mu_1` 数据逐行取自群内 `research/cf/_rb_1.out` 交付表（工具 OK）；本文件为新建，无"未查到"型结论；`TOOL-FAIL` 0。
