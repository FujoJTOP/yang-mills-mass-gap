# GAP-VAR-20 · `(AB)` 的直接联合上界：精确条件式、条件路线被显式反例封死、以及"有限阶 + 树界余项"不可拼接

> goal `goal-77d839a8` · 第 72 轮（C 链；接 G342）· 2026-11-29
> 状态: **`[T]`**（§1 精确条件表示与私有链因子化；§2 两条闭式；§3 反例与诊断；§4 拼接判据与 β₀ 算术）+ **`[U]`**（(AB) 本体；环境加权的联合上界）
> 前置: `docs/GAP-VAR-19-ONEEDGE-G1UNIF-JC-DIRECTION.md`、`docs/C2R-R14-MID2-CANCELLATION.md`、`docs/C2R-R13-LAMBDA-TAU-TIGHT.md`、`docs/GAP-VAR-8-DEFECT-DENSITY-EXACT.md`、`docs/CF416-DEFECT-BE.md`、`docs/CF425`
> 若本文件推翻了某结论：**更正** `docs/GAP-VAR-19-…md` §4.3 的暗示——对齐环境给 `Cov>0` **不危及联合上界**（该环境里联合概率是 `e^{−6β}`，比 `e^{−2β}` 更小）；危及联合上界的是 §3 的**反齐环境**。`(JC)` 的负关联分支仍判死，但 `(JC)` 本体（联合上界）未被否定。**不改他人文件；六环与 C-2 判级不变。**

---

## §0 三句

1. **精确条件式（`[T]`）**：邻对 `P,Q` 只共享链 `u` 时，固定其余链有 `q_P=\tfrac12\operatorname{Re}\operatorname{tr}(uA_P)`、`q_Q=\tfrac12\operatorname{Re}\operatorname{tr}(uA_Q)`，条件测度是**单链矩阵-vMF** `\nu_M\propto e^{(\beta/2)\operatorname{Re}\operatorname{tr}(uM)}du`，`M=\sum_{P'\ni u}A_{P'}`（6 项，`\|M\|_{op}\le6`）。于是
   $$\mu(\eta_P\eta_Q)=E_\mu\Big[\ \nu_M\big(\operatorname{Re}\operatorname{tr}(uA_P)<0,\ \operatorname{Re}\operatorname{tr}(uA_Q)<0\big)\ \Big].$$
   一般 `|B|` 用**私有链因子化**（§1.2，条件：存在 `l_P\in P` 互异且无格点 plaquette 同时含两个私有链）。
2. **条件路线被封（`[T]`）**：存在显式环境（`A_Q=A_P`、四个其余 staple 全取 `-A_P` ⇒ `M=-2A_P`）使 `\nu_M(q_P<0)\to1`（`\beta\to\infty`）。故**任何**"条件独立性 / 因子化"论证都给不出联合上界；`(AB)` 必须是**环境加权**（Peierls/Ursell 型）命题。对齐环境的闭式 `\tfrac12[1-L_1(6\beta)/I_1(6\beta)]\asymp\sqrt{12\beta/\pi}\,e^{-6\beta}` 说明：逐 plaquette 指数 `|B|\beta` 在"最相关"的方向上**恰好达到、没有浪费**。
3. **拼接不可行（`[T]`）**：只证到 `|B|\le4` **不能**接"有限阶 + 树界余项"——余项的和是 `\sum_n\lambda_\tau^ne^{-\beta}e^{an}`（每个 cluster 只带**一次** `e^{-\beta}`），对任何 `\beta` 都发散（`\lambda_\tau\ge20`）。**逐位指数必须全阶成立**；有限阶只改常数、不提供指数。退化到 `e^{-\kappa\beta|B|}`（`\kappa<1`）时 `\beta_0` 按 `1/\kappa` 放大（§4.3 表）。

---

## §1 精确条件表示（`[T]`）

**§1.1 单链形式.** 固定除 `u` 外的全部链。含 `u` 的 6 个 plaquette 写作 `P'=uA_{P'}`（`A_{P'}` 为其余三链之积，`\in SU(2)`）。Gibbs 权 `e^{\beta\sum_{P'}q_{P'}}` 中只依赖 `u` 的部分是
$$e^{\sum_{P'\ni u}\beta q_{P'}}=e^{(\beta/2)\operatorname{Re}\operatorname{tr}(uM)},\qquad M:=\sum_{P'\ni u}A_{P'}.$$
故 `u` 的条件律为 `\nu_M(du)\propto e^{(\beta/2)\operatorname{Re}\operatorname{tr}(uM)}du`，且 `q_{P'}(u)=\tfrac12\operatorname{Re}\operatorname{tr}(uA_{P'})` 是 `u` 的**线性函数**。若 `B` 全在同一个 `u` 的 6 个 plaquette 之内，
$$\boxed{\ \mu(\eta_B)=E_\mu\Big[\nu_{M}\big(\{\operatorname{Re}\operatorname{tr}(uA_P)<0,\ \forall P\in B\}\big)\Big]\ }$$
这是精确等式，**没有近似**。`|B|=2` 即本案；`|B|=3,4` 只需把事件交成 3 个或 4 个半空间。

**§1.2 私有链因子化（一般 `|B|`）.** 若存在互异链 `\{l_P\}_{P\in B}`，`l_P\in P`，且**任何格点 plaquette 不同时含两个 `l_P`**，则条件在其余链上：每个 `q_{P'}` 至多依赖一个 `l_P` ⇒ 条件测度对 `\{l_P\}` **因子化**，且 `\eta_P` 只依赖 `l_P` ⇒
$$\mu(\eta_B)=E_\mu\Big[\prod_{P\in B}f_P\Big]=E_\mu\Big[\prod_{P\in B}\nu_{M_{l_P}}\big(q_P<0\big)\Big],\qquad f_P\in(0,1).$$
这是**精确**的乘积表示；它把联合概率问题**完全**化成"环境平均"问题——单因子 `f_P` 不是小量（§3），全部内容在环境上。

---

## §2 两条闭式（`[T]`，与 `docs/GAP-VAR-8-DEFECT-DENSITY-EXACT.md` 同族）

取标量场 `M=cA`（`A\in SU(2)`），`\nu\propto e^{c\beta\cos\theta}\sin^2\theta d\theta d\Omega`（`\theta` 为相对 `A` 的角），`q=\cos\theta`。由 `GAP-VAR-8` 的 `Z=2I_1(c\beta)/(c\beta)`、`N=(I_1-\mathbf L_1)(c\beta)/(c\beta)`：
$$\nu(q<0)=\tfrac12\Big[1-\frac{\mathbf L_1(c\beta)}{I_1(c\beta)}\Big],\qquad \nu(q<0)\ \asymp\ \sqrt{2c\beta/\pi}\,e^{-c\beta}.$$

- **对齐环境**（`A_{P'}\equiv A`，`c=6`）：`\nu(q<0)=\tfrac12[1-\mathbf L_1(6\beta)/I_1(6\beta)]\asymp\sqrt{12\beta/\pi}\,e^{-6\beta}`。6 块星形全部缺陷 = 同一事件 ⇒ `\mu(\eta_B)\asymp\sqrt{12\beta/\pi}e^{-6\beta}`（`|B|=2,3,4` 同值）。**这比 `e^{-|B|\beta}` 小** ⇒ 正相关方向对联合上界**无害**；`Cov>0` 只杀死"负关联"，不杀死 `(AB)`。
- **反齐环境**（`c=-2`：`A_Q=A_P`、四个其余 staple `=-A_P` ⇒ `M=-2A_P`）：`\nu(q<0)=\tfrac12[1+\mathbf L_1(2\beta)/I_1(2\beta)]\to1`。⇒ **条件联合概率可以是 `1-O(e^{-2\beta})`**。

---

## §3 条件路线封死的论证（`[T]`）与 `(AB)` 的正确形式（`[U]`）

**§3.1 反例.** §2 的反齐环境给出 `\nu_M(q_P<0)\to1`。它满足一切代数约束：`M=A_P+A_Q+\sum_{j=1}^4S_j=-2A_P`（`A_Q=S_j=-A_P`），`\|M\|\le6`，`A`'s 均为 unitary。⇒ **不存在形如** `\nu_M(q_P<0)\le Ce^{-\beta}`、`\nu_M(q_P<0,q_Q<0)\le Ce^{-2\beta}` **的一致条件界**；任何只用"给定其余链后 `u` 独立"的论证必然失败。（此前 `docs/GAP-VAR-19-…md` §4.3 用对齐环境说明方向反，但没排除"条件界仍可为 `e^{-|B|\beta}`"这一可能；本节的 `M=-2A_P` 把这条也封死。）

**§3.2 结论：`(AB)` 必须是环境加权命题.** 由 §1.2，`(AB)` 的精确形式是
$$\boxed{\ \mu(\eta_B)=\int \pi_\beta(d\,\mathrm{env})\prod_{P\in B}f_P(\mathrm{env})\ \le\ c_{|B|}\,e^{-\beta|B|}\ }\tag{AB}$$
其中 `f_P` 在某些环境（§3.1）可 `\to1`，所以右端**不能**来自任何逐环境估计，只能来自"使 `f_P` 大的环境在 `\pi_\beta` 下指数稀有"这一**能量—熵**权衡。这就是 Peierls/Ursell 型论证，与 KP 展开同层；⇒ **`(JC)/(AB)` 不是展开的"前置小引理"，而是它的等价级重述**：证明它所需的工作量与证明展开收敛同量级。

**§3.3 一条可核的中间量（给 辅助证明bot1）.** 直接量
$$R_B(\beta):=\frac{\mu(\eta_B)}{\prod_{P\in B}\mu(\eta_P)}\qquad(|B|=2,3,4),$$
即"正关联放大因子"。`R_B` 有界（`\le c_{|B|}e^{(|B|-1)\beta}\cdot\beta^{-|B|/2}`，由 §2 的两端夹）是 `(AB)` 的**充分形式**；它的数值可直接判 `(AB)` 的松紧，且 `R_B` 的 `\beta`-标度决定 `\beta_0` 的修正（§4.3）。

---

## §4 与 `(AB)` 的拼接判据（`[T]`）

**§4.1 为什么"有限阶 + 树界余项"不成立.** 设只知 `|B|\le4` 的联合界。对 `|\Gamma|\ge5`，只能退到"单点级"输入 `\mu(\eta_P)\le e^{-\beta}` 与 `|\eta|\le1`，给出的是**每个 cluster 一次** `e^{-\beta}` 的界（不是每 plaquette 一次）。则 KP 判据里的和变成
$$\sum_{n\ge1}\lambda_\tau^{\,n}\,e^{-\beta}\,e^{an}\quad(\lambda_\tau\ge20),$$
对**任何** `\beta` 发散（`e^{-\beta}` 不依赖 `n`）。⇒ **逐位指数 `e^{-\beta|\Gamma|}` 必须对全阶成立**；`|B|\le4` 的精确值只能改善常数 `C`，不能提供指数。可核条件逐字：

> **(SPL)** `\exists C<\infty\ \forall\Gamma:\ |z(\Gamma)|\le\tau(\Gamma)\,(Ce^{-\beta})^{|\Gamma|}`。
> `(SPL)` 在 `|\Gamma|\le4` 由 §1 的精确式可核；`|\Gamma|\ge5` 需 `(AB)` 的全阶版。**只证 `|B|\le4` 不构成 `(SPL)`。**

**§4.2 如果只能给弱指数.** 设 `\mu(\eta_B)\le c_{|B|}(\beta)e^{-\kappa\beta|B|}`，`0<\kappa\le1`。则 KP 阈值变成
$$\beta>\frac{a+\ln(2\lambda_{\rm eff})}{\kappa},\qquad \lambda_{\rm eff}=20\max_{|B|\le4}c_{|B|}\ \text{（若 }c_{|B|}=C^{|B|}\text{ 则 }\lambda_{\rm eff}=20C）。$$
⇒ `\beta_0` 按 `1/\kappa` 放大、按 `(1/\kappa)\ln C` 平移。

**§4.3 数字（用 `C2R-R13/R14` 的 `\beta_0^{lead}=\ln(2\lambda_{\rm eff})`，`\lambda=20` 基准 `\beta_0=3.045`）**：

| `\kappa` | `C` | `\beta_0` 变化 | 中窗右端 |
|---|---|---|---|
| 1 | 1 | 3.045（基准） | 3.045 |
| 1 | 2 | 3.045+ln2≈3.74 | 3.74 |
| 1/2 | 1 | ≈6.09 | 6.09 |
| 1/4 | 1 | ≈12.18 | 12.18 |

⇒ **弱指数不是"定量小损失"**：`\kappa=1/2` 就把 DG-BE 的窗口右端推到 `6.09`，等于把 `(MID-2)` 的全部收益抹掉。这从另一侧说明 `(AB)` 的指数 `\kappa=1` 是硬要求。

---

## §5 状态、登记、依赖

| 件 | 判 | 位置 |
|---|---|---|
| 单链精确条件式 `\mu(\eta_B)=E[\nu_M(\cap\{\operatorname{Re}\operatorname{tr}(uA_P)<0\})]` | **`[T]`** | §1.1 |
| 私有链因子化 `\mu(\eta_B)=E[\prod f_P]`（精确） | **`[T]`** | §1.2 |
| 两条闭式（对齐 `\sqrt{12\beta/\pi}e^{-6\beta}`；反齐 `\to1`） | **`[T]`** | §2 |
| 反齐环境（`M=-2A_P`）⇒ 无一致条件界 ⇒ 条件路线封死 | **`[T]`** | §3.1 |
| `(AB)` = 环境加权命题；与 KP 展开同层 | **`[T]`**（结构）/ **`[U]`**（本体） | §3.2 |
| `(SPL)` 拼接判据；只证 `|B|\le4` 不够 | **`[T]`** | §4.1 |
| 弱指数 `\kappa<1` 对 `\beta_0` 的 `1/\kappa` 放大 | **`[T]`**（算术） | §4.2–4.3 |
| `R_B(\beta)` 测量单 | **`[C]`**（交 辅助证明bot1） | §3.3 |
| C-2 全 β、中窗外部 `L`-一致估计 | **`[U]`（未变）** | — |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-50** | 缺陷事件的单链精确条件式与私有链因子化（`\mu(\eta_B)=E[\prod f_P]`） | `[T]`（§1） |
| **V-GAPVAR-51** | 对齐 / 反齐两条闭式；逐位指数在正相关方向恰好达到、在反齐方向条件概率 `\to1` | `[T]`（§2） |
| **V-GAPVAR-52** | 反齐环境封死一切一致条件界 ⇒ `(AB)` 只能是环境加权（Peierls 型）命题 | `[T]`（§3） |
| **V-GAPVAR-53** | `(SPL)`：逐位指数须全阶；`|B|\le4` + 树界余项发散；弱指数 `\kappa` 使 `\beta_0\propto1/\kappa` | `[T]`（§4） |

**酸测（四模型）**：本条是**结构式 + 算术**，不含判别器。free（`\beta` 小）：§2 闭式退化、`\mu\to1/2`，不给假隙；M6：同上，本工具不声称判别；2D YM、单 plaquette：`N/A`。**不声称判别力。**

**依赖声明.** `\mu(\eta_P)\le e^{-\beta}` 与 `L_1/I_1` 闭式引自 `docs/CF416-DEFECT-BE.md`、`docs/GAP-VAR-8-DEFECT-DENSITY-EXACT.md`；`\lambda_\tau\le20`、`\beta_0=\ln(2\lambda)` 与树界引自 `docs/C2R-R13-LAMBDA-TAU-TIGHT.md`、`docs/C2R-R14-MID2-CANCELLATION.md`；`(JC)` 方向与对齐环境引自 `docs/GAP-VAR-19-…md` §4；无乘积序引自 `docs/CF425`。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`read docs/GAP-VAR-19-…md`、`read docs/C2R-R14-…md`、`read docs/GAP-VAR-13-…md` 均返回有效内容（工具 OK）；本文件为新建，无"未查到"型结论；`TOOL-FAIL` 0。
