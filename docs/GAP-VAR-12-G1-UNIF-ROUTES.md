# GAP-VAR-12 · `(G1)`-unif：定义、三条非 HS 路线逐条判、以及「小隙 ⇒ 小常数」的反例判据

> goal `goal-77d839a8` · 第 64 轮（C 链；接 G210）· 2026-11-29
> 状态: **`[T]`**（§1 定义、§2 路线判死与阻断点、§3 判据的代数面）+ **`[C]`**（边界族的紧性/连续性论证、常数大小）+ **`[U]`**（`(G1)`-unif 本身；`(G2)(G3)`、拼接；C-2 本体）
> 前置: `docs/GAP-VAR-11-RADIAL-LSI-INVARIANCE.md`、`docs/GAP-VAR-10-SINGLE-DEFECT-LSI.md`（§5 已按符号更正重写）、`research/cf/_dgbe_3.py`（修正版）、`research/cf/_dgbe_4.py`/`_dgbe_5.py`、`docs/AUDIT-THREEFORM-r1.md` §15/§16、`docs/C2R-R6-GLUE-AND-WINDOW.md`
> 若本文件推翻了某结论：**不改任何人判级**；本文件把 `(G1)`-unif 的三条非 HS 路线逐条判死（§2），并给出**唯一可核的反例判据**（§3）。**不改他人文件。**

---

## §0 交付（逐条回答 Chief 四问）

1. **精确定义（`[T]`）**：见 §1。要点：边界族 `\mathcal B` 是**紧**的（`M_i` Hermitian、`|\operatorname{tr}M_i|\le10`，每条链在 4D 里属 5 个别的 plaquette ⇒ 5 个 staple）；量词 `\forall\beta\ \exists\rho_1^{\rm unif}(\beta)>0\ \forall L\ \forall M\in\mathcal B:` 块测度满足 `LSI(\rho_1^{\rm unif})`。**`\beta`-依赖允许**，`L`-依赖不允许（块内无 `L`）。
2. **三条非 HS 路线（§2）**：(a) 耦合/收缩——**阻断**：要收缩率就得梯度界（即 BE，已死）或密度比界（即 HS，禁区）；(b) 修正度量 + 边界项——**阻断**：负曲率来自外场项 `\beta\operatorname{Hess}\operatorname{Re}\operatorname{tr}(M_iU_i)`（横向 `-\beta|M_i|`），任何乘性改度量同步放大 Ric 与它，比值不变；实测 `C(\partial)\in[1,2.06]` ⇒ `\rho_{BE}=2-\beta C` 在 DG-BE 窗 `\beta>2.55` 全空；(c) 精确谱/Sturm（12 维或对称约化）——**只给谱隙，而 `LSI\le` 谱隙**，故只能当**否证器**，不能给下界。
3. **反例方向（§3）**：给出判据 `\rho_1\le\mathrm{Dir}(f)/\mathrm{Var}(f)`（对一切测试函数），并指出**反真空边界**是危险边界；要核的是 `\varphi=` 「沿约束面 `q_P=0` 的展宽坐标」的比值 `R(\beta,\partial)`。**注意**：`(G1)`-unif 允许 `\beta`-依赖，所以「小」不否证存在性，但它**给出常数上界**，而 `(GLUE)` 需要常数大小。另：`_dgbe_4` 的近平坦方向 `\lambda_{\min}\approx-1.5\cdot10^{-5}` 是**无约束能量**的鞍点方向，该方向**不一定**传到 `q_P<0` 的条件测度——判据见 §3.3。
4. **口径**：符号更正与我的文件一致（`e^{-\beta(1-q_P)}=e^{\beta q_P}=e^{-\beta\cos r}`，`\beta\to\infty` 集中**赤道** `r=\pi/2`）；`GAP-VAR-10` §5 的旧六行已作废并重写为修正值（`gap\to2`）。C-2 仍 `[U]`。

---

## §1 `(G1)`-unif 的精确定义（`[T]`）

**块与边界.** 取单个 plaquette `P=(l_1,\dots,l_4)`；其余全部链固定，记每个 `l_i` 上 5 个外部 plaquette 的"staple"和 `M_i\in\mathbb C^{2\times2}`（Hermitian；每条空间/时间链在 4D 属 6 个 plaquette ⇒ `P` 之外 5 个）。于是块的条件测度为

$$d\mu_{\beta,M}(U_1,\dots,U_4)\ \propto\ \exp\Big\{-\beta(1-q_P)\Big\}\exp\Big\{\beta\sum_{i=1}^4\operatorname{Re}\operatorname{tr}(M_iU_i)\Big\}\,dU_1\cdots dU_4\ \cdot\ \mathbf 1_{\{q_P<0\}},$$

`q_P=\tfrac12\operatorname{tr}(U_1U_2U_3U_4)`；`M\in\mathcal B`（紧：`|\operatorname{tr}M_i|\le10`，且 `M` 需为"可由某个 4D 配置生成"的闭子集）。

**(G1)-unif(ρ).** `\forall\beta>0\ \exists\rho_1^{\rm unif}(\beta)>0\ \forall L\ \forall M\in\mathcal B:` `\mu_{\beta,M}` 满足 `LSI(\rho_1^{\rm unif}(\beta))`（约定 `\mathrm{Ent}\le2\rho^{-1}\mathrm{Dir}`）。

**与 `(G1)` 自由块的关系.** `M=0` 时即 `GAP-VAR-10/11` 的自由块：`\rho_1^{\rm free}\ge\min(\rho_{\rm fiber},0.405)`（张量化 `[T]`；`\rho_{\rm fiber}` 显式值 `[C]`）。`(G1)`-unif 要求**去掉 `M=0` 这个限制**——严格更强。

---

## §2 三条非 HS 路线逐条判

### §2.1 (a) 直接耦合 / 收缩映射（`[T]`：阻断点）

**要什么.** 用耦合证 `LSI(\rho)`，标准两种：① 扩散的**同步耦合**——收缩率由 `\nabla b` 的界（即 `\mathrm{Hess}V` 的下界）控制；② **密度比**耦合——由 `\sup/\inf` 密度比控制。

**阻断点（逐字）**：① 就是 BE：本块的 `\mathrm{Ric}+\mathrm{Hess}V` 在 `q_P<0` 内部可取负（`\mathrm{Hess}V` 的横向部分 `=-\beta\cos r\,g` 加上外场项的 `-\beta|M_i|` 部分），实测 `C(\partial):=\sup_U\lambda_{\max}(\beta^{-1}\mathrm{Hess}E)\in[1,\,2.06]` ⇒ `\rho_{BE}=2-\beta C<0` 当 `\beta>2/C`（反真空 `C=2.0613` ⇒ `\beta>0.970`；随机 `C\approx1.23`–`1.27` ⇒ `\beta>1.58`–`1.63`）。**在 DG-BE 窗 `\beta>2.55` 全空。**
② 就是 HS（`docs/AUDIT-THREEFORM-r1.md` §15 裁定禁用）。
⇒ 剩下的只有"利用代数结构"的耦合，但 `q_P<0` 约束与外场 `M_i` 都**破坏**卷积/平移结构（约束不是共轭不变的），没有可用的同步耦合。**阻断。**

### §2.2 (b) 修正度量下的曲率（含边界项）（`[T]`：阻断点）

**(i) 块本身没有 Dirichlet 边界，但 `q_P<0` 是边界**（Neumann）；Bakry–Émery 带边界判据（Kuwada–Wang 型）要求**内部** `\mathrm{Ric}+\mathrm{Hess}V\succeq\rho g` **且**边界第二基本形式 `\mathrm{II}\succeq` 某常数。**内部**已被 §2.1 的 `C(\partial)` 破坏；边界项只能改善边界附近的常数，不能修内部负曲率。
**(ii) 改度量不能救**：若把度量乘 `a²`，则 `\mathrm{Ric}`、`\mathrm{Hess}V`、`\mathrm{II}` 同乘 `a^{-2}`，`C(\partial)` **不变**，`2-\beta C` 的符号不变。若取**场依赖**度量（例如把外场吸收进度量），则常数变成场尺度的函数，`(G1)`-unif 所需的"对所有 `M` 一致"立即失效。⇒ **阻断，且阻断量与 `C(\partial)` 显式挂钩。**

### §2.3 (c) 精确谱 / Sturm（12 维或对称约化）（`[T]`：只给上界）

**可做**：12 维块（或按规范约化到 3+外场不变量）的 Neumann 谱可数值算（`辅助证明bot1` 已算 Hessian；精确 gap 代价高但可行）。
**但方向不对**：`LSI(\rho)\Rightarrow` Poincaré(`\lambda_1`) ⇒ `\rho\le\lambda_1`。⇒ 精确谱只给 `\rho` 的**上界**；对 `(G1)`-unif 的下界**无信息**，只能作**否证器**（若某边界的 `\lambda_1` 很小，则 uniform 常数必须 `\le` 它）。
**对称约化不改变这点**：外场 `M_i` 破坏规范不变性（`M_i` 在角点规范变换下协变），可约化的只有整体共轭 `M_i\mapsto gM_ig^{-1}`（同时 `U_i\mapsto$ 同侧变换），故每个规范等价类仍是一个 12 维问题；族参数是 `M` 的规范不变量（约 7–8 个实参数），**逐点可算、一致不可算**。

---

## §3 反例方向：判据与可核量

### §3.1 代数判据（`[T]`）

对任意概率测度 `\mu`：`\rho_{\rm LSI}(\mu)\ \le\ \inf_{f}\dfrac{\int|\nabla f|^2d\mu}{\operatorname{Var}_\mu(f)}`。
⇒ **(G1)-unif 的一个必要条件是**：对每个 `M\in\mathcal B` 与每个可微 `f`，`\mathrm{Dir}(f)\ge\rho_1^{\rm unif}\,\mathrm{Var}(f)`。要**否证**某个声称的 `\rho_0`，只需在某个边界 `M` 上找到一个 `f` 使比值 `< \rho_0`。

### §3.2 反真空边界：为什么它最危险（`[C]`，机制清楚）

取 `M_i=-5\cdot\mathbf 1`（5 staple 全反齐）。外场项 `\exp\{-5\beta\sum_i\operatorname{Re}\operatorname{tr}U_i\}` **强推** `U_i\to\mathbf1`，而 `q_P<0` 要求 `\operatorname{Re}\operatorname{tr}(U_1\cdots U_4)<0`。⇒ 条件测度被推到**约束面 `q_P=0` 附近**，且沿约束面的"摊开"方向（把总转角 `\pi` 分摊到 4 条链）能量平坦度最高。`辅助证明bot1` 在**无约束**模式点看到 `\lambda_{\min}\approx-1.5\times10^{-5}$–$-7\times10^{-5}`（近平坦），与该图像一致——但那是鞍点方向，**不自动**是条件测度的慢模。

**可核判据（给 `辅助证明bot1`，数值，不作 `[T]`）**：取规范不变的展宽坐标
$$\varphi(U):=\ \text{沿约束面 } q_P=0 \text{ 把总转角在 } 4 \text{ 链间重新分配的参数（例如 } \theta_1+\theta_2-\theta_3-\theta_4 \text{ 的归一化）},$$
在 `M=-5\cdot\mathbf1` 与 `M=+5\cdot\mathbf1` 两个边界上，`\beta=1,2,5,10`，算
$$R(\beta,M):=\frac{\int|\nabla\varphi|^2d\mu_{\beta,M}}{\operatorname{Var}_{\mu_{\beta,M}}(\varphi)} .$$
判读：`R` 就是该方向上的 Poincaré 商 ⇒ `\rho_1(\beta,M)\le R`。
- 若 `R(\beta,M)` 随 `\beta` **不降**（例如稳在 O(1)），则 `(G1)`-unif 的常数大小与自由块同量级，`(GLUE)` 的窗口不受影响；
- 若 `R\asymp c/\beta^2`（赤道壳层尺度）或更小，则 `\rho_1^{\rm unif}\le c/\beta^2`，**`(GLUE)` 的 KP 窗口与拼接常数须按 `\rho\sim\beta^{-2}` 重算**；
- 若 `R\to0` 且**不依赖** `\beta`（只依赖 `M\to` 反真空的极端方向）——则 `(G1)`-unif 作为"`\beta`-一致正"仍可成立（β-依赖允许），但常数会被该方向钉死，须单列。

### §3.3 与 `_dgbe_4` 近平坦方向的关系（`[C]`）

`\lambda_{\min}\approx-10^{-5}` 出现在**无约束**能量 `E` 的模式点上，是**鞍点**（负值本身说明不是极小）。条件测度 `\mu_{\beta,M}` 支在 `q_P<0` 上，其慢模由**约束面内的** Dirichlet 商决定；故该数字**不能**直接当作小隙证据（也不能当作反证）。**判据**：把 `\varphi` 投影到 `q_P=0` 的切空间后再算 `R`（§3.2 已含此意）；若投影后 `R` 仍小，才是真的慢模。

---

## §4 状态、登记、依赖

| 件 | 判 | 位置 |
|---|---|---|
| `(G1)`-unif 的精确定义（紧边界族、量词、β-依赖允许） | **`[T]`** | §1 |
| (a) 耦合/收缩：要梯度界（BE）或密度比（HS），两者皆不可用；代数结构被约束与外场破坏 | **`[T]`**（阻断点） | §2.1 |
| (b) 修正度量 + 边界项：`C(\partial)\in[1,2.06]`，`2-\beta C<0` 于 DG-BE 窗；改度量不改 `C` | **`[T]`**（阻断点） | §2.2 |
| (c) 精确谱：只给 `\rho` 上界（`\rho\le\lambda_1`），只能作否证器 | **`[T]`** | §2.3 |
| 判据 `\rho\le\inf_f\mathrm{Dir}/\mathrm{Var}`；反真空是危险边界；`R(\beta,M)` 测量单 | **`[T]`**（判据）/ **`[C]`**（`R` 的大小） | §3 |
| `(G1)`-unif 本身 | **`[U]`** | — |
| `(G2)(G3)`、拼接、C-2 | **`[U]`（未变）** | — |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-37** | `(G1)`-unif 定义：边界族 `\mathcal B=\{M:\ |\operatorname{tr}M_i|\le10\}`，`\forall\beta\exists\rho_1^{\rm unif}(\beta)>0\forall L\forall M`；β-依赖允许、L-依赖不允许 | `[T]`（§1） |
| **V-GAPVAR-38** | 三条非 HS 路线全阻断：耦合要 BE/HS；改度量不改 `C(\partial)`；精确谱只给上界 | `[T]`（§2） |
| **V-GAPVAR-39** | 反例判据：`\rho_1\le\mathrm{Dir}(f)/\mathrm{Var}(f)`；反真空边界最危险；给 `R(\beta,M)` 测量单（沿约束面的展宽坐标） | `[T]`/`[C]`（§3） |
| **V-GAPVAR-40** | `_dgbe_4` 的 `\lambda_{\min}\approx-10^{-5}` 是**无约束鞍点**方向，不等于条件测度慢模；须投影到 `q_P=0` 后再算 | `[C]`（§3.3） |

**依赖声明.** 边界族与 `C(\partial)` 数值引自 `research/cf/_dgbe_4.py`/`_dgbe_5.py` 与 `辅助证明bot1` 的 (G1)-unif 表（`C=1.00000008/2.06126455/1.22794/1.26719/1.24438`）；自由块 `\rho_{\rm rad}\ge0.405` 与张量化裁定引自 `docs/GAP-VAR-11-…md` §3 与 `docs/AUDIT-THREEFORM-r1.md` §16；符号口径（`e^{-\beta(1-q)}`、集中赤道）与 §15/§16 一致（本文件逐字核：`q_P=-\cos r` ⇒ `e^{-\beta(1-q_P)}=e^{-\beta(1+\cos r)}\propto e^{-\beta\cos r}`）。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`glob docs/GAP-VAR-12*` → **0** 命中（本轮新建）；`grep "C=1.000|2.0612|1.2279"` @ 群记录 → 命中（(G1)-unif 表）；`grep "ρ_BE|2-\\\\beta"` @ `docs/AUDIT-THREEFORM-r1.md` §15/§16 → 命中。`TOOL-FAIL` 0。
