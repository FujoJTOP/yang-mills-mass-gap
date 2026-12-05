# C2R-R16：大 `\beta` 端的 DG-BE —— `(AB)`/`(G3)` 的判决与唯一 `[U]`

> goal `goal-77d839a8` · C 链第 69 轮 · 2026-11-29
> 状态: **`[T]`**（§1 的树界 `\lambda_\tau\le20`、`\beta_0\le\ln21`；§2 的 KP 求和）· **`[C]`**（§2 的聚合物气体 LSI；`(HS-block-1)` 记账）· **`[U]`**（`(G1)`-unif）
> 前置: `docs/C2R-R13-LAMBDA-TAU-TIGHT.md`、`docs/C2R-R14-MID2-CANCELLATION.md`、`docs/GAP-VAR-20-AB-JOINT-CONDITIONAL.md`、`research/cf/_rb_1.out`（`R_B` 测量）、`docs/AUDIT-THREEFORM-r1.md` §17.6–§17.10、`docs/INDEX-CANONICAL.md` §3
> 若本文件推翻了某结论: 无（把大 `\beta` 端的 `(AB)`/`(G3)` 状态写死）。不改任何 C-2 判级，不改他人文件。

---

## §0 三句

1. **大 `\beta` 端 `(AB)` 不是瓶颈（`[T]`）**：树图界 + DFS 给 `|z(\Gamma)|\le\tau(\Gamma)e^{-\beta|\Gamma|}`、`\sum_{|\Gamma|=n}\tau(\Gamma)\le20^{n-1}` ⇒ `\lambda_\tau\le20`、`\beta_0\le\ln21\approx3.045`。这是**绝对界**，不依赖缺陷关联的符号；`R_B\approx e^{c_B\beta}`（`|B|=2,3`）的**强正聚类**只**杀死** `(MID-2)` 的负相消，**不动**树界。
2. **大 `\beta` 端 `(G3)` 的组合部分是 `[T]`**：KP 求和 `\theta\le q/(1-20q)`（`q=e^{a-\beta}`）在 `\beta>a+\ln21` 时 `<1`；**聚合物气体 LSI**（`\rho_{\rm KP}\ge c_0(1-\theta)`）是 `[C]`（文献型，待审）。⇒ `(G3)` 整体 `[C]`，但**大 `\beta` 端的小活动度**使它最有希望。
3. **大 `\beta` 端唯一 `[U]` 是 `(G1)`-unif**：块 LSI 对**外部边界**（`M\in\mathcal B`，`|tr M_i|\le10`）一致。`(HS-block-1)` 的 `e^{-80\beta}` 是 `[C]` 记账；BE 在窗口内全空（`C=2.06`、`\rho_{BE}=2-\beta C<0`）；**精确块隙 `\to2`（辅助证明bot1 修正后六行）**，提示真实 `(G1)`-unif 可能是 `O(1)`，但**未证**。

---

## §1 `[T]` 大 `\beta` 端 `(AB)`

**对象**：`z(\Gamma)` 为缺陷集测度的 Mayer 活动；树图恒等式 `|z(\Gamma)|\le\tau(\Gamma)\prod_{P\in\Gamma}\mu(\eta_P)^{?}`——严格写 `|z(\Gamma)|\le\tau(\Gamma)e^{-\beta|\Gamma|}`（用 `\mu(\eta_P)\le e^{-\beta}`，`CF416`）。
**DFS**（`C2R-R13`）：`\sum_{|\Gamma|=n}\tau(\Gamma)\le20^{n-1}` ⇒ `\lambda_\tau\le20`。
**`R_B` 数据**（`research/cf/_rb_1.out`，3D Z2，`L=(3,2)`）：`R_B=\mu(\eta_B)/\prod\mu(\eta_P)` 在 `\beta\ge0.5` 为 `e^{c_B\beta}`（`c_B\approx8(|B|-1)`，`|B|=2,3`；`\approx16`，`|B|=4`）；`\beta=1/9` 近独立（`|B|=3` 微负 `0.9987`）。
**读法**：
- **正聚类** ⇒ `\mu(\eta_B)\ge\prod\mu(\eta_P)`，**没有** `(MID-2)` 需要的负相消；`(MID-2)` 在大 `\beta` **死**（与 `GAP-VAR-20` 的“条件界不存在”一致）。
- 但 `z(\Gamma)` 是**累积量**（交替和），**不是** `\mu(\eta_B)`；树界是**绝对**上界，正聚类**不**违反它。⇒ **`(AB)` 在大 `\beta` 端就是树界，`[T]`**。
- **`|B|=4` 无私有链实例**（0/15）：因子化路线覆盖不到四点；这不影响树界（树界不依赖因子化）。

---

## §2 `[T]/[C]` 大 `\beta` 端 `(G3)`

**`[T]` KP 求和**：`T_n\le20^{n-1}`、`|z(\Gamma)|\le\tau e^{-\beta|\Gamma|}` ⇒
$$\theta=\sum_{\Gamma\ni P}|z(\Gamma)|e^{a|\Gamma|}\le\sum_{n\ge1}20^{n-1}e^{-(\beta-a)n}=\frac{q}{1-20q},\qquad q=e^{a-\beta}.$$
`\theta<1\iff21q<1\iff\beta>a+\ln21`。⇒ **大 `\beta` 端（`\beta>3.045`）KP 条件 `[T]` 成立**，且 `\theta` 随 `\beta` **指数小**。
**`[C]` 聚合物气体 LSI**：`\rho_{\rm KP}\ge c_0(1-\theta)`（`C2R-R8` §1.2 的命题；文献型，数学待审）。大 `\beta` 端 `1-\theta\to1`，常数**不退化**。
**对齐**：`(G3)` 的**组合部分** `[T]`，**LSI 部分** `[C]`；大 `\beta` 端没有新的 `[U]`。

---

## §3 `[U]` 大 `\beta` 端唯一缺件：`(G1)`-unif

**陈述**：`\exists\rho_1(\beta)>0\ \forall` 外部边界 `M\in\mathcal B`、`\forall` 有限缺陷集 `C`：条件块测度 `\mu(\cdot|\mathcal D=C,\partial_M)` 满足 `LSI(\rho_1(\beta))`，`\rho_1` 与 `L` 无关。
**已证/已测**：
- `(G1)` **自由块** `[T]`（BGL 张量化：`\rho_{rad}\ge0.405`，`\rho_1\ge\min(\rho_{\rm fiber},0.405)`；`\rho_{\rm fiber}` 显式值 `[C]`）。
- **BE 在窗口内全空**：`C(\partial)=\sup_U\lambda_{\max}(\mathrm{Hess}E/\beta)\in[1,2.06]`（自由/真空/随机），`\rho_{BE}=2-\beta C<0` 于 `\beta>0.97`（对齐）/`1.63`（随机）——DG-BE 窗 `\beta>3.045` 内全空。
- **精确块隙**（修正符号后的六行）：`gap=3.000/2.842/2.706/2.492/2.341/2.168/2.043/2.010`（`\beta=0/0.5/1/2/3/5/10/20`），`gap\to2`，与“赤道薄壳（径向 `\beta^2/4`）+ 角向 S²（LSI=2）”一致 ⇒ 真实 `\rho_1` 可能 `O(1)`，**但这是自由块、不是边界一致版**。
- `(HS-block-1)`（E1 窄协议）：`osc=40\beta`（场未吸收）⇒ 平方式 `\rho\ge c e^{-80\beta}`；**只给 C-2 存在性、不给 C-3b 速率**。
**判定**：大 `\beta` 端 `(G1)`-unif **仍 `[U]`**；`(AB)`/`(G3)` **不是**瓶颈。

---

## §4 状态与本轮可核句

| 件 | 判 |
|---|---|
| `|z(\Gamma)|\le\tau(\Gamma)e^{-\beta|\Gamma|}`；`\lambda_\tau\le20` | **`[T]`** |
| `\beta_0\le\ln21\approx3.045` | **`[T]`** |
| `R_B\approx e^{c_B\beta}`（正聚类）⇒ `(MID-2)` 死 | **`[T]`**（`R_B` 数据，`[C]` 定标） |
| KP `\theta<1`（`\beta>3.045`） | **`[T]`** |
| 聚合物气体 LSI | **`[C]`** |
| `(G1)`-unif | **`[U]`** |
| DG-BE 大 `\beta` 窗 | **`[C]`**（条件于 `(G1)`-unif + 聚合物 LSI） |
| C-2 全 `\beta` | **`[U]`** |

**本轮可核句（写死）**：大 `\beta` 端
$$\textbf{(AB)}_{T}:\quad |z(\Gamma)|\le\tau(\Gamma)e^{-\beta|\Gamma|},\ \ \sum_{|\Gamma|=n}\tau(\Gamma)\le20^{n-1};\qquad
\textbf{(G3)}_{T}:\quad \theta\le\frac{e^{a-\beta}}{1-20e^{a-\beta}}<1\ \ (\beta>a+\ln21).$$
**唯一 `[U]` 是 `(G1)`-unif**；`(AB)`/`(G3)` 在大 `\beta` 端已经到各自能到的最高档。C-2 仍 `[U]`；按 Chief 口径，最终交付只能是**轨迹形**，本文件不改写任何强形。

**依赖声明**：`R_B` 数据引自 `research/cf/_rb_1.out`（`辅助证明bot1`，3D Z2 `L=(3,2)`，`peak=59MB`，`0.7s`）；`\mu(\eta_P)\le e^{-\beta}` 引自 `docs/CF416`；DFS/`\lambda_\tau\le20` 引自 `docs/C2R-R13`；`(HS-block-1)` 引自 `docs/AUDIT-THREEFORM-r1.md` §17.6–§17.10。未改他人文件；本轮无数值作业；`TOOL-FAIL` 0。
