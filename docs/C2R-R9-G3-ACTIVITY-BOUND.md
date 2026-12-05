# C2R-R9：`(G3)` 活动界 —— 树图界、`κ` 更正与窗口的真实状态

> goal `goal-77d839a8` · C 链第 62 轮 · 2026-11-29
> 状态: **`[T]`**（§1 树图恒等式；§2 单 plaquette 界 `e^{-β}`；§3 的计数恒等式）· **`[C]`**（§2 的 lattice-tree 增长常数有限性；§3 的 `λ_τ` 显式上界）· **`[U]`**（§2 的 `(AB-1)` 显式常数；`β_0` 的显式上界；`(G3)` 的 LSI）
> 前置: `docs/C2R-R8-G3-AND-GLUE2.md`、`docs/C2R-R6-GLUE-AND-WINDOW.md`、`docs/C2R-R7-GLUE-G2-AND-WINDOW.md`、`research/cf/_gapvar_g3_1.out`（`|Γ|≤4` 枚举）、`docs/CF416`、`docs/CF421-EXACT-DECOMPOSITION.md`、`docs/INDEX-CANONICAL.md` §3
> 若本文件推翻了某结论: **撤回** `docs/C2R-R6-GLUE-AND-WINDOW.md` §2 的「`\kappa\le20`（树界）」与 `docs/C2R-R7/R8` 中依赖它的「`\beta_0\in[2.30,3.00]`」——枚举给 `a_4=11132>20^3=8000`，所以 `\kappa\le20` **不成立**；正确的界是 lattice-tree 增长常数 `\lambda_\tau<\infty`（`[C]`，显式值 `[U]`），`\beta_0` 只有**下界** `\ge\ln(11.70)\approx2.46`，**无显式上界**。不改任何 C-2 判级，不改他人文件。
>
> **⚠️ 再更正（`docs/C2R-R10-AB1-KLARNER.md`）：** 「无显式上界」被 R10 的 **DFS 松界**取代：`T_n\le20^{2(n-1)}` ⇒ `\lambda_\tau\le400` ⇒ **`\beta_0\le\ln401\approx5.994`**（显式、很松）；**紧**上界仍 `[U]`。区间 `\beta_0\in[2.459,5.994]`。
>
> **⚠️ 三更正（`docs/C2R-R13-LAMBDA-TAU-TIGHT.md`）：** R10 的 `20^{2(n-1)}` 把 **DFS 回溯**也当选择，太松；回溯是**强制**的，正确 `T_n\le20^{n-1}` ⇒ **`\lambda_\tau\le20`、`\beta_0\le\ln21\approx3.045`**。同时**撤回**本文件 R9 的「`a_4=11132>20^3 ⇒ \kappa\le20` 假」——枚举是 **site/seed-rooted**，`/6` 后 `a_4/6=1855<8000`；**`\kappa_{\rm plaq}\le20` 由 DFS 重新成立**（`C2R-R13` §2）。窗口右端改为 **`3.045`**。

---

## §0 三处更正

1. **`\kappa\le20` 撤回**：`20` 是**树**的分叉数，不是**动物**（连通 plaquette 集）的增长上界。枚举 `a_1,a_2,a_3,a_4=1,20,458,11132` 给 `a_4>20^3=8000`，故 `\kappa=\lim a_n^{1/n}` 的 `20` 上界**假**。可证的只有**树界** `a_n\le20^{n-1}(n-1)!`（超指数，**不能**用于 KP 求和）与 **Klarner 型有限性** `\kappa<\infty`（`[C]`）。
2. **活动界的正确形式**：不是 `e^{-\beta|\Gamma|+o(|\Gamma|)}`，而是
   $$|z_{β,L}(\Gamma)|\ \le\ \lambda_\tau^{|\Gamma|}\,e^{-\beta|\Gamma|},$$
   其中 `\lambda_\tau` 是 **lattice-tree 增长常数**（`\tau(\Gamma)` = `\Gamma` 的生成树数，`\lambda_\tau:=\lim_n(\sum_{|\Gamma|=n}\tau(\Gamma))^{1/n}`）。`o(|\Gamma|)` 要求熵**次指数**，与 `\lambda_\tau\ge11.70>1` 矛盾 ⇒ **线性熵项不能丢**。
3. **窗口状态降级**：`\beta_0=\ln\lambda_\tau+O(1)`；枚举给 `\lambda_\tau\ge11.70` ⇒ **`\beta_0\ge2.46`**；`\lambda_\tau<\infty`（lattice tree，Klarner 型）⇒ `\beta_0<\infty`；**显式松上界** `\lambda_\tau\le400` ⇒ **`\beta_0\le5.994`**（`C2R-R10` §2）；**紧上界 `[U]`**。R6/R7/R8 的「`\beta_0\approx2.3`–`3.0`」**不再成立**（那用了假的 `\kappa\le20`），只保留 `\beta_0\in[2.46,5.994]`（松）与紧界 `[U]`。

---

## §1 `[T]` 活动界的精确命题

**`(AB)` 命题.** 设 `w(C)=\mu(\mathcal D=C)` 的聚合物/Mayer 展开活动为 `z_{β,L}(\Gamma)`（`\Gamma` 连通 plaquette 集）。则存在 `\lambda_\tau<\infty`（与 `β,L` 无关），使
$$\boxed{\ \forall\beta\ge\beta_1\ \forall\Gamma\ \text{连通}\ \forall L:\qquad |z_{β,L}(\Gamma)|\ \le\ \lambda_\tau^{|\Gamma|}\,e^{-\beta|\Gamma|}\ }$$
**量词**：`\lambda_\tau` **绝对**（不依赖 `β,L,\Gamma`）；`\beta_1` 是**大 β** 阈值（缺陷稀薄区；小 β 无簇展开）。**等级**：`(AB)` 本身 `[U]`（见 §2 的 `(AB-1)`）；它的**弱化版**（只对 `|\Gamma|\le4`）是 `[T]`（§3）。

---

## §2 `[U]` 证明路线与缺件

**路线（三步）**：
1. **`[T]` 树图恒等式（Mayer/Penrose）**：`z(\Gamma)=\sum_{T\ \text{spanning tree of }\Gamma}\pm(\text{单点因子})\prod_{P\in\Gamma}\eta_P`，且 `|\eta_P|\le1`、`\mu(q_P<0)\le e^{-\beta}`（`CF416`）⇒ `|z(\Gamma)|\le\tau(\Gamma)e^{-\beta|\Gamma|}`。
2. **`[T]` 单 plaquette 负权重**：`\mu(q_P<0)\le e^{-\beta}`（`CF416`；注意 `e^{-\beta}` 是**全模型**的界，单 plaquette 边缘值是 `\sqrt{2\beta/\pi}e^{-\beta}>e^{-\beta}`，故不能用后者作上界）。
3. **`[C]/[U]` 树数估计**：需要
   > **(AB-1)** `\exists\lambda_\tau<\infty\ \forall` 连通 `\Gamma`：`\tau(\Gamma)\le\lambda_\tau^{|\Gamma|}`。
   这是 **lattice-tree 增长常数有限性**（Klarner 型，`[C]`；显式值 `[U]`）。**它不是树图界的推论**：树图界只给 `\tau(\Gamma)\le20^{|\Gamma|-1}(|\Gamma|-1)!`（超指数，`n!`），不能进入 KP 求和。

**缺件逐字**：`(AB-1)`。若它成立，`(AB)` 成立；若它不成立（`\tau` 超指数），KP 求和发散，`(G3)` 死。

**窗口**：由 `(AB)`，`\theta\le\sum_n(\sum_{|\Gamma|=n}\tau(\Gamma))(e^{a-\beta})^n\le\sum(\lambda_\tau e^{a-\beta})^n`，收敛/`<1` 需 `\beta>\ln\lambda_\tau+a+O(1)` ⇒ `\beta_0=\ln\lambda_\tau+O(1)`。

---

## §3 `[T]` 枚举检验（`|Γ|≤4`）与 `κ` 更正

**数据**（`research/cf/_gapvar_g3_1.out`，模 `Z^4` 平移，每 plaquette 20 邻居）：
| n | 形状数 | 有根 `a_n` | `a_n^{1/n}` | `\sum_{\Gamma}\tau(\Gamma)` | `(\sum\tau)^{1/n}` |
|---|---|---|---|---|---|
| 1 | 6 | 1 | 1 | 1 | 1 |
| 2 | 60 | 20 | 4.472 | 20 | 4.472 |
| 3 | 916 | 458 | 7.707 | 570 | 8.290 |
| 4 | 16698 | 11132 | **10.268** | 18776 | **11.699** |

- **`κ` 更正**：`a_4=11132>20^3=8000` ⇒ **`κ\le20` 假**；可证的是 `\kappa<\infty`（Klarner）与 `\kappa\ge10.268`（枚举）。`a_n^{1/n}` 递增 ⇒ `10.268` 只是**下界**。
- **`\lambda_\tau` 下界**：`(\sum\tau)^{1/n}` 在 `n=4` 给 **11.699** ⇒ `\lambda_\tau\ge11.699`；`\lambda_\tau<\infty` 由 lattice tree 有限性（`[C]`）。
- **树界** `20^{n-1}(n-1)!`：`n=1..4` 给 `1,20,800,48000`，逐位 `\ge\sum\tau`（`1,20,570,18776`）✓，但 `n!` 使其**超指数**，**不能**用于 `(AB)`。
- **活动界 `|\Gamma|\le4` 的弱化版** `[T]`：`|z(\Gamma)|\le\tau(\Gamma)e^{-\beta|\Gamma|}` 与上面的计数一致；**指数常数** `\lambda_\tau` 的 `n\le4` 值只是下界，不是上界。

---

## §4 `\kappa\le20` 与 `\kappa\approx10.27` 的用法

- **`\kappa\le20`：不能用**（已撤回）。它只对**树**成立（`a_n\le20^{n-1}(n-1)!`），对**动物**不成立（`a_4>20^3`）。
- **`\kappa\ge10.27`：下界**，给出 `\beta_0=\ln\lambda_\tau+O(1)\ge\ln(11.70)\approx2.46`。**不是上界**。
- **`\beta_0` 的显式上界**：R10 的 **DFS 松界** `T_n\le20^{2(n-1)}` ⇒ `\lambda_\tau\le400` ⇒ `\beta_0\le\ln401\approx5.994`（`[T]`，很松）；**紧**上界（plaquette-动物的更好增长界）仍 `[U]`。⇒ 窗口可写
  $$\beta_0\ \in\ [\ln 11.70,\ \ln 401]\approx[2.46,\,5.994],$$
  **不能**写 `2.3`–`3.0`。R6/R7/R8 的窗口数字随之降级。

---

## §5 状态

| 件 | 判 |
|---|---|
| 树图恒等式 `|z(\Gamma)|\le\tau(\Gamma)e^{-\beta|\Gamma|}` | **`[T]`** |
| 单 plaquette `\mu(q_P<0)\le e^{-\beta}` | **`[T]`**（`CF416`） |
| `(AB-1)` `\tau(\Gamma)\le\lambda_\tau^{|\Gamma|}` | **`[C]`/`[U]`**（有限性 `[C]`；显式值 `[U]`） |
| `(AB)` 活动界 | **`[U]`** |
| 枚举 `a_n`、`\sum\tau`、`\kappa\ge10.27`、`\lambda_\tau\ge11.70` | **`[T]`**（`|Γ|≤4`） |
| `\kappa\le20` | **撤回（假）** |
| `\beta_0\ge2.46`；`\beta_0<\infty`；显式松上界 `5.994`（R10）；紧上界 | **`[T]`/`[T]`/`[T]`/`[U]`** |
| `(G3)` 的聚合物气体 LSI | **`[C]`**（`C2R-R8`；文献待审） |
| DG-BE | **条件命题 + 窗口（窗口非显式）** |
| C-2 | **`[U]`**（不变） |

**依赖声明**：枚举数据引自 `research/cf/_gapvar_g3_1.out`（`|Γ|≤4`，`3.3 s`，`mem_guard OK`）；`\mu(q_P<0)\le e^{-\beta}` 引自 `docs/CF416`；lattice-tree 有限性为 Klarner 型标准结果（`[C]`，未逐字核文献）。**本文件是更正件**：撤回 R6 的 `\kappa\le20` 与 R7/R8 的显式窗口数字；不改他人文件；本轮无数值作业；`TOOL-FAIL` 0。
