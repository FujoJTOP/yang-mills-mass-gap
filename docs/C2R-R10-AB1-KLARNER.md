# C2R-R10：`(AB-1)` 的准确对象与 Klarner 型显式上界

> goal `goal-77d839a8` · C 链第 63 轮 · 2026-11-29
> 状态: **`[T]`**（§1 的 KP 对象恒等式；§2 的 DFS 遍历显式界 `λ_τ≤400`；§3 的区间算术）· **`[C]`**（§4 的文献级数/不等式；Klarner 存在性）· **`[U]`**（plaquette-动物的**紧**显式界；`β_0` 的精确值）
> 前置: `docs/C2R-R9-G3-ACTIVITY-BOUND.md`、`research/cf/_gapvar_g3_1.out`（`|Γ|≤4` 枚举）、`docs/CF416`、`docs/INDEX-CANONICAL.md` §3
> 若本文件推翻了某结论: **收紧** `docs/C2R-R9-G3-ACTIVITY-BOUND.md` §0/§4 的「`β_0` 显式上界 `[U]`」——本文件给出**显式**但**很松**的上界 `\lambda_\tau\le400` ⇒ `β_0\le\ln401\approx5.994`；R9 的「只能写 `β_0<\infty`」不再是最优。不改任何 C-2 判级，不改他人文件。
>
> **⚠️ 更正（`docs/C2R-R13-LAMBDA-TAU-TIGHT.md`）：** 本文件的 `\lambda_\tau\le400`/`β_0\le5.994` **太松**——DFS 的**回溯步是强制的**，正确 `T_n\le20^{n-1}` ⇒ **`\lambda_\tau\le20`、`β_0\le\ln21\approx3.045`**。本文件的 `β_0\in[2.459,5.994]` 以 R13 的 **`β_0\le3.045`（下界 `[U]`）** 为准。

---

## §0 三句

1. **对象**：KP 求和用的是 **tree-decorated animals 总数**
   $$T_n:=\sum_{\Gamma\ni P,\ |\Gamma|=n}\tau(\Gamma),$$
   其增长常数 `\lambda_\tau:=\lim_nT_n^{1/n}`；**不是**逐簇的 `\tau(\Gamma)\le\lambda^{|\Gamma|}`（后者求和会乘上动物数 `a_n`，得 `\kappa\cdot\lambda`，更松）。枚举的 `\sum\mathrm{mult}\cdot\tau=18776` 就是 `T_4`。
2. **显式上界（`[T]`，很松）**：`T_n\le20^{\,2(n-1)}`（DFS 遍历）；⇒ **`\lambda_\tau\le400`**，`\beta_0\le\ln401\approx5.994`（精确几何因子：`401e^{a-\beta}<1`）。
3. **区间**：`\lambda_\tau\in[11.699,\,400]`（下界枚举 `[T]`、上界 DFS `[T]`）⇒ **`\beta_0\in[2.459,\,5.994]`**。窗口**显式但很宽**：DG-BE 严格覆盖 `\beta>5.994`（加上 `\beta<1/12`），中间 `(2/15,5.994)` 仍开。R9 的「上界 `[U]`」被本文件的松界取代；**紧**上界仍 `[U]`。

---

## §1 `[T]` KP 求和的准确对象

**`[T]` 定义.** `\Gamma` 连通 plaquette 集，`\tau(\Gamma)` = 其邻接图的生成树数；`T_n` 如 §0。KP 求和：
$$\theta:=\sum_{\Gamma\ni P}|z(\Gamma)|e^{a|\Gamma|}\ \le\ \sum_{n\ge1}T_n\,e^{(a-\beta)n},$$
其中用了 `|z(\Gamma)|\le\tau(\Gamma)e^{-\beta|\Gamma|}`（树图恒等式，`C2R-R9` §2）。⇒ **只需 `T_n` 的指数增长**，不需逐簇 `\tau(\Gamma)` 的单独界。
**对照**：若用逐簇 `\tau(\Gamma)\le\lambda^{|\Gamma|}`，则 `T_n\le a_n\lambda^n`，得到 `\lambda\kappa` 的有效常数；这比直接 `T_n` 的界**更松**（枚举：`\kappa\ge10.27`，会多乘一个 `\sim10`）。⇒ **KP 用 `T_n`**。

---

## §2 `[T]` DFS 遍历显式界

**`[T]` 引理 2.1.** 设 `(\Gamma,T)` 是 n 个 plaquette 的树（`T` 为 `\Gamma` 的生成树）。则 `(\Gamma,T)` 由 `T` 的一次**深度优先遍历**（DFS）唯一确定：长度为 `2(n-1)` 的 plaquette 走位，每步从一个 plaquette 走到共享一条链的邻居（**20** 个选择）。⇒
$$T_n\ \le\ 20^{\,2(n-1)},\qquad \lambda_\tau\ \le\ 20^2=400 .$$
**证明.** 给定 `(\Gamma,T)`，取字典序最小的 DFS（从根 `P` 出发、每步按固定方向序），遍历序列长 `2(n-1)`、每步邻居数 ≤20；序列决定 `T` 与 `\Gamma`（访问集）⇒ 单射。∎
**推论**：`\tau(\Gamma)\le20^{2(|\Gamma|-1)}`（逐簇也成立，同一遍历），但 §1 已说明直接用 `T_n` 更好。**`\kappa_{\rm animal}\le400`**（取生成树后同样遍历）。

**为什么 20 不能再降（在此证法里）**：DFS 允许回溯，不能当自避走位用 `20-1`；Klarner–Rivest 的列分解对 2D/3D polyomino/polycube 给更好常数（§4），但 **4D plaquette-动物**没有现成显式值。

---

## §3 `[T]` 区间与窗口

**下界（枚举，`[T]`）**：`T_1,T_2,T_3,T_4=1,20,570,18776` ⇒ `\lambda_\tau\ge18776^{1/4}=11.699`；`\kappa_{\rm animal}\ge11132^{1/4}=10.268`。
**上界（DFS，`[T]`）**：`\lambda_\tau\le400`。
**`\beta_0`**：KP 判据 `\theta\le e^{a-\beta}/(1-400e^{a-\beta})<1` ⇔ `401e^{a-\beta}<1` ⇔ `\beta>a+\ln401`。⇒
$$\boxed{\ \beta_0\ \in\ [\,\ln 11.699,\ \ln 401\,]\ =\ [\,2.459,\ 5.994\,]\ }$$
（`a\downarrow0`；下界用枚举，上界用 DFS。）
**窗口**：DG-BE 覆盖 `\beta\in(0,1/12)\cup(5.994,\infty)`；中间 `(2/15,5.994)` 无 `[T]`。**`5.994` 是松界的产物**，真实 `\beta_0` 可能接近 2.5；**紧上界 `[U]`**。

---

## §4 `[C]` 文献与自发布件

- **Klarner 1967**（Canad. J. Math. 19, 851–863）：用**拼接/次乘性**证明动物增长常数存在且有限——**只给存在性**，不给显式值；`[C]`（未逐字核）。
- **Gaunt–Beard–Soteros–Whittington 1994**（J. Phys. A 27, 7343，DOI `10.1088/0305-4470/27/22/011`）：动物/树增长常数的**严格不等式**；对 site/bond 动物有效，**不直接给 plaquette-动物**的值；`[C]`。
- **Barequet–Shalah 2016**（polyiamond 上界）、**Barequet et al. 2019**（[arXiv:1906.11447](https://arxiv.org/abs/1906.11447)，polyomino/polycube 上界）：2D/3D 的显式上界方法；对 4D plaquette-动物**不直接适用**；`[C]`。
- **"On the exponential growth rates of lattice animals and interfaces"**（Combin. Probab. Comput. 2023 前后）：`d`-渐近的界 `\ln\lambda\lesssim2de`；不是 4D 显式值；`[C]`。
- **自发布（Zenodo 等）**：检索到的 Yang–Mills 自发布件未提供 plaquette-动物计数界；按新口径**不因未同行评审排除**，但本文件**未逐条审**其数学，记 `[C]`/待审，**不作输入**。
- **检索执行核验**（`AGENTS.md` §1）：`web_search` 工具状态 OK；检索式见上；**4D plaquette-动物的直接显式增长界：0 条命中**（不是 TOOL-FAIL）。⇒ §2 的 DFS 界是本文件的显式来源。

---

## §5 状态

| 件 | 判 |
|---|---|
| KP 对象 = `T_n`（tree-decorated 总数） | **`[T]`** |
| `T_n≤20^{2(n-1)}`（DFS） | **`[T]`** |
| `\lambda_\tau\le400`；`\beta_0\le\ln401≈5.994` | **`[T]`** |
| `\lambda_\tau\ge11.699`、`\kappa\ge10.268`（枚举） | **`[T]`** |
| `\beta_0\in[2.459,5.994]` | **`[T]`** |
| 紧上界 / 真实 `\beta_0` | **`[U]`** |
| Klarner 存在性、Gaunt 不等式、2D/3D 显式界 | **`[C]`**（文献，未逐字核） |
| DG-BE | **条件命题 + 显式窗口（很宽）**；C-2 **`[U]`** |

**依赖声明**：枚举数据 `research/cf/_gapvar_g3_1.out`（`|Γ|≤4`，`3.3 s`，`mem_guard OK`）；`\mu(q_P<0)\le e^{-\beta}` 引自 `docs/CF416`；DFS/遍历界是标准 Klarner 型论证（本文件给出完整一行证明）。**本文件取代 R9 §0/§4 的「`\beta_0` 上界 `[U]`」为显式松界**；不改他人文件；本轮无数值作业；`TOOL-FAIL` 0。
