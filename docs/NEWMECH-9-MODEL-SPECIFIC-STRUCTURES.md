# 构造性场论 · NEWMECH-9：模型特定结构清单 —— 字符/6j/Bianchi 与"下界-窗口"二分

> goal `goal-77d839a8` · 第 27 轮 · 2026-11-29
> 状态: **`[U]`**（C-2 未变。本文件：① 三条**模型特定**候选的第一可核不等式、量词、窗口、G1′ 与筛子 S 判定；② 一个**二分结构**：强耦合工具给**下界**但只在小 `\beta`，半经典/弱耦合工具能到大 `\beta` 但方向是**上界**；③ 一条跨二分的新候选 `(RES)`（字符展开的截断/Borel 误差），标 `[U]` 并注明 G1′ 风险。不宣称 `[T]` 机制）
> 前置: `docs/NEWMECH-8-SC-R-TRUNCATED.md`（`R\to\ell` 缺口）、`docs/AUDIT-NEWMECH-ACID-TEST.md` §3.5（G1–G4、G1′ 语义等价）、§14（胶合降 `[C]`、`(VD)`、`(SC_R)` 预否证）、`docs/NEWMECH-D-4-NONDET-CANDIDATES-AND-RATE-FILTER.md`（筛子 S）
> 输入类核查: 三条候选分别用 字符展开（Peter–Weyl）、6j/Weingarten 正性、Bianchi 约束——**都不是**排除表上的类；**不引入**矩/求和规则作为**判据**（字符展开是**恒等式/级数**，其截断误差是另一回事，见 §3 的 G1′ 风险）。
> 若本文件推翻了某结论：无。

---

## §0 三句结论

1. **候选 (CE)（字符展开率）**：SU(2) 的 Wilson 权有**正系数**展开 `e^{\beta\operatorname{Retr}U}=\sum_r c_r(\beta)\chi_r(U)`（`c_r\ge0`，Peter–Weyl）。在**强耦合窗**内，谱/关联的**表面和**给
   $$\textbf{(CE)}\qquad K(t)\ \le\ K(0)\,\kappa(\beta)^{\,t},\qquad \kappa(\beta)=\frac{c_{1/2}(\beta)}{c_0(\beta)}<1,$$
   即 `t_1\ge-\log\kappa(\beta)>0`。**`[T]` 只在强耦合窗（`\beta<\beta_0`，与 C-1 同一窗）；大 `\beta` 处该式与 D1 的上界 `t_1\le m_{\rm phys}a(\beta)` 矛盾 ⇒ 在大 `\beta` 为假**（强耦合级数在弱耦合是渐近的）。**⇒ 不是全 `\beta` 机制。**
2. **候选 (BI)（Bianchi + Weingarten 正性）**：plaquette 场是**上边缘**（Bianchi 约束 `\prod_{P\in\partial c}U_P=1`），Weingarten 演算给**正**的 6j 权。第一可核：把 `K(t)` 写成**跨两点的曲面和**，每项非负 ⇒ `|K(t)|\le` 曲面和；在强耦合窗内曲面和 `\le C\kappa^{\,t}`。**与 (CE) 同一窗**；大 `\beta` 曲面和发散（渐近）⇒ 同样不是全 `\beta`。
3. **二分结构**：**强耦合工具（字符/6j/Bianchi）给的是下界、只在 `\beta<\beta_0`**；**弱耦合工具（瞬子/半经典）能到大 `\beta`，但给的是上界**（隧穿估计 `t_1\le e^{-S_I}`）。⇒ 全 `\beta` 的**下界**必须跨二分；唯一可命名的桥是 `(RES)`（字符/曲面展开的**截断误差** `\sim a(\beta)`），但它**是否已把隙当输入**（G1′）未定 ⇒ `[U]`，且必须先过 G1′。

---

## §1 候选 (CE)：字符展开率

### §1.1 第一可核不等式

$$\textbf{(CE)}\qquad \forall\beta<\beta_0\ \exists\kappa(\beta)<1\ \forall L:\quad K(t)\ \le\ K(0)\,\kappa(\beta)^{\,t},$$
`\kappa=c_{1/2}/c_0`（`c_j` 是 `e^{\beta\operatorname{Retr}\cdot}` 在 `SU(2)` 上的字符系数，`c_j\ge0`）。量词：`\forall\beta<\beta_0\ \exists c>0`（形如 `c=\text{const}`，**不是** `c\cdot a(\beta)`——这是强耦合窗的已知形态）。

### §1.2 窗口与死因

- **`[T]` 窗**：强耦合（`\beta` 小）；`c_j` 的正性与曲面和的收敛都在此窗；
- **大 `\beta`**：`\kappa(\beta)\to1` 的速率是**幂**型（`1-\kappa\sim c/\beta` 型），而 D1 要求 `t_1\le m_{\rm phys}a(\beta)=e^{-\gamma_*\beta}` ⇒ 幂型 > 指数型 ⇒ **(CE) 在大 `\beta` 必假**。这不是"没证出来"，是**级数在弱耦合渐近**的标准事实。
- **酸测**：free（非紧）不在字符展开框架 ⇒ **N/A（必须失败 ✓）**；M6（紧、`m=0`）：字符展开会给正率 ⇒ **M6 上必须失败** ⇒ 需核 M6 的 `\kappa` 是否 `=1`（`[U]`）；2D YM/单 plaquette：用模型适配标度（2D `m=3g^2/8`、单 plaquette 无标度）⇒ **N/A**。

---

## §2 候选 (BI)：Bianchi 约束 + Weingarten 正性

### §2.1 第一可核不等式

plaquette 场满足 Bianchi：`\prod_{P\in\partial c}U_P=\mathbf1`（每个立方体）。Weingarten 演算把 `K(t)` 写成跨两点的**曲面和**，每项由 6j 权非负。第一可核：
$$\textbf{(BI)}\qquad \big|K(t)\big|\ \le\ \sum_{\Sigma:\ \partial\Sigma=\text{两点}}\prod_{\text{面}}w(\text{面}),\qquad w\ge0\ (\text{6j 权}),$$
强耦合窗内 `\sum_\Sigma\le C\kappa^t`；大 `\beta` 曲面和**渐近发散**。

### §2.2 判定

与 (CE) **同窗同死因**。**增量价值**：`(BI)` 的**正性**是 (CE) 没有的（它把 `K(t)` 的**符号/大小**直接控住），但正性本身不产生 `L`-一致性（强耦合窗内已 `L`-一致，窗外的发散与 `L` 无关）。

---

## §3 跨二分候选 `(RES)`：字符/曲面展开的截断误差

### §3.1 形式

字符/曲面级数在大 `\beta` 是**渐近**的；其**截断误差**由最小项给出，量级为 `a(\beta)` 的幂（renormalon 结构）。第一可核候选：
$$\textbf{(RES)}\qquad \Big|K(t)-\sum_{|\Sigma|\le N}w(\Sigma)\Big|\ \le\ C_N\,a(\beta)^{p},\qquad N\ \text{固定},\ p\ge1 .$$

### §3.2 G1′ 风险（必须先判）

`(RES)` **若成立**且 `C_Na^p` 对 `t` **一致**，则它给 `K(t)` 一个**与 `t` 无关**的误差 ⇒ 直接给 `L`-无关的关联长度 ⇒ **G1′ 会把它当隙输入**。⇒ **`(RES)` 必须先证"误差随 `t` 增长"或"只对 `t\le t_0`"**，否则**过不了 G1′**。**⇒ `(RES)` 标 `[U]`，且**不是**可立即投入的方向**（且它与 RG/renormalon 相邻，须防越界到 C-3b）。

---

## §4 二分结构（本文件的主要产出）

| 工具类 | 代表 | 方向 | 窗 |
|---|---|---|---|
| 强耦合（字符/6j/Bianchi 正性） | (CE)、(BI) | **下界** | `\beta<\beta_0` |
| 弱耦合（瞬子/半经典隧穿） | `t_1\le e^{-2\pi^2\beta}` | **上界** | 大 `\beta` |
| 中间（截断误差/renormalon） | `(RES)` | 双向均可 | 需 G1′ 判定 |

**⇒ 全 `\beta` 的**下界**必须从"强耦合窗"**延拓**到"大 `\beta`，而延拓的唯一已知语言是 renormalon/Borel——它**只给上界**（隧穿）或**给误差**（`(RES)`，撞 G1′）。**⇒ 二分是当前工具空间的结构性障碍。**

---

## §5 状态、依赖、下一手

| 件 | 判 | 位置 |
|---|---|---|
| (CE) 的强耦合窗陈述 | **`[T]`（窗内）** | §1 |
| (BI) 的曲面和形式与正性 | **`[T]`（窗内）** | §2 |
| 大 `\beta` 处 (CE)/(BI) 为假 | **`[T]`**（渐近展开的标准事实 + D1 上界） | §1.2 |
| 二分结构 | **`[T]`（工具分类）** | §4 |
| `(RES)` | **`[U]`（且 G1′ 未过）** | §3 |
| **C-2 全 `\beta`** | **`[U]`（未变）** | — |

**依赖声明**

- 本文件**不产生** `[T]` 机制；C-2 仍 `[U]`。
- (CE)/(BI) 只在强耦合窗内可用；**禁止**把它们外推到全 `\beta`（那会与 D1 的上界矛盾）。
- `(RES)` 在过 G1′ 之前**不得**当输入；它与 RG/renormalon 相邻，注意 C-2/C-3b 的估计边界（指数可共用、估计不可）。
- 酸测按模型适配标度；2D YM/单 plaquette 记 `N/A` 的项不计分（V-NM6-2）。
- 未改他人文件；本轮无数值作业。
