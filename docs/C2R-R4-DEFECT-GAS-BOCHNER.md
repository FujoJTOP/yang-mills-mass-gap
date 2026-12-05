# C2R 新物种提案：缺陷气体 Bochner（DG-BE）—— `Ric=2` + 精确符号 Hessian + 缺陷密度

> goal `goal-77d839a8` · C 链第 57 轮（新物种提案）· 2026-11-29
> 状态: **`[T]`**（§1 的输入：`Ric=2`、`Hess V=H^++H^-`、`H^-` 支撑/密度；§2 的等价链）；**`[C]`**（DG-BE 不等式本身，条件于 §3 的常数闸）；**`[U]`**（单缺陷常数 `c_def` 的精确值；缺陷气体拼接）
> 前置: `docs/CF415-BE-THEOREM.md` §2、`docs/CF421-EXACT-DECOMPOSITION.md` §1–§3、`docs/CF416`（负 plaquette 密度）、`docs/AUDIT-NEWMECH-ACID-TEST.md` §2/§3.1（G1′ 适用范围）、`docs/INDEX-CANONICAL.md` §3（撤回台账已核）
> 若本文件推翻了某结论：无。本文件只提机制，不改任何判级、不改他人文件。
>
> **⚠️ 更正（2026-11-29，`docs/C2R-R5-DGBE-SETUP.md`）：** 本文件 §1/§4 的「每条空间链只属于 4 个空间 plaquette」与闸 `c_def<e/2` **错**。DG-BE 的配置空间是 **4D 全链空间**（CF415/CF421/CF416 的原口径），每链 **6** 个 plaquette ⇒ `E[D]≤6c_defβe^{−β}`，**粗闸 `c_def<e/3≈0.906`**；精确密度闸见 R5 §2。另：`E[D]<2` **不蕴含 LSI**（平均≠逐点，缺陷可成簇），本文件 §2 的「全 β LSI」表述**撤回**，DG-BE 改为 **条件命题 + 窗口机制**（R5 §3）。以 R5 为准。

---

## §0 一句话

**新对象 = 缺陷气体测度（defect gas）上的加权曲率。** 把 `CF415` 的逐点 Gershgorin 界 `\mathrm{Hess}V\succeq-24\beta g` 换成**按负 plaquette 的精确曲率**：唯一坏项 `H^-` 只由 `q_P<0` 支撑、密度 `\le e^{-\beta}`（`CF421`/`CF416`，`[T]`），因此 `\mathrm{Ric}+\mathrm{Hess}V\succeq\big(2-c_{\rm def}\beta\,n(x)\big)g`，其中 `n(x)` 是经过链 `x` 的负 plaquette 数（**4D 每链至多 6**）。**若精确常数 `c_{\rm def}<e/3`，则 `E[D]\le6c_{\rm def}\beta e^{-\beta}<2` 对一切 `\beta`**（`n\le6`、`E[n]\le6e^{-\beta}`）。但 `E[D]<2` 只是**平均**曲率，**不**蕴含 LSI；DG-BE 是**条件命题 + 窗口机制**（`docs/C2R-R5-DGBE-SETUP.md` §3），不是全 `\beta` LSI。**第一个可核数仍是 `c_{\rm def}`。**

---

## §1 `[T]` 输入（逐字）

- **`[T]` `Ric\succeq2g`**（`docs/CF415-BE-THEOREM.md` §2 步 1：`SU(2)\cong S^3` 单位球，乘积度量的 Ricci 块对角、最小特征值 2，**与 `|E|` 无关**）。
- **`[T]` 精确分解**（`docs/CF421-EXACT-DECOMPOSITION.md` §1–§2）：`\mathrm{Hess}V=H^++H^-`，`H^+\succeq0`；`H^-` 只由 `\{P:q_P<0\}` 支撑，且 `H^-\succeq-6\beta\,n(x)\,g`（`n(x)=\#\{P\ni x:q_P<0\}`，**4D 每链至多 6 个 plaquette**；R5 §1 更正）。
- **`[T]` 缺陷密度**（`CF421` §3 引 `CF416`）：`\mu(q_P<0)\le e^{-\beta}` ⇒ `\mathbb E_\mu[n(x)]\le6e^{-\beta}`（4D 每链 6 个 plaquette；R5 §1 更正）。
- **`[T]`（等价链，`CF415` 步 4–5）**：`\Gamma_2\ge\rho\Gamma` ⇒ LSI(`2/\rho`) ⇒ 体积一致指数聚簇（4D，含时间方向）⇒ C-2。**DG-BE 若成立，直接给 C-2，不需要 `(SD\text{-}bridge)`。**

**注意**：`CF415` 的逐点界给 `\rho=2-24\beta`，只在 `\beta<1/12` 为正；DG-BE 的目标是把逐点的 `24\beta` 换成**平均的 `6c_{\rm def}\beta e^{-\beta}`**。

---

## §2 `[C]` DG-BE 不等式（明确的、非重述的）

**定义（缺陷加权曲率）.** 对 `x` 处的链，`D(x):=c_{\rm def}\,\beta\,n(x)`，`c_{\rm def}` 是**单缺陷负 Hessian 的精确谱范数除以 `\beta`**（不是 Gershgorin 的 6）。**DG-BE**：
$$\textbf{(DG-BE)}\qquad \Gamma_2(f)\ \ge\ \big(2-\mathbb E_\mu[D]\big)\Gamma(f)\ -\ \mathbb E_\mu[D]\,\Gamma_{\rm loc}(f),$$
其中 `\Gamma_{\rm loc}(f)` 是缺陷邻域上的局部 Dirichlet 型（只含 `n(x)>0` 的链）。**若 `c_{\rm def}<e/3`**，则 `\mathbb E_\mu[D]\le6c_{\rm def}\beta e^{-\beta}\le 2e^{-1}<2` **对一切 `\beta>0`**，故 `2-\mathbb E_\mu[D]>0` **与 `L` 无关**；但这只是**平均**曲率，**不**给出 LSI（R5 §3 的 `(GLUE)` 才是缺件）。

**`[C]` 命题（DG-BE ⇒ 大 `\beta` 窗 LSI；R5 §3 更正）.** 若 `(DG-BE)` 的**逐点**形式 + `(GLUE)` 成立且 `c_{\rm def}<e/3`，则 `4D` Gibbs 测度在**大 `\beta` 窗**内满足 LSI(`2/\rho`)，`\rho=2-6c_{\rm def}\beta e^{-\beta}`；**全 `\beta` 需另补中间窗**（R5 §3.3）。
**证明骨架（`[C]`）.** 把 `(DG-BE)` 与 `CF421` 的缺陷气体拼接（对缺陷集合做条件化：无缺陷区用 `H^+\succeq0` 与 `Ric\succeq2`，缺陷区用 `\Gamma_{\rm loc}` 吸收）逐块相加；`\Gamma_{\rm loc}` 项用缺陷密度 `6e^{-\beta}` 与每链 6 个 plaquette 计数控制，并用 `(GLUE)` 的缺陷簇 LSI。**`E[D]<2` 本身不够**（R5 §3.2）。**这一步是本提案的 `[U]`。**

---

## §3 `[T]` 四模型酸测

| 模型 | `Ric` | 缺陷项 | DG-BE 判定 |
|---|---|---|---|
| 无质量自由场（非紧 `\mathbb R^N`） | `0`（平坦） | — | **失败 ✓**（无 `Ric=2`；任何 `\rho` 都给不出） |
| M6（谐振子 ⊗ 自由模） | 自由模方向 `0` | — | **失败 ✓**（自由模是平坦方向） |
| 2D YM | `SU(2)` 紧、`Ric=2` | 空间片 1D，空间 plaquette 更少（时间-空间型为主） | **通过**（`Ric=2` 已给正曲率；缺陷项不比 4D 多） |
| 单 plaquette | — | — | `N/A`（无标度） |

**判别力**：free 与 M6 的失败是**结构性的**（平坦方向无 `Ric`），不是数值小量。DG-BE 是**通道无关**的（给 4D 全方向聚簇），因此它**不能**区分全通道/通道——但 C-2 只需要通道，故这不妨碍它作为 C-2 的**充分**机制（`G1′` 只约束输入，`docs/AUDIT-NEWMECH-ACID-TEST.md` §3.1）。

---

## §4 `[U]` 第一条可核步骤：单缺陷常数闸

**任务（可交 数值执手，有限维、5 min 内）.** 在**单个 plaquette** 的 4 链块上，取最坏缺陷构型（`q_P=-1`，例如 `U_1=U_2=U_3=\mathbf 1`、`U_4=-\mathbf 1`；或其 gauge 等价类），计算
$$c_{\rm def}:=\frac{\big\|\,\mathrm{Hess}\big[\beta(1-q_P)\big]\big|_{\text{负部}}\,\big\|}{\beta}.$$
**判据**：粗闸 `c_{\rm def}<e/3\approx0.9063` ⇒ 粗闸**过**；`\ge e/3` ⇒ 粗闸不过。精确密度闸 `c_{\rm def}<1/(3M_-)`（`M_-` 待算，`[C]`）可能放宽到 `\lesssim1.07`（R5 §2）。**`c_{\rm def}` 与 `M_-` 的精确值到件前，不判「过/死」。**
**为什么这是第一条**：`CF421` 只给了 Gershgorin `c_{\rm def}\le6`（`H^-\succeq-6\beta n g`），**6 太粗**；`c_{\rm def}` 的**精确值**是一个 4×4（规范约化后 3×3）矩阵的负特征值，**可以解析算出**，不需要任何谱隙信息。

**若第一道闸不过**：本路在 `\beta\sim1` 处被**稀有深缺陷**杀死（单个负 plaquette 的负曲率 `\sim c_{\rm def}\beta` 已超过 `Ric=2`；密度 `e^{-\beta}` 在 `\beta\sim1` 不够小）。此时需要的**新数学对象**不是更细的 Bochner 常数，而是**非变分型隙证书**：现有五类（预解式、det、矩、字符解耦、O1–O12）全是**变分/等价**型，均不能给"两个本征值之差"的**下界**；候选只有（a）**正交换子 / Mourre 型**在中心奇扇区上的谱流，（b）**拓扑指标**（Witten/Callias）——两条都还没有可写下的第一行。

---

## §5 依赖与边界

- **依赖**：`docs/CF415-BE-THEOREM.md` §2（`Ric=2`、`\mathrm{Hess}V\succeq-24\beta g`、LSI⇒聚簇）、`docs/CF421-EXACT-DECOMPOSITION.md` §1–§3（`H^\pm`、`H^-` 支撑、密度）、`docs/CF416`（`\mu(q_P<0)\le e^{-\beta}`）。
- **不改**：C-2 仍 `[U]`；本文件不产生 `[T]` 机制；`c_{\rm def}` 的精确值未算（`[U]`）；DG-BE 的拼接未证（`[U]`）。
- **与五类的关系**：五类都在**谱测度/矩/字符**层面；DG-BE 在**配置空间的黎曼几何**层面（`Ric` + 精确符号 Hessian + 缺陷密度），**不是**换皮重述：它约束的是 `\Gamma_2` 的**平均曲率**，不是 `K(t)`、不是 `\det`、不是矩。
- **风险**：`(DG-BE)` 的 `\Gamma_{\rm loc}` 项若不能被杀，拼接失败；`c_{\rm def}` 的精确值若 `\ge e/3`（粗闸）或 `\ge1/(3M_-)`（精确闸），本路死。两者都是**可判**的，不是模糊的"还需要更多工作"。
