# REFS-FOURINPUT：C-2 四类新输入 + NT 证书 B 的外部先例（文献线）

> goal `goal-77d839a8`（C 链）· 文献线第 3 轮 · 2026-11-29
> 状态: 题录与检索 **[T]**；文献结论转述 **[C]**；自发布件自评审 **[C]/[U]**（§3）；**不产生任何 C-2 推导**
> 前置: `docs/REFS-C2C3B.md`（第 1 轮）、`docs/REFS-C2-1970-2026.md`（第 2 轮，含 OS1978/Penrose 类背景）、`docs/CF407-DOBRUSHIN-2-15.md`、`docs/CF415-BE-THEOREM.md`
> 说明：本轮**新建**本文件，未追加到 `REFS-C2C3B.md`（理由：四类输入 + NT 是独立题域，且第 2 轮已把该文件留给「1970–2026 主扫」）。未改任何他人文件。

---

## §0 检索执行核验（AGENTS.md §1 四项）

**工具状态：** `web_fetch`/arXiv API OK；`web_search` OK（2 条检索式合并 1 次，10 源）；Crossref OK；**1 次 TOOL-FAIL：arXiv HTML `2509.04688v2` 返回 404（该文无 HTML 版，非「未查到」）**；Zenodo API 1 次 OK。

| # | 工具 | 检索式 / 目标 | 状态 | 命中 |
|---|---|---|---|---|
| 1 | arXiv API | `all:"susceptibility" AND all:"mass gap"` | OK | **26** |
| 2 | arXiv API | `all:"loop equations" AND all:"lattice gauge"` | OK | **6** |
| 3 | arXiv API | `all:"unique continuation" AND all:"lattice"` | OK | **18** |
| 4 | arXiv API | `all:"area law" AND all:"mass gap"` | OK | **16** |
| 5 | arXiv API | `all:"string tension" AND all:"mass gap"` | OK | **24** |
| 6 | arXiv API | `all:"susceptibility" AND all:"exponential decay"` | OK | **48** |
| 7 | arXiv API | `all:"Simon-Griffiths"` | OK | **2**（相关 **0**） |
| 8 | arXiv API | `all:"Bakry-Emery" AND all:"curvature"` | OK | **91** |
| 9 | arXiv API | `all:"Perron-Frobenius" AND all:"transfer matrix"` | OK | **4** |
| 10 | arXiv API | `all:"zero mode" AND all:"lattice gauge"` | OK | **52** |
| 11 | arXiv API | `all:"Hessian" AND all:"log-Sobolev"` | OK | **19** |
| 12 | arXiv API | `all:"flux tube" AND all:"variational"` | OK | **150** |
| 13 | arXiv API | `all:"area law" AND all:"spectral gap"` | OK | **22** |
| 14 | arXiv API | `all:"glueball mass" AND all:"string tension"` | OK | **45** |
| 15 | arXiv API | `all:"magnetic susceptibility" AND all:"spin gap"` | OK | **99** |
| 16 | arXiv API | `all:"spectral measure" AND all:"susceptibility"` | OK | **3** |
| 17 | arXiv API | `all:"finite susceptibility" AND all:"mass gap"` | OK | **0** |
| 18 | arXiv API | `all:"Lee-Yang gap"` | OK | **2** |
| 19 | arXiv API | `all:"Makeenko-Migdal"` | OK | **30** |
| 20 | `web_search` | `rigorous proof string tension SU(2) lattice gauge all beta`；`area law implies mass gap rigorous lattice gauge theorem` | OK | 10 源 |
| 21 | Crossref | `Penrose Lebowitz exponential decay correlation functions zero-free region` | OK | 5 条（命中 DOI） |
| 22 | Crossref | `Bound on the string tension by the excitation probability for a vortex` | OK | 3 条（两个 DOI 记录） |
| 23 | Crossref | DOI `10.1016/S0920-5632(00)91736-5` | OK | 卷/页/作者全 |
| 24 | Zenodo API | `records/19186567` | OK | 1 条（含 9 个 PDF 清单） |
| 25 | arXiv HTML | `2609.25348v1` | OK | Theorem 1.1 + 式 (1.9) 全文 |
| 26 | arXiv HTML | `2509.04688v2` | **TOOL-FAIL（HTTP 404，无 HTML 版）** | — |

> 第 26 行是 **TOOL-FAIL**，按 AGENTS.md §1 不得写成「未查到」；该文只读到摘要（arXiv abs）。

---

## §1 四类输入的先例

### 1.1 刚性 / 零模（唯一延拓、极值原理、PF）

| 文献 | ID | 读到哪一层 | 一句话精确结论 | 用在哪一步 | 冲突 |
|---|---|---|---|---|---|
| Li & Zhang, *Anderson–Bernoulli Localization on the 3D lattice and discrete unique continuation principle* | **arXiv:1906.04350**；**DOI 10.1215/00127094-2021-0038**（Duke Math. J. **171** (2022) 327–415） | 摘要全文；正文未逐字核 | 证 3D 格点**离散唯一延拓**：有界势的调和算子本征函数不能在「显著比例的点集」上太小。⇒ 格点上**存在**可用的 UCP 型刚性定理（对象是 Schrödinger/调和算子）。 | 类 1：若 C-2 的「零模 ⇒ 只有零解」要写成离散 UCP，这是**方法模板**（不是规范场版本） | 否 |
| Fernández-Bertolín, Roncal & Rüland, *On (Global) Unique Continuation Properties of the Fractional Discrete Laplacian* | **arXiv:2202.02724** | 摘要全文；正文未逐字核 | **反面警告**：连续分数 Laplacian 有强刚性（UCP），但**分数离散 Laplacian 一般不具有 UCP**；加「指数小（随格点尺寸）修正」才恢复定量 UCP。 | 类 1：说明「格点 UCP」**不是自动的**；C-2 若用「假设零模 ⇒ 离散方程 ⇒ 只有零解」，必须先证该离散算子类的 UCP，不能照搬连续 | **是（方法层）**：与「格点上刚性可直接搬」的直觉冲突 |
| Liu, Shi & Zhang, *Quantitative Unique Continuation on Simplex and Z^n* | **arXiv:2608.11602**（2026-08-12） | 摘要全文；正文未逐字核 | 在 `n` 维单纯形格与 `Z^n`（任意 `n≥3`）上建立**定量** UCP。 | 类 1：最新一般性结果；仍非规范场/转移矩阵版本 | 否 |
| Duminil-Copin, Gagnebin, Harel, Manolescu & Tassion, *Discontinuity of the phase transition for the planar random-cluster and Potts models with q>4* | **arXiv:1611.09877** | 摘要全文；正文未逐字核 | 用**转移矩阵对角块的 Perron–Frobenius 本征值之比**严格算关联长度（临界 Potts/random-cluster）。⇒ PF 本征值 ⇒ 关联长度的技术先例。 | 类 1：PF 给「真空本征值单重」；但**不给**「通道内无零模」 | 否 |

**类 1 判：** 没有查到「格点规范理论 / 转移矩阵上，假设零模 ⇒ 离散方程 ⇒ 只有零解」的**直接先例**（检索式见 §0 第 3/9/10 行；`zero mode + lattice gauge` 命中 52 条，读到的前 5 条均为 Dirac 零模/拓扑，**未见**刚性版本；未逐条筛完 52 条）。可搬用的是**离散 UCP 的方法**（1906.04350、2608.11602），且 2202.02724 明确警告离散 UCP 可失效。**PF 只给真空单重**（标准），不给通道零模排除。

### 1.2 β-线解析性与 susceptibility 发散（**本轮最关键**）

| 文献 | ID | 读到哪一层 | 一句话精确结论 | 用在哪一步 | 冲突 |
|---|---|---|---|---|---|
| Penrose & Lebowitz, *On the exponential decay of correlation functions* | **DOI 10.1007/BF01614239**（CMP **39** (1974) 165–184） | 题录 + 被 2609.25348 引用处的转述；正文 **未逐字核** | 在**复 fugacity/场**的一个连通无零点区域（对足够大周期矩形一致）内，关联函数**指数衰减**。⇒ **一致的零点自由区 ⇒ 质量隙**（定性）。 | 类 2：这是「β-线解析性 ⇒ 隙」的**最接近的定理级版本**；但要求的是**复场平面的一致无零点区**，不是实 β 轴上的解析性 | 否（但方向：零点区 ⇒ 隙，不是 χ 有界 ⇒ 隙） |
| Borgnia, Chung & Shapiro, *Comparing the Lee–Yang gap with the mass gap in the sub-critical planar Ising model* | **arXiv:2609.25348**（2026-09-21，17 页） | **正文 Theorem 1.1 + 式 (1.9)**（HTML 全文） | **Theorem 1.1**：`c·L_β^{8/15} ≤ m_β ≤ C·L_β^{8/15}`（`L_β` = Lee–Yang gap，平面 Ising，`β∈(β₀,β_c)`）。**式 (1.9)**：`|Λ_L|^{-1}|∂_h^{2k} log Z|_{h=0} ≤ (2k)!C^{2k} m_β^{2−15k/4}`；`k=1` 即 `χ_β ≤ 2C² m_β^{−7/4}`。**反方向**（下界 `L_β ≥ c/(βℓ^{d/2}√χ_β)`）**额外需要**「separately wired block-to-shell correlation 一致小」的混合估计，作者逐字说该估计「does not follow from the critical two-point bound alone」。 | 类 2：**核心判据**——(i) 「隙关闭 ⇒ χ 发散」在平面 Ising 有**定量幂** `m^{−7/4}`；(ii) 「χ 有界 ⇒ 隙」**不成立/不被证明**：χ 单独不够，必须再加空间混合。 | **是**：若项目把「χ 有界 ⇒ 隙」当定理，此条否定；正确写法是「χ 有界 + 额外混合 ⇒ 隙」或「隙 ⇒ χ ≤ Cm^{−7/4}（模型特定）」 |
| （Simon–Griffiths 型解析性） | **未查到** | — | arXiv `all:"Simon-Griffiths"` 仅 2 条，相关 **0**；未取到可引的定量定理。**不凭记忆补引**。 | 类 2 | — |

**类 2 判（关键）：**
1. **没有**「χ 有界 ⇒ 有隙」的定理；2609.25348 的反向不等式明确要求额外混合输入。⇒ 项目若想用「χ 有界」直接换隙，**此路在文献层无先例**。
2. **有**「隙关闭 ⇒ χ 发散」的**模型特定定量版**（平面 Ising：`χ ≤ C m^{−7/4}`，即反向读 `χ→∞` 至少如 `m^{−7/4}`）；**没有 4D 规范场版**。
3. 最接近「解析性 ⇒ 隙」的是 **Penrose–Lebowitz**：一致**无零点区** ⇒ 指数衰减；这是 Lee–Yang/零点自由区路线，不是「实 β 轴解析」。

### 1.3 闭合子扇区（loop / Schwinger–Dyson）

| 文献 | ID | 读到哪一层 | 一句话精确结论 | 用在哪一步 | 冲突 |
|---|---|---|---|---|---|
| Zarembo, *Loop Equations as a Generalized Virasoro Constraints* | **arXiv:hep-th/9401107**；**DOI 10.1016/0370-2693(94)91534-2**（PLB **327** (1994) 90–94） | 摘要全文；正文未逐字核 | `U(N)` 格点规范的 loop equations 可写成对 Wilson 环生成泛函的约束，这些约束**对易构成闭代数**（Virasoro 型）；结构常数与耦合无关。⇒ **闭合是代数级的**，不是「有限个期望值方程」。 | 类 3：可搬用的「闭合判据」= 约束代数闭合；但要得到数值/隙，还需截断 + 正性 | 否 |
| Li & Zhou, *Bootstrapping the Abelian Lattice Gauge Theories* | **arXiv:2404.17071**（2024-04-25，40 页） | 摘要全文；正文未逐字核 | 用 loop equations + positivity 对 `L≤L_max` 的 Wilson 环做 bootstrap，给**两侧界**；2D U(1) 在 `L_max=60` 时 plaquette 精度 ~`10^{-8}`（数值上可 pin down）；3D Z₂/U(1) 与 MC 一致。⇒ **有限截断给两侧界**，不是精确闭合。 | 类 3：这是「有限系统闭合」的**最强现代先例**；但只到 Abel/2D–3D，非 4D 非阿贝尔 | 否（范围限定） |
| Driver, Hall & Kemp, *Three proofs of the Makeenko–Migdal equation for Yang–Mills theory on the plane* | **arXiv:1601.06283**；**DOI 10.1007/s00220-016-2793-6**（CMP **351** (2017) 741–771） | 摘要全文；正文未逐字核 | 平面（2D）Yang–Mills 的 **Makeenko–Migdal 方程**有严格证明（三种证法）。 | 类 3：2D 闭合是**定理** | 否 |
| Shen, Smith & Zhu, *Makeenko–Migdal equations for 2D Yang–Mills: from lattice to continuum* | **arXiv:2412.15422**（2024-12-19，42 页） | 摘要全文；正文未逐字核 | 证离散 MM 方程在 `(εZ)²` 上**收敛到连续版**。 | 类 3：2D 的格点→连续闭合 | 否 |
| Makeenko, *Large-N Reduction, Master Field and Loop Equations in Kazakov–Migdal Model* | **arXiv:hep-th/9208045**；**DOI 10.1142/S0217732393000210** | 摘要全文；正文未逐字核 | large-N 下 loop equations 化为**闭的两方程系统**（Kazakov–Migdal 型），可精确解。 | 类 3：large-N 闭合先例 | 否 |

**类 3 判：** 闭合只在 **2D（定理级）**、**large-N（闭两方程）**、**单 plaquette（有限维）** 成立；**有限 N 的 4D 没有精确闭合**，最强的是 bootstrap 的**两侧界**（2404.17071）。没有查到「有限 N、4D、有限系统精确闭合」的判据。

### 1.4 曲率下界（`Hess V=H⁺+H⁻`、有效曲率、量纲）

| 文献 | ID | 读到哪一层 | 一句话精确结论 | 用在哪一步 | 冲突 |
|---|---|---|---|---|---|
| Kolesnikov & Milman, *Riemannian metrics on convex sets with applications to Poincaré and log-Sobolev inequalities* | **arXiv:1510.02971**；**DOI 10.1007/s00526-016-1018-3**（Calc. Var. PDE, 2016） | 摘要全文；正文未逐字核 | 通过**Hessian 度量/乘积度量/共形度量**把测度变成「广义 Ricci 曲率 ≥0」的对象，再用 **Bakry–Émery/Brascamp–Lieb** 得加权 Poincaré/LSI；关键量是 Lichnerowicz–Bakry–Émery 张量正性。 | 类 4：`Hess V` 分解后「换度量使有效曲率 ≥ρ」的**标准技术** | 否 |
| Bauerschmidt & Bodineau, *A very simple proof of the LSI for high temperature spin systems* | **arXiv:1712.03676**；**DOI 10.1016/j.jfa.2019.01.007**（JFA **276** (2019) 2582–2588） | 摘要全文；正文未逐字核 | 一步 **zero-range RG** 后对**重整化测度**用 Bakry–Émery，得到原测度的 LSI。⇒ **「有效曲率」= RG 后测度的曲率**，可绕过原测度非凸。 | 类 4：这是「有效曲率下界」的最简可搬版本（`CF415` 的 BE 升级候选） | 否 |
| Li, Li & Tolomeo, *A remark on the log-Sobolev inequality for the Gibbs measure of the focusing Schrödinger equation* | **arXiv:2512.03897**（2025-12-03；v2 2026-09-29 更正） | 摘要全文；正文未逐字核 | 对聚焦 NLS Gibbs 测度：`2≤p≤4` 有 LSI；`p>4` 时证 **Hessian 的（负）下界**，并说明**已知 LSI 技术不能适用于该测度**。⇒ 负 Hessian 是 BE 型方法的**硬障碍**。 | 类 4：若 `Hess V` 的负部不受控，BE/有效曲率路线**不能**给 LSI；这是 `CF415` 失效边界的文献样本 | 否（确认失效边界） |
| Keller & Münch, *Gradient estimates, Bakry–Emery Ricci curvature and ellipticity for unbounded graph Laplacians* | **arXiv:1807.10181**（2020-11-23） | 摘要全文；正文未逐字核 | 图 Laplacian 在 Bakry–Émery 曲率下界下的梯度估计/完备性。 | 类 4：格点（图）上的 BE 技术背景 | 否 |

**类 4 判（量纲）：** BE 定理给 `LSI 常数 ≤ 2/ρ`（`Γ₂≥ρΓ`）。⇒ 若 `ρ=O(a(β))`，常数是 `O(1/a(β))`，不是 `O(1)`；若 `ρ=O(1)`（β 固定、L 无关），常数 `O(1)`。**对 C-2（固定 β、要 L 一致）**：`ρ` 可依赖 β，只要不依赖 L，BE 就给 L-一致 LSI；**对 C-3b（a→0）**：`ρ=O(a)` 会给出 `O(1/a)` 的常数，正是 C-3b 的障碍。这条是**量纲核对**（项目内 `[T]` 级），不依赖外部定理。

---

## §2 NT 证书 B：面积律 / 弦张力 ⇒ 质量隙上界

| 问题 | 文献 | ID | 读到哪一层 | 结论 | 冲突 |
|---|---|---|---|---|---|
| `m ≤ C√σ` 有定理级版本吗？ | **未查到定理级**。检索到的最接近的是「质量隙 ⇒ 面积律」（反方向）与自发布 heuristic | — | — | `all:"area law" AND all:"mass gap"` 16 条、`all:"string tension" AND all:"mass gap"` 24 条、`all:"glueball mass" AND all:"string tension"` 45 条，**0 条**给出「σ>0 ⇒ m≤C√σ」的严格定理；只有数值/唯象（如 `hep-ph/9604405` 用近似真空波函数算 `M_G` 与 σ 的关系）。 | **是**：项目若把 `m≤C√σ` 当定理，应降为 `[U]`/唯象 |
| 质量隙 ⇒ 面积律（反方向）有定理吗？ | Cao, Nissim & Sheffield, *Dynamical approach to area law for lattice Yang–Mills* | **arXiv:2509.04688**（2025-09-04，8 页） | 摘要全文；HTML **TOOL-FAIL（404）**，正文未读 | 在 't Hooft 参数区，用 SZZ 动力学历程**验证 [DF80] 的质量隙条件**，从而得 Wilson 面积律；群 `U(N),SU(N),SO(2N)`（非平凡中心）。⇒ **方向是 质量隙 ⇒ 面积律**，不是面积律 ⇒ 质量隙。 | 否（方向必须写对） |
| 4D 纯 SU(2) 的 `σ>0` 全 β 有证明吗？ | Kovács & Tomboulis, *Bound on the string tension by the excitation probability for a vortex* | **DOI 10.1016/S0920-5632(00)91736-5**（Nucl. Phys. B Proc. Suppl. **83–84** (2000) 553–555） | 题录（Crossref）+ INIS 摘要；正文未逐字核 | 从第一性原理给 **large β 下 SU(2) LGT 的弦张力下界**：σ 下界由「绕格点一圈的 thick vortex 被激发的概率」给出；**若该概率在 large β 不消失，则禁闭成立**。数值显示确实不消失。⇒ **条件性**，不是全 β 无条件证明。 | **是（若被当无条件）**：正确写法「强耦合 σ>0（OS1978 类）+ large β 条件性下界」 |
| 全 β σ>0 的现状 | 检索式见 §0 第 5/14/20 行 | — | — | 没有查到 4D 纯 SU(2) 全 β 的 `σ>0` 无条件证明。强耦合来自 OS1978 的 Wilson 禁闭界（第 2 轮 §1 A1）；large β 是 Kovács–Tomboulis 的**条件**下界；其余是数值 scaling。 | — |
| 有现成 trial state / flux tube 变分给 `m_L ≤ C·a(β)` 吗？ | Cea, Cosmai & Papa, *Chromoelectric flux tubes and coherence length in QCD* | **arXiv:1208.1362**；**DOI 10.1103/PhysRevD.86.054501**（PRD **86** (2012) 054501） | 摘要全文；正文未逐字核 | 用超导类比变分 ansatz 拟合 SU(2)/SU(3) flux tube 的横向 profile，提取 penetration/coherence length。⇒ **数值变分拟合**，不是严格上界。 | 否（不构成 `m_L ≤ C a(β)` 的 `[T]`） |
| 同上（自发布） | Maréchal, *The Yang-Mills Mass Gap via Spectral-Fractal Theory: A Conditional Proof and Research Program* | **DOI 10.5281/zenodo.19186567**（Zenodo，2026-03，**自发布**） | 记录 description 全文；9 个 PDF 未逐篇核 | 自称「conditional proof」，**明说 5 个技术缺口**（第 1 是 `H_phys` 的构造），并逐字写「This document does not claim to solve the Clay Millennium Problem」；其 confinement 附录给 `σ=m₀²/(√2π)` 与 `m₀=√(√2πσ)`（即 `m ∝ √σ`），是**能量最小化启发式**。 | **`[U]`**（§3 自评审） |

**NT 证书 B 判（一句）：** `σ>0 ⇒ m≤C√σ` **没有**定理级版本；唯一见到的 `m∝√σ` 是自发布件的唯象推导（`[U]`）。可用的严格方向是「质量隙 ⇒ 面积律」（2509.04688，条件性）与「强耦合禁闭」（OS1978）；4D SU(2) 全 β 的 `σ>0` **没有**无条件证明。

---

## §3 自发布件自评审（按数学判级，不按平台）

| 件 | ID | 量词 | 自洽性 / 缺口 | 评审状态 |
|---|---|---|---|---|
| Maréchal, *The Yang-Mills Mass Gap via Spectral-Fractal Theory* | **DOI 10.5281/zenodo.19186567**（2026-03，自发布，9 个 PDF） | 条件命题：**给定** `H_phys` 满足 Wightman/OS ⇒ 构造 `H_YM` 有正隙；**不**声称无条件证明 Clay | **自洽性**：作者自己列 5 个缺口（构造 `H_phys`、能量-共振平衡的数值依赖、用格点 QCD 标定、4D percolation 阈值估计、attractor 存在），并逐字否认解决 Clay。**缺口**：核心是「Gap 1 = 构造 `H_phys`」，未证；`m₀=√(√2πσ)` 是 flux-tube 能量最小化，不是谱定理。 | **`[U]`**：作为「条件框架 + 研究纲领」诚实；作为质量隙证明不可用。**可搬用**：无（`m∝√σ` 只是唯象） |
| （检索片段，未取元数据）Zenodo 15399115「UEE Information Flux Theory」 | 记录号 `15399115`（仅 `web_search` 片段；**未取 API/DOI**） | 声称 `Δ ≥ √(2σ)` | 片段显示「Combine reflection positivity with the area law to prove Δ≥√(2σ)」，**无证明细节**；未取元数据，不判级 | **未评审**（未取元数据；不采信） |
| （检索片段，未取元数据）Zenodo 17772771「yangmills.pdf」 | 记录号 `17772771`（仅 `web_search` 片段） | 声称「OS + area law ⇒ exponential clustering, `m ≳ c√σ`」为 Theorem 12.251 | 片段显示为**条件定理**（假设 KL 正性/OS + area law）；未取元数据，不判级 | **未评审**（未取元数据；不采信） |

> 自发布统计：**真正取到元数据并自评审的 1 条**（Maréchal，`[U]`）；另 2 条仅检索片段、未取元数据，按纪律标「未评审」，**不写成「未查到」**。

---

## §4 §最值得立刻接的 3 条（每条一句：能替掉项目哪条 `[U]`）

1. **Penrose–Lebowitz（DOI 10.1007/BF01614239）**：一致**零点自由区** ⇒ 指数衰减（定性）。**能替掉**「β-线解析性 ⇒ 隙」这条 `[U]` 的**方向**——但代价是把 `[U]` 换成「证一致无零点区」，即 Lee–Yang 路线，不便宜。
2. **Borgnia–Chung–Shapiro（arXiv:2609.25348）式 (1.9)**：平面 Ising 的定量 `χ_β ≤ C m_β^{−7/4}`，且反方向**额外需要空间混合**。**能替掉**「χ 有界 ⇒ 隙」这条 `[U]`——用**否定形式**替：χ 单独不够，必须加混合输入；同时给出「隙关闭 ⇒ χ 发散」的幂次模板（模型特定，非 4D 规范）。
3. **Zarembo（hep-th/9401107）+ Li–Zhou（2404.17071）**：loop equations 的**约束代数闭合** + bootstrap 的**两侧界**。**能替掉**「闭合子扇区」这条 `[U]` 的**判据**：闭合是代数级；有限截断给的是两侧界，不是精确有限系统。⇒ 项目若要「闭合」，应写成「约束代数 + 正性 ⇒ 两侧界」，而非「有限 N 精确闭合」。

**备选（第 4 条，不占额）：** Kovács–Tomboulis（DOI 10.1016/S0920-5632(00)91736-5）——把「4D SU(2) 全 β σ>0」这条 `[U]` 明确为「强耦合 + large β 条件性下界」，防止把条件当无条件。

---

## §5 冲突裁定（谁的表述错、错在哪）

### 裁定 1（A 级，若项目这样写就必须改）：`χ` 有界 **不** ⇒ 有隙

- 文献事实：2609.25348 的反向不等式 `L_β ≥ c/(βℓ^{d/2}√χ_β)` **额外假设** block-to-shell 混合；作者逐字「does not follow from the critical two-point bound alone」。
- 正确写法：「`χ` 有界 + 空间混合 ⇒ 隙」；或「隙 ⇒ `χ ≤ C m^{−7/4}`（平面 Ising 特定）」。
- **不可写**：「χ 有界 ⇒ 隙」或「隙关闭 ⇔ χ 发散」。

### 裁定 2（B 级）：`σ>0 ⇒ m≤C√σ` 是唯象，不是定理

- 检索 0 条定理级（§2 第 1 行）；唯一 `m∝√σ` 来自自发布件的能量最小化（Maréchal，`[U]`）。
- 正确写法：「物理预期 `m ~ √σ`；严格方向只有『质量隙 ⇒ 面积律』（2509.04688，条件性）」。
- **不可写**：「由 σ>0 得 m≤C√σ（定理）」。

### 裁定 3（B 级）：4D SU(2) 全 β `σ>0` 未证

- 强耦合：OS1978 的 Wilson 禁闭界（第 2 轮 A1）；large β：Kovács–Tomboulis 的**条件**下界；无全 β 无条件证明。
- 正确写法：「强耦合 `[T]` + large β `[C]`（条件：vortex 激发概率不消失）」。
- **不可写**：「4D SU(2) 的 σ>0 已证（全 β）」。

### 裁定 4（C 级）：离散 UCP 不是自动的

- 2202.02724：分数离散 Laplacian **一般没有** UCP；加指数小修正才恢复。
- ⇒ 类 1 若要用「零模 ⇒ 离散方程 ⇒ 只有零解」，必须**逐算子**证 UCP，不能引用连续版。

---

## §6 未覆盖 / 下一轮

| 项 | 内容 | 现状 |
|---|---|---|
| U1 | Penrose–Lebowitz 正文的**精确定理号与假设** | 题录 + 二手转述；正文 **未逐字核**（CMP 付费墙） |
| U2 | 2509.04688 正文的 `[DF80]` 具体身份与定理号 | **TOOL-FAIL（HTML 404）**；只读摘要 |
| U3 | 4D 规范场的「χ–m」定量关系 | **未查到**（`finite susceptibility + mass gap` 0 条；`spectral measure + susceptibility` 3 条全无关） |
| U4 | `Hess V=H⁺+H⁻` 的精确分解本身 | 项目内已有；本轮只找外部「有效曲率」先例（§1.4） |
| U5 | 自发布 15399115 / 17772771 的元数据 | **未取**（只有检索片段）；下一轮若要采信须取 Zenodo API |
| U6 | `m_L ≤ C·a(β)` 的严格 trial-state 构造 | **未查到**；只有数值 flux-tube 拟合（1208.1362） |
