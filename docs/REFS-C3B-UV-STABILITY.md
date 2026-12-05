# REFS-C3B-UV-STABILITY：`(UM-ii)` 所引 UV 稳定性文献核验

> goal `goal-77d839a8` · 文献线第 5 轮 · 2026-11-29
> 状态: **判读稿**（本文件不产生任何 `[T]`）· 前置: `docs/C3B-UM-OBJECT-A-r1.md` §11、`docs/C3B-M3-UP-STRONG-COUPLING-ANCHOR.md` §10、`docs/REFS-C2C3B.md` 行 5
> 若本文件推翻了某结论：**更正** `docs/C3B-UM-OBJECT-A-r1.md` §11 的**三处引用配对**（BFS / Brydges–Yau / BBY），依据 §3–§4；未改他人文件（CLAUDE.md §6.1.2）。

---

## §0 任务

核 UV 在 `docs/C3B-UM-OBJECT-A-r1.md` §11 列的引用需求，逐条给 ID、读到层级、**支持/部分支持/不支持/未核**；并对「Bałaban 是否覆盖 4D 纯 SU(2) 无质量项 `∀L`」给明确判定——这条决定 `(UM-ii)` 是否外部输入。

---

## §1 检索执行核验（AGENTS.md §1 四项）

| # | 工具 | 检索式 / 目标 | 状态 | 命中 |
|---|---|---|---|---|
1 | `web_fetch` | `api.crossref.org/works/10.1007/BF01217741` | OK（HTTP 200） | 卷/页/DOI 全 |
2 | `web_fetch` | `api.openalex.org/works/doi:10.1007/BF01217741` | OK（HTTP 200） | 卷 119 / 页 243–285 / 摘要字段 `null` |
3 | `web_fetch` | `api.crossref.org/works?query.bibliographic=Brydges+Yau+Grad+phi...` | OK | CMP 129 (1990) 351–392，DOI 已得 |
4 | `web_search` | `Brydges Fröhlich Sokal random walk representation classical spin systems correlation inequalities DOI` | OK | 相关 3/10（I 与 II 的 DOI 均得） |
5 | `web_search` | `Brydges Yau gradient conditional expectations lattice spin systems DOI` | OK | 相关 1/10（正主是 `Grad φ` 文，非 GD） |
6 | `web_search` | `Bauerschmidt Bodineau Yau Gaussian domination log-Sobolev inequality lattice` | OK | 三人组 **0**；只回 BB / BBD |
7 | `web_search` | `"Bauerschmidt" "Bodineau" "Yau" paper` | OK | 三人组 **0**；BB / BBD 有 |
8 | `web_search` | `uniform covariance bound lattice gauge theory two-point function \|x-y\|^{-2} four dimensions` | OK | 已发表 **0**/10（其余为 Zenodo / hexagonmath 自发布） |
9 | `web_search` | `Gaussian domination lattice gauge theory 4D SU(2) uniform in volume` | OK | 已发表 **0**/10（同上） |
10 | `web_search` | `zbMATH Balaban "Convergent renormalization expansions for lattice gauge theories" review` | OK | 只回他文的参考文献条目，**未得 Balaban 正文摘要** |

**⇒ 两条 0 命中要按 AGENTS.md §1 记「0 命中」，不写「不存在」**：一是「Bauerschmidt–Bodineau–Yau 三人组」（检索式 6/7），二是「直接给 4D 规范协方差界 / GD 的已发表定理」（检索式 8/9）。

---

## §2 逐条核验表

| # | 文献 | ID | 读到哪一层 | 精确内容（已核部分） | 支持判定 |
|---|---|---|---|---|---|
**B1** | Bałaban, *Renormalization group approach to lattice gauge field theories. I. Generation of effective actions in a small field approximation and a coupling constant renormalization in four dimensions* | CMP **109** (1987) 249–301，**DOI 10.1007/BF01215223** | 题录 + **副标题逐字**（Crossref 全）；正文付费墙，**定理号未逐字核** | 4D、小场近似下的有效作用量生成 + 耦合常数重整化 | **部分支持**（"4D/纯规范"题名支持；`∀L` 与定理号未核） |
**B2** | Bałaban, *Renormalization group approach to lattice gauge field theories. II. Cluster expansions* | CMP **116** (1988) 1–22，**DOI 10.1007/BF01239022** | 同上 | 团簇展开（RG 的技术工具） | **部分支持**（工具层） |
**B3** | Bałaban, *Convergent renormalization expansions for lattice gauge theories* | CMP **119** (1988) 243–285，**DOI 10.1007/BF01217741** | 同上（OpenAlex 摘要字段 `null`） | 题名即"收敛的重整化展开" | **部分支持**（收敛性层） |
**B4** | Bałaban, *Large field renormalization. I. The basic step of the R operation* | CMP **122** (1989) 175–202，**DOI 10.1007/BF01257412** | 题录 + 副标题 | 大场问题的 R 操作基本步 | **部分支持**（大场层） |
**B5** | Bałaban, *Large field renormalization. II. Localization, exponentiation, and bounds for the R operation* | CMP **122** (1989) 355–392，**DOI 10.1007/BF01238433** | 题录 + 副标题 | R 操作的局部化/指数化/界 | **部分支持**（大场层） |
**F1** | Brydges–Fröhlich–Sokal, *The random walk representation of classical spin systems and correlation inequalities* | CMP **83** (1982) 123–150，**DOI 10.1007/BF01947075** | 题录 + 摘要（NSTL 转录的 Springer 摘要） | 铁磁自旋系统的随机游走表示与关联不等式；应用是 `λ(φ⁴)₂` 质量隙的简单证明与临界温度上界 | **不支持**（不是 Gaussian domination，也不是规范场） |
**F2** | Brydges–Fröhlich–Sokal, *The random-walk representation … II. The skeleton inequalities* | CMP **91** (1983) 117–139，**DOI 10.1007/BF01206055** | 题录 | skeleton 不等式 | **不支持**（φ⁴ 的骨架不等式，与 GD 无关） |
**Y1** | Brydges–Yau, *Grad φ perturbations of massless Gaussian fields* | CMP **129** (1990) 351–392，**DOI 10.1007/BF02096987** | 题录 + zbMATH 评论摘要 | 连续 dipole gas 压强的解析性；多尺度展开 | **不支持**（对象不同：dipole gas 解析性，非 GD/LSI） |
**BBY** | 「Bauerschmidt–Bodineau–Yau」 | 定向检索 **0 命中**（§1 检索式 6/7） | — | 未找到该三人组任何论文；同组实际存在的是 **Bauerschmidt–Bodineau**（Sine–Gordon LSI, CPAM **74** (2021) 2064, **DOI 10.1002/cpa.21926**；hierarchical Glauber 谱隙, CMP **373** (2020) 1167, **DOI 10.1007/s00220-019-03553-x**）与 **Bauerschmidt–Bodineau–Dagallier**（Polchinski 综述, Probab. Surveys **21** (2024) 200–290, **arXiv:2307.07619**） | **未核 / 疑误配** |
**OS** | Osterwalder–Seiler, *Gauge field theories on a lattice* | Ann. Phys. **110** (1978) 440–471，**DOI 10.1016/0003-4916(78)90039-8** | 题录（Crossref/Scopus）；正文未逐字核（Elsevier 403，见 `docs/REFS-C2C3B.md` §0 行 12） | Wilson 格点规范理论的反射正性 | **支持**（RP 的标准引用，格式正确） |

---

## §3 关键判定：Bałaban 是否覆盖「4D 纯 SU(2) 无质量项 `∀L`」

**已核（题名/副标题层）：**
1. 系列题名是 *lattice gauge field theories* ⇒ **纯规范、无物质场**；
2. B1 副标题逐字含 **"in four dimensions"** ⇒ **4D**；
3. 纯规范 Wilson 型作用量没有质量项（无质量参数进入）——这一点由"gauge field theories"题名支持，**但未逐字核其作用量写法**。

**未核：**
4. **`∀L`**：五篇的题名/副标题都没有给"对一切体积一致"的字样；正文（含定理号）未读到；
5. **所引的精确陈述**：`Φ_a` 的协方差界 `|Cov(Φ_μ(x),Φ_ν(y))| ≤ C|x−y|^{−2}` 与 `H^{−1}` 版 Gaussian domination —— 这两条在题名/副标题层**不出现**；它们是**两点函数/指数矩**估计，而 Bałaban 系列（按题名）处理的是**有效作用量与展开的收敛**。

**⇒ 判定：部分支持（纲领层），不直接支持所引精确陈述。**
- 「4D、纯规范、无质量项」：**题名层成立**；
- 「`∀L` 的 UV 稳定性定理」：**未核**（需正文定理号）；
- 「`(Cov)` + `H^{−1}`-GD」：**不支持**（不是该系列按题名所证的对象）。

**⇒ 对 `(UM-ii)` 的结论：它仍是外部输入，而且不是"引一条已发表定理即可"的外部输入。** 要么把 Bałaban 型的有效作用量控制**推导成** `(Cov)` + `(GD₁)`（即 UV §11 的第 2–3 步本身），要么另找直接给协方差界的文献——本轮定向检索 **0 命中**（§1 检索式 8/9；工具 OK）。

---

## §4 需 UV 更正的三处引用配对

| # | UV §11 的写法 | 核验结果 | 正确写法 |
|---|---|---|---|
1 | 「Brydges–Fröhlich–Sokal（Gaussian domination/random walk）」 | **配对错**：BFS 是**随机游走表示 + 关联不等式**（含 `λ(φ⁴)₂` 质量隙），不是 Gaussian domination | GD 的标准来源是 **Fröhlich–Simon–Spencer**，CMP **50** (1976) 79–95，**DOI 10.1007/BF01608557**，与 **Brydges–Fröhlich–Seiler**，Ann. Phys. **121** (1979) 227–284，**DOI 10.1016/0003-4916(79)90098-8**（后者是**规范场**版的 Gaussian domination） |
2 | 「Brydges–Yau」 | **配对错**：该文是 dipole gas 压强的解析性（`Grad φ` 扰动），不是 GD/LSI | 若要用"多尺度解析性"作类比，写明是**类比**；若要用 GD/LSI，改引 FSS / BFS(规范版) / BBD 综述 |
3 | 「Bauerschmidt–Bodineau–Yau」 | **未找到该三人组**（0 命中） | 按用途改引：Polchinski/LSI ⇒ **Bauerschmidt–Bodineau–Dagallier**（Probab. Surveys 21 (2024) 200–290, arXiv:2307.07619）；Sine–Gordon LSI ⇒ **Bauerschmidt–Bodineau**（CPAM 74 (2021) 2064, DOI 10.1002/cpa.21926） |
4 | 「Bałaban 格点规范 RG 系列（d=4、**纯 SU(2)**、无质量项、`∀L`）」 | **"SU(2)" 这一具体化在题名层未出现**：系列题名只说 *lattice gauge field theories*（未限定群）；`∀L` 亦未在题名出现 | 写「Bałaban 系列（4D 纯规范、未限定群）」；要写 `SU(2)`/`∀L` 必须核正文并给定理号，否则标**未逐字核** |

---

## §5 结论与依赖声明

1. **`(UM-ii)` 的外部输入性质不变**：需要 `(Cov)` + `H^{−1}`-GD；已发表文献里**没有**可直接引用的一条定理给出它（0 命中，工具 OK）。
2. **Bałaban 系列的定位**：它给的是 4D 纯规范 RG 的**有效作用量/展开收敛**（题名层），**不**按题名给两点协方差界或指数矩界；`∀L` 与 `SU(2)` 需正文核。
3. **引用纪律**：本文件所有条目都标了读到层级；B1–B5 的**定理号一律未核**，在拿到正文前，`docs/C3B-UM-OBJECT-A-r1.md` 只能写「Bałaban 型输入」，不能写「由 Bałaban 定理 X 得」。
4. 本文件不产生 `[T]`；C-3b 仍 `[U]`。未改他人文件。
