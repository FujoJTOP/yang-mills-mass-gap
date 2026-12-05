# REFS-C2C3B：C-2 / C-3b 外部输入核验表（文献线 · 第 1 轮）

> goal `goal-77d839a8`（C-链）· 文献线第 1 轮 · 2026-11-29
> 状态: 题录与规范换算 **[T]**；文献结论转述 **[C]**；`OS1978` 正文 **TOOL-FAIL（Elsevier 拒绝）**
> 前置: `docs/INDEX-CANONICAL.md` §1/§3/§4、`docs/CF407-DOBRUSHIN-2-15.md`、`docs/CF415-BE-THEOREM.md`、`docs/CF426-TOTAL-ACCOUNT.md`、`docs/CLGF-PROPOSAL.md` §0、`docs/YANG-MILLS-MASTER.md` §0
> 若本文件推翻了某结论：**更正** `docs/CF407-DOBRUSHIN-2-15.md` §3/§8、`docs/CF415-BE-THEOREM.md` §4、`docs/CF426-TOTAL-ACCOUNT.md` §1/§4 的「6.4×」「4.00×」两处倍数表述，依据 §2 裁定 1。未改他人文件（CLAUDE.md §6.1.2）。

---

## §0 检索执行核验（AGENTS.md §1 四项）

| # | 工具 | 检索式 / 目标 | 工具状态 | 命中 |
|---|---|---|---|---|
1 | `read` | `docs/INDEX-CANONICAL.md` | OK | 830 行（全） |
2 | `glob` | `docs/CF4*.md` | OK | 39 个文件 |
3 | `grep` | `Shen\|Zhu\|1/48\|2/15\|1/12` | OK | 397 命中（报告截断 250，全量落盘） |
4 | `grep` | `Balaban\|Osterwalder\|Seiler\|Bakry\|Dobrushin\|Zegarlinski` | OK | 522 命中（截断 250，全量落盘） |
5 | `grep` | `beta_W\|β_W\|β_SZZ\|跨规范` | OK | 116 命中 |
6 | `web_search` | `Shen Zhu Zhu mass gap weak coupling limit 4D SU(2) lattice gauge theory arXiv 2204.12737` 等 5 条 | OK（DeepSeek Search API） | 见 §3 与 §1 |
7 | `web_fetch` | `arxiv.org/abs/2204.12737` | OK（HTTP 200） | 摘要全文 |
8 | `web_fetch` | `arxiv.org/html/2204.12737v1` | OK（HTTP 200） | §1.1 式 (1.1)–(1.2) |
9 | `web_fetch` | `link.springer.com/chapter/10.1007/BFb0075847` | OK（HTTP 200） | pp.177–206、LNM 1123 已核 |
10 | `web_fetch` | `api.crossref.org/works/10.1007/BF01215223` | OK（HTTP 200） | 卷/页/DOI 全 |
11 | `web_fetch` | `api.crossref.org/works?...Balaban...`（3 次） | OK | II、I、Convergent、Large-field I/II |
12 | `web_fetch` | `sciencedirect.com/.../0003491678900398`（OS1978） | **TOOL-FAIL（HTTP 400，ATN-20）** | — |
13 | `web_fetch` | `api.semanticscholar.org/...`（OS1978、Balaban×2） | OK（HTTP 200） | 摘要被出版商屏蔽（elided） |
14 | `web_fetch` | `inspirehep.net/api/...Gauge field theories on a lattice` | OK（HTTP 200） | **0** |
15 | `web_fetch` | `api.crossref.org/...Künsch...` | OK | CMP 84 (1982) 207–222 |
16 | `web_fetch` | `api.crossref.org/...Zegarlinski...` | OK | LMP 20 (1990) 173–182 |
17 | `web_fetch` | `arxiv.org/abs/2606.19362` | OK | 期刊卷期 + DOI 已核 |

> 第 12 行是 **TOOL-FAIL**，按 AGENTS.md §1 不得写成「未查到」。故 `OS1978` 正文与摘要一栏一律标「未逐字核」。

---

## §1 核验表

| # | 文献 | ID | 读到哪一层 | 一句话精确结论 | 用在哪一环 | 与现有表述冲突 |
|---|---|---|---|---|---|---|
**1** | Shen–Zhu–Zhu, *A stochastic analysis approach to lattice Yang–Mills at strong coupling* | **arXiv:2204.12737** [math.PR]；同行评审版 **DOI 10.1007/s00220-022-04609-1** | **摘要 + 正文 §1.1**（arXiv HTML v1，式 (1.1)、(1.2)） | 模型 `dμ ∝ exp(Nβ·Re Σ_p Tr Q_p)∏dσ_N(Q_e)`；设 `|β| < 1/(16(d−1))`（SU(N)；SO(N) 为 `(N−2)/(32(d−1)N)`）⇒ 无穷体积唯一性、LSI+Poincaré、关联指数衰减（mass gap）、大 N Wilson 环因子化；**d>1 任意维**。d=4 ⇒ **β_SZZ < 1/48**。 | C-2 的**已发表强耦合基准**；`CF407`/`CF415` 的对照值 | **是**（裁定 1） |
**4** | Bakry & Émery, *Diffusions hypercontractives* | **DOI 10.1007/BFb0075847**（Séminaire de Probabilités XIX 1983/84，LNM **1123**，**pp. 177–206**） | 题录 + 章首页；**正文付费墙，未逐字核** | 判据 `Γ₂(f) ≥ ρΓ(f) ⇒ LSI(2/ρ)`：`Ent_μ(f²) ≤ (2/ρ)∫|∇f|²dμ`。 | C-2@β<1/12 的 LSI 来源（`CF415` 步 3–4）；C-3b 的**体积无关常数**（B2 要 L-一致） | 否（但裁定 2：步 5 缺引用） |
**5** | Balaban, 4D 格点规范 RG 系列 | **I**: CMP **109** (1987) 249–301，**DOI 10.1007/BF01215223**；**II** *Cluster expansions*: CMP **116** (1988) 1–22，**DOI 10.1007/BF01239022**；*Convergent renorm. expansions*: CMP **119** (1988) 243–285，**DOI 10.1007/BF01217741**；*Large field renorm. I*: CMP **122** (1989) 175–202，**DOI 10.1007/BF01257412**；*II*: CMP **122** (1989) 355–392，**DOI 10.1007/BF01238433** | 题录（Crossref 逐条核 DOI/卷/页）；**正文未逐字核** | 建立 **4D** 格点规范理论 RG 的**紫外稳定性**：小场近似下有效作用量生成、耦合常数重整化、团簇展开收敛、大场 R 操作。**不**构造连续极限、**不**证 OS 公理、**不**给质量隙。 | C-3b（B2）与 C-1 的 `(H-conv)`/`(H-UV)` 残余；项目已定为「唯一未试类」 | 否（与 `CF100`/`CF426` 判读一致）；但裁定 3：`FORK3-R1` 的卷页疑误 |
**7** | Osterwalder & Seiler, *Gauge field theories on a lattice* | **DOI 10.1016/0003-4916(78)90039-8**（Ann. Phys. **110** (1978) 440–471） | 题录（Crossref + Scopus 记录）；**摘要/正文 TOOL-FAIL，未逐字核** | Wilson 格点规范理论的**反射正性**（OS 正性）；据 SZZ 正文 §1 转述，同文还给出团簇展开的体积一致收敛 ⇒ 无穷体积极限、Schwinger 函数解析性、质量隙——但 SZZ 原话是「**sketched**」。 | C-1（反射正性）的 `[T]` 依据；C-2 强耦合基准 | 部分（裁定 4：SZZ 称其质量隙部分是 sketch） |
**2** | Künsch, *Decay of correlations under Dobrushin's uniqueness condition and its applications* | **DOI 10.1007/BF01208568**（CMP **84** (1982) 207–222） | 题录；**正文未逐字核** | Dobrushin 系数 `c<1` ⇒ 关联**指数衰减**，速率受 `1−c` 控制（有限程 Gibbs）。 | `CF407` 步 2（「Dobrushin 唯一性 ⇒ 指数聚簇」）的**定理号来源** | 否（`CF407` 写「标准」未给号，现补上） |
**3** | Zegarlinski, *On log-Sobolev inequalities for infinite lattice systems* | **DOI 10.1007/BF00398360**（Lett. Math. Phys. **20** (1990) 173–182） | 题录；**正文未逐字核** | 由**单点条件 LSI** + 依赖系数推无穷格点 LSI 的判据（弱依赖路线）。 | `CF415` 步 5（LSI ⇒ 指数聚类）的候选定理号 | 否（见裁定 2） |
**3″** | Stroock & Zegarlinski, *The equivalence of the logarithmic Sobolev inequality and the Dobrushin–Shlosman mixing condition* | **DOI 10.1007/BF02101094**（CMP **144** (1992) 303–323） | 题录 + 参考文献表（Crossref 全）；**正文未逐字核** | **LSI ⟺ Dobrushin–Shlosman 混合条件**（区域一致条件）。⇒ 体积一致 LSI 与「区域一致条件」是**等价**，不是单向充分。 | C-2：给 `CF413` 的「区域 Poincaré 循环」一个**文献级依据**；统一 `CF406` §3(3) 与 `CF412` 的两种说法（裁定 5） | 部分（措辞级） |
**3‴** | Zegarlinski, *Dobrushin uniqueness theorem and logarithmic Sobolev inequalities* | **DOI 10.1016/0022-1236(92)90073-R**（J. Funct. Anal. **105** (1992) 77–111） | 题录；**正文未逐字核** | 由 **Dobrushin 型唯一性（弱依赖）**推 LSI —— 与「区域一致」是**两条不同的充分路线**。 | 解释 `CF407` 的 `2/15` ceiling 为何同时封死 LSI 弱依赖路线 | 否 |
**6** | Bauerschmidt–Brydges–Slade, *Introduction to a Renormalisation Group Method* | Lecture Notes in Mathematics **2242**, Springer 2019，**DOI 10.1007/978-981-32-9593-3**（章目：Spin Systems / Gaussian Fields / Finite-Range Decomposition / The Hierarchical Model / The Renormalisation Group Map） | 题录 + 章目（Crossref）；**正文未逐字核全书** | 尺度归纳的教科书化，面向**标量 φ⁴ / 自旋系统**；**不含 4D 非阿贝尔规范场**。 | C-3b（B2）：**方法**可借，但 4D gauge 的 UV 稳定化仍只有 Balaban（行 5） | 否 |

---

## §2 冲突裁定

### 裁定 1（A 级，**必须改**）：`6.4×` / `4.00×` 是跨规范比较

**事实链（全部可核）：**

1. SZZ 的作用量（arXiv:2204.12737 式 (1.2)，逐字）：`S(Q) = Nβ Re Σ_{p∈P⁺} Tr(Q_p)`。SU(2) 即 `2β_SZZ·Re Tr`。
2. 项目 Wilson 规范：`S_W = β_W Σ_p (1−q_p)`，`q_p = (1/2)Re tr U_p` ⇒ Boltzmann `∝ exp((β_W/2)·Re tr)`。`CF407` §1（`exp((β/2)Σ Re tr(U M_P))`）与 `CF415` 步 2（`V=βΣ(1−q_P)`）**都是 β_W**。
3. 系数对齐：`2β_SZZ = β_W/2` ⇒ **`β_W = 4β_SZZ = N²β_SZZ`**。这与 `docs/CLGF-PROPOSAL.md` §0 表、`docs/YANG-MILLS-MASTER.md:24`（「同口径为 β_W∈[1/12,2.5]」）、`:137`（「两者差 N²=4」）**逐字一致**。
4. ⇒ `β_SZZ < 1/48` 在 Wilson 规范下是 **`β_W < 1/12 = 0.083333`**。

**谁的表述错、错在哪：**

| 文件 | 现表述 | 错在哪 | 正确写法 |
|---|---|---|---|
`docs/CF407-DOBRUSHIN-2-15.md` §3 方框、§8 ⑥、标题 | 「比 SZZ 的 `1/48=0.02083` 大 **6.40×**」 | 把 **β_W=2/15** 除以 **β_SZZ=1/48**；`6.40 = 4×1.60`，多乘 N² | **`β_W<2/15` 是 SZZ 窗（`β_W<1/12`）的 `1.60×`** |
`docs/CF415-BE-THEOREM.md` §4 表 | 「BE `1/12` vs `1/48` = **4.00×**」 | 同上；`4.00 = 4×1.00`，多乘 N² | **BE 窗与 SZZ 窗完全相同（`1.00×`）**；BE 不扩 β 半径，价值只在**体积无关 LSI + 可复合**（`CF415` §3 自己的说法仍成立） |
`docs/CF426-TOTAL-ACCOUNT.md` §1 表、§4 | 「比 SZZ 大 `6.4×`」「比已发表最好结果 `1/48` 大 `6.4×`」 | 同上；且这是**汇报口径** | 「`β_W<2/15`，为已发表最好结果（SZZ，`β_W<1/12`）的 `1.6×`」 |

**后果（诚实）：**
- `2/15`、`1/12` 两条 `[T]` 定理的**成立性不受影响**——它们只依赖 `CF407`/`CF415` 自己的计算与 Wilson 规范。
- 受影响的是**对外比较**：`CF407` 是 1.6×，`CF415` 是 1.0×（**不改进半径**）。
- 「BE 是第一个体积无关的路线」仍成立；不能说它「扩大了 β 范围」。
- 全 β 缺口从「`β_W ≥ 2/15`」应更正为 **`β_W ≥ 1/12`**（SZZ 边界），否则会低估已发表结果。

### 裁定 2（B 级，补引用）：`CF415` 步 5 的「标准定理」缺定理号

`docs/CF415-BE-THEOREM.md` 步 5 写「LSI ⇒ 指数聚簇（`[T]`，标准定理）」但无出处。**SZZ 正文 §1 逐字**：「Our proof of exponential decay relies on some earlier ideas of Guionnet–Zegarlinski [GZ]」——即这一步的外部来源在该圈。候选补引：Zegarlinski, LMP **20** (1990) 173–182, DOI 10.1007/BF00398360（**未逐字核**，需补一个定理号）。在补上之前，这一步应标 `[C]` 而非 `[T]`。

### 裁定 3（C 级，疑误）：`docs/FORK3-R1-GAP1-REDUCTION.md` 的 Balaban II 卷页

该文件写「Comm. Math. Phys. **109** (1987) 249; **114** (1988) 193」，并自注「未逐字核」。Crossref：**II. Cluster expansions = CMP 116 (1988) 1–22**（DOI 10.1007/BF01239022）。**114 (1988) 193 与该文不符**（疑为串号）。该文件既已自标未核，**不升级为错误**，只登记待核。

### 裁定 4（C 级，登记）：`OS1978` 的质量隙部分是 sketch

`CF1`/`CF426` 把 C-1 记为 Osterwalder–Seiler 的 `[T]`，**与文献一致**（反射正性）。但若要把 OS1978 的**质量隙/解析性**也当 `[T]`，须注明 SZZ 的逐字措辞是「The proof of this convergent cluster expansion was **sketched** in [OS1978]」⇒ 那部分是**提纲级**，不是完整证明。C-1 本身不受影响。

### 裁定 5（B 级，统一措辞）：区域 Poincaré 的两种说法

`docs/CF406-EXACT-CONDITIONAL-POINCARE.md` §3(3) 写「Zegarlinski/Dobrushin–Shlosman 的完整假设是**所有区域** Λ 的条件 Poincaré（完全解析性）」；`docs/CF412-CORRECT-TARGET.md` §3 写「Zegarlinski 实际只需 `c_Λ ≤ c_*(β)`，**与 Λ 无关**、可依赖 β」。两说在文献层面**不矛盾**，但需要按 Stroock–Zegarlinski（CMP 144 (1992) 303–323, DOI 10.1007/BF02101094）的**等价**陈述改写：

- 正确对象是 **Dobrushin–Shlosman 混合条件**：一条**区域一致**的条件（常数可依赖 β，不可依赖区域大小）。
- 该文证的是 **LSI ⟺ DS 混合**，不是「DS ⇒ LSI」的单向充分。
- ⇒ `CF413` 的「区域条件 Poincaré ≡ 质量隙」不是项目内的观察，而是**文献定理**的直接推论：想用区域 LSI 证 LSI，就是假设了结论。
- ⇒ 另一条（真独立的）充分路线是 **Dobrushin 型弱依赖**：Zegarlinski, JFA 105 (1992) 77–111, DOI 10.1016/0022-1236(92)90073-R（单点条件 LSI + 依赖系数 < 1）。它在 `c ≥ 1` 时失效，正是 `CF407` 的 `2/15` ceiling —— **两条弱耦合路线同一天花板，不是估计松**。

**写法建议（只动措辞，不动判定）**：`CF406` §3(3) 的「所有区域的条件 Poincaré」改为「Dobrushin–Shlosman 混合条件（区域一致；Stroock–Zegarlinski 证其与 LSI 等价）」；`CF412` §3 的「只要 Λ-一致」保留，但注明它**仍是**区域一致条件、且与 LSI 等价。

---

## §3 查重结论：4D 纯 YM 质量隙**没有**可采信的已发表证明

### §3.1 检索式与命中（本轮日期 2026-11-29）

| # | 检索式 | 工具/状态 | 命中（相关/返回） | 关键命中与判 |
|---|---|---|---|---|
Q1 | `4D pure Yang-Mills mass gap rigorous proof published paper 2024 2025` | web_search / OK | 3/10 | Cambridge Engage 工作论文（Agawa 补篇，2025-06，**未评审**）；Zenodo（Reeves，SU(3)，2025，**自发布**）；OSF/VERSF（**自发布**） |
Q2 | `4D SU(2) Yang-Mills mass gap proof published peer-reviewed journal 2026 arXiv` | web_search / OK | 4/10 | **arXiv:2606.19362 = Fortsch. Phys. 74 (2026) 4, e70097（DOI 10.1002/prop.70097）— 期刊**；Zenodo 23788087 / 23449466 / 23484043（Bhattacharjee 等，**自发布**）；arXiv:2611.11534（**自注** "no external validation inferred from deposit"） |
Q3 | `"Mass Gap of Lattice Yang-Mills Theory up to the Dobrushin Ceiling" arXiv` | web_search / OK | 0 条 arXiv / 6 条 | 只见 Zenodo 版本（多版本号）；**无 arXiv 记录** |
Q4 | `"Reflection-Positive Construction ..." author arXiv 2606.19362` | web_search / OK | 2/10 | 作者 **Mir Faizal & Arshid Shabir**；arXiv 页 + 第三方索引互证 |
Q5 | `Shen Zhu Zhu ... 2204.12737` | web_search / OK | 2/10 | 确认 2204.12737 是**强耦合随机分析**文，非「弱耦合质量隙」文 |
Q6 | `1/48 Shen Zhu Zhu ...` | web_search / OK | 0 条直接给出规范 / 6 条 | 规范只能从原文式 (1.2) 取（已取） |

### §3.2 判

1. **无一条**经同行评审、且可核验/被共同体接受的 4D 纯 SU(2)（或 SU(N)）Yang–Mills 质量隙证明。**Clay 状态不变**（`docs/INDEX-CANONICAL.md` §1 仍成立）。
2. **必须登记的新事实**：`Fortsch. Phys. 74 (2026) 4, e70097` 是**期刊发表的自称证明**（arXiv:2606.19362，Faizal–Shabir）。我只读到摘要：**摘要内无一条可核对陈述**——无定理编号、无显式假设、无任何常数（「uniform gap」「convergent character expansions」「interlaced inequalities」均为定性语），且随附的四篇细节文献在 *Int. J. Geom. Meth. Mod. Phys.* (2026) 2650111–2650114。⇒ **不构成可输入的 `[T]`**；只登记为「存在期刊自称」。
3. **`CF61` 的措辞需更新**：「全部命中为 Zenodo 自发布」本轮**不再成立**，应改为「**1 条期刊自称（Fortsch. Phys. 2026）+ 其余 Zenodo/OSF/Cambridge Engage 自发布或工作论文**」。
4. **同族 arXiv 情报（仅登记，不采信）**：Zenodo 系列自称「Dobrushin ceiling，`|β|<1/(8d)`（d=4 即 1/32）」与「`β_W≤2/9`」，并附 Lean 证书。**自发布、未评审**；且与 `CF407` 的 `2/15` 不同（1/32 更小、2/9 更大）。**不作为任何一方的依据**，只供 `链装师` 的 AUDIT 做「是否已被人做到」的对照。

---

## §4 本轮未覆盖（下一轮）

| 项 | 内容 | 现状 |
|---|---|---|
项 2 | Dobrushin 判据的**精确形式与常数** | 已补定理号（Künsch，§1 行 2）；`CF407` 的 `15`、`H≤β²/2` 是它自己的计数，**属推导层，不在本条** |
项 3 | Zegarlinski / **区域**条件 Poincaré | **已补**（§1 行 3/3″/3‴；§2 裁定 5）。仍缺：DS 混合条件的**逐字定义与定理号**（正文付费墙，未逐字核） |
项 6 | Bauerschmidt–Brydges–Slade 尺度归纳 | **已补**（§1 行 6）：题录/章目级；**不覆盖 4D 非阿贝尔规范**，故 C-3b 的 UV 稳定化仍只指向 Balaban |
项 3bis | 四维 gauge 的严格 RG（Balaban 之外） | **未核**：本轮未检索 Bauerschmidt–Bodineau–Dagallier / Chandra–Chevyrev–Hairer 等 2020s 构造，留阶段 4 前补 |
