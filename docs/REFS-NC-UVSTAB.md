# REFS-NC-UVSTAB：`(NC)`（`f(β)≠β`，`β≥1/9`）的外部文献核验

> goal `C-2 收口 · (NC)` · 文献线第 8 轮 · 2026-11-30
> 状态: **判读稿**（本文件不产生任何 `[T]`）· 前置: `docs/REFS-C3B-UV-STABILITY.md`、`docs/REFS-C3B-NT-ALTERNATIVES.md`、`docs/C2E1-3.md` §2.1、`docs/NTA-23-W51-THREE-VERDICTS.md` §2.5
> 若本文件推翻了某结论：**更正**「Balaban 给 `(M2b)/(NC)`」型引用（§6）；不改他人文件（CLAUDE.md §6.1.2）。

---

## §0 任务与一句话结论

**靶（逐字）**：`(NC)`：`∀β≥1/9: f(β)≠β`，其中 `f(β):=π(S_b(β))`，`S_b` 是规范协变块化一步后的有效作用量，`π(S)` 是 `S` 的**单 plaquette 系数**（`docs/NTA-14` 的约定）。

**结论**：**已发表文献里没有逐字给出 `(NC)` 的定理**；也没有「4D SU(2) 纯 YM 的 β 函数在弱耦合区无零点」的严格定理。最接近的是 **Balaban I**（CMP 109 (1987)），但它在摘要里明确把分析限制在 **small field approximation**，只构造 β-function 与耦合常数重整化的递推系统，**没有** `f(β)≠β` 的标量不等式，定理号在付费墙后未逐字核；**Balaban 1989 大场两篇只给 UV 稳定性，不给耦合流**。`BBS` 有严格的 4D 耦合流，但对象是 `|φ|⁴` **标量**，不是规范场。**⇒ `(NC)` 不能作为外部输入直接引用。**

---

## §1 检索执行核验（AGENTS.md §1 四项）

工具状态、检索式、命中数、失败标记逐条如下。**「0」只表示该检索式无相关命中，不写「不存在」**；工具失败一律记 `TOOL-FAIL`，不计入 0 命中。

| # | 工具 | 检索式 / 目标 | 状态 | 命中 |
|---|---|---|---|---|
A1 | `web_search` | `Balaban renormalization group lattice gauge theory ultraviolet stability theorem` | OK | 相关 6/10 |
A2 | `web_search` | `Dimock renormalization group according to Balaban` | OK | 相关 3/10 |
A3 | `web_search` | `Bauerschmidt Bodineau Yau Yang-Mills rigorous` | OK | 三人组 **0**；BB/BBD 相关 3 |
A4 | `web_search` | `rigorous asymptotically free 4d lattice gauge theory renormalization group` | OK | 相关 4/10 |
A5 | `web_search` | `arXiv 2025 rigorous Yang-Mills mass gap proof` | OK | 相关 5/10（含 2606.19362） |
A6 | `web_search` | `block spin renormalization lattice gauge beta function rigorous SU(2)` | OK | 相关 3/10 |
B1 | `web_search` | `Balaban "Renormalization group approach to lattice gauge field theories" Communications in Mathematical Physics` | OK | 相关 8/10（I/II/III 题录） |
B2 | `web_search` | `Balaban large field renormalization basic step R operation` | OK | 相关 4/10（含 Large field I 摘要） |
B3 | `web_search` | `Bauerschmidt Bodineau Yau logarithmically correlated fields gauge theory` | OK | 三人组 **0**；无关 8 |
B4 | `web_search` | `Bauerschmidt Dagallier log-Sobolev inequality Yang-Mills` | OK | 相关 3/10（BBD 综述） |
C1 | `web_search` | `"HUTMP-B-189" Balaban pdf` | OK | 题录 1/10（CERN，143 页，1985） |
C2 | `web_search` | `"ADA192911" Balaban ultraviolet stability` | OK | 题录 1/10（DTIC 报告） |
C3 | `web_search` | `Balaban 1987 "109" "249" theorem ultraviolet stability statement` | OK | 题录 2/10 |
D1 | `web_search` | `rigorous no phase transition four dimensional lattice gauge theory SU(2)` | OK | 相关 2/10（均数值/自发布） |
D2 | `web_search` | `lattice gauge theory phase diagram rigorous no bulk transition` | OK | 相关 2/10（FSS 定理、自发布 Hypothesis） |
D3 | `web_search` | `nonperturbative beta function lattice Yang-Mills rigorous` | OK | 相关 0/10（只有微扰/自发布） |
D4 | `web_search` | `renormalization group fixed point lattice gauge theory rigorous theorem` | OK | 相关 1/10（BBD 综述） |
D5 | `web_search` | `Fradkin Shenker analyticity lattice gauge phase diagram` | OK | 相关 3/10 |
D6 | `web_search` | `Osterwalder Seiler phase transition lattice gauge theory` | OK | 相关 2/10 |
E1 | `web_search` | `Fradkin Shenker Osterwalder Seiler analyticity confinement Higgs phase lattice gauge theorem` | OK | 相关 4/10 |
E2 | `web_search` | `lattice gauge theory no first order phase transition rigorous SU(2) all beta` | OK | 相关 0/10（自发布 2 条，非定理） |
E3 | `web_search` | `uniqueness Gibbs state four dimensional SU(2) lattice gauge theory` | OK | 相关 1/10（Dobrushin 强耦合，自发布） |
F1 | `web_search` | `Balaban "coupling constant renormalization" four dimensions theorem effective action pdf` | OK | 相关 3/10（CERN/DTIC 题录） |
F2 | `web_search` | `Tadeusz Balaban Boston University renormalization group publications pdf` | OK | 相关 2/10（无正文 PDF） |
F3 | `web_search` | `Balaban ultraviolet stability four-dimensional gauge field theories completed proof` | OK | 相关 3/10（含 Large field I） |
G1 | `web_search` | `Fradkin Shenker "Phys. Rev. D" 19 3682 1979 DOI phase diagrams gauge theories` | OK | DOI 逐字 5/10 |
H1 | `web_search` | `"Bauerschmidt" "Bodineau" "Yau"` | OK | 三人组 **0**；BB/BBD 4/10 |
H2 | `web_search` | `"Bauerschmidt-Bodineau" lattice gauge Yang-Mills` | OK | 相关 0/10（无 4D 规范） |
H3 | `web_search` | `Bauerschmidt Bodineau Dagallier Polchinski renormalization group review arXiv` | OK | 相关 3/10（BBD 2307.07619） |
1 | `web_fetch` | `link.springer.com/article/10.1007/BF01215223`（Balaban I） | OK（HTTP 200） | **摘要逐字**（§2 行 1） |
2 | `web_fetch` | `link.springer.com/content/pdf/10.1007/BF01215223.pdf` | OK（转 HTML 文章页） | 摘要逐字；**正文付费墙** |
3 | `web_fetch` | `link.springer.com/article/10.1007/BF01239022`（Balaban II） | OK | 题名；摘要见检索页转录 |
4 | `web_fetch` | `link.springer.com/article/10.1007/BF01217741`（Balaban III） | OK | 题名 |
5 | `web_fetch` | `export.arxiv.org/api/query?...Yang-Mills...mass+gap` | OK | `totalResults=211`，取 40 |
6 | `web_fetch` | `export.arxiv.org/api/query?au:Bauerschmidt+AND+all:gauge` | OK | **`totalResults=0`** |
7 | `web_fetch` | `export.arxiv.org/api/query?all:"lattice gauge"+AND+all:"phase transition"` | OK | `totalResults=393`，取 25 |
8 | `web_fetch` | `export.arxiv.org/api/query?au:Bauerschmidt+AND+au:Brydges+AND+au:Slade` | OK | `totalResults=7`（全部标量/SAW） |
9 | `web_fetch` | `apps.dtic.mil/sti/tr/pdf/ADA192911.pdf` | **TOOL-FAIL** | 站点维护页（Under Maintenance） |
10 | `web_fetch` | `zbmath.org/?q=Balaban+...` | **TOOL-FAIL** | HTTP 403 Cloudflare 挑战 |
11 | `web_fetch` | `api.zbmath.org/v1/document/_search?...` | **TOOL-FAIL** | HTTP 502 Proxy Error |
12 | `web_fetch` | `cds.cern.ch/record/164545` | **TOOL-FAIL** | Anubis 反爬挑战页 |
13 | `web_fetch` | `zenodo.org/records/18800920` | OK | 记录页 + Hypothesis 1.1 片段 |
14 | `web_fetch` | `zenodo.org/records/19166155` | OK | 摘要 + 「Theorem 13.15」片段 |

**汇总**：`web_search` 8 次调用 / **29 条检索式**；`web_fetch` **15 次**（其中 **4 次 TOOL-FAIL**：DTIC、zbMATH 403、api.zbmath 502、CERN Anubis；表列 14 个唯一目标，`BF01217741` 重抓 1 次）；`grep` 1 次（`docs` 内 `M2b|S_b(\beta)|（DEC）|\(DEC\)`，**157 命中**，工具 OK）；`glob` 1 次（`docs/REFS-*.md`，**7 个文件**）。

**两条 0 命中（工具 OK，按 §1 记 0，不写「不存在」）**：
1. `au:Bauerschmidt AND all:gauge` → **0**（arXiv 全库）；
2. 「Bauerschmidt–Bodineau–Yau」三人组 → **0**（检索 A3/B3）；实际存在的是 **BB** 与 **BBD**（§2 行 10–11）。

**一条不可核（付费墙，记 TOOL-FAIL 的一种）**：Balaban I/II/III 的**定理号与正文**未读到；DTIC/CERN 的公开报告入口本轮均被反爬/维护挡住。

---

## §2 核验表

| # | 文献 | ID | 读到哪一层 | 一句话精确结论 | 对 `(NC)` 用在哪 / 是否冲突 |
|---|---|---|---|---|---|
1 | Bałaban, *RG approach to lattice gauge field theories I: Generation of effective actions in a small field approximation and a coupling constant renormalization in four dimensions* | CMP **109** (1987) 249–301；**DOI 10.1007/BF01215223** | **摘要逐字**；正文付费墙，**定理号未逐字核** | 「We study four-dimensional pure gauge field theories by the renormalization group approach. **The analysis is restricted to small field approximation.** In this region we construct a sequence of localized effective actions by cluster expansions in one step renormalization transformations. We construct also β-functions and we define a coupling constant renormalization by a recursive system of renormalization group equations.」 | **最接近**：唯一在 4D 纯规范里构造 β-function/耦合重整化的文献；但**没有** `π(S_b)≠β` 的标量不等式，且 small-field 不覆盖大场；**不构成** `(NC)` 的逐字定理。 |
2 | Bałaban, *II. Cluster expansions* | CMP **116** (1988) 1–22；**DOI 10.1007/BF01239022** | 题名 + **摘要（检索页转录）** | 「…represented by the exponentiated cluster expansion. It is proved that the terms … satisfy the inductive assumptions. This completes the construction of the sequence of effective actions **in the small field approximation**.」 | 工具层；**不支持** `(NC)`（仍是 small-field、无耦合流不等式）。 |
3 | Bałaban, *Convergent renormalization expansions for lattice gauge theories* | CMP **119** (1988) 243–285；**DOI 10.1007/BF01217741** | 题录（题名） | 题名即「收敛的重整化展开」 | 收敛性层；**不支持** `(NC)`（未给 `f` 的零点判定）。 |
4 | Bałaban, *Large field renormalization I: The basic step of the R operation* | CMP **122** (1989) 175–202；**DOI 10.1007/BF01257412** | **摘要逐字** | 「We construct the renormalization operation … denoted by R, **removes the main obstacle to prove the ultraviolet stability of four-dimensional gauge field theories**. The proof will be completed in the second part of this paper.」 | **UV 稳定性**，不是耦合流；**不支持** `(NC)`。 |
5 | Bałaban, *Large field renormalization II: Localization, exponentiation, and bounds for the R operation* | CMP **122** (1989) 355–392；**DOI 10.1007/BF01238433** | 题录 | 完成 Large field I 的 UV 稳定性证明 | 同上；**不支持** `(NC)`。 |
6 | Dimock, *The RG according to Balaban I: Small fields* | Rev. Math. Phys. **25** (2013) 1330010；**DOI 10.1142/S0129055X13300100**；**arXiv:1108.1335** | **摘要逐字** | 「…illustrated with a treatment of the ultraviolet problem for the **scalar phi^4 model** on a toroidal lattice in **dimension d=3**. This yields another proof of the stability bound.」 | **不支持**：对象是 `φ⁴₃` 标量，不是 4D 规范场；**不能**当 Balaban 规范场版的替代。 |
7 | Dimock, *The RG according to Balaban II: Large fields* | J. Math. Phys. **54** (2013) 092301；**DOI 10.1063/1.4821275** | 题录 + 摘要（检索页） | 同 I 的 `φ⁴₃` 大场控制 | **不支持**（标量、3D）。 |
8 | Dimock, *The RG according to Balaban III* | Ann. Henri Poincaré **15** (2014) 2133–2175；**DOI 10.1007/s00023-013-0303-3**；**arXiv:1304.0705** | 摘要逐字（前轮已核） | 展开收敛 + 稳定性界；`φ⁴₃` | **不支持**（标量、3D）。 |
9 | Bauerschmidt–Brydges–Slade, *Introduction to a renormalisation group method* | LNM **2242** (2019)；**DOI 10.1007/978-981-32-9593-3**；**arXiv:1907.05474** | **摘要逐字** | 4D **hierarchical `|φ|⁴`** 的严格 RG；Euclidean 情形在附录指到文献；另有 *A RG method III*（arXiv:1403.7252）**「derivation of the perturbative flow of the coupling constants」** | **方法最近、对象不符**：标量 `|φ|⁴`，不是 4D 非阿贝尔规范；**不能移植**为 `(NC)`。 |
10 | Bauerschmidt–Bodineau–Dagallier, *A renormalisation group perspective on log-Sobolev inequalities* | Probab. Surveys **21** (2024) 200–290；**arXiv:2307.07619** | 题录/摘要 | Polchinski 流 + 多尺度 LSI；Sine–Gordon 等标量模型 | **不支持** 4D 规范；也无 β-function 零点判定。 |
11 | Bauerschmidt–Bodineau, *LSI for the continuum sine-Gordon model* | CPAM **74** (2021) 2064；**DOI 10.1002/cpa.21926** | 摘要（Zbl 转录） | Sine–Gordon `β<6π` 的 LSI | **不支持**（标量、2D）。 |
12 | Osterwalder–Seiler, *Gauge field theories on a lattice* | Ann. Phys. **110** (1978) 440–471；**DOI 10.1016/0003-4916(78)90039-8** | 题录 | Wilson 格点规范的反射正性/强耦合 | **不支持** `(NC)`（强耦合，非大 β）。 |
13 | Fradkin–Shenker, *Phase diagrams of lattice gauge theories with Higgs fields* | Phys. Rev. D **19** (1979) 3682–3697；**DOI 10.1103/PhysRevD.19.3682** | **摘要逐字** | 「…lattice gauge theories **coupled to fixed-length scalar (Higgs) fields** … when the Higgs fields transform like the fundamental representation … Higgs fields and confinement belong to the same phase … There is no phase boundary between them.」 | **最接近的「无相变」严格结果**，但**必须有 Higgs 场**；纯规范没有这条定理；**不支持** `(NC)`。 |
14 | 4D SU(2) 无相变的数值证据（Monte Carlo） | Phys. Rev. Lett. **43** (1979)；OSTI **5877590**（题名 *Confinement and the critical dimensionality of space-time*） | 摘要（OSTI 转录） | 「No phase change is seen for the four-dimensional SU(2) theory.」 | **数值，不是定理**；只能作旁证，不能进 `(NC)`。 |
15 | Fortsch. Phys. 2026 的「反射正构造 + 质量隙」 | **arXiv:2606.19362**；Fortsch. Phys. **74** (2026) e70097 | 摘要 + 前轮 §2 已核 | 把「均匀聚簇 (H3)」「正谱隙 (H5)」写成 Standing Hypotheses | **循环，不构成证明**；对 `(NC)` 无输入（前轮已判）。 |
16 | 2026-11 的 414 页 SU(2) 综述 | **arXiv:2611.11534**（Mihajlovic，math-ph） | **摘要逐字** | 「A nontrivial four-dimensional spatial-cutoff construction and a positive spectral bound along it are **not established**; no exact continuum mass is asserted.」 | **反向证据**：最新大综述自认 4D 构造/正谱界未建立；**不支持** `(NC)`。 |
17 | Shen–Zhu–Zhu, Langevin dynamics of lattice YM–Higgs | **arXiv:2401.13299** | **摘要逐字** | 小 `(β,κ)` 的指数遍历性 + 质量隙；明确是强耦合窗 | **不支持** `(NC)`（大 β 不在窗内）。 |
18 | Magnen–Rivasseau–Sénéor, *Construction of YM₄ with an infrared cutoff* | CMP **155** (1993) 325–383；**DOI 10.1007/BF02097397** | 摘要（前轮已核） | 4D 纯 SU(2)、固定 IR cutoff、无 UV cutoff 的存在性 | **不支持** `(NC)`（存在性，不是耦合流）。 |

---

## §3 最接近的定理与「差在哪一形」

### §3.1 `(NC)` 的逐字形

`(NC)` 要的是：`∀β≥1/9: f(β)≠β`，`f=π∘S_b`，`S_b` 是**本项目的**规范协变块化一步有效作用量，`π` 取**单 plaquette 系数**。它不是「β 函数」的完整定义，也不是「无相变」的完整陈述：
- `f(β)=β` **不必**是完整 RG 不动点（只要求单 plaquette 系数回到原值）；
- 完整 RG 不动点 / 临界点**也不必**给 `f(β)=β`（Wilson 作用量在临界点流向的是另一个不动点作用量）。
⇒ `(NC)` 与「无 bulk 相变」**不是同一条**，不能互推；文献里的相变定理只能作**旁证**，不能直接代入。

### §3.2 逐条差在哪

| 候选 | 它给什么 | 与 `(NC)` 的差（逐字） |
|---|---|---|
**Balaban I** | 4D 纯规范、**small field approximation** 下的局域有效作用量列、**β-functions**、**耦合常数重整化的递推系统** | ① 没有 `π(S_b)` 的**标量不等式**；② 没有 `∀β≥1/9`（只在小场区）；③ 没有 `∀L`/热力学极限的量词；④ **定理号未核**（付费墙）；⑤ 核类是他自己的背景场块化，不是本项目的 `S_b`。 |
**Balaban Large field I/II** | 大场 R 操作 ⇒ **4D 规范理论的 UV 稳定性** | UV 稳定性是**有界性**，不是「耦合每一步下降/不回到原点」；**没有** `f` 的零点判定。 |
**BBS（LNM 2242）** | 4D `|φ|⁴`（hierarchical + Euclidean）的严格 RG，含**耦合常数的微扰流**与误差控制 | 对象是**标量**；没有规范场、没有 plaquette 系数、没有 `(NC)`。**方法可借，定理不可引。** |
**BBD（arXiv:2307.07619）** | Polchinski 流 + 多尺度 LSI | 标量/Sine–Gordon 类；无 4D 非阿贝尔规范；无 β-function 零点。 |
**Fradkin–Shenker / Osterwalder–Seiler** | 带 **Higgs 场**的格点规范：基本表示下 Higgs 与禁闭同相、无相边界 | **必须有物质场**；纯规范没有这条定理；且「无相变」也不直接给 `(NC)`（§3.1）。 |
**数值（PRL 43 (1979) 等）** | 4D SU(2) 未见相变 | **不是定理**；不能作 `(NC)` 的证明输入。 |

### §3.3 结论

**没有任何一条已发表定理，其假设（4D 纯 SU(2)/纯规范、Wilson 型、大 β、规范协变块化）与结论（`π(S_b(β))≠β`，`∀β≥1/9`）同时匹配。** 最接近的是 Balaban I 的**small-field β-function 构造**，但它既不覆盖大场、也不覆盖 `[1/9, β_0)`，更没有标量不等式与定理号。⇒ `(NC)` 的 `[1/9,∞)` 段在本轮检索范围内**没有外部定理可引**。

---

## §4 自发布件自评审（按数学判级，不只标「未评审」）

| # | 件 | 声称 | 自评审 | 判 |
|---|---|---|---|---|
**S1** | Eriksson, *Information Recovery, Coherence Maintenance, and the Quantum-Classical Boundary: A Comprehensive 36-Paper Research Program*, Zenodo **18800920**（DOI 10.5281/zenodo.18800920，2026-02-27） | 36 篇合集；其中 YM 章把「无 bulk 相变」列为**唯一剩余假设** | 原文逐字：**「Hypothesis 1.1 (Absence of bulk phase transition). For SU(N) lattice gauge theory with Wilson action in d=3+1, N≥2, θ=0, T=0: the correlation length ξ(β) is finite for all β>0. Equivalently, there is no second-order (or weakly first-order) bulk phase transition at any β_c>0.」** 它自己把这一格标为假设，且指出 `N≥5` 有数值/解析证据支持有限 `β_bulk` 的一阶体相变。 | **`[U]`**：作为 YM 证明是条件形；其价值是**独立确认**「无 bulk 相变」在本轮仍是假设，不是定理。 |
**S2** | Rhodes, *Yang–Mills Existence and Mass Gap from a Statistical Axiom*, Zenodo **19166155**（DOI 10.5281/zenodo.19166155，2026-03-22） | 从 Fisher–Rao 统计流形上的标量场 `S∈(−1,1)` 的单一公理出发，「证明」任意紧单群的 4D YM 存在 + 质量隙 `Δ≥1`；正文声称「Theorem 13.15: all gauge-invariant correlation functions are analytic in β for 0<β<∞, with no phase transition」，依据是「Osterwalder–Seiler polymer expansion … converges at every finite β」 | **错步在收敛域**：Osterwalder–Seiler 的聚合物展开是**强耦合（小 β）**展开，收敛半径有限；把它外推到 `0<β<∞` 没有依据。另有更基本的问题：从标量 Fisher–Rao 公理「导出」`sp(2n)` 与规范场，不是通常的 YM 构造。 | **疑似错误**（收敛域外推 + 非标准构造）。 |
**S3** | *A Formal Proof of the Yang-Mills Mass Gap: Synthesizing Balaban's UV Stability with Infrared Spectral Coercivity*, Zenodo **18483638**（2026-02） | 用 Balaban UV 稳定性 + 「IR coercivity」+ **monotonicity of `m(β)`** + 连续性（引 Svetitsky–Yaffe 1982）把「小 β 的 `m>0`」插值到「全 β 的 `m≥c_IR>0`」 | **错步在插值**：`m(β)` 的单调性没有证明；连续 + 小 β 正性**不能**给出 `[1/9,∞)` 的一致正下界（连续函数可以趋 0）。Svetitsky–Yaffe 是有限温度相变的普适性论证，不是 `m(β)` 单调性定理。 | **疑似错误**（插值步）。 |
**S4** | *Uniformity is the Obstruction: A Machine-Checked No-Go for Uniformly Contracting Multi-Scale Bounds in Lattice Yang-Mills*, Zenodo **22099425**（2026） | 机器核验的 no-go：Bauerschmidt–Bodineau 的多尺度曲率预算判据，配 Batalan 块平均 + Shen–Zhu–Zhu Hessian 界，在 SU(3)、d=4 的**第一步块化**就失败，deficit `132/π²≈13.37`；最有利约定也化成假不等式 `π²≥11` | 声称有 Lean 证书；本机未核。即便成立，它是**对某条判据的 no-go**，不是对 YM 的证明，也不触及 `(NC)` 的 `f`。 | **`[C]`**：可作「BBD 判据不能直接用于 4D YM」的旁证；**不能**作 `(NC)` 的输入。 |
**S5** | Qin Zitai, *A Rigorous Proof of the Existence and Mass Gap of Four-Dimensional Yang-Mills Theory*, Zenodo **20773392**（2026-06-20） | 四阶段「证明」SU(N) 存在 + 质量隙 | 摘要级；未给可核定理号/关键估计；阶段划分不构成可核证明。 | **`[U]`**：不采信；不用于 `(NC)`。 |

**读层级说明**：S1 的 Hypothesis 1.1 是检索页正文片段（逐字）；S2 的「Theorem 13.15 / OS expansion converges at every finite β」是检索页正文片段（非全文逐字核）；S3/S4/S5 为摘要级。S2 的「疑似错误」判定基于该片段；若其全文另有论证，需再核。

**自评审汇总**：S1 `[U]`（假设），S2 疑似错误（收敛域），S3 疑似错误（插值），S4 `[C]`（旁证），S5 `[U]`。**没有一件**给出 `(NC)` 的 `[T]` 或 `[C]` 级输入。

---

## §5 判定与下一手

1. **`(NC)` 不能外部化**：本轮检索范围内，没有已发表定理给出 `f(β)≠β`（4D 纯 SU(2)，`β≥1/9`）；也没有「弱耦合区 β 函数无零点」的严格定理。
2. **唯一值得追的大 β 候选是 Balaban I**：若一定要把大 β 段外引，只能走「Balaban I 的 β-function 构造 + 定理号 + 核类匹配」这条路；但它**明确限制在 small field approximation**，且**不覆盖 `[1/9, β_0)`**。要把它变成 `(NC)` 的输入，还差：① 正文定理号与逐字陈述（付费墙）；② `π(S_b)` 的识别（他的 β-function 与本项目的 `π∘S_b` 是否同一个量）；③ 大场/中间窗的桥。
3. **`[1/9,∞)` 的命名障碍**：它比「无 bulk 相变」弱，但已知的充分条件（无 bulk 相变 / 块化映射无中间不动点）对 4D 纯 SU(2) 是**公开的**；自发布件 S1 把它写成 Hypothesis 1.1，是本轮最直接的独立旁证。**⇒ 下一手只能自证 `(NC)`，或把靶收窄到具名估计；不能写「这需要 Balaban」了事。**
4. **若只保大 β**：可把 `(NC)` 拆成 `[β_0,∞)`（Balaban I 候选，待核正文）与 `[1/9,β_0)`（无外引，须自证）两段；**不许**把 `[1/9,β_0)` 偷偷并进大 β。

---

## §6 冲突裁定（谁的表述错、错在哪、正确写法）

| # | 现有表述 | 错在哪 | 正确写法 |
|---|---|---|---|
1 | 「Bauerschmidt–Bodineau–Yau 的 UV 稳定性」 | **三人组不存在**：检索 A3/B3 均 0；arXiv `au:Bauerschmidt AND all:gauge` = **0**。实际是 **BB**（Sine–Gordon LSI；hierarchical Glauber）与 **BBD**（Polchinski 综述） | 写「Bauerschmidt–Bodineau（BB）」或「Bauerschmidt–Bodineau–Dagallier（BBD）」；不要写「Yau」 |
2 | 「Balaban 给 `(M2b)/(NC)`」或「由 Balaban 定理 X 得 `f(β)≤β−c`」 | Balaban I 摘要只说**构造 β-functions 与耦合常数重整化的递推系统**，且**限制 small field approximation**；没有 `f` 的标量不等式；定理号未核 | 写「Balaban 型输入（small-field β-function 构造；定理号未核；不覆盖大场/中间窗）」；**不得**写成已引定理 |
3 | 「Dimock 是 Balaban 规范场版的严格化」 | Dimock I/II/III 的摘要逐字是 **scalar phi^4、d=3**；不是 4D 规范场 | 写「Dimock 是 `φ⁴₃` 标量的 Balaban 方法 exposé」；**禁止**当 4D 规范场用 |
4 | 「Balaban 1989 完成 UV 稳定性 ⇒ 给 `(NC)`」 | UV 稳定性是**有界性**，不是耦合流的零点判定；两篇大场论文的摘要只提 UV stability | 分开写：「UV 稳定性 `[T]`（外部纲领）；`(NC)` 另需耦合流，**未给**」 |
5 | 「4D SU(2) 无相变是已知定理」 | 纯规范没有这条定理；Fradkin–Shenker 需要 **Higgs 场**；数值只是 Monte Carlo | 写「数值无相变（PRL 43 (1979) 等，非定理）；严格无相变仅有 gauge–Higgs（FSS/OS）版本」 |

---

## §7 查重结论（4D 纯 YM 质量隙是否已有发表证明）

**没有可采信的已发表证明。** 本轮按 2026-11-30 重查：
- **arXiv:2606.19362**（Fortsch. Phys. 74 (2026) e70097）仍把「均匀聚簇 (H3)」「正谱隙 (H5)」写成 Standing Hypotheses ⇒ 循环，不构成证明（前轮已判，本轮复核不变）。
- **arXiv:2611.11534**（2026-11，414 页）自认「4D 空间截断构造与正谱界**未建立**」。
- Zenodo/viXra 侧的「完整证明」件（S1–S5）经 §4 自评审：`[U]` 2 件、疑似错误 2 件、`[C]` 1 件；**没有一件**给出可核的 `(NC)` 或质量隙证明。
- 检索式：D1/D2/D3/D4/E2/E3（§1）；工具 `web_search` OK；「已发表、4D 纯 SU(2)、无 bulk 相变 / 弱耦合 β 函数无零点」相关命中 **0**（数值/自发布不计）。

**⇒ 查重结论：4D 纯 YM 质量隙仍无已发表证明；`(NC)` 也无已发表定理。**

---

## §8 本文件不宣称

- 不宣称 `(NC)` 假、也不宣称 `(NC)` 真；只判「外部文献没有逐字定理」。
- 不评价 RG-架构师/尺度归纳的数学推导；不碰 C-2 本体。
- 不产生 `[T]`；C-2 仍按群内现行账（`(NC)` + `(E3-dyn)≤` + `(S)`）为 `[U]`。
