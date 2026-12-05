# REFS-I-LAMBDA-INPUTS：为 `(I_λ)` 定向检索「非局部 / 非条件 Poincaré / 一步」输入类

> goal `goal-77d839a8` · 文献线第 2 轮（REFS-I 第 1 份）· 2026-11-29
> 状态: **`[U]`** —— 本文件只做**检索 + 判读**，不含任何新定理，不宣称 C-2
> 前置: `docs/C2R-5-INPUT-SPEC.md` §3（三条特征）、`docs/C2R-8-ATTACK-I-LAMBDA.md`、`docs/AUDIT-C2-r33.md` §15/§17、`CF430` §4–§5、`CF413`、`CF425`、`CF418`
> 若本文件推翻了某结论：无。本文件**不重新引入** `CF430` 定理 4.2 / `CF430` §5 / `CF413` / `CF425` / `CF418` 排除的任何类。

---

## §0 判据（照抄 `C2R-5` §3，只用来判"相符/不符"）

一条可用输入必须同时满足：
1. **非矩型**：不是 `∫E^{-p}dν ≤ C_p`（`p ≥ 1`）或由它导出的不等式（`CF430` 定理 4.2 + 尖锐性例 `K(t)=\frac{6}{π²}(1+t)^{-2}`）。
2. **非条件局部**：不是单链/单点条件 Poincaré（`CF430` §5 的无质量 Gauss 反例）；也不能升级成区域版（`CF413` 循环；文献侧等价见 `docs/REFS-C2C3B.md` §2 裁定 5）。
3. **一步、余一维、非微扰**：只需 `(I_λ)`（`φ^⊥` 上一步收缩），不需指数衰减；`CF428` 的一阶消去说明微扰拿不到它。

---

## §1 检索执行核验（AGENTS.md §1 四项）

| # | 工具 | 检索式 / 目标 | 状态 | 命中 |
|---|---|---|---|---|
1 | `read` | `docs/C2R-5-INPUT-SPEC.md`（129 行，全文） | OK | 三条特征逐字取得 |
2 | `web_search` | `Bauerschmidt Bodineau Dagallier log-Sobolev inequality stochastic localization phi4 arXiv` | OK | 相关 4/10 |
3 | `web_search` | `Fröhlich Simon Spencer infrared bounds phase transitions continuous symmetry breaking 1976 DOI` | OK | 相关 2/10（DOI 已得） |
4 | `web_search` | `Kotecky Preiss cluster expansion abstract polymer models 1986 DOI` | OK | 相关 2/10（DOI 已得） |
5 | `web_search` | `Helffer Sjostrand multiple wells semiclassical limit I 1984 DOI` | OK | 相关 2/10（DOI 已得） |
6 | `web_search` | `transfer matrix spectral gap lattice gauge theory rigorous 4D weak coupling` | OK | 相关 **0**/10（其余为 Zenodo 自发布） |
7 | `web_search` | `stochastic localization lattice Yang-Mills gauge theory log-Sobolev` | OK | 相关 **1**/10（Zenodo 自发布，见 §3.4） |
8 | `web_search` | `Dagallier "Stochastic dynamics and the Polchinski equation" introduction arXiv` | OK | 相关 1/10（arXiv:2307.07619） |
9 | `web_search` | `Bauerschmidt Dagallier "Log-Sobolev inequality for the phi^4_2 and phi^4_3 measures" arXiv 2202.02295` | OK | 相关 2/10 |
10 | `web_search` | `Polchinski equation lattice gauge theory Yang-Mills functional inequality` | OK | 相关 **0**/10（只回 Zenodo 自发布） |
11 | `web_fetch` | `arxiv.org/abs/2202.02295` | OK（HTTP 200） | 摘要全 + 期刊卷页/DOI |
12 | `web_fetch` | `arxiv.org/html/2202.02295v2` | OK（HTTP 200） | §1 + Theorem 1.1 全文；摘要逐字含 **"under the optimal assumption that their susceptibility is bounded"** |
13 | `pwsh` | `arxiv.org/e-print/2202.02295v2` 下载 + 解包 | OK（33,395 B） | `lsi_continuous_phi4.tex` **2,295 行**（§6 全部行号的来源） |
14 | `read` | `research/lit/_arxiv_2202.02295/lsi_continuous_phi4.tex` L221–800 | OK | §2 判据 + §4 Prop 4.1/4.2 逐字 |

**⇒ 定向检索的净结果**：**"4D 规范场的 Polchinski / stochastic-localization 判据" 0 条已发表命中**（检索式 7 与 10；工具 OK；命中 0）；**"转移矩阵谱隙的 4D 弱耦合定理" 0 条**（检索式 6；工具 OK；命中 0）。这两条按 AGENTS.md §1 记 **0 命中**，不写「不存在」。

---

## §2 候选类对表

| # | 类 | 代表文献（arXiv / DOI） | 读到哪层 | 一句话精确内容 | 对 §3 三条 | 判 |
|---|---|---|---|---|---|---|
**C1** | 反射正性 + 红外界 | Fröhlich–Simon–Spencer, *Infrared bounds, phase transitions and continuous symmetry breaking*, CMP **50** (1976) 79–95，**DOI 10.1007/BF01608557**；格点规范版 Brydges–Fröhlich–Seiler, Ann. Phys. **121** (1979) 227–284，**DOI 10.1016/0003-4916(79)90098-8** | 题录 + 标准内容转述；**正文未逐字核** | 红外界给的是两点函数**Fourier 域的下界**（用于连续对称破缺/Goldstone），即 `m` 的**上界**方向；配 RP 得到的是幂律行为。 | ①矩型？否 ②条件局部？否 ③一步？否 —— 但**方向相反**：它证「无隙」一侧 | **明确不符**（方向反） |
**C2** | 团簇 / 聚合物展开（格点规范） | Kotecký–Preiss, *Cluster expansion for abstract polymer models*, CMP **103** (1986) 491–498，**DOI 10.1007/BF01211762**；格点规范应用见 Osterwalder–Seiler 1978（**DOI 10.1016/0003-4916(78)90039-8**）与 Balaban I（**DOI 10.1007/BF01215223**） | 题录 + 摘要（KP）；OS/Balaban 见 `docs/REFS-C2C3B.md` 行 5/7 | 小活动度（小 `β`）下收敛的聚合物展开，给指数聚类；半径有限。4D SU(2) 的已发表半径是 SZZ 的 `β_SZZ<1/48`（Wilson `β_W<1/12`）。 | ①否 ②否 ③否 —— **窗口不对**（只小 `β`） | **明确不符**（窗口；`CF348` 已判结构性墙） |
**C3** | Dobrushin–Shlosman 混合 | Stroock–Zegarlinski, *The equivalence of the LSI and the Dobrushin–Shlosman mixing condition*, CMP **144** (1992) 303–323，**DOI 10.1007/BF02101094** | 题录 + 参考文献表；**正文未逐字核** | **LSI ⟺ DS 混合条件**（区域一致）。要证 LSI 就得假设等价物。 | ①否 ②**是**（区域条件，`CF413` 循环）③否 | **明确不符**（循环；即 `CF413` 的文献版） |
**C4** | **Polchinski 流 / stochastic localization 的 Γ₂ 判据** | Bauerschmidt–Dagallier, *Log-Sobolev inequality for the φ⁴₂ and φ⁴₃ measures*, **arXiv:2202.02295**；CPAM **77** (2024) 2579–2612，**DOI 10.1002/cpa.22173**；综述 Bauerschmidt–Bodineau–Dagallier, **arXiv:2307.07619** | **摘要 + 正文**（e-print 源码逐字，见 §6.1）；综述**题录级** | 「以 **Polchinski（重整化群）方程** 表述的 LSI **一般判据**」；主定理在 **susceptibility 有界的假设**下给 `γ ≥ γ̄`（对 `ε,L` 一致），而对 `φ⁴₂/φ⁴₃` 该假设由 §4 的 skeleton 不等式**证出**（假设—验证两层，见 §3.2）。证明另用 FKG + Perron–Frobenius + Ding–Song–Sun 关联不等式。 | ①**符合**（判据是流方程）②**符合**（不需条件 Poincaré）③**部分**（按尺度逐步、telescoping；但给的是**全局 LSI**，比 `(I_λ)` 强、且不是余一维） | **唯一有接口，当前不可适配**（`C2R-9` 独立判定；`AUDIT-C2-r33.md` §20 复核；见 §3.2/§3.5） |
**C5** | 路径空间 Bakry–Émery | 定向检索未命中 4D 规范版（检索式 7/10；工具 OK；命中 0） | — | 路径空间 LSI 的对象是**路径测度**，不是时间片测度；与转移矩阵隙之间没有已发表的桥。 | ①②难判 ③否 | **不可直接用**（对象不同） |
**C6** | 转移矩阵谱隙（作为独立输入） | ——（该对象就是本项目自己的 `T`；`CF430` §1） | — | 「转移矩阵有隙」就是 C-2 本身；把它当输入是重述。 | —— | **不是输入类**（重述） |
**C7** | Meyer / Helffer–Sjöstrand 型半经典/非局部判据 | Helffer–Sjöstrand, *Multiple wells in the semi-classical limit I*, Comm. PDE **9** (1984) 337–408，**DOI 10.1080/03605308408820335** | 题录；**正文未逐字核** | 半经典（`ℏ→0`）多井隧穿与谱分裂；需要小参数与非退化井结构。 | ①否 ②否 ③「一步」可对上（单步隧穿振幅），但**非微扰/全 β** 对不上；4D 规范无版本（0 命中） | **不可用**（无 gauge 版；只在 `β→∞` 端有意义，不 `L`-一致） |

---

## §3 唯一有接口的新类（**当前不可适配**）：Polchinski 流（C4）

### §3.1 为什么它同时过前两条

- **非矩型**：判据的载体是**Polchinski 方程**（测度随尺度的演化），不是 `∫E^{-p}dν` 的界；`CF430` 定理 4.2 的尖锐性例 `K(t)=\frac{6}{π²}(1+t)^{-2}` 满足全部矩约束但**不满足流判据**，故不被该反例杀死。
- **非条件局部**：判据是**对整个测度**的（流在尺度上的二阶量），不需要任何"给定其余变量"的条件 Poincaré。
- **形态**：证明结构是**按尺度逐步**的（telescoping：`Δ ≥ (Σ_k 1/ρ_k)^{-1}` 型），这是「一步」的天然载体；但它给的是**全局 LSI**，**不是** `(I_λ)` 的余一维形式 —— 所以是**更强**的形态，不是同一形态。

### §3.2 `χ` 的地位：**假设—验证两层**（更正旧文，也收窄外部误读）

**逐字事实（三层，全部有行号，源码 `research/lit/_arxiv_2202.02295/lsi_continuous_phi4.tex`）：**

1. **判据层（Theorem 2.1，tex L301–308）**：**不**假设 `χ_t` 有界；它把 `χ_t` 放进 `κ̇_t=1/t−χ_t/t²` 的定义，得 `1/γ ≤ ∫exp(−2∫κ̇)`。若 `χ_t` 增长过快，右边发散、判据成空话。
2. **主定理层（Theorem 1.1(i)，tex L148 起）**：**假设** `χ^{ε,L}(λ,μ) ≤ χ̄`（式 1.9），结论 `γ ≥ γ̄(λ,μ,χ̄)`，对 `ε,L` 一致。摘要逐字同：**「under the optimal assumption that their susceptibility is bounded」**。⇒ 在这个层面，`χ` 界是**假设**。
3. **落地层（§4，Prop 4.1 tex L764–778、Prop 4.2 tex L783–800）**：对 `φ⁴₂/φ⁴₃`，作者用 **skeleton 不等式**把 `χ_t`（**所有尺度 `t`**）估出来，即**验证**了第 2 层的假设。⇒ 对这个模型类，`χ` 界同时是**论文的输出**。

**⇒ 正确表述（两层都要写，不能只写一层）：**
- **不能说**「唯一实质假设是可替换的外部输入」——旧文「技术假设那一侧在本项目已经备好」是**误读，撤回**；
- **也不能只说**「它是输出之一」——原文两处逐字都是 `assumption`；对 `φ⁴₂/φ⁴₃` 是「被证出的假设」，不是「不需要假设」；
- **对新模型（含 4D SU(2)）**，要提供的正是**判据所需的 `χ_t`（所有尺度、质量形变族、`ε,L` 一致）界**；本项目的 `χ_L≤1` **不是**它（见 §3.5）。

**⇒ 接口判定不变**：C4 = **唯一有接口、当前不可适配**（`docs/C2R-9-POLCHINSKI-SCOPING.md` 独立判定；`docs/AUDIT-C2-r33.md` §20 复核）。

### §3.3 缺什么（精确写法）

- 已发表：`d=2,3` 的 `φ⁴`（超可重整），**不是** `d=4`，**不是**规范场。
- 4D 规范版：定向检索 **0 条已发表**（§1 检索式 7/10）。
- 要转写，至少要：把 Polchinski 流换成**规范协变**的流（或投影到规范不变子空间）、把 `φ⁴` 的 skeleton 界换成 `K` 的 Peter–Weyl 正性（`CF393`），并核 `CF428` 的一阶消去在流语言下的对应物（否则仍是微扰）。

### §3.4 自发布尝试（登记，不采信）

- D. Spiecker, *4D Pure Yang–Mills on the Gauge-Invariant OS Net*，Zenodo 17063684（2025-09），含「A gauge-invariant Polchinski flow on SU(N)」附录。**自发布、未评审、我们未核**；只登记「已有人在同一类上动手」，**不得作为输入**。

### §3.5 防重入：`χ_L ≤ 1` **不能**当判据的 `χ` 界

- **恒等**：`χ_L = Σ_t K(t) = ∫E^{−1}dν`（`CF430` §1–§2；`K(t)=Σ_n w_n λ_n^t`、`λ_n=e^{−E_n}`）。所以 `χ_L≤1` **就是** `p=1` 矩界本身。
- **判据要的是更强的东西**：所有尺度 `t` 的 `χ_t`（质量形变 `ν+1/t` 的族）。方向是「判据的 `χ_t` 界 ⇒ `χ_L≤1`」，**反向不成立** ⇒ 两者是**蕴含**，不是等价。
- **「`χ≤1` ⇒ 隙」是假命题**：`CF430` 定理 4.2 的尖锐性例 `K(t)=6/π²(1+t)^{−2}` 满足 `Σ_tK(t)=1`（**取等**）却无隙。⇒ 一旦把判据退化成「`χ_L≤1` ⇒ 隙」，就落进矩型排除类。
- **三条重入**（与 §6.5 一致）：去掉「流」只用物理 Hessian ⇒ `CF415` 的 BE（`β<1/12`）；只用 `χ` ⇒ 矩型；升成区域版 ⇒ `CF413`。

---

## §4 与项目已排除类的对表（防重新引入）

| 本项目已排除 | 文献里的同一物 | 本文件里的行 |
|---|---|---|
`CF430` 定理 4.2（矩型） | 任何 `∫E^{-p}dν` 及其推论 | 不进表（C4 的 §3.2 已标出这条路线的坑） |
`CF430` §5（单点条件 Poincaré） | 单点/单链条件 LSI | C1 的"条件局部"一列；C4 明确不用 |
`CF413`（区域条件 Poincaré 循环） | Dobrushin–Shlosman 混合 | **C3**（文献版等价） |
`CF425`（Chebyshev/FKG） | 单调耦合 | 不进表（不在候选类里） |
`CF418`（Holley–Stroock） | 扰动拼接 | 不进表（不在候选类里） |
`CF402` 的 `e^{24β}` | 小 `β` 窗 | C2（同族） |

---

## §5 未覆盖 / 待核

| 项 | 内容 | 状态 |
|---|---|---|
1 | 路径空间 Bakry–Émery 的精确定理与它是否蕴含谱隙 | **未核**（未定位到具体定理号；0 命中 gauge 版） |
2 | Meyer 判据的具体所指（是 LSI⇔超压缩，还是谱计数） | **未核**（检索式未命中具体定理号） |
3 | Bauerschmidt–Bodineau–Dagallier 判据的精确假设 | **已补**（见 §6.1–§6.3；arXiv:2202.02295v2 **正文源码**，逐条行号）；综述 Probab. Surveys 21 (2024) 200–290 本身未逐字核 |
4 | Polchinski 判据在**规范理论**上是否有任何已发表版本 | **已补**（见 §6.4）：严格分析 **0 命中**；物理 ERG 有形式构造（Rosten，会议报告，未逐字核）；自发布 1 条（不采信） |

**依赖声明**：本文件不产生 `[T]`；`(I_λ)` 仍 `[U]`，C-2 仍 `[U]`。C4 是**候选类**，不是可用输入；用它之前必须先在 `C2R-5` §3 的判据下写成显式规格，并过 `CF430` 定理 4.2 的尖锐性例。

---

## §6 ★ 精确接口规格（本轮新增；不宣称 `[T]`）

### §6.1 定理原文（逐字）

> 读层级：**正文**。来源是 arXiv:2202.02295**v2 的 e-print 源码** `lsi_continuous_phi4.tex`，下文行号即该文件行号；期刊版 CPAM **77** (2024) 2579–2612 的页码**未核**。源码已存 `research/lit/_arxiv_2202.02295/`。

**(a) 判据（Theorem 2.1，tex L301–308）**：设 `Λ` 有限、`A=(A_{x,y})` 对称**正定**且**非对角元 ≤ 0**，`g>0`、`ν∈R`，测度
`μ ∝ exp[−(φ,Aφ)/2 − Σ_x(¼gφ_x⁴ + ½νφ_x²) + (h,φ)]dφ`。
令 `S_t(x,y)=⟨φ_xφ_y⟩`（在质量 `ν+1/t` 的测度下）、`χ_t=max_x Σ_y S_t(x,y)`、`κ̇_t := 1/t − χ_t/t²`。则

$$\frac1\gamma\ \le\ \int_0^\infty \exp\Big[-2\int_0^t \dot\kappa_s\,ds\Big]\,dt .$$

**(b) 它依赖的一般判据（Prop 2.4，标注为文献 `[MR4303014]` 的 Theorem 2.5；tex L345–360）**：`γ` 满足
`1/γ ≤ ∫_0^∞ exp[−2∫_0^t ℓ̇_s ds] dt`，只要 `ℓ̇_t` 是任意实数，使得**逐 φ**：

$$\dot C_t\,\mathrm{Hess}\,V_t(\varphi)\,\dot C_t-\tfrac12\ddot C_t\ \succeq\ \dot\ell_t\,\dot C_t .$$

其中 `V_t(φ) := −log E_{C_t}[e^{−V_0(φ+·)}]`（满足 Polchinski 方程，tex L337–339），`C_t=(A+1/t)^{−1}`。

**(c) 连续极限特化（Theorem 2.2，tex L543–556）**：取 `Λ=Λ_{ε,L}`、`A=ε^d(−Δ^ε+m²)`、`g=ε^dλ`、`ν=ε^d(μ−m²+a^ε(λ,m²))`（tex L510–515），同一界成立；**`d=2` 或 `3`**（§1 开头）。

**(d) 主定理（Theorem 1.1，tex L148 起）**：`d=2,3`、`ε>0`、`L` 为 `ε` 的倍数。
(i) 若 `χ^{ε,L}(λ,μ) := ε^d Σ_x ⟨φ_0φ_x⟩ ≤ χ̄ < ∞`（式 1.9），则 `γ^{ε,L}(λ,μ) ≥ γ̄(λ,μ,χ̄)>0`，**对 `ε` 与 `L` 一致**（式 1.10）。
(ii) 特定 `(λ,μ)` 区域 `C^{−1}μ ≤ γ ≤ Cμ`（式 1.11）。
**最优性**：`γ ≤ 1/χ`（式 1.12）⇒ 在该模型类里 **LSI ⟺ susceptibility 有界**。
**结论形态**：给的是**全局 LSI 常数 `γ`**，不是谱隙；谱隙是推论（原文：「the spectral gap is bounded below by the log-Sobolev constant」）。

### §6.2 证明结构（四步，标出 `χ` 进入哪一步）

1. **Hessian 恒等式**：`Hess V_t(φ) = C_t^{−1} − C_t^{−1}Σ_t(φ)C_t^{−1}`，其中 `Σ_t(φ)=(⟨ζ_x;ζ_y⟩)_{x,y}` 是协方差矩阵（tex L374–383）。
2. **逐元非负 + Perron–Frobenius**：`Σ_t(φ)` 的矩阵元 `≥0`（**FKG**，tex L442–443）⇒ 谱半径是本征值、可取**非负**本征向量 `Y_0`（L444–445）。
3. **关联不等式**：Ding–Song–Sun（Ising，外部场 0 时截断两点函数点态最大；经 Griffiths–Simon 延拓到 φ⁴，tex L395–413）⇒ `sup_{‖Y‖=1} Y^TΣ_t(φ)Y ≤ ‖Σ_t(0)‖ ≤ max_x Σ_y Σ_t(0)_{x,y} = χ_t`（L446–463）。
4. **合流**：`Hess V_t ⪰ C_t^{−1} − χ_tC_t^{−2}`（L466–470）⇒ 取 `ℓ̇_t=κ̇_t` 满足 §6.1(b)（L472–494）⇒ 定理。

**⇒ `χ` 进入第 3–4 步：用 `χ_t` 给 Hessian 的负部一个标量上界。** 但结论**不是**「χ 有界 ⇒ 隙」，而是「**流上的 Hessian 控制 + χ** ⇒ LSI」——这个区别是接口的全部要害。

### §6.3 全部假设（接口必须逐条对）

| # | 假设 | 出处 | 4D SU(2) Wilson 的对应物 |
|---|---|---|---|
H1 | `Λ` 有限 | L243 | **有**（有限环面） |
H2 | `A` **正定** | L302 | **无**：规范 Hessian 不定（`CF421` 的 `H=H^++H^-`；负部 `−6β#{q_P<0}`） |
H3 | `A` **非对角元 ≤ 0**（铁磁 / Griffiths–Simon 类） | L303 | **无**：Wilson 作用量无此符号结构；`SU(2)` 无乘积序（`CF425` `[T]`） |
H4 | `g>0`、`ν∈R`（φ⁴ 势） | L244 | **无**：作用量是 Wilson plaquette，`V_0` 需整体重写 |
H5 | `χ_t ≤ χ̄`，**所有尺度 `t`**，且 `ε,L` 一致 | 式 1.9 | **只有物理尺度**：`χ_L≤1` 是 `[T]`；没有带质量 `1/t` 的形变族。原文把它列为 Thm 1.1(i) 的**假设**，对 φ⁴ 由 §4 证出（见 §3.2） |
H6 | `d=2,3` | §1 | **d=4**：超可重整失效，判据未覆盖 |

### §6.4 gauge 版本检索（AGENTS.md §1 四项）

| # | 检索式 | 工具/状态 | 命中 | 判 |
|---|---|---|---|---|
G1 | `"gauge-covariant Polchinski flow" OR "gauge invariant Polchinski" flow equation` | web_search / OK | 严格分析 **0**/10；物理 ERG 1 条（会议报告） | 形式构造有，严格判据无 |
G2 | `Polchinski equation lattice gauge theory Yang-Mills functional inequality` | web_search / OK | **0**/10 | 0 |
G3 | `stochastic localization lattice Yang-Mills gauge theory log-Sobolev` | web_search / OK | **0**/10（仅 Zenodo 自发布） | 0 |
G4 | `Bauerschmidt Dagallier Ising log-Sobolev arXiv 2202.02301 follow-up gauge` | web_search / OK | 作者后续 1 条（Ising），gauge **0** | 0 |

- **物理侧**：从 Polchinski 方程出发的 gauge-invariant ERG 构造存在（Rosten, *The Gauge Invariant ERG*, QUARKS-2004 会议报告；**未逐字核**）；**不含 LSI/谱隙定理**。
- **作者后续**：Bauerschmidt–Dagallier, *LSI for near critical Ising models*, arXiv:2202.02301；综述 Bauerschmidt–Bodineau–Dagallier, **Probab. Surveys 21 (2024) 200–290**, arXiv:2307.07619。**均无 gauge 版**。
- **自发布**：Spiecker, Zenodo 17063684（附录含 gauge-invariant Polchinski flow）——**不采信**。

### §6.5 接口规格：在 4D SU(2) Wilson 上要证什么

**要证的一条（转写）**：

> 存在**规范协变**的协方差分解 `(C_t)` 与相应的 `V_t`，使对每个 `t`、在**规范固定后的横向子空间**上逐场成立
> `Ċ_t Hess V_t Ċ_t − ½C̈_t ⪰ ℓ̇_t Ċ_t`，且 `∫_0^∞ exp[−2∫_0^t ℓ̇_s ds] dt < ∞`。

- **`χ_L ≤ 1` 能顶哪一步**：顶第 3 步里「谱半径 ≤ 行和 ≤ `χ`」这一格。`CF430` §2 的 `‖Γ^{(12)}‖ ≤ χ_L ≤ 1` 正是同一形态的行和界，顶的是**物理尺度**的 `χ_t`。
- **`χ_L ≤ 1` 顶不了哪一步**：判据要**所有尺度 `t`** 的 `χ_t`（质量形变 `ν+1/t` 下的 susceptibility）。本项目没有这个族 ⇒ 这一步是新的 `[U]`，不是 `χ_L≤1` 的推论。
- **没有对应物的三步**（必须另造）：
  (i) **FKG / 逐元非负**：`SU(2)` Wilson 无乘积序（`CF425` `[T]`）⇒ Perron–Frobenius 步**直接死**。这是最硬的一处。
  (ii) **Ding–Song–Sun 关联不等式**：Ising/铁磁专属；gauge 无版。
  (iii) **`A` 正定 + 非对角 ≤0**：规范 Hessian 不定（`CF414`/`CF421`）⇒ 假设不成立，必须换成「规范固定后的 Hessian + 负模受控」。
- **重入检查**：
  - 去掉「流」、只用物理 Hessian ⇒ 就是 `CF415` 的 BE（`β<1/12`）⇒ **重入**；
  - 只用 `χ_L≤1` ⇒ 矩型（`CF430` 定理 4.2 尖锐性例）⇒ **重入**；
  - 升成区域版 ⇒ `CF413` ⇒ **重入**。
  ⇒ 只有「**流 + 非铁磁的 Hessian 控制**」这一件是新的；三者缺一即重入。

### §6.6 判

**接口存在、当前不可适配。** 最小待证清单（三条，全 `[U]`）：
1. 规范协变流 `(C_t,V_t)` 及其 Hessian 下界（替代 §6.2 第 1 步）；
2. 不用 FKG 的「谱半径 ↔ `χ_t`」步骤（替代第 2–3 步）；
3. 所有尺度的 `χ_t` 界（补 `χ_L≤1` 之外的形变族）。

**依赖声明**：本节只给规格，不产生 `[T]`；C-2 仍 `[U]`。`χ_L≤1` 的引用以 `docs/THEOREM-machine-closed.md` 与 `CF426` §1 为准。
