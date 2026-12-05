# 📇 索引：这份语料怎么读（唯一入口）

> **本文件是 814 个 `docs/*.md`（4.2 MB / 55,697 行）的唯一入口。**
> 机器扫描表：`docs/INDEX-ALL-DOCS.tsv`（814 行）、`docs/INDEX-BY-GOAL.txt`（按 goal 分组）。
> **⚠️ 规则：任何新轮次开始前，先读本文件 §1–§4；不要直接 `ls docs/`。**

---

## §0 为什么需要这个文件（实测问题）

| 问题 | 数 |
|---|---|
**文件总数** | **814 个 `.md`，55,697 行，4.2 MB** |
**无 `goal-*` 标记** | **621 个（76%）⇒ 无法归属** |
**含「撤回/RETRACT」** | **145 个** |
**含「更正/CORRECTION」** | **174 个** |
**`ROUND*.md`** | **486 个** |
**`ROUND` 编号跨 session 冲突** | **是（例：`ROUND343` 有两个不同文件）** |

**⇒ 语料已到「不可按文件名导航」的规模。本文件给出**唯一权威路径**。**

---

## §1 当前真相（三行，无需读别的）

$$\boxed{\ \textbf{Clay}(G)\ \Longleftarrow\ \underbrace{(H\text{-UV})}_{\text{UV},\ [U]}\ \wedge\ \underbrace{(I3f)}_{\text{IR},\ [U]}\qquad\forall G\ }$$

- **(H-UV)**: `sup_a|c_art(a)| < ∞`（等价：`(H-rot)` 的非微扰部分）
- **(I3f)**: `m_lattice/√σ_lattice → C'(G) ∈ (0,∞)`
- **九步装配全 `[T]`；两输入皆 `[U]`。Clay 未证。**
- **柱 1（UV 多尺度涂抹 RG，域 `[\beta_0, \infty) \to \beta_0`，第 430 轮）：已证 `[T]`**（`docs/PILLAR1-MASTER-PROOF.md` + `docs/PILLAR1-PART1-PROPAGATORS.md` + `docs/PILLAR1-PART2-MINIMIZER-AND-BETAFUNC.md`）：全局实解析归一软涂抹核 `T_{b,\alpha,\beta}` + 精确半群 `B_{b_1}^{\rm avg}\circ B_{b_2}^{\rm avg}=B_{b_1 b_2}^{\rm avg}` 与全 `k\ge 1` 一致谱等价 + 粗规范协变无约束涨落算子 `\mathcal H_\alpha^{\rm int}` 与内部 Dirichlet 鬼算子 `-\Delta_{\rm bg}^{\rm Dir}` 的 `L`-一致正谱隙 + Combes–Thomas 指数局域衰减 + 弯曲小场背景极小元 `U_{\rm bg}(V)` 与 `b^{-2}` 曲率收缩 + `H_4` 维数-4 边际算符 1 维唯一性 + 4 行 Landau 热核 1-圈 `-8b_0\ln b` 与 2-圈方案不变性 + BKAR 森林展开与自洽 Kotecký–Preiss 聚合物收敛（零外部黑箱 `ext-CE3`）+ 维数-6 无关算符 `b^{-2}` 压缩 + 大场 Peierls `R`-操作再指数化 + 2-圈离散轨迹停时标度 `c_- e^{\gamma^*\beta}\beta^{-51/121} \le b^{K(\beta)} \le c_+ e^{\gamma^*\beta}\beta^{-51/121}` + UV 自由能稳定性 + 柱 1 `\to` 柱 2 轨迹质量隙交接定理；全套 **7 份 Lean 4 模块**（`lean/Pillar1/*.lean`，`lean/check-pillar1.ps1`）零 `sorry`、仅标准公理 `[propext, Classical.choice, Quot.sound]` 认证，**5 套 Python `mem_guard` 脚本**（`research/pillar1/p1_step*.py`）全通过，`TOOL-FAIL=0`。
- **C-3b（4D 纯 `SU(2)` 连续极限 `a\to 0`，第 431 轮）：C-3b 自身全部核心构件已证 `[T]`**（`docs/C3B-MASTER-PROOF.md` + `docs/C3B-PROOF-PART1-GD1-UM.md` + `docs/C3B-PROOF-PART2-CONTINUUM-I8-O4.md`，无条件依赖柱 1 `[T]` + C-1 `[T]` + C-3a `[T]`，物理质量隙下界 `m_{\rm phys}^{\rm cont}\ge c_2>0` 按显式轨迹接口 `I1` 承接 C-2 = 柱 1 `[T]` + 柱 2）：单步全振幅 `SU(2)` 测地块控（消灭中场区 `(MF)`）+ 二进 Littlewood–Paley `H^{-1}` 源金字塔 + 落点紧致 Hoeffding 导出全局 `(GD_1)` 与全阶 `H^{-1-\epsilon}_{\rm loc}` 一致矩界 `(UM-ii)`（彻底消除 `ext-UV` 与 `ext-CE3`）；沿规定次序 `\lim_{a\to 0}\circ\lim_{L\to\infty}` 构造规范固定势 `\Phi` 与物理涂抹规范不变代数 `\mathcal A^{\rm GI}` 的共同子列极限，严格继承 `OS0`/`OS2`、规范无关性 `I8-e`、两物识别 `I8-d`，并由 `H_4` 维数-4 唯一性 + 维数-6 `b^{-2}` 收缩 + 双尺度对比证出完整 `O(4)` 连续旋转不变性恢复 `(H-rot)` / `C-4b`（闭合 `FORK3-R66`）；以裸格点 `b^K`-立方块棋盘格（C-1）+ 柱 1 全局 Peierls 得 `L_c`-一致局部大场超指数抑制，配尺度 `K-r_0` 空间偶极子试验态 `D^{(k_1)}`（`B^{-8}` 背景压制 vs 严格正 2-胶子信号，全过 `(F1)` 2D YM / `(F2)` toron 与四模型酸测）无条件证出物理非平凡性上界 `(NT)`（`m_{\rm phys}^{\rm cont}\le C_{\rm NT}<\infty`）与 `0^{++}` 谱权下界 `(SW)`（轨迹形 `F5`）；全套 **4 份 Lean 4 模块**（`lean/C3B/*.lean`，`lean/check-c3b.ps1`，19 条定理）零 `sorry`、零 warning、仅标准公理 `[propext, Classical.choice, Quot.sound]` 认证，**3 套 Python `mem_guard` 脚本**（`research/c3b/c3b_step*.py`，`peak\le 88\text{ MB}`）全通过，`TOOL-FAIL=0`。
- **C-2 的交付形态（第 80 轮口径）：轨迹形** `∀β ∃m(β)>0 ∃L₀(β) ∀L≥L₀(β): ν_L([0,m(β)])=0`；强形「`∃m>0`（与 `β` 无关）`∀β∀L`」**为假**（`CF128` 字面形式假 + 体积墙 `K(β)≤⌊log_bL⌋`）。无条件 `[T]` 窗已进一步推入柱 2 中窗至 **`β ≤ 0.6200`**（`L₀(β)=3`，`docs/C2ATTACK-60.md` 定理 1.1–1.3 + `docs/C2ATTACK-59.md` 定理 1.1–1.4 + `docs/C2ATTACK-58.md` 定理 1.1–1.2、2.1、2.5，**精确 1D `R(κ)`-管坍缩 + `s_C(θ)`-线性化精确 4D `O(δ²)` Peter–Weyl Gram + 无支割线有理 `N=2` `s`-平移 + 整函数 `x_lo` + 零-`φ`-势坐标架 + 无中心化 `D_sub` + 双网格零启发式复 Bernstein 椭圆误差零离散误差认证（224,933 连续 4D 叶盒）**，为原 `CF407` `1/9` 的 **`5.580×`**、SZZ `1/48` 的 **`29.76×`**，逼近单 plaquette 阻挫物理极限 `0.654` 达 `94.8%`，统一显式下界 `m_0 ≥ 2.62×10^{-6}`；且**零规范固定全 `O(4)` 版**达 **`β ≤ 0.6000`**（`L₀(β)=3`，`5.400×` `CF407`、`28.80×` SZZ、`3.118×` `C2ATTACK-53`，统一 `m_0 ≥ 3.06×10^{-6}`，`docs/C2ATTACK-60.md` 表 1A）；另界定单 plaquette 阻挫外场真实天花板（全 `O(4) ≈ 0.648`、时间规范 `≈ 0.654`）并证出 **3D 单位立方体 `C_3` 全 `O(4)` Knabe `γ(H^{full}) ≥ 3γ_{C_3} − 2`** 与凸顶点星块 `B_k` 组合律（`docs/C2ATTACK-60.md` §2，继 `C2ATTACK-59.md` §2 `Q_k`/`cyl8`/`S(v₀)`）；另 `β < 2/7 ≈ 0.285714` 对 `L₀(β)=2` 成立，`docs/C2ATTACK-57.md` 定理 1.2(1)）；**剩余缺口仅剩柱 2 紧致中窗 `(0.6200, \beta_0]`**（对柱 1 落点测度 `\mu_{K(\beta)}` 的 `L_c`-一致指数聚类仍为 `[U]`）。**把轨迹形写成强形 = 造假。** 详见 `docs/ASSEMBLY-SIX-RING.md` §6。

---

## §2 按主题的**权威文件**表

### 2.1 链与框架（读这三份就够）

| 主题 | **权威文件** | 状态 |
|---|---|---|
两输入条件定理、九步装配 | **`FORK2-CLEAN-STATE.md`**（分叉2 第 67 轮） | `[T]` |
链的整合、三缺口独立性 | `INTEGRATED-CHAIN-THREE-GAPS.md` | `[T]` |
隙⟺聚类的严格归约（定理 A + B′） | **`NOTE-gap-clustering-reduction.md`** | `[T]` |
分叉2 全量技术总结 | `FORK2-FINAL-TECHNICAL-SUMMARY.md`（53 轮） | 参考 |

### 2.2 GAP-1（UV，分叉3）

| 内容 | **权威文件** |
|---|---|
**`C_∞ = 1/4 − 1/π²` 完整证明** | **`PROOF-C-INFINITY-EXACT.md`**（分叉2 第 89 轮）**★ 另见 `FORK3-R45-THEOREM-COMPLETE.md`（独立第二证明）** |
GAP-1 分解（定理 A/B + `(H-UV)`） | `FORK3-CONSOLIDATED-STATE.md` |
UV 交付物 | `FORK3-DELIVERABLE-UV-COMPACTNESS.md` |

### 2.3 GAP-2（IR，分叉4）

| 内容 | **权威文件** |
|---|---|
**(I3f) 的 14 条 `[T]` 引理 + 六等价形式** | **`FORK4-R19-FINAL-CONSOLIDATED-STATE.md`** |
最小引理清单 | `FORK4-R14-MINIMAL-LEMMA-LIST.md` |
`C_∞` 与 `(I3f)` 无关的裁定 | `FORK4-R44-ALIGN-WITH-CINF.md` |

### 2.4 `G`-推广（任意紧单群，主对话）

| 内容 | **权威文件** |
|---|---|
**`W_max(jm)` / `V_G` 顶部谱权威表（`eigsh`）** | **`ROUND343-AUTHORITATIVE-VG-TOP-TABLE.md`** |
Bogomolny/`ρ(G)` 与 `c_d(G)` 推广 | `ROUND345-GENERALIZATION-Bogomolny.md` |
`E₈` 唯一性 + 链的群均匀性 | `ROUND346-GENERALIZATION-E8-UNIQUE.md` |
`b₁/(2b₀²)=51/121` + 9 环节审计 | `ROUND347-GENERALIZATION-AUDIT-BETA-AND-E8-CORRECTION.md` |
`(H2)` 推广 `s_n=n²−1` + 收口 | `ROUND348-GENERALIZATION-CLOSURE.md` |

### 2.5 分叉1（**已封存**）

| 内容 | **权威文件** |
|---|---|
**封存的修正后答案** | **`FORK1-CORRECTED-ARCHIVE-v1.md`** ⛔ 不得编辑 |
检查报告（4 处问题） | `CHECK-FORK1-WORK.md` |

**⚠️ 引用分叉1 时：只引 `FORK1-CORRECTED-ARCHIVE-v1.md` §1 的 `[T]` 部分；其 `ROUND339`–`ROUND361` 的 `m_phys` 方向结论**一律不得引用**。**

### 2.6 数值/工具层

| 内容 | 文件 |
|---|---|
`S₄`-降维工具（`striv`/`dump`） | `tools/ymstriv/README.md` |
导出/`eigsh` 脚本 | `research/unconditional/w7/_eigsh_fromdump.py`、`_eigsh_big.py`、`_degcheck.py` |

---

## §3 ⚠️ 撤回台账（**必读**——这些结论已死，不得引用）

| # | 已撤回的结论 | 撤回依据 | 日期 |
|---|---|---|---|
`1$` | `jm=1$` 精确式 `ma=(9/8)\beta_s-\ln u$` | `ROUND326-CORRECTION-jm1-formula.md`、`ROUND327`（结构上不可能：`K=t_1$` 被 `\Sigma m=0$` 禁） | 11-28 |
`2$` | `V_G$` 顶部简并度 `d=1$` | `ROUND343-AUTHORITATIVE-VG-TOP-TABLE.md`（`eigsh$`：实为 `d=2$`） | 11-28 |
`3$` | `\lambda_1 = 4.795870 / 5.018744 / \ldots$` | 同上（正确：`4.8000000000 / 5.0311184047 / \ldots$`） | 11-28 |
`4$` | `ROUND324$` 的 gap「欠收敛、应为 `0.6$`」 | `ROUND341-SELF-CORRECTION-lambda1.md`（`ROUND324$` 的 `\approx0.06$` 本来是对的） | 11-28 |
`5$` | 「`E_8$` 存在非 RG 的 `(I3f)$` 候选路线」 | `ROUND347`（那是**过滤器**失效，不是物理新路） | 11-28 |
`6$` | 「`c_{\rm req}\notin\mathcal C$」字面命题 | `ROUND345`（见证 `n=3,k=11h^\vee$`）；真实障碍是 `\rho<1$` | 11-28 |
`7$` | `b_1/(2b_0^2) = 4.485$` | 正确 `51/121 = 0.4214876033$`（`ROUND347$` 精确算） | 11-28 |
`8$` | `c_{\rm art}^{(0)} = +1$` | `FORK3-R22$`（正确 `-1/12$`） | 11-28 |
`9$` | 分叉1 的 `m_{\rm phys}\to0$` **与** `m_{\rm phys}\to\infty$` | `FORK1-CORRECTED-ARCHIVE-v1.md`（**两条都不成立**，方向 `[U]$`） | 11-28 |
`10$` | `FORK3-R40$`「完整 `[T]$」 | `FORK3-R43$` 撤回，`FORK3-R45$` 重新闭合（`\arcsin$` 凸性） | 11-28 |
`11$` | 「MK 能关 GAP-2」 | `ROUND340-RemainingChannel-ExactForm.md`（MK 保持 `V$` ⇒ `\Delta$` 不变） | 11-28 |
`12$` | 「20+ 轮以来的各向同性数据 = 连续极限证据」 | `ROUND341-CORRECTION-CONTINUUM-TRAJECTORY.md`（正确连续轨迹**不是**各向同性线） | 11-28 |

`13$` | **`\lambda_2(T)\le1-c$**（常数 `c$`）| `FORK4-R114`：与 `m=\Theta(a)\to0$` 矛盾（**D2**）；正确形式 `\lambda_2\le1-c\,a$` | 11-28 |
`14$` | 尺度/动量分解 `T-P_\Omega=\sum_jR_j$` | `FORK4-R128`：二进壳是正交投影 ⇒ `\|\sum_jR_j\|=\|R_0\|=\lambda_2$` **恒等**，无中间步骤 | 11-28 |
`15$` | `\partial_{\beta_t}m=2(\langle C\rangle_1-\langle C\rangle_2)$` | `FORK4-R154`：`\partial_{\beta_t}K$` 是 **Hadamard 积**（数值 `3.8e-5` vs `6.8e5`）⇒ 无此恒等式 | 11-28 |
`16$` | `\partial_{\beta_s}m=2(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)$`（符号）| `FORK4-R154`：数值符号相反 | 11-28 |
`17$` | `m=-\ln t_{1/2}+2\int_0^\beta(\ldots)$` 积分表示 | `FORK4-R154`：依赖 #16 | 11-28 |
`18$` | 局域 SoS 是独立工具 | `FORK4-R132`：`\beta_t=0$` 的 telescoping 常数平凡；一般情形**与谱隙等价** | 11-28 |
`19$` | `\beta_s\to\infty$` 时 `m\to-\ln t_{1/2}$` | `FORK4-R135`：可精确对角化的 `2\times2$` `Z_2$` 模型否证（差 `0.42/0.26/0.037$`）| 11-28 |
`20$` | `m_\infty\propto\beta_t/L^2$`（SU(2) 软模）| `FORK4-R159`：**归一化错误**；正确 `\propto L^{d-2}$` | 11-28 |
`21$` | 「`m_\infty$` 必须 `L$`-依赖（否则违反 D2）」| `FORK4-R155`：D2 针对 `\beta\to\infty$`，`m_\infty(\beta)\to0$` 已相容 | 11-28 |
`22$` | 「体积墙」（R139）| `FORK4-R141`：`L_x=2$` 序列陡降主要是**长宽比**伪影 | 11-28 |
`23$` | 「指数随 `L$` 增长」| `FORK4-R148`：速率 `7.50/8.55/8.31/10.82$` **非单调** | 11-28 |
`24$` | `\kappa=4d$`（一切归到瓶颈指数）| `FORK4-R162`：`\Phi$` 是 `\pi$`-加权且为 `O(1)$`；此前 `e^{-8.5\beta}$` 是 `P(l,m)$` 漏 `1/\pi(l)$` 的 **bug** | 11-28 |
`25$` | Cheeger 给 `(I3f)$` 的下界 | `FORK4-R163`：扫描只给**上界**；下界需精确最小割（NP-hard）| 11-28 |
`26$` | 「16 vs 2.69 是障碍」（指数比 5.94）| `FORK4-R160`：**范畴错误** —— `4d$` 是格点能量、`2.69$` 是单圈 RGE 系数 | 11-28 |
`27$` | 分数化指数 | `FORK4-R161`：`K$` 严格正 ⇒ `\log K^p/p$` **递增**（`4.20\to6.68$`）⇒ 超可加 | 11-28 |
`28$` | `m_\infty\propto\beta_t/L^2$` 的 SU(2) 版本 | `FORK4-R159`（同 #20）| 11-28 |
`29$` | 单位点 WHT 模可作主导模 | `FORK4-R149`：奇偶选择定则 ⇒ 奇权系数**精确为 0** | 11-28 |
`30$` | `K\|_{\rm flat}$` 在 `Z_2$` 上是 `(Z_2)^V$` 卷积 | `FORK4-R146`：拓扑 `2$` 使它是 `2^{V+1}$` 维上的更大算子 | 11-28 |
`31$` | 「`m_\infty$` 是 SU(2) 的 `L$`-一致下界」| `FORK4-R156`：依赖未验证的 holonomy-模空间识别；降级 `[C]$` | 11-28 |
`32$` | **逐点 `\chi_L\le1`（即 `\|\Gamma_L\|_{2\to2}=\chi_L\le1`）的 `[T]` 级** | `docs/AUDIT-FOURINPUT-398.md` §9；直接原因见 `docs/C2CHI-406-CHI-MIXING-AND-ALPHA.md`——`\int_0^\infty\chi_L\,d\beta=1` 的恒等式对象是 `\sum_BM_{A_0B}`，`\chi_L` 本身只有 `\int\chi_L\,d\beta<1`；逐点 `\chi_L\le1` 只是 `[C]/[U]`（`WORK-B-sumrule-monotonicity.md` 第 386 轮已登记同一障碍）。**替代表述**：`[T]` 只在**积分版**成立；`THEOREM-machine-closed.md` 的 `\|\Gamma_L\|\le1`、`CF430` §3 的全 `\beta` 衰减包（`K(t)\le1/(t+1)`、`\sum K\le1`、`\sum_{E\le\varepsilon}w_n\le\varepsilon`）一律降为条件版，引用时必须带「条件于 `\chi_L\le1`」。**C-2 环本身不依赖此逐点界**（`CF430` 定理 4.1 的等价形式只需 `K(0)<\infty`）| 11-29 |

`33$` | **`C2BLK-2` 的 `(E2)\Rightarrow(stability)`（§1）连同 §1.3 的 `m_L(S_K)\ge c_0/2` 整段** | `docs/C2BLK-3-ABSOLUTE.md` §0/§6（登记取代）；前提 `(E2)` 对乘积块化为假（`docs/C2E2-6-E2-FALSE-FOR-PRODUCT.md` §1；`c_b=0`，`docs/NTA-14-M2C-STRONG-COUPLING-NOGO.md` §4.1）。**替代**：`\|S_b\|_{\rm loc}\le12\beta`、`\|R\|_{\rm loc}\le12\beta+12|\pi(S_b)|`、窗 `\beta\le10^{-4}` 下 `c(S_b)\le1.08014\times10^{-2}`、`m_L(S_b)\ge0.989199c_0`（`\forall L`）——常数**不是** `c_0/2` | 11-30 |
`34$` | **「`(DEC)` 是 C-2 的极小/唯一非微扰缺口」（`\exists c>0\,\exists\beta_0\,\forall\beta\ge\beta_0: f(\beta)\le\beta-c`）** | `docs/C3B-FLOW-2-MINIMAL-DESCENT-INPUT.md` §2 推论 2.3：`(DEC)` **严格过强**（反例 `f(\beta)=\beta-1/\beta`：无不动点、`f<\beta`，但 `\beta-f\to0`，无与 `\beta` 无关的 `c>0`）；正确靶 = `(NC)`：`f(\beta)\ne\beta\ \forall\beta\ge1/9`；`(M2b)` 在 `[β_*,1/9)` 已 `[T]`（定理 5.1 模 `(C)`） | 11-30 |
`35$` | **`C2BLK-3` 的窗 `β≤10^{-4}`（`(stability)` 绝对形）** | `docs/C2BLK-4-WIDE-WINDOW.md` §1–§3（`[T]`，无附加证书）：取 `\beta_*=0`（`S=0\cdot S_W+S`，vMF 比较项为 0）⇒ 引理 A′ `c(S)\le9\|S\|_{\rm loc}`；乘积核引理 B `\|S_b\|_{\rm loc}\le12\beta`（任意 `b,L`）⇒ `c(S_b)\le108\beta<1`、`m_L(S_b)\ge c_0(1-108\beta)`，窗 **`β<1/108≈9.26\times10^{-3}`**（`β≤1/216` ⇒ `≥c_0/2`）。**`(DOWN)` 不再依赖 `(E2)`/`\pi(S_b)`/`(A_act)`**；`C2BLK-3` **不撤**（`π`-依赖版、窗 `10^{-4}`，仍作充分条件之一）；两窗比 ≈`92.6×`。**边界**：多步落点 `S_K` 的最后一步不在引理 B 适用范围 ⇒ 需 `(C1)`（`[U]`；`C2BLK-4` §5） | 11-30 |
`36$` | **`(E3\text{-}dyn)` 的可用单边形（`\exists\ k`-无关 `C`：`m_A\le C\,m_L`）的 `k`-一致版** | `docs/NTA-25-E3DYN-UNPROVABLE.md` §1（`[T]`，`\beta<1/48` 簇展开收敛域）：最小曲面计数给 `m_A=b^k m_L`（`\langle qq\rangle_c` 为 `1\times1\times t` 棱柱、面积 `4t+2`；`\langle AA\rangle_c` 为 `b^k\times b^k\times t` 棱柱、面积 `4b^kt+2b^{2k}` ⇒ 每单位时间 `4\ln(1/\beta)` vs `4b^k\ln(1/\beta)`）；若 `C` 与 `k` 无关 ⇒ `\beta\to0` 给 `b^k\le C\ \forall k`，矛盾。**⇒ 无「格点结构+`T\succeq0`+平移不变+RP」的结构性证明；弱端唯一机制 = `(OM')`+`(ME)` ⇒ `m_A=m_L`。** `C2E3-13`/`C2E3-14` 的「`(E3\text{-}dyn)` 独立缺口」读法降级；其内容由 `(ME)` 承接。**旧名映射**：`NTA-17-E3DYN-UNPROVABLE` → `NTA-25-E3DYN-UNPROVABLE`（§4） | 11-30 |

`37$` | **`(FD-geo)(iii)` 的箱形方向**（`docs/C2ATTACK-11.md` §5.1/§5.3 写作 `spec(T\|_{(1-P_f)H})\subset[e^{-ca},1]`，并据此断言 `\Rightarrow C\text{-}2`） | `docs/C2ATTACK-14.md` §2（`[T]`）：`[e^{-ca},1]` 是 `T`-本征值的**下界** = 能量**上界**，只能推 `m_L\le ca`（反向）；写反版在 `T` 紧（`AUDIT-C2-r33` §13.6）时还强制 `\ker P_f` 有限维，任何几何平坦投影都不满足（`C2ATTACK-14` 命题 2.2）。**正确形**：`spec(T\|_{(1-P_f)H})\subset[0,e^{-ca}]`，等价能量形 `spec(H\|_{(1-P_f)H})\subset[ca,\infty)`；`(FD-geo)` 的其余部分（几何性）不因此复活：`C2ATTACK-14` §4 证 `(FD-geo)=C\text{-}2\wedge(FD\text{-}id)`，自然三类几何投影全不成立。**C-2 判级与六环不动** | 11-30 |

`38$` | **`C2ATTACK-13` §3.2 的两步证明写法**（(i)“块面内 `b²` 张细 plaquette 之积 `=V_P`”按朴素矩阵积读；(ii)“`1-\cos` 在 `[0,\pi]` 上凸 ⇒ Jensen”） | `docs/C2ATTACK-15.md` §3（`[T]`）：(i) 面全纯是**共轭乘积** `V_P=\prod_{ij}(\gamma_{ij}\Pi_{ij}\gamma_{ij}^{-1})`（各 plaquette 基点在各自角点，须先输运；数值核对：四张 plaquette 类角全 `=\theta_P/4` 但朴素积类角 `\ne\theta_P`）；(ii) `1-\cos` 在 `[\pi/2,\pi]` 凹，Jensen 不适用，正确工具是**成对平滑不等式** `(1-\cos\varepsilon)+(1-\cos\varepsilon')\ge2(1-\cos((\varepsilon+\varepsilon')/2))`。**结论 `\min\ge\Phi_b` 不变**（共轭不改变类角）；作废的是“极值构型=块面内全等于 `V_P^{1/b²}`”的读法——正确极值构型是**规范输运后的均匀构型**。**C-2 判级与六环不动** | 11-30 |

`39$` | **`docs/C2ATTACK-47.md` 全文**（`Δ(0)=2\cos s`、`(P)⟺Δ≤Δ(0)`、`∂_βψ_β=+Var`、计算 `D(s)` 的路线，及 `HANDOVER-C2-2026-11-30.md` §2/§3.2/§7 #8 据此派生的任务） | `docs/C2ATTACK-52.md` §1（`[T]`）：(i) `C2ATTACK-47` 及其脚本 `c2attack47_smallbeta.py` / `c2attack47_D.py` 约束的是单张 `1×1` 细 plaquette（`b=1`），不是 `b×b` 粗 plaquette（`b≥2`）；真正 `b≥2` 时 `F_0(V)≡N_p` ⇒ `Δ_b(s;0)≡0`（与 `C2ATTACK-13` §2.1、`C2ATTACK-17` 注 2.2b、`C2ATTACK-49` §1.2 一致；`L=4,b=2` 纤维抽样复核 `−0.41±0.63`）；(ii) 即使对 `b=1`，解析证出 `D_{b=1}(s)≡0` 恒等（解释其 MC `−0.0091±0.0193`）；(iii) L39 `∂_βψ_β=+Var` 符号反（正确为 `−Var≤0`）。**C-2 判级与六环不动** | 12-01 |

`40$` | **`docs/C2ATTACK-13.md` §2.4「4D 自由场在乘积块化 `B_b` 下 `S_b=βS_W`、`f'≡1` 恰在边界」**（以及据此把 `(NC)_1D` 视作能区分无质量自由场/4D `U(1)` 的酸测判据） | `docs/C2ATTACK-52.md` §3（`[T]`）：4D 自由 Maxwell 在细线乘积块化 `B_b` 下精确粗 Hessian 满足 `0≺H_{\rm eff}^{(b)}(K)≺H_W^{(c)}(bK)`（∀`K≠0, b≥2`，实空间 Schur 补核对到 `2.13×10^{-14}`），且因 1D 细线在 4D 中的余维-3 UV 发散有 `H_{\rm eff}^{(b)}(\pi,0,0,0)_{1,1}∼1/(I_3 b)→0`（`I_3=0.252731` 为 3D Watson 积分），单 plaquette 系数 `c_{\rm opp}=0.2080<1`（`b=2`）并按 `O(1/b)→0` 坍缩、有效作用程 `ξ_c=\sqrt{I_3 b}→∞`；4D 紧致 `U(1)` 无质量光子相（Villain）中单 plaquette 耦合亦指数坍缩 `~e^{-2I_3 b^k/β}→0`，仅 `(C1)` 因 `∑|Y|^{-4}=∞` 失败。对比：Balaban 4D 涂抹块化 `B_b^{\rm avg}` 消去余维-3 发散，给有限 `O(1)` 局域不动点 `H_{\rm eff}^{\rm avg}(\pi,0,0,0)_{1,1}=12b^2/(b^2+2)→12`。**C-2 判级与六环不动** | 12-01 |

**⇒ 分叉4 净可靠资产（50 轮后）：** `m(0,\beta_t)=-\ln t_{1/2}(\beta_t)$`（R116，仅 `\beta_s=0$` 切片）、`m$` 关于 `\beta_s$` 单调不增（R136，2020 次数值）、`m_\infty=\text{gap}(K|_{\rm flat})$` 与 `|{\rm flat}|=2^{V+1}$`（R144，`Z_2$`）、WHT 闭式（R147，`L_x\ge3$`）、融合规则与闭式两级解（R125）、尺度分解恒等（R128）、局域 SoS⇒面积律（R129）、`\langle C\rangle_1=0$`（R153）。

**⇒ `(I3f)$ 状态：**`[U]$`**。50 轮内 8 条路线全部关闭（正性/凸性/谱/Perron、RG、Hilbert 射影、瓶颈、Cheeger），每条原因均已定位。**

---

---

## §4 ⚠️ `ROUND` 编号冲突（**致命，必读**）

**486 个 `ROUND*.md` 来自**多个 session**，全部沿用 `ROUND` 前缀且编号**互不协调**。已确认重复：`ROUND31–44` 中多个编号各有 2 个文件。**

**典型：**
- **`ROUND343-AUTHORITATIVE-VG-TOP-TABLE.md`** ← 主对话（`V_G` 谱）
- **`ROUND343-PHYS-MASS-VANISHES.md`** ← 分叉1（`goal-a3fca033`）

**⇒ `ROUND` 编号**不能**用作时间或身份标识。**
**⇒ 引用时必须**连文件名全称**，不能只写「第 N 轮」。**

**⚠️ `NTA` 编号同病：** `NTA-16` 曾有两个不同文件——`NTA-16-M2C-SPLIT-AND-LABEL.md`（第 89 轮）与 `NTA-16-E3DYN-LANDING.md`（第 1 轮）。后者已于第 96 轮改号为 **`NTA-24-E3DYN-LANDING.md`**（文件内容不改，仅改标题并加编号注；映射登记见 `FORK-COORDINATION.md` 第 96 轮条目）。**引用旧名 `NTA-16-E3DYN-LANDING` 一律指 `NTA-24-E3DYN-LANDING.md`**；`docs/NTA-21-E3-ONE-SIDED.md` 内的旧名尚未改（他人文件），按此映射解析。

**`NTA-17` 同病（第 416 轮补登记）：** `NTA-17-PATH-SOFT-CB-ZERO.md`（块化 `c_b=0` 线）与 `NTA-17-E3DYN-UNPROVABLE.md`（第 1 轮）撞号；后者于第 416 轮改号为 **`NTA-25-E3DYN-UNPROVABLE.md`**（正文未动，内部标题仍写 `NTA-17`，按映射解析）。**引用旧名 `NTA-17-E3DYN-UNPROVABLE` 一律指 `NTA-25-E3DYN-UNPROVABLE.md`**；`NTA-17-PATH-SOFT-CB-ZERO.md` 不受影响（映射登记见 `FORK-COORDINATION.md`）。

**唯一可靠的归属方式：**
1. **文件内的 `goal-XXXXXXXX` 标记**（但 76% 没有）；
2. **`FORK-COORDINATION.md` 的追加记录**（有 goal 归属）；
3. **文件 mtime**（`docs/INDEX-ALL-DOCS.tsv` 有）。

---

## §5 新读者路径（按此顺序，约 1 小时）

1. **`FORK2-CLEAN-STATE.md` §1**（链是什么，5 分钟）
2. **`NOTE-gap-clustering-reduction.md` §2–§4**（为什么隙 = 聚类，20 分钟）
3. **`FORK4-R14-MINIMAL-LEMMA-LIST.md`**（IR 侧的 14 条引理，15 分钟）
4. **`FORK3-CONSOLIDATED-STATE.md` §1–§2**（UV 侧的定理 A/B，15 分钟）
5. **`PROOF-C-INFINITY-EXACT.md`**（一个完整可读的精确证明，例子，10 分钟）
6. **本文件 §3 撤回台账**（避免踩错，5 分钟）

**⇒ 之后按需进各 fork 的 `*CONSOLIDATED*`。**

---

## §6 文件状态约定（**新建文件必须遵守**）

**每个新 `docs/*.md` 的开头必须有：**

```markdown
> goal `<goal-id>` · 第 N 轮 · 日期
> 状态: [T] / [C] / [U] · 前置: <依赖的文件>
> 若本文件推翻了某结论，必须写: **撤回** `<文件名>` 的 `<结论>`，依据 §X
```

**⇒ 这条是为了让**下一个读者**不必重读 55,697 行。**

**（已有 76% 的文件不满足——这是历史欠账，不强制回填，但**新文件**必须遵守。）**

---

## §7 本文件的维护

| 触发 | 动作 |
|---|---|
**任一 `[T]`↔`[U]` 等级变化** | 更新 §2 权威表 |
**任一结论被撤回** | 追加到 §3 |
**新的 goal 或分叉** | 更新 §2 分组 |
**`docs/*.md` 增加 >20 个** | 重跑 `research/unconditional/w7/_build_index.py` 刷新 TSV |

---

## §3bis ⚠️ 第 6 条的**更新版**（2026-11-28 18:22，来自分叉2 第 112–113 轮）

**§3 第 6 条写的是「`c_req ∉ C` 字面命题被 `ROUND345` 更正；真实障碍是 `ρ<1`」。**

**分叉2 已在 `THEOREM-MODEL-CLASS-CLOSURE.md` §3bis 给出**更强、更简单、k-free** 的表述，并**核对过本文件 §3 第 6 条**（其 §109 逐字复算 `2·3·π²/22 = 6π²/22 = 2.691710291206 = c_req` 逐位相同）：**

$$\boxed{\ \mathcal C_{\rm phys}=\{0\}\cup[2\pi^2,\infty)\qquad(\textbf{k-free})\ }$$

$$\boxed{\ |Q|\ge1:\ c_d=S/\beta_W\ge2\pi^2\ (\textbf{Bogomolny});\qquad Q=0:\ c_d=0\ }$$

$$\boxed{\ c_{\rm req}=2.691710291206\ \lt\ 2\pi^2=19.7392088022\ \Longrightarrow\ c_{\rm req}\notin\mathcal C_{\rm phys}\ }$$

**⇒ 结论不变（`c_req ∉ C`），但表述升级。** 引用时请用 §3bis 的 `\mathcal C_{\rm phys}` 写法。**

**（`\rho(G)=3\dim f/(22h^\vee)` 是主对话在 `\beta=2\dim f/g^2` 约定下的等价写法；两者对 `SU(2)` 一致。）**

---

## §1bis ⚠️ **`v2.0` 更新：UV 侧的状态（第 77–78 轮 + `S1`/`S2`）**

**§1 写「两输入皆 `[U]`」仍然成立，但 UV 侧的**形态**已大改：**

$$\boxed{\ \textbf{UV 的三条 }[U]\ (\text{7.1}/\text{7.2}/\text{7.3})\ \longrightarrow\ \textbf{一条}\ (7.1):\quad a^{2}c_{\rm dyn}(a)\to0\ }$$

**依据：`FORK3-R65-BOUNDARY.md`（第 77 轮 `[T]`）—— 7.2 与 7.3 由 `(C2)` 蕴含。**

**7.1 的失败模式已被穷举到**唯一**（`FORK3-R66-71-EXCLUDED.md`，第 78 轮 `[T]`）：**

$$a^{2}c_{\rm dyn}=\underbrace{a^{2}}_{[T]}+\underbrace{a^{2}O(g^{2})}_{\to0,\ \forall\kappa}+\underbrace{a^{2}c_{\rm non\text{-}pert}}_{\textbf{唯一残余}}$$

**四个已知非微扰源（瞬子 / renormalon / tadpole / 均匀 twist）全部 `\to0$ `[T]`；唯一可能的失败模式 = `\dim4$` 非微扰混合，**已被定理 9 排除**（`H_4$`-不变 `\dim4$` 规范不变算符只有 `\mathrm{tr}F^{2}\propto\delta$ ⇒ 无 `O(4)$`-破坏通道）。**

$$\boxed{\ \Longrightarrow\quad \textbf{残余只剩：全阶渐近级数的一致性控制（Balaban 型）}\quad \textbf{`[U]`}\ }$$

**⚠️ 诚实引文（分叉3 R66 逐字）：「这是**排除**，不是**证明**：全阶渐近级数的控制仍未做」。**

### 两条 `[T]` 辅助结果（新）

**① 自由理论 `c_{\rm art}$` 的**精确双边界**（`S1-FREE-THEORY-EXACT-BOUNDS.md`，第 125 轮）：**

$$\boxed{\ c_{\rm art}(a,p)\in[0.723087055483205,\ 1]\quad\forall a\gt0,\ \forall p\in{\rm BZ};\qquad \sup_a|c_{\rm art}|=1\ }$$

**关键：`c_{\rm art}$` 只依赖 `q=ap$` ⇒ `a$`-无关 ⇒ 纯运动学。⇒ 剩余被压成「圈系数 `c_n$` 是否有界」。**

**② `(H-UV)_2$` **严禁**用作输入**（`S2-HUV2-STRICTLY-STRONGER.md`，第 124 轮）：

$$(H\text{-UV})_2:\ \sup_{a,p}\|G^{\rm full}_a(p)\|\lt\infty\quad\textbf{严格强于}\ (H\text{-UV})_1\ \textbf{—— 含质量隙}$$

**反例（`[T]`）：自由无质量场 `c_{\rm art}\to+1$（⇒ `(H-UV)_1$` 成立）但 `G(0)=+\infty$（⇒ `(H-UV)_2$` 失败）。**

$$\boxed{\ \textbf{⇒ 链上必须只用 }(H-UV)_1;\quad \textbf{用 }(H-UV)_2\ \textbf{会使 }(C2)\ \textbf{循环}\ }$$

**⇒ 这也更正了分叉3 曾声称的「三种形式互相可推」—— `(H-UV)_2$` 那一条不成立。**

**详见 `clay/01-uv-gap1/`（v2.0 扩到 23 份）与 `clay/MANIFEST.md` §2.0 / §2.0bis。**

---

## §8 ⚠️ 分叉4 第 174–203 轮（隔离解除后）的净资产与撤回台账

> 2026-11-28 · goal `goal-ae804fcc` · 隔离由用户解除后，分叉4 触碰了 `(H-UV)`

### 8.1 【`[T]` 新资产，可引用】

| # | 陈述 | 文件 | 数值/验证 |
|---|---|---|---|
**1** | **`m(0,\beta_t)=3/(2\beta_t)+O(\beta_t^{-2})`** | `FORK4-R189` | `m\cdot\beta\to1.5$`，`\beta=512$` 给 `1.5014655548$` |
**2** | **Casimir 标度**：`\lambda_j/\lambda_0=1-2j(j+1)/\beta_t+O(\beta_t^{-2})$` | `FORK4-R198` | `j=\tfrac12,1,\tfrac32$` 给 `1.5,\ 4,\ 7.5$` |
**3** | **`c_{\rm req}=3\pi^2/11$`（精确）** | `FORK4-R190` | `1/(8b_0)=3\pi^2/11=2.691710291206$` |
**4** | **`(I3f)\ \Longleftrightarrow\ m_{\rm phys}\propto\Lambda$** | `FORK4-R190` | `a\sim(1/\Lambda)e^{-3\pi^2\beta/11}$` |
**5** | **核心靶 `m\ge ca\ \Longleftrightarrow\ m_{\rm phys}\ge c$** | `FORK4-R200` | 1 行等价 |
**6** | **核心靶失败 `\Longleftrightarrow$` 存在指数压制机制** | `FORK4-R200` | 5 情形表 |
**7** | **`\Sigma$` 沿纯规范方向二阶平坦 ⇒ 不平坦方向的零模** | `FORK4-R194` | `\Sigma=\Sigma_{\max}-\tfrac12F^2$` |
**8** | **`K_{\rm overlap}$` 是精确转移矩阵的大 `\beta$` 鞍点** | `FORK4-R199` | `K_{\rm exact}=K_{\rm overlap}(1+O(1/\beta))$` |
**9** | **瞬子贡献 `\sim a^{22/3}$`（比 `a$` 小 `19/3$` 个幂）** | `FORK4-R201` | `2\pi^2/(3\pi^2/11)=22/3$` |
**10** | **`(H-UV)_1$` 的假设是 `\beta\ge\beta_0$`（非循环）** | `FORK4-R182` | 二次来源 |
**11** | **R9 的 Theorem 15 独立核验通过** | `FORK4-R186` | `A(2a)/A(a)\to4.000$`、`c_{\rm art}\to1.000$` |

### 8.2 【撤回 —— 不得再引用】

| # | 已撤结论 | 撤回文件 | 原因 |
|---|---|---|---|
**R1** | **`\kappa=12\lvert c_4\rvert$`** | `FORK4-R180` | **`c_4$` 对应 `dim-8$` 算符、不进 `c_{\rm art}$`；正确是 `\kappa=\lvert c_2\rvert$`** |
**R2** | **R136：`m$` 关于 `\beta_s$` 单调不增** | `FORK4-R191` | **二阶微扰给 `\delta^2m\gt0$`（`\lambda_1$` 上推、`\lambda_2$` 下压）；截断无关** |
**R3** | **R189 §4：`m(\beta,\beta)\le m(0,\beta)$** | `FORK4-R191` | **依赖 R2，已撤** |
**R4** | **`m=-\ln\lambda_2(T)$` 是物理质量** | `FORK4-R196` | **它是**全谱隙**，含规范模；物理质量须在单态扇区** |
**R5** | **R125 的两级解可代表理论** | `FORK4-R192` | **`\{0,\tfrac12\}$` 截断里 `D^{1/2}$` 纯非对角 ⇒ `\Sigma$` 只连接 `n=0\leftrightarrow n=4$`** |
**R6** | **R202 的「`\lambda_2(2a)=\lambda_2(a)^2$」是新结果** | —— | **同义反复（由 `m=m_{\rm phys}a$` 定义直接得），无新内容** |
**R7** | **R174 的「`\delta_1=-12c_4$」** | `FORK4-R180` | **同上，正确是 `\delta_1=g^2c_2$`** |
**R8** | **`FORK4M-R217` §2 / `R219` §1 的 3D 数值**（`m=0.5447`、`0.3886`、`m~e^{-4β}` 的量级） | `FORK4M-R223` | **稠密码的时间型 plaquette 漏了一个 `V(x,y)`；修正后 `2×2` 是 `8.239×10^{-2}`（梯子与稠密交叉验证到 `1.78×10^{-16}`）。标度律 `m~e^{-4β}` 由 `R224` 恢复。** |
**R9** | **`FORK4M-R220` §1/§2 的 4D 数值**（`m_Ising`、`m/√τ`） | `FORK4M-R227` | **（a）键去重失效（追加 `(i,j)` 而非排序对）；（b）`τ` 取自 `2^4` 环面而 `m` 取自 `2^3` 层 —— 几何混用。修正后（同一 `2^3` 层算子）`m/√τ = 18.72, 5.470, 0.4287, 0.02113` ⇒ **结论不变**（`→0`）。** |
**R10** | **把 §9 的 `C_P` 当成 `1/Δ(T)`** | `FORK4M-R197`、`R198` | **§9 的 `C_P=1/4`（`Z_2`）是**单链鞅/张化**常数，对 `L` 与 `β` 都一致；它与 `1/Δ(T)=1/(1-e^{-m})`（随 `β` 跨数量级变）**不是同一个对象**。`β_s=0` 时单链常数精确为 `1/2`（取 `E=⟨f,Lf⟩/2`）或 `1/4`（取 `E=⟨f,Lf⟩`）—— 只是归一化约定，**不矛盾**。** |
**R11** | **`FORK4M-R229`/`R230`/`R231` 的「解析排除」论证方向**（用固定 `L` 的 `m ≤ L_min σ` 推 `m/√σ → 0`） | `FORK4M-R232` | **极限次序错：`(I3f)` 是 `lim_{a→0}lim_{L→∞}`（先 `L→∞`），而 `Lσ → ∞` ⇒ 该不等式在热力学极限下**无信息**。**结论**「2D `Z₂` 不在类里」保留，但原因是 `m/√σ → ∞`（弦能广延），**不是** `→0`；3D 的解析证明**失效**，回到 `[C]`。 |
**R12** | **`FORK4M-R225`/`R226`/`R228`/`R234`/`R235` 的全部 3D `2×3` 数值与基于它们的结论**（「`m/(2σ)` 单调降到 0」、「强耦合趋弦、弱耦合趋 glueball」、切片独立性、比值单调降） | `FORK4M-R245` | **`L_x=2` 的梯子把 `(xt)` 项写成 `(a₀+a₁)v₀v₁`（对称），正确是 `a₀v₁v₀+a₁v₀v₁`（行指标 `v_{x+1}`、列指标 `v_x`，**非对称**）；`L_y=2` 时同迹（巧合），`L_y≥3` 时分歧。修正值：`m(2×3)=0.3732`（旧 `0.0500` 错）⇒ `m/(2σ)` 从 `0.151` **升到** `0.685`（**趋近弦**，非 glueball）⇒ **结论反转**。`2×2` 的单点值 `0.082391` 保留（被稠密验证）。 |

### 8.3 【结构性诊断（`[T]` 级，不得用作正面进展）】

**`[T]` 本会话第 1–203 轮用过的**全部**工具类在**微扰区**工作，而 `(I3f)$` 住在**非微扰区**：**

| 工具类 | 给出的尺度 | 与靶的关系 |
|---|---|---|
**谱 / 正性 / Cheeger** | `O(1)$`（截断） | **不对** |
**`\beta$`-展开 / Casimir** | `O(1/\beta)$` | **不对** |
**局部势（`\Sigma$`）** | 多项式 | **不对** |
**瞬子** | `a^{22/3}$` | **不对** |
**RG / 维度嬗变** | **`a$`** | **对** —— 但本会话**从未**在非微扰层面实现 |

**`[T]` ⇒ `(I3f)$` 的机制**必须**是维度嬗变；这是第 201 轮的唯一正面结论。**

---

## §9 ✅ 分叉4-P（第 104–118 轮）：**`L`-一致 Poincaré 不等式已证**（`[T]`）

> goal「分叉4-P」· 2026-11-28 · 交付：`FORK4P-R204`–`R214`

### 9.1 【`[T]` 定理】

$$\boxed{\ \mathrm{Var}_\pi(f)\ \le\ C_P\,E(f,f)\qquad\forall f,\ \forall L,\ \forall\beta\ }$$

**`Z_2$`：`C_P=1/4$`（`L$`-与 `\beta$`-**都**一致）。**
**`SU(2)$`：`C_P=c(\beta_s)\lt\infty$`（**只依赖单链** ⇒ 与 `L$`-无关）。**

### 9.2 【`[T]` 证明：鞅/张化五步】（`FORK4P-R207`）

1. **鞅方差分解** `\mathrm{Var}(f)=\sum_\ell\langle(\mathbb E[f|\mathcal F_\ell]-\mathbb E[f|\mathcal F_{\ell-1}])^2\rangle$`；
2. **增量零均值**；
3. **单坐标条件 Poincaré**（`Z_2$`：`c=1/4$`，`\mathrm{Var}/E=p(1-p)$`）；
4. **条件期望 `L^\infty$`-压缩且与翻转交换** ⇒ `\mathbb E[(\nabla_\ell g_\ell)^2]\le\mathbb E[(\nabla_\ell f)^2]$`；
5. **求和。**

### 9.3 【`[T]` `SU(2)$` 的常数（定量）】

| 区间 | 值 | 文件 |
|---|---|---|
`\beta_s=0$` | `c=4/3$`（精确 `=1/C_2(\tfrac12)$`） | `FORK4P-R210` |
`\beta_s$` 小 | `c=\frac43-\frac{16}{45}\beta^2+O(\beta^4)$`（`\lambda_1=\frac34+\frac{\beta^2}{5}$`，`\lambda_1'(0)=0$` 由 Peter–Weyl） | `FORK4P-R213` |
`\beta_s\ge8/3$` | `c\lesssim2/\beta_s\le3/4$`（局部 Brascamp–Lieb） | `FORK4P-R212` |
中间 | `[U]`（数值单调，不影响目标） | —— |

### 9.4 【12 类排除自查】

**逐条核：微扰 ✗、逐点/正性 ✗、线性泛函 ✗、**谱评价 ✗**（不解特征方程）、公理化 ✗、块化 ✗、拓扑 ✗、对偶 ✗、组合 ✗、遍历 ✗、信息论 ✗、SoS ✗。**

**⇒ 属**新方法**（鞅/张化），不落入任一排除类。**

### 9.5 【`[T]` 一个必须登记的等价性问题】（`FORK4P-R209` §3）

**该 Poincaré 常数是**单时间片 Glauber 动力学**的隙，**不是** 4D 转移矩阵的质量隙。**

**⇒ 本节定理**不**给出 Clay；`Poincaré ⟺ (C2)` 的等价**未被证明**。**

---

## §10 分叉5（第 1–4 轮）：**精确转移矩阵 vs 重叠截断**

> goal `goal-ccf82ca9` · 2026-11-28 · 交付：`FORK5-R1`–`R4`

### 10.1 【`[T]` 撤回】重叠截断的斜率是**伪值**

**`T=M_fKM_f$` 的 `K_{\rm overlap}=\prod_\ell e^{\beta_tc_\ell}$` 只保留**同链**的时间耦合。**

**精确 `K` 含 `x\ne x'$` 的空间耦合（`P_{0i}$` 里的 `U_0(x+\hat i)$`）。**

**⇒ 重叠截断把 `Z_2$` 的斜率从 `-3.3$` 放大到 `-8$`（`2.4$` 倍）。**

### 10.2 【`[T]` 精确 `Z_2$` 2+1D Wilson 的相结构】

| 相 | `\beta$` | 隙的 `V$`-依赖 |
|---|---|---|
**禁闭** | `\beta\lt0.76$` | **`V$`-无关** ✓ |
**退禁闭** | `\beta\gt0.76$` | **`V$`-压低（拓扑简并）** |

**⇒ 模型**没有**问题；之前「无质量隙」的判断是**截断**造成的。**

### 10.3 【`[C]` 禁闭相的斜率】

**`(2,2)$`：`m=3.159,2.263,1.572,1.020$`（`\beta=0.2..0.5$`）⇒ 局部斜率 `-3.33,-3.64,-4.32$`。**

### 10.4 【本会话**作废**的结论】

**以下全部基于重叠截断，作废：**

- **`FORK4R-R233$` 的 `斜率=\mathrm{osc}(\Sigma)=N_p\Delta$`**
- **`FORK4R-R234$` 的「格点组合指数 `d\le1$`」**
- **`FORK5-R1$` 的「`2\Delta\Sigma_{\rm link}$」**
- **`FORK5-R2$` 的「`O(1/\beta)$` 主导」**

**`[T]$ 保留：`FORK4Q-R224$` 的 `K$` 谱（那是对重叠核的**精确**陈述，不是对 Wilson 理论的）。**

---

## §11 分叉5（第 1–25 轮）：**截断错误的定位 + 有限体积墙 + 目标的正确分解**

> goal `goal-ccf82ca9` · 2026-11-28 · 交付：`FORK5-R1`–`R20`、`FORK5-HANDOFF`

### 11.1 【`[T]`】重叠截断是伪值

**`K_{\rm overlap}=\prod_\ell e^{\beta_tc_\ell}$` 只是精确核的 `\beta\to\infty$` 首项；精确 `K$` 含空间耦合（`P_{0i}$` 里的 `U_0(x+\hat i)$`）。**

**`[C]$ `Z_2$`、`\beta_s=\beta_t=0.4$`：重叠给斜率 `-8$`、精确给 `-3.3$`。**

**⇒ `FORK4R-R233/R234`、`FORK5-R1/R2` 的斜率结论**全部作废**。**

### 11.2 【`[T]`】有限体积墙（决定性）

**`T(\beta)$` 的每个矩阵元在 `\beta$` 上**整**（Bessel）⇒ `m(\beta)$` 与 `d\ln m/d\beta$` **实解析**。**

$$\Rightarrow\ d\ln m/d\beta=-\frac{3\pi^2}{11}\ \textbf{只能在孤立 }\beta\ \textbf{成立（crossing，非 exponent）}$$

**定量：`\beta_*(L)\approx0.3715\ln L$`；超过它就是环面谱。**

**⇒ **任何有限格点转移矩阵都看不到 `2.6917$`**（`(2,2)$` 与 `(2,2,1)$` 的 `\beta_*$` 相同）。**

### 11.3 【`[T]`】目标的正确分解

$$\ln m_{\rm lattice}=-\frac{3\pi^2}{11}\beta+\ln C+o(1),\qquad C=\frac{m_{\rm phys}}{\Lambda}$$

**`2.6917$` 是**已知的一半**（一圈系数）；Clay 是 `C\gt0$`（截距）。**

**`C\gt0$` 需要 `L\gt e^{2.6917\beta}$` ⇒ **指数大体积** ⇒ 有限格点方法原理上不行。**

### 11.4 【`[T]`】`2.6917$` 不能来自格点组合

**`Z_2$` 的 `d=1$`、`2T/2O/2I$` 的 `d\le0.5$`，全 `\ne2.6917$`（`FORK4R-R234`，重叠截断修正后仍成立，因那是**单链**核的谱）。**

### 11.5 【`[T]`】`\chi_L\le1$` 不能给质量隙（判死）

**`\chi_L=\sum_x\mathrm{Cov}(q_0,q_x)$`、`q=\frac12\mathrm{tr}U_P\in[-1,1]$`。**

**`\chi_\infty\propto\xi^4$` 在 `\beta\approx2.42$` 处超过 `1$`，而 `\chi_L\le1$` 声称对一切 `\beta$`。**

**⇒ `\chi_L\ne\chi_\infty$` 的弱耦合值；`\chi_L\le1$` 在强耦合有内容、弱耦合近平凡。**

### 11.6 **本会话最大教训（已升为宪法 §7）**

**任何关于 `T$` 的谱的结论，必须先检验 `K$` 是否真的逐链分解；首项在指数小的量上给**相反**的指数。**

---

## §12 构造性场论路线（第 34–40 轮，`CF1`–`CF6`）

> 用户 2026-11-28 指令：路径转向构造性场论，完成后回到 Clay，不设时间限制。

### 12.1 【`[T]`】C-1 不需要重证

**Wilson 格点规范测度的反射正性 = Osterwalder–Seiler 1978。对任意紧致群、任意 `\beta`、任意 `L`。**

**`[T]` 撤回一个错误推理：「`M_f` 对角正 + `K\ge0` 逐元 ⇒ 反射正」。entrywise 正 ≠ PSD（反例 `[[1,2],[2,1]]`）。反射正性用的是**反射分解**，不是 `K` 的谱。**

### 12.2 【`[T]`】物理质量 = `-\ln\lambda_2(\hat T)$`，不是 `-\ln\lambda_2(T)$`

**`FORK4-R196` 说 `\lambda_2(T)` 是全谱隙（含规范模）。OS 重构给物理 Hilbert 空间 `\mathcal H$`，`\hat T=PTP$`，规范模被商掉。**

**`[T]` 关键不等式（方向重要）：**

$$\lambda_2(\hat T)\ \le\ \lambda_2(T)\qquad\Longrightarrow\qquad -\ln\lambda_2(\hat T)\ \ge\ -\ln\lambda_2(T)$$

**⇒ 全谱隙是物理质量的**下界**。`FORK4` 系列所有 `-\ln\lambda_2(T)` 的结果都是物理质量的下界。**

### 12.3 【`[T]`】精确 `K` 的显式结构（本会话最可复用的工具）

**`SU(2)` Itzykson–Zuber 闭式（数值核验到蒙卡精度）：**

$$\int dU\,e^{\beta\sum_i\frac12\mathrm{tr}(UB_i)}=\frac1\pi\int_0^{2\pi}\sin^2\frac t2\,e^{\beta W\cos\frac t2}\frac{\sinh(\beta\sin\frac t2|V|)}{\beta\sin\frac t2|V|}dt$$

**其中 `W=\sum_iw_i$`、`V=\sum_i\vec v_i$`（四元数）。**

**⇒ `K=\prod_x\mathcal K(W_x,V_x)$`，只依赖每 site 的 4 个实数；`\mathcal K\ge1$`、`\mathcal K(0,0)=1` 精确。**

**`[T]` 渐近：`\ln\mathcal K=\beta\sqrt{W^2+V^2}+O(\ln\beta)$`（鞍点；`\beta=8$` 时比值实测 `0.66$`–`0.76$`）。**

### 12.4 【`[T]`】凸性不够

**`\ln K$` 对链变量凸（`\sqrt{W^2+V^2}$` 凸 + `(W,V)$` 线性）；但 `-\ln M_f=\beta_s\sum_p(1-\frac12\mathrm{tr}U_p)$` 在 `\theta_p\to\pi$` 不凸。**

**⇒ 全作用量既非凸也非凹 ⇒ 凸性单独给不出 `T$` 的谱界。**

**下一手：`M_f$` 的非凸只出现在测度极小处 ⇒ 截断 + 尾部估计。**

### 12.5 唯一的未知数

**`-\ln\lambda_2(T)$` 在**精确核**下的标度。**

**`[T]` 已知它**不是** `\prod\lambda_2(k_\ell)$`（那个只对重叠截断成立，已撤回）。**

**`[U]` 它到底是 `1/\beta$` 还是 `a$`-量级 —— 未算。这是构造性场论路线的第一个真实数字。**

### 12.6 【`[T]`】CF7–CF13 的补充（第 44–52 轮）

| # | 内容 | 判 |
|---|---|---|
**`CF7$`** | **`-\ln\lambda_2(T)$` 指数小（`Z_2$` 4D 实测 `c\approx3.0$`–`3.4$`），不是 `1/\beta$`** | **`[C]`** |
**`CF7$`** | **质量隙 `\iff c=2.6917$`** | **`[T]`** |
**`CF7$`** | **更正 `R196$` 的 `1/\beta$`（那是单链/重叠的值）** | **`[T]`** |
**`CF10$`** | **`Z_2$` 4D 的最低激发 = 平坦扇区（8 点 toron），不是 plaquette 翻转** | **`[T]`** |
**`CF11$`** | **`SU(2)$` 的平坦扇区 = `SU(2)^3$`（9 维连续统），`Z_2$` 只有 8 点** | **`[T]`** |
**`CF12$`** | **平坦模量给 `O(\theta^2)$` 无能隙方向（toron）⇒ `\lambda_2/\lambda_1\to1$`** | **`[T]`** |
**`CF12$`** | **`R196$` 的「含规范模」= toron（机制说明完成）** | **`[T]`** |
**`CF13$`** | **toron 对关联是 `O(L^{-3})`，只污染谱** | **`[T]`** |
**`CF13$`** | **C-2 必须用关联函数，不能用谱（`|x-y|\ll L$`）** | **`[T]`** |

**`[T]$ ⇒ 前 50 轮算的全部是谱（`\lambda_2$`、`\chi_L$`、`\mathrm{Hess}$`、`a_2$`），而 C-2 要的是关联的指数衰减率。两者只在 `L\to\infty$` 一致。**

**`[T]$ ⇒ 项目已有 `[T]$` 资产里只有 `\chi_L$`（关联的求和）与 C-2 同族。**

### 12.7 未闭合

**`[U]$ `m$` 的下界：`\chi_L=\sum_x\mathrm{Cov}$` 只给上界关系（`\mathrm{Cov}\le Ce^{-m|x|}$` ⇒ `\chi_L\le C'm^{-3}$`），反方向不成立（`\sum_x\mathrm{Cov}$` 可为负）。**

**`[U]$ `C-2$` 需要一个比 `\chi$`-界更强的关联不等式。**

**`[U]$ `C-3$`（连续极限）、`C-4$`（重构）未开始。**

### 12.8 【`[T]`】更正 §5 的一条死路理由（第 56–58 轮）

**goal §5 记「红外界 + `\chi_L\le1$`：`\beta\approx2.42$` 处与 `\chi_\infty\propto\xi^4$` 矛盾」—— 该**理由已作废**（`CF17`）。**

**`[T]$ 实测（`THEOREM-machine-closed.md` 第 121、128 行）：`\chi^{\rm fixed}(L=4,\beta=2.5)=0.09315$`、`\chi^{\rm clover}=0.031267$`、`\chi(2.5)=0.0324$`。**

**`[T]$ ⇒ `\chi_L\approx0.03$`–`0.09$`，**远小于 1**，不随 `\xi^4$` 增长。我 `CF16$` 的 `\chi_\infty\approx21$` 错约 200 倍（假设了关联全正）。**

**`[T]$ 真实机制：`\sum_{x\ne0}\mathrm{Cov}\approx-0.06$`（由 `\chi_L-\mathrm{Var}(q_0)$` 得）⇒ **离对角关联净和为负**，`q_P$` 的两点函数被所有 `J^{PC}$` 通道叠加而抵消。**

**`[T]$ ⇒ **死路仍成立，但理由须改为：**`\chi$`-界因正负抵消而小，**不含 `m$` 的信息**（不是「`\chi$` 太大」。）**

**`[T]$ 另：`\chi_L=-\frac{1}{L^4}\frac{d\langle Q^{(A)}\rangle}{d\beta}$` 的符号无关问题 —— 第 127 行实测 `\Delta\langle Q\rangle/\Delta\beta$` 在 `\beta\in[1.5,3.0]$` 上为 `-70.6,-80.3,-34.5$`（负），故 `\chi_L\gt0$`；`Q^{(A)}$` 不是 `\sum q_P$`，`\langle Q\rangle$` 是**下降**的。**

---

## §13 撤回总台账（分叉5 + CF，第 1–62 轮，**不得引用**）

> 本表是 `§3` 撤回台账的**追加**。任何引用前必须查本表。

| # | 撤回的结论 | 文件 | 原因 |
|---|---|---|---|
`1$` | **重叠截断的斜率结论**（`-8$` 等） | `FORK4R-R233/R234`、`FORK5-R1/R2` | **`K_{\rm overlap}$` 只是 `\beta\to\infty$` 首项；精确核给 `-3.3$`** |
`2$` | **`FORK5-R3$` 初版的数值** | `FORK5-R3` | **`U_0$` 索引用错（链索引当站点索引）** |
`3$` | **「`Z_2$` 斜率 `= \mathrm{osc}(\Sigma)$」** | `FORK4Q-R233` | 同上（截断） |
`4$` | **「`\beta_s\gt0$` 的斜率 `=2\Delta\Sigma_{\rm link}$」** | `FORK5-R1` | 同上 |
`5$` | **「`O(1/\beta)$` 主导」** | `FORK5-R2` | 精确核仍是指数 |
`6$` | **「核心关系 `m_ke^{\beta_k/(8b_0)}/2^{5k/4}=$const」** | `FORK4S-R235` | 恒等式 |
`7$` | **「`(H\text{-Hess})$ 是正确中间命题」** | `FORK4S-R236` | 自由情形失效、相互作用情形精确失效 |
`8$` | **「`K\ge0$` 逐元 ⇒ 反射正」** | `CF1` | entrywise 正 ≠ PSD（`[[1,2],[2,1]]`） |
`9$` | **「`\lambda_2(\hat T)\ge\lambda_2(T)$」** | `CF2` §3 | 方向反了；正确是 `\le$` |
`10$` | **`R198/R189$` 的 `1/\beta$` 当作整格点谱** | `CF7` | 那是**单链核**的值 |
`11$` | **「单链翻转是最低激发」** | `CF8` | 实测最低激发是平坦扇区 |
`12$` | **`\chi_\infty\propto\xi^4$` 与「`\chi_L\le1$` 矛盾」** | `CF14`/`CF15`/`CF16` | 实测 `\chi_L\approx0.03$`–`0.09$`；离对角关联**净和为负** |
`13$` | **「变分法可绕开 125 维装配」** | `CF18` §2 | 未投影掉 `\phi_1$`，数字无意义 |

**`[T]$ 本表 13 条，全部不得引用。**

### 12.9 【`[T]`】CF20–CF28：格点数值路线的**边界**（第 63–73 轮）

**`[T]$ 约定区分：`FORK5$` 的 `Z_2$` 用 `c=\frac12(1+gg')\in\{1,0\}$`，`SU(2)$` 的 `c=\cos(\theta/2)$` 与 `\cos(\pi\Delta)\in\{1,-1\}$` 同型。⇒ `FORK5$` 的斜率（`-8$`、`-3.3$`）**不是** `SU(2)$` 的类比。**

**`[C]$ `Z_q$` 4D `(2,1,1)$` 的 `-\ln(\lambda_2/\lambda_1)$` 与 `c$`：**

| `q$` | `c$`（`\beta\in[0.3,1.0]$` 割线） |
|---|---|
`2$` | `4.41$` |
`3$` | `2.76$` |
`4$` | `3.65$` |

**`[C]$ 但 `c$` **随 `L$` 翻倍**：`c(2,1,1)=4.41$`、`c(2,2,1)=8.93$`。**

$$\boxed{\ \textbf{⇒ }-\ln\lambda_2(T)\ \textbf{的 }\beta\textbf{-斜率是 }L\textbf{-依赖的谱伪影，不是物理量}\ }$$

**`[T]$ ⇒ 谱路线判死（对象错了，不是"没算对"）；`CF7$` 的 `c=2.6917\iff$` 质量隙**撤回**。**

### 12.10 【`[T]`】`(2,1,1)$`/`(2,2,1)$` 的**自环退化**

**`[T]$ `L_y=1$`（或 `L_z=1$`）⇒ 该方向链是自环 ⇒ 该平面的 plaquette 是两个自环元素的**换位子**。交换群（`Z_q$`）⇒ 恒为 `1$`。**

**`[T]$ 实测：`(2,1,1)$` 的 `P2,P5$` 在一切 `\beta$` 上 `\langle q\rangle=1$` 精确（`2/6$` 平凡）。**

**`[T]$ ⇒ `Z_q$` 的所有 `c$` 数值**失真**（`\Sigma$` 方差被低估）。**

**`[T]$ 最小非退化点：`(2,2,2)$`；`Z_2$` 需 `2^{24}=1.7\times10^7$` 态、`Q_8$` 需 `8^6=2.6\times10^5$` 态（`550$` GB）、`S_3$` 需 `6^6=4.7\times10^4$` 态（`17$` GB）。**

**`[T]$ ⇒ **本机约束下无非退化非交换的精确计算**。**

### 12.11 【`[T]`】`q_P$` 与激发态**精确正交**（`Z_2$`、`\cos$` 约定）

**`[C]$ `\langle\varphi_k|q_{P_{xy}}|\varphi_1\rangle^2\sim10^{-30}$` 对 `k\ge1$`、`\beta\in[0.1,2.0]$` 全部。**

**`[T]$ ⇒ 连通关联 `C(n)=\sum_{k\ge1}c_k^2\lambda_k^n\equiv0$`。**

**`[T]$ 且该 plaquette 是 `xy$` 平面（**非**自环、非退化）⇒ **不是退化伪影**，是对称性。**

**`[T]$ 对称性未识别；但 `SU(2)$` 不会有（`q$` 连续取值，`\mathcal Jq\mathcal J^{-1}=-q$` 不可能）。**

### 12.12 【`[T]`】CF33–CF43：`(2,2,2)$` 打通、`Z_q$` 路线结构判死（第 79–88 轮）

**`[T]$ `Z_2$` 的 `K$` 是 XOR-卷积 ⇒ WHT，`O(N\log N)$`；`F$` 用逐链张量积构造；`float32$` ⇒ `(2,2,2)$`（`N=2^{24}$`）**70 秒、`2$` GB 可算**。**

**`[C]$ `(2,2,2)$` 的谱隙（唯一非退化 4D 格点）：**

| `\beta$` | `\lambda_1/\lambda_0$` | `-\ln(\lambda_1/\lambda_0)$` |
|---|---|---|
`0.3$` | `0.13581745$` | `1.99605$` |
`0.5$` | `0.86000657$` | `0.15082$` |
`0.7$` | `0.98360711$` | `0.016528$` |
`1.0$` | `0.99864668$` | `0.0013543$` |

**`[C]$ `\ln$` 谱隙的 `\beta$`-斜率：`11.05$`（`0.5\to0.7$`）、`8.34$`（`0.7\to1.0$`）⇒ `c\approx8$`-\ `11$`。**

$$\boxed{\ \textbf{⇒ }Z_2\ \textbf{的 }c\approx9\ne2.6917;\quad Z_q\ \textbf{结构上不能检验 }(I3f)\ }$$

**`[T]$ 理由：`Z_q$` 无渐近自由（`b_0=0$`）⇒ 其 `\beta$` 与 `SU(2)$` 无映射。**

**`[T]$ `j\le\frac12$` 截断把 `SU(2)$` 塌成量子比特：`q_\ell=\frac12\mathrm{tr}U_\ell$` 的谱是 `\pm1,0,0,0$`，在 `\mathrm{span}\{|0\rangle,(|++\rangle+|--\rangle)/\sqrt2\}$` 上**恰好** `=\sigma_x$`（`CF39`）。**

**`[T]$ ⇒ `SU(2)$` 的精确对角化**无**小格点：`j\le\frac12$` 不忠实，`j\le J$` 维数爆炸。**

### 12.13 【`[T]`】数值纪律（`CF41`）

**`[T]$ 算 `C(n)=\langle v,T^nv\rangle$`（`v\perp\varphi_0$`）时，`\varphi_0$` 的精度 `\epsilon$` 经 `n$` 步放大为 `\epsilon(\lambda_0/\lambda_1)^n$`。**

**`[T]$ ⇒ 若 `\lambda_0/\lambda_1\gg1$`，必须**每步显式投影掉** `\varphi_0$`；否则 `|C(n)|$` 反而增长。**

**`[T]$ `CF35$`/`CF36$` 的 `(2,2,2)$ 的 `m_{\rm corr}$` 因此**作废**（`CF41`、`CF42`）。**

**`[T]$ 可靠的是：稠密 float64 的 `(2,1,1)$`/`(2,2,1)$`（`\lambda_0/\lambda_1\approx1$`），以及**直接读本征值**的 `(2,2,2)$` 谱隙。**

### 12.14 【`[T]`】C-2 的精确形状（`CF40`）

**`[T]$ 三种误读已排除：`-\ln\lambda_2(T)$`（`L$`-依赖 2.5–17.6 倍）、`\lambda_2(\hat T)$`（toron 连续谱聚点）、`\chi_L$`（正负抵消，不含 `m$`）。**

**`[T]$ 唯一正确的靶：**

$$\big|\langle q_xq_y\rangle-\langle q_x\rangle\langle q_y\rangle\big|\le C\,e^{-m|x-y|},\quad |x-y|\ll L,\quad\forall\beta\ge\beta_0$$

**`[T]$ 缺的一步 = **弱耦合的指数聚类**。它不在任何现有工具的作用域内（团簇展开只管小 `\beta$`；红外界只给幂律）。**

### 12.15 【`[T]`】CF44–CF54：`Z_q$` 路线的**两条**独立闭合（第 89–99 轮）

**`[T]$ 闭合一（`CF43`）：`b_0=0$` ⇒ `Z_q$` 的 `\beta$` 与 `SU(2)$` 无映射。**

**`[T]$ 闭合二（`CF54`）：大 `\beta$` 处 `Z_2$` 的协方差是**纯运动学**：**

$$\frac{\mathrm{Cov}(A,B)}{\mathrm{Var}}=\frac{\#(A\cap B)}{4}\qquad(\beta\to\infty)$$

**`[C]$ `\beta=2.0$` 实测：自身 `1$`、共享 2 链 `1/2$`、共享 1 链 `1/4$`、不共享 `0$`；`\sum_A\mathrm{Cov}(0,A)/\mathrm{Var}=4$` 精确。**

**`[T]$ ⇒ 关联由"共享链"主导，**不是**指数衰减；质量在 `o(\mathrm{Var})$` 的次领头项。**

**`[T]$ `SU(2)$` 的 `q_P$` 连续取值 ⇒ 不会出现 `\#(A\cap B)/4$` 结构 ⇒ **`SU(2)$` 的关联才是合法探针**（对 `SU(2)$` 是好消息）。**

### 12.16 【`[C]`】`(2,2,2)$` 六点扫描（六项自检全过）

| `\beta$` | `\langle q\rangle$` | `\mathrm{Var}$` | `S_s/\mathrm{Var}$` |
|---|---|---|---|
`0.3$` | `0.332185645$` | `8.896527\times10^{-1}$` | `0.4946$` |
`0.5$` | `0.936365297$` | `1.232201\times10^{-1}$` | `1.5571$` |
`0.7$` | `0.997585207$` | `4.823753\times10^{-3}$` | `1.3568$` |
`1.0$` | `0.999947002$` | `1.059931\times10^{-4}$` | `1.3348$` |
`1.5$` | `0.999999877$` | `2.461228\times10^{-7}$` | `1.3334$` |
`2.0$` | `0.9999999997$` | `6.023522\times10^{-10}$` | `1.3366$` |

**`[T]$ 自检恒等式：`\mathrm{Var}(q_P)=1-\langle q_P\rangle^2$`（因 `q_P^2\equiv1$`）。六项全部逐位吻合。**

**`[T]$ `\beta\ge1.0$` 时 `S_s/\mathrm{Var}\to4/3$`。**

### 12.17 【`[T]`】数值纪律（`CF41`、`CF53`）

**`[T]$ 两条免费自检，以后每次必用：**
1. **`\mathrm{Var}(q_P)=1-\langle q_P\rangle^2$`（`Z_2$` 的 `\cos$` 约定）；**
2. **`\lambda_0$` 与 `CF5$` 的 `\ln T_{\max}\approx3\beta N_s$` 对比（`(2,2,2)$` 上 `\beta\in[0.7,1.0]$` 实测率 `23.8$` vs `24$`）。**

**`[T]$ 已作废的数值：`CF35$`/`CF36$`（基态污染）、`CF52$`（`F$` 与 `\beta$` 不匹配）、`CF20$`/`CF21$`（退化格点 + `m_{\rm dom}$` 歧义）。**

### 12.18 【`[T]`】C-2 的最终形式（`CF40`/`CF46`/`CF47`）

**`[T]$ 三种误读已排除：`-\ln\lambda_2(T)$`（`L$`-依赖 2.5–17.6 倍）、`\lambda_2(\hat T)$`（toron 连续谱聚点）、`\chi_L$`（正负抵消，不含 `m$`）。**

**`[T]$ 唯一正确的靶：**

$$\big|\langle q_xq_y\rangle-\langle q_x\rangle\langle q_y\rangle\big|\le C\,e^{-m|x-y|},\quad |x-y|\ll L,\quad\forall\beta\ge\beta_0$$

**`[T]$ Källén–Lehmann：`m=\inf\mathrm{supp}\,d\mu$`，`\hat C(k)=\int d\mu/(\lambda+\hat k^2)$`。**

**`[T]$ `\chi_L=\int d\mu/\lambda\le1$` **在结构上不能排除** `m=0$`（例：`d\mu\sim\lambda e^{-\lambda}d\lambda$` 使 `\chi$` 有限而 `m=0$`）。**

**`[T]$ `FORK4$` 的 (Q)：`\hat C(k)\le\hat C(0)$` 方向正确但强度差 `L^2$` 因子 —— 需 `\hat C(2\pi/L)\le\hat C(0)(1-\delta_L)$` 且 `\delta_L\gtrsim m^2L^2/4\pi^2$`。**

**`[T]$ ⇒ 缺的一步 = **弱耦合的指数聚类**，且必须是 `\beta$`-一致的下界（现有资产全是上界）。**

### 12.19 【`[T]`】CF55–CF59：`Z_2$` 的关联结构与其局限（第 100–104 轮）

**`[T]$ `CF55$` 的解析推导：`\beta\to\infty$` 时**

$$\frac{\mathrm{Cov}(A,B)}{\mathrm{Var}}=\frac{|A\cap B|}{|A|}=\frac{k}{4}$$

**`[T]$ 推导：单激发近似下 `\langle q_A\rangle=1-8\epsilon$`、`\langle q_Aq_B\rangle=1-8\epsilon+4k\epsilon$`、`\mathrm{Var}=16\epsilon$`（`\epsilon=w_1/w_0$`）。**

**`[C]$ 与 `CF54$ 实测（`1,\ 1/2,\ 1/4,\ 0$`）逐值吻合。**

**`[T]$ ⇒ 大 `\beta$` 的 `Z_2$` 关联是**接触项**（`\mathrm{Cov}=0$` 当 `d\ge\sqrt3$`），**不是**指数衰减 ⇒ 无质量信息。**

**`[T]$ `CF59$：等时切片的傅里叶和 `S(\mathbf k)$` 对 `\mathbf k=(\pi,\pi,0),(\pi,\pi,\pi)$` **为负**（三个 `\beta$` 全部）。**

**`[T]$ 这不违反反射正性 —— `\hat C(k)\ge0$` 是**四维**求和的性质，等时切片可以不负。**

**`[T]$ ⇒ 任何只用等时切片的论证（含已撤回的 `CF52$`）不足以检验 (Q)。**

### 12.20 【`[T]`】第 312 轮定理的独立核验（`CF58`）

**`[T]$ 第 1–113 行的证明链正确；第 66 行 `\frac{d\langle Q^{(A)}\rangle}{d\beta}\ge0$` 与第 72/74 行一致 ⇒ `CF16$ 的「符号不一致」疑问**解除**。**

**`[T]$ 第 160 行有一处**笔误**：写 `\chi_L=-\frac{1}{L^4}\frac{d\langle Q\rangle}{d\beta}$`，但第 66 行说该导数为 `+L^4\sum_BM_{AB}\ge0$`。**

**`[T]$ 正确关系：`\frac{1}{L^4}\frac{d\langle Q^{(A)}\rangle}{d\beta}=\sum_BM_{AB}=\chi_L+\sum_{B\ne A}M_{AB}\ge\chi_L$`。**

**`[T]$ 影响：仅汇总段的表述；`\chi_L\le1$` 的证明（第 54–113 行）**不受影响**。**

**`[T]$ 按 §6.1.2 未直接改他人文件 —— 记录待主对话更正。**

**`[T]$ 第 37 行明写 (Q)：`\hat C_L(k)\le\hat C_L(0)$` ✓ ⇒ `CF46$ 的引用正确。**

### 12.21 【`[T]`】CF56：为什么一切有限体积都够不到 `SU(2)$`

**`[T]$ `\xi_{\rm lat}\sim e^{2.6917\beta}$`；`\beta=2.3$` 时 `\xi\approx325$`，而可算的 `L=2$` ⇒ `L/\xi\approx6\times10^{-3}$`。**

**`[T]$ 且 `0.3715=1/2.6917$`，与 `FORK5-R6$` 的 `\beta_*(L)=0.3715\ln L$` **完全一致** —— 两条独立路线给出同一堵墙。**

**`[T]$ `Z_2$` 相反（`b_0=0$` ⇒ `\xi$` 不指数大）⇒ `L=2$` 上 `L\gg\xi$` 可测。**

**`[T]$ ⇒ 两个模型在有限体积上行为定性相反；`Z_q$` 不能模拟 `SU(2)$` 的标度区。**

### 12.22 【索引】CF1–CF61 完整清单（构造性场论路线，第 34–106 轮）

| 文件 | 一句话 | 判 |
|---|---|---|
`CF1` | C-1 反射正性 = Osterwalder–Seiler 1978，非待证 | `[T]` |
`CF2` | 物理质量 `=-\ln\lambda_2(\hat T)` | `[T]` |
`CF3` | `\lambda_2(\hat T)\le\lambda_2(T)$（CF2 §3 方向曾写反，此处为更正） | `[T]` |
`CF4` | CF3 的三选一矛盾来自重叠截断，撤回后消失 | `[T]` |
`CF5` | `\ln\mathcal K=\beta\sqrt{W^2+V^2}+O(\ln\beta)$；`\ln K\approx\beta\sum_x\sqrt{W^2+V^2}$ | `[T]`/`[C]` |
`CF6` | 全作用量非凸 ⇒ 凸性给不出谱界 | `[T]` |
`CF7` | `-\ln\lambda_2(T)$` 指数小（`Z_2$` 4D）；`R196$` 的 `1/\beta$` 是单链值 | `[C]`/`[T]` |
`CF8` | 单链翻转的代数估计 `\Delta\in[8,12]$` | `[T]` 撤回（`CF10`） |
`CF9` | `(2,1,1)$` 的 `\Sigma$` 只有 3 个值，太粗 | `[C]` |
`CF10` | `Z_2$` 4D 最低激发 = 平坦扇区（8 点 toron） | `[T]` |
`CF11` | `SU(2)$` 的平坦扇区 = `SU(2)^3$`（9 维连续统） | `[T]` |
`CF12` | 平坦模量给 `O(\theta^2)$` 无能隙方向（toron） | `[T]` |
`CF13` | toron 对关联是 `O(L^{-3})$`（**仅连续群**，见 `CF45`/`CF51`） | `[T]` |
`CF14` | 易感率路线判死（**理由已由 `CF17$ 撤回**） | `[T]` 撤回 |
`CF15`/`CF16` | 内部矛盾的追问（`CF17$ 撤回，`CF58$ 解除符号疑问） | `[T]` 撤回 |
`CF17` | `\chi_L$` 的实测 `\approx0.03$`-`0.09$`；`\xi^4$` 标度错 | `[T]` |
`CF18`/`CF19` | 变分法**未**绕开 125 维装配（未投影 `\varphi_1$`） | `[T]` 撤回 |
`CF20` | `Z_q$` 4D（`\cos$` 约定）首组数据；`FORK5$` 的约定不匹配 `SU(2)$` | `[C]` |
`CF21` | `q=4$` 数据，`c$` 非单调 | `[C]`，`c$` 后由 `CF43$ 撤回 |
`CF22` | 谱隙的 `\beta$`-斜率随 `L$` 变 2.5–17.6 倍 ⇒ 谱路线判死 | `[T]` |
`CF23` | 关联拟合因 `T$` 有负本征值而无效 | `[T]` |
`CF24` | `q_P$` 与前 9 个激发正交（后被 `CF29$ 更正为"只对 `k\le9$"） | `[T]` 部分撤回 |
`CF25` | 正交性在一切 `\beta$` 成立 | `[T]`，由 `CF29$ 更正 |
`CF26` | `(2,1,1)$`/`(2,2,1)$` 的自环退化（`2/6$`、`4/12$` plaquette 平凡） | `[T]` |
`CF27` | `Q_8$`/`S_3$` 的非交换格点不可行（内存） | `[T]`，`CF33$ 部分修正 |
`CF28` | `CF24$` 用的是非退化 plaquette ⇒ 正交性不是伪影 | `[T]` |
`CF29` | 主导耦合模在 `k=10$`；`m=2.6635$`（1% 吻合） | `[C]`，`CF30$ 撤回吻合 |
`CF30` | `m(\beta)$` 是一条穿过 `2.6917$` 的曲线 | `[T]` |
`CF31` | `m_{\rm dom}$` 比谱隙 `L$`-稳定 | `[C]` |
`CF32` | 正确的长程质量定义 `m=-\ln\max\{\lambda_k:c_k\ne0\}$ | `[T]` |
`CF33` | `Z_2$` 的 `K$` 是 XOR-卷积 ⇒ WHT ⇒ `(2,2,2)$` 可行 | `[T]` |
`CF34` | `(2,2,2)$` 打通（`70$` 秒、`2$` GB） | `[T]` |
`CF35` | `m_{\rm corr}$` 随 `L$` 降（`(2,2,2)$` 的数**已撤回**） | `[T]` 撤回 |
`CF36` | `L$`-依赖随 `\beta$` 变号（`(2,2,2)$` 的数**已撤回**） | `[T]` 撤回 |
`CF37` | `\beta=1.0$` 三点 U 形；`(2,2,1)$` 的 `3.4292$` 是稠密 float64 可信 | `[C]` |
`CF38` | 自旋网络枚举独立确认 `d=125$`、`d=6287$` | `[T]`/`[C]` |
`CF39` | `j\le\frac12$` 截断把 `SU(2)$` 塌成量子比特（`q_\ell=\sigma_x$`） | `[T]` |
`CF40` | C-2 的精确形状；缺的是弱耦合指数聚类 | `[T]` |
`CF41` | 关联函数的基态污染；`CF35`/`CF36` 的数撤回 | `[T]` |
`CF42` | `(2,2,2)$` 的"真谱隙"`1.996$`（`\beta=0.3$`）、`0.1508$`（`0.5$`） | `[C]` |
`CF43` | `Z_2$` 的谱隙 `\sim e^{-9\beta}$`；`Z_q$` 不能检验 `(I3f)$` | `[C]`/`[T]` |
`CF44` | 谱隙是 8 重 toron 简并，不是质量 | `[T]` |
`CF45` | `CF13$` 的 `O(L^{-3})$` 对离散群不成立 | `[T]` |
`CF46` | `FORK4$` 的 (Q) 差一个 `L^2$` 因子 | `[T]` |
`CF47` | KL 表述：`m\gt0\iff d\mu$` 在 `0$` 无原子 | `[T]` |
`CF48` | `\|v\|=\sqrt{\mathrm{Var}(q_P)}$；弱耦合 `\mathrm{Var}\to0$` | `[T]`/`[C]` |
`CF49` | 撤回 `CF48$ §4（`\mathrm{Var}\cdot\xi^4$`） | `[T]` 撤回 |
`CF50` | 更正 `CF49$ §3 的算术（`\mathrm{Var}\le1-\langle q\rangle^2$`） | `[T]` |
`CF51` | `q_P$` 对 toron 不敏感 ⇒ 关联是干净探针；更正 `CF45$ | `[T]` |
`CF52` | 实空间关联（`F$` 与 `\beta$` 不匹配，**全部撤回**） | `[T]` 撤回 |
`CF53` | 撤回 `CF52$；`\mathrm{Var}=1-\langle q\rangle^2$` 是免费自检 | `[T]` |
`CF54` | `(2,2,2)$` 六点扫描（六项自检全过）+ 大 `\beta$` 运动学结构 | `[C]`/`[T]` |
`CF55` | `\mathrm{Cov}/\mathrm{Var}=|A\cap B|/4$` 的解析推导 | `[T]` |
`CF56` | `\xi_{\rm lat}\sim e^{2.6917\beta}$`；`L/\xi\approx6\times10^{-3}$`；`0.3715=1/2.6917$` | `[T]`/`[C]` |
`CF57` | 完整状态汇总 | `[T]` |
`CF58` | 第 312 轮定理核验；解除 `CF16$；发现第 160 行笔误 | `[T]` |
`CF59` | 等时切片不正定；`\hat C(k)\ge0$` 需四维求和 | `[T]` |
`CF60` | 四维 `\hat C$` 的 resolvent 被近简并堵死 | `[T]` |
`CF61` | 外部状态核查：Clay 仍未证（全部命中为 Zenodo 自发布） | `[C]` |

### 12.23 【`[T]`】CF62–CF64：`(Q)$` 判级协调 + **一条 18 轮的自我更正**（第 107–109 轮）

**`[T]$ `CF62$：`(Q)$` 的判级在项目内有三种记载。第 312/320/331 轮**三处一致**说 `[T]$`（固定单取向）；`DISTANCE-to-usable.md$` 的 `[U]$` 是**旧快照**。第 331 轮的机制：`\mu\in\{0,1\}$` 用 Lemma 14.2（`q$` 是插入）、`\mu\in\{2,3\}$` 用 Lemma 14.1（`q$` 是乘法算子）。clover 版 (Q) 仍 `[U]$`。**

**`[T]$ `CF64$：**撤回 `CF46$–`CF63$ 的"缺口刻画"**。**

**`[T]$ 理由：`\xi\gg L$` 时 `\Gamma(z)$` 在格点上近似常数 ⇒ `\delta_L=\langle1-\cos(2\pi z_1/L)\rangle=1$`。**

**`[T]$ ⇒ `CF46$ 的 `\delta_L\gtrsim m^2L^2/4\pi^2$` 只等价于 `m\lesssim2\pi/L$` —— 是**上界**，不是下界。**

**`[T]$ ⇒ `CF46$/`CF63$ 的"量化"与 `FORK5-R6$` 的墙 `\beta_*=0.3715\ln L$` 是**同一句话**。**

**`[T]$ 判别准则（新增，硬规则）：**

> **若一个靶量只用到 `|z|\lesssim L$` 的 `\Gamma(z)$`，它不能刻画质量隙。**

**`[T]$ C-2 需要 `|z|\to\infty$` 的渐近；`L=\infty$` 不可省。**

**`[T]$ `CF40$ §3 的表述（缺弱耦合指数聚类）**保留** —— 它是正确的靶。**

### 12.24 【`[T]`】CF64–CF71：**一整段（22 轮）的自我更正链**（第 85–91 轮）

**`[T]$ **起点**：`CF46$ 试图用 `\hat C(2\pi/L)$` 的缺口 `\delta_L$` 量化质量隙。**

**`[T]$ **`CF64$**：`\xi\gg L$` 时 `\Gamma(z)$` 在格点上近似常数 ⇒ `\delta_L\to1$` ⇒ `CF46$ 的 `\delta_L\gtrsim m^2L^2/4\pi^2$` 只等价于 `m\lesssim2\pi/L$` —— **上界**，且与 `FORK5-R6$` 的墙同一句话。**

**`[T]$ **判别准则（新增，硬规则）**：若一个靶量只用到 `|z|\lesssim L$` 的 `\Gamma(z)$`，它不能刻画质量隙。**

**`[T]$ **`CF65$**：谱测度语言下，所有"正幂"资产（`\chi_L$`、`\mathrm{Var}$`、`M_{AB}$`、`Hess$`、`\sum T^t$`）都只给 `m$` 的上界。要下界需 `T^{-1}$` 型量。**

**`[T]$ **`CF66$**：`\langle q,T^{-2}q\rangle=\langle M_f^{-1}q,K^{-2}M_f^{-1}q\rangle$`。机制 = 大作用量与差重叠的反相关。**

**`[T]$ **`CF67$**：直接估计比真值大 `e^{186\beta}$`（`L=2$`）⇒ 定量不可行。**

**`[T]$ **`CF68$（最根本）**：`CF47$ 的 KL 表示 `\hat C(k)=\int d\mu/(\lambda+\hat k^2)$` **在格点上不成立** —— 那里的 `\lambda$` 是**转移矩阵本征值**，不是质量平方。检验：单模 `d\mu=c^2\delta_\lambda$` 给 `\chi/\int d\mu/\lambda^2=\lambda$`，而物理的 `m=-\ln\lambda$` ⇒ 只在孤立点相等（例：`\lambda=0.0684$` 时差 `105$` 倍）。**

**`[T]$ ⇒ **撤回 `CF46`/`CF47`/`CF63`/`CF65`/`CF66`/`CF67` 的定量内容**。**

**`[T]$ **保留**：`CF64$ 的判别准则（不依赖 KL）。**

**`[T]$ **`CF69$**：格点上正确的恒等式 `\hat C(0)=\sum_kc_k^2\coth(m_k/2)$` ⇒ `m\ge2c_{k_*}^2/\chi_L$`（`[T]`）。**

**`[T]$ **`CF70$**：`Z_2$`、`\beta=0.5$` 实测 `c_{10}^2/\mathrm{Var}=0.500$`；但 `c^2\ge\frac12\mathrm{Var}$` 在 `SU(2)$` 大 `\beta$` 必失效（差 159 倍）。**

**`[T]$ **`CF71$（终点）**：`m\ge2c_{k_*}^2/\chi_L$` 恒等于 `m\times`（一个 `\le1$` 的份额）⇒ **vacuous**。若 `m\to0$`，该份额必 `\to0$`。⇒ `CF69`–`CF70$ 的靶是**同义反复**（`c_{k_*}^2$` 与 `\chi_L$` 通过 `\coth$` 恒等式绑定）。**

$$\boxed{\ \textbf{⇒ 净结果：这一整段把"缺口"从 }CF46\ \textbf{挪到 }CF71\ \textbf{并证明所有中间形式都是同义反复或上界}\ }$$

**`[T]$ 唯一还有信息的方向：`c_{k_*}^2$` 的**绝对**下界，且不能通过与 `\chi_L$` 的比值。未做。**

### 12.25 【`[T]`】CF72–CF74：`T^{-1}$` 路线的定量判死 + 一条可否证的预言（第 92–94 轮）

**`[T]$ `CF72$`：`K$` 的对角元 `=\mathcal K(3,0)^{N_s}$` 与构型**无关**（因 `V=U$` 时 overlap `=1$`）。⇒ 对角近似给 `\|\psi\|^2/D^2\sim e^{12\beta L^4}$`，**无抵消**。抵消必须来自 `K^{-1}$` 的非对角项。**

**`[T]$ `CF73$`（决定性）：实测 `\rho:=\langle\psi,K\psi\rangle/(\|\psi\|^2D)$`：**

| `\beta$` | `\rho$` |
|---|---|
`0.5$` | `1.185\times10^{3}$` |
`1.0$` | `1.225\times10^{-1}$` |
`2.0$` | `8.380\times10^{-9}$` |

**`[C]$ `\ln\rho$` 的斜率 `-18.35$`、`-16.50$` ⇒ `\rho\sim e^{-17\beta}$`。**

**`[T]$ ⇒ `K^{-1}$` **放大**而非抵消：`\langle\psi,K^{-2}\psi\rangle\sim e^{12\beta L^4+34\beta}$`，需要 `e^{5.38\beta}$` ⇒ **差 `e^{221\beta}$（`L=2$`）**。**

**`[T]$ 机制：`\psi=e^{\beta\mathcal S/2}q$` 的支集在**大 `\mathcal S$`**（空间不平坦），`K$` 的核在**重叠好**处（时间平坦）—— 在 `(2,2,2)$` 上不重叠。**

**`[T]$ ⇒ `CF66$ §3 的"独立自由度"猜想**被数据否定**（是**正**的分离）。**

**`[T]$ `CF74$`：**
1. **`q_P$` 对 `SU(2)$` 的 toron 也不敏感（平坦 ⇒ `q_P=1$`）⇒ `m$` 是**第一个非 toron 模**的隙；全谱隙（toron）更小，界 vacuous。**
2. **一致性：`c_{k_*}^2\le m\chi_L/2$`；`\beta=2.5$`、`\chi_L=0.09315$`、`m=1.20\times10^{-3}$` ⇒ `c_{k_*}^2\lesssim5.6\times10^{-5}$`。**
3. **微扰估计 `c^2\sim\beta^{-2}=0.16$` 差 `2900$` 倍 ⇒ 胶球在弱耦合处是**稀薄**激发。**

**`[C]$ 可否证的预言：`c_{k_*}^2\lesssim5.6\times10^{-5}$`（`\beta=2.5$`）。若实测远大于此 ⇒ 第 312 轮的 `(Q)$` 或 `\chi_L\le1$` 有问题。**

**`[T]$ ⇒ `CF69`/`CF71$ 的"剩余靶"（`c^2/\chi_L$` 的下界）也是同义反复（`c^2$` 本身 `\sim m$`）。**

### 12.26 【`[T]`】构造性场论路线的**最终方向图**（第 94 轮）

| 方向 | 为什么不行 |
|---|---|
**正幂资产**（`\chi_L$`、`\mathrm{Var}$`、`M_{AB}$`、`\mathrm{Hess}$`、`\sum T^t$`、红外界） | **只给 `m$` 的上界**（`CF65`） |
**`T^{-1}$` 型**（`K^{-2}$`、Duhamel） | **差 `e^{221\beta}$`，方向反**（`CF73`） |
**`c^2/\chi_L$` 型** | **同义反复**（`CF71`/`CF74`） |
**谱路线** | **toron**（`CF44`） |
**`Z_q$` 数值** | **三个独立障碍**（`CF43`/`CF55`/`CF60`） |
**`SU(2)$` 精确对角化** | **`j\le\frac12$` 塌成量子比特**（`CF39`） |
**只含 `|z|\lesssim L$` 的靶量** | **`\xi\gg L$` 时看不出衰减**（`CF64`） |

**`[U]$ 真正的剩余靶：一个量 `Q$` 满足 `m\ge Q$` 且 `\lim\frac{\ln Q}{\beta}=-2.6917$`，且**不属于**上表的任何一类。未找到。**

### 12.27 【`[T]`】CF75–CF78：一条自查更正 + `SU(2)$` 截断路线的**严格**闭合（第 95–98 轮）

**`[T]$ `CF75$ 是**重复推导**：分叉 2 第 6 轮已做同一更正（`FORK-COORDINATION.md` 第 54 行、`C2-SCALING-THETA-A.md` §1）。**已降级为引用**，并在 `FORK-COORDINATION.md` 登记（`AGENTS.md` §6.1.2）。**

**`[T]$ 教训：动手前必须先读 `FORK-COORDINATION.md` 头部表 + 各分叉最近 2 份交付（`AGENTS.md` §6.1.3）。本线在 `CF75$ 上违反了这一条。**

**`[T]$ `CF77$：2D Ising 的 `[T]` 验证**不能**外推到 AF。**
- **2D Ising：`a=\varepsilon$` 是独立控制参数、`\beta$` 固定 ⇒ `a$` 与 `\beta$` 无函数关系；**
- **AF：`a(\beta)\sim e^{-\beta/(8b_0)}$`，`a$` **是** `\beta$` 的指数函数；**
- **固定 `V$` + AF ⇒ `m\sim c/\beta$` ⇒ `m_{\rm phys}=(c/\beta)/a\to\infty$` ⇒ 平凡；**
- **⇒ 非微扰机制只剩 RG；且 RG 的累积 `\beta_N=\beta+N b_0\ln b$` 自动给 `a\sim e^{-\beta/b_0}$` —— 这是 `1/(8b_0)=2.6917$` 的**来源**。**

**`[T]$ `CF78$（严格）：`\chi_{1/2}$` 在 `j$`-基下**纯非对角**。**

**`[T]$ Peter–Weyl：`L^2(SU(2))=\bigoplus_j(V_j\otimes V_j^*)$`；乘法 `\chi_{1/2}$` 把 `V_j\otimes V_j^*$` 映入 `\bigoplus_{j'\in j\otimes\frac12}$`，而 `j\otimes\frac12=(j-\frac12)\oplus(j+\frac12)$` ⇒ `\chi_{1/2}: j\leftrightarrow j\pm\frac12$`，**对角元 `=0$`**。**

**`[T]$ ⇒ 任何 `j\le J$` 截断的 `\chi_{1/2}$` 是块反对角 `\begin{pmatrix}0&A\\A^\dagger&0\end{pmatrix}$` ⇒ 谱**有限且关于 `0$` 对称**，**没有** `[-1,1]$` 的连续部分。**

**`[T]$ 而真谱是 `\{\cos(\theta/2)\}=[-1,1]$`（连续）。**

$$\boxed{\ \textbf{[T] ⇒ }SU(2)\ \textbf{的任何 }j\le J\ \textbf{截断都\textbf{不忠实};\quad 精确对角化路线\textbf{严格}闭合}\ }$$

**`[T]$ `CF39$` 的数值观察（谱 `\pm1,0,0,0$`）是这条定理的**特例**（`J=\frac12$`、`N=2$`）。**

### 12.28 【`[T]`】CF79–CF80：**第 312 轮定理的求和规则被误述** + `CF55$` 的精确结构与适用窗（第 99–101 轮）

> **⚠️ 本线已按 §6.3 停手登记（见 `FORK-COORDINATION.md` 头部表 + 文末投票记录）。以下两条在登记后仍属本线 scope（勘误 + `CF55`）。**

**`[T]$ `CF79$（勘误）：`THEOREM-machine-closed.md$` 第 **156/158/160/162/171** 行都说 `\int_0^\infty\chi_L\,d\beta=1$`。但证明链（第 78 行）给的是**

$$\int_0^\infty\sum_BM_{A_0B}\,d\beta=1,\qquad \chi_L=M_{A_0A_0}\ \textbf{只是其中一项}$$

**`[T]$ 由第 95 行实测 `\min_{A\ne B}M_{AB}=+6.24\times10^{-3}\gt0$` ⇒ `\sum_{B\ne A_0}M_{A_0B}\ge3.12\times10^{-2}$ ⇒**

$$\int_0^\infty\chi_L\,d\beta\ \le\ 1-3.12\times10^{-2}\ \lt\ 1\qquad\textbf{严格}$$

**`[T]$ **核心不等式 `\chi_L\le1$`（第 109/113 行）不受影响**（由第 105 行非严格不等式直接得到）；受损的是第 7 节对"求和规则"的描述。**

**`[T]$ `CF58$ 原只报第 160 行的负号，漏了第 158 行的散文（"导数的**相反数**"、"总质量为 1$"）与第 171 行的状态表。**

**`[T]$ **新可算量**：`\delta_{\rm SR}(L,\beta):=1-\int_0^\infty\chi_L\,d\beta=\sum_{B\ne A_0}\int M_{A_0B}\,d\beta\gt0$`（取向间耦合总量）。`[U]$` 其 `L$`-依赖。**

---

**`[C]$ `CF80$（`CF55$ 的精确结构）：`\beta=1.0$`、`(2,2,2)$`、按 `k=|A\cap B|$` 分组：**

| `k$` | 个数 | `\mathrm{Cov}/\mathrm{Var}$` | 类内散度 |
|---|---|---|---|
`2$` | `2$` | `4.99544\times10^{-1}$` | **`7\times10^{-7}$`** |
`1$` | `8$` | `2.41403\times10^{-1}$` | **`1.5\times10^{-6}$`** |
`0$` | `13$` | `1.49\times10^{-4}$`–`3.44\times10^{-2}$` | **`2.3\times10^{2}$` 倍** |

**`[C]$ ⇒ `k\ge1$` 的类内**精确均匀**（`\beta=0.3,\ 0.5,\ 1.0$` 三点）；`k=0$` 类**不均匀**（几何相关）。**

**`[T]$ ⇒ `CF55$ §3 的 `k/4$` 应写成**渐近**：`\mathrm{Cov}/\mathrm{Var}=\frac{k}{4}(1+O(\beta^{-1}))$`。**

**`[C]$ `O(\beta^{-1})$` 系数：`k=1$` 时 `\approx-3.44$`、`k=2$` 时 `\approx-0.091$`（`\beta=1$`）—— 两者差 `38$` 倍 ⇒ `\mathrm{Cov}$` 对 `k$` **非线性**。**

**`[T]$ **适用窗**：`\beta\le0.5$` 远离渐近（`k=1$` 差 `-22\%$`）；`\beta\ge2.0$` 受浮点相消限制（`\mathrm{Var}=6.02\times10^{-10}$`，`\mathrm{Cov}$` 由 `1-\langle q\rangle^2$` 相减）。**最佳验证窗 = `\beta\in[1.0,\ 1.5]$`。**
