> goal `clay-2bb-closure` · 第 220 轮 · 2026-12-12
> 状态: `[T]`（档案与复用审计基准件，严格按仓库实存文件与 `INDEX-CANONICAL.md §3` 核定） · 前置: `docs/INDEX-CANONICAL.md`, `docs/CLAY-GREEK-SYMBOL-REGISTRY.md`, `docs/C3B-MASTER-PROOF.md`, `docs/PILLAR1-MASTER-PROOF.md`
> 声明：本文件正式裁定仓库中所有历史论文、四卷本专著（v2.0）与早期草稿的**可用性、可复用模块、已失效/禁用部分及接缝重审清单**。**严禁**将标记为「不可用 / 已取代」的旧跨窗宣称直接用于投稿或作为当前证明依据。`LEAN_DIFF_COUNT = 0`（Lean 4 保持暂停）。

# 关键审计文档：历史论文与专著可用性总清单（可用 · 部分可用 · 已不可用）

> **强制双口径恒等式 `[T]`（`p2_r1027`）**：
> $$\beta_{\mathrm{Vol1}} \equiv 2\,\beta_{\mathrm{fcrt}} \qquad \big(u_{1/2} = e^{-3/(2\beta_{\mathrm{Vol1}})} = e^{-3/(4\beta_{\mathrm{fcrt}})},\quad \phi''(0) = \beta_{\mathrm{Vol1}} - \tfrac{1}{3} = 2\beta_{\mathrm{fcrt}} - \tfrac{1}{3}\big).$$
> 当前阶段 1 核心未闭合交叉窗：`OBS2-31 = 0.7420_Vol1 (0.3710_fcrt)` ↔ `UVM-35 = 5.4000_Vol1 (2.7000_fcrt)`。

---

## 一、核心裁定总览（一表看全）

| 历史论文 / 专著 / 文档 | 仓库路径 | 对应 `Ϟ`-体系环节 | 总体评级 | 核心结论（一句话） |
| :--- | :--- | :---: | :---: | :--- |
| **Vol III：连续极限、OS 公理与非平凡性**（41 页）+ **`C3B-MASTER-PROOF.md`** | `paper/ym4d_su2_continuum/`<br>`docs/C3B-MASTER-PROOF.md`<br>`lean/C3B/*.lean` (4 模块) | **`ϒ` · `ϼ`** | **🟢 高度可用**<br>（主力继承 80%+） | `(GD₁)`、`(UM-ii)`、`OS0–OS3`、`O(4)` 旋转恢复、无条件非平凡性 `(NT)/(SW)` 与 `I1` 转移接口均已 `[T]`；仅需在阶段 2 换接新 `2B-B` 上游并核对热核/Wilson 接缝。 |
| **柱 1 UV 多尺度涂抹 RG 总证明** + **Vol II 前半部（`v2_sec02–05`）** | `docs/PILLAR1-MASTER-PROOF.md`<br>`paper/ym4d_vol2_uv_bkar_wall_ab/`<br>`lean/Pillar1/*.lean` (7 模块) | **`Ϝ`**（UV 端） | **🟡 半部高价值可用**<br>（前半可用，后半废止） | `v2_sec02–05`（`H_4` 唯一性、`51/121` 两圈标度、Combes–Thomas、自洽 `KoteckyPreiss.lean`、大场 `R`-操作、零损失提升）高度可用；**`v2_sec06`（旧 Wall A/B 跨窗闭合）已不可用**，由新 `Ϙ–Ϗ` 取代。 |
| **Vol I：四卷本总合成专著**（43 页） | `paper/ym4d_clay_general_g/` | **`Ͳ · Ϳ · ϶`**（局部） | **🟡 仅局部模块可用**<br>（整篇不可直接用） | **热核 OS2 底座（`sec02`/`appA`）、纯强耦合 IR 锚（`sec06` 定理 6.1–6.2）、Bessel/Watson 区间界（`appD`）、`OS0'/OS4` 框架（`appE`）可用**；全轴 `Wall A/B` 闭合与「全部 17 群无条件闭环」主宣称**已不可用**，必须重写。 |
| **Vol IV：李群几何、酸测与 Lean 图谱**（17 页） | `paper/ym4d_vol4_lie_acid_formal/` | **`϶ · Ϸ · Ͽ`**（局部） | **🟡 前半可用，后半重写** | 9 族 Cartan–Killing 几何图谱（`v4_sec02`）与 Menotti–Onofri 热核谱分析（`v4_sec03`）可用；旧 94-模块 Lean 清单（`v4_sec05/appA`）、旧证书表（`appB`）与全轴闭合宣称**已过时/不可用**。 |
| **独立专项 `[T]` 证明文档** | `docs/PROOF-C-INFINITY-EXACT.md`<br>`docs/NOTE-gap-clustering-reduction.md`<br>`docs/FORK2-CLEAN-STATE.md` | 辅助引理 / 装配 | **🟢 局部精确引理可用** | $C_\infty = 1/4 - 1/\pi^2$ 精确证明、质量隙 $\iff$ 聚类归约定理 A/B'、九步条件装配框架全部 `[T]`，可按需直接引用。 |
| **Companion $\mathrm{SU}(2)$ 概览**（20 页） | `paper/ym4d_su2_mass_gap/` | 旧总览 | **🔴 已不可用** | 叙事与证明链建立在旧 `Wall A/B` 跨窗宣称之上，整体废止，阶段 4 需重写。 |
| **四卷本 v2.0 打包发布件 & 投稿信** | `release/Clay_YangMills_FourVolume_Monograph_Suite_v2.0*`<br>`paper/CMP_SUBMISSION_COVER_LETTER.txt` | 历史打包快照 | **🔴 禁止用于投稿** | 仅作历史归档留存，严禁直接投稿或对外宣称交叉窗已按旧 `R479` 闭合。 |
| **早期迭代论文目录与单篇草稿** | `docs/paper`, `docs/paper-v2..v7`, `docs/paper-final`, `docs/paper-c2-conditional`, `docs/paper-ym-chain`, `docs/yang-mills-papers-r176..r178*` | 早期历史稿 | **🔴 全部已不可用** | 含旧口径、旧条件假设及大量已被 `INDEX-CANONICAL.md §3` 撤回的 40 条历史结论，彻底封存禁止引用。 |
| **早期独立专题短文** | `docs/PAPER-CPB-CLOSURE*.md/.pdf`<br>`docs/PAPER-GEVP-VACUUM*.md/.pdf`<br>`docs/PAPER-hs-hodge-reduction.md` | 早期局部工具 | **🟠 仅作技术参考** | 局部算子/GEVP/Hodge 推导可作灵感参考，**不进入**当前 `Ϟ`-主证明链。 |

---

## 二、逐篇拆解：哪些部分仍可用 vs 哪些部分必须废弃/改写

### 1. 🟢 `Vol III` 连续极限专著（`paper/ym4d_su2_continuum/`）与 `docs/C3B-MASTER-PROOF.md`
**状态：整套历史论文中最核心、保值率最高的资产（直接承载 `ϒ` + `ϼ`）。**

- **✅ 明确可用部分（已 `[T]`，配套 `lean/C3B/*.lean` 4 模块 19 定理 `0 sorry`）**：
  1. **`sec3_geodesic_block.tex` & `sec4_gd1_multiscale.tex`**：单步全振幅 $SU(2)$ 测地块控（消灭中场区）、二进 Littlewood–Paley $H^{-1}$ 源金字塔、落点紧致 Hoeffding $\implies$ 全局高斯控制 **`(GD₁)`**（消除外部黑箱 `ext-UV`）。
  2. **`sec5_moments_tightness.tex`**：全阶 $H^{-1-\epsilon}_{\mathrm{loc}}$ 一致矩界 **`(UM-ii)`** 与分布空间紧致性。
  3. **`sec6_gi_algebra_os_i8.tex`**：沿规定次序 $\lim_{a\to 0}\circ\lim_{L\to\infty}$ 抽出规范固定势与规范不变代数 $\mathcal{A}^{\mathrm{GI}}$ 的共同子列极限；严格继承 **`OS0 / OS0' / OS2 / OS3`**、两物识别 **`I8-d`** 与规范无关性 **`I8-e`**。
  4. **`sec7_o4_restoration.tex`**：由 $H_4$ 维数-4 唯一性 + 维数-6 $b^{-2}$ 收缩 + 双尺度对比证毕完整 **`O(4)` 连续旋转不变性恢复**（`(H-rot)` / `C-4b`）。
  5. **`sec8_nontriviality_nt.tex` & `C3B-MASTER-PROOF.md §1–§2`**：裸格点 $b^K$-立方块棋盘格 + 柱 1 全局 Peierls $\implies$ `$L_c$`-一致局部大场超指数抑制；尺度 $k_1 = K(\beta) - r_0$ 空间偶极子试验态 $D^{(k_1)}$ 无条件导出 **物理非平凡性上界 `(NT)`**（$m_{\mathrm{phys}}^{\mathrm{cont}} \le C_{\mathrm{NT}} < \infty$）与 **`0^{++}` 谱权下界 `(SW)`**（**不依赖柱 2 / `2B-B`！**）。
  6. **`sec10_gap_transfer.tex` & `lean/C3B/ContinuumGapTransfer.lean`**：显式即插即用接口 **`I1`**——一旦上游交付 $m_{\mathrm{phys}}^{\mathrm{lat}}(\beta, L) \ge c_2 a(\beta)$（轨迹形），立得 $0 < c_2 \le m_{\mathrm{phys}}^{\mathrm{cont}} \le C_{\mathrm{NT}} < \infty$ 与 Wightman 质量隙重构。
- **❌ 不可照搬 / 阶段 2 必改接缝**：
  1. **`sec1_intro.tex` / `sec2_setup_interface.tex` 的上游引用**：不得再引用旧 `Wall A/B` 交叉窗闭合，必须改为对接当前全新 `2B-B` 非微扰机器组（`Ϙ · Ϡ · Ϛ · Ͷ · Ͱ · Ϻ · Ϗ`）。
  2. **热核作用量 `Ͳ` ↔ 裸 Wilson 作用量接缝**：`C3B-MASTER-PROOF.md` 与 `PILLAR1-MASTER-PROOF.md` 原文写于裸 Wilson 作用量，而当前 `2B-B`（`OBS2-31` / `UVM-35` / 奇层抽样）写于 Vol I 热核作用量且遵守双口径 $\beta_{\mathrm{Vol1}} \equiv 2\beta_{\mathrm{fcrt}}$；阶段 2 必须严格核验并补齐两种作用量在接口 `I1` 与柱 1 落点处的等价/衔接证明。
  3. **算符匹配 `(ME)`**：`C3B-MASTER-PROOF.md` 标头已诚实注明需对单 plaquette 裸通道 $m_L(Q_c)$ 与全谱物理质量隙 $m_{\mathrm{phys}}^{\mathrm{lat}}$ 的匹配 `(ME)` 保持清晰核验（当前 `2B-B` 目标即为全谱 $0^{++}$ 质量隙，阶段 2 须统一口径）。

---

### 2. 🟡 `PILLAR1-MASTER-PROOF.md` 与 `Vol II`（`paper/ym4d_vol2_uv_bkar_wall_ab/`）
**状态：UV 柱 1 半壁江山完全可用；旧中窗 `Wall A / Hard Wall B` 整段废止。**

- **✅ 明确可用部分（配套 `lean/Pillar1/*.lean` 7 模块 `0 sorry`）**：
  1. **`v2_sec02_h4_twoloop_pillar1.tex` & `PILLAR1-MASTER-PROOF.md §0–§3`**：全局光滑软涂抹核 $T_{b,\alpha,\beta}$、精确半群 $B_{b_1}^{\mathrm{avg}}\circ B_{b_2}^{\mathrm{avg}} = B_{b_1 b_2}^{\mathrm{avg}}$、`H_4` 维数-4 边际算符 1 维唯一性（`H4Invariance.lean`）、1-圈 `-8 b_0 \ln b` 与 2-圈方案不变性（`q = 51/121`）、双侧非渐近 2-圈停时标度 $c_- e^{\gamma^*\beta}\beta^{-51/121} \le b^{K(\beta)} \le c_+ e^{\gamma^*\beta}\beta^{-51/121}$（`TwoLoopTrajectory.lean`）、Combes–Thomas 指数衰减（`CombesThomas.lean`）、自洽 Kotecký–Preiss 聚合物收敛（`KoteckyPreiss.lean`，消除 `ext-CE3`）、无关算符 $b^{-2}$ 压缩、大场 Peierls `R`-操作再指数化与 UV 自由能稳定性。
  2. **`v2_sec03`–`v2_sec05` 中经 Lean 4 认证的通用基础工具**：精确 `12×12 → 4×4` Bochner–Feynman 对角化（作为 UV 侧工具）、BKAR 森林展开恒等式、Wick `:V_4:` 稳定性、零损失多尺度协方差提升框架（`I3B-2` / `OBS2-1`）——可在阶段 2 按实际需要择优复用。
- **❌ 明确已不可用部分（严禁继续引用）**：
  1. **`v2_sec06_wall_a_b_lifting.tex` 中的旧 `UV Wall A ([2.40, 200]) + Hard Wall B ([\beta_*, 2.40])` 跨窗下降表（`R479 / R477 / R476`、`p2_r479_unconditional_obs12345_master_cert.py` 等）**：该路线未能通过后续 R583–R1248 严苛红队审查与全 4/4 试金石非微扰交叉窗要求，**已整体废止**，彻底由当前新交叉窗机制（`Ϝ` 新 Wall 1 `FCRT-188n` + Wall 2a + 奇层抽样 `Ϙ · Ϡ · Ϛ · Ͷ · Ͱ · Ϻ · Ϗ`）替代。

---

### 3. 🟡 `Vol I` 总合成专著（`paper/ym4d_clay_general_g/`）
**状态：基础底座与附录模块可用；主干跨窗宣称与全群闭合声明已失效，阶段 4 必须整卷重铸。**

- **✅ 明确可用部分**：
  1. **`sec02_lie_thooft_heatkernel.tex` & `appA_heatkernel_hessian_general_g.tex`**：Menotti–Onofri 热核作用量定义、精确 `OS2` 反射正性（`Ͳ`）、热核无双井性质与一般群热核 Hessian 结构。
  2. **`sec06_full_axis_wall_a_b.tex` 的纯红外锚子节（Thm 6.1–6.2）**：连续-$G$ Peter–Weyl 1-链 Dobrushin 锚与零截断 4D 热核 Osterwalder–Seiler 锚（`Ϳ` 的一般群版本，与当前 `OBS2-31 = 0.7420_Vol1` / `OBS2-34 = 0.7460_Vol1` / `FCRT-IR14 = 0.7750_Vol1` 互补）。
  3. **`appD_lean_interval_bessel_watson.tex`**：Lean 4 `MeasureTheory` 修正 Bessel / Watson 区间界基础设施。
  4. **`appE_general_g_gd1_os_reconstruction.tex`**：`OS0'`（$s = 1/2 < 1$）、`OS4` 真空唯一性与一般群 `GD1` 接口架构（待阶段 2 核验每条前提）。
- **❌ 明确已不可用部分**：
  1. **`sec01` / `sec06`（除 IR 锚外）/ `sec08` / `sec08b` 中宣称“已无条件闭合全正实轴 `(0, +\infty)` 及全部 9 族 17 个紧单群 Clay 问题”的全部定理与表格**（特别是依赖 `Tier A/B/C`、`R479/R482` 旧跨窗下降的部分）。
  2. **任何混淆或未区分 `beta_Vol1` 与 `beta_fcrt`（`beta_Vol1 === 2 * beta_fcrt`）的数值对照表**。

---

### 4. 🟡 `Vol IV` 李群几何、酸测与 Lean 图谱（`paper/ym4d_vol4_lie_acid_formal/`）
- **✅ 明确可用部分**：
  - `v4_sec02_cartan_killing_atlas.tex`（9 族 Cartan–Killing 李群几何常数表、Milnor Ricci $\mathrm{Ric} = \frac12 h^\vee g$、Macdonald 体积、Casimir 与 Weyl 维数界 —— 阶段 2 审计 `϶` 的核心参考）；
  - `v4_sec03_heatkernel_vs_wilson.tex`（热核 vs 裸 Wilson 谱对比）；
  - `v4_sec04_adversarial_acid_ledger.tex` 的酸测方法论与早期撤回记录（须在阶段 4 补齐 Waves 1–220+ 全部新增 4/4 试金石与 `[NG]` 封存台账）。
- **❌ 明确已不可用部分**：
  - `v4_sec05_lean4_atlas.tex`、`v4_appA_complete_94_module_manifest.tex`、`v4_appB_deterministic_cert_manifest.tex`：反映的是旧版 94-模块体系与旧 `p2_r479..r486` 证书，**已过时**；须等阶段 3 完成全新全链 `0 sorry` Lean 4 形式化（`Ͽ`）后整体重写。

---

### 5. 🔴 彻底淘汰、严禁作为证明依据的历史文档清单

以下文件**仅保留作 Git 历史考据，严禁在阶段 2/3/4 中直接沿用或引用为 `[T]`**：

1. **`release/Clay_YangMills_FourVolume_Monograph_Suite_v2.0/` 与 `.zip`、`paper/CMP_SUBMISSION_COVER_LETTER.txt`、`paper/ym4d_su2_mass_gap/`**：建立在旧版跨窗闭合宣称之上，不得以此版本对外宣称完成或投稿。
2. **早期全部 `docs/paper*` 与 `docs/yang-mills-papers-r176..r178*` 目录**：
   - `docs/paper/`、`docs/paper-v2/` ~ `docs/paper-v7/`、`docs/paper-final/`、`docs/paper-c2-conditional/`、`docs/paper-ym-chain/`、`docs/yang-mills-papers-r176/`、`docs/yang-mills-papers-r178/`（及 `.zip`）。
   - 这些文件属于项目早期迭代，包含早已被取代的架构、未统一的双口径写法，以及已被 `docs/INDEX-CANONICAL.md §3` 正式撤回的 40 条历史结论。
3. **跨轮次已被永久撤回 / 判死 `[NG]` 的全部路线**：
   - `docs/INDEX-CANONICAL.md §3` 撤回台账 #1–#40（含 `FORK1` `ROUND339–361` 的 `m_phys` 方向宣称、细线乘积块化 `c_b = 0`、逐点 $\chi_L \le 1$ 等）；
   - Waves 1–219 永久封存的 `[NG]` 路线（详见 `docs/position-current.html` 红框台账，包括旧 $Q\mid V$ 逐点海森、标量化 `12×12 H_p`、未补 Berry 联络的 `H_0 \oplus H_1` 投影、固定-$r$ `(S^2)^4` 三个 `Q`-地板等）。

---

## 三、阶段 4 全新论文铸造的直接复用路线图

当阶段 1（`2B-B [T]`）、阶段 2（Clay 端到端审计 `ϒ · ϼ · ϶ · Ϸ`）、阶段 3（全链 Lean 4 `0 sorry` `Ͽ`）全部完成后，阶段 4 论文铸造可按如下比例直接组装，无需浪费任何已证资产：

1. **直接继承 & 少量接口修订（~75% 现成）**：
   - **连续极限与 OS→Wightman 卷（`ϒ · ϼ`）** ← 继承 `Vol III`（`ym4d_su2_continuum`）+ `C3B-MASTER-PROOF.md` + `lean/C3B/*.lean`，仅更新上游 `I1` 接缝、热核↔Wilson 桥接与 `Ϟ`-体系统一记号；
   - **UV 渐近自由与多尺度涂抹卷（`Ϝ`）** ← 继承 `PILLAR1-MASTER-PROOF.md` + `Vol II (v2_sec02–05)` + `lean/Pillar1/*.lean` + 新 Wall 1/2a（`FCRT-188n`）；
   - **热核底座、强耦合地板与李群几何卷（`Ͳ · Ϳ · ϶`）** ← 继承 `Vol I (sec02, sec06 IR, appA, appD)` + `Vol IV (v4_sec02–03)` + 30 位 `OBS2-34` / `FCRT-IR14`。
2. **完全全新撰写的核心突破卷（100% 原创重写）**：
   - **交叉窗 `2B-B` 非微扰核心桥（`Ϙ · Ϡ · Ϛ · Ͷ · Ͱ · Ϻ · Ϗ`）**：完整呈现直接奇层抽样、4-链 Bochner–Cramér–Rao、3-行无染色自举、零余项谱 Woodbury + 3L 局部 LTV、未拆分 $SU(2)^4$ 矩阵 Barta `J=\infty` 谱隙、4 重非阿贝尔 Peter–Weyl 卷积、Good-Sea `BCC-12` 渗流与 `U_{loc}` CT-NK；
   - **总纲卷（`Ϟ`）与全链认证卷（`Ϸ · Ͽ`）**：重写全链总定理、4/4 试金石与完整 `[NG]` 排雷史、以及全新 `0 sorry` Lean 4 形式化图谱（按最终 `SU(2)` / 一般紧单群 $G$ 实证边界诚实界定）。
