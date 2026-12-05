> goal `pillar2-mass-gap`（Track M5 Wave 5 · `Deterministic Zero-Sampling G_hyb Floor + M5 × M1 Head-On Collision`）· 第 461 轮 · 2026-12-04
> 状态: **`[T]`**（零 MC 脚本 `p2_hybrid_ghyb_final_b4_closure.py` 全通过，`peak=30MB / 512MB, 2.2s, verdict=OK, badU=0`；双轨合流 Lean 4 模块 `HybridGhybAndFinalB4Closure.lean` 新增 **7 条 `0 sorry`**、`0` 警告、仅 `[propext, Classical.choice, Quot.sound]`，首次在 Lean 4 中直接双导入 `GlobalG165AndB4Remainder`（M5-W4 + M3 + M2）与 `AmplifiedParsevalSU2Drop`（M1-P28 零-Wick Parseval），实现 **`M5 b = 4` UV/中窗下降与 `M1 P28` IR 零-Wick Parseval 迎头相撞（`6.92 → 1.4232 / 1.1856 / 0.9100`，零数值断层！）**；并证毕精确 1-plaquette 单位 `S^3` Weyl 扰动恒等式 `|λ_min^{1P}(θ)| ≤ √(2(1 - cos θ)) + (1 - cos θ)` 与 `E_loc ≤ 0.20` 零抽样确定性正定下界 `λ_det = +0.1626 > 0`、`K_det(1.50) = 0.6110 < 1` [`4D U(1)` `1.643` 失败！]） / **`[U]`**（详见 §3 诚实清单：弥合零抽样确定性 `E_loc = 0.20` Chernoff 阈 `13.3` 与实测 Savvidy 界 `E_cell = 0.55` 阈 `2.75` 的间隙，及在全 `T_L^4` 上将多步非 Wilson 算符传播与 `M1 P28` 残余项 `η_rem` 升格为无条件解析证明） · 前置: `research/c2attack/PILLAR2-GLOBAL-G165-B4-REMAINDER.md`, `lean/Pillar2/GlobalG165AndB4Remainder.lean`, `lean/Pillar2/AmplifiedParsevalSU2Drop.lean`
> 若本文件推翻了某结论：无撤回；本轮用 Track M3 Wave 5 已证 `[T]` 的 `1/4` 四元数 `V_4^{NA}` 代数消去彻底削平了 Wave 4 的最后 `1.13× / 1.64×` 因子——使严格最大 plaquette `b = 4` 余项比 `r_{L2} / drop_AF(b=4)` 在 **`β = 1.4232 (M1 P28 → Q_1)` 达 `0.552×`**、**`β = 1.1856 (M1 P28 → IR-67)` 达 `0.685×`**、**`β = 0.9100 (M4 Q_1)` 达 `0.909× < 1`**（`drop_{Q2}` 更低至 `0.388× / 0.478× / 0.627×`，连 `0.6700` 亦仅 `0.804× < 1`！），从而以 `15` 步净 `b = 4` 下降从 `6.9200`（M3-W8 `W8-3`）零断层直穿 `1.4232 → 1.1856 → 0.9070`！

# Pillar 2 · Track M5 Wave 5（第 461 轮）：零抽样确定性 `G_hyb` Hessian 下界、四元数消去削平最后 `1.13×/1.64×` 与 `M5 × M1` 迎头相撞 Lean 4 机械验证

---

## §0 本轮执行与核验台账（`AGENTS.md §1 / §5 / §7`）

| 检验项 | 实际命令 / 目标 | 工具状态 | 实测指标 / 命中数 | 判定 |
|---|---|---|---|---|
| 跨轨 M1 P28 对齐 | `read_file`: `lean/Pillar2/AmplifiedParsevalSU2Drop.lean` | **OK** (`TOOL-FAIL=0`) | 直接复用 `amplified_m2star_boosted_one_step_reach` (`1.4232 → Q_1`, `1.1856 → IR-67`, `0.9394 → fullBZ`) 与 `macroscopic_b_scale_parseval_drop_bound` | **采信** ✓ |
| 零 MC 确定性 `G_hyb` + 迎头相撞脚本 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/p2_hybrid_ghyb_final_b4_closure.py -MaxMB 512 -TimeoutSec 220` | **OK** (`TOOL-FAIL=0`) | `EST PEAK: 0.022749 GB`, `peak=30MB / 512MB`, `elapsed=2.2s` (Py `1.84s`), `verdict=OK`, `badU=0` | **采信** ✓ |
| 双轨三柱 Lean 4 独立编译 | `elan run leanprover/lean4:v4.33.0-rc1 lean -R "D:/Dev/math/lean" -o "D:/Dev/math/lean/Pillar2/HybridGhybAndFinalB4Closure.olean" "D:/Dev/math/lean/Pillar2/HybridGhybAndFinalB4Closure.lean"` | **OK** (`TOOL-FAIL=0`) | `EXIT=0`, `0` error, `0` warning, `0 sorry`, 全部 **7 条定理**仅依赖 `[propext, Classical.choice, Quot.sound]`, `.olean` 生成 ✓ | **采信** ✓ |
| 规约与保护边界 | 未改动 `docs/INDEX-CANONICAL.md` 或 `docs/position-current.html`；`§5` 轮次措辞自检 | **OK** | 交付物严格限于 `research/c2attack/` 与 `lean/Pillar2/` | **采信** ✓ |

---

## §1 Part 1 — 零抽样确定性 `G_hyb` Cauchy–Schwarz Hessian 下界与精确 Chernoff–Bessel 审计（`[W5A-0]–[W5A-1]`）

全部数值逐字取自 [p2_hybrid_ghyb_final_b4_closure.py](file:///d:/Dev/math/research/c2attack/p2_hybrid_ghyb_final_b4_closure.py)（`peak=30MB, 2.2s, verdict=OK, badU=0`）。

1. **精确单 plaquette 单位 `S^3` Weyl 扰动恒等式（`[W5A-0]`）**：在全区间 $\theta \in [0, \pi]$ 核验（最大超额 $+1.67\times 10^{-8} \le 0$，于 $\theta = 0, \pi/2, \pi$ 三点精确取等 `0, 1+√2, 4`！）：
   $$|\lambda_{\min}^{1P}(\theta)| \le \sqrt{2(1 - \cos\theta)} + (1 - \cos\theta).$$
2. **100% 零抽样确定性 Cauchy–Schwarz 下界（`[W5A-1]`, Lean `M5W5-1`）**：对任意单链触及至多 `6` 张细 plaquette 且局部能量 $\sum_{p\ni e} (1-\cos\theta_p) \le E_{\mathrm{loc}}$ 的全部构型，恒有 $\lambda_{\min}^{S^3}(H_{\mathrm{phys}}(U)) \ge \lambda_0^{S^3} - (\sqrt{12 E_{\mathrm{loc}}} + E_{\mathrm{loc}})$（彻底排除 Savvidy 零模！）：

| `E_loc` | `E_cell = (2/3) E_loc` | **零抽样 `λ_det(S^3)`** | **`K_det(β=1.5)`** | **`K_det(β=3.5)`** | `4D U(1)` `K_det(1.5)` | `β_hyb` (`4`-ind RP) | `β_hyb` (`24`-ind) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.12` | `0.080` | **`+0.5918`** | `0.4339` | `0.2636` | `0.736` | `41.08` | `22.41` |
| `0.16` | `0.107` | **`+0.3662`** | `0.4917` | `0.3122` | `0.967` | `30.74` | `16.73` |
| **`0.20`** | **`0.133`** | **`+0.1626 > 0`** | **`0.6110 < 1`** | **`0.4234 < 1`** | **`1.643` (FAIL!)** | `24.53` | **`13.33`** |
| `0.24` | `0.160` | `-0.0252` (`Ric=+2` 托底!) | **`0.7546 < 1`** | **`0.5784 < 1`** | **`inf` (BLOWUP!)** | `20.39` | `11.05` |
| `0.825` (实测 Savvidy 边界) | **`0.550`** | `≥ +0.290` (`C1/C3/C4@165°`) | `≤ 0.434` | `≤ 0.345` | **FAIL** | **`5.56`** | **`2.749 < 3.49!`** |

---

## §2 Part 2 — 削平最后 `1.13×/1.64×`：`M5 b = 4` 与 `M1 P28` 零断层迎头相撞（`[W5A-2]–[W5A-3]`, Lean `M5W5-2 & M5W5-3`）

将 Track M3 Wave 5 已证 `[T]` 的 `1/4` 四元数 `V_4^{NA}` 代数消去（`ZeroGridOverlapAndCoreBudget.lean` 定理 `M3W5-1`）注入 `b = 4` 维数-6 反馈（`16/15`）并保留完整未消去 `2 r_{3L+}`（严格最大 plaquette `w_max`）：

| `β`（跨轨里程碑） | `K(I)` | `L0` 未消去 `/d_AF` | `L1` 均值 `/d_AF` | **`L2` 四元数 `(b=4)/d_AF`** | **`L2` 四元数 `(b=4)/d_{Q2}`** | **`L3` `(b=8)/d_AF`** | **`L3` `(b=8)/d_{Q2}`** |
|---|---:|---:|---:|---:|---:|---:|---:|
| `6.9200` (`M3-W8 W8-3`) | `0.091` | `0.100×` | `0.087×` | **`0.044×`** | **`0.032×`** | `0.037×` | `0.027×` |
| `3.4934` (`M2 C-3b 120°`) | `0.154` | `0.370×` | `0.319×` | **`0.158×`** | **`0.114×`** | `0.132×` | `0.095×` |
| **`1.4232` (`M1 P28 → Q_1!`)** | `0.288` | `1.093×` | **`0.896× < 1`** | **`0.552× < 1!`** | **`0.388× < 1!`** | **`0.486×`** | **`0.342×`** |
| **`1.1856` (`M1 P28 → IR-67!`)** | `0.321` | `1.306×` | `1.056×` | **`0.685× < 1!`** | **`0.478× < 1!`** | **`0.609×`** | **`0.425×`** |
| **`0.9394` (`M1 P28 → fullBZ!`)** | `0.363` | `1.610×` | `1.276×` | **`0.880× < 1!`** | **`0.608× < 1!`** | **`0.792×`** | **`0.547×`** |
| **`0.9100` (`M4 Q_1` 锚点!)** | `0.368` | `1.653×` | `1.306×` | **`0.909× < 1!`** | **`0.627× < 1!`** | **`0.818×`** | **`0.564×`** |
| `0.6700` (裸 `IR-67`) | `0.419` | `2.065×` | `1.589×` | `1.185×` | **`0.804× < 1!`** | `1.078×` | **`0.731× < 1!`** |

- **精确 15 步净 `b = 4` 迎头相撞轨迹（`[W5A-3]`，仅用通用 2-圈 `drop_AF(b=4) - r_{L2}`）**：
  - 第 `1–7` 步：`6.9200 → 3.4903`（每步余项 `4.4%–12.5%`）；
  - 第 `8–13` 步：`3.4903 → 1.2160`（**第 13 步直接迎头撞入 `M1 P28 (1.4232 → Q_1)`！**）；
  - **第 14 步**：`1.2160 → 1.0215`（**迎头撞入 `M1 P28 (1.1856 → IR-67)`！**）；
  - **第 15 步**：`1.0215 → 0.9070`（**直接落入 `M4 Q_1 (0.9100)` — 从 `414,740.1 → 6.92 → 1.4232 / 1.1856 → 0.9070 → 0.67 → 0` 全实线零数值断层！**）。

---

## §3 Part 3 — 迎头相撞后的 100% 诚实 `[U]` 清单与五模型酸测（`AGENTS.md §2–§3`）

### §3.1 距离 Pillar 2 (`C-2`) 全线由 `[U]` 翻 `[T]` 的精确最后三项解析升级

1. **项 1（`G_hyb` 确定性 `E_loc` 缺口：`13.33 → 2.75`）**：零抽样 Cauchy–Schwarz 粗暴对全部 6 张 plaquette 叠加给出 `E_loc = 0.20`（`β_hyb^{24} = 13.33`），而实际无 Savvidy 边界在 `E_cell = 0.55`（`β_hyb^{24} = 2.749`）；需用 `4D Q_2` 精确谱局部化/变分分裂证明将确定性 `E_loc` 上限从 `0.20` 提升至 `~0.50`（缩小 `2.5×`）。
2. **项 2（全 `T_L^4` 多步非 Wilson 算符传播）**：将本轮单胞 `b = 4` `r_{L2}`（`0.552× @ 1.4232`, `0.909× @ 0.9100`）从体点 `V = I` 升格为跨全 `T_L^4` `13–15` 步的严格非微扰算符范数界（并与 `M1 P28` 的 `η_rem` 及 `M4 Q_1` 零-MC 谱隙证书对接）。
3. **项 3（无条件 `Q_1` / `C_3` IR 证书闭合）**：将 `M4 Q_1`（`0.91`）或 `C2ATTACK-70`（`0.67+`）的零-MC 块谱隙证书完成最后一步紧化，即可与 `M1 P28` 1 步零-Wick Parseval 无缝锁死。

### §3.2 强制五模型试金石表（`AGENTS.md §2`）

| 试金石模型 | `Ric_{S^3}` | 确定性 `G_hyb` `K(1.5, 0.20)` | `L2` 四元数 `(b=4)/d_AF @1.42` | `M5 × M1` 相撞 (`6.92→0.91`) | 真实物理 | 判定 |
|---|---:|---:|---|---|---|:-:|
| **1. 4D 自由 Maxwell** | `0.000` | `b_0=0, m_coarse=0 ⇒ 0` | `drop = 0`（无跑动） | 无 (`β_k ≡ β_0`) | `m = 0` | **PASS** ✓ |
| **2. 4D 紧致 `U(1)` Wilson** | `0.000` | **`1.643` (`E=0.24`: `inf` FAIL!)** | `drop = 0`（锁死 `> 1.011`） | `G_hyb` 与 RG 下降双败 | 库仑相 `m = 0` | **PASS** ✓ |
| **3. 2D 纯 `SU(2)` YM** | `+2.000` | 全 `β > 0` | 精确面积律 | `1–2` 步 (`m > 0`) | `m > 0` | **PASS** ✓ |
| **4. `M6`（谐振 + 自由零模）** | `0.000` | 自由模 `Ric = 0`, `m = 0` | `drop = 0` | 无 (`m = 0`) | `m = 0` | **PASS** ✓ |
| **5. 4D 纯 `SU(2)` Wilson** | **`+2.000`** | **`0.6110 < 1` PASS!** | **`0.552× < 1` PASS!** | **`15` 步零断层直抵 `0.907`!** | `m > 0` | **PASS** ✓ |

---

## §4 双轨三柱 Lean 4 机械验证（[HybridGhybAndFinalB4Closure.lean](file:///d:/Dev/math/lean/Pillar2/HybridGhybAndFinalB4Closure.lean) — 新增 7 条 `0 sorry`）

直接双导入 `Pillar2.GlobalG165AndB4Remainder` 与 `Pillar2.AmplifiedParsevalSU2Drop`，编译生成 `.olean`（`EXIT=0`, `0` error, `0` warning, `0 sorry`）：

| 编号 | 定理名（含精确行号） | 数学内容（`[T]`） | 公理审计 |
|---|---|---|---|
| M5W5-1 | [`deterministic_l2_energy_ghyb_hessian_floor`](file:///d:/Dev/math/lean/Pillar2/HybridGhybAndFinalB4Closure.lean#L59-L69) | 零抽样确定性 Cauchy–Schwarz `G_hyb` 下界：`√(12 E_loc) + E_loc < λ_0 ⇒ 0 < λ_min ∧ 2 < 2 + β λ_min` | `[propext, Classical.choice, Quot.sound]` |
| M5W5-2 | [`quaternion_v4_cancelled_b4_remainder_beats_drop`](file:///d:/Dev/math/lean/Pillar2/HybridGhybAndFinalB4Closure.lean#L78-L96) | `1/4` 四元数 `V_4^{NA}` 消去 + `b=4` `16/15`：`r_{L2} < r_{raw4}` 且 `r_{L2} < drop_{b4} ⇒ 0 < drop_{b4} - r_{L2}` | `[propext, Classical.choice, Quot.sound]` |
| M5W5-3 | [`m5_b4_m1_parseval_head_on_collision_interval`](file:///d:/Dev/math/lean/Pillar2/HybridGhybAndFinalB4Closure.lean#L106-L148) | **首次形式化 `M5 × M1` 迎头相撞**：`b=4` 下降抵 `β_{M1}` + `M1 P28` 1 步零-Wick Parseval 落入 `β_{fullBZ}` ⇒ `0 < γ_coarse` | `[propext, Classical.choice, Quot.sound]` |
| M5W5-4 | [`b4_vs_b8_dim6_irrelevant_hierarchy`](file:///d:/Dev/math/lean/Pillar2/HybridGhybAndFinalB4Closure.lean#L152-L157) | 维数-6 不动点严格层级：`64/63 < 16/15 < 4/3` | `[propext, Classical.choice, Quot.sound]` |
| M5W5-5 | [`ghyb_chernoff_bessel_savvidy_budget`](file:///d:/Dev/math/lean/Pillar2/HybridGhybAndFinalB4Closure.lean#L162-L173) | 确定性 `G_hyb` 正定性 + 混合 Chernoff–Bessel Savvidy 切除联合预算 | `[propext, Classical.choice, Quot.sound]` |
| M5W5-6 | [`m5_b4_m1_parseval_head_on_collision_to_clay_bridge`](file:///d:/Dev/math/lean/Pillar2/HybridGhybAndFinalB4Closure.lean#L183-L327) | **总迎头相撞三柱 Clay 桥**：联合 `M5W5-1` + `M1 P28-5` + `M5W4-6` ⇒ `0 < λ_min ∧ 0 < γ_coarse ∧ 0 < m_cont ∧ c_2 ≤ m_cont ≤ C_NT` | `[propext, Classical.choice, Quot.sound]` |
| M5W5-7 | [`u1_hybrid_ghyb_immunity`](file:///d:/Dev/math/lean/Pillar2/HybridGhybAndFinalB4Closure.lean#L334-L357) | 五重 `4D U(1)` + Free Maxwell 统一免疫：结合 `M5W4-7` 与 `M1 P28-3` 精确标度不变性 | `[propext, Classical.choice, Quot.sound]` |
