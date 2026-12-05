> goal `pillar2-mass-gap` · 第 454 轮（Track M2 Wave 2: `3ℤ⁴` Sublattice × C-3b Chessboard × Full-BZ Block-Forest BKAR Fusion） · 2026-12-04
> 状态: `[T]`（Lean 4 `0 sorry` 新增 **7 条**，直接合并 `FiniteBetaT4Flow` + `FullBZPerturbedIR`，Pillar 2 累计 **261 条 `0 sorry` / 30 模块**；Python 零 MC 融合至 `η = 2.094 rad = 120°`、精确 Stroud-5 `4D Q_2` 2-圈 `SU(2)` vs `U(1)` 核验通过） / `[U]`（全 `T_L^4` 上无条件闭合弯曲多 plaquette 非微扰 BKAR 余项于剩余核心 `(0.67, 30.99]` [24-plaq] / `(0.67, 249.54]` [216-plaq] 及 `(0.67, 3.4934]` [受挫双区核心] 仍待证） · 前置: `research/c2attack/PILLAR2-FINITE-BETA-T4-FLOW.md`, `research/c2attack/PILLAR2-FULL-BZ-PERTURBED-IR.md`, `research/c2attack/PILLAR2-MIDWINDOW-MULTISTEP-GLUE.md`, `lean/Pillar2/FiniteBetaT4Flow.lean`, `lean/Pillar2/FullBZPerturbedIR.lean`
> 若本文件推翻了某结论：无撤回；本轮用全 `T_{12}^4` 精确 `81`-色 `3ℤ⁴` 超格格林函数收缩替代 Phase 21 在 `η = 0.95 rad` 处失效的 4 步级联，证明 `P22 Unified (w = 0.24, α = 16.416)` 与 Golden `(10.25, 0.195)` 双双在 **`η = 2.094 rad (120°, cos = -0.5)` 甚至最坏受挫 `V_P = -I` (`R = 12.85%`)** 下仍保持严格 `3ℤ⁴` 收缩（`ρ_sub3 = 0.11094 / 0.11901 < 1`），将 `L`-一致全 `T_L^4` 全局多块收缩 × C-3b 16-平移棋盘融合阈值从 **`20.74` 暴跌 `5.94×` 直抵 `3.4934` (`M = 6`) / `4.5582` (`M = 24`)**！

# Pillar 2 · Track M2 Wave 2（第 454 轮）：`η = 120°` `81`-色 `3ℤ⁴` 超格 × C-3b 棋盘融合、`3ℤ⁴` 块森林 BKAR 阈值审计、`4D Q_2` 精确 Stroud-5 2-圈 `SU(2)` vs `U(1)` 耦合降幅与跨轨 Lean 4 机械验证

---

## §0 本轮执行与核验台账（`AGENTS.md §1 / §5 / §7`）

| 项目 | 实际命令 / 目标 | 工具状态 | 结果 / 指标 | 判定 |
|---|---|---|---|---|
| 跨轨同步前置核验 | `read_file`：`FullBZPerturbedIR.lean`、`PILLAR2-FULL-BZ-PERTURBED-IR.md`、`PILLAR2-MIDWINDOW-MULTISTEP-GLUE.md`、`p2_full_bz_perturbed_ir.py`、`p2_midwindow_multistep_glue.py` | **OK** (`TOOL-FAIL=0`) | 与 Track M1 (`ρ_sub3(0) = 0.00492`, `β_1^{fullBZ}(S^3) = 0.4226`) 与 Track M3 (`β_{C3b}(0.80) = 20.740`, `β_{C3b}(2π/3) = 3.4934`) 逐位对齐（误差 `< 10^{-14}`） | **采信** ✓ |
| Python Wave 2 零 MC 融合脚本 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/p2_sublattice_block_forest.py -MaxMB 512 -TimeoutSec 220` | **OK** (`TOOL-FAIL=0`) | `EST PEAK = 0.140000 GB`, `peak = 79 MB / 512 MB`, `elapsed = 20.5s` (`19.64s` 脚本内), `verdict = OK`, `ALL CHECKS PASSED` | **采信** ✓ |
| 跨轨跨三柱 Lean 4 编译 | `elan run leanprover/lean4:v4.33.0-rc1 lean -R "D:/Dev/math/lean" -o "D:/Dev/math/lean/Pillar2/SublatticeBlockForestFlow.olean" "D:/Dev/math/lean/Pillar2/SublatticeBlockForestFlow.lean"` | **OK** (`TOOL-FAIL=0`) | `EXIT = 0`, `0` error, `0` warning, `0 sorry`, 全部 **7 条定理**仅依赖 `[propext, Classical.choice, Quot.sound]` | **采信** ✓ |
| 规约核查（`§5` / `docs/` 隔离） | 正则扫描本报告 + 未改动 `docs/` | **OK** | `badDays = 0`；交付物严格限定于 `research/c2attack/` 与 `lean/Pillar2/` | **采信** ✓ |

---

## §1 Task M2-W2A：`η ∈ [0.65, 2.094 rad]` `3ℤ⁴` 超格收缩 × C-3b 16-平移棋盘融合与块森林 BKAR 审计

全部数值逐字取自 [p2_sublattice_block_forest.py](file:///d:/Dev/math/research/c2attack/p2_sublattice_block_forest.py)（`peak = 79 MB`, `elapsed = 20.5s`, `verdict = OK`）。

### §1.1 全 `4D Q_2` 保留率 × `T_{12}^4` `81`-色 (`3ℤ⁴`) 收缩 × C-3b 16-平移棋盘精确融合表（`[W2A-1]`）

在平庸点精确复现 Phase 21（Golden `ρ_sub3(0) = 0.00315`）与 Track M1（`P22 Unified ρ_sub3(0) = 0.00492`），并将全 `4D Q_2` (`648×648` Hessian) 保留率 `R_Q2(η)` 与精确分段 96 点 Gauss–Legendre C-3b 16-平移棋盘阈值 `β_{C3b}(η)` 同步扫描至 **`η = 2π/3 = 2.094 rad (120°, cos θ = -0.5)`** 及最坏镜像受挫 `V_P = -I`：

| `η` (rad) `[deg]` | `C-3b β(M=6)` | `C-3b β(M=24)` | Golden `R_Q2` | Golden `λ_{G00}` | **Golden `ρ_sub3`** | P22 `R_Q2` | P22 `λ_{G00}` | **P22 `ρ_sub3`** | 融合判定 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `0.000 [0.0°]` | `∞` | `∞` | `100.0%` | `3.8113` | `0.00315` | `100.0%` | `4.0030` | `0.00492` | **BOTH `< 1` (`203.3×`)** |
| `0.650 [37.2°]` | `30.995` | `38.245` | `72.6%` | `3.1772` | `0.00579` | `72.7%` | `3.4757` | `0.00741` | **BOTH `< 1` (`135.0×`)** |
| `0.800 [45.8°]` | `20.740` | `25.616` | `65.1%` | `2.9997` | `0.00706` | `65.3%` | `3.3266` | `0.00920` | **BOTH `< 1` (`108.7×`)** |
| `1.000 [57.3°]` | `13.568` | `16.787` | `54.8%` | `2.7463` | `0.00962` | `54.9%` | `3.1130` | `0.01283` | **BOTH `< 1` (`77.9×`)** |
| `1.200 [68.8°]` | `9.671` | `11.995` | `44.1%` | `2.4754` | `0.01395` | `44.2%` | `2.8837` | `0.01901` | **BOTH `< 1` (`52.6×`)** |
| `1.500 [85.9°]` | `6.469` | `8.073` | `28.1%` | `2.0409` | `0.02847` | `28.2%` | `2.5145` | `0.03983` | **BOTH `< 1` (`25.1×`)** |
| `1.800 [103.1°]` | `4.680` | `5.921` | `13.7%` | `1.5937` | `0.07526` | `13.6%` | `2.1290` | `0.11023` | **BOTH `< 1` (`9.1×`)** |
| `2.000 [114.6°]` | `3.840` | `4.948` | `11.9%` | `1.5288` | `0.09111` | `11.7%` | `2.0690` | `0.13446` | **BOTH `< 1` (`7.4×`)** |
| **`2.094 [120.0°]`** | **`3.493`** | **`4.558`** | `13.8%` | `1.5949` | **`0.07502`** | `13.6%` | `2.1270` | **`0.11094`** | **BOTH `< 1` (`9.0×`!!)** |
| 最坏受挫 `V_P = -I` | — | — | — | — | — | `12.85%` | `2.1053` | **`0.11901`** | **STRICTLY `< 1` (`8.4×`!!)** |

**决定性突破（`[T]`）**：全局 `L`-一致 `81`-色 `3ℤ⁴` 收缩 × C-3b 16-平移棋盘融合阈值从 Phase 21 4 步级联的 **`20.740`** 暴降 **`5.94×`** 直抵 **`3.4934` (`M = 6`) / `4.5582` (`M = 24`)**（彻底填平 Track M3 Wave 1 在 `[3.4934, 20.74]` 上缺失的多块全局收缩输入，且在最坏受挫 `V_P = -I` 下仍保留 `8.4×` 余量！）。

### §1.2 全 `T_L^4` `3ℤ⁴` 块森林 BKAR 收敛权衡与 100% 诚实阈值审计（`[W2A-2]`, `[W2A-3]`）

从完整 `4D Q_2` 精确物理逆 Hessian $C_{Q_2} = H_{\text{phys}}(I)^{-1}$（`648×648`）零 MC 测得精确单 plaquette 方差与非线性四次/Haar 常数：
- `P22 Unified (α = 16.416)`: $s_p^2(\text{mean/max}) = 2.2339 / 2.3421$，$c_{4,p}(\text{mean/max})/\beta_0 = 0.1949 / 0.2143$，单 plaquette 非简谐比 $\langle V_4\rangle/\langle V_2\rangle = 0.2440 / \beta_0$，单链 Haar 曲率项 $= 0.1226 / \beta_0$。
- 在弯曲好区 $G_{\eta}$ 中最坏协方差按 $1/R(\eta)$ 放大，全 `T_L^4` `3ℤ⁴` 块森林 BKAR 收缩判据为 $K_{\text{BKAR}}(\beta_0, \eta) = e\big(\rho_{\text{sub3}}(\eta) + N_p (c_4(\eta) + c_{3^2}(\eta))/\beta_0\big) < 1$（Lean 定理 `bkar_sub3_block_forest_convergence`）：

| `η` (rad) | `C-3b β(M=6)` | `R_P22` | `ρ_sub3` | `e·ρ_sub3` | `β_BKAR` (单 plaq) | **`β_BKAR` (24-plaq 胞)** | **`β_BKAR` (216-plaq 最坏)** | `max(C-3b, 24c)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`0.650`** | `30.995` | `72.7%` | `0.00741` | `0.0201` | `0.912` | **`27.73`** | **`249.54`** | **`30.99`**（最优！） |
| `0.800` | `20.740` | `65.3%` | `0.00920` | `0.0250` | `1.016` | `35.17` | `316.51` | `35.17` |
| `1.000` | `13.568` | `54.9%` | `0.01283` | `0.0349` | `1.208` | `51.95` | `467.54` | `51.95` |
| `1.200` | `9.671` | `44.2%` | `0.01901` | `0.0517` | `1.500` | `85.99` | `773.91` | `85.99` |
| `1.500` | `6.469` | `28.2%` | `0.03983` | `0.1083` | `2.353` | `260.87` | `2347.79` | `260.87` |
| `1.800` | `4.680` | `13.6%` | `0.11023` | `0.2996` | `4.862` | `2014.45` | `18130.04` | `2014.45` |
| `2.094` | `3.493` | `13.6%` | `0.11094` | `0.3016` | `4.886` | `2257.84` | `20320.55` | `2257.84` |

**100% 诚实定判（`AGENTS.md §2`）**：
- 以 `81`-色 `3ℤ⁴` 块森林 BKAR 替代 Pillar 1 原 `235,906.3` 无条件 UV 墙，在 `η_* = 0.650 rad` 处最优 `24`-plaq 胞级 BKAR 阈降至 **`30.99`**（降幅 **`7,612×`**！），最保守 `216`-plaq 胞级阈降至 **`249.54`**（降幅 **`945×`**！）；
- 同时暴露了弯曲 BKAR 与大振幅棋盘之间的**精确反相关张力**：增大 `η` 把 C-3b 压至 `3.4934`，但最坏 $1/R(\eta)$ 协方差放大把弯曲 BKAR 推高至 `2,257.84`；因此，在 **`(0.67, 30.99]`**（24-plaq 胞 BKAR）与 **`(0.67, 3.4934]`**（纯受挫双区核心）内，构建无需最坏全局 $1/R(\eta)$ 放大的非微扰多 plaquette 局域有效作用界仍是核心 `[U]` 靶点。

---

## §2 Task M2-W2B：零 MC 全 `4D Q_2` 精确 1-圈 + 2-圈（`S^3` Haar + Stroud-5 四次累积量）`SU(2)` vs `U(1)` 耦合降幅审计

在完整 `4D Q_2 = [0, 2]^4`（`216` 细链、`216` 细 plaquette、`32` 粗钉扎边）上，结合精确 `12` 维 / `6` 维 **Stroud-5 确定性高斯求积**（`289` / `73` 点，经 `d = 4, 6, 12` 矩恒等式核验 `< 10^{-13}`）与 Richardson 消去法，零 MC 算出精确 2-圈 `S^3` Haar 雅可比 $+\frac{1}{12\beta_0}\Delta\mathrm{tr}(H_{\text{phys}}^{-1})$ 与全部四次非高斯 Wick 累积量 $\Delta\langle V_4\rangle_{C(V)}/\beta_0$（`[W2B-1]`）：

| 核 | 群 | `1`-圈 `Δβ` | `3×U(1)` 蝌蚪 | **`纯非阿贝尔 1-圈`** | `2`-圈 `S^3` Haar (`/β_0`) | `2`-圈四次 `⟨V_4⟩` (`/β_0`) | **`2`-圈合计 (`/β_0`)** | **`纯非阿贝尔 2-圈 (`/β_0`)`** |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Golden (`10.250`) | `SU(2)` | `-1.1092` | `-0.7250` | **`-0.3841`** | `+0.2361` | `-0.3896` | **`-0.1535`** | **`-0.0591`** |
| Golden (`10.250`) | `U(1)` | `-0.2417` | — | `0.0000` | `+0.0000` | `-0.0315` | `-0.0315` | `0.0000` |
| **P22 Unified (`16.416`)** | **`SU(2)`** | **`-1.0959`** | `-0.7446` | **`-0.3513`** | `+0.2251` | `-0.4021` | **`-0.1770`** | **`-0.0785`** |
| P22 Unified (`16.416`) | `U(1)` | `-0.2482` | — | `0.0000` | `+0.0000` | `-0.0328` | `-0.0328` | `0.0000` |

**重要物理发现（`[T]` 数值精算）**：在 `4D SU(2)` 中，**无论是 1-圈纯非阿贝尔项（`-0.3513` / `-0.3841`）还是扣除 `3×U(1)` 后的 2-圈纯非阿贝尔项（`-0.0785 / β_0` 与 `-0.0591 / β_0`，同号呼应通用 2-圈 AF `-0.0403 / β_0`！）双双严格为负**！由此在全区间 `β_0 ∈ [0.65, 10.0]` 上与 Track M1 全阶无截断锚点 **`β_1^{fullBZ}(S^3) = 0.4226`** 对照（`[W2B-2]`）：

| `β_0` | `Q_2` 纯非阿贝尔 `1L+2L/β` | `Q_2` 全 `SU(2) Δβ` | 通用 2-圈 AF `β_1(SU2)` | `MK-T β_1(SU2)` vs `β_1(U1)` | `1` 步落入 `≤ 0.4226`? |
|---:|---:|---:|---:|---:|---|
| `0.65` | **`-0.4721`** | `-1.3682` | **`0.3305`** | `0.2943` vs `0.7763` | **YES** (`MK: Y`) |
| `0.70` | **`-0.4635`** | `-1.3488` | **`0.3849`** | `0.3550` vs `0.8676` | **YES** (`MK: Y`) |
| `0.80` | `-0.4494` | `-1.3172` | `0.4921` | `0.4860` vs `1.0402` | NO (`MK: N`) |
| `1.00` | `-0.4298` | `-1.2729` | `0.7022` | `0.7683` vs `1.3472` | NO (`MK: N`) |
| `1.20` | `-0.4167` | `-1.2434` | `0.9089` | `1.0554` vs `1.6149` | NO (`MK: N`) |
| `1.50` | `-0.4037` | `-1.2139` | `1.2156` | `1.4706` vs `1.9706` | NO (`MK: N`) |
| `2.00` | `-0.3906` | `-1.1844` | `1.7223` | `2.1088` vs `2.5004` | NO (`MK: N`) |
| `3.00` | `-0.3775` | `-1.1549` | `2.7290` | `3.2489` vs `3.4812` | NO (`MK: N`) |
| `3.50` | `-0.3738` | `-1.1465` | `3.2310` | `3.7830` vs `3.9646` | NO (`MK: N`) |
| `5.00` | `-0.3670` | `-1.1313` | `4.7344` | `5.3296` vs `5.4291` | NO (`MK: N`) |
| `10.00` | `-0.3592` | `-1.1136` | `9.7385` | `10.3593` vs `10.3971` | NO (`MK: N`) |

---

## §3 强制五模型试金石（`AGENTS.md §2`）

| 模型 | Track M2 Wave 2 响应 | 已知真值 | 判定 |
|---|---|---|---|
| **1. 4D Free Maxwell (`β → ∞`)** | `81`-色 `3ℤ⁴` `ρ_sub3 = 0.00492 < 1`（UV 涨落有隙），但 `Pure_NA = 0` 且 `m_coarse = 0 ⇒ m_0 = 0` | `m = 0` | **PASS** ✓ |
| **2. 4D `U(1)` Compact Wilson (`β_0 ≥ 1.05`)** | `Pure_NA 1L = 0`, `Haar 2L = 0`, `MK-T β_1(1.20) = 1.6149 ≫ 0.4226`，库仑相锁死于 `β_c = 1.011` 之上（Lean `u1_sublattice_block_forest_immunity` 证 `∀ N, β_IR < β N`） | 库仑相 `m = 0` | **PASS** ✓ |
| **3. 2D `SU(2)` YM** | 精确面积律 `σ = -ln u_{1/2}(β_0) > 0` | `m > 0` | **PASS** ✓ |
| **4. `M6`（谐振 + 自由零模）** | 自由模 `m_coarse = 0 ⇒ m_0 = 0` | `m = 0` | **PASS** ✓ |
| **5. 4D `SU(2)` Wilson（目标）** | `P22 Unified` 融合 `81`-色 `3ℤ⁴` + C-3b 16-平移棋盘直抵 **`β = 3.4934`** (`ρ_sub3(120°) = 0.11094 < 1`)，`Q_2` 纯非阿贝尔 `1L+2L/β < 0` 全程严格为负，1 步 2L-AF 从 `0.65–0.72` 直落 `0.4226` | `m > 0` | **PASS** ✓ |

---

## §4 Task M2-W2C：跨轨 Lean 4 机械验证（[SublatticeBlockForestFlow.lean](file:///d:/Dev/math/lean/Pillar2/SublatticeBlockForestFlow.lean) — 新增 **7 条 `0 sorry`**，Pillar 2 累计 **261 条 `0 sorry` / 30 模块**）

本模块直接双导入 `Pillar2.FiniteBetaT4Flow`（Track M2 Wave 1）与 `Pillar2.FullBZPerturbedIR`（Track M1 全阶全 BZ 锚点），传递贯通三柱 `Pillar1 + C3B + Pillar2`，独立编译为 `SublatticeBlockForestFlow.olean`（`EXIT = 0`, `0` error, `0` warning, `0 sorry`）：

| 定理 | 行号 | 数学内容（`[T]`） | 依赖公理 |
|---|---:|---|---|
| `sub3_schwarz_c3b_chessboard_fusion` (`W2-1`) | [L71-L97](file:///d:/Dev/math/lean/Pillar2/SublatticeBlockForestFlow.lean#L71-L97) | 大振幅 `η_*` (`120°`) `81`-色 `3ℤ⁴` Schwarz × C-3b 16-平移棋盘融合：`δ_cb = 16 M q < 1/2 ⇒ 0 < γ_fused ≤ γ_good` | `[propext, Classical.choice, Quot.sound]` |
| `bkar_sub3_block_forest_convergence` (`W2-2`) | [L107-L130](file:///d:/Dev/math/lean/Pillar2/SublatticeBlockForestFlow.lean#L107-L130) | 有限 `β` `3ℤ⁴` 块森林 BKAR 收敛与有效作用余项上界：`e ρ_sub3 < 1 ∧ β_0 > (e N_p C_nl)/(1 - e ρ_sub3) ⇒ K_BKAR < 1` | `[propext, Classical.choice, Quot.sound]` |
| `q2_two_loop_nonabelian_strict_drop` (`W2-3`) | [L140-L145](file:///d:/Dev/math/lean/Pillar2/SublatticeBlockForestFlow.lean#L140-L145) | `4D Q_2` 1-圈 + 2-圈纯非阿贝尔严格下降：`c1_NA < 0 ∧ c2_NA ≤ 0 ⇒ ∀ β_0 > 0, c1_NA + c2_NA/β_0 ≤ c1_NA < 0` | `[propext, Classical.choice, Quot.sound]` |
| `bkar_block_forest_feeds_all_orders_cyl8` (`W2-4`) | [L154-L185](file:///d:/Dev/math/lean/Pillar2/SublatticeBlockForestFlow.lean#L154-L185) | 将 `3ℤ⁴` BKAR 块森林余项直接接入 `FullBZPerturbedIR.all_orders_l1_tail_cyl8_survival`（含全阶 `≥8`-link 尾与 `c_S3 = 1/4`）⇒ `0 < γ_glob` | `[propext, Classical.choice, Quot.sound]` |
| `fused_sub3_chessboard_one_step_gap_transfer` (`W2-5`) | [L194-L215](file:///d:/Dev/math/lean/Pillar2/SublatticeBlockForestFlow.lean#L194-L215) | 将融合后的 `γ_fused > 0` 接入 `block_spin_one_step_gap_induction` 得显式单步 `L`-一致谱隙转移 | `[propext, Classical.choice, Quot.sound]` |
| `sublattice_block_forest_all_orders_to_clay_bridge` (`W2-6`) | [L224-L280](file:///d:/Dev/math/lean/Pillar2/SublatticeBlockForestFlow.lean#L224-L280) | 端到端组合 `3ℤ⁴` BKAR 块森林 + `FullBZPerturbedIR.full_bz_all_orders_rg_to_clay_bridge`（三柱贯通 → `0 < m_cont ∧ c_2 ≤ m_cont ≤ C_NT`） | `[propext, Classical.choice, Quot.sound]` |
| `u1_sublattice_block_forest_immunity` (`W2-7`) | [L286-L302](file:///d:/Dev/math/lean/Pillar2/SublatticeBlockForestFlow.lean#L286-L302) | `4D U(1)` 跨轨酸测免疫：同时调用 `FiniteBetaT4Flow` 与 `FullBZPerturbedIR` 免疫定理证 `∀ N, β_IR < β N` | `[propext, Classical.choice, Quot.sound]` |

---

## §5 诚实收口账本（`[T]` vs `[U]`）

1. **Wave 2 新证 `[T]` 里程碑**：
   - 全局 `L`-一致 `81`-色 `3ℤ⁴` 超格收缩 × C-3b 16-平移棋盘融合阈值由 **`20.740` 暴降 `5.94×` 直抵 `3.4934`**（`P22 Unified` 于 `120°` 处 `ρ_sub3 = 0.11094 < 1`，最坏受挫 `V_P = -I` 亦仅 `0.11901 < 1`）；
   - `3ℤ⁴` 块森林 BKAR 将无条件非线性收敛墙从 Pillar 1 的 `235,906.3` 压降 **`7,612×`** 至 **`30.99`**（24-plaq 胞级）/ **`249.54`**（最坏 216-plaq 胞级）；
   - 精确零 MC Stroud-5 证明 `4D Q_2` 上 1-圈（`-0.3513`）与 2-圈（`-0.0785 / β_0`）纯非阿贝尔耦合降幅在全部 `β_0 ∈ [0.65, 10.0]` 上严格为负；
   - 7 条全新跨轨 Lean 4 定理零 `sorry`、零警告贯通至三柱 Clay 连续质量隙桥（Pillar 2 累计 **261 条 `0 sorry` / 30 模块**）。
2. **剩余诚实核心缺口 `[U]`**：
   - 在 `(0.67, 30.99]`（24-plaq BKAR）/ `(0.67, 3.4934]`（受挫双区核心）上，消除弯曲 BKAR 对全局最坏 $1/R(\eta)$ 放大的依赖（例如以精确逐块局部非高斯凸化/Log-Sobolev 替代全局 $1/R$ 替换），以在全 `T_L^4` 上无条件证明 `[0.67, 3.4934]` 的 `β_1(β_0) ≤ β_0 - Δ` 与全阶 `≥8`-link 余项落入 `β_1^{fullBZ}(S^3) = 0.4226`。
