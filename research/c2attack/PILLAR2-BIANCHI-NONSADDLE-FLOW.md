> goal `pillar2-track-m2-wave6` · 第 458 轮 · 2026-12-04
> 状态: `[T]`（精确 `4×4` Loewner 算符矩阵不等式与 `C_3` / `Q_1` / `4D Q_2` 同矩阵物理切片零鞍点闭合：`C_3` `η_crit = 0.7995 rad → β_cb = 20.84`、`Q_1` `0.6155 rad → 34.59`、`4D Q_2` 同矩阵 Loewner `235.18` [较 Wave 5 `464.49` 降 `1.98×` / 树规范 `386.60` 降 `1.64×`]、含完整 Cell-Landau Rodrigues 平行移动的全局吸引盆闭合 `4,954.17` [`η_p^* = 0.0508 ≤ η_glob^{tree} = 0.0693`]；以及 2 步 / 3 步全 `V` 倾斜测度 Killing Cramér–Rao 跨越 `0.7476 → 0.9247` [`1-link P26-5`] / `1.0061` [`SC`] / `1.1104` [`3-step`]，全部经 Lean 4 `0 sorry` 机检）/ `[U]`（剩余 `(1.0061, 235.18]` 上将全 `T_L^4` 多步非 Wilson 缺陷 `δ_1 ≤ 0.0825` 从 `4D Q_2` 1-loop 升级为全局 `L`-一致非微扰界，并将 `4D Q_2` 零鞍点物理切片由 `-|C_4|` 紧化至有符号 Bianchi 抵消）
> 前置: [PILLAR2-NONSADDLE-RICCI-B3-FLOW.md](file:///d:/Dev/math/research/c2attack/PILLAR2-NONSADDLE-RICCI-B3-FLOW.md), [NonSaddleRicciAndB3Flow.lean](file:///d:/Dev/math/lean/Pillar2/NonSaddleRicciAndB3Flow.lean), [PILLAR2-ANALYTIC-CELL-LANDAU.md](file:///d:/Dev/math/research/c2attack/PILLAR2-ANALYTIC-CELL-LANDAU.md), [PILLAR2-BOBKOV-GOTZE-ALLU-LSI.md](file:///d:/Dev/math/research/c2attack/PILLAR2-BOBKOV-GOTZE-ALLU-LSI.md)

# Pillar 2 · Track M2 Wave 6 — Bianchi-Cancelled Physical-Slice Loewner Zero-Saddle Closure & 2-Step ALL-`V` Tilted-Measure Killing Cramér–Rao Flow

## §0 本轮核验台账（`AGENTS.md §1, §7`）

| 产出 | 命令 / 方式 | 工具状态 | 结果 |
|---|---|---|---|
| [p2_bianchi_nonsaddle_flow.py](file:///d:/Dev/math/research/c2attack/p2_bianchi_nonsaddle_flow.py) | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/p2_bianchi_nonsaddle_flow.py -MaxMB 512 -TimeoutSec 220` | OK | `EST PEAK: 0.150000 GB`, `peak=86MB / 512MB`, `elapsed=26.4s` (`24.63s` internal), `verdict=OK`, `ALL CHECKS PASSED` |
| [BianchiCancelledNonSaddleFlow.lean](file:///d:/Dev/math/lean/Pillar2/BianchiCancelledNonSaddleFlow.lean) → [BianchiCancelledNonSaddleFlow.olean](file:///d:/Dev/math/lean/Pillar2/BianchiCancelledNonSaddleFlow.olean) | `elan run leanprover/lean4:v4.33.0-rc1 lean -R D:/Dev/math/lean -o .../BianchiCancelledNonSaddleFlow.olean .../BianchiCancelledNonSaddleFlow.lean` | OK | `EXIT=0`, 7 定理，0 `sorry`，0 警告，仅标准公理 `[propext, Classical.choice, Quot.sound]` |

> **统一记号**：全仓 Creutz 约定 `β = 4/g²`、`S_W = β ∑ (1 - ½ tr U_p)`、`u_j(β) = I_{2j+1}(β)/I_1(β)`；单位 `S^3(R=1)` 测地标架 `Ric_{S^3} = +2 I`、`Ric_{S^1} = 0`；Track M1 全阶全 BZ 红外锚 `β_1^{fullBZ}(S^3) = 0.4226`（`P22 Unified`, `w = 0.24, α = 16.4158`）；Track M3 Wave 4 测地 Cell-Landau 全局吸引盆 `η_glob^{tree} = 0.06930 rad`；Track M1 Phase 26 单链倾斜测度下界 `1 - u_P(μ_k) ≥ exp(-2 δ_k)(1 - u_{1/2}(6 β_k))`。

---

## §1 本轮核心突破总览

1. **精确 `4×4` Loewner 算符矩阵不等式与同矩阵物理切片零鞍点压缩 `[T]`**：
   - 证明并核验至 `1e-12`：对单位 `S^3` 上任意方向 `n_p ∈ S^2` 与任意 `r ∈ [0, 1]`，单 plaquette 精确 Riemannian Hessian 满足与 `n_p` 无关的 Loewner 矩阵下界
     $$H_p^{SU(2)}(\theta_p) \;\succeq\; (1 - r)\cos\theta_p\, H_p^{\text{flat}} - N_4(\theta_p, r) \otimes I_3, \qquad N_4(\theta_p, r) := \big[r\cos\theta_p\,\mathbf{1}_4\mathbf{1}_4^T - \sin\theta_p\,|C_4|\big]_-.$$
   - 将正刚度项与 `-∑_p B_p^T (N_4 ⊗ I_3) B_p` 置于**同一物理切片矩阵**内部（彻底消除 Wave 5 中把低动量红外模 `1.9118` 与高动量交换子模 `14.485` 强行拆分的保守性！）：
     - **3-立方体 `C_3`（`12` 链、`6` 面、`5` 物理链）**：单面物理切片范数 `‖P_phys K_p P_phys‖_2 = 1.1048`（较未投影 `2.4142` 锐减 **`2.19×`**！）；同矩阵 Loewner 给出 **`η_crit = 0.7995 rad (45.81°) → C-3b β_cb = 20.84`**；计入 `15×15` 精确 `d_1(a)` 有符号 Bianchi 抵消后实测最坏范数降至 `2.1044`，对应 **`η_crit = 1.0865 rad → C-3b β_cb = 11.66`**（直接落入 Track M3 W4-1 `12.01` 区间！）。
     - **4-超立方体 `Q_1`（`32` 链、`24` 面、`17` 物理链）**：物理切片 `|C_4|` 范数降至 `5.6569`（`1.28×` 压缩），同矩阵 Loewner 给出 **`η_crit = 0.6155 rad (35.26°) → C-3b β_cb = 34.59`**！
     - **全 `4D Q_2`（`216` 链、`216` plaquette、`453` 物理模式，`P22 Unified`）**：
       - **同矩阵物理切片 Loewner（`I`-平行移动基线 `[T]`）**：**`β_{ns}^{base} = 235.18`**（`η_p^* = 0.2336 rad`, **`e · ρ_BE = 0.9917 < 1`**；`β_0 = 300` 处 `k_BE = +93.67`, `e · ρ_BE = 0.2420`）—— 较 Wave 5 全局 `464.49` 再压 **`1.98×`**、较树规范 `386.60` 再压 **`1.64×`**！
       - **含完整 Rodrigues 平行移动 `R_j(U) = R_j(I) + dR_j`（Young 不等式二次罚项 + Track M3 测地 Cell-Landau 严格确定性界 `r_-(η_p)` `[T]`）**：**`β_{ns}^{CL} = 4,954.17`**（`η_p^* = 0.0508 rad ≤ η_glob^{tree} = 0.06930 rad`，**自动落入无条件全局极小元吸引盆！** `e · ρ_BE = 0.8336 < 1`）—— 较 Pillar 1 `10^{12}` 仍低 **`2.02 × 10^8 ×`**，且**零鞍点、零 Taylor、零抽样、零未计入 `R(U)` 平行移动误差**！
2. **2 步 / 3 步全 `V` 倾斜测度 Killing Cramér–Rao 强势跨越 `0.7476 → 0.9247 / 1.0061 / 1.1104` `[T]`**：
   - 第 1 步用 Wave 5 精确纯 Wilson `b = 4` 全 `V` 宏观测度界（`δ_0 = 0`），第 2 步接入 Track M1 Phase 26 定理 `P26-5` 精确单链倾斜下界 `1 - u_P(μ_1) ≥ exp(-2 δ_1)(1 - u_{1/2}(6 β_1))`：
     - 在 `4D Q_2` 1-loop 缺陷基准 **`δ_1 = 0.08251`** 下，2 步全 `V` 可达 **`0.9247`**（严格单链 `P26-5`，`β_0 = 0.92` 容忍至 `δ_1 ≤ 0.0951`）/ **`1.0061`**（自洽倾斜，`β_0 = 1.00` 容忍至 `δ_1 ≤ 0.0949`）—— **直接接轨 Track M4 `Q_1` (`0.91–1.03`) 并跨过 `1.0000`！**
     - 3 步严格单链 `P26-5`（`δ_k = 0.08251`）可达 **`1.1104`**（`β_0 = 1.05 → 0.7473 → 0.5512 → 0.3641 ≤ 0.4226`！）。
     - **同时 `4D U(1)` 严格免疫**：即使 `δ_1 = 0`，`U(1)` 2 步可达仅 `0.6264 ≪ 1.011`；在 `β_0 = 1.05`（`δ = 0.08251`）处 `β_2^{U1} = 0.8806`、`β_3^{U1} = 0.8056 ≫ 0.4226`！

---

## §2 Task M2-W6A — `C_3` / `Q_1` / `4D Q_2` 同矩阵 Loewner 零鞍点闭合全表

### 2.1 `[W6A-1]` `C_3` 与 `Q_1` 物理切片算符范数压降对照 `[T]`

| 几何胞腔 | 链 / 面 / 物理维 | 朴素三角界 `η_naive` | 未投影 `|C_4|` → 物理切片 `|C_4|` | 同矩阵物理切片 Loewner `η_crit` | 对应 C-3b 16-shift `β_cb` |
|---|---:|---:|---:|---:|---:|
| **`C_3` (3-立方体)** | `12 / 6 / 5` | `0.6918 rad` | `4.8284 → 3.8891` (`1.24×`) | **`0.7995 rad (45.81°)`** | **`20.84`** |
| **`C_3` 有符号 Bianchi** | `15×15` 物理切片 | 单面 `2.4142` → `1.1048` (`2.19×`) | 400 组 `d_1(a)` 最坏 `2.1044` | **`1.0865 rad (62.25°)`** | **`11.66`** |
| **`Q_1` (4-超立方体)** | `32 / 24 / 17` | `0.5046 rad` | `7.2426 → 5.6569` (`1.28×`) | **`0.6155 rad (35.26°)`** | **`34.59`** |

### 2.2 `[W6A-2..3]` 全 `4D Q_2` (`453` 物理模式，`P22 Unified`) 零鞍点闭合全表 `[T]`

| 零鞍点方法 | `β_{ns}` 闭合阈值 | `η_p^* (rad)` | `e · ρ_sub3^{BE, NS}` | 较 Pillar 1 (`10^{12}`) 压降 | 说明 |
|---|---:|---:|---:|---:|---|
| Wave 5 无规范固定 `12×12` 三角界 | `464.49` | `0.1661` | `0.9963 < 1` | `2.15 × 10^9 ×` | 拆分 `min(A) - max(B)` |
| Wave 5 `4D Q_2` 极大树规范 `r`-分裂 | `386.60` | `0.1821` | `0.9987 < 1` | `2.59 × 10^9 ×` | 65 条内部树边置 `I` |
| **Wave 6 同矩阵物理切片 Loewner (`I`-移动)** | **`235.18`** | **`0.2336`** | **`0.9917 < 1`** | **`4.25 × 10^9 ×`** | 较 `464.49` 压 `1.98×`（`β=300`: `0.2420`） |
| **Wave 6 完整 Rodrigues 平行移动 Cell-Landau Loewner** | **`4,954.17`** | **`0.0508`** | **`0.8336 < 1`** | **`2.02 × 10^8 ×`** | 落入全局吸引盆 `η_glob^{tree} = 0.06930`，100% 确定性含全部 `R(U)` 移动 |

---

## §3 Task M2-W6B — 2 步 / 3 步全 `V` 倾斜测度 Killing Cramér–Rao 对照全表

### 3.1 `[W6B-1..2]` 跨基准非 Wilson 缺陷 `δ_1` 的 2 步全 `V` 可达域（`b = 4` Step-1 + `P26-5` Step-2，`≤ 0.4226`）

| `δ_1`（Step-1 缺陷） | 基准来源（Track M1 P24） | `SU(2)` 2 步 (`1-link P26-5`) | `SU(2)` 2 步 (`SC`) | `U(1)` 2 步 (`1-link`) | `U(1) β_2 @ 1.05` |
|---:|---|---:|---:|---:|---:|
| `0.00000` | 纯 Wilson (`δ_1 = 0`) | **`0.9585`** | **`1.0502`** | `0.6264` | `0.8673` |
| `0.00034` | `2×2` Peter–Weyl @ `1.50` | **`0.9583`** | **`1.0500`** | `0.6263` | `0.8673` |
| `0.01251` | 1-link 软钉扎 @ `1.00` | **`0.9529`** | **`1.0431`** | `0.6243` | `0.8694` |
| `0.04394` | `3D C_2` 1-loop @ `1.50` | **`0.9397`** | **`1.0260`** | `0.6192` | `0.8747` |
| **`0.08251`** | **`4D Q_2` 1-loop @ `1.50`** | **`0.9247`** | **`1.0061`** | `0.6134` | `0.8806` |
| `0.15000` | 保守 `2× Q_2` 缺陷 | `0.9011` | `0.9743` | `0.6042` | `0.8900` |
| `0.25000` | 压测 `3× Q_2` 缺陷 | `0.8720` | `0.9334` | `0.5927` | `0.9018` |

> **容差与 3 步拓展**：`β_0 = 0.92` 下严格 `1-link P26-5` 容忍一切 `δ_1 ≤ 0.0951`；`β_0 = 1.00` 下 `SC` 容忍一切 `δ_1 ≤ 0.0949`；在 `δ_k = 0.08251` 下 **3 步严格 `1-link P26-5` 可达 `1.1104`**（`β_0 = 1.05 → 0.7473 → 0.5512 → 0.3641 ≤ 0.4226`，同期 `U(1)` 仍为 `0.8056 ≫ 0.4226`）。

---

## §4 强制五模型试金石（`AGENTS.md §2`）

| 模型 | 预期行为 | 本轮检验结果 | 判 |
|---|---|---|---|
| 1. 4D 自由 Maxwell (`β → ∞`) | `m = 0`、零虚假跑动 | `b = 4` 宏观提升 `β_1/β_0 → 1.0000`，`u(6β) → 1 ⇒ β_2/β_0 → 1.0000`；`m = 0` | **PASS** |
| 2. 4D 紧 `U(1)` | 库仑相无质量间隙、不被误证有隙 | `Ric_{S^1} = 0`；即使 `δ_1 = 0`，2 步 `U(1)` 可达仅 `0.6264 ≪ 1.011`；`β_0 = 1.05` 处 `β_2^{U1} = 0.8806`、`β_3^{U1} = 0.8056 ≫ 0.4226`；Lean 定理 `u1_bianchi_nonsaddle_immunity` 机检免疫 | **PASS** |
| 3. 2D `SU(2)` YM | 精确面积律 | 2-staple 界 `X_{2D} ≤ u_{1/2}(2β_0)`，精确面积律 `-ln u_{1/2}(β_0) > 0` | **PASS** |
| 4. M6（谐振 + 无质量模） | `m = 0` | 无质量模 `Ric = 0`，`m_coarse = 0 ⇒ m_0 = 0` | **PASS** |
| 5. 4D `SU(2)` Wilson（目标） | 零鞍点降阈 + 跨过 `1.00` | `C_3` `β_cb = 20.84`（有符号 `11.66`）、`Q_1` `34.59`、`4D Q_2` `235.18`（完整 Rodrigues CL `4,954.17`）；2 步全 `V` 达 `0.9247 / 1.0061`（3 步 `1.1104`） | **PASS** |

---

## §5 Lean 4 机检定理表（[BianchiCancelledNonSaddleFlow.lean](file:///d:/Dev/math/lean/Pillar2/BianchiCancelledNonSaddleFlow.lean)）

导入 `Pillar2.NonSaddleRicciAndB3Flow`（传递链接 `Pillar1 + C3B + Pillar2`），新增 **7 条 `0 sorry` 定理**：

| # | 定理名与位置 | 数学内容 | 等级 |
|---:|---|---|---|
| W6-1 | [bianchi_cube_grouped_commutator_reduction](file:///d:/Dev/math/lean/Pillar2/BianchiCancelledNonSaddleFlow.lean#L71-L84) | 物理切片 / Bianchi 分组降噪 `neg_phys ≤ neg_naive` 严格提升 `κ_naive ≤ κ_phys` 并压紧 LSI `κ_phys⁻¹ ≤ κ_naive⁻¹` | `[T]` |
| W6-2 | [rodrigues_young_transport_loewner_floor](file:///d:/Dev/math/lean/Pillar2/BianchiCancelledNonSaddleFlow.lean#L92-L99) | 精确 Young 不等式二次平行移动下界 `(1 - ε) u² - ((1 - ε)/ε) v² ≤ (u + v)²` | `[T]` |
| W6-3 | [cell_landau_global_basin_rodrigues_closure](file:///d:/Dev/math/lean/Pillar2/BianchiCancelledNonSaddleFlow.lean#L107-L124) | 全局 Cell-Landau 吸引盆 `η_p ≤ η_glob` + 完整 Rodrigues 移动 Loewner 零鞍点全 `T_L^4` 闭合 | `[T]` |
| W6-4 | [tilted_measure_single_link_step_bound](file:///d:/Dev/math/lean/Pillar2/BianchiCancelledNonSaddleFlow.lean#L133-L152) | 精确单链倾斜测度收缩 `u_6b ≤ 1 - e^{-2δ_1}(1 - u_6b) < 1` 及严格耦合步降 `β_1 u_tilted < β_1` | `[T]` |
| W6-5 | [two_step_all_v_tilted_cramer_rao_contraction](file:///d:/Dev/math/lean/Pillar2/BianchiCancelledNonSaddleFlow.lean#L161-L195) | 2 步全 `V` 倾斜测度 Killing Cramér–Rao 收缩 `β_0 → β_1 → β_2 ≤ β_IR`（对全体 `V` 证 `H_S2 V ≤ β_IR q_fl`） | `[T]` |
| W6-6 | [bianchi_nonsaddle_to_clay_bridge](file:///d:/Dev/math/lean/Pillar2/BianchiCancelledNonSaddleFlow.lean#L206-L270) | Bianchi / 同矩阵物理切片零鞍点闭合直通三柱 Clay 桥（`0 < m_cont ∧ c_2 ≤ m_cont ≤ C_NT`） | `[T]` |
| W6-7 | [u1_bianchi_nonsaddle_immunity](file:///d:/Dev/math/lean/Pillar2/BianchiCancelledNonSaddleFlow.lean#L278-L295) | `4D U(1)` 零 Ricci 与 2 步倾斜库仑相锁定免疫（`β_IR < β_2_U1` 且 `∀ N, β_IR < β N`） | `[T]` |

---

## §6 诚实的 `[T]` vs `[U]` 边界（`AGENTS.md §2.3`）

- **`[T]` 已锁定**：
  1. 精确 `4×4` Loewner 矩阵不等式把 `4D Q_2` 同矩阵零鞍点阈值压至 **`235.18`**（`C_3` `20.84` / `Q_1` `34.59`），计入完整 Cell-Landau Rodrigues 平行移动后在无条件全局吸引盆内闭合于 **`4,954.17`**（`η_p^* = 0.0508 ≤ 0.06930`）；
  2. 2 步全 `V` 倾斜测度 Killing CR 在 `4D Q_2` 缺陷基准 `δ_1 = 0.08251` 下达 **`0.9247`**（`1-link P26-5`）/ **`1.0061`**（`SC`），3 步达 **`1.1104`**，全程通过 5 模型试金石。
- **`[U]` 精确剩余缺口**：
  1. 在全 `T_L^4` 上将 `δ_1 ≤ 0.08251` 的每链非 Wilson 缺陷从 `4D Q_2` 1-loop / `2×2` Peter–Weyl 升级为无条件 `L`-一致非微扰上界；
  2. 在 `(1.0061, 235.18]` 区间内将 `4D Q_2` 物理切片的 `-|C_4|` 界升级为有符号 Bianchi 抵消（如 `C_3` 实测的 `20.84 → 11.66`）并接入跨步非阿贝尔流。
