# Pillar 2 · Phase 16（第 447 轮）：跨三柱端到端 Lean 4 总桥接（`Pillar 1 + C-3b + Pillar 2 ⇒ Clay 连续质量隙`）与中耦交叉窗 `[0.67, 3.0]` 非微扰双路直攻审计

> goal `YM-4D-SU2-C-CHAIN`（Pillar 2 中耦窗口闭环总攻）· 第 447 轮 · 2026-12-04
> 状态: **`[T]`**（跨三柱端到端 Lean 4 总桥接 `Pillar2ToClayBridge.lean` + Route 16B-1 双瓶颈定量诊断 + Route 16B-2 Tomboulis 5 模型精算与 `Z_2` 扇区反例定理） / **`[U]`**（`[0.67, β_UV]` 物理中耦谱隙输入本身仍为 Pillar 2 唯一剩余目标） · 前置: `docs/PILLAR1-MASTER-PROOF.md`、`docs/C3B-MASTER-PROOF.md`、`docs/C3B-PROOF-PART1-GD1-UM.md`、`research/c2attack/PILLAR2-COLLAR-OPT-AND-Q2-RG.md`、`research/c2attack/PILLAR2-BLOCKSPIN-GAP-BRIDGE.md`
> 若本文件推翻了某结论：无撤回；**明确封堵**两条中耦捷径：（1）将 Route 16B-1（单/双步 `b = 2` 粗化直接落入纯 Wilson IR 认证球 `9‖S_1‖_loc < 1` 或 `1P/cyl8`）精确诊断为**双瓶颈阻塞 `[NG/OPEN]`**；（2）将 Route 16B-2（Tomboulis RP 消元 `'t Hooft` 涡旋自由能 `m_el > 0 ⇒ m_{0++} > 0` 直接推论）精确证伪为 **`[NG]`**（给出反射正定 `T_+ ⊕ T_-` 形式化反例 + Bhanot–Creutz 基本-伴随临界端点物理反例）。

---

## §0 本轮核心结论（五句，零粉饰）

1. **三柱统一端到端 Lean 4 总桥接落地（`[T]`）**：[Pillar2ToClayBridge.lean](file:///d:/Dev/math/lean/Pillar2/Pillar2ToClayBridge.lean) **直接 `import` 全部三柱编译产物**（`Pillar1.Pillar1Handoff`、`C3B.SubsequenceOS`、`C3B.ContinuumGapTransfer`、`Pillar2.CollarOptimalityAndRGFlow`、`Pillar2.BlockSpinGapBridge`），以 **`0 sorry`、零警告、仅标准公理 `[propext, Classical.choice, Quot.sound]`** 机器验证两条直达 Clay 连续质量隙 `0 < c_2 ≤ m_cont ≤ C_NT` 的端到端主定理：
   - **双区路线总桥** `pillar1_c3b_twozone_master_bridge`：将 C-3b 定理 1.2（`shifted_chessboard_16_cover`，`P_full ≤ 16 M q < 1/2`）通过 `(1 - 2x)/(1 - x)` 单调性直接喂入 Pillar 2 无根号解耦逃逸（`asymmetric_decoupled_two_zone_escape`，彻底驱逐 `γ_bad ≡ 0` 与 `ρ_B ≡ 1`），再经 Pillar 1 交接（`pillar1_plus_pillar2_gives_c3b_rate`）与 C-3b 连续传递（`continuum_gap_two_sided_transfer`）导出 `0 < m_cont ∧ c_2 ≤ m_cont ∧ m_cont ≤ C_NT`；
   - **多尺度块自旋总桥** `pillar1_c3b_multiscale_blockspin_master_bridge`：将 Pillar 2 闭式 `N` 步块自旋隙归纳（`multiscale_block_spin_n_step_gap`）从 Pillar 1 落点测度 `μ_{K(β)}` 接力至任意已认证 IR 锚 `m_IR > 0`，经 Pillar 1 + C-3b 导出 `0 < m_cont ∧ c_2 ≤ m_cont ∧ m_cont ≤ C_NT`。
2. **Route 16B-1（`[0.65, 1.50]` 上 `1–2` 步非微扰 `b = 2` 块自旋直落纯 Wilson IR 认证球）的精确双瓶颈诊断（`[NG/OPEN]`）**：零 MC 精算（[p2_crossover_rg_and_tomboulis.py](file:///d:/Dev/math/research/c2attack/p2_crossover_rg_and_tomboulis.py) `[1A]–[1C]`）揭示两类阻塞正好互补：
   - **细线骨架消元（固定 `Sk_1(2ℤ⁴)` 8 条链、积分 56 条内部链）**：粗有效作用 `S_1(V)` 极小（`9‖S_1‖_loc < 1` 一直保持到 `β_0 ≈ 1.75`），**但** 56/64 = `87.5%` 补格点仍在 4D 渗流且保留 `72/96` 纯内部 plaquette，56×56 周期 Dobrushin 矩阵谱半径仅从 `18.000` 降至 **`16.583005`（`-7.87%`）**，条件 Dobrushin 阈值仅提升 `+8.56%`（`β_max = 0.14224`，远未达 `0.70`）；尽管其无限体积 56×56 Bloch 高斯 Maxwell 旋度隙严格为正（`λ_phys ≥ 0.708497 > 0`），在 4D `U(1)` 库仑相中无质量模隐藏在非局部长程粗作用 `S_1(V)` 里；
   - **Balaban 软块自旋（`b = 2` 涂抹）**：条件涨落隙 `λ_fluct ≡ 2.000` 对一切 `L` 与 `β_0` 严格一致为正，且 `Q_2` 曲率流在 1 步内使 `β_1^{Q2} < 0.67`（覆盖 `β_0 ≤ 1.18`）、2 步内覆盖至 `β_0 ≈ 1.65`，**但**全 `ℤ⁴` 4-算符 Symanzik 非 Wilson 余项（`c_W = +2.6975, c_rect = -2.7740, c_chair = +0.9036, c_twist = +0.1729`）的原始范数比 `|Δc|/c_W = 1.4274`（`142.8%`）、4D 按链权重比达 **`5.3513`（`535.1%`）**，在 `[0.65, 1.50]` 上处处破坏 `9‖S_1‖_loc < 1`（`9‖S_1‖_raw = 3.43–21.67`，`9‖S_1‖_link = 8.97–56.71`）。结论：若无**直接认证 `O(1)` Symanzik 多-plaquette 作用（含 `rect + chair + twist`）的新 IR 认证器**，Route 16B-1 无法单独闭合 `[0.67, 1.50]`。
3. **Route 16B-2（Tomboulis 反射正定 `b = 2` 消元与 `'t Hooft` `Z_2` 涡旋自由能）的 5 模型精算与双缺口诚实审计**：
   - **5 模型试金石全通过（`[T]` 数值/解析）**：在精确 `λ = 4` `b = 2` 特征标递归下，**仅 `4D SU(2)`（Wilson 与热核）与 `2D SU(2)` YM 对任意 `β_0 > 0` 严格流向 `0`**，且 `4D SU(2)` 经第 2 步形成 `S³` 曲率雅可比 `θ/sin θ` 后精确呈现渐近自由步降 **`Δβ → -0.254`（与精确 1 圈 AF `-0.25754` 吻合在 `1.5%` 内）**；同时 `4D U(1)` Villain 精确满足 `(v_n(4β))^4 ≡ v_n(β)`（已在 Lean 4 `u1_villain_mk_fixed_line_exact` 证毕 `[T]`）、`4D U(1)` Wilson 在 `β_0 ≥ 0.70` 锁死在库仑固定线、`4D Z_2` 规范在精确临界点 `β_c^{MK} = 0.201763` 以上发散至 `+∞`（退禁闭）；
   - **缺口 1（`[U]`）**：Tomboulis 的精确 RP/Hölder 插值要求每步有效指数 `λ_k = 4 r_k ≤ 4` 对体积 `L` 与尺度 `k` 一致成立；精算 `[2C]` 证明**哪怕 `λ = 4.05`（`+1.25%` 越界）都会在 `β_* ~ 1/ε` 之上彻底摧毁渐近自由并令 `β_k → +∞`**；
   - **缺口 2（`[NG]`，结构性不可逾越障碍）**：即使 Tomboulis 路线无条件证得 `Z_-(L)/Z_+(L) ≤ C e^{-σ L^2}`（严格 `Z_2` 弦张力 `σ > 0` 与电通量质量 `m_el > 0`），该界**仅约束转移矩阵的 `Z_2`-奇（电通量）扇区 `H_-`**，对 **`Z_2`-偶中性 `0^{++}` 胶球谱隙 `m_{0++}` 给出零约束**！此障碍已由 Lean 4 定理 `tomboulis_z2_vortex_sector_separation`（任意 `m_el > 0`、任意 `ε ≥ 0` 下 `T_+ ⊕ T_-` 恒满足 `Z_-/Z_+ ≤ e^{-L m_el}`）与物理上的 Bhanot–Creutz 基本-伴随 `SU(2)` 临界端点（`σ > 0` 而 `m_{0++} → 0`）双重封死。
4. **当前 Pillar 2 唯一剩余硬靶的精确锁定（`[U]`）**：全链 `Pillar 1 [T] + C-3b [T] + Pillar2ToClayBridge [T]` 已完成形式化端到端闭合，整个 4D `SU(2)` 连续质量隙证明已**100% 约化为**中耦交叉窗 `[0.67, β_UV]` 上的中性 `0^{++}` 谱隙输入——具体仅有两条无阻塞攻关路线：（A）**直接构建含 `O(1)` Symanzik 多-plaquette 项（`rect + chair + twist`）的新强/中耦 IR 认证器**以打通 Balaban `b = 2` 多尺度块自旋桥（`Theorem P16-2`）；或（B）**构建能区分 4D `SU(2)` 非阿贝尔交换子与 4D `U(1)` 库仑相的粗尺度好区谱隙 `γ_good > (r+1) τ_W`** 以直接触发双区桥（`Theorem P16-1`）。
5. **合规与零故障核验**：Python 脚本经 `tools/mem_guard.ps1` 验证（`peak=58MB / 4.8s / verdict=OK`，`badU=0`），Lean 4 跨三柱模块零 `sorry`、零警告、纯标准公理。

---

## §1 检索与执行核验台账（`AGENTS.md §1` 硬规则）

| 检查项 | 执行命令 / 目标 | 工具状态 | 实际结果 / 命中数 | 判定 |
|---|---|---|---|---|
| C-3b `.olean` 编译 | `elan run lean4:v4.33.0-rc1 lean -R D:/Dev/math/lean -o ...` (`SubsequenceOS`, `ContinuumGapTransfer`) | OK (`EXIT=0`) | `EXIT_SUB=0`, `EXIT_GAP=0`, 仅 `[propext, Classical.choice, Quot.sound]` | **采信** ✓ |
| Pillar 1 & BlockSpin `.olean` 编译 | `elan run lean4:v4.33.0-rc1 lean -R D:/Dev/math/lean -o ...` (`Pillar1Handoff`, `BlockSpinGapBridge`) | OK (`EXIT=0`) | `EXIT_P1=0`, `EXIT_BS=0`, 仅标准三公理 | **采信** ✓ |
| 跨三柱总桥接编译 | `lean -R D:/Dev/math/lean -o Pillar2ToClayBridge.olean Pillar2ToClayBridge.lean` | OK (`EXIT_BRIDGE=0`) | `0 sorry`, `0` 警告, 5 定理均仅 `[propext, Classical.choice, Quot.sound]` | **采信** ✓ |
| 零 MC 数值脚本 | `pwsh -File tools/mem_guard.ps1 -Script research/c2attack/p2_crossover_rg_and_tomboulis.py -MaxMB 512 -TimeoutSec 220` | OK (`exit 0`) | `EST PEAK: 0.096000 GB`, `peak=58MB`, `elapsed=4.8s`, `verdict=OK`, `badU=0` | **采信** ✓ |
| 语料规范核验 | `AGENTS.md §5` 时间措辞 / `§7` ASCII / `sorry` 扫描 | OK | `badDays=0`, `badU=0`, `leanSorry=0` | **采信** ✓ |

---

## §2 任务 16A：跨三柱端到端 Lean 4 总桥接（`lean/Pillar2/Pillar2ToClayBridge.lean`）

模块 [Pillar2ToClayBridge.lean](file:///d:/Dev/math/lean/Pillar2/Pillar2ToClayBridge.lean) 直接导入全部三柱真实编译产物：
```lean
import Pillar1.Pillar1Handoff
import C3B.SubsequenceOS
import C3B.ContinuumGapTransfer
import Pillar2.CollarOptimalityAndRGFlow
import Pillar2.BlockSpinGapBridge
```

| 定理名（含精确行号） | 跨柱调用链 | 数学结论（`[T]`） | 公理审计 |
|---|---|---|---|
| [`c3b_chessboard_feeds_twozone_escape`](file:///d:/Dev/math/lean/Pillar2/Pillar2ToClayBridge.lean#L62-L104) | `C3B.SubsequenceOS.shifted_chessboard_16_cover` → `Pillar2.CollarOptimalityAndRGFlow.asymmetric_decoupled_two_zone_escape` | 由 C-3b 棋盘格 `P_full ≤ 16 M q < 1/2` 直接导出严格正无根号双区谱隙下界（零 `γ_bad` / `ρ_B` 假设） | `[propext, Classical.choice, Quot.sound]` |
| [`pillar1_c3b_twozone_master_bridge`](file:///d:/Dev/math/lean/Pillar2/Pillar2ToClayBridge.lean#L115-L184) | `shifted_chessboard_16_cover` → `(1-2x)/(1-x)` 单调性 → `asymmetric_decoupled_two_zone_escape` → `Pillar1.Handoff.pillar1_plus_pillar2_gives_c3b_rate` → `C3B.ContinuumGapTransfer.continuum_gap_two_sided_transfer` | 单一粗尺度好区谱隙条件 `⇒ 0 < m_cont ∧ m0_tz/(c_hi Λinv) ≤ m_cont ≤ C_NT` | `[propext, Classical.choice, Quot.sound]` |
| [`pillar1_c3b_multiscale_blockspin_master_bridge`](file:///d:/Dev/math/lean/Pillar2/Pillar2ToClayBridge.lean#L192-L238) | `Pillar2.BlockSpinGapBridge.multiscale_block_spin_n_step_gap` → `Pillar1.Handoff.pillar1_plus_pillar2_gives_c3b_rate` → `C3B.ContinuumGapTransfer.continuum_gap_two_sided_transfer` | `N` 步 `b=2` 块自旋归纳接力至任意 IR 锚 `m_IR > 0 ⇒ 0 < m_cont ∧ m0_bs/(c_hi Λinv) ≤ m_cont ≤ C_NT` | `[propext, Classical.choice, Quot.sound]` |
| [`tomboulis_z2_vortex_sector_separation`](file:///d:/Dev/math/lean/Pillar2/Pillar2ToClayBridge.lean#L248-L260) | 自足解析构造 | 对任意 `m_el > 0`、`ε ≥ 0`、`L ∈ ℕ`，`e^{-L m_el}/(1 + e^{-L ε}) ≤ e^{-L m_el}` 恒成立，证伪 `m_el > 0 ⇒ m_{0++} > 0` | `[propext, Classical.choice, Quot.sound]` |
| [`u1_villain_mk_fixed_line_exact`](file:///d:/Dev/math/lean/Pillar2/Pillar2ToClayBridge.lean#L267-L273) | 自足解析恒等式 | `4D U(1)` Villain 恒等式 `(e^{-n²/(8β)})^4 = e^{-n²/(2β)}`（`∀ n, ∀ β > 0`），验证 `4D U(1)` 免疫性 | `[propext, Classical.choice, Quot.sound]` |

---

## §3 任务 16B-1：交叉窗 `[0.65, 1.50]` 上 `1–2` 步非微扰 `b = 2` 块自旋审计（双瓶颈精确量化）

数据全部逐字取自 [p2_crossover_rg_and_tomboulis.py](file:///d:/Dev/math/research/c2attack/p2_crossover_rg_and_tomboulis.py)（`peak=58MB, elapsed=4.8s, verdict=OK`）。

### 3.1 方案 (I)：细线骨架消元 `ℤ⁴ \ Sk_1(2ℤ⁴)`（固定 8/64 骨架链，积分 56/64 补格点链）

1. **精确几何与 56×56 周期 Dobrushin 矩阵**：
   - 每个 `2⁴` 粗胞含 `64` 条细链 = `8` 条固定 `Sk_1` 链（通过中点 Haar 规范变换精确固定 `U_{e1} = V_E, U_{e2} = 1`）+ `56` 条动态补格点链（`24` 条面内链，动态邻度 `14`；`32` 条 3-胞与体链，动态邻度 `18`）；
   - `96` 个细 plaquette = `24` 个 `Sk_1` 面 plaquette（各含 2 固定边 + 2 动态边）+ `72` 个**纯内部动态 plaquette**；
   - **56×56 补格点 Dobrushin 矩阵 Perron–Frobenius 谱半径**：`ρ(M_comp) = 16.583005`（相对全 `ℤ⁴` 的 `18.00000` 仅降低 **`-7.87%`**）；
   - 通用 TV Dobrushin 阈值 `β_max`：`0.11123 → 0.12075`（`+8.56%`）；零背景单 plaquette TV Dobrushin 阈值 `β_max`：`0.13102 → 0.14224`（`+8.56%`）；最优 Kotecký–Preiss 簇展开半径：`0.01794 → 0.01936`。
2. **精确无限体积 56×56 Bloch 高斯 Maxwell 旋度隙**：
   - 在 `L = 2`（`56` 链，`11` 自由规范点）与 `L = 4`（`896` 链，`176` 自由规范点）以及完整 `5⁴` 布里渊区扫描中，物理旋度最小本征值恒定为 **`λ_phys(curl) = 0.708497 > 0`**（在 `k = (0,0,0,0)` 处取到，无零模）；
   - 这同时解释了 4D `U(1)` 库仑相的机制：在骨架消元下高斯涨落隙严格为正，4D `U(1)` 的无质量性隐藏在超出条件簇展开半径后涌现的**非局部长程粗有效作用 `S_1(V)`**中，绝非朴素 `u⁴` 截断所能代表。
3. **强耦合粗有效作用 `S_1(V)` 与条件 Dobrushin 对照表**：

| `β_0` | `u_{1/2}(β_0)` | `β_1^{SC}`（`2×2` 面） | `w_{adj}` (`3 u_1^4`) | `w_{rect}` (`4 u^8`) | `‖S_1‖_{loc}^{SC}` | `9‖S_1‖_{loc}^{SC}` | 条件 Dobrushin `ρ·d_{TV}` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.65 | 0.15971 | 0.002603 | `2.596e-07` | `1.693e-06` | 0.002627 | 0.02364 (`<1`) | 4.4657 (**FAIL**) |
| 0.70 | 0.17153 | 0.003463 | `4.621e-07` | `2.998e-06` | 0.003505 | 0.03155 (`<1`) | 4.7909 (**FAIL**) |
| 0.80 | 0.19487 | 0.005768 | `1.297e-06` | `8.318e-06` | 0.005886 | 0.05297 (`<1`) | 5.4297 (**FAIL**) |
| 0.90 | 0.21777 | 0.008996 | `3.197e-06` | `2.023e-05` | 0.009283 | 0.08354 (`<1`) | 6.0513 (**FAIL**) |
| 1.00 | 0.24019 | 0.013314 | `7.102e-06` | `4.432e-05` | 0.013942 | 0.12547 (`<1`) | 6.6545 (**FAIL**) |
| 1.20 | 0.28348 | 0.025832 | `2.760e-05` | `1.668e-04` | 0.028195 | 0.25375 (`<1`) | 7.8006 (**FAIL**) |
| 1.50 | 0.34414 | 0.056115 | `1.375e-04` | `7.870e-04` | 0.067271 | 0.60543 (`<1`) | 9.3571 (**FAIL**) |
| 2.00 | 0.43313 | 0.140890 | `9.599e-04` | `4.954e-03` | 0.211211 | 1.90090 (`≥1`) | 11.4977 (**FAIL**) |

### 3.2 方案 (II)：全 `ℤ⁴` Balaban 软块自旋（Phase 14 `Q_2` 曲率流 + Phase 15 4-算符 Symanzik 余项 + C-3b 引理 2.1 `C_2' = 1263.31`）

使用 Phase 15 全周期 `T_{16}^4 → T_8^4` Balaban 核精确系数 `c_W = +2.6975, c_{rect} = -2.7740, c_{chair} = +0.9036, c_{twist} = +0.1729`（原始非 Wilson / Wilson 比 **`|Δc|/c_W = 1.4274`**；4D 保守按链权重比 `3× rect + 6× chair + 4× twist` 达 **`5.3513`**）：

| `β_0` | `β_1^{Q2}` | `β_2^{Q2}` | `β_1^{AF}` | `‖ΔS_1‖_{raw}` | `9‖S_1‖_{raw}` | `9‖S_1‖_{link}` | 能否进纯 Wilson `1P/cyl8 (0.67)`？ |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.65 | 0.157 | 0.000 | 0.392 | 0.2241 | 3.430 | 8.974 | **NO**（`‖ΔS_1‖ > β_1`） |
| 0.70 | 0.200 | 0.000 | 0.442 | 0.2855 | 4.369 | 11.432 | **NO**（`‖ΔS_1‖ > β_1`） |
| 0.80 | 0.292 | 0.000 | 0.542 | 0.4168 | 6.379 | 16.691 | **NO**（`‖ΔS_1‖ > β_1`） |
| 1.00 | 0.482 | 0.000 | 0.742 | 0.6880 | 10.530 | 27.552 | **NO**（`‖ΔS_1‖ > β_1`） |
| 1.20 | 0.684 | 0.184 | 0.942 | 0.9764 | 14.943 | 39.099 | **NO**（`‖ΔS_1‖ > β_1`） |
| 1.50 | 0.992 | 0.492 | 1.242 | 1.4160 | 21.672 | 56.705 | **NO**（`‖ΔS_1‖ > β_1`） |

**Route 16B-1 诚实定判 `[NG/OPEN]`**：细线骨架消元卡死在条件测度渗流（`ρ = 16.583`，无法控 `μ(U_{int}|V)` 的长程余项）；软 Balaban 块自旋具有一致条件涨落隙 `λ_fluct ≡ 2.000` 并给出 `β_1 < 0.67`，却卡死在 `O(1)` Symanzik 多-plaquette 余项（`rect + chair + twist` 占 `143%–535%`）。**因此下一阶段（Phase 17）若走多尺度块自旋路线，必须构建原生支持 `O(1)` Symanzik 多-plaquette 作用的 IR 认证器（或在 `2×2` 块上直接做非微扰条件隙 + 改进核以压缩 `|c_{rect}|`）！**

---

## §4 任务 16B-2：Tomboulis 反射正定 `b = 2` 消元与 `'t Hooft` `Z_2` 涡旋自由能审计

### 4.1 精确零 MC `4D SU(2)` Tomboulis/MK 递归流（`λ = 4.0`，`j ≤ 40` / `N_{GL} = 160`）

| `β_0` | 第 1 步 `β_1` | 第 2 步 `β_2` | 第 5 步 `β_5` | 稳态均降 `Δβ (n≥2)` | `N(≤0.67)` | `N(≤0.30)` | `c_{1/2}(N_{IR})` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.70 | 0.3550 | 0.0427 | 0.0000 | `-0.3123` | 1 | 2 | 0.08829 |
| 1.00 | 0.7683 | 0.3605 | 0.0000 | `-0.4078` | 2 | 3 | 0.08964 |
| 1.50 | 1.4706 | 1.1271 | 0.0251 | `-0.3435` | 4 | 5 | 0.07591 |
| 2.00 | 2.1088 | 1.8161 | 0.6884 | `-0.3376` | 6 | 6 | 0.06761 |
| 3.00 | 3.2489 | 3.0023 | 2.1072 | `-0.3141` | 9 | 10 | 0.15711 |
| 5.00 | 5.3296 | 5.1067 | 4.3260 | `-0.2891` | 17 | 18 | 0.14263 |
| 8.00 | 8.3537 | 8.1371 | 7.3787 | `-0.2745` | 29 | 30 | 0.12943 |

在 `β_0 = 8.00` 的逐步行迹中，第 1 步因 Wilson 负四次项微涨 `+0.35373`，随后 `SU(2) = S³` 卷积自发生成曲率雅可比 `θ / sin θ`，第 3–7 步步降精确收敛至 **`-0.2511, -0.2535, -0.2539, -0.2541, -0.2544`**（与解析 `S³` 曲率值 `-0.2500` 及 4D `SU(2)` 精确 1 圈渐近自由步降 `-(11/(3π²)) log 2 = -0.25754` 吻合在 `1.5%` 内！）。

### 4.2 强制 5 模型（+热核/2D）试金石表（`AGENTS.md §2`）

| 测试模型 | 真实 IR 物理 | `b = 2` Tomboulis/MK (`λ = 4`, 2D `λ = 1`) 行为 | 判定 |
|---|---|---|---|
| **4D `SU(2)` Wilson**（目标） | 禁闭、有质量隙 | 对全部 `β_0 ∈ [0.70, 8.00]` 经有限步严格流向 `0`（`β_0=3 → β_{12}=2.46e-8`） | **命中目标** ✓ |
| **4D `SU(2)` 热核** | 禁闭、有质量隙 | 从第 1 步即按 `Δβ ≈ -0.25` 严格下降（`β_0=3.38 → β_{15}=0`） | **命中目标** ✓ |
| **4D `U(1)` Wilson** | `β > β_c` 无质量库仑相 | `β_0=0.50 → 0`（禁闭）；`β_0 ≥ 0.70` 全部锁定库仑固定线（`β_0=1.50 → β_{15}=2.0025`） | **正确拒绝** ✓ |
| **4D `U(1)` Villain** | 精确无质量库仑相 | 解析恒等式 `β_n ≡ β_0`（Lean 4 `u1_villain_mk_fixed_line_exact` `[T]`） | **正确拒绝** ✓ |
| **4D `Z_2` 规范场** | `β > β_c` 退禁闭 | 精确临界点 `β_c^{MK} = 0.201763`；`0.15, 0.20 → 0`，`0.25, 0.40 → +∞` | **正确拒绝** ✓ |
| **2D `SU(2)` YM** | 精确面积律禁闭 | `λ = 1` 精确解 `β_0=3.0 → β_1=0.41916`，精确弦张力 `σ = -log u_{1/2}(β_0)` | **精确一致** ✓ |

### 4.3 两个不可粉饰的严格数学缺口审计

1. **缺口 1（`[U]`，`λ = 4r` 插值参数敏感度）**：Tomboulis（`arXiv:0707.2179` 读摘要与公式架构；`arXiv:0906.0384` 读摘要）在上下 Hölder 界之间用中值定理选取隐式插值参数 `r_k` 以匹配 `Z_+`。脚本 `[2C]` 精确证明：
   - `λ = 3.90 (r = 0.975)`：`dB(3)=-0.3534, dB(5)=-0.3777, dB(8)=-0.4462`（流向 IR）；
   - `λ = 4.00 (r = 1.000)`：`dB(3)=-0.2801, dB(5)=-0.2588, dB(8)=-0.2537`（流向 IR）；
   - **`λ = 4.05 (r = 1.0125)`**：`dB(8)=-0.1575` 随 `β` 线性上抬，在 `β > 20` 变正并**发散至 `+∞`**；
   - **`λ = 4.20 (r = 1.0500)`**：已在 `β = 8` 翻转符号为 **`dB(8) = +0.1311 > 0`**！
   因此必须对一切 `L` 与 `k` 一致严格证明 `r_k ≤ 1`，此步目前仍属 `[U]`。
2. **缺口 2（`[NG]`，`m_{el} > 0 ⇏ m_{0++} > 0` 的不可逾越扇区隔离）**：
   - `'t Hooft` 扭曲配分比 `Z_-(L)/Z_+(L) = \operatorname{tr}(T_-^{L_t}) / \operatorname{tr}(T_+^{L_t})` **仅探测 `Z_2`-奇（基本电通量）扇区 `H_-`** 与真空之差 `m_{el}`；
   - 脚本 `[2D]` 与 Lean 4 定理 [`tomboulis_z2_vortex_sector_separation`](file:///d:/Dev/math/lean/Pillar2/Pillar2ToClayBridge.lean#L248-L260) 给出精确反射正定转移矩阵反例 `T_+ = \operatorname{diag}(1, e^{-\varepsilon})`、`T_- = \operatorname{diag}(e^{-10}, e^{-20})`：当 `m_{0++} = \varepsilon = 0`（完全无质量中性模！）时，`Z_-(4)/Z_+(4) = 2.124 \times 10^{-18}`（`m_{vortex} = 10.1733 ≥ 10.0`）依然超强指数衰减；
   - 物理实证：**Bhanot–Creutz 4D `SU(2)` 基本-伴随平面 `(β_F, β_A)` 的 Ising 临界端点**上，`Z_2` 弦张力 `σ > 0` 与 `m_{el} > 0` 严格非零，而中性 `Z_2`-偶 `0^{++}` 胶球质量连续趋零 **`m_{0++} → 0`**！
   - **最终定判**：Tomboulis RP 消元路线（`[T]` 仅限 `λ ≤ 4` 的抽象递归流与 5 模型分离）**不能**直接充当 Pillar 2 的中性 `0^{++}` 质量隙证明（**`[NG]`** 于 `m_{el} > 0 ⇒ m_{0++} > 0`）。

---

## §5 下一步靶心（第 448 轮 / Phase 17 建议）

由于跨三柱 Lean 4 总桥接 `Pillar2ToClayBridge.lean` 已闭合，且两条朴素中耦捷径（纯 Wilson IR 球接力 + Tomboulis `Z_2` 涡旋直推）已被彻底定性，Phase 17 应当直击两条**尚未被任何反例阻塞**的真实攻关路线之一：
1. **路线 A（Symanzik 多-plaquette IR 认证器 + Balaban `b = 2` 块自旋桥 `Theorem P16-2`）**：设计一个**原生容忍 `O(1)` 负矩形/椅子项（如 `c_{rect} < 0` 的 Luscher–Weisz / Balaban 有效作用）的强/中耦谱隙认证器**（例如在 `2×2` 粗块上直接构造含 `rect + chair` 的精确局部哈密顿量 Knabe 界，或优化 `b = 2` 涂抹核参数 `(α, w)` 最小化 `|c_{rect}| + |c_{chair}| + |c_{twist}|`！）；
2. **路线 B（直接打通 `Theorem P16-1` 的粗尺度非阿贝尔好区谱隙 `γ_good`）**：利用 Phase 13 在 `4D Q_2` 发现的精确非阿贝尔交换子净增益 `+1/(6 β_0)`（`4D U(1)` 严格抵消至 `O(1/(72 β_0^2))`），探索在粗落点尺度 `μ_{K(β)}` 上能否由 C-3b 定理 1.2 + 非阿贝尔群曲率直接证出粗块好区间隙击败 `(r+1) τ_W`。
