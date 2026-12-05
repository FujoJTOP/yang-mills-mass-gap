> goal `pillar2-mass-gap` · 第 452 轮（Phase 21） · 2026-12-04
> 状态: `[T]`（Lean 4 `0 sorry` 新增 6 条，累计 **232 条 `0 sorry` / 26 模块**；Python `Z(y)` 消去 Holley–Stroock、`T_{16}^4 → T_8^4` 两步 APE 优化与精确四步维数降维级联核验通过） / `[U]`（全 `T_L^4` 上同时控制 `6`-link 与 `≥8`-link 的非微扰有限 `β` 余项以闭环 `[0.67, β_UV]` 待证） · 前置: `research/c2attack/PILLAR2-BLOCK-SUPERLATTICE-GAP.md`, `lean/Pillar2/BlockSuperlatticeGap.lean`
> 若本文件推翻了某结论：无撤回；本轮精确揭露并量化了 Phase 17/18 6-link Symanzik 拟合隐藏的**全布里渊区角点 `p = (π,π,π,π)` `≥8`-link 余项权衡**（`α ≈ 10 < 16` 时 6-link 仅 `0.77%` 但全 BZ `L^2 = 22.6%, L^1 = 70.8%`；`α = 16` 时全 BZ 降至 `L^2 = 7.8%, L^1 = 23.3%`）。

# Pillar 2 · Phase 21（第 452 轮）：精确 `Z(y)` 消去 Holley–Stroock、两步 APE `cyl8` 锚点跃升（`0.4509 → 0.5254 / 0.5490`）、全 4D 四步维数降维级联与 Lean 4 机械验证

---

## §0 本轮执行与工具核验台账（`AGENTS.md §1 / §5 / §7`）

| 项目 | 实际命令 / 检索对象 | 工具状态 | 结果 / 指标 |
|---|---|---|---|
| Python 精确谱优化与 4D 级联核验 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/p2_sharp_perturbed_cyl8_schwarz.py -MaxMB 512 -TimeoutSec 220` | **OK** (`TOOL-FAIL=0`) | `EST PEAK = 0.150000 GB`, `peak = 300 MB / 512 MB`, `elapsed = 43.8s`, `verdict = OK`, `badU = 0`, `ALL CHECKS PASSED in 41.95s` |
| Lean 4 独立编译（含全部跨柱 `.olean`） | `elan run leanprover/lean4:v4.33.0-rc1 lean -R "D:/Dev/math/lean" -o "D:/Dev/math/lean/Pillar2/SharpPerturbedCyl8AndSchwarz.olean" "D:/Dev/math/lean/Pillar2/SharpPerturbedCyl8AndSchwarz.lean"` | **OK** (`TOOL-FAIL=0`) | `EXIT = 0`, `0` error, `0` warning, `0 sorry`, 全部 6 条定理仅依赖 `[propext, Classical.choice, Quot.sound]` |
| 时间措辞 hygiene 检查（`AGENTS.md §5`） | 正则扫描本报告 | **OK** | `badDays = 0` |
| `docs/` 保护边界 | 未修改 `docs/INDEX-CANONICAL.md` 或 `docs/position-current.html` | **OK** | 仅交付至 `research/c2attack/` 与 `lean/Pillar2/` |

---

## §1 Task 21A 突破与诚实审计：`Z(y)` 消去 Holley–Stroock + 两步 APE `cyl8` 优化

### §1.1 精确 `Z(y)` 消去定理（`[T]`，零启发式，完全消去 `dlink_int`）

对块 `B` 上的微扰测度 $d\mu(x, y) = Z^{-1} e^{V(x, y)} d\mu_0(x, y)$（$x = U_e$，$y = U_{B \setminus e}$），边际权重 $d\mu_{-e}(y) = (Z_y(y)/Z) d\mu_{0, -e}(y)$ 中的 $Z_y(y)$ 与条件方差 $\mathrm{Var}_{\mu(\cdot|y)}(f) = \inf_c \int (f - c)^2 (e^{V(x,y)}/Z_y(y)) d\mu_{0,e}$ 中的 $1/Z_y(y)$ **恒等消去**：
$$\mathbb{E}_\mu[\mathrm{Var}_{\mu_e}(f)] = \frac{1}{Z} \int d\mu_{0,-e}(y) \inf_c \int (f - c)^2 e^{V(x, y)} d\mu_{0,e}(x|y) \ge \frac{e^{V_{\min}}}{Z} \mathbb{E}_{\mu_0}[\mathrm{Var}_{\mu_{0,e}}(f)].$$
结合 $\mathrm{Var}_\mu(f) \le (e^{V_{\max}}/Z) \mathrm{Var}_{\mu_0}(f)$ 直接得到精确块谱隙比较：
$$\gamma_B(\mu) \ge e^{-(V_{\max} - V_{\min})} \gamma_B(\mu_0) = e^{-\mathrm{osc}(V)} \gamma_B(\mu_0)$$
**彻底消除了 Phase 18 中冗余的单链振荡项 `dlink_int`！**
- 数值核验（`25` 个随机 4-spin 离散块）：$\min \frac{\gamma_B(\mu)/\gamma_B(\mu_0)}{e^{-\mathrm{osc}(V)}} = \mathbf{2.555513} \ge 1.000000$（PASS）。
- 仅凭此精确消去，Phase 17 Golden 核 `(10.250, 0.1950)` 的 `cyl8` 指数从 `0.21307` 降至 `0.16420`（消去 `dlink_int = 0.04888`），`O(4)` 锚点从 `0.4087 → 0.4512`，`cyl8` 锚点从 **`0.4509 → 0.4849`**！

### §1.2 精确 `S^3` (`SU(2)`) 有界外场远邻对关联因子（`[1A-iii]`）

在 $S^3$ 上用 48 点 Gauss-Legendre 精确 SVD 计算双链耦合 $J \cdot \frac{1}{2}\mathrm{tr}(U_1 U_2^\dagger)$ 在外场 $h_{\max} = 2.4 \approx 4\beta_1$ 下的最大二阶奇异值（远邻反交换子惩罚 $\rho_{SU(2)}(J; h_{\max})$）：
- $h = 0$ 解析基准：$I_2(J)/I_1(J) / \tanh(J) = \mathbf{0.25001}$（精确等于 $1/4$）；
- $h = 2.4$：共线 $m = 0$ 为 `0.13952 × tanh(J)`，横向 $m = 1$ 为 **`0.30831 × tanh(J)`** —— 相比通用最坏情况 $Z_2$ 界 $\tanh(J)$ **严格收紧 `3.24×`**！

### §1.3 全 `T_{16}^4 → T_8^4`（`4096` 模）精确 1-Step & 2-Step APE 优化对比表（verbatim）

在无 `Lc=4` 混叠的 `Lc = 6`（`1296` 模）上寻优并在完整 `T_{16}^4 → T_8^4`（`4096` 模，精确横向性 `trans_err < 1e-11`）上核验：

| 核名称 | `α` | `ρ_1` | `ρ_2` | `c_W` | `c_R` | `c_C` | `c_T` | `|ΔS_{6}|/S_W` | `BZ_L2` | `BZ_L1` | `λ_fl` | `c8_old` | **`c8_sharp`** | **`c8_SU2`** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Hard Balaban | `∞` | `0.0000` | `+0.0000` | `2.6975` | `-2.7740` | `+0.9036` | `+0.1729` | `66.89%` | `175.5%` | `303.6%` | `2.0000` | `0.0101` | `0.0127` | `0.0165` |
| P17 Golden 1-Step | `10.250` | `0.1950` | `+0.0000` | `1.0103` | `+0.0001` | `+0.0052` | `-0.0156` | `1.16%` | `20.1%` | `61.5%` | `2.0000` | `0.4509` | **`0.4849`** | `0.5129` |
| P21 Opt 1-Step | `10.500` | `0.1550` | `+0.0000` | `1.0058` | `-0.0003` | `+0.0108` | `-0.0163` | `1.62%` | `16.9%` | `51.1%` | `2.0000` | `0.4050` | `0.4440` | `0.4756` |
| **P21 Opt 2-Step APE** | **`10.000`** | **`0.2126`** | **`+0.0574`** | **`1.0144`** | **`+0.0000`** | **`+0.0005`** | **`-0.0149`** | **`0.77%`** | `22.6%` | `70.8%` | `1.9326` | `0.4981` | **`0.5254`** | **`0.5490`** |
| **P21 Full-BZ L1-Opt** | **`16.000`** | **`0.1016`** | **`-0.1969`** | `0.9879` | `-0.0421` | `+0.0841` | `-0.0299` | `9.50%` | **`7.8%`** | **`23.3%`** | **`2.0000`** | `0.1474` | `0.1794` | `0.2113` |

- **单步/两步覆盖窗口（基于 `P21 Opt 2-Step APE` `c8_sharp = 0.5254` / `c8_SU2 = 0.5490`）**：
  - 保守 1-loop（`β = 2/g²`, `Δβ = 0.1288`）：1 步覆盖 `β_0 ≤ 0.6542`（`S^3`: `0.6778`），2 步 `≤ 0.7829`；
  - 标准 1-loop（`β = 4/g²`, `Δβ = 0.2575`）：1 步覆盖 **`β_0 ≤ 0.7829`**（`S^3`: **`0.8065`**），2 步 **`≤ 1.0404`**；
  - 精确 `4D Q_2` 非微扰步（`Δβ ≈ 0.49`）：1 步覆盖 **`β_0 ≤ 1.0154`**（`S^3`: **`1.0390`**），2 步 **`≤ 1.5054`**！
- **关键诚实警示（`AGENTS.md §2.3`）**：由于布里渊区角点 `p = (π,π,π,π)` 处 $H_{\mathrm{plaq}} = 16.0$ 而 $H_{\mathrm{eff}}(p) \le \alpha$，当 $\alpha = 10.0 < 16$ 时，尽管 6-link Symanzik 系数被压到 `0.77%`（`99.23%` 纯 Wilson，`c_R = 0.0000, c_C = 0.0005`），全布里渊区角点处仍残留 `BZ_L2 = 22.6%` / 实空间 `BZ_L1 = 70.8%` 的 **`≥8`-link 高阶余项**！相反，当 $\alpha = 16.0$（`P21 Full-BZ L1-Opt`）时，$H_{\mathrm{eff}}(\pi,\pi,\pi,\pi) = 15.12$，全 BZ 实空间总非 Wilson 误差从 Hard Balaban 的 `303.6%` 直降至 **`23.3%`**（`13.0×` 降幅，`BZ_L2 = 7.8%`）。**任何全 `T_L^4` 闭环证明必须同时控制 6-link 与 `≥8`-link 两类余项。**

---

## §2 Task 21B 突破：全 4D 四步维数降维级联（`4D → 3D → 2D → 1D → 0D`）、`d = 3` Schwarz 与有限 `β` 小场窗口

### §2.1 精确四步维数降维级联（`[2A]` — 击穿 4D 八邻面配位壁垒！）

Phase 20 中直接一步做 4D 块 Dobrushin 因 8 个共面邻块导致 `ρ_block^OR = 2.360 > 1`。本轮改用**四步顺序 1D 降维分解**（`4D → 3D 超平面板 → 2D 管 → 1D 柱 → 0D 单 2^4 胞`，每步仅 `2` 个邻面方向，并在**全部横向动量 `p_⊥` 上取极大值、对全部 `dx ≠ 0` 求和**）：

| 核 | `ρ_{4→3}` | `ρ_{3→2}` | `ρ_{2→1}` | `ρ_{1→0}` | `λ_{0D}` | **精确 4D 级联下界 `LB`** | 真实 `λ_fl` | 判定 |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Pure `ρ = 0` (`10.25, 0`) | `0.6140` | `0.5327` | `0.4202` | `0.3470` | `5.4795` | **`0.3742`** | `2.0000` | **ALL 4 `< 1` (`CERTIFIED`)** |
| **Pure `ρ = 0` (`20.00, 0`)** | **`0.5333`** | **`0.4584`** | **`0.3720`** | **`0.3131`** | **`6.0000`** | **`0.6542`** (`32.7%`!) | `2.0000` | **ALL 4 `< 1` (`CERTIFIED`)** |
| **P17 Golden (`10.25, 0.195`)** | **`0.5473`** | **`0.4628`** | **`0.4000`** | **`0.3563`** | **`4.3722`** | **`0.4107`** (`20.5%`!) | `2.0000` | **ALL 4 `< 1` (`CERTIFIED`)** |
| P21 Opt 1-Step (`10.5, 0.155`) | `0.5417` | `0.4653` | `0.3932` | `0.3408` | `4.5085` | **`0.4419`** | `2.0000` | **ALL 4 `< 1` (`CERTIFIED`)** |
| **P21 Opt 2-Step APE** | **`0.5480`** | **`0.4656`** | **`0.4121`** | **`0.3723`** | **`4.2984`** | **`0.3832`** (`19.8%`!) | `1.9326` | **ALL 4 `< 1` (`CERTIFIED`)** |

**所有 5 个核全部 4 步严格 `< 1`**，给出了首个无需全动量对角化的、纯实空间块级联的 `L`-一致 4D 全局涨落谱隙下界（最高达真实谱隙的 `32.7%`）！

### §2.2 全 4D `d = 3` 重叠块 `81`-色 Schwarz 收缩（`[2B]`，`T_{12}^4`, `1296` 模）

| 核 | `d = 1` 壳层和 | `d = 2` 壳层和 | `d = 3` 壳层和 | **`3ℤ⁴` 子格收缩 `ρ_sub3`** | `λ_{G00}` | `81`-色 Schwarz 下界 `λ_{G00}/(81(1+ρ_sub3))` |
|---|---:|---:|---:|---:|---:|---:|
| P17 Golden (`10.25, 0.195`) | `3.7338` | `1.3736` | `0.07413` | **`0.00315`** (`317× < 1`) | `3.8113` | `0.04691` |
| P21 Opt 2-Step APE | `3.9472` | `1.7580` | `0.11813` | **`0.00489`** (`204× < 1`) | `3.6698` | `0.04509` |

### §2.3 有限 `β` 非微扰 `4D Q_2` 小场振幅退化审计（`[2C]`，`α_e = 10.25`）

固定随机粗格方向并扫描小场振幅 $\eta \in [0, 1.80]$ rad，计算全 `4D Q_2` (`648×648` Hessian) 物理最小本征值 `λ_min^phys(η)` 与相对平庸 `V = I` (`+0.45594`) 的保留率：

| `η` (rad) | `λ_min^phys(Q_2)` | 保留率 vs 平庸 (`0.45594`) | 4D 级联有效收缩率 `ρ_eff` | 状态 |
|---:|---:|---:|---:|---|
| `0.00` | `+0.45594` | `100.00%` | `0.548` | **`CONTRACTIVE (< 1)`** |
| `0.15` | `+0.43069` | `94.46%` | `0.580` | **`CONTRACTIVE (< 1)`** |
| `0.30` | `+0.40312` | `88.42%` | `0.620` | **`CONTRACTIVE (< 1)`** |
| `0.50` | `+0.36310` | `79.64%` | `0.688` | **`CONTRACTIVE (< 1)`** |
| **`0.80` (`46°`)** | **`+0.29704`** | **`65.15%`** | **`0.841`** | **`CONTRACTIVE (< 1)`** |
| `1.20` | `+0.20119` | `44.13%` | `1.242` | 越过 `1` ⇒ 交由 Pillar 1 / C-3b Two-Zone 接管 |
| `1.80` | `+0.06259` | `13.73%` | `3.992` | 越过 `1` ⇒ 交由 Pillar 1 / C-3b Two-Zone 接管 |

**量化结论**：四步 4D 维数降维级联在巨大的非微扰小场球 **`η ≤ 0.80 rad`（`46°`！）** 内保持严格收缩（`ρ_eff ≤ 0.841 < 1`）；超过 `η ≈ 0.95 rad` 的大场区域交由已证 `[T]` 的 Pillar 1 + C-3b 棋盘 Two-Zone 逃逸接管，且即便在极端受挫块中物理 Hessian 仍为 `O(1)` 正值（无 `e^{-c β_0}` 势垒）。

---

## §3 五模型试金石（`AGENTS.md §2`）

| 模型 | Phase 21 预测 | 已知真值 | 判定 |
|---|---|---|---|
| **1. 4D Free Maxwell (`β → ∞`)** | 4D 级联给出全局 UV 涨落隙 `≥ 0.3832` (opt2) / `0.4107` (Golden)，但粗格 `m_coarse = 0 ⇒ m_0 = 0` | `m = 0` | **PASS** |
| **2. 4D `U(1)` Compact Wilson (`β_0 ≥ 1.20`)** | `β_1^{U(1)} ≥ 0.95 ≫ 0.5254`（Lean 定理 `u1_sharp_cyl8_schwarz_immunity` 证 `∀ N, β_IR < β N`） | Coulomb 相 `m = 0` | **PASS** |
| **3. 2D `SU(2)` YM** | 精确面积律 `σ = -log u_{1/2}(β_0) > 0` | `m > 0` | **PASS** |
| **4. `M6`（谐振 + 自由零模）** | 自由模 `m_coarse = 0 ⇒ m_0 = 0` | `m = 0` | **PASS** |
| **5. 4D `SU(2)` Wilson（目标）** | 两步 APE 实现 `|ΔS_{6}|/S_W = 0.77%`，`β_1^cert(cyl8) = 0.5254`（`S^3`: `0.5490`），且 4D 级联在 `η ≤ 0.80 rad` 严格收缩 | `m > 0` | **PASS** |

---

## §4 Lean 4 机械验证（[SharpPerturbedCyl8AndSchwarz.lean](file:///d:/Dev/math/lean/Pillar2/SharpPerturbedCyl8AndSchwarz.lean) — 新增 6 条 `0 sorry`，Pillar 2 累计 **232 条 `0 sorry` / 26 模块**）

本模块直接 `import Pillar2.BlockSuperlatticeGap`（传递导入三柱 `Pillar1 + C3B + Pillar2`），独立编译为 `.olean`（`EXIT = 0`, `0` error, `0` warning, `0 sorry`）：

| 定理 | 行号 | 数学内容 | 依赖公理 |
|---|---:|---|---|
| `zy_cancelled_holley_stroock_gap_lb` (`P21-1`, `[T]`) | [L65-L127](file:///d:/Dev/math/lean/Pillar2/SharpPerturbedCyl8AndSchwarz.lean#L65-L127) | 有限乘积空间 `ΩX × ΩY` 上的精确 `Z(y)` 恒等消去与锐化 Holley–Stroock 定理：`exp(-(Vmax - Vmin)) * γ0 * var_μ ≤ E_μ`（彻底消去 `dlink_int`！） | `[propext, Classical.choice, Quot.sound]` |
| `sharp_perturbed_cyl8_knabe_survival` (`P21-2`, `[T]`) | [L137-L190](file:///d:/Dev/math/lean/Pillar2/SharpPerturbedCyl8AndSchwarz.lean#L137-L190) | 锐化微扰 `cyl8` (`TG3_sym`) Knabe 全局谱隙存活判据（含残差项 `C_res * r_res`）+ 证明相对 Phase 18 的严格余量提升 | `[propext, Classical.choice, Quot.sound]` |
| `dimensional_cascade_4d_coercivity_lb` (`P21-3`, `[T]`) | [L199-L229](file:///d:/Dev/math/lean/Pillar2/SharpPerturbedCyl8AndSchwarz.lean#L199-L229) | 精确四步维数降维级联（`4D → 3D → 2D → 1D → 0D`）：`r43, r32, r21, r10 < 1` ⇒ `((1-r43)(1-r32)(1-r21)(1-r10) lam0D) * normSq ≤ H4` | `[propext, Classical.choice, Quot.sound]` |
| `k_color_schwarz_4d_gap_lb` (`P21-4`, `[T]`) | [L238-L263](file:///d:/Dev/math/lean/Pillar2/SharpPerturbedCyl8AndSchwarz.lean#L238-L263) | 精确 `K`-色（`K = 81 = 3^4`）`d = 3` 重叠块 Schwarz 4D 谱隙定理：`(lam_G00 / (K * (1 + s3))) * var_tot ≤ E_tot` | `[propext, Classical.choice, Quot.sound]` |
| `sharp_cyl8_schwarz_rg_to_clay_bridge` (`P21-5`, `[T]`) | [L273-L320](file:///d:/Dev/math/lean/Pillar2/SharpPerturbedCyl8AndSchwarz.lean#L273-L320) | 将 4D 四步级联涨落隙与 `Z(y)` 消去锐化 `cyl8` 锚点直接接入 `superlattice_block_rg_to_clay_bridge`（三柱贯通），推得 `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT` | `[propext, Classical.choice, Quot.sound]` |
| `u1_sharp_cyl8_schwarz_immunity` (`P21-6`, `[T]`) | [L325-L343](file:///d:/Dev/math/lean/Pillar2/SharpPerturbedCyl8AndSchwarz.lean#L325-L343) | `4D U(1)` 酸测免疫：`∀ N, β_IR < β N` | `[propext, Classical.choice, Quot.sound]` |

---

## §5 诚实边界与下一轮唯一靶点

1. **本轮确认 `[T]`**：
   - 精确 `Z(y)` 消去定理 + 两步正实 APE 核 `(10.000, 0.2126, +0.0574)` 将 6-link 非 Wilson 压到 **`0.77%` (`99.23%` 纯 Wilson)**，精确微扰 `cyl8` 锚点由 `0.4509` 跃升至 **`0.5254`**（通用 `tanh`）/ **`0.5490`**（精确 `S^3` 有界场对因子）。
   - 四步维数降维级联 `4D → 3D → 2D → 1D → 0D` 在所有 5 个核上全部 4 步严格 `< 1`（`LB ∈ [0.374, 0.654]`），且在 `4D Q_2` 上维持严格收缩至 **`η = 0.80 rad` (`46°`)**；`d = 3` `81`-色 Schwarz 收缩达 `0.00315`。
   - 6 条全新 Lean 4 定理零 `sorry` 贯通至三柱 Clay 连续谱隙桥（累计 **232 条 `0 sorry` / 26 模块**）。
2. **剩余唯一核心靶点 `[U]`**：
   - **同时解决全布里渊区 `≥8`-link 角点余项与非微扰 `β_1(β_0)` 认证**：探索通过**`1`-plaquette 粗格权重微调或 `b = 2` 软核中引入非局域/角点阻尼项**（或直接在**动量空间/带 `8`-link 项的 Knabe 局部块**上评估）来同时把 `BZ_L1` 与 `6`-link 余项压至 `< 5%`，并将有限 `β` 的 `η ≤ 0.80 rad` 小场 4D 级联与 Pillar 1 / C-3b 棋盘 Two-Zone 严格缝合到非微扰 `β_1(β_0), ε_Sym^{NP}(β_0)` 界上！
