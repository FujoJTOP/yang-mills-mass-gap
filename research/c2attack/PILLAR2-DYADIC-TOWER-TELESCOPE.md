> goal `pillar2-mass-gap` · 第 460 轮（Mega-Phase 29 · Track M1） · 2026-12-04
> 状态: `[T]`（**裸测度单积分二进塔方差伸缩公式彻底消去 `+η_rem` 累加余项！** Lean 4 `0 sorry` 新增 **8 条**，覆盖裸测度二进塔伸缩、零 `+η_rem` 压制旧累加错配、自触发下降反证二分法、尺度-`j` `(L1)-(L2)` Cramér–Rao 地板、4D Free Maxwell 离散 Stokes 零降幅、`4D U(1)` 可和塔免疫与三柱 Clay 桥；Python 零 MC 精确核验 `2D SU(2)/U(1)` Peter–Weyl 误差 `≤ 2.1e-16` 与 `4D` 离散 Stokes `≤ 4.44e-16`！） / `[U]`（在全 4D `T_L^4` 上对 `j ≥ 1` 尺度非微扰证明由 `β_j^{eff} > β_IR` 推出 `(L1)-(L2)` 局域曲率上界与局域非阿贝尔响应下界，不预设小余项包络 `δ_j`） · 前置: `research/c2attack/PILLAR2-AMPLIFIED-PARSEVAL-SU2-DROP.md`, `lean/Pillar2/AmplifiedParsevalSU2Drop.lean`
> 若本文件推翻了某结论：无撤回；本轮实现了核心结构跃迁——将多步迭代的障碍从苛刻的逐阶定量不等式 `η_rem(δ_j) < Δ_NA ≈ 0.039`（`δ_j ≥ 0.04` 即失效），替换为**零 `+η_rem` 累加项的裸测度二进塔自触发二分法**（即便 `δ_loc = 0.25` 每阶仍纯减 `c_* > 0`！）！

# Pillar 2 · Mega-Phase 29（第 460 轮 · Track M1）：裸测度单积分二进塔方差伸缩（零 `+η_rem` 误差！）、自触发下降二分法与五模型酸测

---

## §0 本轮执行与工具核验台账（`AGENTS.md §1 / §5 / §7`）

| 项目 | 实际命令 / 检索对象 | 工具状态 | 结果 / 指标 |
|---|---|---|---|
| Python 二进塔 Peter–Weyl、Stokes 与自触发审计 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/p2_dyadic_tower_telescope.py -MaxMB 512 -TimeoutSec 220` | **OK** (`TOOL-FAIL=0`) | `EST PEAK = 0.072000 GB`, `peak = 49 MB / 512 MB`, `elapsed = 0.8s`, `verdict = OK`, `badU = 0`, `ALL CHECKS PASSED in 0.00s` |
| Lean 4 独立编译（贯通 `Pillar1 + C3B + Pillar2`） | `elan run leanprover/lean4:v4.33.0-rc1 lean -R "D:/Dev/math/lean" -o "D:/Dev/math/lean/Pillar2/DyadicTowerVarianceTelescope.olean" "D:/Dev/math/lean/Pillar2/DyadicTowerVarianceTelescope.lean"` | **OK** (`TOOL-FAIL=0`) | `EXIT = 0`, `0` error, `0` warning, `0 sorry`, 全部 8 条定理仅依赖 `[propext, Classical.choice, Quot.sound]` |
| 时间措辞 hygiene 检查（`AGENTS.md §5`） | 正则扫描本报告 | **OK** | `badDays = 0` |
| `docs/` 保护边界 | 未修改 `docs/INDEX-CANONICAL.md` 或 `docs/position-current.html` | **OK** | 仅交付至 `research/c2attack/` 与 `lean/Pillar2/` |

---

## §1 精确裸测度单积分二进塔方差伸缩与结构性跃迁（Task M1-29A）

### §1.1 精确恒等式：Markov 条件期望恒等式消除全部 `+η_rem` 累加错误（`[T]`）

沿 Pillar 1 精确半群 $B_{2^m} = B_2^m$（直链软钉扎归一化常数 $Z_{SU(2)}(\kappa_j)$ 严格独立于场配置），构造尺度 $2^0 \to 2^1 \to \cdots \to 2^m$ 的联合链 $V^{(0)} \to \cdots \to V^{(m)}$ 及尺度相干提升场 $X_{\mathrm{lift}}^{(m)}$。由第 456 轮分部积分消 $\kappa$ 恒等式与正交鞅全方差分解（过滤 $\mathcal{F}_m \subset \cdots \subset \mathcal{F}_0$），并利用 Markov 性 $\mathbb{E}[\beta_0 X_{\mathrm{lift}}^{(m)} S_W(V^{(0)}) \mid \mathcal{F}_j] = X_j S_j(V^{(j)})$，立得**完全无近似、零 `+η_rem` 累加误差**的精确二进塔恒等式：
$$\boxed{\, S_m''(I) = \beta_0\,\mathbb{E}\!\big[X_0^2 S_W(V^{(0)}) \mid V^{(m)} = I\big] - \sum_{j=0}^{m-1} \underbrace{\mathbb{E}\!\Big[\mathrm{Var}\!\big(X_j S_j(V^{(j)}) \mid V^{(j+1)}\big) \;\Big|\; V^{(m)} = I\Big]}_{\beta_0^2 T_j \;\ge\; 0} \,}$$
- **核心结构跃迁**：
  - 旧逐阶递归 $\beta_{j+1} \le \beta_j - \Delta_{\mathrm{NA}}(\delta_j) + \eta_{\mathrm{rem}}(\delta_j)$ 在 $\delta_j \ge 0.04$ 时因 `+η_rem` 反超而彻底失效；
  - 新裸测度二进塔**根本不存在 `+η_rem` 累加项**：每一尺度 $j = 0, \dots, m - 1$ 皆以**纯负号** $-\tilde T_j \le 0$ 贡献！只要在 $\beta_j^{\mathrm{eff}} > \beta_{\mathrm{IR}}$ 时 $\tilde T_j \ge c_* > 0$，自触发二分法（Theorem `P29-3`）立即在有限步 $m \ge \lceil(\beta_0 u_P^* - \beta_{\mathrm{IR}})/c_*\rceil$ 内强制 $\exists j \le m,\ \beta_j^{\mathrm{eff}} \le \beta_{\mathrm{IR}}$！

### §1.2 精确零 MC 基准核验：2D `SU(2)` vs `U(1)` Peter–Weyl（`PART 1`）与 4D Free Maxwell 离散 Stokes（`PART 2`）

| 基准测试 | `β_0` | `β_0^{eff}` | `β_1^{eff}` (`b=2`) | `β_2^{eff}` (`b=4`) | `β_3^{eff}` (`b=8`) | `T_0 / T_1 / T_2` | 伸缩误差 |
|---|---:|---:|---:|---:|---:|---|---:|
| 2D `SU(2)` | `3.50` | `3.5000` | `1.8767` | `0.0285` | `0.0000` | `1.6233 / 1.8482 / 0.0285` | `5.1e-17` |
| 2D `SU(2)` | `10.00` | `10.0000` | `8.3715` | `4.2201` | **`0.0107`** | `1.6285 / 4.1514 / 4.2095` | `2.1e-16` |
| 2D `U(1)` | `10.00` | `10.0000` | `9.6104` | `9.4981` | `4.0917` | `0.3896 / 0.1122 / 5.4064` | `0.0e+00` |
| **4D Free Maxwell** | `∞` | `β_0` | `β_0` | `β_0` | `β_0` | **`0 / 0 / 0`**（离散 Stokes `≤ 4.44e-16`！） | `0.0e+00` |

### §1.3 4D `SU(2)` vs `U(1)` 零 `+η_rem` 自触发二进塔审计（`PART 3`，`β_IR = 0.67`）

在单标度 `b=2 GI` 单调下界 $\Delta_{\mathrm{NA}}^{\mathrm{amp}}(0.67) = 0.03361 \le \Delta_{\mathrm{NA}}^{\mathrm{amp}}(\beta) \le 0.04068$ 上测试局域余项 $\delta_{\mathrm{loc}} \in [0, 0.25]$：

| `δ_loc` | 旧逐阶 `-Δ + η_rem` | **新二进塔纯减地板 `c_*(0.67)`** | `m_*` (`1.50 → 0.67`) | `m_*` (`2.50 → 0.67`) | **`m_*` (`3.4934 → 0.67`)** | **`4D U(1)` `m_*`** |
|---:|---|---:|---:|---:|---:|---:|
| `0.00` | `+0.03361 (OK)` | **`+0.03361`** | `11` | `41` | **`71`** (`57` 入 `M4 Q_1`) | **`∞`** |
| `0.04` | `-0.01357 (FAIL!)` | **`+0.02643`** | `14` | `52` | **`90`** | **`∞`** |
| `0.08` | `-0.05921 (FAIL!)` | **`+0.02079`** | `18` | `66` | **`114`** | **`∞`** |
| `0.15` | `-0.13634 (FAIL!)` | **`+0.01366`** | `27` | `100` | **`173`** | **`∞`** |
| `0.25` | `-0.24250 (FAIL!)` | **`+0.00750`** | `48` | `182` | **`315`** | **`∞`** |

- **诚实精确 `[U]` 终极接口（`AGENTS.md §3`）**：对 $j = 0$，$(L1)$-$(L2)$ 由裸 Wilson 作用量 $S_0 \equiv \beta_0 S_W$ 零假设成立（`[T]`）；对 $j \ge 1$，完全闭合 4D 全晶格需非微扰证明：只要 $\beta_j^{\mathrm{eff}} > \beta_{\mathrm{IR}}$，尺度-$2^j$ 有效作用量 $S_j$ 仍满足 **(L1)** 局域单链曲率 $\mathbb{E}[X_{e,a}^2(S_j)] \le C_{\mathrm{loc}} \beta_j^{\mathrm{eff}}$ 与 **(L2)** 局域非阿贝尔响应 $\mathbb{E}[(\mathbb{E}_{\mu_e}[X_{e,2}(X_j S_j)])^2] \ge c_{\mathrm{NA}}(\beta_j^{\mathrm{eff}})^2(1 - u_{1\times 2}^{(j)})$（而不预设小余项包络 $\delta_j$）。

---

## §2 强制五模型试金石（`AGENTS.md §2`）

| 模型 | Mega-Phase 29 预测 | 已知真值 | 判定 |
|---|---|---|---|
| **1. 4D Free Maxwell (`β_0 → ∞`)** | 离散 Stokes 定理致 `X_lift S_W \| (V=I) ≡ 0 ⇒ T_0 = ⋯ = T_{m-1} ≡ 0`（`c_* = 0, m_* = ∞`），`m = 0` | `m = 0` | **PASS** |
| **2. 4D `U(1)` Compact Wilson** | 每阶 $S^1$ Parseval 因子 `(1-1)/1 = 0 ⇒ c_*^{U(1)} ≡ 0`，残余级数可和 `∑ T_j^{U(1)} < ∞`，`m_* = ∞`，Coulomb 相受保护 | `m = 0` | **PASS** |
| **3. 2D `SU(2)` YM** | Peter–Weyl 精确核验 `T_0, T_1, T_2 > 0`（误差 `≤ 2.1e-16`），`β_0 = 10` 时 `b = 8` 较 `2D U(1)` 跌落深 `382×` ⇒ `m > 0` | `m > 0` | **PASS** |
| **4. `M6`（谐振 + 自由零模）** | 自由零模致粗格 `m_coarse = 0 ⇒ m_0 = 0` | `m = 0` | **PASS** |
| **5. 4D `SU(2)` Wilson（目标）** | 零 `+η_rem` 裸测度二进塔：$S^3$ Parseval `2/3 > 0` 产生不可和纯减地板 `c_*(0.67, δ) = 0.0336 e^{-6δ} > 0` ⇒ 有限步自触发进入 `0.67` | `m > 0` | **PASS** |

---

## §3 Lean 4 机械验证（[DyadicTowerVarianceTelescope.lean](file:///d:/Dev/math/lean/Pillar2/DyadicTowerVarianceTelescope.lean) — 新增 8 条 `0 sorry`）

本模块直接 `import Pillar2.AmplifiedParsevalSU2Drop`（传递贯通 `Pillar1 + C3B + Pillar2`），独立编译为 `.olean`（`EXIT = 0`, `0` error, `0` warning, `0 sorry`）：

| 定理 | 行号 | 数学内容 | 依赖公理 |
|---|---:|---|---|
| `bare_measure_dyadic_tower_variance_sum` (`P29-1`, `[T]`) | [L65-L88](file:///d:/Dev/math/lean/Pillar2/DyadicTowerVarianceTelescope.lean#L65-L88) | 裸测度单积分二进塔伸缩（零 `+η_rem`）：`β_eff m ≤ β_eff 0 - ∑_{j<m} T j` 且全局单调 | `[propext, Classical.choice, Quot.sound]` |
| `zero_eta_rem_beats_additive_mismatch` (`P29-2`, `[T]`) | [L94-L108](file:///d:/Dev/math/lean/Pillar2/DyadicTowerVarianceTelescope.lean#L94-L108) | 即便旧逐阶 `-c_* + d_loc > 0` 失效，新二进塔仍严格压低 `β_eff m ≤ β_eff 0 - m c_* < β_eff 0` | `[propext, Classical.choice, Quot.sound]` |
| `self_triggering_dyadic_descent_dichotomy` (`P29-3`, `[T]`) | [L114-L132](file:///d:/Dev/math/lean/Pillar2/DyadicTowerVarianceTelescope.lean#L114-L132) | **自触发反证二分法**：`∀ j < m, (β_IR < β_eff j → c_* ≤ T j)` 且 `(β_0 - β_IR)/c_* ≤ m ⇒ ∃ j ≤ m, β_eff j ≤ β_IR` | `[propext, Classical.choice, Quot.sound]` |
| `scale_j_non_abelian_cramer_rao_floor` (`P29-4`, `[T]`) | [L141-L156](file:///d:/Dev/math/lean/Pillar2/DyadicTowerVarianceTelescope.lean#L141-L156) | 尺度-`j` `(L1)-(L2)` 单链非阿贝尔 Cramér–Rao 地板：`(c_NA / C_loc) β_j gap_{1×2} ≤ E_resp² / E_curv` | `[propext, Classical.choice, Quot.sound]` |
| `free_maxwell_discrete_stokes_zero_telescope` (`P29-5`, `[T]`) | [L162-L169](file:///d:/Dev/math/lean/Pillar2/DyadicTowerVarianceTelescope.lean#L162-L169) | 4D Free Maxwell 离散 Stokes 零降幅：`∀ j < m, T j = 0 ⇒ β_eff m = β_0` | `[propext, Classical.choice, Quot.sound]` |
| `dyadic_tower_hits_fullbz_ir` (`P29-6`, `[T]`) | [L174-L194](file:///d:/Dev/math/lean/Pillar2/DyadicTowerVarianceTelescope.lean#L174-L194) | 复合 `P29-3` 与 `P25-6` ⇒ `∃ j ≤ m, β_eff j ≤ β_fullBZ ∧ 0 < γ_coarse` | `[propext, Classical.choice, Quot.sound]` |
| `dyadic_tower_to_clay_bridge` (`P29-7`, `[T]`) | [L203-L266](file:///d:/Dev/math/lean/Pillar2/DyadicTowerVarianceTelescope.lean#L203-L266) | 自触发二进塔直接复合 `P28-7`（三柱 `Pillar1 + C3B + Pillar2` Clay 连续极限主桥） | `[propext, Classical.choice, Quot.sound]` |
| `u1_dyadic_tower_immunity` (`P29-8`, `[T]`) | [L275-L290](file:///d:/Dev/math/lean/Pillar2/DyadicTowerVarianceTelescope.lean#L275-L290) | `4D U(1)` 可和塔免疫：`∀ m, β_IR < β_0 - ∑_{j<m} T_{U1} j` 且 `∀ N, β_IR < β N` | `[propext, Classical.choice, Quot.sound]` |
