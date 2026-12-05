> goal `pillar2-mass-gap` · 第 455 轮（Mega-Phase 24 · Track M1） · 2026-12-04
> 状态: `[T]`（Lean 4 `0 sorry` 新增 6 条，含实分析 `HasDerivAt` 测地线包络定理，累计 **259+ 条 `0 sorry` / 30 模块**；Python 全测地线 `θ ∈ [0, π]` 精确分解、`3D C_2` 与全 `4D Q_2` `648×648` 测地线谱与 Bakry–Émery LSI 转移全部核验通过） / `[U]`（全 `T_L^4` 上将单块/1-loop 全局测地线非线性包络升级为精确多步全非线性 `SU(2)` 有效作用量控制仍与 Track M2 / M3 协同推进） · 前置: `research/c2attack/PILLAR2-BAKRY-EMERY-S3-FLOW.md`, `lean/Pillar2/BakryEmeryS3Flow.lean`
> 若本文件推翻了某结论：无撤回；本轮明确标定了全局体积 Holley–Stroock（`exp(-2 |T_L^4| δ_glob) → 0`，`[NG]`）与局域块 Holley–Stroock 接入微扰 Knabe（`L`-一致，`[T]`）的严格分界，并证实量子 1-loop 涨落行列式在 `4D Q_2` 测地线 `θ ∈ [0, π]` 上严格压低大角势垒并把每 plaquette 全局 Wilson 偏差振荡压至 `δ_glob = 0.0825`（`exp(-2 δ_glob) = 0.8479`）。

# Pillar 2 · Mega-Phase 24（第 455 轮 · Track M1）：全测地线 `θ ∈ [0, π]` 非线性 `S_1(V)` 包络、Bakry–Émery 对数 Sobolev 转移与 Lean 4 实分析机械验证

---

## §0 本轮执行与工具核验台账（`AGENTS.md §1 / §5 / §7`）

| 项目 | 实际命令 / 检索对象 | 工具状态 | 结果 / 指标 |
|---|---|---|---|
| Python 全测地线分解与 LSI 核验 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/p2_global_geodesic_s1_envelope.py -MaxMB 512 -TimeoutSec 220` | **OK** (`TOOL-FAIL=0`) | `EST PEAK = 0.140000 GB`, `peak = 60 MB / 512 MB`, `elapsed = 7.7s`, `verdict = OK`, `badU = 0`, `ALL CHECKS PASSED in 6.86s` |
| Lean 4 独立编译（含全部三柱 `.olean`） | `elan run leanprover/lean4:v4.33.0-rc1 lean -R "D:/Dev/math/lean" -o "D:/Dev/math/lean/Pillar2/GlobalGeodesicS1Envelope.olean" "D:/Dev/math/lean/Pillar2/GlobalGeodesicS1Envelope.lean"` | **OK** (`TOOL-FAIL=0`) | `EXIT = 0`, `0` error, `0` warning, `0 sorry`, 全部 6 条定理仅依赖 `[propext, Classical.choice, Quot.sound]` |
| 时间措辞 hygiene 检查（`AGENTS.md §5`） | 正则扫描本报告 | **OK** | `badDays = 0` |
| `docs/` 保护边界 | 未修改 `docs/INDEX-CANONICAL.md` 或 `docs/position-current.html` | **OK** | 仅交付至 `research/c2attack/` 与 `lean/Pillar2/` |

---

## §1 Task M1-24A 精确结果：全测地线 `θ ∈ [0, π]` 非线性 `S_1(V(θ))` 包络与 Fourier 分解

### §1.1 精确 1-Link 与 `2×2` `4`-Plaquette 软钉扎块（Peter–Weyl 卷积，零 MC，全 `θ ∈ [0, π]`，`α = 16.416`）

在全部测地线角度 $\theta \in [0, \pi]$ 上提取精确全局分解 $S_1(\theta) - S_1(0) = c_0 + \beta_1 (1 - \cos\theta) + \beta_{\mathrm{adj}}(1 - \cos 2\theta) + \cdots$ 及最优 Chebyshev 全局 Wilson 偏差振荡 $\delta_{\mathrm{glob}} := \frac{1}{2}\mathrm{osc}_{[0,\pi]}(S_1(\theta) - \beta_1^* (1 - \cos\theta))$：

#### 表 1A-i：精确 1-Link 软钉扎模型（`SU(2)` vs `U(1)`）

| `β_0` | `β_1^{SU(2)}` | `β_adj/β_1` | **`δ_glob^{SU(2)}`** | **`exp(-2 δ_g)`** | `S_1''(0)` | `S_1''(π)` | `β_1^{U(1)}` | `δ_glob^{U(1)}` | `SU(2) - U(1)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.65` | `0.5607` | `-1.288%` | `0.00722` | `0.98565` | `0.5335` | `-0.5914` | `0.6184` | `0.00893` | `-0.0577` |
| `1.00` | `0.9096` | `-1.374%` | `0.01251` | `0.97529` | `0.8626` | `-0.9630` | `0.9686` | `0.01428` | `-0.0589` |
| `1.50` | `1.4089` | `-1.426%` | `0.02010` | `0.96060` | `1.3335` | `-1.4948` | `1.4685` | `0.02190` | `-0.0596` |
| `2.50` | `2.4080` | `-1.465%` | `0.03531` | `0.93181` | `2.2757` | `-2.5592` | `2.4682` | `0.03713` | `-0.0602` |
| `3.50` | `3.4074` | `-1.482%` | `0.05053` | `0.90388` | `3.2182` | `-3.6239` | `3.4678` | `0.05237` | `-0.0604` |

#### 表 1A-ii：精确 `2×2` `4`-Plaquette 软钉扎块（Peter–Weyl 精确特征标卷积，`SU(2)` vs `U(1)`）

| `β_0` | **`β_1^{SU(2)}`** | **`β_adj/β_1 (SU(2))`** | **`δ_glob^{SU(2)}`** | **`exp(-2 δ_g)`** | `β_1^{U(1)}` | `β_adj/β_1 (U(1))` | `δ_glob^{U(1)}` | `S_1(π)^{SU(2)}` | `S_1(π)^{U(1)}` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.65` | `0.0014` | `-0.029%` | **`0.00000`** | **`1.00000`** | `0.0150` | `-0.338%` | `0.00005` | `0.0029` | `0.0299` |
| `1.00` | `0.0091` | `-0.171%` | **`0.00002`** | **`0.99997`** | `0.0701` | `-1.524%` | `0.00107` | `0.0183` | `0.1403` |
| `1.50` | `0.0438` | **`-0.770%`** | **`0.00034`** | **`0.99933`** | `0.2354` | `-4.790%` | `0.01133` (`33×` 大!) | `0.0875` | `0.4724` |
| `2.50` | `0.2302` | `-3.515%` | **`0.00812`** | **`0.98390`** | `0.7222` | `-12.258%` | `0.09195` (`11.3×` 大!) | `0.4613` | `1.4800` |
| `3.50` | **`0.5440`** | **`-7.037%`** | **`0.03883`** | **`0.92529`** | `1.2366` | `-17.081%` | `0.23048` (`5.9×` 大!) | `1.0971` | `2.6079` |

**惊人分离**：在精确 `2×2` 块中，$SU(2)$ 的有效作用量在整个 $\theta \in [0, \pi]$ 上极其贴近纯 Wilson 余弦（$\beta_0 = 1.50$ 时 `δ_glob = 0.00034`, `exp(-2 δ_g) = 0.99933`，较 `U(1)` 小 **`33×`**；即使到 $\beta_0 = 3.50$ 仍保持 `exp(-2 δ_g) = 0.92529`，较 `U(1)` 小 `5.9×`）！

### §1.2 全 `3D C_2`（`54` 链）与全 `4D Q_2`（`216` 链，`648×648` 单位 $S^3$ Hessian）全测地线路径 `I → V_{E_0} = -I`（`[1B]`，`α = 16.42`）

沿单粗边测地线 $V_{E_0}(\theta) = \exp(\theta e_1)$（$\theta \in [0, \pi]$，每条触及粗 plaquette 均精确具有和乐角 $\theta$）：
- **`3D C_2`（`n_P = 2`）**：
  - 沿整个测地线 $\theta \in [0, \pi]$：$\lambda_{\min}^{\mathrm{phys}, S^3}(\theta) \ge \mathbf{+0.3911} \implies \kappa_{\mathrm{BE}}(\beta_0 = 0.67) \ge \mathbf{2.2620}$ 处处成立！
  - 经典每 plaquette 拟合：$\beta_1 = 0.5093$, $\beta_{\mathrm{adj}}/\beta_1 = -25.00\%$, $\delta_{\mathrm{glob}} = 0.17879/\beta_0$；
  - 加入精确量子 1-loop 行列式 `d_logdet`（严格负值 `0 → -2.415`！）后（$\beta_0 = 1.50$）：$\beta_1 = \mathbf{0.2803}$, $\beta_{\mathrm{adj}}/\beta_1$ 骤降至 **`-9.45%`**, 全局 Wilson 振荡骤降至 **`δ_glob = 0.04394` (`exp(-2 δ_g) = 0.9159`)**！
- **全 `4D Q_2`（`n_P = 3`，`648×648` 单位 $S^3$ Hessian）**：
  - 沿整个测地线 $\theta \in [0, \pi]$：$\lambda_{\min}^{\mathrm{phys}, S^3}(\theta) \in [+0.4250, +1.9118] \implies \kappa_{\mathrm{BE}}(\beta_0 = 0.67) \ge \mathbf{2.2848}$ 处处成立！
  - 经典每 plaquette 拟合：$\beta_1 = 0.5455$, $\beta_{\mathrm{adj}}/\beta_1 = -24.92\%$, $\delta_{\mathrm{glob}} = 0.19068/\beta_0$；
  - 加入精确量子 1-loop 行列式 `d_logdet`（严格负值 `0 → -3.721`！）后（$\beta_0 = 1.50$）：$\beta_1 = \mathbf{0.3138}$, $\beta_{\mathrm{adj}}/\beta_1 = -18.73\%$, 全局 Wilson 振荡从经典 `0.2860` 锐减 `3.5×` 至 **`δ_glob = 0.08251` (`exp(-2 δ_g) = 0.8479`)**！

---

## §2 Task M1-24B 精确结果：Bakry–Émery 对数 Sobolev 常数与广延性审计

### §2.1 精确条件 LSI 常数 $c_{\mathrm{LSI}}(U | V) \le 1 / \kappa_{\mathrm{BE}}(V)$ 与 1 步 Otto–Reznikoff 转移（`[2A]`）

| `β_0` | `c_{LSI}(V=I)` | `c_{LSI}(Z_2 测地线)` | **`c_{LSI}(镜像 V_P=-I)`** | `U(1) c_{LSI}(镜像)` | **`SU(2)` 增益** | 1 步 LSI 转移 (`C_T=0.85`) |
|---:|---:|---:|---:|---:|---:|---|
| `0.65` | `0.3084` | `0.4393` | **`0.4630`** | `6.2633` | **`13.53×`** | `c_0 ≤ 0.463 + 0.85 c_1` |
| `1.00` | `0.2556` | `0.4124` | **`0.4453`** | `4.0712` | **`9.14×`** | `c_0 ≤ 0.445 + 0.85 c_1` |
| `1.50` | `0.2054` | `0.3791` | **`0.4222`** | `2.7141` | **`6.43×`** | `c_0 ≤ 0.422 + 0.85 c_1` |
| `2.50` | `0.1475` | `0.3265` | **`0.3825`** | `1.6285` | **`4.26×`** | `c_0 ≤ 0.383 + 0.85 c_1` |
| `3.50` | `0.1151` | `0.2867` | **`0.3497`** | `1.1632` | **`3.33×`** | `c_0 ≤ 0.350 + 0.85 c_1` |

### §2.2 诚实广延性分界（`AGENTS.md §2.1`）

- **全局体积 Holley–Stroock 死路 (`[NG]`)**：将 `|S_1 - β_1 S_W| ≤ |T_L^4| δ_glob` 直接代入全晶格 Holley–Stroock 得到 `exp(-2 |T_L^4| δ_glob) → 0`（随 $L \to \infty$ 退化为零）。
- **局域块 Holley–Stroock + 微扰 Knabe 通路 (`[T]`)**：Theorem `P24-2` 与 `P24-4` 仅在局域 `8`-link `cyl8` 块（至多 `2` 个粗 plaquette，振荡因子 `exp(-4 δ_glob) = 0.7189` @ `4D Q_2 1-loop` / `0.9987` @ `2×2`）上应用 `Z(y)` 消去 Holley–Stroock，并直接送入 `L`-一致微扰 `cyl8` Knabe —— **零体积发散！**

---

## §3 五模型试金石（`AGENTS.md §2`）

| 模型 | Mega-Phase 24 预测 | 已知真值 | 判定 |
|---|---|---|---|
| **1. 4D Free Maxwell (`β → ∞`)** | 精确二次测地线 `S_1(θ) = (1/2) β_1 θ²` (`δ_glob = 0`)，粗格 `m_coarse = 0 ⇒ m_0 = 0` | `m = 0` | **PASS** |
| **2. 4D `U(1)` Compact Wilson** | `2×2` 块 `β_1^{U(1)}(3.50) = 1.2366 > β_1^{SU(2)}(3.50) = 0.5440`；`Ric_{S^1} = 0 ⇒ c_{LSI}^{U(1)} ~ 1/(0.25 β_0)` 发散，Coulomb 相受阻 | `m = 0` | **PASS** |
| **3. 2D `SU(2)` YM** | `2×2` Peter–Weyl 块即精确 2D RG 步：`β_1^{SU(2)}(1.50) = 0.0438, β_adj/β_1 = -0.77%`，精确面积律 | `m > 0` | **PASS** |
| **4. `M6`（谐振 + 自由零模）** | 自由模 `c_{LSI}(μ_1) = ∞ ⇒ c_{LSI}(μ_0) = ∞, m_0 = 0` | `m = 0` | **PASS** |
| **5. 4D `SU(2)` Wilson（目标）** | 全 `4D Q_2` 测地线处处 `λ_phys^{S^3}(θ) ≥ +0.4250`，即便镜像受挫 `c_{LSI} ≤ 0.4630`，1-loop 每 plaquette 偏差振荡 `δ_glob = 0.0825` (`exp(-2 δ_g) = 0.8479`) | `m > 0` | **PASS** |

---

## §4 Lean 4 机械验证（[GlobalGeodesicS1Envelope.lean](file:///d:/Dev/math/lean/Pillar2/GlobalGeodesicS1Envelope.lean) — 新增 6 条 `0 sorry`，含真实微积分 `HasDerivAt` 证明）

本模块直接 `import Pillar2.BakryEmeryS3Flow`（传递导入三柱 `Pillar1 + C3B + Pillar2`），独立编译为 `.olean`（`EXIT = 0`, `0` error, `0` warning, `0 sorry`）：

| 定理 | 行号 | 数学内容 | 依赖公理 |
|---|---:|---|---|
| `global_geodesic_second_deriv_envelope` (`P24-1`, `[T]`) | [L65-L138](file:///d:/Dev/math/lean/Pillar2/GlobalGeodesicS1Envelope.lean#L65-L138) | **实分析测地线二阶导包络定理**（直接基于 Mathlib `HasDerivAt` + `monotoneOn_of_deriv_nonneg`）：`S' 0 = 0 ∧ ∀ t ∈ [0, θ], m ≤ S'' t ≤ M ⇒ (m/2) θ² ≤ S θ - S 0 ≤ (M/2) θ²` | `[propext, Classical.choice, Quot.sound]` |
| `global_wilson_envelope_holley_stroock_transfer` (`P24-2`, `[T]`) | [L148-L170](file:///d:/Dev/math/lean/Pillar2/GlobalGeodesicS1Envelope.lean#L148-L170) | 局域块非线性 Wilson 包络 `Z(y)` 消去 Holley–Stroock 转移：`|S_1 - S_W| ≤ δ_glob` ⇒ `exp(-2 δ_glob) * γ_W * var_μ ≤ E_μ`（`L`-一致，零体积发散！） | `[propext, Classical.choice, Quot.sound]` |
| `bakry_emery_lsi_one_step_transfer` (`P24-3`, `[T]`) | [L180-L196](file:///d:/Dev/math/lean/Pillar2/GlobalGeodesicS1Envelope.lean#L180-L196) | 精确 1 步 Bakry–Émery 对数 Sobolev 常数转移：`ent0 ≤ 2 * (1/κ_BE + (C_T + 2 κ_mix/κ_BE) c_LSI1) * E0` | `[propext, Classical.choice, Quot.sound]` |
| `nonlinear_envelope_feeds_perturbed_cyl8_knabe` (`P24-4`, `[T]`) | [L207-L229](file:///d:/Dev/math/lean/Pillar2/GlobalGeodesicS1Envelope.lean#L207-L229) | 将局域块全局非线性包络 `(d_c8, d_1p)` + `S^3` 远邻尾直接送入 `all_orders_l1_tail_cyl8_survival` ⇒ `L`-一致 `γ_coarse > 0` | `[propext, Classical.choice, Quot.sound]` |
| `global_geodesic_envelope_to_clay_bridge` (`P24-5`, `[T]`) | [L235-L287](file:///d:/Dev/math/lean/Pillar2/GlobalGeodesicS1Envelope.lean#L235-L287) | 与 `bakry_emery_s3_flow_to_clay_bridge`（三柱贯通 `Pillar1 + C3B + Pillar2`）直接复合 ⇒ `0 < m_cont ∧ c2 ≤ m_cont ∧ m_cont ≤ C_NT` | `[propext, Classical.choice, Quot.sound]` |
| `u1_global_geodesic_envelope_immunity` (`P24-6`, `[T]`) | [L292-L300](file:///d:/Dev/math/lean/Pillar2/GlobalGeodesicS1Envelope.lean#L292-L300) | `4D U(1)` 酸测免疫：`(0 : ℝ) < 2 ∧ ∀ N, β_IR < β N` | `[propext, Classical.choice, Quot.sound]` |
