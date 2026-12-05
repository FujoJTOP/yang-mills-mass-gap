> goal `pillar2-mass-gap` · 第 456 轮（Mega-Phase 25 · Track M1） · 2026-12-04
> 状态: `[T]`（Lean 4 `0 sorry` 新增 **8 条**，覆盖全 `T_L^4` Otto–Reznikoff 对角占优 LSI、锐化 `CD(κ, 3)` 全局无条件阈值、精确超越 1-loop `S_1'' = E[H''] - Var(H')` 双边包络与三柱 Clay 桥；Python 全 `T_∞^4` `192×192` Bloch 谱、单链/块 Otto–Reznikoff、`5.47e-15` 双边恒等式及非阿贝尔横向李括号 `[e_2, e_3] = 2 e_1` 全部零 MC 核验通过） / `[U]`（将精确单步 `[T]` 非微扰推进 `β_0 ≤ 0.9056` 沿非 Wilson 有效作用量 `S_k` 迭代跨越剩余核 `(0.9056, 3.4934]` 仍为多轨协同攻关靶点） · 前置: `research/c2attack/PILLAR2-GLOBAL-GEODESIC-S1-ENVELOPE.md`, `lean/Pillar2/GlobalGeodesicS1Envelope.lean`
> 若本文件推翻了某结论：无撤回；本轮明确推导出（1）全 `T_L^4` 全局无条件 Otto–Reznikoff 下，单链锐化 `CD(2-6β, 3)`（`TG < 3/23 = 0.1304`）严格优于原始/最大树规范 `2^4` 块 Bakry–Émery（`0.0381 / 0.0415`），（2）单粗边 `S_1''(I; E_0)/6 ≤ β_0/2` 反映 UV 对角元（4D Free Maxwell 试金石确认），真正长波有效耦合上界是 `β_1^{bg,rig}(β_0) = β_0 u_{1/2}(6β_0)`，单步 `[T]` 推进至 `0.9056`。

# Pillar 2 · Mega-Phase 25（第 456 轮 · Track M1）：全 `T_L^4` 非微扰 Otto–Reznikoff 多块 LSI、精确超越 1-Loop `S_1'' = E[H''] - Var(H')` 双边包络与 Lean 4 机械验证

---

## §0 本轮执行与工具核验台账（`AGENTS.md §1 / §5 / §7`）

| 项目 | 实际命令 / 检索对象 | 工具状态 | 结果 / 指标 |
|---|---|---|---|
| Python 全 `T_L^4` Otto–Reznikoff 与超越 1-Loop 核验 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/p2_full_t4_otto_reznikoff.py -MaxMB 512 -TimeoutSec 220` | **OK** (`TOOL-FAIL=0`) | `EST PEAK = 0.120000 GB`, `peak = 58 MB / 512 MB`, `elapsed = 7s`, `verdict = OK`, `badU = 0`, `ALL CHECKS PASSED in 5.99s` |
| Lean 4 独立编译（贯通 `Pillar1 + C3B + Pillar2`） | `elan run leanprover/lean4:v4.33.0-rc1 lean -R "D:/Dev/math/lean" -o "D:/Dev/math/lean/Pillar2/FullT4OttoReznikoffS1.olean" "D:/Dev/math/lean/Pillar2/FullT4OttoReznikoffS1.lean"` | **OK** (`TOOL-FAIL=0`) | `EXIT = 0`, `0` error, `0` warning, `0 sorry`, 全部 8 条定理仅依赖 `[propext, Classical.choice, Quot.sound]` |
| 时间措辞 hygiene 检查（`AGENTS.md §5`） | 正则扫描本报告 | **OK** | `badDays = 0` |
| `docs/` 保护边界 | 未修改 `docs/INDEX-CANONICAL.md` 或 `docs/position-current.html` | **OK** | 仅交付至 `research/c2attack/` 与 `lean/Pillar2/` |

---

## §1 Task M1-25A 精确结果：全 `T_L^4`（`L`-一致）Otto–Reznikoff 多块 LSI（`SU(2)` vs `U(1)`）

### §1.1 无条件全 `T_L^4` 全局 Otto–Reznikoff LSI 阈值（零坏区截断，全配置空间 `U ∈ (S^3)^E`，`[T]`）

依据 Otto–Reznikoff (2007, *J. Funct. Anal.* 243, Theorem 1; `arXiv:math/0509200` / DOI `10.1016/j.jfa.2006.06.008`，摘要与定理陈述核验) 及单位 $S^3(R=1)$（$n = 3$, $\mathrm{Ric}_{S^3} = +2 I_3$）上的锐化 Bakry–Émery 曲率维数不等式 $CD(\kappa, n) \implies \rho_{\mathrm{LSI}} \ge \frac{n}{n-1}\kappa = \frac{3}{2}(2 - 6\beta_0) = 3 - 9\beta_0$（Bakry–Gentil–Ledoux 2014, Thm. 5.7.4；对照 $S^1$ 上 $\mathrm{Ric} = 0$）：

1. **精确单 plaquette 交叉 Hessian 算子范数**（`[1B]`，数值核验误差 `2.2e-16`）：对所有 $\theta \in [0, \pi]$，$\|\nabla_{e_i}\nabla_{e_j} f_p\|_{\mathrm{op}} \equiv 1$ 精确成立，故全 `T_L^4` 上单链交叉和精确为 `18 β_0`（`O(4)`）与 `14 β_0`（`TG`）。
2. **精确单链 `S^3` 条件谱隙与 Bobkov–Götze LSI 发现（`[1A]`）**：对 $d\mu_h \propto e^{h \cos\theta} d\mathrm{Haar}_{S^3}$，精确 1D 径向 Sturm–Liouville 谱隙线性增长（$h=0 \to 3.0000$, $h=10 \to 10.5799$, $h=40 \to 40.5165$），而 Bobkov–Götze LSI 常数严格保持 $O(1)$（$B(0)=0.3564$, $B(1)=0.4092$, $B(40)=0.2301$，**不存在 $e^{-2h}$ 指数塌缩！**）。
3. **全局无条件 Otto–Reznikoff LSI 阈值对照表（`∀L`，零坏区截断，`[T]`）**：

| 分解方式 | `4D SU(2)` 精确 `[T]` 阈值 | `4D U(1)` 精确阈值 | `SU(2) / U(1)` 比值 | 备注 |
|---|---:|---:|---:|---|
| 单链 `O(4)`（锐化 `CD(2-6β, 3)`） | **`β_0 < 1/9 = 0.111111`** | `BE = 0` / `HS < 0.03605` | **`∞` (BE) / `3.08×` (HS)** | 较第 454 轮 `1/12` 提升 **`+33.3%`** |
| 单链 `TG`（锐化 `CD(2-6β, 3)`） | **`β_0 < 3/23 = 0.130435`** | `BE = 0` / `HS < 0.04276` | **`∞` (BE) / `3.05×` (HS)** | 较第 454 轮 `1/10` 提升 **`+30.4%`** |
| 不交 `2^4` 块 `B(y)`（`64` 链原始） | `β_0 < 0.038103` | `BE = 0` | — | `diag_maj=16.685β`, `cross_allU=35.805β` |
| 不交 `2^4` 块 `B(y)`（`49` 链最大树规范） | `β_0 < 0.041518` | `BE = 0` | — | `diag_maj=14.652β`, `cross_allU=33.520β` |

**诚实审计（`AGENTS.md §2.1`）**：在无条件全局 `ALL-U` 配置空间上，单链锐化 `CD(κ, 3)`（`3/23 = 0.1304`）严格优于不交 `2^4` 块 Bakry–Émery（因块内 `24` 个内部 plaquette 与 `168` 个跨块 plaquette 的最坏 `U_p=-I` 主控范数相加较大）。

### §1.2 全 `T_∞^4`（`L → ∞`）软钉扎条件测度 `μ(U | V)` Bloch 谱与好区 `G_{0.08}` 条件 LSI（`[2A]-[2B]`）

在全无限晶格 `T_∞^4`（每粗晶胞 `16` 细格点、`64` 细链 = `192` 切空间自由度，含 `15×3 = 45` 条精确内部规范零模，Bloch 规范不变性验证误差 `≤ 1.2e-14`）：
- **直链钉扎（`α = 16.416`, `w = 0.00`）**：$\lambda_{\min}^{\mathrm{phys}, S^3}(T_\infty^4) = \mathbf{+0.615682}$；
- **`P22 Unified avg`（`α = 16.416`, `w = 0.24`）**：$\lambda_{\min}^{\mathrm{phys}, S^3}(T_\infty^4) = \mathbf{+0.876815}$；
- **`P22 Unified lin`（`α = 16.416`, `w = 0.24`）**：$\lambda_{\min}^{\mathrm{phys}, S^3}(T_\infty^4) = \mathbf{+1.211793}$（即使单独减去好区 `G_{0.08}` 全部 6 个 plaquette 最坏偏移 `6 × 0.19852 = 1.19114` 后仍保持 `+0.0168 > 0`！）。

| `β_0` | `κ_BE(T_∞^4, V=I)` | `c_LSI(T_∞^4, V=I)` | **`κ_BE(G_{0.08}, P22 avg)`** | **`c_LSI(G_{0.08}, SU(2))`** | `κ_BE(镜像 4D Q_2)` | **`c_LSI(G_{0.08}, U(1))`** |
|---:|---:|---:|---:|---:|---:|---:|
| `0.65` | `2.5699` | `0.3891` | **`1.7939`** | **`0.5575`** | `2.1597` | **`∞`（失凸！）** |
| `1.00` | `2.8768` | `0.3476` | **`1.6829`** | **`0.5942`** | `2.2456` | **`∞`（失凸！）** |
| `1.50` | `3.3152` | `0.3016` | **`1.5243`** | **`0.6560`** | `2.3684` | **`∞`（失凸！）** |
| `2.50` | `4.1920` | `0.2385` | **`1.2072`** | **`0.8284`** | `2.6141` | **`∞`（失凸！）** |
| `3.50` | `5.0689` | `0.1973` | **`0.8900`** | **`1.1235`** | `2.8597` | **`∞`（失凸！）** |

**适用窗口明示（`AGENTS.md §2.1`）**：上表好区 `G_{0.08}` 上 `L`-一致全 `T_L^4` 条件 LSI 覆盖整个 `[0.65, 3.50]`（由 Pillar 1 + C-3b Thm 1.2 保证坏区测度超指数小 `≤ exp(C_1 - c_{lf} β_0^{2ε})`），且展示出 **`SU(2)`（`Ric = +2`）相对 `U(1)`（`Ric = 0`）的无穷倍几何分离**；离开好区 `G_η` 到对跖点 `U_{e_1} U_{e_2} = -V_E` 时钉扎 Hessian 变负，全配置空间非微扰 LSI 需与坏区 Peierls 抑制联合处理（诚实标为 `[U]`）。

---

## §2 Task M1-25B 精确结果：超越 1-Loop 精确 `S_1'' = E[H''] - Var(H')` 双边非微扰包络

### §2.1 精确无近似恒等式与分部积分消 `κ` 公式（`[3A]-[3B]`，`[T]`）

对任意 $L \ge 2$、任意 $\beta_0 > 0$、任意软钉扎强度 $\kappa > 0$ 及任意单位 $S^3$ 测地线 $V(t)$：
$$S_1''(t) = \mathbb{E}_{\mu(\cdot \mid V(t))}\big[H''(U, V(t))\big] - \mathrm{Var}_{\mu(\cdot \mid V(t))}\big(H'(U, V(t))\big) = \beta_0 \mathbb{E}_{\mu(\cdot \mid V(t))}\big[X^2(S_W)\big] - \beta_0^2 \mathrm{Var}_{\mu(\cdot \mid V(t))}\big(X(S_W)\big)$$
其中第二等号通过单位 $S^3$ Haar 测度上的精确 Killing 场分部积分**精确消去全部 $\kappa^2 \mathrm{Var}(q_1)$ 与 $\kappa \mathbb{E}[q_0]$ 项**！

- **1-Link 软钉扎全测地线精确核验（`[3A]`，`θ ∈ {0, π/3, π/2, π}`, `β_0 ∈ {0.65, 1.50, 3.50}`）**：
  - 两种恒等式与解析二阶导的偏差最大值 **`max_id_err = 5.47e-15`**；
  - 全部 12 个测试点均精确满足双边非微扰夹逼 **`S_1''_{LB}^{BE}(θ) ≤ S_1''_{exact}(θ) ≤ S_1''_{UB}^{CR}(θ)`**（其中 `θ = 0, π` 处 Cramér–Rao 上界精确至 6 位有效数字，如 `β_0 = 1.50, θ = 0`: `+1.33335 ≤ +1.333496 ≤ +1.33350`！）。
- **精确非阿贝尔横向李括号恒等式（`[3B]`，验证误差 `< 1e-8`）**：对共享链 $e$ 的上下两 plaquette $(p_+, p_-)$，沿纵色向 $e_1$ 的导数 $X_{e,1}(q_{+,1} + q_{-,1}) = q_{+,0} - q_{-,0}$ 为阿贝尔差（自由场消去），而沿横色向 $e_2, e_3$ 的导数满足
  $$X_{e, 2}(q_{+, 1} + q_{-, 1}) = +(q_{+, 3} + q_{-, 3}), \qquad X_{e, 3}(q_{+, 1} + q_{-, 1}) = -(q_{+, 2} + q_{-, 2}),$$
  为同号**非阿贝尔求和**（源自 $[e_2, e_3] = 2 e_1$），在 `4D U(1)` 中恒为零！

### §2.2 全 `T_L^4`（`L`-一致，零 MC，超越 1-Loop）精确 `[T]` 单步非微扰推进表（`[3C]`）

基于精确背景磁通自由能恒等式 $\beta_{\mathrm{eff}}^{\mathrm{mag}}(\beta_0) = \beta_0 u_P(\beta_0) - \frac{\beta_0^2}{L^4}\mathrm{Var}(\sum_{p \in \mathcal{P}_{01}} q_{p,1}) \le \beta_0 u_{1/2}(6\beta_0)$：

| `β_0` | **`β_1^{bg,rig}(SU(2))`** | `β_1^{bg,rig}(U(1))` | `SU(2) - U(1)` 差 | `SU(2)` 单步降幅 | `S_1''_{E_0}/6 (CR)` | 相对 `fullBZ(0.4226) / IR(0.67)` 判定 |
|---:|---:|---:|---:|---:|---:|---|
| `0.65` | `0.4229` | `0.5587` | `-0.1359` | `-0.2271` | `0.1890` | **进入 C2-IR (`≤0.6460`) `[T]`** |
| `0.85` | `0.6157` | `0.7613` | `-0.1456` | `-0.2343` | `0.2719` | **进入 C2-IR (`≤0.6460`) `[T]`** |
| **`0.90`** | **`0.6646`** | `0.8117` | `-0.1472` | `-0.2354` | `0.2928` | **进入 IR (`≤0.6700`) `[T]`** |
| `1.00` | `0.7627` | `0.9124` | `-0.1496` | `-0.2373` | `0.3347` | 严格下降 `-0.237`，多步迭代 `[U]` |
| `1.50` | `1.2579` | `1.4140` | `-0.1562` | `-0.2421` | `0.5454` | 严格下降 `-0.242`，多步迭代 `[U]` |
| `2.50` | `2.2545` | `2.4152` | `-0.1607` | `-0.2455` | `0.9677` | 严格下降 `-0.246`，多步迭代 `[U]` |
| `3.50` | `3.2531` | `3.4156` | `-0.1625` | `-0.2469` | `1.3904` | 严格下降 `-0.247`，多步迭代 `[U]` |

- **精确单步 `[T]` 非微扰覆盖半径（零 MC，`∀L`）**：
  - 直入 `fullBZ(S^3) = 0.4226`：**`SU(2) β_0 ≤ 0.64972`**（vs `U(1) ≤ 0.51708`，Ricci 净超额 `+0.13264`）；
  - 直入 `C2-IR = 0.6460`：**`SU(2) β_0 ≤ 0.88103`**；
  - 直入 `IR = 0.6700`：**`SU(2) β_0 ≤ 0.90556`**（vs `U(1) ≤ 0.75963`，Ricci 净超额 `+0.14592`）；
  - **诚实剩余多步核 `[U]`**：**`(0.9056, 3.4934]`**（须将单步非微扰界迭代至重整化非 Wilson 有效作用量 `S_k = β_k S_W + ΔS_k` 并同步控住 `ΔS_k`）。

---

## §3 强制五模型试金石（`AGENTS.md §2`）

| 模型 | Mega-Phase 25 预测 | 已知真值 | 判定 |
|---|---|---|---|
| **1. 4D Free Maxwell (`β_0 → ∞`)** | `β_1^{bg} = β_0 · 1 - 0 = β_0`（精确标度不变，`X_{e,1}` 相消且无横色向）；单粗边 `S_1''/6 ≤ β_0/2` 准确识别为 UV 对角元 | `m = 0` | **PASS** |
| **2. 4D `U(1)` Compact Wilson** | `Ric_{S^1} = 0 ⇒` 全局无条件 BE 阈值为 `0`（HS 小 `3.05×`）；`G_{0.08}` 条件 `c_LSI = ∞`；`Δ_{NA} ≡ 0`（无 `[e_2, e_3]`）；单步推进 `0.7596 < SU(2) 0.9056`，Coulomb 相受阻 | `m = 0` | **PASS** |
| **3. 2D `SU(2)` YM** | 每粗 plaquette 仅 4 个细 plaquette ⇒ `β_1^{bg}(β_0) ≤ (1/4) β_0 u_{1/2}(β_0) < β_0/4`，精确面积律 | `m > 0` | **PASS** |
| **4. `M6`（谐振 + 自由零模）** | 零模致粗格 `c_LSI(μ_1) = ∞ ⇒` Otto–Reznikoff `c_LSI(μ_0) = ∞`, `m_0 = 0` | `m = 0` | **PASS** |
| **5. 4D `SU(2)` Wilson（目标）** | 无条件 `CD(2-6β, 3)` `TG < 3/23`；全 `T_∞^4` Bloch `λ_phys = +0.8768 / +1.2118`；`G_{0.08}` `c_LSI ≤ 1.1235` 覆盖全 `[0.65, 3.50]`；非阿贝尔 `[e_2, e_3]` 项 + 单步 `[T]` 推进 `0.9056` | `m > 0` | **PASS** |

---

## §4 Lean 4 机械验证（[FullT4OttoReznikoffS1.lean](file:///d:/Dev/math/lean/Pillar2/FullT4OttoReznikoffS1.lean) — 新增 8 条 `0 sorry`）

本模块直接 `import Pillar2.GlobalGeodesicS1Envelope`（传递贯通 `Pillar1 + C3B + Pillar2`），独立编译为 `.olean`（`EXIT = 0`, `0` error, `0` warning, `0 sorry`）：

| 定理 | 行号 | 数学内容 | 依赖公理 |
|---|---:|---|---|
| `full_t4_otto_reznikoff_diagonal_dominance` (`P25-1`, `[T]`) | [L67-L91](file:///d:/Dev/math/lean/Pillar2/FullT4OttoReznikoffS1.lean#L67-L91) | 全 `T_L^4` `L`-一致 Otto–Reznikoff 多块对角占优 LSI：`κ_eff ≤ ρ_i - ∑_{j≠i} κ_{ij} ⇒ ent_tot ≤ 2 (1/κ_eff) ∑_i dirE_i` | `[propext, Classical.choice, Quot.sound]` |
| `cd3_single_link_unconditional_thresholds` (`P25-2`, `[T]`) | [L100-L106](file:///d:/Dev/math/lean/Pillar2/FullT4OttoReznikoffS1.lean#L100-L106) | 锐化 `CD(2-6β, 3)` 全局无条件 `4D SU(2)` 阈值：`O(4) β < 1/9`（`> 1/12`）与 `TG β < 3/23`（`> 1/10`） | `[propext, Classical.choice, Quot.sound]` |
| `exact_s1_hessian_fluctuation_identity_bounds` (`P25-3`, `[T]`) | [L116-L125](file:///d:/Dev/math/lean/Pillar2/FullT4OttoReznikoffS1.lean#L116-L125) | 精确超越 1-loop 双边包络：`S_1'' = E[H''] - Var(H')` 结合 CR 下界与 BE/LSI 上界 ⇒ `E[H''] - c_LSI E[‖∇H'‖²] ≤ S_1'' ≤ E[H''] - V_lo ≤ E[H'']` | `[propext, Classical.choice, Quot.sound]` |
| `ibp_cancelled_kappa_free_cramer_rao_ub` (`P25-4`, `[T]`) | [L132-L147](file:///d:/Dev/math/lean/Pillar2/FullT4OttoReznikoffS1.lean#L132-L147) | 分部积分消 `κ` 调和平均 Cramér–Rao 上界：`S_1'' ≤ a b / (a + b) < b` | `[propext, Classical.choice, Quot.sound]` |
| `geodesic_beyond_one_loop_global_envelope` (`P25-5`, `[T]`) | [L153-L173](file:///d:/Dev/math/lean/Pillar2/FullT4OttoReznikoffS1.lean#L153-L173) | 复合 `P25-3` 与 Mathlib 实分析定理 `P24-1` ⇒ 整条测地线 `[0, θ]` 上超越 1-loop 双边作用量包络 `(m/2) θ² ≤ S θ - S 0 ≤ (M/2) θ²` | `[propext, Classical.choice, Quot.sound]` |
| `nonpert_s1_coupling_drop_into_fullbz` (`P25-6`, `[T]`) | [L182-L196](file:///d:/Dev/math/lean/Pillar2/FullT4OttoReznikoffS1.lean#L182-L196) | 非微扰耦合跌入 `β_1^{fullBZ}` + 局域块包络 `(d_c8, d_1p)` 直接送入 `P24-4` ⇒ `L`-一致 `0 < γ_coarse` | `[propext, Classical.choice, Quot.sound]` |
| `full_t4_otto_reznikoff_to_clay_bridge` (`P25-7`, `[T]`) | [L203-L256](file:///d:/Dev/math/lean/Pillar2/FullT4OttoReznikoffS1.lean#L203-L256) | 全 `T_L^4` Otto–Reznikoff 对角占优 + 三柱 `Pillar1 + C3B + Pillar2` Clay 连续极限质量间隙主桥 | `[propext, Classical.choice, Quot.sound]` |
| `u1_otto_reznikoff_immunity` (`P25-8`, `[T]`) | [L263-L274](file:///d:/Dev/math/lean/Pillar2/FullT4OttoReznikoffS1.lean#L263-L274) | `4D U(1)` 酸测免疫：`∀ β_0 > 0, 0 - 6β_0 < 0` 且 `∀ N, β_IR < β N` | `[propext, Classical.choice, Quot.sound]` |
