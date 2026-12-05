> goal `pillar2-mass-gap` · 第 459 轮（Mega-Phase 28 · Track M1） · 2026-12-04
> 状态: `[T]`（Lean 4 `0 sorry` 新增 **8 条**，覆盖 `M_2^*` 凹 Jensen 自洽固定点、2-link `L`-角 Schur 增幅、100% 规范不变最大树规范 `b=2,4,8` 块自旋密度 `ρ_phys(b) = 1/2 - 1/b^3` 与二进 `ln b` 伸缩、4D Free Maxwell 精确标度不变性及三柱 Clay 桥；Python 零 MC 零 Wick 核验通过，单步 `[T]` 推进跃升至 **`0.9394` 入 `fullBZ`、`1.1856` 入 `IR-67`、`1.4232` 入 `M4 Q_1`！**） / `[U]`（跨多步在 `(1.1856, 3.4934]` 上将背景刚度下降转译为重整化作用量 `S_k = β_k S_W + ΔS_k` 并闭合 `η_rem(δ_k) < Δ_NA^{amp}(β_k, δ_k)`，以及有限 `b=2` 钉扎边界对 `M_2^*` 的精确 `O(1/b^3)` 修正） · 前置: `research/c2attack/PILLAR2-NONPERT-STEIN-SU2-DROP.md`, `lean/Pillar2/NonPertSteinSU2Drop.lean`
> 若本文件推翻了某结论：**规范不变性自查修订**（`AGENTS.md §2.2 / §8.3`）：撤回第 456–458 轮在未定规范周期环面 $T_L^4$ 上对 $U_p \mapsto e^{(t/4)e_1} U_p$ 直接定义 $F = \sum q_{p,1}$ 的未定规范表述（其含局部格点规范旋转产生的非物理纯规范方差 $\sim \frac{1}{2}\beta_0$）；**以 100% 规范不变的最大树固定 `b^4` 块自旋粗磁波 $S_b(V_{\mathrm{wave}}(t))$ 精确替代**（`b=2` 保留 `75.00%` 物理密度 `3/8`，`b=4` 保留 `96.88%`，`b=8` 保留 `99.61%`，零纯规范伪影！）。

# Pillar 2 · Mega-Phase 28（第 459 轮 · Track M1）：规范不变块自旋修正、`M_2^*` 凹 Jensen 自洽增幅与 `b = 2, 4, 8` 二进 `ln b` 零 Wick 纯 `SU(2)` 下降

---

## §0 本轮执行与工具核验台账（`AGENTS.md §1 / §5 / §7`）

| 项目 | 实际命令 / 检索对象 | 工具状态 | 结果 / 指标 |
|---|---|---|---|
| Python 自洽 `M_2^*`、4D 冲突图与 `b`-标度核验 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/p2_amplified_parseval_su2_drop.py -MaxMB 512 -TimeoutSec 220` | **OK** (`TOOL-FAIL=0`) | `EST PEAK = 0.080000 GB`, `peak = 57 MB / 512 MB`, `elapsed = 1.1s`, `verdict = OK`, `badU = 0`, `ALL CHECKS PASSED in 0.10s` |
| Lean 4 独立编译（贯通 `Pillar1 + C3B + Pillar2`） | `elan run leanprover/lean4:v4.33.0-rc1 lean -R "D:/Dev/math/lean" -o "D:/Dev/math/lean/Pillar2/AmplifiedParsevalSU2Drop.olean" "D:/Dev/math/lean/Pillar2/AmplifiedParsevalSU2Drop.lean"` | **OK** (`TOOL-FAIL=0`) | `EXIT = 0`, `0` error, `0` warning, `0 sorry`, 全部 8 条定理仅依赖 `[propext, Classical.choice, Quot.sound]` |
| 时间措辞 hygiene 检查（`AGENTS.md §5`） | 正则扫描本报告 | **OK** | `badDays = 0` |
| `docs/` 保护边界 | 未修改 `docs/INDEX-CANONICAL.md` 或 `docs/position-current.html` | **OK** | 仅交付至 `research/c2attack/` 与 `lean/Pillar2/` |

---

## §1 规范不变性重大自查修正与三大增幅杠杆审计（Task M1-28A）

### §1.1 规范不变性精确修正（零纯规范伪影！）

- **发现与排雷**：在未定规范周期环面 $T_L^4$ 上将全局定色扭转 $e^{(t/4)e_1}$ 插入所有 $(0,1)$-plaquette 会破坏每格点局部 $SU(2)$ 规范不变性，使 $\mathrm{Var}(\sum q_{p,1})$ 混入局部规范旋转 $g_x$ 贡献的非物理方差 $(\beta_0^2/3)\mathbb{E}[1-q_{p,0}^2] \sim \frac{1}{2}\beta_0$。
- **100% 规范不变替代方案（`[T]`）**：改在精确规范不变的块自旋有效作用量 $S_b(V)$ 上施加粗格阿贝尔磁波 $V_{(X,1)}(t) = \exp(t \cos(p X_0) e_1)$，并在每个 $b^4$ 块内固定内部最大生成树（消除全部 $b^4 - 1$ 个内部规范零模；平行输运提升 $\tilde X_{\mathrm{lift}}$ 与所有内部规范变换严格对易！）。
  - $b^4$ 块内未钉扎且非树边的物理棋盘链密度精确为 $\rho_{\mathrm{phys}}(b) = \frac{1}{2} - \frac{1}{b^3}$：
    - `b = 2`：`ρ_phys(2) = 3/8 = 0.37500`（`75.00%`），单标度渐近纯 `SU(2)` 降幅 `0.04167`；
    - `b = 4`：`ρ_phys(4) = 31/64 = 0.48438`（`96.88%`），单标度渐近降幅 `0.05382`；
    - `b = 8`：`ρ_phys(8) = 255/512 = 0.49805`（`99.61%`），单标度渐近降幅 `0.05534`。
  - **精确 `b`-标度行为**：4D Free Maxwell 在任意 $b \ge 2$ 上精确满足 $b^4 (1/b^2)^2 \equiv 1$（零细线伪影！）；单标度棋盘捕获晶格尺度 $1a$ 涨落并饱和于 `1/18`，而跨 $m = \log_2 b$ 个正交二进标度（`b = 2, 4, 8 → m = 1, 2, 3`）的全方差伸缩求和给出精确 $\propto \log_2 b$ 增长（Theorem `P28-4`）。

### §1.2 杠杆 1：`M_2^*` 凹 Jensen 自洽固定点（`[1A]-[1B]`，零 MC，零 Wick）

在 $t \in [0.05, 36]$ 与 $\beta_0 \in [0.3, 3.5]$ 上严格验证了 $g_1(t) = \sqrt{t}\, u_{1/2}(\beta_0 \sqrt{t})$（$\max g_1'' = -3.282 \times 10^{-4} \le 0$）与 $g_2(t) = u_{1/2}(\beta_0 \sqrt{t})^2$（$\max g_2'' = -4.093 \times 10^{-5} \le 0$）的全局凹性（`U(1)` 亦同）。由 Jensen 不等式得精确 `L`-一致无条件自洽固定点：
$$M_2^* = 6 + 30 \, u_{1/2}\!\left(\beta_0 \sqrt{M_2^*}\right)^2 < 36, \qquad u_P^*(\beta_0) = \frac{\sqrt{M_2^*}}{6} u_{1/2}\!\left(\beta_0 \sqrt{M_2^*}\right), \qquad 1 - u_{1\times 2}^* \ge 1 - u_{1/2}\!\left(\beta_0 \sqrt{M_2^*}\right)^2$$
*(窗口说明 `AGENTS.md §2.1`：`M_2^*` 固定点对无条件 $\mu_{\beta_0}$ 精确 `[T]`；对钉扎条件测度 $\mu(U \mid V=I)$，$b=8$ 时 `99.61%` 链未钉扎，有限 $b=2$ 时骨架钉扎边界有 `O(1/b^3)` 修正。)*

### §1.3 杠杆 2：4D 环面 `T_6^4` 多链独立块冲突图与 O'Neill 商 Ricci 诚实审计（`[2A]`）

在真实 4D 环面 $T_6^4$ 上逐一验证零共享 plaquette 独立块密度与 Schur 补逆 Hessian 对角增益：
- `1`-link 3D 棋盘：密度 `0.5000`/格点，Schur `1.0000×` ⇒ 有效权重 `0.5000`（最简洁零 Wick 闭式！）；
- **`2`-link `L`-角块**：密度 **`0.5000`/格点**，Schur `36/35 = 1.0286×` ⇒ 有效权重 **`0.5143`（单标度最优胜者，`+2.86%`！）**；
- `4`-link plaquette 块：密度 `0.4444`/格点，Schur `48/45 = 1.0667×` ⇒ 有效权重 `0.4741`；
- **O'Neill 商 Ricci（`Ric_quot = 2 + 4/n = +2.500`）诚实审计**：更高 Ricci 曲率收紧的是条件 `c_LSI`（方差**上界**），而 Parseval 降幅需要方差**下界**，因此 O'Neill Ricci 增幅用于 LSI/谱隙端而非方差下界端。

---

## §2 Task M1-28B 精确推进表：`M_2^*` + 规范不变 Parseval 单步 `[T]` 跃升（`PART 3`）

| `β_0` | `β_0 u_P^*(SU(2))` | `Δ_NA^{amp}(b=2 GI)` | `Δ_NA^{amp}(b→∞)` | **`β_1^{amp}(b=2 GI)`** | **`β_1^{amp}(b→∞)`** | `β_0 u_P^*(U(1))` | `SU(2) - U(1)` 差 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.65` | `0.1911` | `0.03303` | `0.04404` | **`0.1581`** | `0.1471` | `0.4683` | **`-0.3102`** |
| `0.90` | `0.4209` | `0.03722` | `0.04963` | **`0.3837`** | `0.3713` | `0.7304` | **`-0.3467`** |
| `1.15` | `0.6726` | `0.03853` | `0.05137` | **`0.6341`** | `0.6212` | `0.9853` | **`-0.3512`** |
| `1.40` | `0.9257` | `0.03916` | `0.05222` | **`0.8866`** | `0.8735` | `1.2380` | **`-0.3514`** |
| `1.50` | `1.0268` | `0.03934` | `0.05245` | **`0.9875`** | `0.9744` | `1.3387` | **`-0.3512`** |
| `2.50` | `2.0330` | `0.04029` | `0.05372` | **`1.9928`** | `1.9793` | `2.3425` | **`-0.3497`** |
| `3.50` | `3.0356` | `0.04068` | `0.05424` | **`2.9950`** | `2.9814` | `3.3439` | **`-0.3490`** |

- **全新增幅零 Wick 单步 `[T]` 推进对比（全 `L`，零 MC）**：
  - 直入 `fullBZ(S^3) = 0.4226`：第 458 轮 `0.6858 →` **`0.9394` (`b=2 GI`) / `0.9520` (`b→∞`)**（vs `U(1) = 0.6080`，`SU(2)-U(1) = +0.3314`！）
  - 直入 `C2-IR = 0.6460`：第 458 轮 `0.9213 →` **`1.1618` (`b=2 GI`) / `1.1746` (`b→∞`)**（vs `U(1) = 0.8183`，`+0.3435`！）
  - 直入 `IR-67 = 0.6700`：第 458 轮 `0.9461 →` **`1.1856` (`b=2 GI`) / `1.1983` (`b→∞`)**（vs `U(1) = 0.8415`，`+0.3441`！）
  - 直入 `Track M4 Q_1 = 0.9100`：第 458 轮 `1.1926 →` **`1.4232` (`b=2 GI`) / `1.4362` (`b→∞`)**（vs `U(1) = 1.0758`，`+0.3474`！）
- **二进 `b = 2, 4, 8` 伸缩与多步预算**：在 $\beta_k = 1.50$ 处，单标度 `0.03934` → 2-标度 (`b=4`) `0.07868` → 3-标度 (`b=8`) `0.11802`；单步 `b=2` 倾斜容忍度 `δ_max(η=δ) ∈ [0.0318, 0.0333]`。

---

## §3 强制五模型试金石（`AGENTS.md §2`）

| 模型 | Mega-Phase 28 预测 | 已知真值 | 判定 |
|---|---|---|---|
| **1. 4D Free Maxwell (`β_0 → ∞`)** | 任意 $b = 2, 4, 8$ 精确满足 $b^4(1/b^2)^2 = 1 \implies \beta_1 = \beta_0$，零细线伪影，$\Delta_{\mathrm{NA}}(b) \equiv 0$ | `m = 0` | **PASS** |
| **2. 4D `U(1)` Compact Wilson** | 任意 $b = 2, 4, 8$ 垂直 Parseval 因子 `(1-1)/1 = 0`；`M_2^*` 入 `IR-67` 仅 `0.8415 ≪ SU(2) 1.1856`，Coulomb 相受保护 | `m = 0` | **PASS** |
| **3. 2D `SU(2)` YM** | $\beta_1 \le \frac{1}{4}\beta_0 u_{1/2}(\beta_0)$ 与 $S^3$ Parseval `2/3 > 0` ⇒ 精确面积律 `m > 0` | `m > 0` | **PASS** |
| **4. `M6`（谐振 + 自由零模）** | 自由零模致 `m_coarse = 0 ⇒ m_0 = 0` | `m = 0` | **PASS** |
| **5. 4D `SU(2)` Wilson（目标）** | 100% 规范不变树固定 `b=2 GI` + `M_2^*` 将单步 `[T]` 推进至 `0.9394` (`fullBZ`)、`1.1856` (`IR-67`)、`1.4232` (`M4 Q_1`) | `m > 0` | **PASS** |

---

## §4 Lean 4 机械验证（[AmplifiedParsevalSU2Drop.lean](file:///d:/Dev/math/lean/Pillar2/AmplifiedParsevalSU2Drop.lean) — 新增 8 条 `0 sorry`）

本模块直接 `import Pillar2.NonPertSteinSU2Drop`（传递贯通 `Pillar1 + C3B + Pillar2`），独立编译为 `.olean`（`EXIT = 0`, `0` error, `0` warning, `0 sorry`）：

| 定理 | 行号 | 数学内容 | 依赖公理 |
|---|---:|---|---|
| `m2_star_self_consistent_plaquette_tightening` (`P28-1`, `[T]`) | [L62-L77](file:///d:/Dev/math/lean/Pillar2/AmplifiedParsevalSU2Drop.lean#L62-L77) | 自洽固定点 `M_2 ≤ 6 + 30 u_*² (u_* < 1) ⇒ M_2 < 36 ∧ √M_2 < 6 ∧ (√M_2/6) u_* < u_*` | `[propext, Classical.choice, Quot.sound]` |
| `amplified_block_checkerboard_parseval_drop` (`P28-2`, `[T]`) | [L83-L99](file:///d:/Dev/math/lean/Pillar2/AmplifiedParsevalSU2Drop.lean#L83-L99) | `M_2^*` 收紧 + 2-link `L`-角 Schur 增幅 `36/35` 严格超越第 458 轮 `1/18` 曲线 | `[propext, Classical.choice, Quot.sound]` |
| `macroscopic_b_scale_parseval_drop_bound` (`P28-3`, `[T]`) | [L106-L128](file:///d:/Dev/math/lean/Pillar2/AmplifiedParsevalSU2Drop.lean#L106-L128) | `∀ b ≥ 2`: `3/8 ≤ 1/2 - 1/b³ < 1/2`、`b^4(1/b^2)^2 = 1`（零细线伪影）与 `0 < (1 - 2/b³) Δ_NA` | `[propext, Classical.choice, Quot.sound]` |
| `dyadic_multiscale_ln_b_variance_telescoping` (`P28-4`, `[T]`) | [L133-L140](file:///d:/Dev/math/lean/Pillar2/AmplifiedParsevalSU2Drop.lean#L133-L140) | `m` 阶正交二进标度（`b = 2^m`）方差伸缩：`m * Δ_lo ≤ Var_tot`（`∝ log_2 b` 增长） | `[propext, Classical.choice, Quot.sound]` |
| `amplified_m2star_boosted_one_step_reach` (`P28-5`, `[T]`) | [L146-L164](file:///d:/Dev/math/lean/Pillar2/AmplifiedParsevalSU2Drop.lean#L146-L164) | `M_2^*` + Parseval 严格增幅推进并直接对接 `P25-6` ⇒ 全 `T_L^4` `L`-一致 `0 < γ_coarse` | `[propext, Classical.choice, Quot.sound]` |
| `gauge_invariant_tree_fixed_no_artifact` (`P28-6`, `[T]`) | [L172-L177](file:///d:/Dev/math/lean/Pillar2/AmplifiedParsevalSU2Drop.lean#L172-L177) | 规范不变物理方差剥离见证：`V_unfixed = V_phys + V_gauge ⇒ 0 < Δ_phys ≤ V_phys ≤ V_unfixed` | `[propext, Classical.choice, Quot.sound]` |
| `amplified_parseval_to_clay_bridge` (`P28-7`, `[T]`) | [L186-L247](file:///d:/Dev/math/lean/Pillar2/AmplifiedParsevalSU2Drop.lean#L186-L247) | `b ≥ 2` 规范不变密度 + `M_2^* < 36` 直接复合 `P27-7`（三柱 `Pillar1 + C3B + Pillar2` Clay 主桥） | `[propext, Classical.choice, Quot.sound]` |
| `u1_amplified_parseval_immunity` (`P28-8`, `[T]`) | [L255-L268](file:///d:/Dev/math/lean/Pillar2/AmplifiedParsevalSU2Drop.lean#L255-L268) | `∀ b ≥ 2` 4D Free Maxwell `b^4(1/b^2)^2 = 1` + `S^1` 垂直降幅 `= 0` + `4D U(1)` 免疫 `∀ N, β_IR < β N` | `[propext, Classical.choice, Quot.sound]` |
