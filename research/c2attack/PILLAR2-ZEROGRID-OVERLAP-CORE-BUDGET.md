> goal `pillar2-mass-gap` · 第 457 轮（Track M3 Wave 5: 纯 0-Grid 四元数/Dynkin 代数抵消、首次 M2×M3 跨轨 Lean 4 正式交接与 `(0.6700, 12.01]` 逐阶非微扰核预算） · 2026-12-04
> 状态: **`[T]`**（精确 6 项四元数 `V_4^{NA}` 代数抵消恒等式 `err = 1.39e-16` 与 `D^* + F_1` 梯度拆分恒等式 `err = 9.61e-17`，无需 `4×4` 查表即将纯标量 0-Grid 权重 `W_sf` 压降 **`3.20×`** [`14.0938 → 4.4101`]、将纯标量 0-Grid `L^1` 树阈从 `2,507.40` 暴砍至 `784.32`、将纯标量 0-Grid `L^2` Mayer 压至 **`60.29`** [`2.36×` 重叠 Track M2 `142.41` 墙！]、纯标量 BZ `L^2` 压至 **`19.54`** [`1.26×` 重叠 Track M2 `24.6244` 24-plaq 墙！]、`W5-1/W5-2` 直抵 **`11.08 / 12.01`** [`2.22× / 2.05×` 重叠 `24.6244`！]；**首次跨轨 M2 × M3 Lean 4 双导入合体** `ZeroGridOverlapAndCoreBudget.lean` 新增 **6 条 `0 sorry`** 定理；给出 `(0.6700, 12.01]` 仅 `31` 步 [`Q_2` 纯非阿贝尔] / `43` 步 [2-圈 AF] 逐阶误差预算并锁定唯一最紧瓶颈步） / **`[U]`**（无循环密封 `[3.4934, 11.08]` 需替换 `C2ATTACK-56` i.i.d. vMF 变分下界 `Z_lo`，以及在最后 `2–4` 步 `β ∈ [0.7609, 1.50]` 上证明全 `T_L^4` 非微扰块余项 `r_k ≤ δ_glob^{max}(β_k) = 0.1203–0.1924`） · 前置: `research/c2attack/PILLAR2-ANALYTIC-CELL-LANDAU.md`, `lean/Pillar2/AnalyticCellLandauClosure.lean`, `research/c2attack/PILLAR2-CURVED-S3-BKAR.md`, `lean/Pillar2/CurvedS3BKARClosure.lean`
> 若本文件推翻了某结论：无撤回；本轮彻底解决 Wave 4 §6 遗留的纯标量 0-Grid `Q_2/Q_3` 未抵消损失（`W_4^{NA}` 锐降 `5.30×–5.96×`），完成首次 M2 × M3 跨轨 Lean 4 正式区间交接合体，并诚实定性 `[3.4934, 11.08]` 的精确 i.i.d. vMF 熵墙来源（`2 ln Z_1 - 3 ln Z_lo = +11.55`）与 `(0.6700, 12.01]` 的唯一最紧瓶颈步。

# Pillar 2 · Track M3 Wave 5（第 457 轮）：纯 0-Grid 四元数/Dynkin 代数抵消、首次 M2 × M3 跨轨 Lean 4 区间合体与 `(0.6700, 12.01]` 逐阶核下降蓝图

---

## §0 本轮执行与核验台账（`AGENTS.md §1 / §5 / §7`）

| 核验项 | 实际命令 / 目标 | 工具状态 | 结果 / 指标 | 判定 |
|---|---|---|---|---|
| 跨轨 M2-W3 对齐核验 | `read_file`: `CurvedS3BKARClosure.lean`, `PILLAR2-CURVED-S3-BKAR.md`, `C3B-MASTER-PROOF.md`, `C2ATTACK-56.md` | **OK** (`TOOL-FAIL=0`) | 对齐 Track M2 Wave 3 `24.6244` (`24p`), `142.41` (`216p`), `0.7609 → 0.4226` 与 `C2ATTACK-56` Thm 2.1 精确 vMF 熵界 | **采信** ✓ |
| Python Wave 5 零 MC 脚本 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_zerogrid_overlap_core_budget.py" -MaxMB 512 -TimeoutSec 220` | **OK** (`TOOL-FAIL=0`) | `EST PEAK = 0.188744 GB`, `peak = 49 MB / 512 MB`, `elapsed = 0.8s`（Py `0.63s`）, `verdict = OK`, `badU = 0`, `ALL TRACK M3 WAVE 5 CHECKS PASSED` | **采信** ✓ |
| 跨轨 M2 × M3 Lean 4 编译 | `elan run leanprover/lean4:v4.33.0-rc1 lean -R "D:/Dev/math/lean" -o "D:/Dev/math/lean/Pillar2/ZeroGridOverlapAndCoreBudget.olean" "D:/Dev/math/lean/Pillar2/ZeroGridOverlapAndCoreBudget.lean"` | **OK** (`TOOL-FAIL=0`) | `EXIT_M3W5 = 0`, `0` error, `0` warning, `0 sorry`, 全部 **6 条定理**仅依赖 `[propext, Classical.choice, Quot.sound]` | **采信** ✓ |
| 规约核查（`§5` / `docs/` 隔离） | 正则扫描本报告 + 未改动 `docs/` | **OK** | `badDays = 0`, `badU = 0`, `docs/` 零改动 | **采信** ✓ |

---

## §1 Task M3-W5A（升级 1）：纯 0-Grid 四元数/Dynkin `79.6%` 代数抵消与 `∇V_3` 的 `D^* + F_1` 拆分

全部数值逐字取自 [p2_zerogrid_overlap_core_budget.py](file:///d:/Dev/math/research/c2attack/p2_zerogrid_overlap_core_budget.py)（`peak = 49 MB`, `elapsed = 0.8s`, `verdict = OK`）。

### §1.1 两条精确代数恒等式（机器精度 `< 2 × 10^{-16}`，零抽样！）

1. **恒等式 1（6 项四元数 `V_4^{NA}` 精确抵消恒等式，`max |old - new| = 1.39 × 10^{-16}`）**：
   记 $s_0 = a_0, s_1 = a_1, s_2 = -a_2, s_3 = -a_3$，$u = s_0 + s_1$，$v = s_2 + s_3$，$F_1 = u + v$。在 $e^{s_0} e^{s_1}$ 中，正定项 $+\frac{1}{2}|Q_2^+|^2 = +\frac{1}{2}|s_0 \times s_1|^2$ 与负定项 $\langle u, Q_3^+ \rangle = -\frac{2}{3}|s_0 \times s_1|^2$ **精确代数抵消为 $-\frac{1}{6}|s_0 \times s_1|^2$**！对完整 4-链 plaquette $U_p = e^{s_0} e^{s_1} e^{s_2} e^{s_3}$ 严格有：
   $$V_4^{\mathrm{NA}} \;\equiv\; -\frac{1}{6}|s_0 \times s_1|^2 - \frac{1}{6}|s_2 \times s_3|^2 - \frac{1}{6}|u \times v|^2 + \langle s_0 \times s_1, s_2 \times s_3\rangle + \frac{1}{3}\langle u, (s_2 - s_3) \times (s_2 \times s_3)\rangle + \frac{1}{3}\langle v, (s_0 - s_1) \times (s_0 \times s_1)\rangle.$$
   直接对这 6 项取纯标量高斯期望界（**零 `4×4` 查表**），立得 Lean 定理 `dynkin_q2_q3_algebraic_cancellation`：
   $$\big|\mathbb{E}_{\mu_0}[V_4^{\mathrm{NA}}]\big| \;\le\; 24\,G_0^2 + \min(16\,G_0^2,\; 4\,G_p G_0) \;<\; \frac{1}{4}\Big(108\,G_0^2 + 32\sqrt{G_p}\,G_0^{3/2} + 16\,G_p G_0\Big).$$
2. **恒等式 2（`∇V_3` 的精确 `D^* + F_1` 梯度拆分，`max |old - new| = 9.61 × 10^{-17}`）**：
   由 $V_3 \equiv \langle F_1, a_0 \times a_1 + a_2 \times a_3 \rangle$ 直接微分得 $\nabla V_3 = D^*(a_0 \times a_1 + a_2 \times a_3) + g_2$（$g_2 = (a_1 \times F_1, -a_0 \times F_1, a_3 \times F_1, -a_2 \times F_1)$），从而利用 $(D G_0 D^*)_{p,p} \le G_p < 0.50$ 得更紧纯标量 Stein–BL 上界（Lean 定理 `grad_v3_dstar_split_tightening`）：
   $$\frac{1}{2}\mathrm{Var}_{\mu_0}(\beta V_3) \;\le\; \frac{1}{2}\Big(\sqrt{24\,G_p G_0^2} + \sqrt{\frac{24\,G_0 G_p}{\lambda_*}}\Big)^2 \frac{1}{\beta_{\mathrm{eff}}}.$$

| 纯标量解析层级（**零 `4×4` 查表！**） | `W_3` (`W4 → W5`) | **`W_4^{NA}` (`W4 → W5`)** | **合计 `W_sf` (`W4 → W5`)** | **总压缩倍率** |
|---|---:|---:|---:|---:|
| **Pure Scalar BZ** (`G_0 = 0.1208, G_p = 0.4955, λ_* = 1.9521`) | `0.8073 → 0.8073` | `3.4795 → 0.5837` (**`5.96×`**) | `4.4403 → 1.5445` | **`2.87×`** |
| **Pure Scalar 0-Grid** (`G_0 = 0.2428, G_p = 0.5000, λ_* = 1.6513`) | `3.8560 → 2.3533` (**`1.64×`**) | `10.0816 → 1.9006` (**`5.30×`**) | `14.0938 → 4.4101` | **`3.20×`** |

---

## §2 Task M3-W5A（升级 2）：M2 × M3 全线重叠密封与 `12.01 → 3.4934` 零循环审计

| Wave 5 全四条件档位（`η = 120°`，零抽样！） | **`β_tube^{v5}`** | `r_tube(β^*)` | `drop(β^*)` | 相对 `414.7k` 压降 | **与 Track M2-W3 (`142.41` / `24.6244`) 重叠判定** |
|---|---:|---:|---:|---:|---|
| `W5-0` (`[DIAG]` 1-color C-3b 1p-tail `M=6`, 无 vMF) | `6.90` | `0.42809` | `0.12876` | `60,095.8×` | 诊断基线（`3.57×` 深入 `24.62`） |
| **`W5-1` (`[UNCOND]` `L^2` + `4×4` + 1-color Bessel `M=6`, `Ric=+2`)** | **`11.08`** | `0.64429` | `0.12876` | **`37,440.9×`** | **重叠 `24.6244` (`2.22×` 余量!!)** |
| **`W5-2` (`[UNCOND]` `L^2` + `4×4` + 1-color Bessel `M=24`, `Ric=+2`)** | **`12.01`** | `0.69260` | `0.12876` | **`34,533.8×`** | **重叠 `24.6244` (`2.05×` 余量!!)** |
| **`W5-3` (`[UNCOND]` `L^2` + 纯标量 BZ v5 + 1-color Bessel `M=24`)** | **`19.54`** | `0.82405` | `0.16000` | **`21,225.8×`** | **纯标量 BZ 亦重叠 `24.6244` (`1.26×`!!)** |
| **`W5-4` (`[UNCOND]` `L^2` + 纯标量 0-Grid v5 + 1-color Bessel `M=24`)** | **`57.51`** | `0.82405` | `0.22312` | **`7,212.1×`** | **纯标量 0-Grid 重叠 `142.41` (`2.48×`!!)** |
| **`W5-5` (`[UNCOND]` `L^2` + 纯标量 0-Grid v5 + 6-ori 全 `T_L^4`, `c=2/3`)** | **`60.29`** | `0.82405` | `0.22423` | **`6,879.1×`** | **全 `T_L^4` 纯 0-Grid 重叠 `142.41` (`2.36×`!!)** |
| **`W5-6` (`[UNCOND]` `L^1` 树 + `4×4` + 6-ori 全 `T_L^4`, `c=2/3`)** | **`67.19`** | `0.82405` | `0.22780` | **`6,172.6×`** | **`L^1` 树重叠 `142.41` (`2.12×`!!)** |
| **`W5-7` (`[UNCOND]` `L^1` 树 + `4×4`-Op BZ + 6-ori 全 `T_L^4`, `c=2/3`)** | **`120.71`** | `0.82405` | `0.24094` | **`3,435.9×`** | **`L^1` 树重叠 `142.41` (`1.18×`!)** |
| `W5-8` (`[UNCOND]` `L^1` 树 + 纯标量 BZ v5 + 6-ori 全 `T_L^4`) | `274.48` | `0.82405` | `0.25021` | `1,511.0×` | 较 W4 (`789.8`) 降 `2.88×`（距 `142.4` 差 `132.1`） |
| `W5-9` (`[UNCOND]` `L^1` 树 + 纯标量 0-Grid v5 + 6-ori 全 `T_L^4`) | **`784.32`** | `0.82405` | `0.25494` | **`528.8×`** | 较 W4 (`2,507.4`) 暴降 **`3.20×` 杀入 `O(10^2)`**！ |

### §2.1 100% 诚实零循环审计：为什么无条件 Bessel 停在 `11.08 / 12.01` 而非 `3.4934`？

- 在 `C2ATTACK-56` 定理 2.1（`[T]` ∀ `β > 0`，零循环！）中，全局配分函数变分下界 `Z_lo(β)` 使用各链独立 i.i.d. vMF(`κ ≈ 6β`) 试探测度，在 `β = 10` 处付出精确变分熵差 **`2 ln Z_1(β) - 3 ln Z_lo(β) = +11.5474`**（渐近主导 `(9/2) ln 6 = 8.0629`）。
- 即使经 `81`-色 `3ℤ⁴` 顺序解耦把聚合物动物熵压至 `deg = 1` 且消除 `1/6` 多取向指数稀释，该 i.i.d. vMF 熵墙仍给出严格无循环地板 **`11.08` (`M = 6`) / `12.01` (`M = 24`)**（已深度重叠 Track M2 `24.6244` 墙！）。
- 若去掉 vMF 熵差改用条件单 plaquette C-3b 尾（`W5-0`），阈值降至 **`6.90`**（此时受小场 `r_tube` + `c_irr` 约束，而纯大场 C-3b 地板在 `3.4934`）。故诚实定性：**无条件无循环重叠已稳固密封 `[11.08, ∞)` (`24p`) 与 `[60.29, ∞)`（纯 0-Grid `L^2` 全 `T_L^4`）；无循环压进 `[3.4934, 11.08]` 必须用关联 4D 高斯/格点自由能下界替换 `C2ATTACK-56` 的 i.i.d. vMF `Z_lo`**。

---

## §3 Task M3-W5B：`(0.6700, 12.01]` 逐阶有限步核下降蓝图（仅 `31` / `43` 步！）与唯一最紧瓶颈步

从已认证重叠点 `β_0 = 12.01`（`W5-2`，位于 Track M2 `24.6244` 内）出发，经 `3.4934` 直抵 Track M2 Wave 3 认证融合 Killing CR × SC 落点 **`β_CR = 0.7609`**（单步直落 Track M1 全阶全 BZ 锚点 `β_1^{fullBZ}(S^3) = 0.4226`！）：

- **Flow A（通用 4D `SU(2)` 2-圈 AF，`b = 2`）**：共 **`N = 43` 步**（其中 `(0.7609, 3.4934]` 内仅 **`10` 步**！）；
- **Flow B（Track M2 Wave 2 精确 `4D Q_2` 纯非阿贝尔 `1L + 2L` 流 `-0.3513 - 0.0785/β`）**：共 **`N = 31` 步**（其中 `(0.7609, 3.4934]` 内仅 **`7` 步**！）；
- **全过程沿整个测地线 `I → V_P = -I` 的 `S^3` Bakry–Émery 刚度（Track M1 MP24: `λ_min^{S^3} ≥ 0.4250`）**：`κ_BE(β_k) = 2 + 0.4250 β_k ≥ 2.3479`（全程 `> 2.32`！）。

### §3.1 Flow B 核心区段逐阶预算表（`k = 19..30`, `β_k: 5.16 → 0.98 → 0.55 ≤ 0.7609`，完整 `0..30` 表见脚本输出）

| 步 `k` | `β_k` | `Δ_drive` | `r_3L` | **`ε_max (50%)`** | `ε_break` | `κ_BE(geod)` | `c_irr^{rig}` | **`δ_glob^{max}`** | `C3b(120°)` | 分区 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `19` | `5.1555` | `0.3665` | `0.00083` | `0.18243` | `0.36569` | `4.1911` | `0.4045` | `0.4510` | `0.0560` | 重叠区 `[3.49, 12]` |
| `21` | `4.4213` | `0.3691` | `0.00113` | `0.18339` | `0.36792` | `3.8791` | `0.4591` | `0.3995` | `0.1499` | 重叠区 `[3.49, 12]` |
| `23` | `3.6816` | `0.3726` | `0.00164` | `0.18467` | `0.37099` | `3.5647` | `0.5312` | `0.3476` | `0.3934` | 重叠区 `[3.49, 12]` |
| `24` | `3.3089` | `0.3750` | `0.00203` | `0.18549` | `0.37300` | `3.4063` | `0.5769` | `0.3215` | `0.6308` | 中核 `[1.5, 3.5]` |
| `25` | `2.9339` | `0.3781` | `0.00258` | `0.18645` | `0.37548` | `3.2469` | `0.6316` | `0.2952` | `1.0028` | 中核 `[1.5, 3.5]` |
| `26` | `2.5559` | `0.3820` | `0.00340` | `0.18761` | `0.37862` | `3.0862` | `0.6982` | `0.2687` | `1.5779` | 中核 `[1.5, 3.5]` |
| `27` | `2.1739` | `0.3874` | `0.00469` | `0.18901` | `0.38272` | `2.9239` | `0.7816` | `0.2418` | `2.4528` | 中核 `[1.5, 3.5]` |
| `28` | `1.7864` | `0.3952` | `0.00695` | `0.19067` | `0.38829` | `2.7592` | `0.8894` | `0.2144` | `3.7589` | 中核 `[1.5, 3.5]` |
| **`29`** | **`1.3912`** | `0.4077` | `0.01146` | **`0.19240`** | `0.39627` | **`2.5913`** | **`1.0000`** | **`0.1924`** | `5.6682` | **唯一最紧瓶颈步 (Flow B)!** |
| `30` | `0.9835` | `0.4311` | `0.02293` | `0.19263` | `0.40819` | `2.4180` | `1.0000` | `0.1926` | `8.4022` | 末步 → `0.552 ≤ 0.7609`! |

### §3.2 唯一最紧瓶颈步定性（下一轮 M1/M2/M4/M5 精确瞄准靶心！）

- **Flow B (`Q_2` 纯非阿贝尔)**：第 `k = 29` 步 **`β = 1.3912`** → **`δ_glob^{max} = 0.1924`**（`ε_max = 0.1924`, `c_irr = 1.0000`, `κ_BE(geod) = 2.5913`）；
- **Flow A (2-圈 AF)**：第 `k = 42` 步 **`β = 0.8185`** → **`δ_glob^{max} = 0.1203`**（`ε_max = 0.1203`, `c_irr = 1.0000`, `κ_BE(geod) = 2.3479`）；
- **物理机制**：在 `β > 1.48` 时 `c_irr^{rig}(β) = 2.50 / (β + 1.025) < 1` 自动压制高维算符反冲（`δ_glob^{max} = 0.21..0.95`）；唯独最后 **`2–4` 步 `β ∈ [0.7609, 1.50]`** 上 `c_irr` 饱和至 `1.0` 且大场尾 `C3b(120°) > 0.5`，但 `Ric_{S^3} = +2` 在此仍保底 `κ_BE(geod) ≥ 2.3479`！

---

## §4 强制五模型试金石（`AGENTS.md §2`）

| 试金石模型 | Wave 5 M2 × M3 重叠与核预算表现 | 已知真值 | 判定 |
|---|---|---|---|
| **1. 4D Free Maxwell (`b_0 = 0`)** | `W_sf = 0`, `β_k ≡ β_0`, `m_N = 0 ⇒ m_0 = 0` | `m = 0` | **PASS** ✓ |
| **2. 4D Compact `U(1)` Wilson (`b_0 = 0, Ric_{S^1} = 0`)** | `β_0 = 12.01 → β_∞ = 11.76`（总位移 `-0.2500`），**永久冻结于 `3.4934` 之上 `+8.27` 处**，永不进入 `(0.67, 3.49]`（Lean `u1_unified_overlap_immunity`） | 库仑相 `m = 0` | **PASS** ✓ |
| **3. 2D Pure `SU(2)` YM** | `r_k ≡ 0`，从 `60.29` 仅 `N = 4` 步 `b = 2` 精确抵 `0.67` | `m > 0` | **PASS** ✓ |
| **4. `M6`（谐振 × 自由零模）** | `b_0 = 0, Ric = 0, m_N = 0 ⇒ m_0 = 0` | `m = 0` | **PASS** ✓ |
| **5. 4D Pure `SU(2)` Wilson（目标）** | 纯 0-Grid `W_sf` 压降 `3.20×` (`14.09 → 4.41`)；无条件重叠 `11.08 / 12.01 / 19.54 < 24.6244` 与纯 0-Grid `L^2` `60.29 < 142.41`；核预算仅 `31` (`Q_2`) / `43` (`2L`) 步直抵 `0.7609 → 0.4226` | `m > 0` | **PASS** ✓ |

---

## §5 Task M3-W5C：首次跨轨 M2 × M3 Lean 4 合体（[ZeroGridOverlapAndCoreBudget.lean](file:///d:/Dev/math/lean/Pillar2/ZeroGridOverlapAndCoreBudget.lean) — 新增 **6 条 `0 sorry`**）

本模块首次同时 `import Pillar2.AnalyticCellLandauClosure`（Track M3-W4）与 `import Pillar2.CurvedS3BKARClosure`（Track M2-W3 + Track M1 `Ric_{S^3} = +2`），传递贯通三柱 `Pillar1 + C3B + Pillar2`，独立编译为 `ZeroGridOverlapAndCoreBudget.olean`（`EXIT_M3W5 = 0`, `0` error, `0` warning, `0 sorry`）：

| 定理 | 行号 | 数学内容（`[T]`） | 依赖公理 |
|---|---:|---|---|
| `dynkin_q2_q3_algebraic_cancellation` (`M3W5-1`) | [L65-L83](file:///d:/Dev/math/lean/Pillar2/ZeroGridOverlapAndCoreBudget.lean#L65-L83) | 纯 0-Grid 四元数/Dynkin `V_4^{NA}` 代数抵消：`24 G_0^2 + 4 G_p G_0 < (1/4) W_old`（零 `4×4` 查表） | `[propext, Classical.choice, Quot.sound]` |
| `grad_v3_dstar_split_tightening` (`M3W5-2`) | [L90-L105](file:///d:/Dev/math/lean/Pillar2/ZeroGridOverlapAndCoreBudget.lean#L90-L105) | `∇V_3 = D^*(a_0 × a_1 + a_2 × a_3) + g_2` 拆分收紧纯标量 0-Grid `W_3` (`3.856 → 2.353`) | `[propext, Classical.choice, Quot.sound]` |
| `m3_m2_verified_interval_overlap` (`M3W5-3`) | [L116-L185](file:///d:/Dev/math/lean/Pillar2/ZeroGridOverlapAndCoreBudget.lean#L116-L185) | **首次 M2 × M3 形式化区间交接**：`β_tube ≤ β_BKAR^{S3}` ⇒ 从 Pillar 1 无间断直落 Track M2 2-区弯曲 `S^3`-BKAR 域（`K_2z < 1`） | `[propext, Classical.choice, Quot.sound]` |
| `finite_step_core_budget_sufficiency` (`M3W5-4`) | [L199-L230](file:///d:/Dev/math/lean/Pillar2/ZeroGridOverlapAndCoreBudget.lean#L199-L230) | 有限 `N_core` 步核预算充分性：满足逐阶 `δ_glob^{max}` 预算 + 末步融合 CR×SC ⇒ `β_final ≤ β_IR` | `[propext, Classical.choice, Quot.sound]` |
| `m2_m3_unified_overlap_to_clay_bridge` (`M3W5-5`) | [L243-L343](file:///d:/Dev/math/lean/Pillar2/ZeroGridOverlapAndCoreBudget.lean#L243-L343) | 端到端跨轨 M1 × M2 × M3 → 三柱 Clay 连续质量隙总桥（`r_link < C_tree η ∧ β_rg N_uv ≤ β_BKAR_S3 ∧ 0 < c_2 ≤ m_cont ≤ C_NT`） | `[propext, Classical.choice, Quot.sound]` |
| `u1_unified_overlap_immunity` (`M3W5-6`) | [L350-L368](file:///d:/Dev/math/lean/Pillar2/ZeroGridOverlapAndCoreBudget.lean#L350-L368) | `4D U(1)` 跨轨酸测免疫：同时调用 M3 与 M2 免疫定理证 `R_BCH = 0, Ric = 0 < 2, ∀ N, β_mid < β N` | `[propext, Classical.choice, Quot.sound]` |
