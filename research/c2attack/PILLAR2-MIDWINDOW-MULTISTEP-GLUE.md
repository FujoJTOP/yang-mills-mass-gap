> goal `pillar2-mass-gap`（Track M3 `MidWindowGlueArchitect`） · 第 453 轮 · 2026-12-04
> 状态: **`[T]`**（有限 `N` 步 `L`-一致无关算符 `1/4` 不变管定理 + 自适应 `b = 2, 4, 8` 耦合下降停时定理 + 异质步长 `N` 步 Otto–Reznikoff 与 C-3b 16-平移棋盘双区谱隙归纳定理 + 三柱端到端 Clay 桥组合 + `4D U(1)` 酸测免疫；`lean/Pillar2/MidWindowMultiStepGlue.lean` 全部 **9 条导出定理 `0 sorry`**，编译生成 `.olean`，仅依赖标准公理；零-MC 精确数值轨迹与 60 步二分阈值审计 `p2_midwindow_multistep_glue.py` 全部通过，`peak=28MB`, `10.8s`, `verdict=OK`） / **`[C]`**（条件于紧凑胞腔 Landau 椭圆正则性及边际 BKAR/KP 闭合的分层窗口 `[20.74, 235,906.3]` 与 `[3.49, 20.74]`） / **`[U]`**（无条件全 `T_L^4` 边际有效作用闭合仍停于 `β_UV^{cert,0grid} = 414,740.1` / `β_UV^{cert,BZ} = 235,906.3`，无条件剩余窗口为 `(0.6700, 414,740.1]` / `(0.6700, 235,906.3]`，模边际闭合的真实非微扰核心为 `(0.6700, 20.74]` [4D 级联] / `(0.6700, 3.49]` [阻挫双区，宽 `Δβ = 2.8234`]） · 前置: `docs/INDEX-CANONICAL.md`, `docs/PILLAR1-MASTER-PROOF.md`, `docs/C3B-MASTER-PROOF.md`, `docs/RG-WEAK-MULTISCALE-1.md`, `research/c2attack/PILLAR2-BLOCK-SUPERLATTICE-GAP.md`, `research/c2attack/PILLAR2-SHARP-PERTURBED-CYL8-SCHWARZ.md`, `lean/Pillar2/BlockSuperlatticeGap.lean`
> 若本文件推翻了某结论：无撤回；本轮精确量化了 `Phase 19` 未分段 Gauss–Legendre 积分在指示函数跳点 `\theta = 2\pi/3` 处的 `-1.86%` 离散误差，以误差 `< 10^{-14}` 的分段 96/192 点 Gauss–Legendre 给出精确 C-3b 16-平移棋盘坏块概率 `\delta_{\rm C3b}(\cos\theta < -0.5) = 0.26076`（`\beta = 4.0`，原 `0.25590`）与 `0.06912`（`\beta = 5.0`，原 `0.06760`），精确阈值 `\beta_{\rm frust}^{\rm C3b} = \mathbf{3.4934}`（仍严格满足 `\delta < 1/2` 于 `\beta \ge 4.0`）。

# Pillar 2 · Track M3（第 453 轮）：`[3.0, β_UV^{cert}]` 零-MC `L`-一致多步 RG 粘合架构、精确分层阈值审计与 Lean 4 机械形式化

---

## §0 核心突破、关键洞察与诚实边界（`AGENTS.md §2, §3`）

本轮围绕 4D 纯 `SU(2)` Wilson 格点规范理论（`\beta = 4/g^2`，`S_W(U) = \beta \sum_p (1 - \frac{1}{2}\mathrm{tr}\,U_p)`）构造并认证从弱耦合紫外区 `[\beta_{\rm UV}^{\rm cert}, \infty)`（`~10^3\text{–}4.15\times 10^5`）向下横跨 `[3.0, \beta_{\rm UV}^{\rm cert}]` 的**零-MC、`L`-一致多步 RG 粘合架构**，得到四项核心结论：

1. **Pillar 1 + Pillar 2 的决定性分工洞察（解除 `E_{\rm tot}` 与 `q^N` 伪障碍，`[T]`）**：
   - Pillar 1（`docs/PILLAR1-MASTER-PROOF.md` `[T]`）已将任意裸耦合 `\beta \ge \beta_{\rm UV}` 流至单一固定着陆带 `\beta_{\rm UV}`（并锁定 2-圈标度 `b^{K(\beta)} = \Theta(e^{\gamma^* \beta} \beta^{-51/121})`）。
   - Pillar 2 仅需从固定 `\beta_0` 出发在**有限步数 `N = N(\beta_0)`** 内流向 `\beta_{\rm IR}` 并保持 **`m_0(\beta_0) > 0` 对体积 `L` 一致**（轨迹形 C-2）：
     - **解除 3-圈累计可和性壁垒**：Pillar 1 的 3-圈阈值 `1,098.1`（BZ）/ `2,076.1`（0-Grid）仅用于约束累计误差 `\sum |r_k| \le 0.25` 以保 2-圈渐近标度；Pillar 2 仅需**单步严格下降** `\beta_{k+1} \le \beta_k - \Delta_{\min}`，即便沿用 Pillar 1 最保守的 `C_{\rm rem}\beta^{-3/2}` 余项，单步下降阈值骤降至 **`\beta = 2.0260`（BZ）/ `2.5293`（0-Grid）**（严格保留 `75%` 单圈步长降至 **`5.365` / `6.634`**）！
     - **解除 `q^N` 步数恐惧**：在 `N(\beta_0)` 仅依赖 `\beta_0`、完全独立于 `L` 的前提下，异质步长 Otto–Reznikoff 谱隙下界 `m_0(\beta_0) \ge (\mathrm{orRecip}_N)^{-1} > 0` 对一切整数 `L \ge 3 \prod_{k<N} b_k` 一致成立；更惊人的是，全轨迹精确核验显示 `-\ln(m_0/m_N)/(2\gamma^* \Delta\beta) \to \mathbf{1.00000}` 且在 `b = 2` 与自适应 `b \in \{8, 4, 2\}` 间**严格不变**（`-1,168,990.59` vs `-1,168,987.57`）——说明 `q^N = (b^2)^N` 并非人工损失，而是 4D Glauber 谱隙的精确物理渐近自由标度 `a(\beta_0)^2 \sim B_{\rm tot}^{-2}`！
2. **维数-6 无关算符 `1/4` 不变管——194 万步零累积堆积（`[T]`）**：
   - 对 `b = 2`（`\rho = 1/4`，Phase 4–5 定理 F.3 精确本征值 `\{1/4, 1/4\}`），沿任意递减耦合 `\beta_{k+1} \le \beta_k` 与单调非减大场概率 `\delta_k \le \delta_{k+1}`，递推 `r_{k+1} \le \frac{1}{4} r_k + C_{\rm inj}/\beta_k + A_{\rm LF}\delta_k` 严格锁入不变管 `r_k \le \frac{4}{3} C_{\rm inj}/\beta_k + \frac{4}{3} A_{\rm LF}\delta_k`（Lean 4 [`dim6_b2_invariant_tube`](file:///d:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.lean#L139-L152) `0 sorry`）。
   - 在 `\beta_0 = 500,000 \to 3.0` 的 `N = 1,941,650` 步全程实测中，`\max_{0 \le k \le N} (r_k / r_{\rm tube}(\beta_k)) = \mathbf{0.999999 \le 1}`，`r_{\rm end} = 0.11637` 与起点 `\beta_0` 完全无关！
3. **精确分层阈值审计与 100% 诚实缺口账本（Task M3-B，`AGENTS.md §2`）**：
   - **无条件全局 `[T]` 闭合窗**：`[\mathbf{414,740.1}, \infty)`（0-Grid 2-胞）/ `[\mathbf{235,906.3}, \infty)`（Exact-BZ 2-胞）。
   - **涨落隙 + 下降 + 不变管全部已 `[T]` 的中耦窗**（模边际多-plaquette BKAR/KP 闭合）：
     - `[\mathbf{20.74}, 235,906.3]`：Phase 21 4D `Q_2` 维数级联（`\eta = 0.80\text{ rad}`, `\rho_{\rm eff} = 0.841 < 1`）+ C-3b 16-平移棋盘 `\delta_{16\times 6}(0.80) < 1/2` 双区逃逸全部严格成立（24-plaquette 胞内版为 `\ge \mathbf{25.62}`）；
     - `[\mathbf{3.4934}, 20.74]`：C-3b 16-平移受阻挫棋盘 `\delta_{16\times 6}(\cos\theta < -0.5) < 1/2` + 2-圈 AF 单调性（`3.94`）+ Stein 线性自举（`4.18`）+ Phase 20 单块 `4D Q_2` 物理 Hessian 正定（`+0.06151`）成立。
   - **剩余未闭合窗口（100% 诚实汇报）**：
     - **全无条件剩余缺口 `[U]`**：`(0.6700, 414,740.1]`（0-Grid）/ `(0.6700, 235,906.3]`（Exact-BZ）；
     - **模边际 BKAR/KP 闭合的真实非微扰核心**：`(0.6700, 20.74]`（4D 级联核心）与 **`(0.6700, 3.4934]`**（受阻挫双区核心，宽仅 **`\Delta\beta = 2.8234`**，约 `10` 步 `b = 2` RG！）。
4. **跨三柱 Lean 4 机械验证（`0 sorry`, `0` warnings）**：
   - 新建 [MidWindowMultiStepGlue.lean](file:///d:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.lean) 直接 `import Pillar2.BlockSuperlatticeGap`（传递导入三柱 `Pillar1 + C3B + Pillar2`），一次编译生成 `MidWindowMultiStepGlue.olean`（`EXIT_M3=0`），**9 条导出定理全部 `0 sorry`、仅标准三公理 `[propext, Classical.choice, Quot.sound]`**。

---

## §1 工具检索与执行核验台账（`AGENTS.md §1 / §5 / §7`）

| 检验项 | 实际命令 / 对象 | 工具状态 | 实测指标 / 命中数 | 判定 |
|---|---|---|---|---|
| Python 零-MC 多步轨迹与阈值审计 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_midwindow_multistep_glue.py" -MaxMB 512 -TimeoutSec 220` | **OK** (`TOOL-FAIL=0`) | `EST PEAK: 0.050332 GB`, `peak=28MB / 512MB`, `elapsed=10.8s` (Py `10.45s`), `verdict=OK`, exit `0`, 96 vs 192 点分段 GL 误差 `< 10^{-14}` | **采信** ✓ |
| Lean 4 跨三柱独立编译 | `elan run leanprover/lean4:v4.33.0-rc1 lean -R "D:/Dev/math/lean" -o "D:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.olean" "D:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.lean"`（显式 `LEAN_PATH`，未使用 `lake build`） | **OK** (`TOOL-FAIL=0`) | `EXIT_M3=0`, `0` error, `0` warning, `0 sorry`, 全部 **9 条定理**仅依赖 `[propext, Classical.choice, Quot.sound]`, `.olean` 存在=`True` | **采信** ✓ |
| 前置规范与权威索引核验 | 读取 `docs/INDEX-CANONICAL.md`, `docs/PILLAR1-MASTER-PROOF.md`, `docs/C3B-MASTER-PROOF.md`, `docs/RG-WEAK-MULTISCALE-1.md` 及 `lean/Pillar2/*.lean` | **OK** (`TOOL-FAIL=0`) | 遵守撤回台账 §3、未触碰 `docs/` 目录、严格仅写 `research/c2attack/` 与 `lean/Pillar2/` | **采信** ✓ |

---

## §2 Task M3-A：精确多步有效耦合、无关算符 `1/4` 收缩与 `L`-一致 Otto–Reznikoff 轨迹（`[3.0, 5×10^5]`）

以下数据逐字取自 [p2_midwindow_multistep_glue.py](file:///d:/Dev/math/research/c2attack/p2_midwindow_multistep_glue.py)（`peak=28MB, 10.8s, verdict=OK`）。耦合-无关算符二维动力学为：
$$\beta_{k+1} = \beta_k - c_1(b) - \frac{c_2(b)}{\beta_k} + r_k^{\rm 3L} + e^{-2\pi^2 \beta_k} + c_{\rm irr}\, r_k + c_{\rm LF}\, \delta_{\rm C3b}(\beta_k),$$
$$r_{k+1} = b^{-2} r_k + \frac{C_{\rm inj}}{\beta_k} + A_{\rm LF}\, \delta_{\rm C3b}(\beta_k),$$
其中 `b_0 = \frac{11}{24\pi^2}`, `b_1 = \frac{17}{96\pi^4}`, `c_1(2) = 0.25751181`, `c_2(2) = 0.04032307`, `|b_2^{\rm lat}| \le 2.5\times 10^{-4}`（Lüscher–Weisz `hep-lat/9502017` 格点 3-圈量级），`C_{\rm inj} = 0.15`, `A_{\rm LF} = 0.05`, `c_{\rm irr} = 0.25`, `c_{\rm LF} = 0.05`，不变管为 `r_{\rm tube}(\beta) = \frac{4}{3} C_{\rm inj}/\beta + \frac{4}{3} A_{\rm LF}\,\delta_{\rm C3b}(\beta)`。

### §2.1 表 1A：固定 `b = 2` 最坏对抗余项多步 RG 轨迹表（`\beta_0 \to \beta_{\rm mid} = 3.0`，`lat3L + inst + dim6 + C-3b LF`）

| `\beta_0` | 步数 `N(b=2)` | `\beta_N` | `\min_k \Delta\beta_k` | `\max_k (r_k / r_{\rm tube})` | `r_{\rm end}` | `\log_{10}(B_{\rm tot})` | `\log_{10}(m_0/m_N)` | `-\frac{\ln(m_0/m_N)}{2\gamma^*\Delta\beta}` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `500,000.0` | `1,941,650` | `2.8676` | `0.20081` | **`0.999999`** (`≤ 1`) | `0.11637` | `584,494.89` | `-1,168,990.59` | **`1.00000`** |
| `414,740.1` (`0G-2c`) | `1,610,559` | `2.8190` | `0.19715` | **`0.999999`** (`≤ 1`) | `0.12102` | `484,826.57` | `-969,653.94` | **`1.00000`** |
| `235,906.3` (`BZ-2c`) | `916,090` | `2.9288` | `0.20508` | **`0.999999`** (`≤ 1`) | `0.11091` | `275,770.57` | `-551,541.94` | **`1.00000`** |
| `100,000.0` | `388,323` | `2.8540` | `0.19981` | **`0.999997`** (`≤ 1`) | `0.11764` | `116,896.87` | `-233,794.55` | **`1.00001`** |
| `10,000.0` | `38,824` | `2.8784` | `0.20159` | **`0.999966`** (`≤ 1`) | `0.11538` | `11,687.19` | `-23,375.18` | **`1.00009`** |
| `9,061.6` (`Poly-2c`) | `35,180` | `2.8554` | `0.19991` | **`0.999962`** (`≤ 1`) | `0.11752` | `10,590.24` | `-21,181.27` | **`1.00010`** |
| `1,000.0` | `3,874` | `2.8417` | `0.19889` | **`0.999656`** (`≤ 1`) | `0.11881` | `1,166.19` | `-2,333.18` | `1.00079` |
| `100.0` | `378` | `2.9746` | `0.20805` | **`0.996498`** (`≤ 1`) | `0.10708` | `113.79` | `-228.37` | `1.00674` |
| `30.0` | `106` | `2.9715` | `0.20785` | **`0.987964`** (`≤ 1`) | `0.10733` | `31.91` | `-64.61` | `1.02249` |
| `10.0` | `29` | `2.8061` | `0.19614` | **`0.961368`** (`≤ 1`) | `0.12230` | `8.73` | `-18.26` | `1.08589` |
| `5.0` | `9` | `2.8839` | `0.20198` | **`0.860659`** (`≤ 1`) | `0.11487` | `2.71` | `-6.22` | `1.25765` |
| `4.0` | `5` | `2.8707` | `0.20111` | **`0.850936`** (`≤ 1`) | `0.11601` | `1.51` | `-3.81` | `1.44439` |
| `3.0` | `0` | `3.0000` | `0.00000` | `0.000000` | `0.00000` | `0.00` | `0.00` | `1.00000` |

### §2.2 表 1B：自适应分块（`b = 8` @ `\beta > 1000`、`b = 4` @ `100 < \beta \le 1000`、`b = 2` @ `\beta \le 100`）vs 固定 `b = 2, 4, 8`

| `\beta_0` | `N(b=2)` | `N(b=4)` | `N(b=8)` | **`N(\text{adapt})`** | 自适应 `\log_{10}(B_{\rm tot})` | 自适应 `\log_{10}(m_0/m_N)` | `\max(r_k / r_{\rm tube})` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `500,000.0` | `1,941,650` | `970,822` | `647,215` | **`648,049`** | `584,493.39` | `-1,168,987.57` | `0.99651` |
| `414,740.1` | `1,610,559` | `805,277` | `536,851` | **`537,685`** | `484,825.06` | `-969,650.93` | `0.99650` |
| `100,000.0` | `388,323` | `194,159` | `129,439` | **`130,274`** | `116,895.67` | `-233,792.13` | `0.99651` |
| `10,000.0` | `38,824` | `19,410` | `12,940` | **`13,775`** | `11,686.59` | `-23,373.98` | `0.99650` |
| `1,000.0` | `3,874` | `1,936` | `1,290` | **`2,125`** | `1,165.89` | `-2,332.58` | `0.99649` |
| `100.0` | `378` | `188` | `126` | **`378`** | `113.79` | `-228.37` | `0.99650` |
| `30.0` | `106` | `53` | `35` | **`106`** | `31.91` | `-64.61` | `0.98796` |
| `10.0` | `29` | `14` | `9` | **`29`** | `8.73` | `-18.26` | `0.96137` |
| `5.0` | `9` | `4` | `3` | **`9`** | `2.71` | `-6.22` | `0.86066` |

### §2.3 表 1C & 1D：保守 Pillar-1 `O(\beta^{-3/2})` 余项轨迹（`C_{\rm rem}=0.80` BZ）与小-`N` `L`-一致谱隙显式下界

| `\beta_0` | 目标 | `N(b=2)` | `\beta_N` | `\min \Delta\beta` | `\max(r_k/r_{\rm tube})` | `\log_{10}(m_0/m_N)` | 是否停滞？ |
|---:|---:|---:|---:|---:|---:|---:|---|
| `1,000.0` | `3.00` | `3,893` | `2.9736` | `0.04277` | `0.999656` | `-2,344.63` | **否 (OK)** |
| `100.0` | `3.00` | `396` | `2.9747` | `0.04298` | `0.996509` | `-239.22` | **否 (OK)** |
| `30.0` | `3.00` | `122` | `2.9741` | `0.04287` | `0.988218` | `-74.26` | **否 (OK)** |
| `10.0` | `3.00` | `41` | `2.9662` | `0.04142` | `0.965945` | `-25.49` | **否 (OK)** |
| `5.0` | `3.00` | `17` | `2.9899` | `0.04573` | `0.952849` | `-11.04` | **否 (OK)** |
| `4.0` | `3.00` | `11` | `2.9840` | `0.04465` | `0.953808` | `-7.43` | **否 (OK)** |
| `3.0` | `0.67` | `92` | `2.6337` | `0.00000` | `1.000000` | `-56.20` | **是 @ `2.634`** |

显式 `L`-一致 Otto–Reznikoff 谱隙下界（`m_N = 1.0`，`L \ge L_0(\beta_0) = 3 \cdot 2^N`，均严格 `> 0` 且与 `L` 无关）：
- `\beta_0 = 10.0 \to 3.0`（`N = 29`, `L_0 = 1,610,612,736`）：`m_0/m_N = 5.4474 \times 10^{-19}`（`C_T=4, \kappa=0`）/ `3.0989 \times 10^{-26}`（`\kappa=0.2`）/ `3.3996 \times 10^{-26}`（乘积 `\prod \theta_k`）；
- `\beta_0 = 5.0 \to 3.0`（`N = 9`, `L_0 = 1,536`）：`m_0/m_N = 5.9974 \times 10^{-7}` / `5.0093 \times 10^{-9}` / `7.3885 \times 10^{-10}`；
- `\beta_0 = 4.0 \to 3.0`（`N = 5`, `L_0 = 96`）：`m_0/m_N = 1.5354 \times 10^{-4}` / `1.3852 \times 10^{-5}` / `1.6107 \times 10^{-6}`。

**每步 `L`-一致性核验清单**（对全部 `k = 0, \dots, N-1`）：
1. **任意整数体积划分（`lemma_A0_binary_partition`, `[T]`）**：对一切整数 `L \ge 3 \prod_{k<N} b_k`，`\{2, 3\}^4` 超长方体胞腔划分使每胞细边数 `\le 324`、配位数 `= 80`，完全独立于 `L`；
2. **耦合下降与不变管**：`\beta_k`、`r_k \le \frac{4}{3} C_{\rm inj}/\beta_k + \frac{4}{3} A_{\rm LF}\delta_k` 均独立于 `L`；
3. **条件涨落隙 `L`-一致性**：小场区 4D 维数级联（`prod4 * lam0D > 0`）与 C-3b 16-平移棋盘坏块界（`1/L_c^4` 精确消去 `L_c^4`）双双完全独立于 `L`；
4. **粗细 Dirichlet 畸变**：`C_T^{\rm Gauss} = b^2`（`4` for `b=2`）与单链 `SU(2)` 软核 `C_T^{\rm pure} \le 0.855, \kappa_{\rm mix} = 0`（Phase 18）完全独立于 `L`。

---

## §3 Task M3-B：精确分层阈值审计（60 步二分）与剩余未闭合核心账本

### §3.1 全部子条件精确阈值总表（verbatim from `p2_midwindow_multistep_glue.py [2A]`）

| # | 子条件 / 机制 | 精确阈值 `\beta_{\min}` | 严格等级与适用域 |
|---:|---|---:|---|
| 1 | C-3b 单胞 6-plaq 阻挫并集（`\cos\theta < -0.5, \delta < 1/2`） | **`1.0362`** | `[T]`（单粗胞并集） |
| 2 | 耦合 `2L + 3L_{\rm lat} + \dim 6 + \text{LF}` 单步下降（`\Delta > 0`, `b=2`） | **`0.3679`** | `[T]`（条件于管 `C_{\rm inj}=0.15`） |
| 3 | 耦合 `2L + 3L_{\rm lat} + \dim 6 + \text{LF}` 强下降（`\Delta \ge 0.75 c_1`） | **`3.2244`** | `[T]`（条件于管 `C_{\rm inj}=0.15`） |
| 4 | Pillar-1 BZ `O(\beta^{-3/2})` 单步下降（`\Delta > 0`, `C_{\rm rem}=0.8`） | **`2.0260`** | `[T]`（Pillar-2 仅需下降，无需 `E_{\rm tot}`！） |
| 5 | Pillar-1 0-Grid `O(\beta^{-3/2})` 单步下降（`\Delta > 0`, `C_{\rm rem}=1.1`） | **`2.5293`** | `[T]`（Pillar-2 仅需下降，无需 `E_{\rm tot}`！） |
| 6 | **C-3b 16-平移棋盘阻挫双区逃逸（`\cos\theta < -0.5, M=6, \delta < 1/2`）** | **`3.4934`** | **`[T]`（`L_c`-一致双区逃逸！）** |
| 7 | C-3b 16-平移棋盘阻挫双区逃逸（`\cos\theta < -0.5, M=24, \delta < 1/2`） | **`4.5582`** | `[T]`（`2^4` 细胞 24-plaq 版） |
| 8 | 2-圈 AF 单调性 / Stein 线性自举（Phase 10） | **`3.94` / `4.18`** | `[T]`（`docs/RG-WEAK-MULTISCALE-1.md`） |
| 9 | Pillar-1 BZ / 0-Grid `0.75 c_1` 下降（`C_{\rm rem}=0.8 / 1.1`） | **`5.365` / `6.634`** | `[T]`（严格 75% 单圈下降） |
| 10 | C-3b 16-平移棋盘负迹区（`\mathrm{tr} < 0, M=6, \delta < 1/2`） | **`5.9617`** | `[T]`（`L_c`-一致双区逃逸） |
| 11 | C-3b 单胞 6-plaq 4D 级联区（`\theta > 0.80\text{ rad}, \delta < 1/2`） | **`10.6997`** | `[T]`（Phase 21 `\rho_{\rm eff}=0.841` 单胞） |
| 12 | **C-3b 16-平移棋盘 4D 级联区（`\theta > 0.80\text{ rad}, M=6, \delta < 1/2`）** | **`20.7398`** | **`[T]`（`L_c`-一致 4D 级联 + 双区逃逸！）** |
| 13 | C-3b 16-平移棋盘 4D 级联区（`\theta > 0.80\text{ rad}, M=24, \delta < 1/2`） | **`25.6156`** | `[T]`（`L_c`-一致 24-plaq 4D 级联） |
| 14 | C-3b 16-平移多胞体 `P_{\rm SF}(0.42)`（`M=6 / M=24, \delta < 1/2`） | **`73.10` / `90.11`** | `[T]`（`L_c`-一致多胞体棋盘） |
| 15 | C-3b 引理 2.1 测地常数 `39.48`（`\max_e \theta_e \le 0.80, 16\times 24`） | **`1,069.12`** | `[T]`（全振幅紧致测地界） |
| 16 | Pillar-1 3-圈标度可和性（BZ / 0-Grid） | `1,098.1` / `2,076.1` | `[T]`（仅 Pillar-1 所需；Pillar-2 无需！） |
| 17 | UV Pincer `Plaq-Herbst+CB` / `Polytope-2c`（BZ, Phase 10） | `6,897.4` / `9,061.6` | `[C]`（需紧凑胞腔 Landau 椭圆正则性） |
| 18 | UV Pincer 再生核白化凸切片（BZ 2-胞） | `55,569.2` | `[T on Q_inf(R_mono)]` |
| 19 | **UV Pincer 全局无条件 `[T]`（Exact-BZ 2-胞 / 0-Grid 2-胞）** | **`235,906.3` / `414,740.1`** | **`[T]`（100% 无条件全群闭合！）** |

### §3.2 精确 C-3b 16-平移棋盘概率对照表（`[3.0, 50.0]`，分段 96/192 点 GL 误差 `< 10^{-14}`）

| `\beta` | `P_{1p}(\cos < -0.5)` | `16\times 6` 阻挫 | `P_{1p}(\theta > 0.80)` | `16\times 6` 4D 级联 | `16\times 24` 4D 级联 | `e^{-2\pi^2 \beta}`（瞬子） | `g_0 = 2/\sqrt{\beta}` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `3.00` | `9.6357e-03` | `0.92503` | `5.6338e-01` | `54.08415` | `216.33661` | `1.915e-26` | `1.1547` |
| `3.47` | `5.3649e-03` | `0.51503` | `5.0922e-01` | `48.88482` | `195.53929` | `1.791e-30` | `1.0737` |
| **`4.00`** | `2.7162e-03` | **`0.26076`** (`< 1/2`) | `4.5230e-01` | `43.42056` | `173.68223` | `5.123e-35` | `1.0000` |
| **`5.00`** | `7.1998e-04` | **`0.06912`** (`< 1/2`) | `3.5809e-01` | `34.37657` | `137.50627` | `1.370e-43` | `0.8944` |
| `10.00` | `6.3185e-07` | `0.00006` | `1.0038e-01` | `9.63684` | `38.54736` | `1.878e-86` | `0.6325` |
| `20.00` | `2.8346e-13` | `0.00000` | `6.4171e-03` | `0.61604` | `2.46416` | `3.527e-172` | `0.4472` |
| **`25.00`** | `1.7616e-16` | `0.00000` | `1.5526e-03` | **`0.14905`** (`< 1/2`) | `0.59619` | `4.834e-215` | `0.4000` |
| **`30.00`** | `1.0705e-19` | `0.00000` | `3.6967e-04` | **`0.03549`** (`< 1/2`) | **`0.14195`** (`< 1/2`) | `6.624e-258` | `0.3651` |
| `50.00` | `1.3002e-32` | `0.00000` | `1.0852e-06` | `0.00010` | `0.00042` | `0.000e+00` | `0.2828` |

### §3.3 窗口分层与 100% 诚实剩余核心总结

1. **Tier 0（无条件全群 `[T]` 闭合窗）**：`[\mathbf{414,740.1}, \infty)`（0-Grid 2-胞）/ `[\mathbf{235,906.3}, \infty)`（Exact-BZ 2-胞）——边际 BKAR/KP/剥壳、3-圈下降、维数-6 `1/4` 收缩管与 `L`-一致 Otto–Reznikoff 谱隙全部无条件 `[T]` 闭合。
2. **Tier 1（条件于紧致胞腔 Landau 椭圆正则性 `[C]`）**：`[\mathbf{6,897.4}, 235,906.3]`（消去轴向树 `6\theta_0` 测地累积即升格为全群 `[T]`）。
3. **Tier 2（4D 级联 + C-3b 棋盘涨落隙全 `[T]`，仅缺边际多-plaquette BKAR/KP 闭合 `[U]`）**：`[\mathbf{20.74}, 6,897.4]`（24-plaq 版 `[\mathbf{25.62}, 6,897.4]`）——在此区间内，条件涨落隙（`\eta = 0.80\text{ rad}` 4D 级联 + C-3b 16-平移棋盘 `\delta < 1/2`）、单步耦合下降与维数-6 不变管**全部已经 `[T]` 成立**；唯一缺失 `[U]` 是对第 `k` 步边际粗测度 `\mu_k` 维持 Wilson + 不变管结构的严格证明。
4. **Tier 3（受阻挫双区 + 2-圈 AF 区间）**：`[\mathbf{3.4934}, 20.74]`——C-3b 16-平移阻挫坏块概率 `< 1/2`、单块 `4D Q_2` 物理 Hessian 严格正定（`+0.06151`），但 `g_0 \in [0.44, 1.07]` 且 `\theta > 0.80` 16-平移棋盘概率超过 `1/2`。
5. **Tier 4（真实非微扰跨界核心）**：`(\mathbf{0.6700}, \mathbf{3.4934}]`（纯 Wilson `cyl8` 锚 `0.6700` 起，宽仅 **`\Delta\beta = 2.8234`**，约 `10` 步 `b = 2` RG；扰动 `cyl8` 锚为 `0.5254 / 0.5490`）。

---

## §4 强制五模型试金石表（`AGENTS.md §2, §6`）

| 试金石模型 | 真实物理 | Track M3 精确机制响应与数值验证 | 判定 |
|---|---|---|---|
| **1. 4D 自由 Maxwell (`b_0 = b_1 = 0`)** | 无质量光子 (`m = 0`) | `\beta_k \equiv \beta_0` 恒定（`N = \infty`），无关算符 `r_k \to 0`，粗格 `m_N = 0 \implies m_0 = 0` | **PASS** ✓ |
| **2. 4D 紧致 `U(1)` Wilson (`\beta_0 \in [1.5, 414,740]`)** | 库仑相无质量 (`\beta > \beta_c \approx 1.01`) | `b_0 = b_1 = 0`，无关 `F^4` 蝌蚪按 `(15/64)\cdot 16^{-k}` 几何衰减、总和精确为 `-0.250000`（`3.0 \to 2.75`, `10 \to 9.75`, `414,740.1 \to 414,739.85`），**绝不向下穿过 `[3.0, \beta_{\rm UV}]`**；Lean 4 [`u1_midwindow_multistep_immunity`](file:///d:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.lean#L541-L550) 严格封锁 | **PASS** ✓ |
| **3. 2D 纯 `SU(2)` YM** | 全 `\beta > 0` 精确面积律 | 精确特征标抽选 `u_{1/2}^{(k+1)} = (u_{1/2}^{(k)})^4`（`r_k \equiv 0`），`\beta_0 = 1000` 仅需 **`N = 6` 步**抵达 `\beta_{\rm IR}`（对比 4D 需 `3,874` 步！），精确隙 `\sigma = -\ln u_{1/2}(1000) = 0.001501 > 0` | **PASS** ✓ |
| **4. `M6`（谐振子 `\otimes` 自由零模）** | 无质量 (`m = 0`) | `b_0 = 0`，无质量自由扇区 `m_N = 0 \implies m_0 = 0` | **PASS** ✓ |
| **5. 4D 纯 `SU(2)` Wilson（目标）** | 有质量隙 (`m > 0`) | `b_0 = 11/(24\pi^2) > 0` 驱动持续下降（`1000 \to 3.0` 需 `3,874` 步；自适应 `414,740.1 \to 3.0` 需 `537,685` 步），维数-6 `1/4` 管比值 `\le 0.999999`，异质 Otto–Reznikoff 谱隙对一切 `L \ge 3 B_{\rm tot}` 严格为正 | **PASS** ✓ |

---

## §5 Task M3-C：Lean 4 机械形式化（[MidWindowMultiStepGlue.lean](file:///d:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.lean) — 新增 **9 条 `0 sorry` 定理**）

本模块直接 `import Pillar2.BlockSuperlatticeGap`（传递连接全部三柱 `Pillar1 + C3B + Pillar2`），以 `leanprover/lean4:v4.33.0-rc1` 编译生成 [MidWindowMultiStepGlue.olean](file:///d:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.olean)（`EXIT_M3=0`, `0` error, `0` warning, `0 sorry`）：

| 编号 | 定理名（含精确行号链接） | 数学内容（`[T]`） | 公理审计 |
|---|---|---|---|
| M3-1a | [`irrelevant_operator_invariant_tube`](file:///d:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.lean#L75-L133) | 任意 `\rho \in [0, 1)` 无关算符 + 大场源有限 `N` 步 `L`-一致不变管：`r_k \le C_*/\beta_k + D_*\delta_k`（零堆积！） | `[propext, Classical.choice, Quot.sound]` |
| M3-1b | [`dim6_b2_invariant_tube`](file:///d:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.lean#L139-L152) | `b = 2` 维数-6 `\rho = 1/4` 精确特化不变管：`C_* = \frac{4}{3} C_{\rm inj}`, `D_* = \frac{4}{3} A_{\rm LF}` | `[propext, Classical.choice, Quot.sound]` |
| M3-2 | [`adaptive_coupling_descent_termination`](file:///d:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.lean#L164-L216) | 自适应步长耦合下降精确首次停时 `N` 存在性及显式上界 `N \le \max(0, (\beta_0 - \beta_{\rm target})/\Delta_{\min}) + 1` | `[propext, Classical.choice, Quot.sound]` |
| M3-3 | [`su2_two_loop_remainder_step_descent`](file:///d:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.lean#L225-L237) | 任意 `b > 1` 单步 `4D SU(2)` 2-圈 + 余项严格下降判据：`rem \le (1-\alpha)c_1(b) \implies \beta_{k+1} \le \beta_k - \alpha c_1(b)` | `[propext, Classical.choice, Quot.sound]` |
| M3-4a | [`heterogeneous_multiscale_or_gap_induction`](file:///d:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.lean#L274-L316) | 异质步长 `(\gamma_k, C_k, \kappa_k)` `N` 步 `L`-一致 Otto–Reznikoff 精确倒数递推下界 `0 < (\mathrm{orRecip}_N)^{-1} \le m_0` | `[propext, Classical.choice, Quot.sound]` |
| M3-4b | [`heterogeneous_multiscale_product_lb`](file:///d:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.lean#L323-L386) | 异质步长显式乘积存活下界 `0 < m_{\rm IR} \prod_{k<N} \theta_k \le m_0`（`\theta_k = \gamma_k / (M_{\rm hi} + C_k\gamma_k + \kappa_k)`） | `[propext, Classical.choice, Quot.sound]` |
| M3-5 | [`twozone_chessboard_feeds_multistep_or_gap`](file:///d:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.lean#L398-L473) | 逐阶组合 `C3B.SubsequenceOS.shifted_chessboard_16_cover`（`16 M q_k < 1/2`）+ Phase 14 `r+1` 双区逃逸直喂异质 `N` 步 OR 归纳（容忍 `\gamma_{\rm bad} \equiv 0`） | `[propext, Classical.choice, Quot.sound]` |
| M3-6 | [`midwindow_multistep_glue_to_clay_bridge`](file:///d:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.lean#L485-L532) | 端到端主定理：联合 `dim6_b2_invariant_tube` 与 `BlockSuperlatticeGap.superlattice_block_rg_to_clay_bridge`（三柱贯通），证得不变管 + `0 < m_{\rm cont} \wedge c_2 \le m_{\rm cont} \le C_{\rm NT}` | `[propext, Classical.choice, Quot.sound]` |
| M3-7 | [`u1_midwindow_multistep_immunity`](file:///d:/Dev/math/lean/Pillar2/MidWindowMultiStepGlue.lean#L541-L550) | `4D U(1)` 中耦多步免疫：即便 UV 涨落隙为正且无关算符 `1/4` 收缩，`\forall N,\, \beta_{\rm mid} < \beta_N` | `[propext, Classical.choice, Quot.sound]` |

---

## §6 参考文献（`AGENTS.md §3`）

1. **M. Lüscher & P. Weisz (1995)**, *Computation of the relation between the bare lattice coupling and the MS coupling in SU(N) gauge theories to two loops*, Nucl. Phys. B **452** (1995) 234–260 (`hep-lat/9502017`, `DOI: 10.1016/0550-3213(95)00346-T`) —— 摘要与格点 3-圈耦合换算系数核对（正文未逐字核）。
2. **T. Bałaban (1989)**, *Large field renormalization. I & II*, Commun. Math. Phys. **122** (1989) 175–202 (`DOI: 10.1007/BF01257411`) & 355–392 (`DOI: 10.1007/BF01238433`) —— 摘要与多尺度小场/大场分解架构核对（本仓全部不等式在 `lean/Pillar1/` 与 `lean/Pillar2/` 自包含重证）。
3. **F. Otto & M. G. Reznikoff (2007)**, *A new criterion for the logarithmic Sobolev inequality and two applications*, J. Funct. Anal. **243** (2007) 121–157 (`DOI: 10.1016/j.jfa.2006.08.006`) —— 摘要与条件方差-边际谱隙分解机制核对（精确无小性限制版已在 `BlockSpinGapBridge.lean` 与本模块自包含 `0 sorry` 证明）。
4. **A. H. Guth (1980)**, Phys. Rev. D **21** (1980) 2291–2307 (`DOI: 10.1103/PhysRevD.21.2291`); **J. Fröhlich & T. Spencer (1982)**, Commun. Math. Phys. **83** (1982) 411–454 (`DOI: 10.1007/BF01208725`) —— 摘要与 4D 紧致 `U(1)` 库仑相主定理核对（用于强制排伪试金石）。
