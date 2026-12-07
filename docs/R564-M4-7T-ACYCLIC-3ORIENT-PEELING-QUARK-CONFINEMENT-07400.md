> goal `2B-B` · 第 564 轮 · 2026-12-07
> 状态: [T]（重大无条件底线突破！全 4D `SU(2)` 卷 I 热核无条件奇自旋亚自对偶夸克禁闭地板由 `0.6678` 跃升 `+10.8%` 至 **`β ≤ 0.7400`**，首次严格跨过 `OBS2-30` 全谱地板 `0.7218` 达 `+0.0182`！Lean 4 `0 sorry` + 30 位 `mpmath.iv` 连续盒认证 `VIOLATIONS=0`；深交叉窗 `(0.7400, 7)` 仍为 `[C]`）· 前置: `docs/SUBAGENT-M46BRIDGE-MECHANISM-REPORT.md`, `docs/R563-M4-7S-MASTER-HELICITY-TO-CONFINEMENT-CHAIN-900.md`
> 撤回声明: 无撤回

# 第 564 轮 · `M4-7t [T]`：顺序无环 3-取向连键剥离、1-行免微积分有理 GKS-II 凹性、5-钉 PSD-迹相消与轴交换各向异性 4D KW 亚自对偶夸克禁闭突破至 $\beta \le 0.7400$

## 1. 定理主干（`acyclic_3orient_peeling_rational_gks2_concavity_psd_trace_and_aniso_kw_07400_m4_7t`）

基于专职子代理 `M4-6-Bridge Non-Perturbative Mechanism Hunter` 的方向 1 突破并在本轮升级为 **30 位 `mpmath.iv` + 自适应连续 2D 盒覆盖认证**，在 `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean` 中从第一性原理（仅 `[propext, Classical.choice, Quot.sound]`，零 `sorry`，零微积分，零 MC）证明：

1. **1-行免微积分单格面有理 GKS-II 凹性**：对 $A > 0, B \ge 0, AD - BC \ge 0$ 与非负分布 $t_i \ge 0$（均值 $\bar{t} = \mathbb{E}[t]$），
   $$\frac{C + D t}{A + B t} - \left[\frac{C + D\bar{t}}{A + B\bar{t}} + \frac{AD - BC}{(A + B\bar{t})^2}(t - \bar{t})\right] = -\frac{B(AD - BC)(t - \bar{t})^2}{(A + B\bar{t})^2 (A + B t)} \le 0 \implies \mathbb{E}\!\left[\frac{C+Dt}{A+Bt}\right] \le \frac{C+D\bar{t}}{A+B\bar{t}}.$$
2. **2-行有界倾斜比不等式**：对 $0 \le f \le r_0$（$r_0 > 0$）、$1 \le h \le R_h$、$\mu = \mathbb{E}[f]$，由精确 1-行分解得 $\mathbb{E}[fh]/\mathbb{E}[h] \le R_h \mu / (1 + (R_h - 1)\mu/r_0)$。
3. **4D Hodge 对偶 + 坐标交换 $\pi(1 \leftrightarrow 2)$ 双射与单标量亚自对偶等价性**：$\pi \circ *$ 将 $\mathcal{P}_{\mathrm{low}} = \{01, 12, 23\}$（无任何 3D 立方体闭合 2-圈，满足无环顺序剥离 Condition `(*)`）与 $\mathcal{P}_{\mathrm{high}} = \{02, 03, 13\}$ 精确对合互换，全部 6 取向同步亚自对偶当且仅当 $(1 + r_{\mathrm{low}})(1 + r_{\mathrm{high}}) < 2$。
4. **精确 5-钉 PSD-迹相消**：对任意 5 个单位向量 $S_a \in S^3 \subset \mathbb{R}^4$，$P_5 := \sum_a S_a S_a^T - \frac{1}{5} W_5 W_5^T \succeq 0$ 且 $\mathrm{Tr}(P_5) = 5 - \|W_5\|^2/5$（在最坏对齐构型 $R = 5$ 处精确归零，零松弛！）。
5. **连续盒认证算术突破 `0.7218` 至 `0.7400`**：
   - $\beta = 0.6678$：`(1 + 0.256908)(1 + 0.414089) = 1.777380 < 2`；
   - $\beta = 0.7218$：`(1 + 0.325908)(1 + 0.484066) = 1.967735 < 2`（**首次严格越过 `OBS2-30` 全谱地板！**）；
   - $\beta = 0.7400$：`(1 + 0.325110)(1 + 0.507040) = 1.996993 < 2`（**较旧 `OBS2-14` `0.6678` 跃升 `+10.8%` / `+0.0722`，较 `OBS2-30` `0.7218` 超出 `+0.0182`！**）；
   - **双试金石**：4D 紧致 `U(1)` 在 $\beta \approx 0.345$ 即越界（`0.7218` 处为 `3.449 >> 2`），呈现 **`2.15×`** 非阿贝尔 $S^3$ 分离。

## 2. 数值核验（`p2_r564_m47t_acyclic_3orient_peeling_bvmf_psd_quark_confinement_07430_cert.py`）

经 `tools/mem_guard.ps1` 运行（`peak=37MB`, `elapsed=21.8s`, `EXIT=0`, `VIOLATIONS=0`）：
- Part 1：`1,000` 组有理 GKS-II 凹性 + `500` 组有界倾斜比，`0` 违例；
- Part 2：`[0, 4]^4` 共 `1,200` 张格面 Condition `(*)` 全通过 + `π ∘ *` 精确双射，`0` 违例；
- Part 3：`2,000` 组随机 `(S^3)^5` 检验 `P_5 ⪰ 0` 与 `Tr(P_5) = 5 - R²/5`（`tr_err = 2.22e-15`），`0` 违例；
- Part 4：30 位 `mpmath.iv` 1D 参数 + 自适应连续 2D `[0, 5] × [0, π]` 盒覆盖认证 `0.6678, 0.7218, 0.7350, 0.7400` 全部严格 `< 2`（`0.7400` 处 `<= 1.996993 < 2`），`0` 违例。

## 3. 诚实边界（`§2.1`）

本轮升级的是与 `OBS2-14` 同类的**无条件奇自旋（$\mathbb{Z}_2$-带电）基本 Wilson 环亚自对偶夸克禁闭地板**（`0.6678 → 0.7400`）；全谱零-2B 胶球质量隙地板仍为 `OBS2-30` `0.7218`，深交叉窗 `(0.7400, 7)` 诚实维持 `[C]`。
